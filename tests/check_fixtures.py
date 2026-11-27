import csv
import json
import re
from collections import defaultdict
from itertools import combinations, groupby, product
from pathlib import Path

FIXTURES = Path(__file__).with_name("fixtures")
EDGE = FIXTURES / "edge"
MAX_DIMENSION = (1 << 64) - 1


def read_tsv(path):
    with path.open(encoding="ascii", newline="") as source:
        return list(csv.DictReader(source, delimiter="\t", quoting=csv.QUOTE_NONE))


def parse_panel(text):
    header, _, body = text.partition("\n")
    if not re.fullmatch(r"[0-9]+[ \t]+[0-9]+", header):
        raise ValueError("expected two decimal dimensions")
    height, width = map(int, header.split())
    if height == 0 or width == 0 or height * width > MAX_DIMENSION:
        raise ValueError("invalid dimensions for a 64-bit panel")
    rows = body.split("\n")
    if rows[-1] == "":
        rows.pop()
    if len(rows) != height or any(
        len(row) != width or set(row) - {"0", "1"} for row in rows
    ):
        raise ValueError("expected the declared binary rows")
    return tuple(rows)


def read_panel(path):
    return parse_panel(path.read_text(encoding="ascii"))


def pairwise_runs(rows):
    for a, b in combinations(range(len(rows)), 2):
        equal = (left == right for left, right in zip(rows[a], rows[b]))
        start = 0
        for matching, run in groupby(equal):
            end = start + sum(1 for _ in run)
            if matching:
                yield a, b, start, end
            start = end


def prefix_state(rows, end):
    order = sorted(range(len(rows)), key=lambda row: rows[row][:end][::-1])
    divergence = []
    for a, b in zip(order, order[1:]):
        start = next(
            (site + 1 for site in range(end - 1, -1, -1) if rows[a][site] != rows[b][site]),
            0,
        )
        divergence.append(start)
    return order, divergence


def pbwt_runs(rows):
    # Build each prefix directly from the definition to avoid sharing update code
    # with the C implementation. Check range maxima and final-marker reporting.
    width = len(rows[0])
    for end in range(1, width + 1):
        order, divergence = prefix_state(rows, end)
        for left_rank, a in enumerate(order):
            start = 0
            for right_rank in range(left_rank + 1, len(order)):
                start = max(start, divergence[right_rank - 1])
                b = order[right_rank]
                if start < end and (end == width or rows[a][end] != rows[b][end]):
                    yield min(a, b), max(a, b), start, end


def at_least(matches, minimum):
    return sorted(match for match in matches if match[3] - match[2] >= minimum)


def check_named_cases():
    panels = {path.stem: read_panel(path) for path in EDGE.glob("*.txt")}
    expected = defaultdict(list)
    for record in read_tsv(EDGE / "expected-matches.tsv"):
        key = record["panel"], int(record["min_length"])
        expected[key].append(tuple(int(record[field]) for field in ("row_a", "row_b", "start", "end")))

    keys = set()
    for case in read_tsv(EDGE / "match-cases.tsv"):
        name, minimum = case["panel"], int(case["min_length"])
        key = name, minimum
        assert key not in keys, key
        keys.add(key)
        rows = panels[name]
        matches = expected.get(key, [])
        assert len(matches) == int(case["match_count"]), key
        assert matches == at_least(pairwise_runs(rows), minimum), key
        assert matches == at_least(pbwt_runs(rows), minimum), key
    assert set(expected) <= keys
    assert {name for name, _ in keys} == set(panels)

    for trace in read_tsv(EDGE / "prefix-traces.tsv"):
        name, end = trace["panel"], int(trace["prefix_end"])
        order, divergence = prefix_state(panels[name], end)
        assert order == list(map(int, trace["order"].split(","))), (name, end)
        assert divergence == list(map(int, trace["adjacent_divergence"].split(","))), (name, end)

    rows = read_panel(FIXTURES / "panel.txt")
    fields = ("row_a", "row_b", "start", "end")
    golden = [
        tuple(int(record[field]) for field in fields)
        for record in read_tsv(FIXTURES / "matches-min-2.tsv")
    ]
    assert golden == at_least(pairwise_runs(rows), 2) == at_least(pbwt_runs(rows), 2)

    rows = read_panel(FIXTURES / "panel-64x512.txt")
    assert (len(rows), len(rows[0])) == (64, 512)
    matches = at_least(pairwise_runs(rows), 16)
    assert matches == at_least(pbwt_runs(rows), 16)
    assert len(matches) == 3150
    assert sum(end == 512 for _, _, _, end in matches) == 155
    return len(panels), len(keys)


def check_invalid_cases():
    invalid = read_tsv(EDGE / "invalid-panels.tsv")
    assert len({case["case"] for case in invalid}) == len(invalid)
    for case in invalid:
        assert case["expected_status"] == "PBWT_INVALID_INPUT"
        text = json.loads(case["input_json"])
        try:
            parse_panel(text)
        except ValueError:
            continue
        raise AssertionError(f"accepted malformed panel {case['case']}")
    return len(invalid)


def check_exhaustive_cases():
    panels = threshold_cases = 0
    for width in range(1, 4):
        possible_rows = tuple("".join(bits) for bits in product("01", repeat=width))
        for height in range(1, 5):
            for rows in product(possible_rows, repeat=height):
                reference = tuple(pairwise_runs(rows))
                pbwt = tuple(pbwt_runs(rows))
                for minimum in range(1, width + 2):
                    assert at_least(reference, minimum) == at_least(pbwt, minimum), (rows, minimum)
                    threshold_cases += 1
                panels += 1
    return panels, threshold_cases


if __name__ == "__main__":
    named, named_cases = check_named_cases()
    invalid = check_invalid_cases()
    exhaustive, exhaustive_cases = check_exhaustive_cases()
    print(f"Checked {named} edge panels at {named_cases} thresholds and {invalid} malformed inputs.")
    print(f"Checked {exhaustive:,} exhaustive panels at {exhaustive_cases:,} thresholds.")
    print("Verified the original manual fixture and the moderate panel's match counts.")
