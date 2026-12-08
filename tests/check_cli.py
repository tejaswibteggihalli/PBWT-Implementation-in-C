"""Exercise the real C executables using the same fixtures as the Python oracle."""

import json
import re
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path

from check_fixtures import EDGE, FIXTURES, at_least, pairwise_runs, read_panel, read_tsv

ROOT = Path(__file__).resolve().parents[1]
CLI = ROOT / "build/pbwt"
BENCHMARK = ROOT / "build/benchmark"
GENERATOR = ROOT / "build/sample-gen"
CORE = ROOT / "build/check-core"
HEADER = "row_a\trow_b\tstart\tend"


def run(program, *args, stdin=None, success=True):
    result = subprocess.run(
        [program, *map(str, args)], input=stdin, capture_output=True, text=True, cwd=ROOT, timeout=10
    )
    assert (result.returncode == 0) == success, result
    return result


def records(output):
    rows = output.splitlines()
    assert rows[0] == HEADER, output
    return [tuple(map(int, row.split("\t"))) for row in rows[1:]]


def rank(match):
    return (match[2] - match[3], *match)


def check_matches():
    expected = defaultdict(list)
    for row in read_tsv(EDGE / "expected-matches.tsv"):
        key = row["panel"], int(row["min_length"])
        expected[key].append(tuple(int(row[field]) for field in HEADER.split("\t")))

    cases = read_tsv(EDGE / "match-cases.tsv")
    for method in ("pbwt", "brute"):
        for row in cases:
            name, length = row["panel"], int(row["min_length"])
            panel = EDGE / f"{name}.txt"
            matches = expected[name, length]
            assert sorted(records(run(CLI, "matches", method, panel, length).stdout)) == sorted(
                matches
            ), (method, row)
            for k in {1, 5, len(matches) + 1}:
                output = run(CLI, "matches", method, panel, length, k).stdout
                assert records(output) == sorted(matches, key=rank)[:k], (method, row, k)

        path = FIXTURES / "panel-64x512.txt"
        expected_moderate = at_least(pairwise_runs(read_panel(path)), 16)
        actual = records(run(CLI, "matches", method, path, 16).stdout)
        assert sorted(actual) == expected_moderate and len(actual) == 3150
    print(f"Verified exact TSV and top K output for both C matchers across {len(cases)} edge cases.")


def check_traces():
    traces = defaultdict(dict)
    for row in read_tsv(EDGE / "prefix-traces.tsv"):
        traces[row["panel"]][row["prefix_end"]] = row["order"], row["adjacent_divergence"]
    for name, expected in traces.items():
        for line in run(CORE, EDGE / f"{name}.txt").stdout.splitlines():
            end, order, divergence = line.split("\t")
            if end in expected:
                assert (order, divergence) == expected.pop(end), (name, end)
        assert not expected, name
    print("Verified all saved PBWT order and divergence traces.")


def check_loader_and_menu():
    manual = FIXTURES / "panel.txt"
    golden = manual.read_bytes()
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "panel with spaces.txt"
        invalid = read_tsv(EDGE / "invalid-panels.tsv")
        for row in invalid:
            path.write_bytes(json.loads(row["input_json"]).encode())
            result = run(CLI, "matches", "pbwt", path, 1, success=False)
            assert "Could not load panel" in result.stderr, row

        expected = sorted(records(run(CLI, "matches", "brute", manual, 2).stdout))
        for data in (golden.rstrip(b"\n"), golden.replace(b"\n", b"\r\n")):
            path.write_bytes(data)
            assert sorted(records(run(CLI, "matches", "pbwt", path, 2).stdout)) == expected

        menu = run(CLI, stdin=f"2\n{path}.missing\n2\n2\n{path}\n0\n2\n\n0\n")
        assert "Could not load panel" in menu.stderr
        assert "Invalid minimum match length" in menu.stdout
        assert f"Loaded {path} (3 rows, 5 markers), L = 2" in menu.stdout
        assert menu.stdout.index("Input haplotypes") < menu.stdout.index("Press Enter to GO")
        assert menu.stdout.index("Press Enter to GO") < menu.stdout.index("Final PBWT order")
        expected_demo = (
            "Input haplotypes (3 rows x 5 markers):\n"
            "row 0: 01011\n"
            "row 1: 01111\n"
            "row 2: 11001\n\n"
            "Press Enter to GO and run PBWT plus brute-force, or type q to cancel: "
            "Final PBWT order after 5 markers (rank -> original row):\n"
            "rank 0 -> row 2: 11001\n"
            "rank 1 -> row 0: 01011\n"
            "rank 2 -> row 1: 01111\n"
        )
        assert expected_demo in menu.stdout
        assert "Timing comparison (one full match pass; excludes loading and output):" in menu.stdout
        assert "Brute force scans row pairs directly" in menu.stdout
        assert re.search(r"^pbwt\t3\t[0-9]+\.[0-9]{9}$", menu.stdout, re.MULTILINE)
        assert re.search(r"^brute\t3\t[0-9]+\.[0-9]{9}$", menu.stdout, re.MULTILINE)
        cancelled = run(CLI, stdin="1\n1\n2\nq\n0\n").stdout
        assert "Input haplotypes (3 rows x 5 markers):" in cancelled
        assert "Press Enter to GO" in cancelled
        assert "Final PBWT order" not in cancelled and "Timing comparison" not in cancelled
        single_marker = run(CLI, stdin="1\n5\n1\n\n0\n").stdout
        assert "Input haplotypes (5 rows x 1 markers):" in single_marker
        assert single_marker.index("Press Enter to GO") < single_marker.index("Final PBWT order")
        assert "Final PBWT order after 1 markers (rank -> original row):" in single_marker
        assert "rank 0 -> row 1: 0\nrank 1 -> row 3: 0\n" in single_marker
        assert re.search(r"^pbwt\t4\t[0-9]+\.[0-9]{9}$", single_marker, re.MULTILINE)
        assert re.search(r"^brute\t4\t[0-9]+\.[0-9]{9}$", single_marker, re.MULTILINE)
        menu = run(CLI, stdin=f"2\n{path}\x00extra\n2\n{path}\n2\n\n0\n")
        assert menu.stdout.count(f"Loaded {path}") == 1
        assert "Enter a nonempty file path" in menu.stdout
        menu = run(CLI, stdin="3\n1\n1\n2\n0\n2\n\n0\n")
        assert "Invalid K" in menu.stdout and f"{HEADER}\n0\t1\t0\t2\n0\t1\t3\t5\n" in menu.stdout
        assert HEADER not in run(CLI, stdin="3\n0\n0\n").stdout
        assert HEADER not in run(CLI, stdin="1\n1\n").stdout
    print(f"Rejected {len(invalid)} malformed panels and checked both menu sources and input retries.")


def check_queries_and_tree():
    manual = FIXTURES / "panel.txt"
    assert records(run(CLI, "nearest", manual, 1, 2).stdout) == [(0, 1, 0, 2)]
    assert records(run(CLI, "nearest", EDGE / "complements.txt", 0).stdout) == []
    run(CLI, "nearest", manual, 3, success=False)
    run(CLI, "matches", "pbwt", manual, 0, success=False)
    run(CLI, "matches", "pbwt", manual, 1, -3, success=False)
    run(CLI, "tree", manual, 0, 6, success=False)
    run(CLI, "tree", manual, 3, 3, success=False)

    tree = run(CLI, "tree", manual).stdout
    assert tree.endswith(
        "merge 0.700000 (3 rows)\n  merge 0.600000 (2 rows)\n    row 0\n    row 1\n  row 2\n"
    ), tree
    window = run(CLI, "tree", manual, 0, 2).stdout
    assert "merge 0.000000 (2 rows)" in window and "[0, 2)" in window
    assert run(CLI, "tree", EDGE / "single-cell.txt").stdout.endswith("row 0\n")
    assert "merge 1.000000 (2 rows)" in run(CLI, "tree", EDGE / "complements.txt").stdout
    identical = run(CLI, "tree", EDGE / "all-one.txt").stdout
    assert set(re.findall(r"merge ([0-9.]+)", identical)) == {"0.000000"}
    assert sorted(map(int, re.findall(r"row (\d+)\n", identical))) == list(
        range(len(read_panel(EDGE / "all-one.txt")))
    )
    print("Checked nearest-match ties and tree construction on four panels and a marker window.")


def check_benchmark():
    output = run(GENERATOR, 20, 128, 2014).stdout
    assert run(GENERATOR, 20, 128, 2014).stdout == output
    assert run(GENERATOR, 20, 128, 2015).stdout != output
    run(GENERATOR, 0, 1, 2014, success=False)
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "synthetic.txt"
        path.write_text(output, encoding="ascii")
        expected = len(at_least(pairwise_runs(read_panel(path)), 16))
        assert run(BENCHMARK, "check", path, 16).stdout == f"Verified {expected} exact match records.\n"
        for method in ("pbwt", "brute"):
            lines = run(BENCHMARK, method, path, 16).stdout.splitlines()
            assert lines[0] == "algorithm\trows\tmarkers\tL\tmatches\tseconds"
            fields = lines[1].split("\t")
            assert fields[:5] == [method, "20", "128", "16", str(expected)]
            assert float(fields[5]) >= 0
    print("Checked reproducible synthetic generation and both benchmark modes.")


if __name__ == "__main__":
    check_matches()
    check_traces()
    check_loader_and_menu()
    check_queries_and_tree()
    check_benchmark()
