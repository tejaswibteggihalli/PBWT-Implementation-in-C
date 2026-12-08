# PBWT code walkthrough

Read this with the source open. The goal is to be able to draw the data on paper, predict what the program will do, and reconstruct the important loops from their invariants. Read each hand trace before running its command. Then try the checkpoints near the end without looking at the answers.

For a short live-demo sequence and a presentation-ready explanation, see the [README demo guide](../README.md#live-demo).

## 1. Get one run working

From the repository root:

```sh
make panel-menu benchmark sample-gen
./build/pbwt matches pbwt tests/fixtures/panel.txt 2
```

For the interactive version, run `./build/pbwt`, choose **1** for a bundled test case, choose **1** for the small panel, and enter **2** for `L`. It displays the input rows and waits at a **GO** prompt. Press Enter to run PBWT, display its final rank-to-row order and matches, and compare one-pass timings with brute force. Type `q` at the prompt to cancel. The timings exclude panel loading and output and are noisy on small fixtures. This walkthrough uses the batch command so the input and output are easy to repeat.

This asks the PBWT matcher for all maximal exact matches at least two markers long. The output is TSV:

```text
row_a	row_b	start	end
0	1	0	2
0	2	1	3
0	1	3	5
```

The test input has three rows and five markers. The file header is `3 5`.

| Haplotype row | Marker 0 | Marker 1 | Marker 2 | Marker 3 | Marker 4 |
|---|---:|---:|---:|---:|---:|
| 0 | 0 | 1 | 0 | 1 | 1 |
| 1 | 0 | 1 | 1 | 1 | 1 |
| 2 | 1 | 1 | 0 | 0 | 1 |

A match is **aligned**. Compare marker 2 with marker 2 in another row. A **maximal** run cannot extend left or right for that pair. For example, rows 0 and 1 match on `[0, 2)` and `[3, 5)`. The first record already covers its single-marker subinterval `[0, 1)`. Several maximal runs can belong to the same pair.

**Read the coordinates carefully.** `[start, end)` includes `start` and excludes `end`, so `[3, 5)` covers markers 3 and 4 and has length `5 - 3 = 2`. In the PBWT code a **prefix end** of 3 means the prefix contains markers 0, 1, and 2. Marker 3 is the one just after that prefix.

### Source order for a first pass

| Open this | Find this first | Question to answer |
|---|---|---|
| [main.c](../src/main.c) | `run_command()`, then `print_matches()` | Where do the inputs go, and who prints the result? |
| [panel.h](../include/panel.h), [panel.c](../src/panel.c) | `HaplotypePanel`, `panel_load()` | Where is an allele stored, and who frees the buffer? |
| [pbwt.h](../include/pbwt.h), [brute_force.c](../bench/brute_force.c) | `PbwtMatchSink`, `brute_force_find_matches()` | When is a run ready to emit? |
| [pbwt.c](../src/pbwt.c), [query.c](../src/query.c) | `pbwt_step()`, `report_matches()`, `report_block()` | How does row order tell us which pairs can match? |
| [top_k.c](../src/top_k.c), [tree.c](../src/tree.c) | `collect_match()`, `record_distance()`, `cluster()` | How can the same match stream serve different features? |
| [benchmark.c](../bench/benchmark.c), [sample_gen.c](../tools/sample_gen.c) | `check_matches()`, `time_matches()`, generator `main()` | How do we make a comparison repeatable and fair? |

## 2. Follow the CLI and the panel loader

### `main.c` and `number.c`

With command-line arguments, `main()` hands off to `run_command()`. For the example above:

```text
argv[0] = ./build/pbwt
argv[1] = matches
argv[2] = pbwt
argv[3] = tests/fixtures/panel.txt
argv[4] = 2
argc    = 5
```

The first branch in `run_command()` validates the argument count before reading the later arguments, uses [`parse_size()`](../src/number.c) to parse `L`, and stores the function `pbwt_find_matches` in the `matcher` variable. The optional sixth argument is `K`. An internal `k` of zero selects full output. A user-supplied `K` must be positive.

With no arguments, `main()` enters the menu's `do ... while` loop. Options 1 and 2 choose a path, and option 3 chooses a path and requests top-K results. The menu uses PBWT for both full and top-K output. In the batch command, you can explicitly choose `pbwt` or `brute`.

- `read_choice()` reads a short menu number and consumes the rest of the line. That is how it detects extra text like `2abc`.
- `read_line()` reads a whole path or numeric input, including spaces inside a path. It consumes overlong or nontext input through the end of the line so the next prompt starts cleanly.
- `read_positive_size()` asks at least once and retries invalid input. It returns zero when input ends. `parse_size()` itself allows zero because zero is a valid row ID or window start.
- Before appending a decimal digit, `parse_size()` checks whether `value * 10 + digit` would exceed `SIZE_MAX`. Check **before** the arithmetic. Unsigned arithmetic can wrap and turn a huge input into a small number.

### `panel.c` and `panel.h`

`HaplotypePanel` holds `row_count`, `site_count`, and a pointer to a flat array of `uint8_t` alleles. A declaration such as `HaplotypePanel panel = {0};` initializes the counts to zero and the pointer to null. Passing `&panel` gives `panel_load()` access to that struct.

The text file is laid out row by row. The parser reads it in that order and writes each allele into its column-major location:

```c
panel->alleles[site * rows + row] = (uint8_t)(ch - '0');
```

`ch - '0'` converts the character `'0'` or `'1'` to the numeric value 0 or 1. Each marker occupies a block of `rows` entries. For the example panel:

```text
marker:        0       1       2       3       4
alleles:    [0 0 1 | 1 1 1 | 0 1 0 | 1 1 0 | 1 1 1]
index:       0 1 2   3 4 5   6 7 8   9 10 11 12 13 14
```

Marker 2 starts at index 6. Row 1 at that marker is at index 7, and its allele is 1. In PBWT, `panel->alleles + site * rows` gives the address of one entire marker column. From that pointer, `column[row]` is the desired allele.

Read `panel_load()` as an ownership transfer. It opens the file, reads into a local `loaded` struct, closes the file, and copies the completed struct to `*panel` on success. That copy transfers the buffer pointer to the caller, who can now use the original allocated allele bytes. On failure the temporary buffer is freed and the caller's struct is left alone. After a successful load, `main.c` or the benchmark calls `free(panel.alleles)`. The older `panel_read()` wraps the same loader and exits on failure. The current CLI calls `panel_load()` so the menu can show the error and continue.

The loader checks that each dimension is positive, that their product fits, and that the data has exactly the declared rows and markers. It accepts LF and CRLF line endings and allows the last row to end at EOF. Reading one allele at a time preserves row boundaries. Scanning integers with `fscanf()` would skip newlines and could slide a missing digit from the next row into the wrong place.

> **Pause and predict.** What would your check for allocation overflow be if the panel had `rows` rows and `sites` markers? Why must you check for zero sites before dividing?

## 3. Understand the callback through brute force

The interface in [pbwt.h](../include/pbwt.h) lets the two algorithms hand results to the same callers. The key types are:

```c
typedef struct {
    size_t row_a, row_b, start, end;
} PbwtMatch;

typedef bool (*PbwtMatchSink)(const PbwtMatch *match, void *context);
```

Read the second line as “`PbwtMatchSink` is a pointer to a function that takes a match and a context pointer and returns a Boolean.” The **matcher** answers how we find the record. The **sink** answers what we do with the record. The caller chooses both. For example, `print_matches()` can call:

```c
matcher(panel, length, print_match, stdout);
```

Here `print_match` is a function passed as an argument, and `stdout` is its context. Inside the callback, `FILE *output = context;` recovers that pointer. The benchmark count callback instead receives a `size_t *`. The matcher simply forwards the pointer.

The match pointer is valid **during that callback**. `emit_match()` in `query.c` makes a local `PbwtMatch` and passes its address to the sink. To keep the result after the callback, copy the struct with `*match`, as the heap does. The Boolean return is part of the contract. Returning `false` stops the matcher, which returns `PBWT_STOPPED`.

### Reconstruct the pair scan

Open [brute_force.c](../bench/brute_force.c). The outer loops visit `(0, 1)`, `(0, 2)`, and `(1, 2)`. Starting the inner row at `row_a + 1` covers every unordered pair exactly once.

The innermost loop tracks `start`. The invariant is **all markers in `[start, site)` agree for the current pair**. When the current alleles agree, move to the next marker. At a mismatch, `site` is the exclusive end of the run. If `site - start >= L`, emit it. Then set `start = site + 1` to begin after the mismatching marker. If fewer than `L` markers remain, the loop can stop for that pair.

The loop also reaches a final iteration where `site == sites`. It skips the allele read and closes a run at the panel boundary. For rows 0 and 1, this is how `[3, 5)` gets emitted even though there is no marker 5 to compare.

Try sorting both outputs. A successful diff prints nothing:

```bash
diff -u \
  <(./build/pbwt matches pbwt tests/fixtures/panel.txt 2 | sort) \
  <(./build/pbwt matches brute tests/fixtures/panel.txt 2 | sort)
```

> **Rebuild from memory.** Write the two row loops and the marker loop in pseudocode. Show both ways a run can end, including the case where the final two alleles match.

## 4. Derive the PBWT update before reading the query code

The two arrays in [pbwt_internal.h](../src/pbwt_internal.h) describe one prefix boundary:

- `order[rank]` gives the original row ID at that rank. A **rank** is a place in the current sorted order and can change at every marker.
- `divergence[rank]` gives the starting marker of the common suffix between `order[rank - 1]` and `order[rank]`. This applies for `rank > 0`. Rank 0 has no left neighbor and its divergence is a sentinel.

At prefix end `k`, imagine reversing each row's first `k` bits and sorting those strings. For `k = 3`, the reversed strings are `010` for row 0, `110` for row 1, and `011` for row 2. Sorting gives `[0, 2, 1]`. The useful property is that **rows with the same suffix sit together**. Reversing turns a shared suffix into a shared prefix of the sort key.

### Why stable partition gives the next order

To extend a prefix by one marker, the new reversed string begins with the new allele and then contains the old reversed string. Thus the new first bit decides whether the row goes in the zero or one group. Within either group, the old order already sorts the remaining bits. Preserve that order in each group. This is a **stable partition** and takes two linear passes in `pbwt_step()`:

1. Count zeros to find the starting index of the one group.
2. Walk `current.order` once. Place each row at `position[allele]`, then advance that group's write position.

```c
size_t position[2] = {0, zeros};
/* Inside the loop, after getting the row's allele */
size_t target = position[allele]++;
next.order[target] = row;
```

Notice that `alleles[row]` uses the original row ID from `current.order[rank]`. Reading `alleles[rank]` would silently break as soon as the order changes.

### Why the maximum divergence matters

At prefix end `k`, take two rows at ranks `p < q`. To move from rank `p` to rank `q`, you cross the adjacent boundaries `d[p+1]` through `d[q]`. The largest start among those boundaries is the point from which **every** adjacent pair agrees through the end of the prefix. It is also the start for the two endpoint rows. If the endpoints agreed on any longer suffix, every row between them would share it because they are sorted by reversed prefix.

```text
start for ranks p and q = max(d[p+1], ..., d[q])
length                 = k - start
```

In the update, two rows can become neighbors within the zero group even though one or more rows were between them in the old order. Therefore their new divergence is the maximum of the old boundaries they crossed. `pbwt_step()` keeps **one running maximum for each allele**. Every old boundary updates both maxima, because a future pair in either group may cross it. When the current row is placed, write its group's maximum to `next.divergence[target]`, then reset only that group's maximum to zero.

The first row of each group starts with divergence `site + 1`. For the first zero-group row that is the rank-0 sentinel. If both groups are present, the first row of the one group follows a zero row, and their current bits disagree. Their common suffix has length zero, so its start is the new prefix end.

### Trace marker 2 all the way through `pbwt_step()`

Before reading marker 2, the prefix end is 2. Current order is `[0, 1, 2]` and the old divergence values are `[2, 0, 1]`, including the sentinel at rank 0. The marker's alleles in original row order are `[0, 1, 0]`. There are two zeros, so the write positions start at `[0, 2]` and the running maxima start at `[3, 3]`.

| Old rank and row | Old boundary | Allele | Target in new order | Divergence written | Running maxima after placement |
|---|---:|---:|---:|---:|---|
| Rank 0, row 0 | 2 | 0 | 0 | 3 | `[0, 3]` |
| Rank 1, row 1 | 0 | 1 | 2 | 3 | `[0, 0]` |
| Rank 2, row 2 | 1 | 0 | 1 | 1 | `[0, 1]` |

Result: order `[0, 2, 1]`, divergence `[3, 1, 3]` including the sentinel. Row 0 and row 2 share `[1, 3)`, while row 2 and row 1 share an empty suffix at this boundary.

You can print the complete trace using the existing test executable. It omits the rank-0 sentinel.

```sh
make build/check-core
./build/check-core tests/fixtures/panel.txt
```

| Prefix end | Order | Adjacent divergences |
|---:|---|---|
| 0 | `0,1,2` | `0,0` |
| 1 | `0,1,2` | `0,1` |
| 2 | `0,1,2` | `0,1` |
| 3 | `0,2,1` | `1,3` |
| 4 | `2,0,1` | `4,3` |
| 5 | `2,0,1` | `4,3` |

> **Rebuild from memory.** Start with current order, one column, and the count of zeros. Write the position update. Then add the two divergence accumulators and explain when each gets reset.

## 5. Turn PBWT state into match records

Open [query.c](../src/query.c). Read the three functions below in order. They answer different questions.

### `pbwt_find_matches()` moves from marker to marker

After validating the panel and callback, it allocates one block with room for four arrays of length `rows`. The arrays are current order, current divergence, next order, and next divergence. At the empty prefix, current order is `0, 1, ...` and all divergence values are zero. Each iteration calls `pbwt_step()`, swaps the current and next pointer pairs, and considers matches at the new prefix end. Swapping lets the next iteration reuse the old arrays without copying their contents.

After processing marker `site`, `end = site + 1`. The pointer `next_alleles` refers to marker `end` when one exists. At the last marker it is null. The first possible reporting boundary is `end >= L`, which also makes `end - L` safe with unsigned indices.

### `report_matches()` finds the candidate blocks

A neighboring pair shares a suffix of at least `L` when:

```text
end - divergence >= L
divergence <= end - L
```

Walk the adjacent boundaries and cut the order wherever a divergence exceeds `end - L`. Each resulting block shares the last `L` markers. The block indices `first` and `last` are ranks, and `last` is exclusive.

At end 3 and `L = 2`, the cutoff is 1. In order `[0, 2, 1]`, divergence 1 joins rows 0 and 2, and divergence 3 separates row 1. The candidate block has ranks `[0, 2)`, containing rows 0 and 2.

### `report_block()` emits runs at their right boundary

Inside a block, the shared suffix tells us a run is long enough. To be maximal, the run also has to **stop here**. There are two cases.

- **There is a next marker.** Emit pairs whose next alleles differ. Pairs with equal next alleles can extend. A block with all equal next alleles can be skipped entirely.
- **This is the final boundary.** Emit every unordered pair in the block by scanning only to the right of each rank.

For a mixed block, the code starts scans only from rows in the smaller next-allele group and looks in both rank directions. It updates a running maximum divergence as it crosses each boundary. When it sees a row from the opposite group, that maximum is the pair's match start. Each eligible pair has exactly one endpoint in the chosen group, so it gets emitted once. In a tie, the zero group is chosen.

Follow the complete example at `L = 2`:

| Prefix end | Candidate pair and suffix | What happens |
|---:|---|---|
| 2 | Rows 0 and 1 share `[0, 2)`. | Their bits at marker 2 differ. Emit `(0, 1, 0, 2)`. |
| 3 | Rows 0 and 2 share `[1, 3)`. | Their bits at marker 3 differ. Emit `(0, 2, 1, 3)`. |
| 4 | The longest shared suffix is one marker. | No block of size two qualifies. |
| 5 | Rows 0 and 1 share `[3, 5)`. | This is the final boundary. Emit `(0, 1, 3, 5)`. |

`emit_match()` converts the PBWT ranks back to original row IDs, puts the smaller ID first, then calls the sink. That is why a change in PBWT row order never changes the meaning of a row ID in the output.

**Why this can be faster.** Brute force can inspect every marker for every pair, which is `O(M²N)` time for `M` rows and `N` markers. PBWT builds and scans its state in `O(MN)` time. In a mixed block with `a` zero rows and `b` one rows, it scans from `min(a, b)` rows, with at most `a + b` work per scan and `a × b` eligible outputs. Since `a + b <= 2 × max(a, b)`, that scanning work is proportional to the output. At the last marker, every pair scanned is an output. The total is `O(MN + R)` for `R` emitted records, with `O(M)` working storage outside the input and any memory the sink uses.

## 6. Follow the three ways matches get reused

### Full output and nearest match in `main.c`

`print_match()` writes a single TSV line. For a full listing, the matcher calls it directly for each record. `keep_nearest()` instead checks whether the pair contains the requested row and retains one best record. It prefers a longer run, then the smaller partner row ID, then the earlier start. “Nearest” here means the best aligned run involving a particular row. The code gets it by filtering the stream of pairwise results in the callback.

```sh
./build/pbwt nearest tests/fixtures/panel.txt 0 2
```

Expect `(0, 1, 0, 2)`. Three records involve row 0 and tie on length. Row 1 wins as the smaller partner ID, then start 0 wins over start 3. A valid query with no qualifying match prints the TSV header alone.

### Top K with the binary min-heap in `top_k.c`

Look at [top_k.h](../include/top_k.h) first. `PbwtMatcher` is a pointer to a function with the parameters both matchers share. That means `top_k_find_matches()` can run either algorithm without duplicating heap code. Notice the two callbacks:

```text
matcher → collect_match → heap
finished heap → caller's sink → output
```

Inside [top_k.c](../src/top_k.c), the heap array stores at most `K` records. The **weakest retained record** is at index 0. The parent of index `i > 0` is `(i - 1) / 2`, and its children are `2*i + 1` and `2*i + 2` when they fit. Each parent ranks at most as strong as its children. The whole array therefore needs sorting for a strongest-first display, even though the weakest record is always immediately available.

- While there is room, copy the incoming match to the next free slot and use `sift_up()` to restore the heap order.
- Once full, compare the incoming match with the root. If it is stronger, replace the root and use `sift_down()`. Otherwise keep the current records.
- `grow_heap()` increases capacity as needed, bounded by `K` and the maximum safe allocation size. This lets a huge positive `K` work on a panel with very few results.
- At the end, the wrapper sorts the retained records weakest first, then emits them in reverse. Ties favor smaller row IDs and then smaller starts. When the lengths and starts are the same, the ends are necessarily the same.

Try walking the example in **PBWT emission order** with `K = 2`:

| Incoming record | Heap contents after processing, weakest first for this example |
|---|---|
| `(0, 1, 0, 2)` | `(0, 1, 0, 2)` |
| `(0, 2, 1, 3)` | `(0, 2, 1, 3)`, `(0, 1, 0, 2)` |
| `(0, 1, 3, 5)` | `(0, 1, 3, 5)`, `(0, 1, 0, 2)` |

All three lengths are two. The third record replaces the root because its partner row is 1, which beats row 2 at equal lengths. Output reverses the final order:

```sh
./build/pbwt matches pbwt tests/fixtures/panel.txt 2 2
```

Heap selection uses at most `O(K)` extra storage and at most logarithmic work for a retained insertion or replacement. Each emitted record still reaches the selection callback, so `K` limits retained results and output.

### Haplotype tree with average linkage in `tree.c`

Open [tree.c](../src/tree.c) and follow `haplotype_tree_write()` → `record_distance()` → `cluster()` → `print_node()`.

1. **Take a window.** If the command requests `[start, end)`, the code builds a small `HaplotypePanel` struct whose allele pointer begins at `panel->alleles + start * rows`. That pointer borrows the original storage. Column-major layout makes the selected columns contiguous, so no copy is needed. Free only the original panel buffer when you are done.
2. **Build a distance matrix.** Call PBWT with `L = 1` so every nonempty run in the window reaches the callback. Start each pair at distance 1 and retain its smallest observed distance, `1 - run_length / window_length`. A smaller distance represents a longer run. Store both `d[a,b]` and `d[b,a]`.
3. **Merge the closest active pair.** Initially, each row has its own active slot and one leaf node. When two clusters merge, create a node with the two child IDs, the distance, and their combined row count. `active[left]` keeps the new node ID. `active[right] = SIZE_MAX` retires the other slot.
4. **Update the remaining distances.** Average linkage averages the distances across all pairs of rows in the two clusters. If you merge `A` and `B`, the new distance to `C` is `(|A| × d(A,C) + |B| × d(B,C)) / (|A| + |B|)`. The weights ensure that each original row contributes equally.
5. **Print the tree.** Leaves have size 1 and print their original row ID. A merge node prints its distance and recursively visits both children. With `M` leaves and `M-1` merges, there are `2*M-1` nodes and the last one is the root.

For the full five-marker window, the longest runs for `(0,1)`, `(0,2)`, and `(1,2)` are 2, 2, and 1. The distances are 0.6, 0.6, and 0.8. The loop encounters `(0,1)` first among the tied closest pairs and merges it. The next distance is `(0.6 + 0.8) / 2 = 0.7`.

```sh
./build/pbwt tree tests/fixtures/panel.txt 0 5
```

```text
Haplotype similarity in markers [0, 5)
Distance = 1 - longest exact run / window length
merge 0.700000 (3 rows)
  merge 0.600000 (2 rows)
    row 0
    row 1
  row 2
```

This is a tree of similarity under the chosen score. The implementation scans the active distance matrix to choose each merge, so clustering takes `O(M³)` time and `O(M²)` space. Use a small panel for the tree.

## 7. Understand the benchmark, generator, and build

### Correctness and timing are two different runs

[benchmark.c](../bench/benchmark.c) uses a growable `MatchList` in `check_matches()`. Its callback appends each record by value. When the array fills, capacity grows using `realloc()`. The return value goes into a temporary pointer so a failed allocation leaves the old pointer available for cleanup. The driver sorts both lists by the same four fields and compares each record. Two matchers can report the same count while producing different intervals, so count equality alone cannot prove exact agreement.

```sh
./build/benchmark check tests/fixtures/panel-64x512.txt 16
```

Expect `Verified 3150 exact match records.` In the `pbwt` and `brute` timing modes, the callback increments a counter instead of retaining all the matches. The timer uses `CLOCK_MONOTONIC` and starts after loading the file. It covers the complete matcher call, including the PBWT sweep, and stops before the summary is printed.

```sh
/usr/bin/time -f 'peak_rss_kib=%M' ./build/benchmark pbwt tests/fixtures/panel-64x512.txt 16
/usr/bin/time -f 'peak_rss_kib=%M' ./build/benchmark brute tests/fixtures/panel-64x512.txt 16
```

The matcher time excludes panel loading. Peak RSS measures the **whole process**, including the panel and runtime overhead. On the recorded 50,000-row panel the timed runs agreed on total count. The report records exact-record comparison on the smaller scaling panels and the moderate fixture. [Benchmark report](../report/benchmark.txt)

### Generate another small panel

[tools/sample_gen.c](../tools/sample_gen.c) generates eight binary ancestor rows using a seeded pseudorandom generator. For each output row and each block of 64 markers, it picks an ancestor and copies its bits with occasional flips of about 2%. The same dimensions and seed give the same file.

```sh
./build/sample-gen 20 128 2014 > build/study-panel.txt
./build/benchmark check build/study-panel.txt 16
```

The bundled `64 × 512` fixture came from a separate Python generator. The C generator is what the scaling report uses.

### What Make does here

The [Makefile](../Makefile) builds four executables. `panel-menu` builds `build/pbwt`, `benchmark` builds `build/benchmark`, and `sample-gen` builds `build/sample-gen`. The test target also builds `build/check-core`. Each command compiles the relevant `.c` files and links them into one executable. The `-I` flags tell the compiler where to find headers. The headers describe types and function signatures, and their presence in the prerequisites makes header edits trigger a rebuild.

To see the compiler command Make would run without building, use:

```sh
make -nB panel-menu
```

## 8. Use the tests to find where a bug lives

```sh
make test
make format-check
```

| Test file | What to look at if it fails |
|---|---|
| [check_fixtures.py](../tests/check_fixtures.py) | The expected data and the independent Python references. One scans pairs directly, and the other derives each PBWT order by literally sorting reversed prefixes. |
| [check_core.c](../tests/check_core.c) | The C matcher logic or callback contract. It compares both C matchers over 19,800 exhaustive panel-and-threshold combinations and additional seeded panels. |
| [check_cli.py](../tests/check_cli.py) | Saved order and divergence traces, parsing, TSV output, heap ranking, nearest matches, trees, or benchmark and generator integration. |

When debugging, start by finding **the first wrong prefix** in the trace. If the order or divergence is already wrong, look in `pbwt_step()`. If the arrays are right and a run is absent, check its block threshold, the next allele, and the final-marker condition in `query.c`. If full results are right and top K is wrong, trace the comparator and root replacement in `top_k.c`.

### Try a case you made yourself

Create two identical rows. Predict one full-panel match and a tree merge distance of zero.

```sh
printf '2 4\n1010\n1010\n' > build/study-identical.txt
./build/pbwt matches pbwt build/study-identical.txt 2
./build/pbwt tree build/study-identical.txt
```

Now flip the final bit in the second row and predict the new exclusive end and merge distance before running it. This one edit moves the match from the final-boundary case to the next-allele mismatch case.

## 9. Explain it back without the guide

1. Where is the allele at marker 2 and row 1 in the sample's flat array? What must you check before allocating the array?
2. Why does the brute-force scan need to consider `site == sites`? What happens if you emit a run as soon as its length reaches `L`?
3. Starting at prefix end 2, which rows go into the zero group when you process marker 2? Why does their order within that group stay the same?
4. At prefix end 3, what is the pairwise divergence start for rows 0 and 1, which are separated by row 2 in PBWT order? Does that pair qualify at `L = 2` at this boundary?
5. What should happen to a block whose next alleles are all zero? What changes when there is no next marker?
6. Why copy a `PbwtMatch` in the heap callback? Why is the weakest result at the root?
7. If a cluster with two rows is at distance 0.6 from a third cluster, and a cluster with one row is at distance 0.9 from it, what is the new weighted distance after merging the first two clusters?
8. What can match counts tell you about correctness? What exactly does the sorted comparison establish?

<details>
<summary>Answers to check after trying</summary>

1. `2 * 3 + 1 = 7`, with allele 1. Validate positive dimensions and check `rows <= SIZE_MAX / sites` before multiplying.
2. It closes an open run at EOF. Emitting at length `L` can report a prefix of a longer run or report the wrong exclusive end.
3. At marker 2, rows 0 and 2 are in the zero group. Row 1 is in the one group. Rows 0 and 2 retain their relative order because the old reversed prefixes already decide the ordering within the new group.
4. The intervening starts are 1 and 3, so the maximum is 3. The common suffix is empty at prefix end 3 and the pair does not qualify there.
5. Every pair in the all-zero block can extend, so nothing ends there. At the final boundary, every pair in a qualifying block ends and is emitted once.
6. The callback's pointer is temporary. The heap needs its own copy. With the weakest candidate at the root, a better incoming record can replace exactly the record that should be dropped.
7. `(2 × 0.6 + 1 × 0.9) / 3 = 0.7`.
8. Different counts prove a disagreement. Equal counts alone give no assurance about the coordinates. Sorting and comparing all four fields checks that the emitted records agree, including repeated records if present.

</details>

For a final check, close the guide and sketch five pieces in pseudocode: the column-major loader, the brute-force run scan, the stable PBWT update, the block reporting step, and the heap callback. Then use the three-row example to explain the tree and why the benchmark compares exact records before measuring performance.
