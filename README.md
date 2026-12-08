# PBWT-Implementation-in-C: Developer 1 Contribution

> **RV College of Engineering®**  
> **Course:** Data Structures and Applications (IS233AI / CD343AI) — PBL Project  
> **Project:** Fast Similarity Matching over Binary Strings: A Positional Burrows–Wheeler Transform Implementation  
> **Developer 1 (This Repository):** PBWT Core Transform (`src/pbwt.c`), Divergence Sweeps, Range-Maximum Segment Tree Query Engine (`src/query.c`), Internal State (`src/pbwt_internal.h`), Standalone Verification Demo (`demo/demo.c`), and Independent Brute-Force Oracle Test Suite (`tests/test_pbwt.c`).  
> **Developer 2 (Teammate):** Input Panel Loader (`src/panel.c`), CLI Entry Point (`src/main.c`), Benchmark Harness (`bench/`), and Evaluation Report (`report/`).

The CLI uses the positional Burrows–Wheeler transform (PBWT) and its divergence array to report maximal exact matches between haplotypes. It also supports nearest matches, top-`K` matches, and a similarity tree. The [benchmark report](report/benchmark.txt) compares PBWT output, runtime, and peak memory with an independent brute-force matcher. [Durbin’s PBWT paper](https://doi.org/10.1093/bioinformatics/btu014)

## 1. Project Goal & What It Finds

For a hands-on tour of the implementation, see the [code walkthrough](docs/code-walkthrough.md).

```text
├── include/                Shared panel and match interfaces
├── src/
│   ├── main.c              Interactive menu and batch commands
│   ├── number.c            Parse numeric CLI arguments
│   ├── panel.c             Read and validate the normalized panel
│   ├── pbwt.c              Update PBWT order and divergence at each marker
│   ├── pbwt_internal.h     PBWT state and marker-update interface
│   ├── query.c             Emit exact match intervals
│   ├── top_k.c             Keep the longest matches in a binary min-heap
│   └── tree.c              Build and print the average-linkage tree
├── bench/                  Independent brute-force scanner and benchmark driver
├── tools/                  Seeded synthetic panel generator
├── tests/                  Regression checks and expected results
├── docs/                   Hands-on code walkthrough
├── report/                 Benchmark results and reproduction commands
├── .clang-format
└── Makefile
```

## Implemented features

- **PBWT construction and divergence tracking:** stable-partition the haplotype order at each marker and track shared suffix starts.
- **Exact and nearest matching:** report maximal aligned runs using zero-based, half-open marker intervals.
- **Top-`K` matching:** retain the longest qualifying matches in a bounded binary min-heap.
- **Independent brute-force reference:** compare match output and measure runtime against PBWT.
- **Similarity tree:** cluster rows by average linkage over their longest shared runs in a selected marker window.

### Option B: Direct GCC / MinGW Compilation (No CMake Required)

For changes to either matcher, run `make test` and `make format-check` before merging. The suite compares both matchers against the same expected records. Recheck exact output before recording new benchmark results.

# 3. Compile the comprehensive test suite
gcc -std=c11 -Wall -Wextra -Wpedantic -O2 -Iinclude -Isrc src/pbwt.c src/query.c tests/test_pbwt.c -o pbwt_test.exe

| Module | Data structure | What it stores |
| --- | --- | --- |
| Panel loader | `HaplotypePanel` with a contiguous, column-major `uint8_t` array | The row and marker counts and the binary alleles. Each marker occupies a contiguous slice. |
| PBWT order and divergence | Two pairs of reusable `size_t` arrays for the current and next marker | `order[i]` maps a PBWT rank to the original panel row. `divergence[i]` stores the start of that row's common suffix with the previous row for `i > 0`. Swapping buffers keeps the working arrays at `O(M)` space for `M` haplotypes. |
| Exact-match reporting | `PbwtMatch` record and `PbwtMatchSink` callback | The two original row IDs and the `[start, end)` interval. Emit one record at a time to the CLI or benchmark. |
| Brute-force matcher and benchmark | A run-start index for the current pair, a growable array of `PbwtMatch` records for correctness checks, and a scalar count for timed runs | Scan each pair independently. Sort and compare stored intervals on small panels. Count emitted records during performance measurements. |
| Top-K matches | Binary min-heap | Retains up to `K` matches with the weakest candidate at the root. |
| Similarity tree | Distance matrix and binary tree | Stores cluster distances and one node per merge with child IDs, merge distance, and cluster size. |

## Live demo

From the repository root, build and start the interactive program:

```sh
make panel-menu
./build/pbwt
```

For the small, easy-to-explain example, choose **1** (bundled test case), **1** (small panel), then enter **2** for the minimum match length. The menu first displays the selected haplotypes:

```text
Input haplotypes (3 rows x 5 markers):
row 0: 01011
row 1: 01111
row 2: 11001
```

The program pauses here. Press **Enter** at the `GO` prompt to start processing, or type `q` to cancel. The sorted order, matches, and timing comparison do not appear until you press Enter.

After processing all markers, it prints the final PBWT order. The rank is the sorted position; the row number points back to the original input:

```text
Final PBWT order after 5 markers (rank -> original row):
rank 0 -> row 2: 11001
rank 1 -> row 0: 01011
rank 2 -> row 1: 01111
```

This is the PBWT ordering, not a renumbering of the input rows. The menu then prints the matches:

```text
row_a	row_b	start	end
0	1	0	2
0	2	1	3
0	1	3	5
```

Each row reports a pair of haplotypes and a zero-based, half-open marker interval. For example, `0  1  0  2` means haplotypes 0 and 1 match at markers 0 and 1; the match length is `2 - 0 = 2`. The interval `[3, 5)` similarly means markers 3 and 4. A match is maximal when it cannot be extended at either end for that pair.

Finally, the menu times one full match pass with each matcher using the same panel and `L`. PBWT builds the order shown above; brute force scans the row pairs directly and does not reorder the panel. The displayed table includes the number of records and elapsed seconds, but excludes panel loading and output. It is a single run, so small-panel timings can be noisy. In top-`K` mode, this comparison still times the full match search, not just the `K` records printed.

To show the top two matches instead, choose **3** in the main menu, then **1** for the bundled panel, and enter **2** for both the minimum length and `K`. Press Enter at the GO prompt to run the algorithms. For a repeatable, non-interactive demo, run:

```sh
./build/pbwt matches pbwt tests/fixtures/panel.txt 2
./build/pbwt matches pbwt tests/fixtures/panel.txt 2 2
```

### Suggested explanation

> “Each row is a haplotype, and each column is an aligned marker. PBWT processes the markers from left to right, keeping rows ordered by their reversed prefixes. At each marker it stably groups rows by allele, while a divergence array tracks where neighboring rows' shared suffixes begin. The matcher uses that ordering and divergence information to find every maximal shared run of at least the requested length. It reports row IDs and marker intervals; the end coordinate is excluded, so subtracting start from end gives the match length.”

If asked how you checked the result, run the independent pairwise reference on the same panel:

```sh
./build/pbwt matches brute tests/fixtures/panel.txt 2
```

For a step-by-step trace of the sample and source code, continue with the [code walkthrough](docs/code-walkthrough.md). Run `make test` to execute the regression suite.

## Build and run

### Requirements

- A C11-compatible compiler (for example, GCC or Clang) and GNU Make.
- Python 3 to run the fixture and CLI regression tests.
- `clang-format` to run formatting checks.
- GNU `time` is only needed for the peak-memory benchmark example.

From the repository root, run:

```sh
make panel-menu
./build/pbwt
```

Run the program from the repository root so the bundled fixture paths resolve. Choose a local file by entering its path, or pick one of the bundled test panels by number. Enter a positive minimum match length `L`. The interactive flow displays the original haplotypes, waits for Enter at the GO prompt, then prints the final PBWT order, matches, and PBWT-versus-brute timings. Type `q` at the GO prompt to cancel the run.

Choose **3. Find the top K matches** to limit the output. The CLI prints up to `K` matches as TSV, longest first, with ties ordered by `(row_a, row_b, start, end)`. Try bundled case **1** with `L = 2` and `K = 2`.

Use the batch commands for scripts. The match and nearest commands write plain TSV. In `matches`, omit `K` to stream all qualifying records in the selected matcher's emission order. The `nearest` command defaults to `L = 1` and prints the longest match involving the given zero-based row. When lengths tie, it prefers the smaller partner row, then the earlier start. A search with no qualifying matches prints just the TSV header.

```text
./build/pbwt matches pbwt|brute PANEL L [K]
./build/pbwt nearest PANEL ROW [L]
./build/pbwt tree PANEL [START END]
```

```sh
./build/pbwt matches pbwt tests/fixtures/panel.txt 2
./build/pbwt matches brute tests/fixtures/panel.txt 2 2
./build/pbwt nearest tests/fixtures/panel.txt 0 2
./build/pbwt tree tests/fixtures/panel.txt 0 5
```

## Input and match API

- A panel file starts with `M N` for the positive haplotype and marker counts, followed by `M` lines of exactly `N` characters (`0` or `1`). The parser accepts LF and CRLF line endings and allows EOF after the final allele. For haplotype data, each row represents one chromosome copy and the columns are aligned markers in order.
- The CLI reads this normalized binary text format and reports numeric row and marker indices. If you prepare a panel from VCF, perform the conversion separately and keep any sample and position mappings as companion files.
- `panel_load(&panel, path)` validates the file and loads the alleles in column-major order. Read an allele with `panel.alleles[site * panel.row_count + row]`. After a successful load, the caller releases the buffer with `free(panel.alleles)`.
- `pbwt_find_matches()` and `brute_force_find_matches()` take the same panel, positive minimum length `L`, and callback. Each emits every pair's maximal exact match of at least `L` markers once, with `row_a < row_b` and a zero-based, half-open interval `[start, end)`. A maximal run stops at a mismatch or panel boundary. Length is `end - start`. The CLI TSV uses `row_a`, `row_b`, `start`, and `end`, with the length directly recoverable from those columns.
- At prefix end `k`, the PBWT **divergence array** stores the start `d[i]` of the longest common suffix for adjacent rows in PBWT order. The suffix length is `k - d[i]`. The query module uses the order and divergence updates to report all qualifying pairwise runs, including runs ending at the final marker. [Durbin's PBWT paper](https://doi.org/10.1093/bioinformatics/btu014)

```text
3 5
01011
01111
11001
```

---

## 3. Walkthrough of the Three-Row Fixture

Run `make test` to check the C implementations against the independent Python references and saved traces. The suite covers 19,800 exhaustive panel-and-threshold combinations, 256 seeded panels, 85 named matching cases, and 22 malformed panels. The [testing procedure](tests/testing-procedure.txt) describes the suite and how to reproduce a single case.

## Mandatory benchmark

First compare sorted match records on the same panel at the same `L`. Then time each matcher in a separate process using a counting callback. Timing includes PBWT construction and match reporting and excludes file loading, sorting, and TSV output. GNU `time` measures peak memory for the whole process. See the [measured results](report/benchmark.txt) for all three scaling panels.

```sh
make benchmark sample-gen
./build/benchmark check tests/fixtures/panel-64x512.txt 16
/usr/bin/time -f 'peak_rss_kib=%M' ./build/benchmark pbwt tests/fixtures/panel-64x512.txt 16
/usr/bin/time -f 'peak_rss_kib=%M' ./build/benchmark brute tests/fixtures/panel-64x512.txt 16
```

## RVCE CSE coursework extensions

### Full Output for the 3-Row Fixture ($L = 2$):
- Boundary $k = 2$: Row 0 and Row 1 match on `[0, 2)` and mismatch at column 2 $\rightarrow$ emits `(0, 1, 0, 2)`.
- Boundary $k = 3$: Row 0 and Row 2 match on `[1, 3)` and mismatch at column 3 $\rightarrow$ emits `(0, 2, 1, 3)`.
- Boundary $k = 5$ (final $N$): Row 0 and Row 1 match on `[3, 5)` and reach the end of panel $\rightarrow$ emits `(0, 1, 3, 5)`.

**Implemented extension: top `K` matches with a binary min-heap.** Both matchers use the same heap and tie-breaker. The test suite compares the heap output with the first `K` records of the sorted reference output. The additional ideas below are optional exercises.

| Coursework topic | Where it fits in this project | Source to learn from |
| --- | --- | --- |
| **Binary heap and priority queue** · IS233AI IV | Keep the longest `K` emitted matches in a bounded min-heap. For `R` emitted records, selection uses `O(R log(K + 1))` time and `O(K)` extra space. | [Open Data Structures, ch. 10](https://opendatastructures.org/ods-cpp/10_Heaps.html) |
| **Counting sort and stable partition** · CD343AI III | In the core PBWT step, group haplotype row IDs by the current `0` or `1` allele while preserving their previous order within each group. Trace one marker and compare with sorting reversed prefixes directly. | [MIT 6.006, lecture 7](https://ocw.mit.edu/courses/6-006-introduction-to-algorithms-fall-2011/pages/lecture-notes/) · [Durbin, Algorithm 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC3998136/) |
| **Dynamic arrays, recursion, and merge sort** · IS233AI I–II, CD343AI II | The correctness checker grows a match array and sorts it by `(row_a, row_b, start, end)` with C library `qsort()`. A custom recursive merge sort is an optional exercise. | [Open Data Structures, ch. 2](https://opendatastructures.org/ods-cpp/2_Array_Based_Lists.html) · [MIT 6.006, lecture 3](https://ocw.mit.edu/courses/6-006-introduction-to-algorithms-fall-2011/pages/lecture-notes/) |
| **Hash table and collision resolution** · IS233AI V | Map `(sample_id, haplotype_copy)` to a row so users can query by sample name. Test duplicate keys and collisions, and compare lookup with a linear scan of the metadata. | [Open Data Structures, ch. 5](https://opendatastructures.org/ods-cpp/5_Hash_Tables.html) · [MIT 6.006, lectures 8–10](https://ocw.mit.edu/courses/6-006-introduction-to-algorithms-fall-2011/pages/lecture-notes/) |
| **Adjacency lists, linked lists, stacks, and queues** · IS233AI I–III/V, CD343AI II | Build a small undirected similarity graph with one vertex per haplotype and an edge for each pair with a qualifying match in one window. Store neighbors in linked adjacency lists. Use a stack for iterative DFS or a circular queue for BFS to find connected components. | [Array stacks and queues](https://opendatastructures.org/ods-cpp/2_Array_Based_Lists.html) · [Linked lists](https://opendatastructures.org/ods-cpp/3_Linked_Lists.html) · [Graph traversals](https://opendatastructures.org/ods-cpp/12_Graphs.html) |
| **Greedy algorithms and Prim’s algorithm** · CD343AI IV | Weight each similarity-graph edge by `1 - longest_match / window_length`. Run Prim’s algorithm per connected component to draw a minimum spanning forest. The edges summarize similarity in that window. | [MIT 6.046J, lecture 12](https://live.ocw.mit.edu/courses/6-046j-design-and-analysis-of-algorithms-spring-2015/pages/lecture-notes/) |
| **Binary search and AVL trees** · IS233AI I/V | Use binary search on sorted marker positions to map a genomic window to panel columns. As a separate exercise, index incrementally added match records in an AVL tree by start marker and report matches **starting** in a requested range. | [MIT 6.006, lectures 5–6](https://ocw.mit.edu/courses/6-006-introduction-to-algorithms-fall-2011/pages/lecture-notes/) · [MIT 6.046J, 1D range searching](https://ocw.mit.edu/courses/6-046j-design-and-analysis-of-algorithms-spring-2015/fc870caae0e6812787bb5d50ea4d5e24_MIT6_046JS15_lec09.pdf) |
| **Binary trie** · IS233AI V | For one fixed start marker, index short binary haplotype prefixes in a two-child trie. Return the matching row IDs for a user-supplied prefix and compare with scanning the same window. | [Princeton Algorithms, §5.2](https://algs4.cs.princeton.edu/52trie/) |
| **Naive substring search and Boyer–Moore** · CD343AI III | Add a separate motif search over one unaligned binary string. Compare naive search with Boyer–Moore on the same pattern. The motif may start at any offset, while the graded PBWT matcher compares aligned markers. | [Princeton Algorithms, §5.3](https://algs4.cs.princeton.edu/53substring/) |
| **Dynamic programming** · CD343AI IV | Find the longest common substring for two short windows at arbitrary relative offsets. Use two rolling DP rows and check against exhaustive search on tiny inputs. | [MIT 6.047, lecture 2](https://ocw.mit.edu/courses/6-047-computational-biology-fall-2015/2eddab6441d8092607e1259aafceb280_MIT6_047F15_Lecture02.pdf) |
| **Greedy coding and Huffman trees** · CD343AI IV | Encode the run lengths from PBWT-ordered columns with a Huffman code. Verify round-trip decoding and compare output sizes, including codebook overhead, with plain run-length encoding. | [Princeton Algorithms, §5.5](https://algs4.cs.princeton.edu/50strings/) · [Durbin’s PBWT paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC3998136/) |

## 4. Theory: Order, Divergence, and Range-Maximum Queries

## Similarity-tree demo

The `tree` command renders an average-linkage dendrogram directly in the terminal. It runs PBWT with `L = 1` and takes the longest exact run for each pair in the selected window. The distance is `1 - longest_run / window_length`, with a run length of zero for pairs without a match. Each merge is labeled with its distance and each leaf with its original row ID. Window bounds use zero-based marker indices and the half-open interval `[START, END)`. Omit both bounds to use all markers. Clustering takes `O(M³)` time and `O(M²)` space, so use a small panel for the demo.

### 3. Stable Partitioning
When advancing from $k$ to $k+1$, we group rows whose allele at column $k$ is `0` before those whose allele is `1`.
Within each group, we **must preserve the existing relative order** from boundary $k$.
This is the core invariant of **counting sort**: because the rows were already sorted by columns $[0, k)$ backward, appending the same new bit at column $k$ means their relative lexicographic order is unchanged.

### 4. Why Maximum Divergence Gives the Run Start
For two non-adjacent rows at ranks $p < q$ in PBWT order, what is the start of their common suffix?
- The common suffix shared across all rows from rank $p$ to $q$ is the **intersection** of the pairwise suffixes of consecutive intermediate neighbors:
  $$\text{Shared Suffix}(p, q) = \bigcap_{j = p+1}^{q} \text{Shared Suffix}(j-1, j)$$
- The start column of this intersection is the **latest** (maximum) start column among all adjacent steps:
  $$\text{Start}(p, q) = \max_{j = p+1}^{q} divergence[j]$$
- Suffix length $= k - \max_{j=p+1}^q divergence[j]$.
- In `src/pbwt.c`, we query this maximum in **$O(\log M)$** time using a preallocated **Range-Maximum Segment Tree**.

## Datasets

- The bundled fixtures and the reported scaling benchmarks use synthetic data. Use `./build/sample-gen ROWS MARKERS SEED` to write a repeatable panel to standard output. The scaling report uses seed `2014`.
- The [64 × 512 synthetic panel](tests/fixtures/panel-64x512.txt) has 3,150 pairwise maximal exact matches at `L = 16`, including 155 that end at the final marker. It was generated with Python's `random.Random(2014)` by drawing eight independent binary templates and, for each row, choosing a template for each 64-marker block and flipping each copied bit with probability 0.02.
- An optional real-data extension is to prepare a small autosomal interval from the 1000 Genomes high-coverage phased GRCh38 VCFs. Record the sample list, marker interval, reference build, release, and filters with the converted panel. [1000 Genomes high-coverage panel](https://pmc.ncbi.nlm.nih.gov/articles/PMC9439720/)
- For that external conversion, keep biallelic SNVs with complete, phased diploid calls for all selected samples. Split each `GT` into two rows in VCF allele order (`0` = REF, `1` = ALT). When the release provides phase-block boundaries, preserve them across the selected samples and run each shared block independently. [IGSR phasing guide](https://internationalgenome.org/faq/are-the-variant-calls-in-igsr-phased/)

## Appendix: References and credits

### Algorithms and coursework

- **Richard Durbin (2014).** *Efficient haplotype matching and storage using the positional Burrows–Wheeler transform (PBWT).* Bioinformatics, 30(9), 1266–1272. Algorithm 2 is the basis for the order and divergence update. Algorithm 3 informs long-match reporting and the tests for matches that end when the next alleles differ. [Paper](https://doi.org/10.1093/bioinformatics/btu014)
- **Durbin’s PBWT reference implementation.** The reference C code illustrates how to recover a match start from the maximum divergence between two nonadjacent ranks. This informed the `range-max` regression case. [Reference repository](https://github.com/richarddurbin/pbwt) · [Matching code](https://github.com/richarddurbin/pbwt/blob/50fd6be991a74b76b6868f4ed577cd14f657031c/pbwtMatch.c#L85-L113)
- **Data structures and clustering.** Pat Morin’s *Open Data Structures* explains the array-based binary heap used for top-`K` selection. The SciPy documentation describes average linkage (UPGMA), which the tree demo implements in C. [Open Data Structures, Chapter 10](https://opendatastructures.org/ods-cpp/10_Heaps.html) · [SciPy average linkage](https://docs.scipy.org/doc/scipy/reference/generated/scipy.cluster.hierarchy.average.html)
- **Course context.** The project brief defines the deliverables. RVCE’s Semester III Data Structures and Applications syllabus provides the coursework context for heaps, priority queues, and dynamic allocation. [Project brief](pbwt-project-brief%20%281%29.pdf) · [RVCE 2022 Scheme, IS233AI, pp. 10–11](https://oldback.rvce.edu.in/sites/default/files/6.CD%20II%20YEAR%202022%20SCHEME%20%26%20SYLLABUS%2029%20NOV%202024_compressed.pdf)

### Test case and benchmark provenance

- **PBWT edge cases.** Naseri, Zhi, and Zhang (2019) discuss duplicate rows, the last PBWT block, and matches reaching the final marker. Section 3.3 of the 2025 preprint by Tang, Sanaullah, Zhi, and Zhang describes the inclusive length cutoff and reporting across next-allele groups. [Multi-allelic PBWT paper](https://doi.org/10.1186/s12859-019-2821-6) · [Haplotype-based Parallel PBWT](https://pmc.ncbi.nlm.nih.gov/articles/PMC11838561/)
- **Malformed input cases.** The VCF genotype conventions informed tests for missing alleles, additional alternate alleles, and phased and unphased genotype strings appearing in the normalized binary input. [VCF 4.5 specification, §1.6.2](https://samtools.github.io/hts-specs/VCFv4.5.pdf) · [Malformed fixture inputs](tests/fixtures/edge/invalid-panels.tsv)
- **Project test data.** The small panels were written for this project, and the bundled `64 × 512` panel was generated with Python’s `random.Random(2014)`. The Python checks validate the expected records by scanning each pair directly and independently recomputing PBWT order by sorting reversed prefixes. The scaling measurements use synthetic panels from the project’s C generator. [Fixture guide](tests/fixtures/edge/README.md) · [Python reference checks](tests/check_fixtures.py) · [Benchmark generator](tools/sample_gen.c) · [Benchmark report](report/benchmark.txt)

### Credits

- **Project team.** Tejaswi B Teggihalli and Tanush.
- **AI assistance.** OpenAI Codex assisted with implementation, debugging, test development, and documentation.
- **Repository license.** See the [MIT License](LICENSE).
