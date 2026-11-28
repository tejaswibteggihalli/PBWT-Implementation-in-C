# PBWT-Implementation-in-C

## Project goal

Build a C command-line tool that uses the positional Burrows–Wheeler transform (PBWT) and its divergence array to report maximal exact matches between haplotypes. The **graded submission** is the CLI and a reproducible report comparing its output, runtime, and peak memory with an independent brute-force matcher. The panel selection and loading flow, C interfaces, and test fixtures are available. Match reporting and benchmarking are pending. [Durbin's PBWT paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC3998136/)

## Repository layout

```text
├── include/                Shared panel and match interfaces
├── src/
│   ├── panel.c             Read and validate the normalized panel
│   ├── pbwt.c              Update PBWT order and divergence at each marker
│   ├── query.c             Emit exact match intervals
│   └── main.c              CLI entry point
├── bench/                  Independent brute-force scanner and benchmark driver
├── tools/                  Sample generator and future dataset converters
├── tests/fixtures/         Input panels, edge cases, and expected matches
├── report/                 Planned home for benchmark results
├── .clang-format
└── Makefile
```

## Developer roles

| Deliverable | Developer 1 | Developer 2 |
| --- | --- | --- |
| **PBWT and divergence array · first milestone** | Implement the per-marker order and divergence updates in `src/pbwt.c` and verify both arrays on small panels. Own `include/pbwt.h`. | Implement input handling and the CLI in `src/panel.c` and `src/main.c`. Own `include/panel.h`, dataset preparation, and fixtures. |
| **Exact match reporting** | Implement maximal-match reporting in `src/query.c` using the order and divergence arrays. | Prepare expected match records and edge cases for integration. |
| **Brute-force benchmark · mandatory** | Verify PBWT results against the reference and help interpret runtime and memory measurements. | Implement the independent pairwise scan and benchmark driver in `bench/`. Record results in `report/`. |
| **Similarity-tree demo · stretch** | Turn the PBWT results from one small marker window into pairwise distances. | Render and label one dendrogram with an existing plotting library. Start after the graded submission is ready. |

Keep the order and divergence updates together because both arrays change in the same marker sweep. The shared interfaces are [the panel loader](include/panel.h), [the PBWT matcher](include/pbwt.h), and [the brute-force matcher](bench/brute_force.h).

## How to work together

If your teammate needs to push a branch to this GitHub repository, invite them as a collaborator. If they can already push, their access is sufficient. [GitHub’s collaborator guide](https://docs.github.com/en/repositories/managing-your-repositorys-settings-and-features/repository-access-and-collaboration/inviting-collaborators-to-a-personal-repository)

1. **Start on separate branches from an up-to-date `main`.** Use `git switch -c pbwt-core` for Developer 1 or `git switch -c input-and-benchmark` for Developer 2. Review shared header changes together before either implementation depends on them.
2. **Trace the first fixture together.** On [the three-row panel](tests/fixtures/panel.txt), verify order by sorting reversed prefixes and verify divergence by scanning adjacent rows for their longest common suffix. Developer 1 can implement against an in-memory panel while Developer 2 builds the loader and reference matcher. [Durbin 2014, Algorithm 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC3998136/)
3. **Integrate against the same expected output.** Run both matchers on the fixture with `L = 2` and compare their sorted records with [the expected TSV](tests/fixtures/matches-min-2.tsv). Also check identical rows and pairs with no qualifying match. The fixture already includes a match that reaches the last marker.
4. **Review each other's pull requests.** Run `make format-check` before merging. Once the match outputs agree, run the benchmarks and save the commands, dataset details, and results under `report/`.

## Data structures by module

| Module | Data structure | What it stores |
| --- | --- | --- |
| Panel loader and dataset management | `HaplotypePanel` with a contiguous, column-major `uint8_t` array, plus TSV metadata keyed by row and column | Binary alleles for each marker and the mapping back to sample IDs and genomic positions. Each marker occupies a contiguous slice. |
| PBWT order and divergence | Two pairs of reusable `size_t` arrays for the current and next marker | `order[i]` maps a PBWT rank to the original panel row. `divergence[i]` stores the start of that row's common suffix with the previous row for `i > 0`. Swapping buffers keeps the working arrays at `O(M)` space for `M` haplotypes. |
| Exact-match reporting | `PbwtMatch` record and `PbwtMatchSink` callback | The two original row IDs and the `[start, end)` interval. Emit one record at a time to the CLI or benchmark. |
| Brute-force matcher and benchmark | A run-start index for the current pair, a growable array of `PbwtMatch` records for correctness checks, and a scalar count for timed runs | Scan each pair independently. Sort and compare stored intervals on small panels. Count emitted records during performance measurements. |
| Stretch demo | Condensed distance array and a linkage matrix representing the binary tree | One value per unordered haplotype pair, then one row per merge with child IDs, merge distance, and cluster size. [SciPy linkage format](https://docs.scipy.org/doc/scipy/reference/generated/scipy.cluster.hierarchy.linkage.html) |

## Select a panel

From the repository root, run:

```sh
make panel-menu
./build/pbwt
```

Choose a local file by entering its path, or pick one of the bundled test panels by number. Enter a positive minimum match length `L`. The CLI loads the panel, prints its dimensions and the chosen length, and returns to the main menu.

## Input and match API

- `panel.txt` starts with `M N` for the haplotype and marker counts, followed by `M` lines of exactly `N` characters (`0` or `1`). Each row represents one chromosome copy. Each file covers one contig, with columns in marker order.
- Imported panels carry `samples.tsv` (`row`, `sample_id`, `haplotype_copy`) and `sites.tsv` (`column`, `contig`, `position`, `ref`, `alt`). Rows and columns are zero-based. VCF positions retain their one-based coordinates. Record the source, reference build, interval, filters, and release version alongside the panel.
- `panel_read(&panel, path)` opens the file and loads the alleles in column-major order. Read an allele with `panel.alleles[site * panel.row_count + row]`. The loader exits on errors it detects. After a successful load, the caller releases the buffer with `free(panel.alleles)`.
- `pbwt_find_matches()` and `brute_force_find_matches()` take the same panel, positive minimum length `L`, and callback. Each emits every pair's maximal exact match of at least `L` markers once, with `row_a < row_b` and a zero-based, half-open interval `[start, end)`. A maximal run stops at a mismatch or panel boundary. Length is `end - start`. The CLI TSV uses `row_a`, `row_b`, `start`, and `end`, with the length directly recoverable from those columns.
- At prefix end `k`, the PBWT **divergence array** stores the start `d[i]` of the longest common suffix for adjacent rows in PBWT order. The suffix length is `k - d[i]`. The query module uses the order and divergence updates to report all qualifying pairwise runs, including runs ending at the final marker. [Durbin's PBWT paper](https://doi.org/10.1093/bioinformatics/btu014)

```text
3 5
01011
01111
11001
```

With `L = 2`, the expected records are `(0, 1, 0, 2)`, `(0, 1, 3, 5)`, and `(0, 2, 1, 3)`. All three matches are two markers long. Both files live in `tests/fixtures/`.

After processing the first three markers (`k = 3`), the expected order is `[0, 2, 1]`. The two adjacent divergence entries are `d[1] = 1` and `d[2] = 3`. Rows `0` and `2` share the suffix `10`, and rows `2` and `1` share an empty suffix.

Run `make test-fixtures` to verify the expected outputs and exhaustively check tiny binary panels using the Python reference logic. The [edge-case guide](tests/fixtures/edge/README.md) maps the panels to PBWT failure modes and lists the C API cases to exercise when the matcher and loader are implemented.

## Mandatory benchmark

Use the same loaded panel and minimum length for both algorithms. First compare sorted match records, including runs ending at the final marker. Then time both with the same counting callback to exclude file I/O, TSV output, and sorting. Report panel dimensions, minimum length, match count, elapsed time, speedup, and peak memory for each algorithm. Include PBWT construction in its elapsed time and measure peak memory for each algorithm in a separate process. The brute-force scan takes `O(M²N)` time. PBWT updates take `O(MN)` before the cost of reporting matches. [Durbin's PBWT paper](https://doi.org/10.1093/bioinformatics/btu014)

## (OPRIONAL) RVCE CSE coursework extensions

These ideas map to RVCE CSE’s published **2022 Scheme** for Semesters III and IV. Data Structures and Applications (`IS233AI`) covers the structures and their C/lab applications. Design and Analysis of Algorithms (`CD343AI`) covers sorting, graph search, string search, dynamic programming, and greedy algorithms. [Official second-year CSE syllabus, printed pp. 10–11 and 36–38](https://rvce.edu.in/sites/default/files/5.%20CS%20II%20YEAR%202022%20SCHEME%20%26%20SYLLABUS%2029%20NOV%202024_compressed.pdf)

**Recommended first extension: top `K` matches with a binary min-heap.** Developer 1 supplies the existing match callback and a fixture with ties. Developer 2 builds the heap and compares it with collecting, sorting, and taking the first `K` records. Use the same tie-breaker in both implementations. This gives a second time-and-memory comparison alongside PBWT versus brute force. The CLI and brute-force benchmark are the graded baseline. Treat the rest of this section as a menu for later work.

| Coursework topic | Where it fits in this project | Source to learn from |
| --- | --- | --- |
| **Binary heap and priority queue** · IS233AI IV | Keep the longest `K` emitted matches in a bounded min-heap. For `R` emitted records, selection uses `O(R log(K + 1))` time and `O(K)` extra space. | [Open Data Structures, ch. 10](https://opendatastructures.org/ods-cpp/10_Heaps.html) |
| **Counting sort and stable partition** · CD343AI III | In the core PBWT step, group haplotype row IDs by the current `0` or `1` allele while preserving their previous order within each group. Trace one marker and compare with sorting reversed prefixes directly. | [MIT 6.006, lecture 7](https://ocw.mit.edu/courses/6-006-introduction-to-algorithms-fall-2011/pages/lecture-notes/) · [Durbin, Algorithm 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC3998136/) |
| **Dynamic arrays, recursion, and merge sort** · IS233AI I–II, CD343AI II | Grow the correctness checker’s match array as records arrive. Implement recursive merge sort by `(row_a, row_b, start, end)` so both algorithms’ outputs can be compared record by record. | [Open Data Structures, ch. 2](https://opendatastructures.org/ods-cpp/2_Array_Based_Lists.html) · [MIT 6.006, lecture 3](https://ocw.mit.edu/courses/6-006-introduction-to-algorithms-fall-2011/pages/lecture-notes/) |
| **Hash table and collision resolution** · IS233AI V | Map `(sample_id, haplotype_copy)` to a row so users can query by sample name. Test duplicate keys and collisions, and compare lookup with a linear scan of the metadata. | [Open Data Structures, ch. 5](https://opendatastructures.org/ods-cpp/5_Hash_Tables.html) · [MIT 6.006, lectures 8–10](https://ocw.mit.edu/courses/6-006-introduction-to-algorithms-fall-2011/pages/lecture-notes/) |
| **Adjacency lists, linked lists, stacks, and queues** · IS233AI I–III/V, CD343AI II | Build a small undirected similarity graph with one vertex per haplotype and an edge for each pair with a qualifying match in one window. Store neighbors in linked adjacency lists. Use a stack for iterative DFS or a circular queue for BFS to find connected components. | [Array stacks and queues](https://opendatastructures.org/ods-cpp/2_Array_Based_Lists.html) · [Linked lists](https://opendatastructures.org/ods-cpp/3_Linked_Lists.html) · [Graph traversals](https://opendatastructures.org/ods-cpp/12_Graphs.html) |
| **Greedy algorithms and Prim’s algorithm** · CD343AI IV | Weight each similarity-graph edge by `1 - longest_match / window_length`. Run Prim’s algorithm per connected component to draw a minimum spanning forest. The edges summarize similarity in that window. | [MIT 6.046J, lecture 12](https://live.ocw.mit.edu/courses/6-046j-design-and-analysis-of-algorithms-spring-2015/pages/lecture-notes/) |
| **Binary search and AVL trees** · IS233AI I/V | Use binary search on sorted marker positions to map a genomic window to panel columns. As a separate exercise, index incrementally added match records in an AVL tree by start marker and report matches **starting** in a requested range. | [MIT 6.006, lectures 5–6](https://ocw.mit.edu/courses/6-006-introduction-to-algorithms-fall-2011/pages/lecture-notes/) · [MIT 6.046J, 1D range searching](https://ocw.mit.edu/courses/6-046j-design-and-analysis-of-algorithms-spring-2015/fc870caae0e6812787bb5d50ea4d5e24_MIT6_046JS15_lec09.pdf) |
| **Binary trie** · IS233AI V | For one fixed start marker, index short binary haplotype prefixes in a two-child trie. Return the matching row IDs for a user-supplied prefix and compare with scanning the same window. | [Princeton Algorithms, §5.2](https://algs4.cs.princeton.edu/52trie/) |
| **Naive substring search and Boyer–Moore** · CD343AI III | Add a separate motif search over one unaligned binary string. Compare naive search with Boyer–Moore on the same pattern. The motif may start at any offset, while the graded PBWT matcher compares aligned markers. | [Princeton Algorithms, §5.3](https://algs4.cs.princeton.edu/53substring/) |
| **Dynamic programming** · CD343AI IV | Find the longest common substring for two short windows at arbitrary relative offsets. Use two rolling DP rows and check against exhaustive search on tiny inputs. | [MIT 6.047, lecture 2](https://ocw.mit.edu/courses/6-047-computational-biology-fall-2015/2eddab6441d8092607e1259aafceb280_MIT6_047F15_Lecture02.pdf) |
| **Greedy coding and Huffman trees** · CD343AI IV | Encode the run lengths from PBWT-ordered columns with a Huffman code. Verify round-trip decoding and compare output sizes, including codebook overhead, with plain run-length encoding. | [Princeton Algorithms, §5.5](https://algs4.cs.princeton.edu/50strings/) · [Durbin’s PBWT paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC3998136/) |

**Beyond the listed syllabus: segment-tree queries.** At one fixed marker boundary `k`, build an inverse row-to-rank array and a range-maximum segment tree over the divergence array. For two distinct rows at ranks `p < q`, the shared suffix length is `k - max(d[p+1..q])`, with both ends of the maximum range included. Benchmark repeated queries at the same boundary against a linear scan of that range. Building the tree costs `O(M)` and each query costs `O(log M)`. [Durbin, §2.1](https://pmc.ncbi.nlm.nih.gov/articles/PMC3998136/) · [Competitive Programmer’s Handbook, ch. 9](https://cses.fi/book/book.pdf)

## Optional similarity-tree demo

Use a panel subset with one short marker window and about 10–20 haplotypes. Run the PBWT matcher with `L = 1` and retain the longest exact run for each pair, using zero when a pair has no match. For a window of `W` markers, calculate `distance = 1 - longest_run / W`. Developer 1 exports distances in increasing `(row_a, row_b)` order with `row_a < row_b`. Developer 2 feeds them to average-linkage clustering and renders one labeled dendrogram. Label it **Haplotype similarity in the selected window** and include the window and score in the caption. Each branch shows a clustering decision based on that score. [SciPy average linkage](https://docs.scipy.org/doc/scipy/reference/generated/scipy.cluster.hierarchy.average.html) · [SciPy dendrogram](https://docs.scipy.org/doc/scipy/reference/generated/scipy.cluster.hierarchy.dendrogram.html)

## Formatting

Use `make format` to apply the repository's clang-format settings and `make format-check` to detect drift before merging. Both use four-space indentation and a 100-column limit. If your executable has a versioned name, run `make format-check CLANG_FORMAT=clang-format-18`. [ClangFormat documentation](https://clang.llvm.org/docs/ClangFormat.html)

## Dataset management

- Start with small hand-written panels for correctness. Use seeded synthetic panels for repeatable scaling tests and record the seed and panel dimensions with each run.
- The [64 × 512 synthetic panel](tests/fixtures/panel-64x512.txt) has 3,150 pairwise maximal exact matches at `L = 16`, including 155 that end at the final marker. It was generated with Python's `random.Random(2014)` by drawing eight independent binary templates and, for each row, choosing a template for each 64-marker block and flipping each copied bit with probability 0.02.
- Use a small autosomal interval from the 1000 Genomes high-coverage phased GRCh38 VCFs for the first real-data benchmark. Record the sample list and marker interval so both developers can reproduce the same panel. Increase the sample and marker counts for scaling runs. [1000 Genomes high-coverage panel](https://pmc.ncbi.nlm.nih.gov/articles/PMC9439720/)
- Keep biallelic SNVs with complete, phased diploid calls for all selected samples. Split each `GT` into two rows in VCF allele order (`0` = REF, `1` = ALT). When the release provides phase-block boundaries, preserve them across the selected samples and run each shared block independently. [IGSR phasing guide](https://internationalgenome.org/faq/are-the-variant-calls-in-igsr-phased/)

## References

- Read Algorithm 2 for order and divergence updates and Algorithm 3 for pairwise long-match reporting. [Durbin's PBWT paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC3998136/)
- Compare behavior with the author's C implementation when debugging the marker sweep or match output. [Reference implementation](https://github.com/richarddurbin/pbwt)
