# PBWT-Implementation-in-C

## Project goal

Build a C command-line tool that uses the positional Burrows–Wheeler transform (PBWT) and its divergence array to report maximal exact matches between haplotypes. The **graded submission** is the CLI and a reproducible report comparing its output, runtime, and peak memory with an independent brute-force matcher. The repository currently provides the C interfaces, test fixtures, and formatting commands. The CLI and benchmark still need implementation. [Durbin's PBWT paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC3998136/)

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
├── tests/fixtures/         Shared input panel and expected matches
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

## Input and match API

- `panel.txt` starts with `M N` for the haplotype and marker counts, followed by `M` lines of exactly `N` characters (`0` or `1`). Each row represents one chromosome copy. Each file covers one contig, with columns in marker order.
- Imported panels carry `samples.tsv` (`row`, `sample_id`, `haplotype_copy`) and `sites.tsv` (`column`, `contig`, `position`, `ref`, `alt`). Rows and columns are zero-based. VCF positions retain their one-based coordinates. Record the source, reference build, interval, filters, and release version alongside the panel.
- `panel_read()` validates the dimensions and rows, rejects empty panels and nonbinary data, and converts them to a column-major `HaplotypePanel`. The caller releases its buffer with `panel_free()`.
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

## Mandatory benchmark

Use the same loaded panel and minimum length for both algorithms. First compare sorted match records, including runs ending at the final marker. Then time both with the same counting callback to exclude file I/O, TSV output, and sorting. Report panel dimensions, minimum length, match count, elapsed time, speedup, and peak memory for each algorithm. Include PBWT construction in its elapsed time and measure peak memory for each algorithm in a separate process. The brute-force scan takes `O(M²N)` time. PBWT updates take `O(MN)` before the cost of reporting matches. [Durbin's PBWT paper](https://doi.org/10.1093/bioinformatics/btu014)

## Optional similarity-tree demo

Use a panel subset with one short marker window and about 10–20 haplotypes. Run the PBWT matcher with `L = 1` and retain the longest exact run for each pair, using zero when a pair has no match. For a window of `W` markers, calculate `distance = 1 - longest_run / W`. Developer 1 exports distances in increasing `(row_a, row_b)` order with `row_a < row_b`. Developer 2 feeds them to average-linkage clustering and renders one labeled dendrogram. Label it **Haplotype similarity in the selected window** and include the window and score in the caption. Each branch shows a clustering decision based on that score. [SciPy average linkage](https://docs.scipy.org/doc/scipy/reference/generated/scipy.cluster.hierarchy.average.html) · [SciPy dendrogram](https://docs.scipy.org/doc/scipy/reference/generated/scipy.cluster.hierarchy.dendrogram.html)

## Formatting

Use `make format` to apply the repository's clang-format settings and `make format-check` to detect drift before merging. Both use four-space indentation and a 100-column limit. If your executable has a versioned name, run `make format-check CLANG_FORMAT=clang-format-18`. [ClangFormat documentation](https://clang.llvm.org/docs/ClangFormat.html)

## Dataset management

- Start with small hand-written panels for correctness. Use seeded synthetic panels for repeatable scaling tests and record the seed and panel dimensions with each run.
- Use a small autosomal interval from the 1000 Genomes high-coverage phased GRCh38 VCFs for the first real-data benchmark. Record the sample list and marker interval so both developers can reproduce the same panel. Increase the sample and marker counts for scaling runs. [1000 Genomes high-coverage panel](https://pmc.ncbi.nlm.nih.gov/articles/PMC9439720/)
- Keep biallelic SNVs with complete, phased diploid calls for all selected samples. Split each `GT` into two rows in VCF allele order (`0` = REF, `1` = ALT). When the release provides phase-block boundaries, preserve them across the selected samples and run each shared block independently. [IGSR phasing guide](https://internationalgenome.org/faq/are-the-variant-calls-in-igsr-phased/)

## References

- Read Algorithm 2 for order and divergence updates and Algorithm 3 for pairwise long-match reporting. [Durbin's PBWT paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC3998136/)
- Compare behavior with the author's C implementation when debugging the marker sweep or match output. [Reference implementation](https://github.com/richarddurbin/pbwt)
