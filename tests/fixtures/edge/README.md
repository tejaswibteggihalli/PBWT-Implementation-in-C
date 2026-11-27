# PBWT test panels

Each `.txt` file is a normalized binary panel. The fixtures use synthetic rows drawn up to exercise the behaviors below.

| Panel | Behavior exercised |
| --- | --- |
| `single-cell`, `single-haplotype` | The smallest valid panel and a longer one-row panel. Both have no unordered pairs. |
| `single-marker` | One-column stable partition with ties. All qualifying matches reach the final marker. The allele groups contribute three and one pairs. |
| `all-zero`, `all-one` | Either partition can be empty at every update. Each unordered pair has one full-panel match. |
| `complements` | No aligned matches even though substrings agree at shifted offsets. |
| `threshold-boundaries` | The same pair has maximal runs of lengths 2, 3, and 4. At `L = 3`, the length-2 run is excluded and the other two are reported once, including the final-marker run. |
| `first-last-mismatch` | Mismatches at both boundary markers leave the sole qualifying interval `[1, 5)` at `L = 4`. |
| `alternating-runs` | A single pair has multiple one-marker matches at the first, interior, and final positions. |
| `multiple-blocks` | Three distinct suffix blocks at prefix end 3. Each contributes one pair at `L = 3`, including the last block in sorted order. |
| `range-max` | At prefix end 4, order is `[0, 2, 1, 3]` and adjacent divergence starts are `[1, 2, 1]`. Non-adjacent rows 0 and 1 match on `[2, 4)`, so their start must use the maximum across both intervening divergence entries. Four pairs end at that boundary, and two other pairs extend to the end of the panel. |
| `duplicate-rows` | Nonconsecutive identical haplotypes keep distinct row IDs. Their shorter matches with another row still count even when a different partner has a longer match. |
| `monomorphic-columns` | All-one columns occur between variable columns and at the end. Singleton alleles occur on both sides of the binary partition. |
| `word-boundary` | A match spans exactly 64 markers in a 65-marker panel, followed by a mismatch. The thresholds around 64 catch errors in length arithmetic and future packed representations. |

## Expected data

- [Match cases](match-cases.tsv) lists each panel and minimum length, including zero-output cases. [Expected matches](expected-matches.tsv) gives the complete sorted `(row_a, row_b, start, end)` records for each case. Compare records after sorting because the C API leaves output order unspecified.
- [Prefix traces](prefix-traces.tsv) lists order and adjacent divergence at selected half-open prefix ends. Its first divergence value corresponds to rank 1. Rank 0's sentinel is omitted.
- [Malformed panels](invalid-panels.tsv) contains exact stream contents as JSON strings, including the NUL byte and newlines. Decode `input_json` before testing the loader. Cases cover zero dimensions, bad headers, overflow, missing or extra rows, bad row width, and invalid alleles. The overflow inputs use 64-bit limits.
- `make test-fixtures` checks the named fixtures and compares two Python references on every ordered binary matrix with 1–4 rows and 1–3 markers, including duplicate rows. Each matrix is checked at every `L` from 1 through `N + 1`. One reference scans equality runs pair by pair. The other sorts each reversed prefix directly, computes adjacent divergence, then uses divergence range maxima and the right-boundary rule.

## C entry-point cases

Once the C functions are available, feed the valid panels through both matchers, compare all records, and pass the malformed streams to `panel_read()`. For cancellation, use any case with several expected matches and return false on the first callback. Expect `PBWT_STOPPED` and exactly one callback regardless of output order. Also exercise `L = 0` as invalid input and `L = SIZE_MAX` as a positive threshold that produces zero matches for these panels. Stream I/O errors and allocator failures need fault injection.

## Sources for the fixture design

- Reversed-prefix ordering, divergence, and splitting by the next allele come from Algorithms 1–3. The reference C implementation illustrates computing a non-adjacent pair's start from the maximum intervening divergence. [Durbin (2014)](https://doi.org/10.1093/bioinformatics/btu014) · [Durbin's reference matching code](https://github.com/richarddurbin/pbwt/blob/50fd6be991a74b76b6868f4ed577cd14f657031c/pbwtMatch.c#L85-L113)
- The multi-allelic PBWT paper explicitly discusses identical rows, the last block in PBWT order, and reporting matches that reach the last marker. The parallel PBWT paper gives the inclusive length threshold and illustrates reporting across both next-allele groups. [Naseri, Zhi, and Zhang (2019)](https://doi.org/10.1186/s12859-019-2821-6) · [Haplotype-based Parallel PBWT, §3.3](https://pmc.ncbi.nlm.nih.gov/articles/PMC11838561/)
- Missing alleles, additional alternate alleles, and phased and unphased genotype syntax come from VCF genotype field conventions. The normalized binary panel loader should reject these values when they appear directly in a panel row. [VCF specification, §1.6.2](https://samtools.github.io/hts-specs/VCFv4.5.pdf)
