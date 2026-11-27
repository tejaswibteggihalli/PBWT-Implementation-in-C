# PBWT-Implementation-in-C

## System design

The planned layout gives the C matcher and the dataset tools a shared input format. Each can run independently until the first integration test.

```text
├── include/
│   └── pbwt.h              Public C API for index construction and queries
├── src/
│   ├── pbwt.c              Update PBWT order and divergence for each marker
│   ├── query.c             Read match intervals from the index
│   ├── matrix_io.c         Read and validate the normalized panel
│   └── main.c              CLI for queries and benchmarks
├── tools/                  Convert phased VCF and tskit tree sequences into panels
├── tests/                  Brute-force matcher, fixtures, and ancestry comparisons
├── data/                   Local source data and prepared panels
└── report/                 Correctness results, timing, and memory measurements
```

**Developer 1** owns `include/` and `src/`. Build the per-marker order and divergence updates, expose match queries, and wire up the CLI and panel reader.

**Developer 2** owns `tools/`, `tests/`, and dataset preparation. Build the independent brute-force matcher, import the public family panel, and align the published inheritance evidence with panel rows and marker positions.

Agree on the input and output below before coding. Both developers can start with the three-row example. At integration, run both matchers on the same panels and compare their outputs before running the ancestry checks.

### Shared input and output

- `panel.txt` starts with `M N` for the haplotype and marker counts, followed by `M` lines of exactly `N` characters (`0` or `1`). Each row represents one chromosome copy. Each file covers one contig, with columns in marker order.
- Imported panels carry `samples.tsv` (`row`, `sample_id`, `haplotype_copy`) and `sites.tsv` (`column`, `contig`, `position`, `ref`, `alt`). Rows and columns are zero-based. VCF positions retain their one-based coordinates, and tree-sequence positions retain their source coordinates. Record the source, reference build or coordinate system, interval, filters, and version or seed alongside the panel.
- The first query returns maximal exact-match runs of at least `L` retained markers. Use TSV columns `row_a`, `row_b`, `start`, and `end`, with `row_a < row_b` and a zero-based, half-open marker interval `[start, end)`. Compare sorted records so output order is irrelevant. Marker counts and genomic spans can be computed independently using `sites.tsv`.

```text
3 5
01011
01111
11001
```

With `L = 2`, the expected records are `(0, 1, 0, 2)`, `(0, 1, 3, 5)`, and `(0, 2, 1, 3)`.

## Datasets and validation

| Source | Available evidence | Project use |
| --- | --- | --- |
| [Platinum Pedigree Consortium](https://github.com/Platinum-Pedigree-Consortium/Platinum-Pedigree-Datasets/blob/main/README.md) | CEPH 1463 family metadata, a multisample GRCh38 small-variant VCF, and high-confidence regions. The family studies also describe [haplotype transmission](https://www.nature.com/articles/s41592-025-02750-y) and [recombination intervals](https://pmc.ncbi.nlm.nih.gov/articles/PMC12240836/). | First real-data check. Compare parent–child haplotype matches with reported transmission in informative regions. |
| [tskit tutorial files](https://github.com/tskit-dev/tutorials/tree/main/data) and [msprime](https://tskit.dev/msprime/docs/stable/ancestry.html) | Downloadable `.trees` examples such as `basics.trees`, or seeded simulations with the local genealogies recorded. | Exercise the tree-sequence importer and use a small binary simulation to measure match overlap with known simulated inheritance. |
| [1000 Genomes high-coverage panel](https://pmc.ncbi.nlm.nih.gov/articles/PMC9439720/) | Phased GRCh38 VCFs for 3,202 people and pedigree metadata covering 602 trios. | Benchmark runtime and memory on larger panels. |

For the first public family panel, use `NA12877`, `NA12878`, and their child `NA12879`, starting with one small autosomal interval. The consortium lists the files below in its [open data catalog](https://github.com/Platinum-Pedigree-Consortium/Platinum-Pedigree-Datasets/blob/main/README.md#variants).

- [GRCh38 family truth-set VCF](https://platinum-pedigree-data.s3.us-west-1.amazonaws.com/variants/small_variant_truthset/GRCh38/CEPH1463.GRCh38.family-truthset.ov.vcf.gz)
- [GRCh38 high-confidence regions](https://platinum-pedigree-data.s3.us-west-1.amazonaws.com/variants/small_variant_truthset/GRCh38/hq_regions_final.bed.gz)
- [Family and sample IDs](https://github.com/Platinum-Pedigree-Consortium/Platinum-Pedigree-Datasets/blob/main/README.md#sample-meta-data)

Keep biallelic SNVs in high-confidence regions with complete, phased diploid calls for all selected samples. Split each `GT` into two rows in VCF allele order (`0` = REF, `1` = ALT). Preserve phase-block boundaries across the selected samples when the release provides them, and run each shared block independently. VCF haplotype copy order needs to be aligned with the published transmission labels before comparing intervals. [IGSR phasing guide](https://internationalgenome.org/faq/are-the-variant-calls-in-igsr-phased/)

1. **Check exact algorithm output.** Compare PBWT with an independent brute-force scan of every pair on small fixtures and subsets of the real panel. Every returned interval should agree. PBWT construction takes `O(MN)` time, and reporting all matches also costs at least the number of intervals emitted.
2. **Measure agreement with inheritance.** Compare the matching parent and child copies within published informative transmission regions. Align the genome builds and map each interval to retained markers using `sites.tsv`. Exclude uncertain breakpoint intervals from scoring. A pedigree records family relationships, and local inheritance can change along a chromosome because of recombination. Equal marker strings can occur without recent shared descent, and inherited segments can contain mismatches. For simulated tree sequences, record the ancestor-time cutoff and report overlap with the corresponding genealogical segments. [tskit tree-sequence data model](https://tskit.dev/tskit/docs/stable/data-model.html)
3. **Measure scaling.** Increase sample and marker counts, and record build time, query time, peak memory, and the number of emitted intervals. Keep the brute-force comparison to sizes where it is practical.

## Background reading

1. Durbin 2014 — the seminal PBWT paper
- https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3992964/
- This is the canonical paper for PBWT. It introduces the positional Burrows–Wheeler transform and explains why it is useful for efficient haplotype matching and storage.

2. PBWT overview page by Nick Williams
- https://www.well.ox.ac.uk/~rwd/pbwt/
- This is a useful conceptual guide that supplements the paper with accessible explanations.

3. Official PBWT reference implementation in C
- https://github.com/richarddurbin/pbwt
- Best practical resource for understanding how PBWT is implemented in C. This is likely the most relevant repo for your project.

4. PBWT README from the official implementation
- https://github.com/richarddurbin/pbwt/blob/master/README.md
- Look here for project setup, overview, and how the code is structured.

5. PBWT source code in C
- https://github.com/richarddurbin/pbwt/tree/master/src
- Read the source files here to see how the algorithm and data structure are built in practice.

6. A Python PBWT example notebook
- https://nbviewer.org/github/lemastero/pbwt-notebook/blob/main/pbwt_example.ipynb
- Useful if you want to understand the algorithm conceptually before diving into C code.

7. Another PBWT-related implementation / discussion
- https://github.com/lemastero/pypbwt
- A Python version of PBWT for comparison and learning.

8. PBWT-related arXiv work on large-scale haplotype matching
- https://arxiv.org/abs/2206.07861
- More advanced literature for scaling and practical performance considerations.

9. Genomic / haplotype matching background
- https://en.wikipedia.org/wiki/Haplotype
- Helpful if you want the biological application context behind PBWT.

10. Burrows–Wheeler Transform background
- https://en.wikipedia.org/wiki/Burrows%E2%80%93Wheeler_transform
- Good to read because PBWT is a positional variant of BWT.

If you want, I can also turn these into:
- a reading order for your team
- a “start here” shortlist for a 2-week study plan
- a breakdown of the official C repo into files/functions to study first
