# PBWT-Implementation-in-C

things to read:

I’ll pull a short set of authoritative references and research links for PBWT, binary-string similarity, and the bioinformatics context, ordered from foundational to implementation-focused.Here are the most useful PBWT resources, ordered from most fundamental to more implementation-oriented:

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
