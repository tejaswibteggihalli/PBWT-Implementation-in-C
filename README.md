# PBWT-Implementation-in-C: Developer 1 Contribution

> **RV College of Engineering®**  
> **Course:** Data Structures and Applications (IS233AI / CD343AI) — PBL Project  
> **Project:** Fast Similarity Matching over Binary Strings: A Positional Burrows–Wheeler Transform Implementation  
> **Developer 1 (This Repository):** PBWT Core Transform (`src/pbwt.c`), Divergence Sweeps, Range-Maximum Segment Tree Query Engine (`src/query.c`), Internal State (`src/pbwt_internal.h`), Standalone Verification Demo (`demo/demo.c`), and Independent Brute-Force Oracle Test Suite (`tests/test_pbwt.c`).  
> **Developer 2 (Teammate):** Input Panel Loader (`src/panel.c`), CLI Entry Point (`src/main.c`), Benchmark Harness (`bench/`), and Evaluation Report (`report/`).

---

## 1. Project Goal & What It Finds

In genetics and computational biology, a **haplotype panel** contains $M$ aligned binary sequences (each representing a chromosome copy) across $N$ genetic markers (columns):
- Each cell contains an allele: `0` (Reference) or `1` (Alternate).
- A **maximal exact match** between two haplotypes $(row\_a, row\_b)$ is a contiguous stretch of columns $[start, end)$ where both sequences have identical alleles, such that the match **cannot be extended** either:
  - to the left (either $start = 0$ or the sequences differ at column $start - 1$), or
  - to the right (either $end = N$ or the sequences differ at column $end$).

We report every maximal match whose length $(end - start) \ge L$ (where $L$ is a user-chosen minimum marker threshold) **exactly once** in canonical format:
```text
(row_a, row_b, start, end)
```
where $row\_a < row\_b$ are 0-based row IDs, and $[start, end)$ is a half-open interval.

A naive brute-force search compares all $\binom{M}{2} = \frac{M(M-1)}{2}$ pairs at all $N$ positions, taking **$O(M^2 N)$** time. Durbin's **Positional Burrows–Wheeler Transform (PBWT)** (2014) sorts rows by their reversed prefix history, maintaining an **order array** and a **divergence array** in only **$O(M N)$** time and **$O(M)$** working space.

---

## 2. Windows Build, Demo, and Test Commands

### Option A: Building with CMake (Visual Studio or Ninja)

This project uses portable C11 and CMake 3.15+. To build using CMake on Windows:

```powershell
# 1. Generate build configuration
cmake -B build

# 2. Build Release binaries
cmake --build build --config Release

# 3. Run the demonstration executable
# For multi-config generators (Visual Studio):
.\build\Release\pbwt_demo.exe
# For single-config generators (Ninja / MinGW Makefiles):
.\build\pbwt_demo.exe

# 4. Run automated test suite with CTest
ctest --test-dir build -C Release --output-on-failure
```

> **Note on Multi-Config Builds:**  
> Visual Studio and Ninja Multi-Config place binaries inside configuration subdirectories (e.g., `build\Release\` or `build\Debug\`). Always specify `-C Release` when invoking `ctest` or navigate to the corresponding folder.

---

### Option B: Direct GCC / MinGW Compilation (No CMake Required)

If CMake is not on your PATH, you can build and execute directly using GCC (e.g., MSYS2 / MinGW UCRT64):

```powershell
# 1. Compile the demonstration program
gcc -std=c11 -Wall -Wextra -Wpedantic -O2 -Iinclude -Isrc src/pbwt.c src/query.c demo/demo.c -o pbwt_demo.exe

# 2. Run the demonstration
.\pbwt_demo.exe

# 3. Compile the comprehensive test suite
gcc -std=c11 -Wall -Wextra -Wpedantic -O2 -Iinclude -Isrc src/pbwt.c src/query.c tests/test_pbwt.c -o pbwt_test.exe

# 4. Run the test suite
.\pbwt_test.exe
```

---

## 3. Walkthrough of the Three-Row Fixture

Consider the 3-row, 5-column fixture from Durbin's paper and the project specifications:
```text
Dimensions: M = 3, N = 5, Minimum Length: L = 2
Row 0: 0 1 0 1 1
Row 1: 0 1 1 1 1
Row 2: 1 1 0 0 1
```

### Trace to Marker Boundary $k = 3$:
1. At $k = 0$: Initial state $order = [0, 1, 2]$, $div = [0, 0, 0]$.
2. Consuming column 0 (alleles `0, 0, 1`):
   - Rows with 0 (`0, 1`) precede row with 1 (`2`).
   - Order becomes $[0, 1, 2]$, divergence becomes $[0, 0, 1]$.
3. Consuming column 1 (alleles `1, 1, 1`):
   - All rows have allele 1.
   - Order remains $[0, 1, 2]$, divergence becomes $[0, 0, 1]$.
4. Consuming column 2 (alleles `0, 1, 0` for rows `0, 1, 2`):
   - Rows with allele 0 are row 0 and row 2.
   - Row with allele 1 is row 1.
   - Stable partition places 0s before 1s:
     - 0-group: row 0, row 2
     - 1-group: row 1
   - New order at $k = 3$: **$[0, 2, 1]$**.
   - Suffix between row 0 (`0 1 0`) and row 2 (`1 1 0`): shared suffix is `1 0` (columns 1 and 2), start = 1.
   - Hence $div[1] = 1$.
   - Suffix between row 2 (`...0`) and row 1 (`...1`): empty shared suffix, length = 0, start = 3.
   - Hence $div[2] = 3$.
   - Divergence array at $k = 3$: **$[-, 1, 3]$**.

### How `query.c` Produces `(0, 2, 1, 3)`:
- At boundary $k = 3$, with $L = 2$, the eligibility cutoff is $k - L = 3 - 2 = 1$.
- Any adjacent row pair with $div[i] \le 1$ belongs to the same $L$-matching group.
- Since $div[1] = 1 \le 1$, rank 0 (row 0) and rank 1 (row 2) form a group $\{0, 2\}$.
- Next, before consuming column 3, `query.c` inspects their alleles at column 3:
  - Row 0 has allele **1** at column 3.
  - Row 2 has allele **0** at column 3.
  - They mismatch! This mismatch permanently closes their shared run.
- The start of the run is $div[1] = 1$.
- `query.c` emits the maximal match:
  ```text
  (0, 2, 1, 3)   [length = 3 - 1 = 2 >= L]
  ```

### Full Output for the 3-Row Fixture ($L = 2$):
- Boundary $k = 2$: Row 0 and Row 1 match on `[0, 2)` and mismatch at column 2 $\rightarrow$ emits `(0, 1, 0, 2)`.
- Boundary $k = 3$: Row 0 and Row 2 match on `[1, 3)` and mismatch at column 3 $\rightarrow$ emits `(0, 2, 1, 3)`.
- Boundary $k = 5$ (final $N$): Row 0 and Row 1 match on `[3, 5)` and reach the end of panel $\rightarrow$ emits `(0, 1, 3, 5)`.

**Sorted Canonical Output:**
```text
(0, 1, 0, 2)
(0, 1, 3, 5)
(0, 2, 1, 3)
```

---

## 4. Theory: Order, Divergence, and Range-Maximum Queries

### 1. Order Array ($order[i]$)
At marker boundary $k$, $order[i]$ stores the original row ID at rank $i$ when all rows are sorted by their processed prefix $[0, k)$ read **backward** (newest column $k-1$ first, down to column 0).
Because rows sharing identical suffixes end up adjacent, similarity search reduces to local group clustering.

### 2. Divergence Array ($divergence[i]$)
For $i > 0$, $divergence[i]$ stores the column index where the longest common suffix between adjacent rows $order[i-1]$ and $order[i]$ begins.
- Suffix length $= k - divergence[i]$.
- An empty shared suffix corresponds to $divergence[i] = k$ (length 0).
- Index 0 is a sentinel (set to 0) as rank 0 has no predecessor.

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

---

## 5. Algorithmic Complexity and Memory Costs

| Operation / Structure | Time Complexity | Working Space Complexity |
| :--- | :--- | :--- |
| PBWT State Initialization | $O(M)$ | $O(M)$ (Preallocated buffers) |
| Advancing 1 Column ($k \to k+1$) | $O(M)$ | $O(1)$ dynamic (swaps buffers) |
| Total PBWT Sweep ($N$ Columns) | **$O(MN)$** | **$O(M)$** |
| Segment Tree Construction | $O(M)$ (per boundary on demand) | $4M$ `size_t` preallocated |
| Segment Tree RMQ Query | $O(\log M)$ per emitted match | $O(1)$ |
| Match Reporting ($R$ matches) | $O(MN + R \log M)$ | $O(M)$ |
| Brute-Force Baseline (Oracle) | $O(M^2 N)$ | $O(1)$ |

### Space Management:
- No dynamic memory allocation (`malloc`/`free`) occurs inside the column sweep loop.
- All working buffers (`order_curr`, `order_next`, `div_curr`, `div_next`, `seg_tree`, and group scratch buffers) are allocated **once** during `pbwt_state_init()` and cleanly released on every exit path via `pbwt_state_free()`.

---

## 6. Integration Guide for Developer 2

When integrating Developer 1's PBWT engine into the team repository:

1. **Files Owned by Developer 1 to Copy Directly:**
   - `include/pbwt.h` $\rightarrow$ Team's `include/pbwt.h`
   - `src/pbwt_internal.h` $\rightarrow$ Team's `src/pbwt_internal.h`
   - `src/pbwt.c` $\rightarrow$ Team's `src/pbwt.c`
   - `src/query.c` $\rightarrow$ Team's `src/query.c`

2. **Standalone vs. Shared Interfaces to Check:**
   - `include/panel.h`: Developer 1's `include/panel.h` is a minimal, self-contained definition designed specifically so Developer 1 could build and test independently. Developer 2 owns the full `panel.h` with file I/O (`panel_read()`, `panel_free()`, sample metadata, and contig TSVs).
   - Before building the team repository, verify that Developer 2's `HaplotypePanel` provides:
     - `size_t num_rows;`
     - `size_t num_columns;`
     - `const uint8_t *alleles;` (column-major order: index = `col * num_rows + row`).
   - If field names differ, adjust `panel_get_allele()` in `include/panel.h` accordingly.

3. **Connecting with the CLI (`src/main.c`) and Benchmark (`bench/`):**
   - The CLI and benchmark simply invoke:
     ```c
     pbwt_find_matches(panel, min_len, match_sink_callback, user_context);
     ```
   - Returning `0` from the sink continues scanning; returning non-zero halts early and returns `PBWT_EARLY_STOP`.

---

## 7. Short Viva / Presentation Script (Say Aloud)

> *"In our project, I developed the core Positional Burrows–Wheeler Transform (PBWT) and maximal exact match engine.*  
> *At each marker column, PBWT maintains two arrays: the **order array**, which stably sorts haplotypes by their reversed prefix history, and the **divergence array**, which stores the start index of the longest common suffix between adjacent rows.*  
> *Because adjacent rows in PBWT order share the longest trailing matches, we can group matching haplotypes in linear $O(M)$ time.*  
> *When a marker column contains differing alleles, the match closes, and we extract the exact maximal start position in $O(\log M)$ time using a Range-Maximum Segment Tree over the divergence array.*  
> *This reduces the full matching time from the naive $O(M^2 N)$ down to $O(MN + R \log M)$ while using strictly $O(M)$ working memory."*
