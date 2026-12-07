#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "panel.h"
#include "pbwt.h"
#include "pbwt_internal.h"

#define MAX_MATCHES 256

typedef struct {
    PbwtMatch records[MAX_MATCHES];
    size_t count;
} MatchBuffer;

static int match_collector(const PbwtMatch *match, void *user_data) {
    MatchBuffer *buf = (MatchBuffer *)user_data;
    if (buf->count < MAX_MATCHES) {
        buf->records[buf->count++] = *match;
    }
    return 0; /* Continue search */
}

static int compare_matches(const void *a, const void *b) {
    const PbwtMatch *m1 = (const PbwtMatch *)a;
    const PbwtMatch *m2 = (const PbwtMatch *)b;
    if (m1->row_a != m2->row_a) {
        return (m1->row_a < m2->row_a) ? -1 : 1;
    }
    if (m1->row_b != m2->row_b) {
        return (m1->row_b < m2->row_b) ? -1 : 1;
    }
    if (m1->start != m2->start) {
        return (m1->start < m2->start) ? -1 : 1;
    }
    if (m1->end != m2->end) {
        return (m1->end < m2->end) ? -1 : 1;
    }
    return 0;
}

/* Helper to convert string array of rows into column-major uint8_t buffer */
static uint8_t *create_column_major(size_t m, size_t n, const char *rows[]) {
    uint8_t *buf = (uint8_t *)malloc(m * n * sizeof(uint8_t));
    if (!buf) return NULL;
    for (size_t r = 0; r < m; ++r) {
        for (size_t c = 0; c < n; ++c) {
            buf[c * m + r] = (uint8_t)(rows[r][c] - '0');
        }
    }
    return buf;
}

int main(void) {
    printf("====================================================================\n");
    printf(" PBWT-Implementation-in-C: Developer 1 Core Demonstration\n");
    printf(" Positional Burrows-Wheeler Transform & Maximal Exact Matches\n");
    printf(" RVCE CSE DSA PBL Project (CSE F)\n");
    printf("====================================================================\n\n");

    /* -------------------------------------------------------------
     * Fixture 1: Three-Row Panel from Durbin 2014 & Project Spec
     * 3 rows, 5 markers:
     *   Row 0: 01011
     *   Row 1: 01111
     *   Row 2: 11001
     * ------------------------------------------------------------- */
    printf("--- [Part 1] Three-Row Panel Verification (M=3, N=5, L=2) ---\n");
    const char *fixture1_rows[] = {
        "01011",
        "01111",
        "11001"
    };
    size_t m1 = 3, n1 = 5, l1 = 2;
    uint8_t *alleles1 = create_column_major(m1, n1, fixture1_rows);
    if (!alleles1) {
        fprintf(stderr, "Error: Memory allocation failed for alleles1\n");
        return 1;
    }

    HaplotypePanel panel1 = { m1, n1, alleles1 };

    /* Trace transform state at boundary k = 3 */
    PbwtSweepState state1;
    if (pbwt_state_init(&state1, m1) != PBWT_SUCCESS) {
        fprintf(stderr, "Error initializing PBWT sweep state\n");
        free(alleles1);
        return 1;
    }

    for (size_t col = 0; col < 3; ++col) {
        pbwt_advance_column(&state1, &panel1, col);
    }

    printf("PBWT State after k=3 markers:\n");
    printf("  Order array (original row IDs): [%zu, %zu, %zu]\n",
           state1.order_curr[0], state1.order_curr[1], state1.order_curr[2]);
    printf("  Divergence array: [sentinel, d[1]=%zu, d[2]=%zu]\n",
           state1.div_curr[1], state1.div_curr[2]);
    printf("  Verification at k=3:\n");
    printf("    - Expected order: [0, 2, 1] -> %s\n",
           (state1.order_curr[0] == 0 && state1.order_curr[1] == 2 && state1.order_curr[2] == 1)
               ? "MATCH (PASS)" : "MISMATCH (FAIL)");
    printf("    - Expected divergence: d[1]=1, d[2]=3 -> %s\n",
           (state1.div_curr[1] == 1 && state1.div_curr[2] == 3)
               ? "MATCH (PASS)" : "MISMATCH (FAIL)");
    printf("    - Suffix row 0 & 2: '10' over columns [1, 3), length = 2.\n");
    printf("    - Column 3 bit: row 0 has '1', row 2 has '0' -> mismatch closes [1, 3).\n\n");

    pbwt_state_free(&state1);

    /* Run full maximal match query with L = 2 */
    MatchBuffer buf1 = { .count = 0 };
    PbwtStatus status1 = pbwt_find_matches(&panel1, l1, match_collector, &buf1);
    if (status1 != PBWT_SUCCESS) {
        fprintf(stderr, "Error finding matches: status %d\n", (int)status1);
        free(alleles1);
        return 1;
    }

    printf("Emitted Matches in Discovery Order (L=%zu):\n", l1);
    for (size_t i = 0; i < buf1.count; ++i) {
        printf("  Match %zu: (%zu, %zu, %zu, %zu) [length = %zu]\n",
               i + 1, buf1.records[i].row_a, buf1.records[i].row_b,
               buf1.records[i].start, buf1.records[i].end,
               buf1.records[i].end - buf1.records[i].start);
    }

    /* Sort matches lexicographically for canonical verification */
    qsort(buf1.records, buf1.count, sizeof(PbwtMatch), compare_matches);

    printf("\nSorted Match Records (Canonical Form):\n");
    for (size_t i = 0; i < buf1.count; ++i) {
        printf("  (%zu, %zu, %zu, %zu)\n",
               buf1.records[i].row_a, buf1.records[i].row_b,
               buf1.records[i].start, buf1.records[i].end);
    }

    /* Expected matches from tests/fixtures/matches-min-2.tsv */
    printf("\nExpected Output Comparison:\n");
    printf("  Expected: (0, 1, 0, 2), (0, 1, 3, 5), (0, 2, 1, 3)\n");
    int pass1 = (buf1.count == 3 &&
                 buf1.records[0].row_a == 0 && buf1.records[0].row_b == 1 &&
                 buf1.records[0].start == 0 && buf1.records[0].end == 2 &&
                 buf1.records[1].row_a == 0 && buf1.records[1].row_b == 1 &&
                 buf1.records[1].start == 3 && buf1.records[1].end == 5 &&
                 buf1.records[2].row_a == 0 && buf1.records[2].row_b == 2 &&
                 buf1.records[2].start == 1 && buf1.records[2].end == 3);
    printf("  Status: %s\n\n", pass1 ? "ALL 3 MATCHES VERIFIED (SUCCESS)" : "VERIFICATION FAILED");
    free(alleles1);

    /* -------------------------------------------------------------
     * Fixture 2: Four-Row Panel from Presentation Slide 8
     * 4 rows, 6 markers:
     *   A (Row 0): 010011
     *   B (Row 1): 110011
     *   C (Row 2): 010111
     *   D (Row 3): 101000
     * ------------------------------------------------------------- */
    printf("--- [Part 2] Presentation Slide 8 Four-Row Example (M=4, N=6) ---\n");
    const char *fixture2_rows[] = {
        "010011", /* Row A (0) */
        "110011", /* Row B (1) */
        "010111", /* Row C (2) */
        "101000"  /* Row D (3) */
    };
    size_t m2 = 4, n2 = 6;
    uint8_t *alleles2 = create_column_major(m2, n2, fixture2_rows);
    if (!alleles2) {
        fprintf(stderr, "Error allocating alleles2\n");
        return 1;
    }

    HaplotypePanel panel2 = { m2, n2, alleles2 };

    PbwtSweepState state2;
    pbwt_state_init(&state2, m2);
    for (size_t col = 0; col < n2; ++col) {
        pbwt_advance_column(&state2, &panel2, col);
    }

    const char *row_names[] = { "A", "B", "C", "D" };
    printf("PBWT State after all k=6 markers:\n");
    printf("  Order array ranks:\n");
    for (size_t i = 0; i < m2; ++i) {
        printf("    Rank %zu: Row %zu (%s)\n", i, state2.order_curr[i], row_names[state2.order_curr[i]]);
    }
    printf("  Divergence array:\n");
    printf("    Rank 0: sentinel\n");
    for (size_t i = 1; i < m2; ++i) {
        printf("    Rank %zu (%s with %s): d[%zu] = %zu (shared suffix length = %zu)\n",
               i, row_names[state2.order_curr[i]], row_names[state2.order_curr[i - 1]],
               i, state2.div_curr[i], n2 - state2.div_curr[i]);
    }

    printf("  Verification against presentation slide 8:\n");
    printf("    - Expected order: D, A, B, C (3, 0, 1, 2) -> %s\n",
           (state2.order_curr[0] == 3 && state2.order_curr[1] == 0 &&
            state2.order_curr[2] == 1 && state2.order_curr[3] == 2)
               ? "MATCH (PASS)" : "MISMATCH (FAIL)");
    printf("    - Expected divergence for A, B, C: d[1]=6, d[2]=1, d[3]=4 -> %s\n",
           (state2.div_curr[1] == 6 && state2.div_curr[2] == 1 && state2.div_curr[3] == 4)
               ? "MATCH (PASS)" : "MISMATCH (FAIL)");
    printf("    - Shared suffix between A & B: cols [1, 6) '10011' (length 5).\n\n");

    pbwt_state_free(&state2);

    /* Run full match search with L = 2 on Slide 8 panel */
    MatchBuffer buf2 = { .count = 0 };
    pbwt_find_matches(&panel2, 2, match_collector, &buf2);
    qsort(buf2.records, buf2.count, sizeof(PbwtMatch), compare_matches);

    printf("Maximal matches of length >= 2 for Slide 8 panel:\n");
    for (size_t i = 0; i < buf2.count; ++i) {
        printf("  (%zu, %zu, %zu, %zu) [%s & %s, cols [%zu, %zu), len=%zu]\n",
               buf2.records[i].row_a, buf2.records[i].row_b,
               buf2.records[i].start, buf2.records[i].end,
               row_names[buf2.records[i].row_a], row_names[buf2.records[i].row_b],
               buf2.records[i].start, buf2.records[i].end,
               buf2.records[i].end - buf2.records[i].start);
    }
    free(alleles2);

    printf("\n====================================================================\n");
    printf(" Demonstration completed successfully!\n");
    printf("====================================================================\n");
    return (pass1 ? 0 : 1);
}
