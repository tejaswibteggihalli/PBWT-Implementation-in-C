#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdbool.h>
#include "panel.h"
#include "pbwt.h"
#include "pbwt_internal.h"

/* -------------------------------------------------------------
 * Dynamic Match List for testing & canonical comparison
 * ------------------------------------------------------------- */
typedef struct {
    PbwtMatch *data;
    size_t count;
    size_t capacity;
} MatchList;

static void match_list_init(MatchList *list) {
    list->data = NULL;
    list->count = 0;
    list->capacity = 0;
}

static void match_list_free(MatchList *list) {
    free(list->data);
    list->data = NULL;
    list->count = 0;
    list->capacity = 0;
}

static void match_list_append(MatchList *list, const PbwtMatch *m) {
    if (list->count >= list->capacity) {
        size_t new_cap = (list->capacity == 0) ? 16 : list->capacity * 2;
        PbwtMatch *new_data = (PbwtMatch *)realloc(list->data, new_cap * sizeof(PbwtMatch));
        if (!new_data) {
            fprintf(stderr, "FATAL: Out of memory in test match_list_append\n");
            exit(2);
        }
        list->data = new_data;
        list->capacity = new_cap;
    }
    list->data[list->count++] = *m;
}

static int compare_matches(const void *a, const void *b) {
    const PbwtMatch *m1 = (const PbwtMatch *)a;
    const PbwtMatch *m2 = (const PbwtMatch *)b;
    if (m1->row_a != m2->row_a) return (m1->row_a < m2->row_a) ? -1 : 1;
    if (m1->row_b != m2->row_b) return (m1->row_b < m2->row_b) ? -1 : 1;
    if (m1->start != m2->start) return (m1->start < m2->start) ? -1 : 1;
    if (m1->end != m2->end) return (m1->end < m2->end) ? -1 : 1;
    return 0;
}

static void match_list_sort(MatchList *list) {
    if (list->count > 1) {
        qsort(list->data, list->count, sizeof(PbwtMatch), compare_matches);
    }
}

static bool match_list_equals(const MatchList *a, const MatchList *b) {
    if (a->count != b->count) {
        return false;
    }
    for (size_t i = 0; i < a->count; ++i) {
        if (a->data[i].row_a != b->data[i].row_a ||
            a->data[i].row_b != b->data[i].row_b ||
            a->data[i].start != b->data[i].start ||
            a->data[i].end != b->data[i].end) {
            return false;
        }
    }
    return true;
}

static int sink_to_match_list(const PbwtMatch *match, void *user_data) {
    MatchList *list = (MatchList *)user_data;
    match_list_append(list, match);
    return 0;
}

/* -------------------------------------------------------------
 * Independent Test-Only Brute-Force Oracle
 * Scans each pair (r1, r2) independently column by column
 * ------------------------------------------------------------- */
static void brute_force_oracle(const HaplotypePanel *panel, size_t min_len, MatchList *out) {
    size_t m = panel->num_rows;
    size_t n = panel->num_columns;
    if (m < 2 || min_len == 0 || min_len > n) {
        return;
    }

    for (size_t r1 = 0; r1 < m - 1; ++r1) {
        for (size_t r2 = r1 + 1; r2 < m; ++r2) {
            bool in_match = false;
            size_t start_col = 0;
            for (size_t c = 0; c < n; ++c) {
                uint8_t b1 = panel_get_allele(panel, r1, c);
                uint8_t b2 = panel_get_allele(panel, r2, c);
                if (b1 == b2) {
                    if (!in_match) {
                        in_match = true;
                        start_col = c;
                    }
                } else {
                    if (in_match) {
                        size_t len = c - start_col;
                        if (len >= min_len) {
                            PbwtMatch match = { r1, r2, start_col, c };
                            match_list_append(out, &match);
                        }
                        in_match = false;
                    }
                }
            }
            if (in_match) {
                size_t len = n - start_col;
                if (len >= min_len) {
                    PbwtMatch match = { r1, r2, start_col, n };
                    match_list_append(out, &match);
                }
            }
        }
    }
}

/* Helper to convert row strings to column-major buffer */
static uint8_t *make_panel_data(size_t m, size_t n, const char *rows[]) {
    uint8_t *buf = (uint8_t *)malloc(m * n * sizeof(uint8_t));
    if (!buf) return NULL;
    for (size_t r = 0; r < m; ++r) {
        for (size_t c = 0; c < n; ++c) {
            buf[c * m + r] = (uint8_t)(rows[r][c] - '0');
        }
    }
    return buf;
}

/* -------------------------------------------------------------
 * Test Cases
 * ------------------------------------------------------------- */

static bool test_three_row_fixture(void) {
    const char *rows[] = {
        "01011",
        "01111",
        "11001"
    };
    size_t m = 3, n = 5, l = 2;
    uint8_t *data = make_panel_data(m, n, rows);
    HaplotypePanel panel = { m, n, data };

    /* 1. Verify sweep order and divergence at k=3 */
    PbwtSweepState state;
    pbwt_state_init(&state, m);
    for (size_t col = 0; col < 3; ++col) {
        pbwt_advance_column(&state, &panel, col);
    }
    bool sweep_ok = (state.order_curr[0] == 0 && state.order_curr[1] == 2 && state.order_curr[2] == 1 &&
                     state.div_curr[1] == 1 && state.div_curr[2] == 3);
    pbwt_state_free(&state);

    if (!sweep_ok) {
        fprintf(stderr, "FAIL: 3-row fixture sweep state at k=3 incorrect\n");
        free(data);
        return false;
    }

    /* 2. Verify matches against expected TSV */
    MatchList pbwt_matches;
    match_list_init(&pbwt_matches);
    pbwt_find_matches(&panel, l, sink_to_match_list, &pbwt_matches);
    match_list_sort(&pbwt_matches);

    bool matches_ok = (pbwt_matches.count == 3 &&
                       pbwt_matches.data[0].row_a == 0 && pbwt_matches.data[0].row_b == 1 &&
                       pbwt_matches.data[0].start == 0 && pbwt_matches.data[0].end == 2 &&
                       pbwt_matches.data[1].row_a == 0 && pbwt_matches.data[1].row_b == 1 &&
                       pbwt_matches.data[1].start == 3 && pbwt_matches.data[1].end == 5 &&
                       pbwt_matches.data[2].row_a == 0 && pbwt_matches.data[2].row_b == 2 &&
                       pbwt_matches.data[2].start == 1 && pbwt_matches.data[2].end == 3);

    match_list_free(&pbwt_matches);
    free(data);
    return matches_ok;
}

static bool test_presentation_four_row_fixture(void) {
    const char *rows[] = {
        "010011", /* Row 0 (A) */
        "110011", /* Row 1 (B) */
        "010111", /* Row 2 (C) */
        "101000"  /* Row 3 (D) */
    };
    size_t m = 4, n = 6;
    uint8_t *data = make_panel_data(m, n, rows);
    HaplotypePanel panel = { m, n, data };

    PbwtSweepState state;
    pbwt_state_init(&state, m);
    for (size_t col = 0; col < n; ++col) {
        pbwt_advance_column(&state, &panel, col);
    }

    /* Check order D (3), A (0), B (1), C (2) */
    bool order_ok = (state.order_curr[0] == 3 && state.order_curr[1] == 0 &&
                     state.order_curr[2] == 1 && state.order_curr[3] == 2);
    /* Check divergence 6, 1, 4 for A, B, C */
    bool div_ok = (state.div_curr[1] == 6 && state.div_curr[2] == 1 && state.div_curr[3] == 4);

    pbwt_state_free(&state);

    /* Compare PBWT matches with brute-force oracle */
    MatchList pbwt_list, bf_list;
    match_list_init(&pbwt_list);
    match_list_init(&bf_list);

    pbwt_find_matches(&panel, 2, sink_to_match_list, &pbwt_list);
    brute_force_oracle(&panel, 2, &bf_list);

    match_list_sort(&pbwt_list);
    match_list_sort(&bf_list);

    bool matches_ok = match_list_equals(&pbwt_list, &bf_list);

    match_list_free(&pbwt_list);
    match_list_free(&bf_list);
    free(data);

    return order_ok && div_ok && matches_ok;
}

static bool test_single_row(void) {
    const char *rows[] = { "010101" };
    size_t m = 1, n = 6;
    uint8_t *data = make_panel_data(m, n, rows);
    HaplotypePanel panel = { m, n, data };

    MatchList list;
    match_list_init(&list);
    PbwtStatus status = pbwt_find_matches(&panel, 1, sink_to_match_list, &list);

    bool ok = (status == PBWT_SUCCESS && list.count == 0);
    match_list_free(&list);
    free(data);
    return ok;
}

static bool test_identical_rows(void) {
    /* 4 identical rows: all pairs (0,1), (0,2), (0,3), (1,2), (1,3), (2,3) must match on [0, 5) */
    const char *rows[] = {
        "10110",
        "10110",
        "10110",
        "10110"
    };
    size_t m = 4, n = 5, l = 2;
    uint8_t *data = make_panel_data(m, n, rows);
    HaplotypePanel panel = { m, n, data };

    MatchList pbwt_list, bf_list;
    match_list_init(&pbwt_list);
    match_list_init(&bf_list);

    pbwt_find_matches(&panel, l, sink_to_match_list, &pbwt_list);
    brute_force_oracle(&panel, l, &bf_list);

    match_list_sort(&pbwt_list);
    match_list_sort(&bf_list);

    /* 4 choose 2 = 6 pairs */
    bool ok = (pbwt_list.count == 6 && match_list_equals(&pbwt_list, &bf_list));

    match_list_free(&pbwt_list);
    match_list_free(&bf_list);
    free(data);
    return ok;
}

static bool test_length_boundaries(void) {
    const char *rows[] = {
        "010110",
        "010010"
    };
    size_t m = 2, n = 6;
    uint8_t *data = make_panel_data(m, n, rows);
    HaplotypePanel panel = { m, n, data };

    /* L = 1: should find [0, 3) and [4, 6) */
    MatchList l1, bf1;
    match_list_init(&l1);
    match_list_init(&bf1);
    pbwt_find_matches(&panel, 1, sink_to_match_list, &l1);
    brute_force_oracle(&panel, 1, &bf1);
    match_list_sort(&l1);
    match_list_sort(&bf1);
    bool ok_l1 = match_list_equals(&l1, &bf1);
    match_list_free(&l1);
    match_list_free(&bf1);

    /* L = N (6): rows are not fully identical, so 0 matches */
    MatchList ln;
    match_list_init(&ln);
    pbwt_find_matches(&panel, 6, sink_to_match_list, &ln);
    bool ok_ln = (ln.count == 0);
    match_list_free(&ln);

    /* L > N (7): 0 matches */
    MatchList l_greater;
    match_list_init(&l_greater);
    pbwt_find_matches(&panel, 7, sink_to_match_list, &l_greater);
    bool ok_lg = (l_greater.count == 0);
    match_list_free(&l_greater);

    free(data);
    return ok_l1 && ok_ln && ok_lg;
}

static bool test_all_pairs_fail_min_length(void) {
    const char *rows[] = {
        "010101",
        "101010",
        "010101"
    };
    size_t m = 3, n = 6;
    uint8_t *data = make_panel_data(m, n, rows);
    HaplotypePanel panel = { m, n, data };

    /* With L = 7 > 6, nothing qualifies */
    MatchList list;
    match_list_init(&list);
    pbwt_find_matches(&panel, 7, sink_to_match_list, &list);
    bool ok = (list.count == 0);
    match_list_free(&list);
    free(data);
    return ok;
}

static bool test_multiple_separate_runs(void) {
    /* Pair (0, 1) matches at [0, 2) and [4, 7) */
    const char *rows[] = {
        "1100111",
        "1111111"
    };
    size_t m = 2, n = 7;
    uint8_t *data = make_panel_data(m, n, rows);
    HaplotypePanel panel = { m, n, data };

    MatchList pbwt_list, bf_list;
    match_list_init(&pbwt_list);
    match_list_init(&bf_list);

    pbwt_find_matches(&panel, 2, sink_to_match_list, &pbwt_list);
    brute_force_oracle(&panel, 2, &bf_list);

    match_list_sort(&pbwt_list);
    match_list_sort(&bf_list);

    bool ok = (pbwt_list.count == 2 && match_list_equals(&pbwt_list, &bf_list));

    match_list_free(&pbwt_list);
    match_list_free(&bf_list);
    free(data);
    return ok;
}

static int early_stop_sink(const PbwtMatch *match, void *user_data) {
    (void)match;
    size_t *count = (size_t *)user_data;
    (*count)++;
    return 1; /* Request immediate stop */
}

static bool test_early_stop_callback(void) {
    const char *rows[] = {
        "00000",
        "00000",
        "00000"
    };
    size_t m = 3, n = 5;
    uint8_t *data = make_panel_data(m, n, rows);
    HaplotypePanel panel = { m, n, data };

    size_t called_count = 0;
    PbwtStatus status = pbwt_find_matches(&panel, 2, early_stop_sink, &called_count);

    bool ok = (status == PBWT_EARLY_STOP && called_count == 1);
    free(data);
    return ok;
}

static bool test_invalid_arguments(void) {
    uint8_t dummy[4] = {0, 1, 0, 1};
    HaplotypePanel valid_panel = { 2, 2, dummy };

    /* L == 0 */
    if (pbwt_find_matches(&valid_panel, 0, sink_to_match_list, NULL) != PBWT_ERR_INVALID_ARG) return false;
    /* NULL panel */
    if (pbwt_find_matches(NULL, 1, sink_to_match_list, NULL) != PBWT_ERR_INVALID_ARG) return false;
    /* NULL sink */
    if (pbwt_find_matches(&valid_panel, 1, NULL, NULL) != PBWT_ERR_INVALID_ARG) return false;
    /* Zero rows */
    HaplotypePanel p_zero_r = { 0, 2, dummy };
    if (pbwt_find_matches(&p_zero_r, 1, sink_to_match_list, NULL) != PBWT_ERR_INVALID_ARG) return false;
    /* Zero cols */
    HaplotypePanel p_zero_c = { 2, 0, dummy };
    if (pbwt_find_matches(&p_zero_c, 1, sink_to_match_list, NULL) != PBWT_ERR_INVALID_ARG) return false;
    /* Non-binary allele (value 2) */
    uint8_t non_bin[4] = {0, 2, 0, 1};
    HaplotypePanel p_non_bin = { 2, 2, non_bin };
    if (pbwt_find_matches(&p_non_bin, 1, sink_to_match_list, NULL) != PBWT_ERR_INVALID_ARG) return false;

    return true;
}

/* -------------------------------------------------------------
 * Fuzzing with Randomized Panels across variable M, N, L
 * ------------------------------------------------------------- */
static uint32_t simple_prng(uint32_t *state) {
    /* Linear Congruential Generator (LCG) */
    *state = (*state * 1664525u + 1013904223u);
    return *state;
}

static bool test_random_panels_fuzzing(void) {
    uint32_t seed = 42;
    size_t num_trials = 60;

    for (size_t t = 0; t < num_trials; ++t) {
        size_t m = 2 + (simple_prng(&seed) % 12); /* 2 to 13 rows */
        size_t n = 5 + (simple_prng(&seed) % 20); /* 5 to 24 columns */
        size_t l = 1 + (simple_prng(&seed) % 5);  /* 1 to 5 min_len */

        uint8_t *buf = (uint8_t *)malloc(m * n * sizeof(uint8_t));
        if (!buf) return false;

        for (size_t i = 0; i < m * n; ++i) {
            buf[i] = (uint8_t)(simple_prng(&seed) % 2);
        }

        HaplotypePanel panel = { m, n, buf };

        MatchList pbwt_list, bf_list;
        match_list_init(&pbwt_list);
        match_list_init(&bf_list);

        PbwtStatus status = pbwt_find_matches(&panel, l, sink_to_match_list, &pbwt_list);
        if (status != PBWT_SUCCESS) {
            fprintf(stderr, "FAIL: Trial %zu failed with status %d\n", t, (int)status);
            free(buf);
            match_list_free(&pbwt_list);
            match_list_free(&bf_list);
            return false;
        }

        brute_force_oracle(&panel, l, &bf_list);

        match_list_sort(&pbwt_list);
        match_list_sort(&bf_list);

        bool eq = match_list_equals(&pbwt_list, &bf_list);
        if (!eq) {
            fprintf(stderr, "FAIL: Fuzzing trial %zu discrepancy! M=%zu, N=%zu, L=%zu\n", t, m, n, l);
            fprintf(stderr, "  PBWT match count = %zu, Brute force match count = %zu\n",
                    pbwt_list.count, bf_list.count);
            free(buf);
            match_list_free(&pbwt_list);
            match_list_free(&bf_list);
            return false;
        }

        match_list_free(&pbwt_list);
        match_list_free(&bf_list);
        free(buf);
    }
    return true;
}

/* -------------------------------------------------------------
 * Main Test Runner
 * ------------------------------------------------------------- */
typedef struct {
    const char *name;
    bool (*func)(void);
} TestCase;

int main(void) {
    printf("====================================================================\n");
    printf(" PBWT Test Suite: Developer 1 Verification\n");
    printf("====================================================================\n");

    TestCase tests[] = {
        { "Three-Row Fixture (Spec & Fixture matches)", test_three_row_fixture },
        { "Presentation Slide 8 Four-Row Fixture", test_presentation_four_row_fixture },
        { "Single Row Panel (M=1)", test_single_row },
        { "Identical Rows (Complete Pairwise Matching)", test_identical_rows },
        { "Length Boundaries (L=1, L=N, L>N)", test_length_boundaries },
        { "All Pairs Fail Minimum Length", test_all_pairs_fail_min_length },
        { "Multiple Separate Runs per Pair", test_multiple_separate_runs },
        { "Early Stop Callback Termination", test_early_stop_callback },
        { "Invalid Arguments Handling", test_invalid_arguments },
        { "Random Panels Fuzzing (60 Seeded Trials vs Brute Force Oracle)", test_random_panels_fuzzing }
    };

    size_t num_tests = sizeof(tests) / sizeof(tests[0]);
    size_t passed = 0;

    for (size_t i = 0; i < num_tests; ++i) {
        printf("[RUN]  %s ... ", tests[i].name);
        fflush(stdout);
        bool result = tests[i].func();
        if (result) {
            printf("PASSED\n");
            passed++;
        } else {
            printf("FAILED\n");
        }
    }

    printf("====================================================================\n");
    printf(" TEST RESULTS: %zu / %zu tests passed.\n", passed, num_tests);
    printf("====================================================================\n");

    return (passed == num_tests) ? 0 : 1;
}
