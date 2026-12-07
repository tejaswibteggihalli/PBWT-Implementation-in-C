#include "pbwt_internal.h"

PbwtStatus pbwt_report_matches_at_boundary(PbwtSweepState *state,
                                           const HaplotypePanel *panel,
                                           size_t k,
                                           size_t min_len,
                                           bool is_final,
                                           PbwtMatchSink sink,
                                           void *user_data) {
    size_t m = state->num_rows;
    if (m < 2 || k < min_len) {
        return PBWT_SUCCESS;
    }

    size_t thresh = k - min_len;
    size_t start_rank = 0;

    while (start_rank < m) {
        /* Find maximal contiguous group where div_curr[r] <= thresh for all r in (start_rank, end_rank] */
        size_t end_rank = start_rank;
        while (end_rank + 1 < m && state->div_curr[end_rank + 1] <= thresh) {
            end_rank++;
        }

        size_t group_size = end_rank - start_rank + 1;
        if (group_size >= 2) {
            if (!is_final) {
                /* Interior boundary: check alleles at column k */
                size_t n0 = 0;
                size_t n1 = 0;
                for (size_t r = start_rank; r <= end_rank; ++r) {
                    size_t row_id = state->order_curr[r];
                    uint8_t bit = panel_get_allele(panel, row_id, k);
                    if (bit == 0) {
                        state->group_idx0[n0++] = r;
                    } else {
                        state->group_idx1[n1++] = r;
                    }
                }

                /* Emit only pairs across different allele sets (mismatch at column k closes the run) */
                if (n0 > 0 && n1 > 0) {
                    for (size_t i0 = 0; i0 < n0; ++i0) {
                        size_t p = state->group_idx0[i0];
                        for (size_t i1 = 0; i1 < n1; ++i1) {
                            size_t q = state->group_idx1[i1];
                            size_t r1 = (p < q) ? p : q;
                            size_t r2 = (p < q) ? q : p;

                            size_t start_col = pbwt_query_max_divergence(state, r1, r2);
                            size_t row_1 = state->order_curr[r1];
                            size_t row_2 = state->order_curr[r2];
                            size_t row_a = (row_1 < row_2) ? row_1 : row_2;
                            size_t row_b = (row_1 < row_2) ? row_2 : row_1;

                            PbwtMatch match;
                            match.row_a = row_a;
                            match.row_b = row_b;
                            match.start = start_col;
                            match.end = k;

                            if (sink(&match, user_data) != 0) {
                                return PBWT_EARLY_STOP;
                            }
                        }
                    }
                }
            } else {
                /* Final boundary k == N: all pairs in this group reach the end of panel */
                for (size_t p = start_rank; p < end_rank; ++p) {
                    for (size_t q = p + 1; q <= end_rank; ++q) {
                        size_t start_col = pbwt_query_max_divergence(state, p, q);
                        size_t row_1 = state->order_curr[p];
                        size_t row_2 = state->order_curr[q];
                        size_t row_a = (row_1 < row_2) ? row_1 : row_2;
                        size_t row_b = (row_1 < row_2) ? row_2 : row_1;

                        PbwtMatch match;
                        match.row_a = row_a;
                        match.row_b = row_b;
                        match.start = start_col;
                        match.end = k;

                        if (sink(&match, user_data) != 0) {
                            return PBWT_EARLY_STOP;
                        }
                    }
                }
            }
        }

        start_rank = end_rank + 1;
    }

    return PBWT_SUCCESS;
}

PbwtStatus pbwt_find_matches(const HaplotypePanel *panel,
                             size_t min_len,
                             PbwtMatchSink sink,
                             void *user_data) {
    if (!panel || !panel->alleles || min_len == 0 || !sink) {
        return PBWT_ERR_INVALID_ARG;
    }
    if (panel->num_rows == 0 || panel->num_columns == 0) {
        return PBWT_ERR_INVALID_ARG;
    }
    if (!panel_is_valid(panel)) {
        return PBWT_ERR_INVALID_ARG;
    }

    /* Panels with fewer than 2 rows have no distinct pairs */
    if (panel->num_rows < 2) {
        return PBWT_SUCCESS;
    }

    /* If requested minimum length exceeds number of columns, no match can qualify */
    if (min_len > panel->num_columns) {
        return PBWT_SUCCESS;
    }

    PbwtSweepState state;
    PbwtStatus status = pbwt_state_init(&state, panel->num_rows);
    if (status != PBWT_SUCCESS) {
        return status;
    }

    size_t n = panel->num_columns;
    for (size_t k = 0; k < n; ++k) {
        if (k >= min_len) {
            status = pbwt_report_matches_at_boundary(&state, panel, k, min_len, false, sink, user_data);
            if (status != PBWT_SUCCESS) {
                pbwt_state_free(&state);
                return status;
            }
        }
        pbwt_advance_column(&state, panel, k);
    }

    /* Final boundary at k == N */
    if (n >= min_len) {
        status = pbwt_report_matches_at_boundary(&state, panel, n, min_len, true, sink, user_data);
    }

    pbwt_state_free(&state);
    return status;
}
