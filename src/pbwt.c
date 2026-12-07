#include "pbwt_internal.h"
#include <stdlib.h>
#include <string.h>

PbwtStatus pbwt_state_init(PbwtSweepState *state, size_t num_rows) {
    if (!state) {
        return PBWT_ERR_INVALID_ARG;
    }
    memset(state, 0, sizeof(*state));
    state->num_rows = num_rows;

    if (num_rows == 0) {
        return PBWT_SUCCESS;
    }

    /* Overflow check for array allocations */
    if (num_rows > SIZE_MAX / sizeof(size_t) || num_rows > SIZE_MAX / (4 * sizeof(size_t))) {
        return PBWT_ERR_INVALID_ARG;
    }

    state->order_curr = (size_t *)malloc(num_rows * sizeof(size_t));
    state->order_next = (size_t *)malloc(num_rows * sizeof(size_t));
    state->div_curr = (size_t *)malloc(num_rows * sizeof(size_t));
    state->div_next = (size_t *)malloc(num_rows * sizeof(size_t));
    state->seg_tree = (size_t *)malloc(4 * num_rows * sizeof(size_t));
    state->group_idx0 = (size_t *)malloc(num_rows * sizeof(size_t));
    state->group_idx1 = (size_t *)malloc(num_rows * sizeof(size_t));

    if (!state->order_curr || !state->order_next || !state->div_curr ||
        !state->div_next || !state->seg_tree || !state->group_idx0 || !state->group_idx1) {
        pbwt_state_free(state);
        return PBWT_ERR_OUT_OF_MEMORY;
    }

    /* Initial state at boundary k = 0: identity order, zero divergence */
    for (size_t i = 0; i < num_rows; ++i) {
        state->order_curr[i] = i;
        state->div_curr[i] = 0;
    }
    state->seg_tree_built = false;

    return PBWT_SUCCESS;
}

void pbwt_state_free(PbwtSweepState *state) {
    if (!state) {
        return;
    }
    free(state->order_curr);
    free(state->order_next);
    free(state->div_curr);
    free(state->div_next);
    free(state->seg_tree);
    free(state->group_idx0);
    free(state->group_idx1);

    state->order_curr = NULL;
    state->order_next = NULL;
    state->div_curr = NULL;
    state->div_next = NULL;
    state->seg_tree = NULL;
    state->group_idx0 = NULL;
    state->group_idx1 = NULL;
    state->num_rows = 0;
    state->seg_tree_built = false;
}

/* Range-Maximum Segment Tree routines */
static void seg_tree_build(size_t *tree, const size_t *div, size_t node, size_t start, size_t end) {
    if (start == end) {
        tree[node] = div[start];
        return;
    }
    size_t mid = start + (end - start) / 2;
    size_t left_child = 2 * node;
    size_t right_child = 2 * node + 1;

    seg_tree_build(tree, div, left_child, start, mid);
    seg_tree_build(tree, div, right_child, mid + 1, end);

    size_t left_val = tree[left_child];
    size_t right_val = tree[right_child];
    tree[node] = (left_val >= right_val) ? left_val : right_val;
}

static size_t seg_tree_query(const size_t *tree, size_t node, size_t start, size_t end,
                             size_t ql, size_t qr) {
    if (ql <= start && end <= qr) {
        return tree[node];
    }
    size_t mid = start + (end - start) / 2;
    size_t left_child = 2 * node;
    size_t right_child = 2 * node + 1;

    if (qr <= mid) {
        return seg_tree_query(tree, left_child, start, mid, ql, qr);
    }
    if (ql > mid) {
        return seg_tree_query(tree, right_child, mid + 1, end, ql, qr);
    }

    size_t v_left = seg_tree_query(tree, left_child, start, mid, ql, qr);
    size_t v_right = seg_tree_query(tree, right_child, mid + 1, end, ql, qr);
    return (v_left >= v_right) ? v_left : v_right;
}

void pbwt_ensure_seg_tree(PbwtSweepState *state) {
    if (!state || state->seg_tree_built || state->num_rows == 0) {
        return;
    }
    seg_tree_build(state->seg_tree, state->div_curr, 1, 0, state->num_rows - 1);
    state->seg_tree_built = true;
}

size_t pbwt_query_max_divergence(PbwtSweepState *state, size_t p, size_t q) {
    if (p + 1 > q || q >= state->num_rows) {
        return 0;
    }
    /* Immediate neighbors: O(1) direct lookup */
    if (p + 1 == q) {
        return state->div_curr[q];
    }
    /* Non-adjacent: Range-Maximum Query over div_curr[p+1 .. q] */
    pbwt_ensure_seg_tree(state);
    return seg_tree_query(state->seg_tree, 1, 0, state->num_rows - 1, p + 1, q);
}

void pbwt_advance_column(PbwtSweepState *state, const HaplotypePanel *panel, size_t col) {
    size_t m = state->num_rows;
    if (m <= 1) {
        return;
    }

    /* Count number of 0s in current PBWT order at marker column col */
    size_t count_zeros = 0;
    for (size_t i = 0; i < m; ++i) {
        size_t row = state->order_curr[i];
        if (panel_get_allele(panel, row, col) == 0) {
            count_zeros++;
        }
    }

    /* Pointers into next buffers: 0s start at 0, 1s start at count_zeros */
    size_t u = 0;
    size_t v = count_zeros;

    /* Running maximum divergence tracking (Durbin 2014, Algorithm 2) */
    size_t p = col + 1;
    size_t q = col + 1;

    for (size_t i = 0; i < m; ++i) {
        size_t d = state->div_curr[i];
        if (d > p) {
            p = d;
        }
        if (d > q) {
            q = d;
        }

        size_t row = state->order_curr[i];
        uint8_t bit = panel_get_allele(panel, row, col);

        if (bit == 0) {
            state->order_next[u] = row;
            state->div_next[u] = p;
            p = 0;
            u++;
        } else {
            state->order_next[v] = row;
            state->div_next[v] = q;
            q = 0;
            v++;
        }
    }

    /* Index 0 sentinel: rank 0 has no predecessor */
    state->div_next[0] = 0;

    /* Divergence between the last 0 and the first 1 */
    if (count_zeros > 0 && count_zeros < m) {
        state->div_next[count_zeros] = col + 1;
    }

    /* Swap working buffers */
    size_t *tmp_o = state->order_curr;
    state->order_curr = state->order_next;
    state->order_next = tmp_o;

    size_t *tmp_d = state->div_curr;
    state->div_curr = state->div_next;
    state->div_next = tmp_d;

    /* Invalidate segment tree for newly installed divergence array */
    state->seg_tree_built = false;
}
