#ifndef PBWT_INTERNAL_H
#define PBWT_INTERNAL_H

#include <stddef.h>
#include <stdint.h>
#include <stdbool.h>
#include "pbwt.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Internal sweep state maintaining PBWT arrays across marker boundaries.
 *
 * Arrays:
 * - order_curr[i]: Original row ID (0 <= ID < M) currently at PBWT rank i.
 * - div_curr[i]: For i > 0, the start column of the longest common suffix
 *   shared by rows at rank i-1 and rank i. Suffix length is (k - div_curr[i]).
 *   Index 0 is a sentinel (0) because rank 0 has no predecessor.
 * - order_next, div_next: Preallocated buffers for the next marker boundary.
 * - seg_tree: Segment tree over div_curr for O(log M) Range-Maximum Queries (RMQ).
 * - group_idx0, group_idx1: Preallocated scratch buffers to partition groups by alleles.
 */
typedef struct PbwtSweepState {
    size_t num_rows;        /**< M: Number of haplotypes */
    size_t *order_curr;     /**< PBWT order at current boundary k [M] */
    size_t *order_next;     /**< Buffer for order at boundary k+1 [M] */
    size_t *div_curr;       /**< Divergence array at boundary k [M] */
    size_t *div_next;       /**< Buffer for divergence at boundary k+1 [M] */
    size_t *seg_tree;       /**< Range-maximum segment tree buffer [4 * M] */
    size_t *group_idx0;     /**< Reusable buffer for rank indices with bit 0 [M] */
    size_t *group_idx1;     /**< Reusable buffer for rank indices with bit 1 [M] */
    bool seg_tree_built;    /**< True if seg_tree is built for div_curr at current k */
} PbwtSweepState;

/**
 * @brief Initialize the PBWT sweep state at boundary k = 0.
 *
 * Sets order_curr[i] = i and div_curr[i] = 0 for all i in [0, M).
 *
 * @param state Pointer to state structure to initialize.
 * @param num_rows Number of haplotypes M.
 * @return PBWT_SUCCESS on success, PBWT_ERR_OUT_OF_MEMORY if allocation fails,
 *         or PBWT_ERR_INVALID_ARG if state is NULL.
 */
PbwtStatus pbwt_state_init(PbwtSweepState *state, size_t num_rows);

/**
 * @brief Release all scratch memory allocated for the PBWT sweep state.
 *
 * Safe to call on partially initialized state.
 *
 * @param state Pointer to state structure.
 */
void pbwt_state_free(PbwtSweepState *state);

/**
 * @brief Advance the PBWT transform by consuming column k (moving to boundary k+1).
 *
 * Stable-partitions current order by alleles at column k (0s before 1s) and
 * updates divergence using running maxima in O(M) time. Swaps working buffers.
 *
 * @param state Active PBWT state.
 * @param panel Input panel containing binary alleles.
 * @param col Zero-based column index k to consume.
 */
void pbwt_advance_column(PbwtSweepState *state, const HaplotypePanel *panel, size_t col);

/**
 * @brief Ensure the range-maximum segment tree is built for the current divergence array.
 *
 * Builds the tree in O(M) time on first demand at boundary k.
 *
 * @param state Active PBWT state.
 */
void pbwt_ensure_seg_tree(PbwtSweepState *state);

/**
 * @brief Query the maximum divergence in range (p, q], i.e., max(div_curr[p+1 .. q]).
 *
 * For two rows at PBWT ranks p < q, this returns the start column of their
 * longest common suffix in [0, k). Takes O(log M) time.
 *
 * @param state Active PBWT state (seg_tree must be built).
 * @param p Lower rank index (0 <= p < q < M).
 * @param q Upper rank index.
 * @return size_t Start column of longest common suffix.
 */
size_t pbwt_query_max_divergence(PbwtSweepState *state, size_t p, size_t q);

/**
 * @brief Scan groups at boundary k and report maximal exact matches ending at k.
 *
 * Implemented in query.c.
 *
 * @param state Active PBWT state.
 * @param panel Input panel.
 * @param k Current marker boundary (k >= min_len).
 * @param min_len Positive minimum match length L.
 * @param is_final True if k == panel->num_columns (no subsequent column).
 * @param sink Callback function to receive matches.
 * @param user_data Caller context pointer.
 * @return PBWT_SUCCESS, PBWT_EARLY_STOP, or error code.
 */
PbwtStatus pbwt_report_matches_at_boundary(PbwtSweepState *state,
                                           const HaplotypePanel *panel,
                                           size_t k,
                                           size_t min_len,
                                           bool is_final,
                                           PbwtMatchSink sink,
                                           void *user_data);

#ifdef __cplusplus
}
#endif

#endif /* PBWT_INTERNAL_H */
