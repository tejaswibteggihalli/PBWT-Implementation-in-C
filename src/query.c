#include "pbwt_internal.h"
#include <stdlib.h>

static bool emit_match(PbwtColumn column, size_t left, size_t right, size_t start, size_t end,
                       PbwtMatchSink sink, void *context) {
    size_t a = column.order[left];
    size_t b = column.order[right];
    PbwtMatch match = {a < b ? a : b, a < b ? b : a, start, end};
    return sink(&match, context);
}

static bool report_block(PbwtColumn column, size_t first, size_t last, const uint8_t *next_alleles,
                         size_t end, PbwtMatchSink sink, void *context) {
    size_t zeros = 0;
    if (next_alleles != NULL) {
        for (size_t rank = first; rank < last; rank++) {
            zeros += next_alleles[column.order[rank]] == 0;
        }
        if (zeros == 0 || zeros == last - first) {
            return true;
        }
    }
    uint8_t minority = zeros <= last - first - zeros ? 0 : 1;

    for (size_t rank = first; rank < last; rank++) {
        if (next_alleles != NULL && next_alleles[column.order[rank]] != minority) {
            continue;
        }

        // Charge each scan of a mixed block to one row of its minority allele.
        // Each cross-allele pair is visited once, and block size is at most
        // twice the number of opposite-allele rows visited by that scan.
        size_t start = 0;
        if (next_alleles != NULL) {
            for (size_t left = rank; left > first; left--) {
                if (column.divergence[left] > start) {
                    start = column.divergence[left];
                }
                if (next_alleles[column.order[left - 1]] != minority &&
                    !emit_match(column, left - 1, rank, start, end, sink, context)) {
                    return false;
                }
            }
        }
        start = 0;
        for (size_t right = rank + 1; right < last; right++) {
            if (column.divergence[right] > start) {
                start = column.divergence[right];
            }
            if ((next_alleles == NULL || next_alleles[column.order[right]] != minority) &&
                !emit_match(column, rank, right, start, end, sink, context)) {
                return false;
            }
        }
    }
    return true;
}

static bool report_matches(PbwtColumn column, size_t rows, const uint8_t *next_alleles, size_t end,
                           size_t min_length, PbwtMatchSink sink, void *context) {
    size_t first = 0;
    while (first < rows) {
        size_t last = first + 1;
        // Consecutive ranks sharing a suffix of length L form one block.
        while (last < rows && column.divergence[last] <= end - min_length) {
            last++;
        }
        if (last - first > 1 &&
            !report_block(column, first, last, next_alleles, end, sink, context)) {
            return false;
        }
        first = last;
    }
    return true;
}

PbwtStatus pbwt_find_matches(const HaplotypePanel *panel, size_t min_length, PbwtMatchSink sink,
                             void *context) {
    if (panel == NULL || panel->alleles == NULL || sink == NULL || min_length == 0) {
        return PBWT_INVALID_INPUT;
    }
    size_t rows = panel->row_count;
    size_t sites = panel->site_count;
    if (rows == 0 || sites == 0 || sites > SIZE_MAX / rows) {
        return PBWT_INVALID_INPUT;
    }
    if (rows < 2 || min_length > sites) {
        return PBWT_OK;
    }
    if (rows > SIZE_MAX / (4 * sizeof(size_t))) {
        return PBWT_OUT_OF_MEMORY;
    }

    size_t *work = malloc(4 * rows * sizeof *work);
    if (work == NULL) {
        return PBWT_OUT_OF_MEMORY;
    }
    PbwtColumn current = {work, work + rows};
    PbwtColumn next = {work + 2 * rows, work + 3 * rows};
    for (size_t row = 0; row < rows; row++) {
        current.order[row] = row;
        current.divergence[row] = 0;
    }

    PbwtStatus status = PBWT_OK;
    for (size_t site = 0; site < sites; site++) {
        status = pbwt_step(panel->alleles + site * rows, rows, site, current, next);
        if (status != PBWT_OK) {
            break;
        }
        PbwtColumn previous = current;
        current = next;
        next = previous;

        size_t end = site + 1;
        const uint8_t *next_alleles = end < sites ? panel->alleles + end * rows : NULL;
        if (end >= min_length &&
            !report_matches(current, rows, next_alleles, end, min_length, sink, context)) {
            status = PBWT_STOPPED;
            break;
        }
    }
    free(work);
    return status;
}
