#include "pbwt_internal.h"

PbwtStatus pbwt_step(const uint8_t *alleles, size_t rows, size_t site, PbwtColumn current,
                     PbwtColumn next) {
    size_t zeros = 0;
    for (size_t row = 0; row < rows; row++) {
        if (alleles[row] > 1) {
            return PBWT_INVALID_INPUT;
        }
        zeros += alleles[row] == 0;
    }

    size_t position[2] = {0, zeros};
    size_t divergence[2] = {site + 1, site + 1};
    for (size_t rank = 0; rank < rows; rank++) {
        size_t row = current.order[rank];
        size_t boundary = current.divergence[rank];

        // Track the largest old divergence since the last row of each allele.
        for (size_t bit = 0; bit < 2; bit++) {
            if (boundary > divergence[bit]) {
                divergence[bit] = boundary;
            }
        }
        uint8_t allele = alleles[row];
        size_t target = position[allele]++;
        next.order[target] = row;
        next.divergence[target] = divergence[allele];
        divergence[allele] = 0;
    }
    return PBWT_OK;
}
