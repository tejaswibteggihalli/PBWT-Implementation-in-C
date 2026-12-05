#ifndef PBWT_TREE_H
#define PBWT_TREE_H

#include "pbwt.h"

/* Render an average-linkage tree using markers in [start, end). */
PbwtStatus haplotype_tree_write(const HaplotypePanel *panel, size_t start, size_t end,
                                FILE *output);

#endif
