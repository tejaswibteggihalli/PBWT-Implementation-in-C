#ifndef PBWT_ANC_TREE_H
#define PBWT_ANC_TREE_H

#include "panel.h"

typedef struct {
    size_t left;
    size_t right;
    size_t row;
    double height;
} AncTreeNode;

/* Node IDs are indices into nodes. A leaf has left = right = SIZE_MAX.
 * An internal node has row = SIZE_MAX. Leaf rows use original panel row IDs.
 */
typedef struct {
    AncTreeNode *nodes;
    size_t node_count;
    size_t root;
    size_t start;
    size_t end;
} AncTree;

/* Build a similarity tree for [start, end) into a zero-initialized tree. */
PbwtStatus anc_tree_build(const HaplotypePanel *panel, size_t start, size_t end, AncTree *out);

/* Write the tree as JSON to a caller-owned stream. */
PbwtStatus anc_tree_write_json(FILE *output, const AncTree *tree);

/* Free the node buffer allocated by anc_tree_build and reset the tree. */
void anc_tree_free(AncTree *tree);

#endif
