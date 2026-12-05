#include "tree.h"
#include <stdlib.h>

typedef struct {
    double *values;
    size_t rows;
    size_t sites;
} Distances;

typedef struct {
    size_t left;
    size_t right;
    size_t size;
    double distance;
} TreeNode;

static bool record_distance(const PbwtMatch *match, void *context) {
    Distances *distances = context;
    double distance = 1.0 - (double)(match->end - match->start) / (double)distances->sites;
    size_t a = match->row_a;
    size_t b = match->row_b;
    if (distance < distances->values[a * distances->rows + b]) {
        distances->values[a * distances->rows + b] = distance;
        distances->values[b * distances->rows + a] = distance;
    }
    return true;
}

static void cluster(Distances distances, size_t *active, TreeNode *nodes) {
    size_t rows = distances.rows;
    for (size_t i = 0; i < rows; i++) {
        active[i] = i;
        nodes[i] = (TreeNode){.size = 1};
    }

    for (size_t id = rows; id < 2 * rows - 1; id++) {
        size_t left = 0;
        size_t right = 0;
        double closest = 2.0;
        for (size_t a = 0; a < rows; a++) {
            if (active[a] == SIZE_MAX) {
                continue;
            }
            for (size_t b = a + 1; b < rows; b++) {
                double distance = distances.values[a * rows + b];
                if (active[b] != SIZE_MAX && distance < closest) {
                    closest = distance;
                    left = a;
                    right = b;
                }
            }
        }

        size_t a = active[left];
        size_t b = active[right];
        size_t a_size = nodes[a].size;
        size_t b_size = nodes[b].size;
        nodes[id] = (TreeNode){a, b, a_size + b_size, closest};
        active[left] = id;
        active[right] = SIZE_MAX;

        for (size_t other = 0; other < rows; other++) {
            if (other == left || active[other] == SIZE_MAX) {
                continue;
            }
            double distance = (distances.values[left * rows + other] * (double)a_size +
                               distances.values[right * rows + other] * (double)b_size) /
                              (double)(a_size + b_size);
            distances.values[left * rows + other] = distance;
            distances.values[other * rows + left] = distance;
        }
    }
}

static bool print_node(FILE *output, const TreeNode *nodes, size_t id, size_t depth) {
    for (size_t i = 0; i < depth; i++) {
        if (fputs("  ", output) == EOF) {
            return false;
        }
    }
    TreeNode node = nodes[id];
    if (node.size == 1) {
        return fprintf(output, "row %zu\n", id) >= 0;
    }
    return fprintf(output, "merge %.6f (%zu rows)\n", node.distance, node.size) >= 0 &&
           print_node(output, nodes, node.left, depth + 1) &&
           print_node(output, nodes, node.right, depth + 1);
}

PbwtStatus haplotype_tree_write(const HaplotypePanel *panel, size_t start, size_t end,
                                FILE *output) {
    if (panel == NULL || panel->alleles == NULL || output == NULL || panel->row_count == 0 ||
        start >= end || end > panel->site_count ||
        panel->site_count > SIZE_MAX / panel->row_count) {
        return PBWT_INVALID_INPUT;
    }
    size_t rows = panel->row_count;
    if (rows > SIZE_MAX / sizeof(double) / rows || rows > SIZE_MAX / sizeof(TreeNode) / 2) {
        return PBWT_OUT_OF_MEMORY;
    }

    double *values = malloc(rows * rows * sizeof *values);
    size_t *active = malloc(rows * sizeof *active);
    TreeNode *nodes = malloc((2 * rows - 1) * sizeof *nodes);
    PbwtStatus status = PBWT_OUT_OF_MEMORY;
    if (values != NULL && active != NULL && nodes != NULL) {
        for (size_t i = 0; i < rows * rows; i++) {
            values[i] = 1.0;
        }
        HaplotypePanel window = {rows, end - start, panel->alleles + start * rows};
        Distances distances = {values, rows, window.site_count};
        status = pbwt_find_matches(&window, 1, record_distance, &distances);
        if (status == PBWT_OK) {
            cluster(distances, active, nodes);
            if (fprintf(output,
                        "Haplotype similarity in markers [%zu, %zu)\n"
                        "Distance = 1 - longest exact run / window length\n",
                        start, end) < 0 ||
                !print_node(output, nodes, 2 * rows - 2, 0)) {
                status = PBWT_IO_ERROR;
            }
        }
    }
    free(values);
    free(active);
    free(nodes);
    return status;
}
