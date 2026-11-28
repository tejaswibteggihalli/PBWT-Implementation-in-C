#include "panel.h"
#include <stdlib.h>

void panel_read(HaplotypePanel *panel, const char *path) {
    FILE *file = fopen(path, "r");
    if (file == NULL) {
        fprintf(stderr, "Error: Could not open file %s\n", path);
        exit(EXIT_FAILURE);
    }

    // Read the first line to get the number of rows and columns
    if (fscanf(file, "%zu %zu", &panel->row_count, &panel->site_count) != 2 ||
        panel->row_count == 0 || panel->site_count == 0 ||
        panel->row_count > SIZE_MAX / panel->site_count) {
        fprintf(stderr, "Error: Invalid panel format in file %s\n", path);
        fclose(file);
        exit(EXIT_FAILURE);
    }

    // Allocate memory for the alleles array
    panel->alleles = (uint8_t *)malloc(panel->row_count * panel->site_count * sizeof(uint8_t));
    if (panel->alleles == NULL) {
        fprintf(stderr, "Error: Memory allocation failed for alleles array\n");
        fclose(file);
        exit(EXIT_FAILURE);
    }

    // Read the alleles from the file
    for (size_t i = 0; i < panel->row_count; i++) {
        for (size_t j = 0; j < panel->site_count; j++) {
            int allele;
            if (fscanf(file, "%1d", &allele) != 1 || (allele != 0 && allele != 1)) {
                // Display the row and column starting at 1.
                fprintf(stderr, "Error: Invalid allele value in file %s at row %zu, column %zu\n",
                        path, i + 1, j + 1);
                free(panel->alleles);
                fclose(file);
                exit(EXIT_FAILURE);
            }
            panel->alleles[j * panel->row_count + i] = (uint8_t)allele;
        }
    }

    fclose(file);
}
