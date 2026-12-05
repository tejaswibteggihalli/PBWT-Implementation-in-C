#include "panel.h"
#include <stdlib.h>

/* Normalize CRLF while leaving a bare carriage return invalid. */
static int read_char(FILE *file) {
    int ch = fgetc(file);
    if (ch == '\r' && fgetc(file) == '\n') {
        return '\n';
    }
    return ch;
}

static size_t read_dimension(FILE *file, int *ch) {
    size_t value = 0;
    while (*ch >= '0' && *ch <= '9') {
        size_t digit = (size_t)(*ch - '0');
        if (value > (SIZE_MAX - digit) / 10) {
            return 0;
        }
        value = value * 10 + digit;
        *ch = read_char(file);
    }
    return value;
}

static PbwtStatus read_panel(FILE *file, HaplotypePanel *panel) {
    int ch = read_char(file);
    size_t rows = read_dimension(file, &ch);
    if (rows == 0 || (ch != ' ' && ch != '\t')) {
        return PBWT_INVALID_INPUT;
    }
    do {
        ch = read_char(file);
    } while (ch == ' ' || ch == '\t');

    size_t sites = read_dimension(file, &ch);
    if (sites == 0 || rows > SIZE_MAX / sites || ch != '\n') {
        return PBWT_INVALID_INPUT;
    }

    panel->alleles = malloc(rows * sites);
    if (panel->alleles == NULL) {
        return PBWT_OUT_OF_MEMORY;
    }

    for (size_t row = 0; row < rows; row++) {
        for (size_t site = 0; site < sites; site++) {
            ch = fgetc(file);
            if (ch != '0' && ch != '1') {
                return PBWT_INVALID_INPUT;
            }
            panel->alleles[site * rows + row] = (uint8_t)(ch - '0');
        }
        ch = read_char(file);
        if (ch != '\n' && !(ch == EOF && row == rows - 1)) {
            return PBWT_INVALID_INPUT;
        }
    }
    if (ch != EOF && fgetc(file) != EOF) {
        return PBWT_INVALID_INPUT;
    }

    panel->row_count = rows;
    panel->site_count = sites;
    return PBWT_OK;
}

PbwtStatus panel_load(HaplotypePanel *panel, const char *path) {
    if (panel == NULL || path == NULL) {
        return PBWT_INVALID_INPUT;
    }
    FILE *file = fopen(path, "rb");
    if (file == NULL) {
        return PBWT_IO_ERROR;
    }

    HaplotypePanel loaded = {0};
    PbwtStatus status = read_panel(file, &loaded);
    int read_error = ferror(file);
    if (fclose(file) != 0 || read_error) {
        status = PBWT_IO_ERROR;
    }
    if (status != PBWT_OK) {
        free(loaded.alleles);
        return status;
    }
    *panel = loaded;
    return PBWT_OK;
}

void panel_read(HaplotypePanel *panel, const char *path) {
    if (panel_load(panel, path) != PBWT_OK) {
        fprintf(stderr, "Could not load panel '%s'.\n", path == NULL ? "" : path);
        exit(EXIT_FAILURE);
    }
}
