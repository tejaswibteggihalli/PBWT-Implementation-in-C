#include <ctype.h>
#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>

#define FIXTURES_DIR "tests/fixtures/"
#define EDGE_DIR FIXTURES_DIR "edge/"

static const struct {
    const char *label;
    const char *path;
} test_panels[] = {
    {"Manual panel (3 x 5)", FIXTURES_DIR "panel.txt"},
    {"Moderate panel (64 x 512)", FIXTURES_DIR "panel-64x512.txt"},
    {"Single cell", EDGE_DIR "single-cell.txt"},
    {"Single haplotype", EDGE_DIR "single-haplotype.txt"},
    {"Single marker", EDGE_DIR "single-marker.txt"},
    {"All zeroes", EDGE_DIR "all-zero.txt"},
    {"All ones", EDGE_DIR "all-one.txt"},
    {"Complementary rows", EDGE_DIR "complements.txt"},
    {"Match length boundaries", EDGE_DIR "threshold-boundaries.txt"},
    {"First and last marker mismatches", EDGE_DIR "first-last-mismatch.txt"},
    {"Alternating match runs", EDGE_DIR "alternating-runs.txt"},
    {"Multiple match blocks", EDGE_DIR "multiple-blocks.txt"},
    {"Non-adjacent PBWT matches", EDGE_DIR "range-max.txt"},
    {"Duplicate rows", EDGE_DIR "duplicate-rows.txt"},
    {"Monomorphic columns", EDGE_DIR "monomorphic-columns.txt"},
    {"64-marker boundary", EDGE_DIR "word-boundary.txt"},
};

/* Return 0 on end of input and -1 if the line exceeded the buffer. */
static int read_line(const char *prompt, char *line, int capacity) {
    fputs(prompt, stdout);
    fflush(stdout);
    if (fgets(line, capacity, stdin) == NULL) {
        return 0;
    }

    size_t length = strlen(line);
    if (length > 0 && line[length - 1] == '\n') {
        line[--length] = '\0';
    } else if (length == (size_t)(capacity - 1)) {
        int next = getchar();
        if (next != '\n' && next != EOF) {
            do {
                next = getchar();
            } while (next != '\n' && next != EOF);
            fputs("Input is too long.\n", stderr);
            return -1;
        }
    }
    if (length > 0 && line[length - 1] == '\r') {
        line[length - 1] = '\0';
    }
    return 1;
}

static int read_choice(int highest) {
    char line[64];
    int result;
    while ((result = read_line("Choice: ", line, sizeof line)) != 0) {
        if (result < 0) {
            continue;
        }

        char *end;
        errno = 0;
        long choice = strtol(line, &end, 10);
        if (errno == 0 && end != line && choice >= 0 && choice <= highest) {
            while (isspace((unsigned char)*end)) {
                ++end;
            }
            if (*end == '\0') {
                return (int)choice;
            }
        }
        fprintf(stderr, "Enter a number from 0 to %d.\n", highest);
    }
    return -1;
}

static int choose_test_panel(void) {
    int count = (int)(sizeof test_panels / sizeof test_panels[0]);
    puts("\nTest panels");
    for (int i = 0; i < count; ++i) {
        printf("%2d. %s\n", i + 1, test_panels[i].label);
    }
    puts(" 0. Back");
    return read_choice(count);
}

int main(void) {
    char local_path[4096];

    for (;;) {
        const char *selected_path;
        puts("\nSelect a haplotype panel\n1. Choose a local file\n2. Try a test panel\n0. Exit");

        switch (read_choice(2)) {
        case 1: {
            int result = read_line("File path: ", local_path, sizeof local_path);
            if (result == 0) {
                return ferror(stdin) ? EXIT_FAILURE : EXIT_SUCCESS;
            }
            if (result < 0) {
                continue;
            }
            if (local_path[0] == '\0') {
                fputs("Enter a file path.\n", stderr);
                continue;
            }
            selected_path = local_path;
            break;
        }
        case 2: {
            int choice = choose_test_panel();
            if (choice < 0) {
                return ferror(stdin) ? EXIT_FAILURE : EXIT_SUCCESS;
            }
            if (choice == 0) {
                continue;
            }
            selected_path = test_panels[choice - 1].path;
            break;
        }
        default:
            return ferror(stdin) ? EXIT_FAILURE : EXIT_SUCCESS;
        }

        struct stat file_info;
        if (stat(selected_path, &file_info) != 0) {
            fprintf(stderr, "Cannot find '%s': %s\n", selected_path, strerror(errno));
            continue;
        }
        if (!S_ISREG(file_info.st_mode)) {
            fprintf(stderr, "Choose a regular file: '%s'.\n", selected_path);
            continue;
        }
        FILE *input = fopen(selected_path, "rb");
        if (input == NULL) {
            fprintf(stderr, "Cannot open '%s': %s\n", selected_path, strerror(errno));
            continue;
        }
        fclose(input);

        printf("Selected panel: %s\n", selected_path);
        return EXIT_SUCCESS;
    }
}
