#include "number.h"
#include <stdint.h>

bool parse_size(const char *text, size_t *out) {
    while (*text == ' ' || *text == '\t') {
        text++;
    }
    if (*text < '0' || *text > '9') {
        return false;
    }

    size_t value = 0;
    while (*text >= '0' && *text <= '9') {
        size_t digit = (size_t)(*text++ - '0');
        if (value > (SIZE_MAX - digit) / 10) {
            return false;
        }
        value = value * 10 + digit;
    }
    while (*text == ' ' || *text == '\t') {
        text++;
    }
    if (*text != '\0') {
        return false;
    }
    *out = value;
    return true;
}
