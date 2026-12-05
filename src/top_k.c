#include "top_k.h"
#include <stdlib.h>

typedef struct {
    PbwtMatch *matches;
    size_t count;
    size_t capacity;
    size_t limit;
    bool allocation_failed;
} MatchHeap;

/* A negative result means the left match ranks lower. */
static int compare_matches(const void *left, const void *right) {
    const PbwtMatch *a = left;
    const PbwtMatch *b = right;
    size_t length_a = a->end - a->start;
    size_t length_b = b->end - b->start;
    if (length_a != length_b) {
        return length_a < length_b ? -1 : 1;
    }
    if (a->row_a != b->row_a) {
        return a->row_a > b->row_a ? -1 : 1;
    }
    if (a->row_b != b->row_b) {
        return a->row_b > b->row_b ? -1 : 1;
    }
    if (a->start != b->start) {
        return a->start > b->start ? -1 : 1;
    }
    return 0;
}

static void sift_up(MatchHeap *heap, size_t index) {
    PbwtMatch match = heap->matches[index];
    while (index > 0) {
        size_t parent = (index - 1) / 2;
        if (compare_matches(&match, &heap->matches[parent]) >= 0) {
            break;
        }
        heap->matches[index] = heap->matches[parent];
        index = parent;
    }
    heap->matches[index] = match;
}

static void sift_down(MatchHeap *heap) {
    size_t index = 0;
    PbwtMatch match = heap->matches[0];
    while (index < heap->count / 2) {
        size_t child = index * 2 + 1;
        size_t right = child + 1;
        if (right < heap->count &&
            compare_matches(&heap->matches[right], &heap->matches[child]) < 0) {
            child = right;
        }
        if (compare_matches(&match, &heap->matches[child]) <= 0) {
            break;
        }
        heap->matches[index] = heap->matches[child];
        index = child;
    }
    heap->matches[index] = match;
}

static bool grow_heap(MatchHeap *heap) {
    size_t max_capacity = SIZE_MAX / sizeof *heap->matches;
    if (heap->limit < max_capacity) {
        max_capacity = heap->limit;
    }
    if (heap->capacity == max_capacity) {
        return false;
    }

    size_t capacity = 1;
    if (heap->capacity > 0) {
        capacity = heap->capacity > max_capacity / 2 ? max_capacity : heap->capacity * 2;
    }
    PbwtMatch *matches = realloc(heap->matches, capacity * sizeof *matches);
    if (matches == NULL) {
        return false;
    }
    heap->matches = matches;
    heap->capacity = capacity;
    return true;
}

static bool collect_match(const PbwtMatch *match, void *context) {
    MatchHeap *heap = context;
    if (heap->count == heap->limit) {
        if (compare_matches(match, &heap->matches[0]) > 0) {
            heap->matches[0] = *match;
            sift_down(heap);
        }
        return true;
    }

    if (heap->count == heap->capacity && !grow_heap(heap)) {
        heap->allocation_failed = true;
        return false;
    }
    size_t index = heap->count++;
    heap->matches[index] = *match;
    sift_up(heap, index);
    return true;
}

PbwtStatus top_k_find_matches(PbwtMatcher matcher, const HaplotypePanel *panel, size_t min_length,
                              size_t k, PbwtMatchSink sink, void *context) {
    if (matcher == NULL || panel == NULL || min_length == 0 || k == 0 || sink == NULL) {
        return PBWT_INVALID_INPUT;
    }

    MatchHeap heap = {.limit = k};
    PbwtStatus status = matcher(panel, min_length, collect_match, &heap);
    if (heap.allocation_failed) {
        status = PBWT_OUT_OF_MEMORY;
    }
    if (status == PBWT_OK) {
        if (heap.count > 1) {
            qsort(heap.matches, heap.count, sizeof *heap.matches, compare_matches);
        }
        for (size_t i = heap.count; i > 0; i--) {
            if (!sink(&heap.matches[i - 1], context)) {
                status = PBWT_STOPPED;
                break;
            }
        }
    }
    free(heap.matches);
    return status;
}
