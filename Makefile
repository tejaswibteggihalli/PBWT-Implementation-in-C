.DEFAULT_GOAL := help
CLANG_FORMAT ?= clang-format
PYTHON ?= python3
FORMAT_DIRS := include src bench tools tests
MATCH_SOURCES := src/panel.c src/pbwt.c src/query.c bench/brute_force.c
HEADERS := $(wildcard include/*.h) src/pbwt_internal.h bench/brute_force.h
INCLUDES := -Iinclude -Ibench -Isrc

.PHONY: help panel-menu benchmark sample-gen test format format-check test-fixtures
help:
	@printf '%s\n' 'make panel-menu    Build the PBWT CLI' \
		'make benchmark     Build the correctness and timing driver' \
		'make sample-gen    Build the synthetic panel generator' \
		'make test          Run the C and Python regression checks' \
		'make format        Format C sources and headers' \
		'make format-check  Check formatting without editing files' \
		'make test-fixtures Check panel fixtures against independent Python reference logic'

panel-menu: build/pbwt
benchmark: build/benchmark
sample-gen: build/sample-gen

build/pbwt: src/main.c src/top_k.c src/tree.c src/number.c $(MATCH_SOURCES) $(HEADERS)
	mkdir -p $(@D)
	$(CC) $(CPPFLAGS) $(INCLUDES) $(CFLAGS) $(LDFLAGS) -o $@ $(filter %.c,$^) $(LDLIBS)

build/benchmark: bench/benchmark.c src/number.c $(MATCH_SOURCES) $(HEADERS)
	mkdir -p $(@D)
	$(CC) $(CPPFLAGS) $(INCLUDES) $(CFLAGS) $(LDFLAGS) -o $@ $(filter %.c,$^) $(LDLIBS)

build/sample-gen: tools/sample_gen.c src/number.c include/number.h
	mkdir -p $(@D)
	$(CC) $(CPPFLAGS) $(INCLUDES) $(CFLAGS) $(LDFLAGS) -o $@ $(filter %.c,$^) $(LDLIBS)

build/check-core: tests/check_core.c src/top_k.c $(MATCH_SOURCES) $(HEADERS)
	mkdir -p $(@D)
	$(CC) $(CPPFLAGS) $(INCLUDES) $(CFLAGS) -UNDEBUG $(LDFLAGS) -o $@ $(filter %.c,$^) $(LDLIBS)

test: build/check-core panel-menu benchmark sample-gen test-fixtures
	./build/check-core
	$(PYTHON) -B tests/check_cli.py

format:
	find $(FORMAT_DIRS) -type f \( -name '*.c' -o -name '*.h' \) \
		-exec $(CLANG_FORMAT) --style=file -i {} +

format-check:
	find $(FORMAT_DIRS) -type f \( -name '*.c' -o -name '*.h' \) \
		-exec $(CLANG_FORMAT) --style=file --dry-run --Werror {} +

test-fixtures:
	$(PYTHON) tests/check_fixtures.py
