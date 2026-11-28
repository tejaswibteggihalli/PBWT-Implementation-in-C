.DEFAULT_GOAL := help
CLANG_FORMAT ?= clang-format
PYTHON ?= python3
FORMAT_DIRS := include src bench tools tests

.PHONY: help panel-menu format format-check test-fixtures
help:
	@printf '%s\n' 'make panel-menu    Build the panel selection menu' \
		'make format        Format C sources and headers' \
		'make format-check  Check formatting without editing files' \
		'make test-fixtures Check panel fixtures against independent Python reference logic'

panel-menu: build/pbwt

build/pbwt: src/main.c src/panel.c include/panel.h
	mkdir -p $(@D)
	$(CC) $(CPPFLAGS) -Iinclude $(CFLAGS) $(LDFLAGS) -o $@ $(filter %.c,$^) $(LDLIBS)

format:
	find $(FORMAT_DIRS) -type f \( -name '*.c' -o -name '*.h' \) \
		-exec $(CLANG_FORMAT) --style=file -i {} +

format-check:
	find $(FORMAT_DIRS) -type f \( -name '*.c' -o -name '*.h' \) \
		-exec $(CLANG_FORMAT) --style=file --dry-run --Werror {} +

test-fixtures:
	$(PYTHON) tests/check_fixtures.py
