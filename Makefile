.DEFAULT_GOAL := help
CLANG_FORMAT ?= clang-format
FORMAT_DIRS := include src bench tools tests

.PHONY: help format format-check
help:
	@printf '%s\n' 'make format        Format C sources and headers' \
		'make format-check  Check formatting without editing files'

format:
	find $(FORMAT_DIRS) -type f \( -name '*.c' -o -name '*.h' \) \
		-exec $(CLANG_FORMAT) --style=file -i {} +

format-check:
	find $(FORMAT_DIRS) -type f \( -name '*.c' -o -name '*.h' \) \
		-exec $(CLANG_FORMAT) --style=file --dry-run --Werror {} +
