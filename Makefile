CXX      ?= c++
CXXFLAGS ?= -std=c++23 -O2 -Wall -Wextra
CLN_CFLAGS := $(shell pkg-config --cflags cln)
CLN_LIBS   := $(shell pkg-config --libs cln)

pf: src/main.cpp src/ecm.hpp
	$(CXX) $(CXXFLAGS) $(CLN_CFLAGS) -o $@ src/main.cpp $(CLN_LIBS)

test_ecm: tests/test_ecm.cpp src/ecm.hpp
	$(CXX) $(CXXFLAGS) $(CLN_CFLAGS) -Isrc -o $@ tests/test_ecm.cpp $(CLN_LIBS)

test: pf test_ecm
	./test_ecm
	sh tests/cli.sh ./pf

FORMAT_FILES := src/main.cpp src/ecm.hpp tests/test_ecm.cpp

format:
	clang-format --style=file -i $(FORMAT_FILES)

format-check:
	clang-format --style=file --dry-run --Werror $(FORMAT_FILES)

# Compilation database for clangd/neovim.
compile_commands.json: src/main.cpp src/ecm.hpp tests/test_ecm.cpp
	@printf '[\n  {\n    "directory": "%s",\n    "file": "src/main.cpp",\n    "command": "%s %s %s -c src/main.cpp"\n  },\n  {\n    "directory": "%s",\n    "file": "tests/test_ecm.cpp",\n    "command": "%s %s %s -Isrc -c tests/test_ecm.cpp"\n  }\n]\n' \
	  "$(CURDIR)" "$(CXX)" "$(CXXFLAGS)" "$(CLN_CFLAGS)" \
	  "$(CURDIR)" "$(CXX)" "$(CXXFLAGS)" "$(CLN_CFLAGS)" > $@

compdb: compile_commands.json

clean:
	rm -f pf test_ecm compile_commands.json

.PHONY: compdb test clean
