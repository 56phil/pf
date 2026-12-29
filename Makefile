CXX      ?= c++
CXXFLAGS ?= -std=c++23 -O2 -Wall -Wextra
CLN_CFLAGS := $(shell pkg-config --cflags cln)
CLN_LIBS   := $(shell pkg-config --libs cln)

pf: src/main.cpp src/ecm.hpp
	$(CXX) $(CXXFLAGS) $(CLN_CFLAGS) -o $@ src/main.cpp $(CLN_LIBS)

# Compilation database for clangd/neovim.
compile_commands.json: src/main.cpp src/ecm.hpp
	@printf '[\n  {\n    "directory": "%s",\n    "file": "src/main.cpp",\n    "command": "%s %s %s -c src/main.cpp"\n  }\n]\n' \
	  "$(CURDIR)" "$(CXX)" "$(CXXFLAGS)" "$(CLN_CFLAGS)" > $@

compdb: compile_commands.json

clean:
	rm -f pf compile_commands.json

.PHONY: compdb clean
