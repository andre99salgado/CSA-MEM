# slaMEM : finds the exact matches between sequences (linear or circular)
#
# Usage:
#   make         compiles the program
#   make test    compiles and tests the program (needs Python 3)
#   make debug   compiles the program without any optimizations (slaMEM-debug)
#   make clean   deletes everything that was compiled

CFLAGS   ?= -O3
WARNINGS  = -Wall -Wextra
LDLIBS   += -lm
PYTHON   ?= python3

COMMON    = src/memsearch.c src/circular.c src/bwtindex.c src/lcparray.c src/packednumbers.c src/sequence.c src/tools.c
SLAMEM    = src/slamem.c src/graphics.c src/bitmap.c $(COMMON)
TESTINDEX = tests/test_index.c src/memsearch.c src/circular.c src/bwtindex.c src/lcparray.c src/packednumbers.c
HEADERS   = $(wildcard src/*.h)

.PHONY: all test test-index test-slamem debug clean

all: slaMEM

slaMEM: $(SLAMEM) $(HEADERS)
	$(CC) $(CPPFLAGS) $(CFLAGS) $(WARNINGS) $(SLAMEM) -o $@ $(LDFLAGS) $(LDLIBS)

tests/test_index: $(TESTINDEX) $(HEADERS)
	$(CC) $(CPPFLAGS) $(CFLAGS) $(WARNINGS) -Isrc $(TESTINDEX) -o $@ $(LDFLAGS) $(LDLIBS)

test: test-index test-slamem

test-index: tests/test_index
	./tests/test_index 20000

test-slamem: slaMEM
	$(PYTHON) tests/test_slamem.py ./slaMEM

debug: slaMEM-debug

slaMEM-debug: $(SLAMEM) $(HEADERS)
	$(CC) $(CPPFLAGS) -g -O0 $(WARNINGS) $(SLAMEM) -o $@ $(LDFLAGS) $(LDLIBS)

clean:
	rm -f slaMEM slaMEM-debug tests/test_index
