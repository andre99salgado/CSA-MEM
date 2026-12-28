# Programs:
#   csa-mem : rotates circular sequences so that all of them start at the same place
#   slaMEM  : finds the exact matches between sequences (linear or circular)
#
# Usage:
#   make            compiles both programs
#   make test       compiles and tests both programs (needs Python 3 ; use "make -j3 test" to run the three tests at the same time)
#   make install    copies csa-mem to /usr/local/bin (or to another folder: make install PREFIX=$HOME/.local)
#   make uninstall  deletes it from there
#   make debug      compiles both programs without any optimizations (csa-mem-debug and slaMEM-debug)
#   make clean      deletes everything that was compiled
#
# slaMEM is not installed because the original program has the same name. If you want this version, use: make install-slamem

CFLAGS   ?= -O3
WARNINGS  = -Wall -Wextra
LDLIBS   += -lm
PYTHON   ?= python3
INSTALL  ?= install
PREFIX   ?= /usr/local
BINDIR    = $(DESTDIR)$(PREFIX)/bin

COMMON    = src/memsearch.c src/circular.c src/bwtindex.c src/lcparray.c src/packednumbers.c src/sequence.c src/tools.c
CSAMEM    = src/csamem.c src/rotation.c src/alignment.c src/genes.c $(COMMON)
SLAMEM    = src/slamem.c src/graphics.c src/bitmap.c $(COMMON)
TESTINDEX = tests/test_index.c src/memsearch.c src/circular.c src/bwtindex.c src/lcparray.c src/packednumbers.c
HEADERS   = $(wildcard src/*.h)

.PHONY: all test test-index test-slamem test-csamem debug install uninstall install-slamem clean

all: csa-mem slaMEM

csa-mem: $(CSAMEM) $(HEADERS)
	$(CC) $(CPPFLAGS) $(CFLAGS) $(WARNINGS) $(CSAMEM) -o $@ $(LDFLAGS) $(LDLIBS)

slaMEM: $(SLAMEM) $(HEADERS)
	$(CC) $(CPPFLAGS) $(CFLAGS) $(WARNINGS) $(SLAMEM) -o $@ $(LDFLAGS) $(LDLIBS)

tests/test_index: $(TESTINDEX) $(HEADERS)
	$(CC) $(CPPFLAGS) $(CFLAGS) $(WARNINGS) -Isrc $(TESTINDEX) -o $@ $(LDFLAGS) $(LDLIBS)

test: test-index test-slamem test-csamem

test-index: tests/test_index
	./tests/test_index 20000

test-slamem: slaMEM
	$(PYTHON) tests/test_slamem.py ./slaMEM

test-csamem: csa-mem
	$(PYTHON) tests/test_csamem.py ./csa-mem

debug: csa-mem-debug slaMEM-debug

csa-mem-debug: $(CSAMEM) $(HEADERS)
	$(CC) $(CPPFLAGS) -g -O0 $(WARNINGS) $(CSAMEM) -o $@ $(LDFLAGS) $(LDLIBS)

slaMEM-debug: $(SLAMEM) $(HEADERS)
	$(CC) $(CPPFLAGS) -g -O0 $(WARNINGS) $(SLAMEM) -o $@ $(LDFLAGS) $(LDLIBS)

install: csa-mem
	$(INSTALL) -d "$(BINDIR)"
	$(INSTALL) -m 755 csa-mem "$(BINDIR)/csa-mem"

install-slamem: slaMEM
	$(INSTALL) -d "$(BINDIR)"
	$(INSTALL) -m 755 slaMEM "$(BINDIR)/slaMEM"

uninstall:
	rm -f "$(BINDIR)/csa-mem"

clean:
	rm -f csa-mem slaMEM csa-mem-debug slaMEM-debug tests/test_index
