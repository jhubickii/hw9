CC = gcc
CFLAGS ?= -O2 -g -std=c99 -Wall -Wextra
LDLIBS ?= -lm
PARALLEL_SRC ?=

ifeq ($(OS),Windows_NT)
EXE = .exe
endif

CORE = mmul_sparse.c mmio.c
HEADERS = matrix.h mmio.h
SEQ = bench-seq$(EXE)
PAR = bench-par$(EXE)

.PHONY: all parallel clean
all: $(SEQ) $(PAR)

$(SEQ): verify_tester.c $(CORE) $(HEADERS)
	$(CC) $(CPPFLAGS) $(CFLAGS) -pthread -o $@ verify_tester.c $(CORE) $(LDFLAGS) $(LDLIBS)

parallel: $(PAR)

$(PAR): verify_tester.c $(CORE) $(HEADERS) $(PARALLEL_SRC)
	$(CC) $(CPPFLAGS) $(CFLAGS) -DHAVE_PARALLEL -pthread -o $@ verify_tester.c $(CORE) $(PARALLEL_SRC) $(LDFLAGS) $(LDLIBS)

clean:
	$(RM) $(SEQ) $(PAR)
