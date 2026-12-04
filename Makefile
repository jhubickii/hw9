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
all: $(SEQ)

$(SEQ): bench_spmv.c $(CORE) $(HEADERS)
	$(CC) $(CPPFLAGS) $(CFLAGS) -pthread -o $@ bench_spmv.c $(CORE) $(LDFLAGS) $(LDLIBS)

parallel:
	$(CC) $(CPPFLAGS) $(CFLAGS) -DHAVE_PARALLEL -pthread -o $(PAR) bench_spmv.c $(CORE) $(PARALLEL_SRC) $(LDFLAGS) $(LDLIBS)

clean:
	$(RM) $(SEQ) $(PAR)
