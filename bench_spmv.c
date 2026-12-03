#ifndef _WIN32
#define _POSIX_C_SOURCE 200809L
#endif

#include <errno.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _WIN32
#include <windows.h>
#else
#include <time.h>
#endif

#include "matrix.h"

#ifdef HAVE_PARALLEL
/* Match this prototype to the parallel implementation when it lands. */
void spmv_parallel(const CSR5Matrix *A, const double *x, double *y, int threads);
#endif

static double now_seconds(void) {
#ifdef _WIN32
    LARGE_INTEGER count, frequency;
    if (QueryPerformanceFrequency(&frequency) && QueryPerformanceCounter(&count))
        return (double)count.QuadPart / (double)frequency.QuadPart;
#else
    struct timespec time;
    if (clock_gettime(CLOCK_MONOTONIC, &time) == 0)
        return time.tv_sec + time.tv_nsec / 1e9;
#endif
    fprintf(stderr, "Could not read the wall clock.\n");
    exit(EXIT_FAILURE);
}

static int number(const char *text, int min) {
    char *end;
    errno = 0;
    long value = strtol(text, &end, 10);
    if (errno || end == text || *end || value < min || value > INT_MAX)
        return -1;
    return (int)value;
}

static void multiply(const CSR5Matrix *matrix, const double *x, double *y, int threads) {
    memset(y, 0, (size_t)matrix->nrows * sizeof(*y));
#ifdef HAVE_PARALLEL
    if (threads > 0) {
        spmv_parallel(matrix, x, y, threads);
        return;
    }
#else
    (void)threads;
#endif
    spmv_sequential(matrix, x, y);
}

static int check(const double *y, const double *reference, unsigned int rows) {
    for (unsigned int r = 0; r < rows; ++r) {
        if (!isfinite(y[r]) || !isfinite(reference[r]) || fabs(y[r] - reference[r]) > 1e-7) {
            fprintf(stderr, "Row %u: expected %.17g, got %.17g\n", r, reference[r], y[r]);
            return 0;
        }
    }
    return 1;
}

int main(int argc, char **argv) {
    if (argc != 4) {
        fprintf(stderr, "Usage: %s MATRIX.mtx THREADS REPS (0 threads = sequential)\n", argv[0]);
        return EXIT_FAILURE;
    }
    int threads = number(argv[2], 0);
    int reps = number(argv[3], 1);
    if (threads < 0 || reps < 1) {
        fprintf(stderr, "THREADS must be nonnegative and REPS must be positive.\n");
        return EXIT_FAILURE;
    }
#ifndef HAVE_PARALLEL
    if (threads != 0) {
        fprintf(stderr, "Build the parallel executable before using worker threads.\n");
        return EXIT_FAILURE;
    }
#endif
    TSparseMatrix *coo = read_coo_matrix(argv[1]);
    if (!coo)
        return EXIT_FAILURE;
    CSR5Matrix *matrix = coo_to_csr5(coo, CSR5_OMEGA, CSR5_SIGMA);
    double *x = calloc(coo->ncols ? coo->ncols : 1, sizeof(*x));
    double *y = calloc(coo->nrows ? coo->nrows : 1, sizeof(*y));
    double *reference = calloc(coo->nrows ? coo->nrows : 1, sizeof(*reference));
    int result = EXIT_FAILURE;
    if (!matrix || !x || !y || !reference) {
        fprintf(stderr, "Could not prepare the matrix or vectors.\n");
        goto cleanup;
    }

    for (unsigned int c = 0; c < coo->ncols; ++c)
        x[c] = 1.0 + (c % 8) / 8.0;
    for (unsigned int i = 0; i < coo->nnz; ++i) {
        COOElement entry = coo->elements[i];
        reference[entry.r] += entry.val * x[entry.c];
    }

    multiply(matrix, x, y, threads);
    if (!check(y, reference, matrix->nrows))
        goto cleanup;

    double start = now_seconds();
    for (int i = 0; i < reps; ++i)
        multiply(matrix, x, y, threads);
    double elapsed = now_seconds() - start;
    if (!check(y, reference, matrix->nrows))
        goto cleanup;

    /* CSV fragment: rows, columns, expanded nnz, seconds per multiply. */
    printf("%u,%u,%u,%.12g\n", matrix->nrows, matrix->ncols, matrix->nnz, elapsed / reps);
    result = EXIT_SUCCESS;

cleanup:
    free(reference);
    free(y);
    free(x);
    free_csr5(matrix);
    free_sparse_matrix(coo);
    return result;
}
