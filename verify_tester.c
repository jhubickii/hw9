#ifndef _WIN32
#define _POSIX_C_SOURCE 200809L
#endif

#include <errno.h>
#include <float.h>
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

static int check(const CSR5Matrix *matrix, const double *y, const double *reference,
                 const double *absolute_sum, int threads, unsigned int *over_absolute,
                 double *max_error) {
    unsigned int count = 0;
    for (unsigned int r = 0; r < matrix->nrows; ++r) {
        unsigned int terms = matrix->row_ptr[r + 1] - matrix->row_ptr[r];
        double error = fabs(y[r] - reference[r]);
        /* The two addition orders can differ when large terms cancel each other. */
        double limit = 1e-7 + 4.0 * DBL_EPSILON * (terms + (double)threads + 1.0)
                      * absolute_sum[r];
        if (!isfinite(y[r]) || !isfinite(reference[r]) || !isfinite(limit) || error > limit) {
            fprintf(stderr, "Row %u: expected %.17g, got %.17g (error %.6g, limit %.6g)\n",
                    r, reference[r], y[r], error, limit);
            return 0;
        }
        if (error > 1e-7)
            ++count;
        if (error > *max_error)
            *max_error = error;
    }
    if (count > *over_absolute)
        *over_absolute = count;
    return 1;
}

static int run_matrix(const char *path, const int *counts, size_t count,
                      int trials, int reps, const char *computer, const char *name) {
    TSparseMatrix *coo = read_coo_matrix(path);
    if (!coo)
        return EXIT_FAILURE;
    CSR5Matrix *matrix = coo_to_csr5(coo, CSR5_OMEGA, CSR5_SIGMA);
    double *x = calloc(coo->ncols ? coo->ncols : 1, sizeof(*x));
    double *y = calloc(coo->nrows ? coo->nrows : 1, sizeof(*y));
    double *reference = calloc(coo->nrows ? coo->nrows : 1, sizeof(*reference));
    double *absolute_sum = calloc(coo->nrows ? coo->nrows : 1, sizeof(*absolute_sum));
    int result = EXIT_FAILURE;
    if (!matrix || !x || !y || !reference || !absolute_sum) {
        fprintf(stderr, "Could not prepare the matrix or vectors.\n");
        goto cleanup;
    }

    for (unsigned int c = 0; c < coo->ncols; ++c)
        x[c] = 1.0 + (c % 8) / 8.0;
    for (unsigned int i = 0; i < coo->nnz; ++i) {
        COOElement entry = coo->elements[i];
        double product = entry.val * x[entry.c];
        reference[entry.r] += product;
        absolute_sum[entry.r] += fabs(product);
    }

    for (int trial = 1; trial <= trials; ++trial) {
        for (size_t j = 0; j < count; ++j) {
            int threads = counts[j];
            unsigned int over_absolute = 0;
            double max_error = 0;
            multiply(matrix, x, y, threads);
            if (!check(matrix, y, reference, absolute_sum, threads, &over_absolute, &max_error))
                goto cleanup;

            double start = now_seconds();
            for (int i = 0; i < reps; ++i)
                multiply(matrix, x, y, threads);
            double seconds = (now_seconds() - start) / reps;
            if (!check(matrix, y, reference, absolute_sum, threads, &over_absolute, &max_error))
                goto cleanup;
            if (computer) {
                printf("%s,%s,%u,%u,%u,%s,%d,%d,%d,%.12g,%u,%.12g\n", computer, name,
                       matrix->nrows, matrix->ncols, matrix->nnz,
                       threads ? "parallel" : "sequential", threads ? threads : 1,
                       trial, reps, seconds, over_absolute, max_error);
            } else {
                printf("%u,%u,%u,%.12g\n", matrix->nrows, matrix->ncols, matrix->nnz, seconds);
                if (over_absolute)
                    fprintf(stderr, "%u row(s) exceeded 1e-7 absolute error; maximum %.6g.\n",
                            over_absolute, max_error);
            }
            fflush(stdout);
        }
    }
    result = EXIT_SUCCESS;

cleanup:
    if (result != EXIT_SUCCESS)
        fprintf(stderr, "Benchmark failed for %s.\n", path);
    free(absolute_sum);
    free(reference);
    free(y);
    free(x);
    free_csr5(matrix);
    free_sparse_matrix(coo);
    return result;
}

int main(int argc, char **argv) {
#ifdef HAVE_PARALLEL
    if (argc == 4 && strcmp(argv[1], "--suite") == 0) {
        const char *matrices[] = {
            "mhd4800a", "LeGresley_4908", "mhd4800b", "GT01R", "nopss_11k",
            "lowThrust_13", "LF10000", "Goodwin_054", "SiO", "bbmat"
        };
        const int counts[] = {0, 1, 2, 4, 8, 16};
        const char *computer = argv[3];
        if (strcmp(computer, "laptop") && strcmp(computer, "lab") &&
            strcmp(computer, "second-pc")) {
            fprintf(stderr, "Machine label must be laptop, lab, or second-pc.\n");
            return EXIT_FAILURE;
        }
        puts("computer,matrix,rows,columns,nonzeros,version,threads,trial,repetitions,seconds_per_spmv,rows_over_abs_tol,max_abs_error");
        for (size_t i = 0; i < sizeof(matrices) / sizeof(matrices[0]); ++i) {
            char path[4096];
            int length = snprintf(path, sizeof(path), "%s/%s.mtx", argv[2], matrices[i]);
            if (length < 0 || (size_t)length >= sizeof(path)) {
                fprintf(stderr, "Dataset path is too long.\n");
                return EXIT_FAILURE;
            }
            if (run_matrix(path, counts, sizeof(counts) / sizeof(counts[0]),
                           3, 50, computer, matrices[i]) != EXIT_SUCCESS)
                return EXIT_FAILURE;
            fprintf(stderr, "%s: passed all configurations.\n", matrices[i]);
        }
        return EXIT_SUCCESS;
    }
#endif
    if (argc != 4) {
        fprintf(stderr, "Usage: %s MATRIX.mtx THREADS REPS (0 threads = sequential)\n", argv[0]);
#ifdef HAVE_PARALLEL
        fprintf(stderr, "       %s --suite DATASETS laptop|lab|second-pc\n", argv[0]);
#endif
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
    return run_matrix(argv[1], &threads, 1, 1, reps, NULL, NULL);
}
