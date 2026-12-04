#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <pthread.h>
#include "matrix.h"
#include "mmio.h"

/* Ingestion engine utilizing the official NIST Matrix Market Library */
TSparseMatrix *read_coo_matrix(const char *filename) {
    FILE *f = fopen(filename, "r");
    if (!f) {
        perror("Failed to open matrix file");
        return NULL;
    }

    MM_typecode matcode;
    if (mm_read_banner(f, &matcode) != 0) {
        fprintf(stderr, "Could not process Matrix Market banner.\n");
        fclose(f);
        return NULL;
    }

    // Validation rule: verify format is real, coordinate matrix
    if (!mm_is_matrix(matcode) || !mm_is_coordinate(matcode) || !mm_is_real(matcode)) {
        fprintf(stderr, "Unsupported matrix type. Must be a real, coordinate matrix.\n");
        fclose(f);
        return NULL;
    }

    // We can handle "general", "symmetric" and "skew-symmetric" files
    if (!mm_is_general(matcode) && !mm_is_symmetric(matcode) && !mm_is_skew(matcode)) {
        fprintf(stderr, "Unsupported matrix type. Must be general, symmetric or skew-symmetric.\n");
        fclose(f);
        return NULL;
    }

    int M, N, nz;
    if (mm_read_mtx_crd_size(f, &M, &N, &nz) != 0) {
        fprintf(stderr, "Failed to parse matrix dimension size tokens.\n");
        fclose(f);
        return NULL;
    }

    // Symmetric files only list half of the matrix (one triangle), so for every
    // entry that is not on the diagonal we also have to add its mirror image.
    // That means we may need up to 2*nz slots.
    int mirror = !mm_is_general(matcode);
    size_t capacity = mirror ? 2 * (size_t)nz : (size_t)nz;
    if (capacity == 0) capacity = 1;

    TSparseMatrix *matrix = malloc(sizeof(TSparseMatrix));
    if (!matrix) {
        fclose(f);
        return NULL;
    }

    matrix->nrows = M;
    matrix->ncols = N;
    matrix->nnz = 0;
    matrix->elements = malloc(capacity * sizeof(COOElement));
    if (!matrix->elements) {
        free(matrix);
        fclose(f);
        return NULL;
    }

    int count = 0;     // how many entries we have stored so far
    for (int i = 0; i < nz; i++) {
        int row, col;
        double value;
        // Matrix Market format is 1-indexed; convert down to standard 0-indexed structures
        if (fscanf(f, "%d %d %lg\n", &row, &col, &value) != 3) {
            fprintf(stderr, "Error parsing element line %d\n", i);
            free(matrix->elements);
            free(matrix);
            fclose(f);
            return NULL;
        }
        // make sure the file isn't pointing outside the matrix
        if (row < 1 || row > M || col < 1 || col > N) {
            fprintf(stderr, "Element line %d is outside the matrix.\n", i);
            free(matrix->elements);
            free(matrix);
            fclose(f);
            return NULL;
        }
        matrix->elements[count].r = row - 1;
        matrix->elements[count].c = col - 1;
        matrix->elements[count].val = value;
        count++;

        // add the mirror image (skip the diagonal, it's its own mirror)
        if (mirror && row != col) {
            matrix->elements[count].r = col - 1;
            matrix->elements[count].c = row - 1;
            matrix->elements[count].val = mm_is_skew(matcode) ? -value : value;
            count++;
        }
    }
    matrix->nnz = count;

    fclose(f);
    return matrix;
}

void free_sparse_matrix(TSparseMatrix *m) {
    if (m) {
        if (m->elements) free(m->elements);
        free(m);
    }
}

/* ======================================================================
 * Plain CSR (the stepping stone to CSR5)
 * ====================================================================== */

/* CSR = "compressed sparse row". It's the same entries as the COO list,
 * but grouped by row, plus a little table (rowptr) saying where each row
 * starts. Row i lives in positions rowptr[i] up to rowptr[i+1]-1. */
typedef struct {
    unsigned int nrows;
    unsigned int ncols;
    int *rowptr;      // nrows+1 numbers
    int *col;         // column of each stored entry
    double *val;      // value of each stored entry
} CSRMatrix;

static void free_csr(CSRMatrix *csr) {
    if (csr) {
        free(csr->rowptr);
        free(csr->col);
        free(csr->val);
        free(csr);
    }
}

static CSRMatrix *coo_to_csr(const TSparseMatrix *m) {
    CSRMatrix *csr = malloc(sizeof(CSRMatrix));
    if (!csr) return NULL;

    unsigned int slots = m->nnz ? m->nnz : 1;      // never ask malloc for 0 bytes
    csr->nrows = m->nrows;
    csr->ncols = m->ncols;
    csr->rowptr = calloc((size_t)m->nrows + 1, sizeof(int));   // starts as all zeros
    csr->col = malloc(slots * sizeof(int));
    csr->val = malloc(slots * sizeof(double));
    int *next = malloc(((size_t)m->nrows + 1) * sizeof(int));
    if (!csr->rowptr || !csr->col || !csr->val || !next) {
        free(next);
        free_csr(csr);
        return NULL;
    }

    // step 1: count how many entries each row has
    for (unsigned int e = 0; e < m->nnz; e++) {
        int r = m->elements[e].r;
        int c = m->elements[e].c;
        if (r < 0 || (unsigned int)r >= m->nrows || c < 0 || (unsigned int)c >= m->ncols) {
            free(next);
            free_csr(csr);
            return NULL;
        }
        csr->rowptr[r + 1]++;
    }

    // step 2: running total, so rowptr[i] = where row i starts
    for (unsigned int i = 0; i < m->nrows; i++)
        csr->rowptr[i + 1] += csr->rowptr[i];

    // step 3: drop every entry into its row. next[i] = next free spot in row i
    memcpy(next, csr->rowptr, ((size_t)m->nrows + 1) * sizeof(int));
    for (unsigned int e = 0; e < m->nnz; e++) {
        int r = m->elements[e].r;
        int spot = next[r]++;
        csr->col[spot] = m->elements[e].c;
        csr->val[spot] = m->elements[e].val;
    }

    free(next);
    return csr;
}

/* ======================================================================
 * CSR5 conversion
 *
 * Step 1 reuses coo_to_csr() from above to get plain CSR.
 * Step 2 chops the nonzeros into tiles and writes down where the rows
 * start inside each tile (the "tile descriptors").
 * See matrix.h for what every array in CSR5Matrix means.
 * ====================================================================== */

void free_csr5(CSR5Matrix *c) {
    if (c) {
        free(c->row_ptr);
        free(c->col_idx);
        free(c->val);
        free(c->tile_ptr);
        free(c->bit_flag);
        free(c->y_offset);
        free(c->seg_offset);
        free(c->empty_start);
        free(c->empty_offset);
        free(c);
    }
}

/* how many 1-bits are in x? */
static int count_bits(unsigned int x) {
    int count = 0;
    while (x != 0) {
        count += (x & 1u);
        x = x >> 1;
    }
    return count;
}

/* Find which row the nonzero number "pos" lives in.
 * (= the biggest row number i where row_ptr[i] <= pos.)
 * If pos is past the last nonzero, this gives nrows. */
static int find_row(const int *row_ptr, int nrows, int pos) {
    int low = 0;
    int high = nrows;
    while (low < high) {
        int mid = low + (high - low + 1) / 2;
        if (row_ptr[mid] <= pos)
            low = mid;
        else
            high = mid - 1;
    }
    return low;
}

CSR5Matrix *coo_to_csr5(const TSparseMatrix *m, int omega, int sigma) {
    // all the variables go up here so the "goto fail" below is easy
    CSR5Matrix *c = NULL;
    CSRMatrix *csr = NULL;
    int *seg_rows = NULL;
    int nrows, nnz, T, p, tail_start, lanes;
    int empty_count = 0;
    int empty_cap = 0;

    if (m == NULL)
        return NULL;
    if (omega < 1 || omega > 1024 || sigma < 1 || sigma > 32) {
        fprintf(stderr, "CSR5: omega must be 1..1024 and sigma must be 1..32.\n");
        return NULL;
    }
    if (m->nnz > (unsigned int)INT_MAX || m->nrows >= 0x7FFFFFFFu) {
        fprintf(stderr, "CSR5: matrix is too big.\n");
        return NULL;
    }

    nrows = (int)m->nrows;
    nnz = (int)m->nnz;
    T = omega * sigma;              // nonzeros in one tile
    p = nnz / T;                    // how many FULL tiles fit
    tail_start = p * T;             // the leftovers start here
    lanes = (p ? p : 1) * omega;    // (never ask malloc for 0 bytes)

    /* ---------- step 1: plain CSR (also checks every entry is inside the matrix) ---------- */
    csr = coo_to_csr(m);
    if (!csr) {
        fprintf(stderr, "CSR5: could not build CSR (an entry is outside the matrix?).\n");
        return NULL;
    }

    c = calloc(1, sizeof(CSR5Matrix));
    if (!c)
        goto fail;

    c->nrows = m->nrows;
    c->ncols = m->ncols;
    c->nnz = m->nnz;
    c->omega = omega;
    c->sigma = sigma;
    c->num_tiles = p;
    c->tail_start = tail_start;

    c->row_ptr = csr->rowptr;       // keep the CSR row table as it is
    csr->rowptr = NULL;             // (so free_csr below won't free it)
    c->col_idx = malloc((nnz ? (size_t)nnz : 1) * sizeof(int));
    c->val = malloc((nnz ? (size_t)nnz : 1) * sizeof(double));
    c->tile_ptr = malloc(((size_t)p + 1) * sizeof(unsigned int));
    c->bit_flag = calloc((size_t)lanes, sizeof(unsigned int));  // starts as all zeros
    c->y_offset = malloc((size_t)lanes * sizeof(int));
    c->seg_offset = malloc((size_t)lanes * sizeof(int));
    c->empty_start = calloc((size_t)p + 1, sizeof(int));
    seg_rows = malloc((size_t)T * sizeof(int));
    if (!c->col_idx || !c->val || !c->tile_ptr || !c->bit_flag || !c->y_offset ||
        !c->seg_offset || !c->empty_start || !seg_rows)
        goto fail;

    /* ---------- step 2: put every nonzero in its spot (transposing the tiles) ---------- */
    for (int spot = 0; spot < nnz; spot++) {
        int dst = spot;             // where it really goes

        if (spot < tail_start) {
            // it's inside a full tile, so move it to its transposed spot
            int tile = spot / T;
            int in_tile = spot % T;
            int lane = in_tile / sigma;
            int j = in_tile % sigma;
            dst = tile * T + j * omega + lane;
        }

        c->col_idx[dst] = csr->col[spot];
        c->val[dst] = csr->val[spot];
    }

    /* ---------- step 3: tile_ptr (which row does each tile start in?) ---------- */
    for (int t = 0; t <= p; t++)
        c->tile_ptr[t] = (unsigned int)find_row(c->row_ptr, nrows, t * T);

    /* ---------- step 4: the tile descriptors ---------- */
    c->empty_start[0] = 0;

    for (int t = 0; t < p; t++) {
        int tile_start = t * T;
        int tile_end = tile_start + T;
        int r0 = (int)c->tile_ptr[t];               // row of the tile's first nonzero
        unsigned int *flags = &c->bit_flag[t * omega];
        int nseg = 0;                               // number of row pieces ("segments") in this tile
        int has_empty = 0;

        // the first nonzero of a tile always starts a segment
        flags[0] |= 1u;
        seg_rows[nseg++] = r0;

        // go through the rows that START inside this tile
        for (int i = r0 + 1; i < nrows && c->row_ptr[i] < tile_end; i++) {
            int first = c->row_ptr[i];
            if (c->row_ptr[i + 1] == first)
                continue;                           // empty row, it has no nonzeros to flag
            int pos = first - tile_start;           // position inside the tile
            flags[pos / sigma] |= (1u << (pos % sigma));
            seg_rows[nseg++] = i;
        }

        // y_offset and seg_offset for every lane
        int running = 0;
        for (int l = 0; l < omega; l++) {
            c->y_offset[t * omega + l] = running;
            running += count_bits(flags[l]);

            int k = 0;
            if (flags[l] != 0) {
                // count the lanes after this one that have no 1-bits
                while (l + 1 + k < omega && flags[l + 1 + k] == 0)
                    k++;
            }
            c->seg_offset[t * omega + l] = k;
        }

        // does this tile have an empty row?  (then segment s is NOT simply row r0 + s)
        for (int s = 0; s < nseg; s++) {
            if (seg_rows[s] != r0 + s)
                has_empty = 1;
        }

        if (has_empty) {
            // make room, then save where each segment really lives
            if (empty_count + nseg > empty_cap) {
                int new_cap = empty_cap ? empty_cap * 2 : 1024;
                while (new_cap < empty_count + nseg)
                    new_cap *= 2;
                int *bigger = realloc(c->empty_offset, (size_t)new_cap * sizeof(int));
                if (!bigger)
                    goto fail;
                c->empty_offset = bigger;
                empty_cap = new_cap;
            }
            for (int s = 0; s < nseg; s++)
                c->empty_offset[empty_count + s] = seg_rows[s] - r0;
            empty_count += nseg;

            c->tile_ptr[t] |= CSR5_EMPTY_FLAG;      // remember "this tile has an empty row"
        }
        c->empty_start[t + 1] = empty_count;
    }

    free(seg_rows);
    free_csr(csr);
    return c;

fail:
    free(seg_rows);
    free_csr(csr);
    free_csr5(c);
    return NULL;
}


// Person 2 - Sequential CSR5 SpMV 

void spmv_sequential(const CSR5Matrix *A, const double *x, double *y) {

    if (A == NULL || x == NULL || y == NULL) {
        return;
    }

    // Initialize the output vector to zero
    for (unsigned int i = 0; i < A->nrows; i++) {
        y[i] = 0.0;
    }

    // Calculate the number of nonzeros in each complete tile
    int omega = A->omega;
    int sigma = A->sigma;
    int T = omega * sigma;

    // Loop through each complete CSR5 tile
    for (int t = 0; t < A->num_tiles; t++) {

        // Get the starting row of the tile
        int tile_row = CSR5_ROW(A->tile_ptr[t]);

        // Check whether the tile contains empty rows
        int has_empty = CSR5_HAS_EMPTY(A->tile_ptr[t]);

        // Loop through each lane in the tile
        for (int lane = 0; lane < omega; lane++) {

            int descriptor = t * omega + lane;

            unsigned int flags = A->bit_flag[descriptor];

            // Number of row segments before this lane
            int seg = A->y_offset[descriptor] - 1;

            // Loop through each nonzero element in the lane
            for (int j = 0; j < sigma; j++) {

                // Check whether this element starts a new row
                if ((flags >> j) & 1u) {
                    seg++;
                }

                int row;

                // Determine the actual row of the element
                if (has_empty) {
                    row = tile_row +
                          A->empty_offset[A->empty_start[t] + seg];
                } else {
                    row = tile_row + seg;
                }

                // Find the element in the transposed tile
                int idx = t * T + j * omega + lane;

                // Multiply and accumulate into the output vector
                y[row] += A->val[idx] * x[A->col_idx[idx]];
            }
        }
    }

    // Process remaining nonzeros in the CSR tail
    if ((unsigned int)A->tail_start < A->nnz) {

        unsigned int first_row = CSR5_ROW(A->tile_ptr[A->num_tiles]);

        for (unsigned int row = first_row; row < A->nrows; row++) {

            int start = A->row_ptr[row];
            int end = A->row_ptr[row + 1];

            // Avoid processing elements already handled by full tiles
            if (start < A->tail_start) {
                start = A->tail_start;
            }

            // Process the remaining elements in normal CSR order
            for (int j = start; j < end; j++) {
                y[row] += A->val[j] * x[A->col_idx[j]];
            }
        }
    }
}


/* Person 3 - Multithreaded CSR5 SpMV */

/* Information each thread needs to process its part of the matrix */
typedef struct {
    const CSR5Matrix *A;
    const double *x;
    double *local_y;
    int tid;
    int num_threads;
} CSR5Worker;


/* Each thread processes its assigned CSR5 tiles */
static void *spmv_worker(void *arg) {

    CSR5Worker *worker = (CSR5Worker *)arg;

    const CSR5Matrix *A = worker->A;
    const double *x = worker->x;
    double *y = worker->local_y;

    int tid = worker->tid;
    int num_threads = worker->num_threads;

    int omega = A->omega;
    int sigma = A->sigma;
    int T = omega * sigma;

    // Process the complete CSR5 tiles
    for (int t = tid; t < A->num_tiles; t += num_threads) {

        int tile_row = CSR5_ROW(A->tile_ptr[t]);
        int has_empty = CSR5_HAS_EMPTY(A->tile_ptr[t]);

        for (int lane = 0; lane < omega; lane++) {

            int descriptor = t * omega + lane;
            unsigned int flags = A->bit_flag[descriptor];

            int seg = A->y_offset[descriptor] - 1;

            for (int j = 0; j < sigma; j++) {

                if ((flags >> j) & 1u) {
                    seg++;
                }

                int row;

                if (has_empty) {
                    row = tile_row +
                          A->empty_offset[A->empty_start[t] + seg];
                } else {
                    row = tile_row + seg;
                }

                int idx = t * T + j * omega + lane;

                y[row] += A->val[idx] * x[A->col_idx[idx]];
            }
        }
    }

    // Process the remaining nonzeros in the CSR tail
    if ((unsigned int)A->tail_start < A->nnz) {

        unsigned int first_row =
            CSR5_ROW(A->tile_ptr[A->num_tiles]);

        for (unsigned int row = first_row + tid;
             row < A->nrows;
             row += num_threads) {

            int start = A->row_ptr[row];
            int end = A->row_ptr[row + 1];

            if (start < A->tail_start) {
                start = A->tail_start;
            }

            for (int j = start; j < end; j++) {
                y[row] += A->val[j] * x[A->col_idx[j]];
            }
        }
    }

    return NULL;
}


/* Run CSR5 SpMV using multiple threads */
void spmv_parallel(
    const CSR5Matrix *A,
    const double *x,
    double *y,
    int num_threads
) {

    if (A == NULL || x == NULL || y == NULL) {
        return;
    }

    if (num_threads <= 0) {
        spmv_sequential(A, x, y);
        return;
    }

    // Allocate space for the threads and their information
    pthread_t *threads =
        malloc((size_t)num_threads * sizeof(pthread_t));

    CSR5Worker *workers =
        malloc((size_t)num_threads * sizeof(CSR5Worker));

    double **partial_y =
        malloc((size_t)num_threads * sizeof(double *));

    if (threads == NULL || workers == NULL || partial_y == NULL) {
        free(threads);
        free(workers);
        free(partial_y);
        spmv_sequential(A, x, y);
        return;
    }

    // Give each thread its own output vector
    for (int i = 0; i < num_threads; i++) {

        partial_y[i] =
            calloc((size_t)A->nrows, sizeof(double));

        if (partial_y[i] == NULL) {

            for (int j = 0; j < i; j++) {
                free(partial_y[j]);
            }

            free(threads);
            free(workers);
            free(partial_y);

            spmv_sequential(A, x, y);
            return;
        }
    }

    // Create the threads
    int created = 0;

    for (int i = 0; i < num_threads; i++) {

        workers[i].A = A;
        workers[i].x = x;
        workers[i].local_y = partial_y[i];
        workers[i].tid = i;
        workers[i].num_threads = num_threads;

        if (pthread_create(
                &threads[i],
                NULL,
                spmv_worker,
                &workers[i]
            ) != 0) {

            break;
        }

        created++;
    }

    // Wait for all the successfully created threads
    for (int i = 0; i < created; i++) {
        pthread_join(threads[i], NULL);
    }

    // If a thread couldn't be created, use the sequential version
    if (created != num_threads) {

        for (int i = 0; i < num_threads; i++) {
            free(partial_y[i]);
        }

        free(threads);
        free(workers);
        free(partial_y);

        spmv_sequential(A, x, y);
        return;
    }

    // Combine the results from each thread
    for (unsigned int row = 0; row < A->nrows; row++) {

        y[row] = 0.0;

        for (int i = 0; i < num_threads; i++) {
            y[row] += partial_y[i][row];
        }
    }

    // Free allocated memory
    for (int i = 0; i < num_threads; i++) {
        free(partial_y[i]);
    }

    free(threads);
    free(workers);
    free(partial_y);
}