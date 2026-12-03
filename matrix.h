#ifndef __SPARSE_MATRIX_H__
#define __SPARSE_MATRIX_H__

typedef struct {
    int r;          // Row index
    int c;          // Column index
    double val;     // Matrix entry value
} COOElement;

typedef struct Matrix {
    unsigned int nrows;
    unsigned int ncols;
    unsigned int nnz;      // Total number of non-zero entries
    COOElement *elements;  // Array of non-zero elements
} TSparseMatrix;

// Read a Matrix Market file into COO form, and give the memory back
TSparseMatrix *read_coo_matrix(const char *filename);
void free_sparse_matrix(TSparseMatrix *m);

/* ======================================================================
 * CSR5 format (turn the COO matrix into CSR5)
 *
 * In short: take the nonzeros in CSR order (sorted by row) and chop them
 * into equal tiles of omega * sigma nonzeros (omega lanes, sigma per lane).
 * Leftovers at the end (not enough for a full tile) are the "tail" and
 * stay in plain CSR order.  p = number of full tiles.
 *
 *   row_ptr, col_idx, val   Normal CSR arrays, except that inside each full
 *                           tile the nonzero number (lane * sigma + j) is
 *                           stored at spot (j * omega + lane) of the tile.
 *   tile_ptr                p + 1 numbers: the row of each tile's first
 *                           nonzero. Top bit set = tile has an empty row.
 *                           tile_ptr[p] = row of the first tail nonzero.
 *   bit_flag                1 bit per nonzero (omega numbers per tile).
 *                           Bit j of lane l is 1 if that nonzero starts a
 *                           row (a tile's first nonzero always counts).
 *   y_offset                How many 1-bits are in the lanes to the left.
 *   seg_offset              Only for SIMD-style adding; a simple SpMV loop
 *                           doesn't need it.
 *   empty_start/offset      Only for tiles with an empty row: says which
 *                           row each piece of the tile belongs to.
 *
 * Row of nonzero (lane, j) in tile t:
 *   seg = y_offset[t*omega + lane]
 *         + (1-bits among bits 0..j of bit_flag[t*omega + lane]) - 1
 *   row = tile row + seg                                  (no empty rows)
 *   row = tile row + empty_offset[empty_start[t] + seg]   (has empty rows)
 *   ("tile row" = tile_ptr[t] without the top bit)
 *
 * SpMV people: a row can span two tiles (or the tail), so ADD each partial
 * sum into y (y += ...) and start y at all zeros.
 * ====================================================================== */

#define CSR5_OMEGA 4        // default number of lanes per tile
#define CSR5_SIGMA 16       // default number of nonzeros per lane (max 32)

#define CSR5_EMPTY_FLAG     0x80000000u
#define CSR5_ROW(x)         ((x) & 0x7FFFFFFFu)                // row number without the flag
#define CSR5_HAS_EMPTY(x)   (((x) & CSR5_EMPTY_FLAG) != 0)     // does this tile have an empty row?

typedef struct {
    unsigned int nrows;
    unsigned int ncols;
    unsigned int nnz;

    int omega;              // lanes per tile
    int sigma;              // nonzeros per lane
    int num_tiles;          // p = number of FULL tiles
    int tail_start;         // p * omega * sigma = where the tail begins

    int *row_ptr;           // nrows + 1
    int *col_idx;           // nnz (tiles transposed)
    double *val;            // nnz (tiles transposed)

    unsigned int *tile_ptr; // num_tiles + 1

    unsigned int *bit_flag; // num_tiles * omega
    int *y_offset;          // num_tiles * omega
    int *seg_offset;        // num_tiles * omega
    int *empty_start;       // num_tiles + 1
    int *empty_offset;      // only for tiles with empty rows
} CSR5Matrix;

// Convert a COO matrix into CSR5.  omega >= 1, 1 <= sigma <= 32.
// Returns NULL if something goes wrong.
CSR5Matrix *coo_to_csr5(const TSparseMatrix *m, int omega, int sigma);

// Give back all the memory of a CSR5 matrix.
void free_csr5(CSR5Matrix *c);

//Sequential sparse matrix-vector multiplication
void spmv_sequential(const CSR5Matrix *A, const double *x, double *y);

//Multithreaded sparse matrix-vector multiplication
void spmv_parallel(
    const CSR5Matrix *A,
    const double *x,
    double *y,
    int num_threads
);

#endif