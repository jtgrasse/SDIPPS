//------------------------------------------------------------------------------
// SPEX_SDIPPS/Test/sdipps_pivot_log.h: simplex pivot logs for the LP tests
//------------------------------------------------------------------------------

// Shared by sdipps_lp_test.c (updates) and sdipps_lp_refactor.c (the
// refactorization baseline).
//
// A pivot log (written by QSopt_ex) holds, with % comment lines anywhere and
// 0-based indices:
//
//      A           m N nz, then nz lines "row col value"
//      b           m nz, then nz lines "row value"
//      c           N nz, then nz lines "col value"
//      l, u        bounds (read and ignored)
//      B           the starting basis: m column indices of A
//      U           one per basis change: "leaving entering"
//      x, y, d     the final exact solution (only y is kept); z (ignored)
//
// Values are exact rationals "p/q" or integers.
//
// A is made integral by diagonal scaling, A' = R A S with R = diag (r_i) and
// S = diag (s_j) rational, in one of two ways:
//
//      rows (default)  r_i = the LCM of the denominators of row i, then
//                      s_j = 1 / the gcd of column j of R A, then r_i is
//                      divided by the gcd of row i of R A S
//      columns only    r_i = 1, s_j = the LCM of the denominators of
//                      column j
//
// The scaling multiplies every k-by-k minor on rows I and columns J by
// prod r_I * prod s_J, so it adds that many bits to every REF entry; for the
// logs in Test/Data the rows scaling adds 2 to 7 times fewer bits to the
// determinant of a basis than the columns-only one.  Since A's rows never
// change, both are fixed for the whole run.  Every basis matrix built here
// is therefore B' = R B S_B, and the log is read as the scaled LP
//
//      B x = b        becomes  B' x' = b',      b' = R b,    x = S_B x'
//      B^T y = c_B    becomes  B'^T y' = c'_B,  c' = S c,    y = R y'
//
// b, c and y below hold b', c' and y'.
//
// The basis is kept as basis[slot] (the column of A in column `slot` of the
// basis matrix) and slot_of[col] (-1 if col is not basic).  An entering
// column takes the slot of the leaving one.
//
// Read the log BEFORE SPEX_initialize: the reader calls GMP directly, and
// after SPEX_initialize GMP lists each block it allocates until the next
// SPEX GMP wrapper call, so many direct calls in a row become very slow.

#ifndef SDIPPS_PIVOT_LOG_H
#define SDIPPS_PIVOT_LOG_H

#include "spex_demos.h"

typedef struct
{
    int64_t m, N ;          // A is m-by-N
    int64_t nz ;            // number of entries of A
    int64_t *Ap ;           // A' = R A S by column (integral):
    int64_t *Ai ;           // column j is Ai, Ax [Ap [j] ... Ap [j+1]-1]
    mpz_t *Ax ;
    mpq_t *rowscale ;       // r_i, size m
    mpq_t *colscale ;       // s_j, size N
    int64_t *colbits ;      // total bits of the entries of column j of A'
    mpq_t *b ;              // b' = R b, dense, size m
    mpq_t *c ;              // c' = S c, dense, size N
    mpq_t *y ;              // y' = R^{-1} y for QSopt_ex's final dual
                            // solution y, size m (or NULL)
    int64_t *basis0 ;       // starting basis, m column indices
    int64_t nupdates ;
    int64_t *leaving ;      // update k: column leaving[k] leaves the basis,
    int64_t *entering ;     // column entering[k] enters it
}
pivot_log ;

// read a pivot log, scaling the rows and columns of A (scale_rows true) or
// the columns only; false (with a message) if it cannot be read
bool lp_read (const char *filename, pivot_log *L, bool scale_rows) ;

// the bits the scaling adds to the determinant of the basis matrix:
// log2 |prod r * prod s_basis|
double lp_scale_bits (const pivot_log *L, const int64_t *basis) ;

void lp_free (pivot_log *L) ;

//------------------------------------------------------------------------------
// the basis
//------------------------------------------------------------------------------

// basis = the starting basis; allocates basis (size m) and slot_of (size N)
bool lp_basis_start (const pivot_log *L, int64_t **basis, int64_t **slot_of) ;

// the slot of update k's leaving column, or -1 (with a message) if update k
// does not fit the current basis
int64_t lp_update_slot (const pivot_log *L, const int64_t *slot_of, int64_t k);

// apply update k to the basis (it must fit: see lp_update_slot)
void lp_basis_apply (const pivot_log *L, int64_t *basis, int64_t *slot_of,
    int64_t k) ;

//------------------------------------------------------------------------------
// SPEX matrices
//------------------------------------------------------------------------------

// B' = A' (:, basis), as SPEX_CSC SPEX_MPZ
SPEX_info lp_basis_matrix (SPEX_matrix *B_handle, const pivot_log *L,
    const int64_t *basis, const SPEX_options option) ;

// column j of A', as an m-by-1 SPEX_DYNAMIC_CSC SPEX_MPZ matrix
SPEX_info lp_column (SPEX_matrix *vk_handle, const pivot_log *L, int64_t j,
    const SPEX_options option) ;

// b', as an m-by-1 SPEX_DENSE SPEX_MPZ matrix (made integral, see b->scale)
SPEX_info lp_rhs_b (SPEX_matrix *b_handle, const pivot_log *L,
    const SPEX_options option) ;

// c'_B, as an m-by-1 SPEX_DENSE SPEX_MPZ matrix (made integral)
SPEX_info lp_rhs_cB (SPEX_matrix *c_handle, const pivot_log *L,
    const int64_t *basis, const SPEX_options option) ;

// SPEX LU of B' (analyze + factorize), in updatable form; the time of
// analyze + factorize is returned in *t_factor
SPEX_info lp_factorize (SPEX_factorization *F_handle, double *t_factor,
    const pivot_log *L, const int64_t *basis, const SPEX_options option) ;

//------------------------------------------------------------------------------
// solves, checks and metrics
//------------------------------------------------------------------------------

// x = solution of B' x = b' with SPEX_update_solve, and, if do_tsolve,
// y = solution of B'^T y = c'_B with SPEX_update_tsolve (otherwise y is
// left NULL).  The solves are timed; c'_B is built for the current basis
// (not timed).
SPEX_info lp_solves (SPEX_matrix *x, SPEX_matrix *y, double *t_solve,
    double *t_tsolve, bool do_tsolve, SPEX_factorization F,
    const SPEX_matrix b, const pivot_log *L, const int64_t *basis,
    const SPEX_options option) ;

// Check x (and y, unless it is NULL) exactly against B' built from
// scratch.  If final_basis and the log has QSopt_ex's y, also check that y
// equals it.
SPEX_info lp_check (bool *ok, const SPEX_matrix x, const SPEX_matrix y,
    const SPEX_matrix b, const pivot_log *L, const int64_t *basis,
    bool final_basis, const SPEX_options option) ;

// Size of a factorization.  Entries are counted and measured as stored: with
// a pending scale, the stored x[p], not x[p] * scale.
typedef struct
{
    int64_t nnz_L, nnz_U ;      // nonzero values, pivots included (SPEX LU
                                // also stores entries that cancelled to
                                // zero; those are not counted)
    int64_t bits ;              // total bits of every integer F stores: the
                                // entries of L and U, the pending scales
                                // (numerator and denominator), the pivots
    int64_t max_bits_L ;        // largest off-diagonal entry of L, in bits
    int64_t max_bits_U ;        // largest off-diagonal entry of U, in bits
    int64_t max_bits_rho ;      // largest pivot (rhos), in bits
    int64_t max_bits_scale ;    // largest pending scale p/q of a vector:
                                // bits (p) + bits (q); 0 if there is none
}
lp_metrics ;

void lp_factor_metrics (SPEX_factorization F, lp_metrics *M) ;

// number of nonzero values in v (explicit zeros are not counted)
int64_t lp_vector_nnz (const SPEX_vector v) ;

// total bits of the entries of B'
int64_t lp_basis_bits (const pivot_log *L, const int64_t *basis) ;

#endif
