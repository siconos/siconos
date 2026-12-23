// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef SparseMatrix_H
#define SparseMatrix_H

/*!\file CSparseMatrix.h
  Structure definition and functions related to sparse matrix storage in Numerics
*/

#include <cs.h>
#include <inttypes.h>
#include <stdbool.h>  // for bool
#include <stdio.h>    // for FILE

/** Sparse matrix structure

  switch to the proper cxspsarse (T. Davies) interface
 */

typedef struct CS_NAME(_sparse) CSparseMatrix;
// Format types for printf
// See https://en.cppreference.com/w/cpp/types/integer
#ifdef CS_LONG
#define PRCS_INT PRId64
#else
#define PRCS_INT PRId32
#endif

/*  we use csparse from Timothy Davis

    Timothy Davis,
    Direct Methods for Sparse Linear Systems,
    SIAM, 2006,
    ISBN: 0898716136,
    LC: QA188.D386.

   matrix in compressed row/column or triplet form :
{
csi nzmax ;   : maximum number of entries
csi m  ;      : number of rows
csi n ;       : number of columns
csi *p ;      : compressed: row (size m+1) or column (size n+1) pointers; triplet: row indices
(size nz) csi *i ;      : compressed: column or row indices, size nzmax; triplet: column
indices (size nz) double *x ;   :  numerical values, size nzmax csi nz ;      : # of entries in
triplet matrix; -1 for compressed columns; -2 for compressed rows

}

csi is either int64_t or int32_t and this is controlled at compile time*/

#define NSM_UNKNOWN_ERR(func, orig) \
  fprintf(stderr, #func ": unknown origin %d for sparse matrix\n", orig);

#define NSM_NROW_CSR(mat) mat->n
#define NSM_NCOL_CSR(mat) mat->m

#if defined(__cplusplus)
extern "C" {
#endif

/** Information used and produced by CSparse for an LU factorization*/
typedef struct {
  CS_INT n; /**< size of linear system */
  css* S;   /**< symbolic analysis */
  csn* N;   /**< numerics factorization */
} CSparseMatrix_factors;

/** compute a LU factorization of A and store it in a workspace
 *
 *  \param order control if ordering is used
 *  \param A the sparse matrix
 *  \param tol the tolerance
 *  \param cs_lu_A the parameter structure that eventually holds the factors
 *  \return true if the factorization was successful, 1 otherwise
 */
bool CSparseMatrix_lu_factorization(CS_INT order, const CSparseMatrix* A, double tol,
                                    CSparseMatrix_factors* cs_lu_A);

/** compute a Cholesky factorization of A and store it in a workspace
 *
 *  \param order control if ordering is used
 *  \param A the sparse matrix
 *  \param cs_chol_A the parameter structure that eventually holds the factors
 *  \return true if the factorization was successful, 1 otherwise
 */
bool CSparseMatrix_chol_factorization(CS_INT order, const CSparseMatrix* A,
                                      CSparseMatrix_factors* cs_chol_A);

/** compute a LDLT factorization of A and store it in a workspace
 *
 *  \param order control if ordering is used
 *  \param A the sparse matrix
 *  \param cs_ldlt_A the parameter structure that eventually holds the factors
 *  \return true if the factorization was successful, false otherwise, in particular for a zero
 *  pivot (LDL_numeric stops at the first one: the factors are incomplete)
 */
bool CSparseMatrix_ldlt_factorization(CS_INT order, const CSparseMatrix* A,
                                      CSparseMatrix_factors* cs_ldlt_A);

/** numeric LDLT factorization of A with the symbolic analysis kept in cs_ldlt_A (fill-reducing
 *  permutation, elimination tree, column pointers of L): for a matrix with the pattern of the
 *  one given to CSparseMatrix_ldlt_factorization (same column pointers and row indices,
 *  explicit zeros included) and other values. The AMD ordering and the symbolic factorization
 *  are not redone; the factors are those CSparseMatrix_ldlt_factorization would give for A.
 *
 *  \param A the sparse matrix (compressed-column form)
 *  \param cs_ldlt_A the factors of a previous CSparseMatrix_ldlt_factorization, updated
 *  \return 0 if the numeric factorization was done; d + 1 > 0 for a zero pivot in column d
 *  (the factors are then incomplete: as with the same pattern a new factorization would use
 * the same ordering, it would fail in the same way); -1 if cs_ldlt_A does not hold a
 *  factorization of this size (or no memory): the factors are then unchanged
 */
CS_INT CSparseMatrix_ldlt_refactorization(const CSparseMatrix* A,
                                          CSparseMatrix_factors* cs_ldlt_A);

/** map from the entries of a triplet matrix to the entries of its compressed-column form
 *  C = cs_compress(T): C->x[map[k]] = T->x[k] and C->i[map[k]] = T->i[k] (cs_compress keeps
 *  the order of the triplet inside each column and does not sum duplicates). With it, new
 *  values written in the triplet are copied to C without a new compression, and the pattern
 *  of C is unchanged (a factorization that depends on it can be reused).
 *
 *  \param T the triplet matrix
 *  \param C its compressed-column form
 *  \return the map (T->nz entries, to be freed with free), NULL if C is not cs_compress(T)
 */
CS_INT* CSparseMatrix_compress_map(const CSparseMatrix* T, const CSparseMatrix* C);

/** reuse a LU factorization (stored in the cs_lu_A) to solve a linear system Ax = b
 *
 *  \param cs_lu_A contains the LU factors of A, permutation information
 *  \param x workspace
 *  \param[in,out] b on input RHS of the linear system; on output the solution
 *  \return 0 if failed, 1 otherwise*/
CS_INT CSparseMatrix_solve(CSparseMatrix_factors* cs_lu_A, double* x, double* b);

/** reuse a LU factorization (stored in the cs_lu_A) to solve a linear system Ax = B
 *  with a sparse r.h.s
 *
 *  \param cs_lu_A contains the LU factors of A, permutation information
 *  \param X a csc sparse matrix workspace
 *  \param[in,out] B on input sparse RHS of the linear system; on output the solution
 *  \return 0 if failed, 1 otherwise*/
CS_INT CSparseMatrix_spsolve(CSparseMatrix_factors* cs_lu_A, CSparseMatrix* X,
                             CSparseMatrix* B);

/** reuse a Cholesky factorization (stored in the cs_chol_A) to solve a linear system Ax = b
 *
 *  \param cs_chol_A contains the Cholesky factors of A, permutation information
 *  \param x workspace
 *  \param[in,out] b on input RHS of the linear system; on output the solution
 *  \return 0 if failed, 1 otherwise*/
CS_INT CSparseMatrix_chol_solve(CSparseMatrix_factors* cs_chol_A, double* x, double* b);

/** reuse a Cholesky factorization (stored in the cs_chol_A) to solve a linear system Ax = B
 *  with a sparse r.h.s
 *
 *  \param cs_chol_A contains the Cholesky factors of A, permutation information
 *  \param X a csc sparse matrix workspace
 *  \param[in,out] b on input sparse RHS of the linear system; on output the solution
 *  \return false if failed, true otherwise*/
bool CSparseMatrix_chol_spsolve(CSparseMatrix_factors* cs_chol_A, CSparseMatrix* X,
                                CSparseMatrix* B);

/** reuse a LDLT factorization (stored in the cs_ldlt_A) to solve a linear system Ax = b
 *
 *  \param cs_ldlt_A contains the LDLT factors of A, permutation information
 *  \param x workspace
 *  \param[in,out] b on input RHS of the linear system; on output the solution
 *  \return 0 if failed, 1 otherwise*/
CS_INT CSparseMatrix_ldlt_solve(CSparseMatrix_factors* cs_ldlt_A, double* x, double* b);

/** Free a workspace related to a LU factorization
 *
 *  \param cs_lu_A the structure to free
 */
void CSparseMatrix_free_lu_factors(CSparseMatrix_factors* cs_lu_A);

/** Matrix vector multiplication : y = alpha*A*x+beta*y
 *
 *  \param[in] alpha matrix coefficient
 *  \param[in] A the sparse matrix
 *  \param[in] x pointer on a dense vector of size A->n
 *  \param[in] beta vector coefficient
 *  \param[in, out] y pointer on a dense vector of size A->n
 *  \return 0 if A x or y is NULL else 1
 */
int CSparseMatrix_aaxpby(const double alpha, const CSparseMatrix* A, const double* x,
                         const double beta, double* y);

/** Allocate a CSparse matrix for future copy (as in NSM_copy)
 *
 *  \param m the matrix used as model
 *  \return an newly allocated matrix
 */
CSparseMatrix* CSparseMatrix_alloc_for_copy(const CSparseMatrix* const m);

CS_INT CSparseMatrix_to_dense(const CSparseMatrix* const A, double* B);

/** print a matrix to std output
 *
 *  \param A matrix to print
 *  \param brief if positive, print only a portion of the matrix
 */
int CSparseMatrix_print(const CSparseMatrix* A, int brief);

/** print a matrix to a text file
 *
 *  \param A matrix to print
 *  \param brief if positive, print only a portion of the matrix
 *  \param file file descriptor*/
int CSparseMatrix_print_in_file(const CSparseMatrix* A, int brief, FILE* file);

int CSparseMatrix_print_in_Matlab_file(const CSparseMatrix* A, int brief, FILE* file);
bool CSparseMatrix_is_equal(const CSparseMatrix* A, const CSparseMatrix* B, double tol);

/** symmetry test of a compressed-column matrix, relative to its largest entry
 *  \param A the matrix (csc)
 *  \param rtol relative tolerance: max |A - A^T| <= rtol max |A|
 *  \return true if A is square and symmetric within rtol (false for a triplet or on failure)
 */
bool CSparseMatrix_is_symmetric(const CSparseMatrix* A, double rtol);

/** predicted cost of the Cholesky factorization of a symmetric compressed-column matrix with
 *  the ordering of CSparseMatrix_chol_factorization(1, ...) (symbolic analysis only: AMD
 *  ordering, elimination tree and column counts, much cheaper than the factorization)
 *  \param A the matrix (csc, square, symmetric)
 *  \param[out] lnz number of nonzeros of the factor L
 *  \param[out] flops sum over the columns of L of the squared counts (cost of the numerical
 *  factorization, up to a constant)
 *  \return 0 on success, 1 otherwise (triplet or rectangular matrix, failure)
 */
int CSparseMatrix_chol_symbolic_cost(const CSparseMatrix* A, double* lnz, double* flops);

CSparseMatrix* CSparseMatrix_new_from_file(FILE* file);

/** Add an entry to a triplet matrix only if the absolute value is
 *  greater than  threshold
 *
 *  \param T the sparse matrix
 *  \param i row index
 *  \param j column index
 *  \param x the value
 *  \return integer value : 1 if the absolute value is less than
 *  DBL_EPSILON, otherwise the return value of cs_entry.
 */
CS_INT CSparseMatrix_zentry(CSparseMatrix* T, CS_INT i, CS_INT j, double x, double threshold);

/* add a block (col-major dense) to triplet matrix only if value is not (nearly) null */
CS_INT CSparseMatrix_block_dense_zentry(CSparseMatrix* T, CS_INT row_off, CS_INT col_off,
                                        const double* x, CS_INT row_size, CS_INT col_size,
                                        double threshold);

/** Add an entry to a symmetric triplet matrix only if the absolute value is
 *  greater than threshold
 *
 *  \param T the sparse matrix
 *  \param i row index
 *  \param j column index
 *  \param x the value
 *  \return integer value : 1 if the absolute value is less than
 *  DBL_EPSILON, otherwise the return value of cs_entry.
 */
CS_INT CSparseMatrix_symmetric_zentry(CSparseMatrix* T, CS_INT i, CS_INT j, double x,
                                      double threshold);

/** Add an entry to a triplet matrix
 *
 *  \param T the sparse matrix
 *  \param i row index
 *  \param j column index
 *  \param x the value
 */
CS_INT CSparseMatrix_entry(CSparseMatrix* T, CS_INT i, CS_INT j, double x);

/** Add an entry to a symmetric triplet matrix
 *
 *  \param T the sparse matrix
 *  \param i row index
 *  \param j column index
 *  \param x the value
 */
CS_INT CSparseMatrix_symmetric_entry(CSparseMatrix* T, CS_INT i, CS_INT j, double x);

/** Check if the given triplet matrix is properly constructed (col and row indices are correct)
 *
 *  \param T the sparse matrix to check
 *  \return 0 if the matrix is fine, 1 otherwise
 */
int CSparseMatrix_check_triplet(CSparseMatrix* T);

/** Check if the given triplet matrix is properly constructed (col and row indices are correct)
 *
 *  \param T the sparse matrix to check
 *  \return 0 if the matrix is fine, 1 otherwise
 */
int CSparseMatrix_check_csc(CSparseMatrix* T);

/** Free space allocated for a SparseMatrix. note : cs_spfree also
 *  free the cs_struct this fails when the struct is allocated on
 *  the stack.
 *
 *  \param A the sparse matrix
 *  \return NULL on success
 */
CSparseMatrix* CSparseMatrix_spfree_on_stack(CSparseMatrix* A);

/** Copy a CSparseMatrix inside another CSparseMatrix.
 *  Reallocations are performed if B cannot hold a copy of A
 *
 *  \param[in] A a CSparseMatrix
 *  \param[in,out] B a CSparseMatrix
 */
int CSparseMatrix_copy(const CSparseMatrix* const A, CSparseMatrix* B);

/** Multiply a matrix with a double alpha*A (in place)
 *
 *  \param alpha the  coefficient
 *  \param A the  matrix
 */
int CSparseMatrix_scal(const double alpha, const CSparseMatrix* A);

/** Return the element A(i,j)
 *
 *  \param A the sparse matrix
 *  \param i the row index
 *  \param j the column index
 */
double CSparseMatrix_get_value(const CSparseMatrix* A, CS_INT i, CS_INT j);

/** print a matrix to a text file in pyhton format
 *
 *  \param m matrix to print
 *  \param file file descriptor*/
void CSparseMatrix_write_in_file_python(const CSparseMatrix* const m, FILE* file);

/** Compute the max by columns of a sparse matrix
 *
 *  \param A the sparse matrix
 *  \param max the vector of maximum by columns
 *  \param j the column index
 */
int CSparseMatrix_max_by_columns(const CSparseMatrix* A, double* max);

/** Compute the max in absolute value  by columns of a sparse matrix
 *
 *  \param A the sparse matrix
 *  \param max the vector of maximum by columns
 *  \param j the column index
 */
int CSparseMatrix_max_abs_by_columns(const CSparseMatrix* A, double* max);

#if defined(__cplusplus)
}
#endif

#endif
