// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef NumericsMatrix_H
#define NumericsMatrix_H

/*!\file NumericsMatrix.h
  \brief Structure definition and functions related to matrix storage in Numerics
*/

#include <stdio.h>  // for size_t, FILE, NULL

#include "CSparseMatrix.h"  // for CS_INT, CSparseMatrix
#include "NM_types.h"       // NM_DENSE ...
#include "NumericsDataVersion.h"
#include "NumericsFwd.h"           // for NumericsMatrix, NumericsSparseMatrix, Spa...
#include "NumericsSparseMatrix.h"  // for NSM_linear_solver typedef
#ifndef __cplusplus
#include <stdbool.h>  // for bool
#endif
#ifdef SICONOS_HAS_MPI
#include "NM_MPI.h"
#endif
#ifdef WITH_OPENSSL
#include <openssl/sha.h>
#endif

/** \struct NumericsMatrixInternalData NumericsMatrix.h
 * Structure for simple workspaces
 */
typedef struct {
  size_t iWorkSize;    /**< size of iWork */
  void* iWork;         /**< integer workspace */
  size_t sizeof_elt;   /**< sizeof_elt of an element in bytes (result of sizeof for instance)*/
  size_t dWorkSize;    /**< size of dWork */
  double* dWork;       /**< double workspace */
  bool isLUfactorized; /**<  true if the matrix has already been LU-factorized */
  bool isCholeskyfactorized; /**<  true if the matrix has already been Cholesky factorized */
  bool isLDLTfactorized;     /**<  true if the matrix has already been LDLT factorized */
  bool isInversed; /**<  true if the matrix contains its inverse (in place inversion) */
#ifdef SICONOS_HAS_MPI
  MPI_Comm mpi_comm; /**< optional mpi communicator */
#endif
#ifdef WITH_OPENSSL
  size_t values_sha1_count;                     /**< counter for sha1 */
  unsigned char values_sha1[SHA_DIGEST_LENGTH]; /**< sha1 hash of
                                                 * values. Matrices of
                                                 * differents sizes may have
                                                 * the same hash */
#endif
} NumericsMatrixInternalData;

/** \struct NumericsMatrix NumericsMatrix.h
    Interface to different type of matrices in numerics component.

    See NM_* functions for linear algebra operations on dense, sparse block and sparse storage.
*/
struct NumericsMatrix {
  NM_types storageType;                      /**< the type of storage:
                                           0: dense (double*),
                                           1: SparseBlockStructuredMatrix,
                                           2: classical sparse (csc, csr or triplet) via CSparse (from T. Davis)*/
  int size0;                                 /**< number of rows */
  int size1;                                 /**< number of columns */
  double* dense;                             /**< dense storage */
  SparseBlockStructuredMatrix* sparse_block; /**< sparse block storage */
  NumericsSparseMatrix* sparse;              /**< csc, csr or triplet storage */

  NumericsMatrixInternalData*
      internalData; /**< internal storage, used for workspace among other things */

  NumericsDataVersion version; /*< version of dense storage */

  NumericsMatrix* destructible; /**<pointer on the destructible
                                 * matrix, by default points toward
                                 * the matrix itself */
};

typedef struct {
  int size0;
  int size1;
  NumericsMatrix* D1;
  NumericsMatrix* D2;
  NumericsMatrix* A;
} BalancingMatrices;

/*! RawNumericsMatrix is used without conversion in python */
typedef NumericsMatrix RawNumericsMatrix;

typedef enum {
  NM_NONE,         /**< keep nothing */
  NM_KEEP_FACTORS, /**< keep all the factorization data (useful to reuse the factorization) */
  NM_PRESERVE      /**< keep the matrix as-is (useful for the dense case) */
} NM_gesv_opts;

#if defined(__cplusplus)
extern "C" {
#endif

/**************************************************/
/** Constructors and destructors   ****************/
/**************************************************/

/** Creation of an empty NumericsMatrix.
 *
 *  \return a pointer to allocated space
 */
RawNumericsMatrix* NM_new(void);
RawNumericsMatrix* NM_eye(int size);
RawNumericsMatrix* NM_scalar(int size, double s);

/** create a NumericsMatrix as an empty shell
 *
 *  No actual matrix values are allocated. For NM_DENSE no buffer is allocated
 *  (dense is NULL); for NM_SPARSE and NM_SPARSE_BLOCK the wrapper structs
 *  (sparse_block/sparse) are allocated but contain no entries yet. The caller may
 *  also provide its own data through NM_create_with_data.
 *
 *  \param storageType the type of storage
 *  \param size0 number of rows
 *  \param size1 number of columns
 *  \return a pointer to a NumericsMatrix
 */
RawNumericsMatrix* NM_create(NM_types storageType, int size0, int size1);

/** create a NumericsMatrix and possibly set the data
 *
 *  The data pointer is attached to the matrix as-is; its allocation is the
 *  caller's responsibility. If NULL, all matrixX fields are set to NULL.
 *
 *  \param storageType the type of storage
 *  \param size0 number of rows
 *  \param size1 number of columns
 *  \param data pointer to the matrix data. For NM_DENSE this is a double*,
 *  for NM_SPARSE_BLOCK a SparseBlockStructuredMatrix*, and for NM_SPARSE a
 *  NumericsSparseMatrix*.
 *  \return a pointer to a NumericsMatrix
 */
RawNumericsMatrix* NM_create_with_data(NM_types storageType, int size0, int size1, void* data);
RawNumericsMatrix* NM_create_from_filename(const char* filename);
RawNumericsMatrix* NM_create_from_file(FILE* file);

/** new NumericsMatrix with sparse storage from minimal set of data
 *
 *  \param[in] size0 number of rows
 *  \param[in] size1 number of columns
 *  \param[in] m1 the SparseBlockStructuredMatrix
 *  \return  a pointer to a NumericsMatrix
 */
RawNumericsMatrix* NM_new_SBM(int size0, int size1, SparseBlockStructuredMatrix* m1);

/** create a NumericsMatrix similar to the another one. The structure is the same
 *
 *  \param mat the model matrix
 *  \return a pointer to a NumericsMatrix
 */
RawNumericsMatrix* NM_duplicate(NumericsMatrix* mat);

/** new NumericsMatrix equal to the transpose of a given matrix
 *
 *  \param[in] A
 *  \return  a pointer to a NumericsMatrix
 */
RawNumericsMatrix* NM_transpose(NumericsMatrix* A);

/** set NumericsMatrix fields to NULL
 *
 *  \param A a matrix
 */
void NM_null(NumericsMatrix* A);

/**
    Free memory for a NumericsMatrix. Warning: call this function only if you are sure that
    memory has been allocated for the structure in Numerics. This function is assumed that the
   memory is "owned" by this structure. Note that this function does not free m.

    \param m the matrix to be deleted.
 */

void NM_clear(NumericsMatrix* m);

NumericsMatrix* NM_free(NumericsMatrix* m);

/**
    Free memory for a NumericsMatrix except the dense matrix that is assumed not to be owned.

    \param m the matrix to be cleared.
 */
NumericsMatrix* NM_free_not_dense(NumericsMatrix* m);
/**
   Free memory for a NumericsMatrix except the SBM matrix that is assumed not to be owned.
   Note that this function does not free m.

   \param m the matrix to be cleared.
 */
NumericsMatrix* NM_free_not_SBM(NumericsMatrix* m);

/** Free memory for a NumericsMatrix except for a given storage. Warning: call this function
   only if you are sure that memory has been allocated for the structure in Numerics. This
   function is assumed that the memory is "owned" by this structure. Note that this function
   does not free m.

    \param m the matrix to be deleted.
    \param storageType to be kept.
 */
int NM_clear_other_storages(NumericsMatrix* M, NM_types storageType);

/** Clear dense storage, if it is existent.
 *
 *  \param[in,out] A a Numericsmatrix
 */
void NM_clearDense(NumericsMatrix* A);

/** Clear sparse block storage, if it is existent.
 *
 *  \param[in,out] A a Numericsmatrix
 */
void NM_clearSparseBlock(NumericsMatrix* A);

/** Clear sparse data, if it is existent.
 *  The linear solver parameters are also cleared.
 *
 *  \param[in,out] A a Numericsmatrix
 */
void NM_clearSparse(NumericsMatrix* A);

/** Clear triplet storage, if it is existent.
 *
 *  \param[in,out] A a Numericsmatrix
 */
void NM_clearTriplet(NumericsMatrix* A);

/** Clear half triplet storage, if it is existent.
 *
 *  \param[in,out] A a Numericsmatrix
 */
void NM_clearHalfTriplet(NumericsMatrix* A);

/** Clear compressed column storage, if it is existent.
 *
 *  \param[in,out] A a Numericsmatrix
 */
void NM_clearCSC(NumericsMatrix* A);

/** Clear transposed compressed column storage, if it is existent.
 *
 *  \param[in,out] A a Numericsmatrix
 */
void NM_clearCSCTranspose(NumericsMatrix* A);

/** Clear compressed row storage, if it is existent.
 *
 *  \param[in,out] A a Numericsmatrix
 */
void NM_clearCSR(NumericsMatrix* A);

/** Clear triplet, csc, csc transposed storage, if they are existent.
 *  Linear solver parameters are preserved.
 *
 *  \param[in,out] A a Numericsmatrix
 */
void NM_clearSparseStorage(NumericsMatrix* A);

/* XXXXXX: to be rewritten Direct computation of the solution of a real system of linear
 *  equations: A x = b. The factorized matrix A is kept for future solve.
 *  If A is already factorized, the solve the linear system from it
 *  \warning this is not enable for all the solvers, your mileage may vary
 *  \param[in,out] A a NumericsMatrix. On a dense factorisation
 *  A.iWork is initialized.
 *
 *  \param[in,out] b pointer on a dense vector of size A->size1
 *  \param keep if set to NM_KEEP_FACTORS, keep all the info related to the factorization to
 *  allow for future solves. If A is already factorized, just solve the linear
 *  system. If set to NM_PRESERVE, preserve the original matrix (just used in
 *  the dense case). if NM_NONE, discard everything.
 *  \return 0 if successful, else the error is specific to the backend solver
 *  used
 */

/** Get Matrix internal data with initialization if needed.
 *
 *  \param[in,out] A a NumericsMatrix.
 *  \return a pointer on internal data.
 */
NumericsMatrixInternalData* NM_internalData(NumericsMatrix* A);

/** Allocate the internalData structure (but not its content!)
 *
 *  \param M the matrix to modify
 */
void NM_internalData_alloc(NumericsMatrix* M);

/** Copy the internalData structure
 *
 *  \param M the matrix to modify
 */
void NM_internalData_copy(const NumericsMatrix* const A, NumericsMatrix* B);

/** Integer work vector initialization, if needed.
 *
 *  \param[in,out] A pointer on a NumericsMatrix.
 *  \param[in] size number of element to allocate
 *  \param[in] sizeof_elt of an element in bytes (result of sizeof for instance)
 *  \return pointer on A->iWork allocated space of with the right size
 */
void* NM_iWork(NumericsMatrix* A, size_t size, size_t sizeof_elt);

/** Double workspace initialization, if needed.
 *
 *  \param[in,out] A pointer on a NumericsMatrix.
 *  \param[in] size the size of needed space.
 *  \return pointer on A->dWork allocated space of with the right size
 */
double* NM_dWork(NumericsMatrix* A, int size);

/** Check if a matrix is destructible.
 *
 *  \param[in] A the NumericsMatrix
 *  \return true if the matrix is destructible */
bool NM_destructible(const NumericsMatrix* A);

/** Preservation of a matrix before in-place transformations such as
 *  factorizations.
 *
 *  The factorizations then work on a copy (A->destructible). For a dense matrix the copy is
 *  factorized in place: when another factorization is requested (LU after Cholesky, ...),
 *  or after an in-place inverse, the values of the copy are first restored from A (before
 *  2026-12-12 the new factorization was computed on the old factors, silently wrong).
 *
 *  \param[in] A the NumericsMatrix
 *  \return a pointer on the preserved Matrix;
 */
RawNumericsMatrix* NM_preserve(NumericsMatrix* A);

/** Set the matrix as destructible, clear the preserved data.
 *
 *  \param[in] A the NumericsMatrix
 *  \return a pointer on the Matrix;
 */
RawNumericsMatrix* NM_unpreserve(NumericsMatrix* A);

/** Check for a previous LU factorization.
 *
 *  \param[in] A the NumericsMatrix
 *  \return true if the matrix has been LU factorized.
 */
bool NM_LU_factorized(const NumericsMatrix* const A);

/** Check for a previous Cholesky factorization.
 *
 *  \param[in] A the NumericsMatrix
 *  \return true if the matrix has been Cholesky factorized.
 */
bool NM_Cholesky_factorized(const NumericsMatrix* const A);

/** Check for a previous LDLT factorization.
 *
 *  \param[in] A the NumericsMatrix
 *  \return true if the matrix has been Cholesky factorized.
 */
bool NM_LDLT_factorized(const NumericsMatrix* const A);

/** Set the factorization flag.
 *
 *  \param[in] A the NumericsMatrix,
 *  \param[in] flag a boolean.
 */
void NM_set_LU_factorized(NumericsMatrix* A, bool flag);
void NM_set_Cholesky_factorized(NumericsMatrix* A, bool flag);
void NM_set_LDLT_factorized(NumericsMatrix* A, bool flag);

/** Copy NumericsMatrix version.
 *
 *  \param[in] A a NumericsMatrix
 *  \param[in,out] B a NumericsMatrix
 *  \return error code
 */
int NM_version_copy(const NumericsMatrix* const A, NumericsMatrix* B);

/** Copy a NumericsMatrix (deep).
 *  A new NumericsMatrix is allocated and returned; the caller owns the
 *  returned matrix and must free it with NM_free.
 *
 *  \param[in] A a NumericsMatrix (unchanged)
 *  \return a pointer to a newly allocated NumericsMatrix, or NULL on error
 */
NumericsMatrix* NM_copy(const NumericsMatrix* A);

/** Copy a NumericsMatrix to a sparse one.
 *  A new NumericsMatrix with storage type NM_SPARSE is allocated and returned;
 *  the caller owns the returned matrix and must free it with NM_free.
 *
 *  \param[in] A a NumericsMatrix (unchanged)
 *  \param threshold if the original matrix is dense, a threshold can be applied
 *  on the absolute value of the entries
 *  \return a pointer to a newly allocated sparse NumericsMatrix, or NULL on error
 */
NumericsMatrix* NM_copy_to_sparse(const NumericsMatrix* A, double threshold);

/**
   PrintInFile  of the matrix content

   \param M the matrix to be printed
   \param filename the corresponding name of the file
*/
int NM_write_in_filename(const NumericsMatrix* const M, const char* filename);

/**
   Read in file  of the matrix content

   \param M the matrix to be read
   \param filename the corresponding name of the file
*/
int NM_read_in_filename(NumericsMatrix* const M, const char* filename);

/**
   PrintInFile  of the matrix content

   \param M the matrix to be printed
   \param file filename the corresponding file
*/

int NM_write_in_file(const NumericsMatrix* const M, FILE* file);

/**
   Read in file  of the matrix content without performing memory allocation

   \param M the matrix to be read
   \param file the corresponding  file
*/
int NM_read_in_file(NumericsMatrix* const M, FILE* file);

/**
   Create from file a NumericsMatrix with  memory allocation

   \param file the corresponding  file
   \return 0 if the matrix
*/
RawNumericsMatrix* NM_new_from_file(FILE* file);
RawNumericsMatrix* NM_new_from_filename(const char* filename);

/**
   NM_write_in_file_scilab of the matrix content

   \param M the matrix to be printed
   \param file the corresponding file
*/
int NM_write_in_file_scilab(const NumericsMatrix* const M, FILE* file);

/**
      NM_write_in_file_python of the matrix content

      \param M the matrix to be printed
      \param file the corresponding file
 */
void NM_write_in_file_python(const NumericsMatrix* const M, FILE* file);

/**
   Read in file for scilab  of the matrix content

   \param M the matrix to be read
   \param file the corresponding  file
*/
int NM_read_in_file_scilab(NumericsMatrix* const M, FILE* file);

/**
   Screen display of the matrix content stored as a double * array in Fortran style

   \param m the matrix to be displayed
   \param nRow the number of rows
   \param nCol the number of columns
   \param lDim the leading dimension of M
*/
int NM_dense_display_matlab(double* m, int nRow, int nCol, int lDim);

/**
   Screen display of the matrix content stored as a double * array in Fortran style

   \param m the matrix to be displayed
   \param nRow the number of rows
   \param nCol the number of columns
   \param lDim the leading dimension of M
 */
void NM_dense_display(double* m, int nRow, int nCol, int lDim);

/**
   Screen display of the vector content stored as a double * array

   \param m the vector to be displayed
   \param nRow the number of rows
 */
void NM_vector_display(double* m, int nRow);

/**
   Screen display of the matrix content

   \param M the matrix to be displayed
 */
void NM_display(const NumericsMatrix* const M);

/**
   Screen display of the matrix storage

   \param M the matrix to be displayed
 */
void NM_display_storageType(const NumericsMatrix* const M);

/**
   Screen display raw by raw of the matrix content

   \param m the matrix to be displayed
*/
int NM_display_row_by_row(const NumericsMatrix* const m);

/**************************************************/
/** matrix I/O                *********************/
/**************************************************/

/** Creation, if needed, of sparse matrix storage.
 *
 *  \param[in,out] A a NumericsMatrix
 *  \return a pointer on the sparse matrix storage
 */
NumericsSparseMatrix* numericsSparseMatrix(NumericsMatrix* A);

/** Creation, if needed, of triplet storage from sparse block storage.
 *
 *  \param[in,out] A a NumericsMatrix initialized with sparsed block storage.
 *  \return the triplet sparse Matrix created in A.
 */
CSparseMatrix* NM_triplet(NumericsMatrix* A);

/** Creation, if needed, of half triplet storage from sparse block storage.
 *
 *  \param[in,out] A a NumericsMatrix initialized with sparsed block storage.
 *  \return the triplet sparse Matrix created in A.
 */
CSparseMatrix* NM_half_triplet(NumericsMatrix* A);

/** Creation, if needed, of compress column storage of a NumericsMatrix.
 *
 *  \param[in,out] A a NumericsMatrix with sparse block storage initialized
 *  \return the compressed column CSparseMatrix created in A.
 */
CSparseMatrix* NM_csc(NumericsMatrix* A);

/** Creation, if needed, of the transposed compress column storage
 *  from compress column storage.
 *
 *  \param[in,out] A a NumericsMatrix with sparse block storage.
 *  \return the transposed compressed column matrix created in A.
 */
CSparseMatrix* NM_csc_trans(NumericsMatrix* A);

/** Creation, if needed, of compress row storage of a NumericsMatrix
 *  \warning This rely on the MKL
 *
 *  \param[in,out] A a NumericsMatrix with sparse block storage initialized
 *  \return the compressed row CSparseMatrix created in A.
 */
CSparseMatrix* NM_csr(NumericsMatrix* A);

/** Allocate a csc matrix in A
 *
 *  \param A the matrix
 *  \param nzmax number of non-zero elements
 */
void NM_csc_alloc(NumericsMatrix* A, CS_INT nzmax);

/** Allocate a csc matrix in A and set the vector of
 *  column pointers to 0 such that the matrix is empty.
 *
 *  \param A the matrix
 *  \param nzmax number of non-zero elements
 */
void NM_csc_empty_alloc(NumericsMatrix* A, CS_INT nzmax);

/** Allocate a triplet matrix in A
 *
 *  \param A the matrix
 *  \param nzmax maximum number of non-zero elements
 */
void NM_triplet_alloc(NumericsMatrix* A, CS_INT nzmax);

/** insert an non zero entry into a NumericsMatrix.
 *  for storageType = NM_SPARSE, a conversion to triplet is done for performing the entry in
 * the matrix. This method is expensive in terms of memory management. For a lot of entries,
 * use preferably a triplet matrix.
 *
 *  \param M the NumericsMatrix
 *  \param i row index
 *  \param j column index
 *  \param val the value to be inserted.
 *  \param threshold a threshold to filter the small value in magnitude (useful for dense to
 * sparse conversion)
 */
int NM_zentry(NumericsMatrix* M, int i, int j, double val, double threshold);

/** insert an entry into a NumericsMatrix.
 *  for storageType = NM_SPARSE, a conversion to triplet is done for performing the entry in
 * the matrix. This method is expensive in terms of memory management. For a lot of entries,
 * use preferably a triplet matrix.
 *
 *  \param M the NumericsMatrix
 *  \param i row index
 *  \param j column index
 *  \param val the value to be inserted.
 */
int NM_entry(NumericsMatrix* M, int i, int j, double val);

/** get the value of a NumericsMatrix.
 *
 *  \param M the NumericsMatrix
 *  \param i row index
 *  \param j column index
 *  \return  the value to be inserted.
 */
double NM_get_value(const NumericsMatrix* const M, int i, int j);

/** compare to NumericsMatrix up to machine accuracy (DBL_EPSILON)
 *
 *  \param A the NumericsMatrix
 *  \param B the NumericsMatrix
 */
bool NM_equal(NumericsMatrix* A, NumericsMatrix* B);

/** compare to NumericsMatrix up to a given tolerance
 *
 *  \param A the NumericsMatrix
 *  \param B the NumericsMatrix
 *  \param tol the tolerance
 */
bool NM_compare(NumericsMatrix* A, NumericsMatrix* B, double tol);

/** return the number of non-zero element. For a dense matrix, it is the
 *  product of the dimensions (e.g. an upper bound). For a sparse matrix, it is the true number
 *
 *  \param M the matrix
 *  \return the number (or an upper bound) of non-zero elements in the matrix
 */
size_t NM_nnz(const NumericsMatrix* M);

/** get the (square) diagonal block of a NumericsMatrix. No allocation is done.
 *
 *  \param[in] M a NumericsMatrix
 *  \param[in] block_row_nb the number of the block Row. Useful only in sparse case
 *  \param[in] start_row the starting row. Useful only in dense case.
 *  \param[in] size of the diag block. Only useful in dense case.
 *  \param[out] Block the target. In the dense and sparse case (*Block) must be allocated by
 * caller. In case of SBM case **Bout contains the resulting block (from the SBM).
 */
int NM_extract_diag_block(NumericsMatrix* M, int block_row_nb, int start_row, int size,
                          double** Block);
SparseBlockStructuredMatrix* NM_extract_diagonal_blocks(NumericsMatrix* M, int block_size);
NumericsMatrix* NM_remove_diagonal_blocks(NumericsMatrix* M, int block_size);
/** get a 3x3 diagonal block of a NumericsMatrix. No allocation is done.
 *
 *  \param[in] M a NumericsMatrix
 *  \param[in] block_row_nb the number of the block row
 *  \param[out] Block the target. In the dense and sparse case (*Block) must be allocated by
 * caller. In case of SBM case **Bout contains the resulting block (from the SBM).
 */

int NM_extract_diag_block3(NumericsMatrix* M, int block_row_nb, double** Block);

/** get a 2x2 diagonal block of a NumericsMatrix. No allocation is done.
 *
 *  \param[in] M a NumericsMatrix
 *  \param[in] block_row_nb the number of the block row
 *  \param[out] Block the target. In the dense and sparse case (*Block) must be allocated by
 * caller. In case of SBM case **Bout contains the resulting block (from the SBM).
 */

int NM_extract_diag_block2(NumericsMatrix* M, int block_row_nb, double** Block);

/** get a 5x5 diagonal block of a NumericsMatrix. No allocation is done.
 *
 *  \param[in] M a NumericsMatrix
 *  \param[in] block_row_nb the number of the block row
 *  \param[out] Block the target. In the dense and sparse case (*Block) must be allocated by
 * caller. In case of SBM case **Bout contains the resulting block (from the SBM).
 */
int NM_extract_diag_block5(NumericsMatrix* M, int block_row_nb, double** Block);

/** get a 3x3 diagonal block of a NumericsMatrix. No allocation is done.
 *
 *  \param[in] M a NumericsMatrix
 *  \param[in] block_row_nb the number of the block row
 *  \param[out] Block the target.
 * In all cases (dense, sbm, and sparse) (*Block) must be allocated by caller.
 * A copy is always performed
 */
int NM_copy_diag_block3(NumericsMatrix* M, int block_row_nb, double** Block);

void NM_dense_to_sparse(NumericsMatrix* A, NumericsMatrix* B, double threshold);

/**
   Copy a NumericsMatrix into another with dense storage.

   \param A source matrix (any kind of storage)
   \param B targeted matrix, must be dense with the same dimension as A
*/
int NM_to_dense(NumericsMatrix* A, NumericsMatrix* B);

/** Add a constant term to the diagonal elements, when the block of the SBM
 *  are 3x3
 *
 *  \param M the matrix
 *  \param alpha the term to add
 */
int NM_add_to_diag3(NumericsMatrix* M, double alpha);

/** Add a constant term to the diagonal elements, when the block of the SBM
 *  are 5x5
 *
 *  \param M the matrix
 *  \param alpha the term to add
 */
int NM_add_to_diag5(NumericsMatrix* M, double alpha);

/** Add two matrices with coefficients C = alpha*A + beta*B
 *
 *  \param alpha the first coefficient
 *  \param A the first  matrix
 *  \param beta the second coefficient
 *  \param B the second  matrix
 *  \return C a new NumericsMatrix
 */
RawNumericsMatrix* NM_add(double alpha, NumericsMatrix* A, double beta, NumericsMatrix* B);

/** Multiply a matrix with a double alpha*A (in place)
 *
 *  \param alpha the  coefficient
 *  \param A the   matrix
 */
int NM_scal(double alpha, NumericsMatrix* A);

/** update the size of the matrix based on the matrix data
 *
 *  \param[in,out] A the matrix which size is updated*/
void NM_update_size(NumericsMatrix* A);

/**
    Matrix - vector product y = A*x + y

    \param[in] sizeX dim of the vector x
    \param[in] sizeY dim of the vector y
    \param[in] A the matrix to be multiplied
    \param[in] x the vector to be multiplied
    \param[in,out] y the resulting vector
*/
int NM_prod_mv_3x3(int sizeX, int sizeY, NumericsMatrix* A, double* const x, double* y);

/** Matrix vector multiplication : y = alpha A x + beta y
 *
 *  \param[in] alpha scalar
 *  \param[in] A a NumericsMatrix
 *  \param[in] x pointer on a dense vector of size A->size1
 *  \param[in] beta scalar
 *  \param[in,out] y pointer on a dense vector of size A->size1
 */
void NM_gemv(const double alpha, NumericsMatrix* A, const double* x, const double beta,
             double* y);

/** Transposed matrix multiplication : y += alpha transpose(A) x + y
 *
 *  \param[in] alpha scalar
 *  \param[in] A a NumericsMatrix
 *  \param[in] x pointer on a dense vector of size A->size1
 *  \param[in] beta scalar
 *  \param[in,out] y pointer on a dense vector of size A->size1
 */
void NM_tgemv(const double alpha, NumericsMatrix* A, const double* x, const double beta,
              double* y);

// matrix and vector display

/**
    Row of a Matrix - vector product y = rowA*x or y += rowA*x, rowA being a submatrix of A
   (sizeY rows and sizeX columns)

    \param[in] sizeX dim of the vector x
    \param[in] sizeY dim of the vector y
    \param[in] currentRowNumber position of the first row of rowA in A (warning: real row if A
   is a double*, block-row if A is a SparseBlockStructuredMatrix) \param[in] A the matrix to be
   multiplied \param[in] x the vector to be multiplied \param[in,out] y the resulting vector
    \param[in] init = 0 for y += Ax, =1 for y = Ax
*/
int NM_row_prod(int sizeX, int sizeY, int currentRowNumber, NumericsMatrix* A,
                const double* const x, double* y, int init);

/**
    Row of a Matrix - vector product y = rowA*x or y += rowA*x, rowA being a submatrix of A
   (sizeY rows and sizeX columns)

    \param[in] sizeX dim of the vector x
    \param[in] sizeY dim of the vector y
    \param[in] block_start block number (only used for SBM)
    \param[in] row_start position of the first row of A (unused if A is SBM)
    \param[in] A the matrix to be multiplied
    \param[in] x the vector to be multiplied
    \param[in,out] y the resulting vector
    \param[in] xsave storage for saving the part of x set to 0
    \param[in] init if True y = Ax, else y += Ax
*/
int NM_row_prod_no_diag(int sizeX, int sizeY, int block_start, int row_start,
                        NumericsMatrix* A, double* x, double* y, double* xsave, bool init);

/**
    Row of a Matrix - vector product y = rowA*x or y += rowA*x, rowA being a submatrix of A (3
   rows and sizeX columns)

    \param[in] sizeX dim of the vector x
    \param[in] block_start block number (only used for SBM)
    \param[in] row_start position of the first row of A (unused if A is SBM)
    \param[in] A the matrix to be multiplied
    \param[in] x the vector to be multiplied
    \param[in,out] y the resulting vector
    \param[in] init if True y = Ax, else y += Ax
*/
int NM_row_prod_no_diag3(int sizeX, int block_start, int row_start, NumericsMatrix* A,
                         double* x, double* y, bool init);

/** Row of a Matrix - vector product y = rowA*x or y += rowA*x, rowA being a submatrix of A (2
   rows and sizeX columns) \param[in] sizeX dim of the vector x \param[in] block_start block
   number (only used for SBM) \param[in] row_start position of the first row of A (unused if A
   is SBM) \param[in] A the matrix to be multiplied \param[in] x the vector to be multiplied
    \param[in,out] y the resulting vector
    \param[in] init if True y = Ax, else y += Ax
*/
int NM_row_prod_no_diag2(int sizeX, int block_start, int row_start, NumericsMatrix* A,
                         double* x, double* y, bool init);

int NM_row_prod_no_diag1x1(int sizeX, int block_start, int row_start, NumericsMatrix* A,
                           double* x, double* y, bool init);

/** \brief Submatrix vector product
 *
 *  Submatrix vector product: y = blockA * x or y += blockA * x, blockA being a submatrix of A.
 *
 *  Only used in `lcp_pgs_parallel`.
 *
 *  \param[in] start_i row where the block starts
 *  \param[in] start_j column where the block starts
 *  \param[in] size_i number of rows in the block
 *  \param[in] size_j number of columns in the block
 *  \param[in] A the matrix to be multiplied
 *  \param[in] x the vector to be multiplied
 *  \param[in,out] y the resulting vector
 *  \param[in] init = 0 for y += Ax, =1 for y = Ax
 *
 *  \warning Does not support NM_SPARSE_BLOCK format
 */
int NM_block_prod(int start_i, int start_j, int size_i, int size_j, NumericsMatrix* A,
                  const double* x, double* y, int init);

/** \brief Submatrix vector product, for diagonal blocks, one row only
 *
 *  Dot product between a row of a diagonal block of a matrix and a vector, but it ignores the
 * diagonal term, and does only one row. The result is divided in two parts: the sum before the
 * diagonal, stored in `left`, and the sum after the diagonal, in `right`.
 *
 *  Writes in `left[local_row]` and in `right[local_row]`
 *
 *  Only used in `lcp_pgs_parallel`.
 *
 *  \param[in] local_row row position inside the block
 *  \param[in] start_i row where the block starts
 *  \param[in] size_i number of rows in block
 *  \param[in] A the matrix to be multiplied
 *  \param[in] x the vector to be multiplied
 *  \param[in, out] left where the left part of the sum (before the diagonal) will be stored
 *  \param[in, out] right where the right part of the sum (after the diagonal) will be stored
 *  \param[in] init = 0 for y += Ax, =1 for y = Ax
 *
 *  \warning Does not support NM_SPARSE_BLOCK format
 */
int NM_block_prod_no_diag_one_row(int local_row, int start_i, int size_i, NumericsMatrix* A,
                                  const double* x, double* left, double* right, int init);

/** \brief Row of matrix times vector, for lcp_pgs_graph_* solvers
 *
 *  Computes row of A times x in two parts: indices part of colors already computed go to
 * `left`, other indices go to `right`
 *
 *  The array `permutation` has the information about which contacts have been computed
 * already.
 *
 *  \param[in] sizeX dim of the vector x
 *  \param[in] block  UNUSED (will be needed when support NM_SPARSE_BLOCK)
 *  \param[in] row row number
 *  \param[in] size_left number of contacts already updated. Index up to which we put the
 * contacts in `left`
 *  \param[in] col_start_right index of `permutation` from which we put the contacts in `right`
 *  \param[in] A the matrix
 *  \param[in] permutation permutation of contacts, used to know which have already been
 * computed
 *  \param[in] x vector x
 *  \param[in, out] left where the left part of the sum (before the diagonal) will be stored
 *  \param[in, out] right where the right part of the sum (after the diagonal) will be stored
 *  \param[in] init = 0 for y += Ax, =1 for y = Ax
 *
 *  \warning Does not support NM_SPARSE_BLOCK format
 */
int NM_row_prod_graph(int sizeX, int block, int row, int size_left, int col_start_right,
                      NumericsMatrix* A, size_t* permutation, const double* x, double* left,
                      double* right, bool init);

/**
 * Same as NM_row_prod_no_diag2 but usable in parallel (does not modify x)
 */
int NM_row_prod_no_diag2_parallel(int sizeX, int block_start, int row_start, NumericsMatrix* A,
                                  double* x, double* y, bool init);

/**
 * Same as NM_row_prod_no_diag3 but usable in parallel (does not modify x)
 */
int NM_row_prod_no_diag3_parallel(int sizeX, int block_start, int row_start, NumericsMatrix* A,
                                  double* x, double* y, bool init);

/** \brief Get the inverse of each diagonal element of a matrix
 *
 *  \param[in] n number of lines (= number of columns)
 *  \param[in] info info
 *  \param[in] A the matrix
 *  \param[in, out] diag array to store the diagonal
 *
 *  \warning Does not support NM_SPARSE_BLOCK format
 */
void NM_get_invdiag(int n, int* info, NumericsMatrix* M, double* diag);

/** Matrix matrix multiplication : C = A B
 *
 *  \param[in] A a NumericsMatrix
 *  \param[in] B a NumericsMatrix
 *  \param[in,out] C a NumericsMatrix
 */
RawNumericsMatrix* NM_multiply(NumericsMatrix* A, NumericsMatrix* B);

/** Matrix matrix multiplication : C = alpha A B + beta C
 *
 *  \param[in] alpha scalar
 *  \param[in] A a NumericsMatrix
 *  \param[in] B a NumericsMatrix
 *  \param[in] beta scalar
 *  \param[in,out] C a NumericsMatrix
 */
int NM_gemm(const double alpha, NumericsMatrix* A, NumericsMatrix* B, const double beta,
            NumericsMatrix* C);

/**
   LU factorization of the matrix. If the matrix has already been
   factorized (i.e if NM_LU_factorized(A) return true), nothing is
   done. To force a new factorization one has to set factorization
   flag to false : NM_set_LU_factorized(A, false) before the call to
   NM_LU_factorize.
   If the matrix is preserved, that means that a call to
   NM_preserve(A) has been done before the call to NM_LU_factorize,
   it is not destroyed, but the factorized part remains accessible for
   subsequent calls to NM_LU_solve.
   If the matrix is not preserved, then it is replaced by the
   factorized part.

   \param[in] A the NumericsMatrix
   \return an int, 0 means the matrix has been factorized.
*/
int NM_LU_factorize(NumericsMatrix* A);

/**
   LU factorization of a sparse matrix (NM_SPARSE, compressed-column form) whose values have
   changed since its last factorization but not its pattern (same CSC column pointers and row
   indices, explicit zeros included): reuses what the linear solver kept of it.
   - CSparse: the symbolic analysis (fill-reducing ordering); the numeric factorization and
     its partial pivoting are redone;
   - KLU: the symbolic analysis and the pivot sequence (klu_refactor), with a new numeric
     factorization if the old pivots are unstable for the new values (pivot growth,
     condition estimate);
   - UMFPACK: the symbolic analysis (symbolic object).
   Without a previous factorization, for the other solvers and storages, or if the
   refactorization fails: NM_LU_factorize (full factorization). The flag of NM_LU_factorized
   is set on success, so that NM_LU_solve uses the new factors.

   \param[in] A the NumericsMatrix
   \return 0 on success
*/
int NM_LU_refactorize(NumericsMatrix* A);

/**
   NM_LU_refactorize without the pivot growth test of KLU (an O(nnz) pass, about 10 % of a
   refactorization); the condition estimate is still checked. With a growth just below its
   threshold, KLU chooses new pivots, which may fill L and U much more than the old ones,
   for all the following refactorizations (gfc3d IPM_SNM on a PrimitiveSoup problem: 7 times
   the fill, each refactorization 35 times longer) although the old pivots give an accurate
   solution after iterative refinement. For callers that check the residual of their solves
   and factorize again (NM_LU_factorize) when it is too large. Same as NM_LU_refactorize
   with the other solvers.

   \param[in] A the NumericsMatrix
   \return 0 on success
*/
int NM_LU_refactorize_unchecked(NumericsMatrix* A);

/**
   LDL^T factorization of a symmetric sparse matrix (NM_SPARSE, compressed-column form) whose
   values have changed since its last factorization but not its pattern (same CSC column
   pointers and row indices, explicit zeros included). With the LDL package (LDLT_solver
   NSM_CSPARSE) the symbolic analysis kept with the factors is reused (AMD ordering,
   elimination tree, pattern of L: CSparseMatrix_ldlt_refactorization) and only the numeric
   factorization is redone; the factors are those of a new NM_LDLT_factorize. A zero pivot
   makes it fail (return 1, factors freed) without a new factorization, which would use the
   same ordering. Without a
   previous factorization, for the other solvers and storages: NM_LDLT_factorize (the kept
   factors are freed first). The flag of NM_LDLT_factorized is set on success, so that
   NM_LDLT_solve uses the new factors.

   \param[in] A the NumericsMatrix
   \return 0 on success
*/
int NM_LDLT_refactorize(NumericsMatrix* A);
int NM_Cholesky_factorize(NumericsMatrix* A);
/** LDL^T factorization of A (dense: DSYTRF; sparse: LDLT_solver of its linear solver
    parameters). With the LDL package (NSM_CSPARSE), a zero pivot makes it fail and the
    incomplete factors are freed.
    \return 0 on success */
int NM_LDLT_factorize(NumericsMatrix* A);

/** Solve linear system with multiple right hand size. A call to
 *  NM_LU_factorize is done at the beginning.

 *  \param[in] A the NumericsMatrix. A is not destroyed if it has
 *  been preserved by a call to NM_preserve(A).

 *  \param[in,out] b the right hand size which is a pointer on a
 *  matrix of double. It is replaced by the solutions

 *  \param[in] nrhs the number of right hand side.
 *  \return 0 if the solve succeeded.
 */
int NM_LU_solve(NumericsMatrix* A, double* b, size_t nrhs);
int NM_LU_solve_matrix_rhs(NumericsMatrix* Ao, NumericsMatrix* B);
int NM_LU_refine(NumericsMatrix* A, double* x, double tol, int max_iter, double* residu);

/** Solve A x = b with the LU factors of an approximation P of A, by iterative refinement:
 *  \f$ x_0 = P^{-1} b, \; x_{k+1} = x_k + P^{-1}(b - A x_k) \f$.
 *  P is factorized once (NM_LU_solve) and its factors are reused for the corrections. The
 *  refinement stops at round-off (\f$ \|b - A x\| \le 10\,\epsilon \|b\| \f$), when a
 *  correction no longer halves the residual, or after max_iter corrections.
 *  Use: P = A plus a small regularization that lets the sparse LU keep its fill-reducing
 *  order (zero diagonals of a Newton matrix, see
 * docs/devel/GLOBAL_FRICTION_CONTACT.md#nsn-fem-profile §10).
 *
 *  \param[in,out] P the approximation of A (factorized; preserve it with NM_preserve to keep
 *  its values)
 *  \param[in] A the matrix of the system (only products A x)
 *  \param[in,out] b the right-hand side, replaced by the solution
 *  \param[in] max_iter maximum number of corrections
 *  \param[out] relative_residual \f$ \|b - A x\| / \|b\| \f$ of the last residual computed
 *  \param[out] iterations number of solves with P
 *  \return 0 if the solves with P succeeded (the info of NM_LU_solve otherwise)
 */
int NM_LU_solve_refined(NumericsMatrix* P, NumericsMatrix* A, double* b, int max_iter,
                        double* relative_residual, int* iterations);
int NM_Cholesky_solve(NumericsMatrix* A, double* b, size_t nrhs);
int NM_Cholesky_solve_matrix_rhs(NumericsMatrix* Ao, NumericsMatrix* B);
int NM_LDLT_solve(NumericsMatrix* A, double* b, size_t nrhs);
int NM_LDLT_refine(NumericsMatrix* Ao, double* x, double* b, size_t nrhs, double tol,
                   int maxitref, int job);

int NM_gesv_expert(NumericsMatrix* A, double* b, unsigned keep);
int NM_posv_expert(NumericsMatrix* A, double* b, unsigned keep);

int NM_gesv_expert_multiple_rhs(NumericsMatrix* A, double* b, size_t n_rhs, unsigned keep);

int NM_Linear_solver_finalize(NumericsMatrix* Ao);

/** Computation of the inverse of a NumericsMatrix A usinf NM_gesv_expert
 *
 *  \param[in,out] A a NumericsMatrix.
 *  \return the matrix inverse.
 */
NumericsMatrix* NM_LU_inv(NumericsMatrix* A);

int NM_inverse_diagonal_block_matrix_in_place(NumericsMatrix* A);

/**  Computation of the inverse of a NumericsMatrix A composed of diagonal blocks
 * for each block a dense inverse is performed and then inserted into the
 * global inverse
 * \param[in] A a NumericsMatrix.
 * \param[in] block_number the number of blocks
 * \param[in] blocksize the sizes of diagonal blocks
 * \return the matrix inverse.
 */
NumericsMatrix* NM_inverse_diagonal_block_matrix(NumericsMatrix* A, int block_number,
                                                 const size_t* blocksizes);

// /** Direct computation of the solution of a real system of linear
//  *  equations: A x = b.
//  *
//  *  \param[in,out] A a NumericsMatrix. On a dense factorisation
//  *  A.iWork is initialized.
//  *  \param[in,out] b pointer on a dense vector of size A->size1
//  *  \param preserve preserve the original matrix data. Only useful in the
//  *  dense case, where the LU factorization is done in-place.
//  *  \return 0 if successful, else the error is specific to the backend solver
//  *  used
//  */
// static inline int NM_gesv(NumericsMatrix* A, double* b, bool preserve) {
//   return NM_gesv_expert(A, b, preserve ? NM_PRESERVE : NM_NONE);
// }

/** Computation of the inverse of a NumericsMatrix A usinf NM_gesv_expert
 *
 *  \param[in,out] A a NumericsMatrix.
 *  \return the matrix inverse.
 */
NumericsMatrix* NM_gesv_inv(NumericsMatrix* A);

/** Set the linear solver
 *
 *  \param A the matrix
 *  \param solver_id id of the solver
 */
void NM_setSparseSolver(NumericsMatrix* A, NSM_linear_solver solver_id);

/** Compute the  1-norm of a sparse matrix = max (sum (abs (A))), largest column sum of a
 * matrix (the sparse format for now)
 *
 *  \param A the matrix
 *  \return the norm*/
double NM_norm_1(NumericsMatrix* const A);

/** Compute the  inf-norm of a sparse matrix = max (sum (abs (A^T))), largest row  sum of a
 * matrix (the sparse format for now)
 *
 *  \param A the matrix
 *  \return the norm*/
double NM_norm_inf(NumericsMatrix* const A);

int NM_is_symmetric(NumericsMatrix* A);
double NM_symmetry_discrepancy(NumericsMatrix* A);

/** Compute the  maximum eigenvalue with the iterated power method
 *
 *  \param A the matrix
 *  \return the maximum eigenvalue*/
double NM_iterated_power_method(NumericsMatrix* A, double tol, int itermax);

/** Compute the maximum values by columns
 *
 *  \param A the matrix
 *  \param max the vector of max that must be preallocated
 *  \return info
 */
int NM_max_by_columns(NumericsMatrix* A, double* max);

/** Compute the maximum values by rows
 *
 *  \param A the matrix
 *  \param max the vector of max that must be preallocated
 *  \return info
 */
int NM_max_by_rows(NumericsMatrix* A, double* max);

/** Compute the maximum absolute values by columns
 *
 *  \param A the matrix
 *  \param max the vector of max that must be preallocated
 *  \return info
 */
int NM_max_abs_by_columns(NumericsMatrix* A, double* max);

/** Compute the maximum absolute values by rows
 *
 *  \param A the matrix
 *  \param max the vector of max that must be preallocated
 *  \return info
 */
int NM_max_abs_by_rows(NumericsMatrix* A, double* max);

/** Compute the balancing matrices for a given matrix by iteration
 *
 *  \param A the matrix
 *  \param tol tolerance on the balanced matrix
 *  \param itermax max number of iterations
 *  \param alloated structure for the balancing matrices and the balanced matrix
 *  \return 0 if succeed.
 */
int NM_compute_balancing_matrices(NumericsMatrix* A, double tol, int itermax,
                                  BalancingMatrices* B);

/** Create a Balancing Matrices structure
 *
 *  \param A the matrix  to be balanced
 */
BalancingMatrices* NM_BalancingMatrices_new(NumericsMatrix* A);

/** free a Balancing Matrices structure
 */
BalancingMatrices* NM_BalancingMatrices_free(BalancingMatrices* A);

/** Set to zero the version for type 'id' of a given matrix
 *
 *  \param M the NumericsMatrix,
 *  \param id the NM_types storage
 */
int NM_reset_version(NumericsMatrix* M, NM_types id);

/** Reset versions of all storages.
 *
 *  \param M the NumericsMatrix
 */
void NM_reset_versions(NumericsMatrix* M);

/* Sync storageType from version.
 * \param M the NumericsMatrix
 */
int NM_version_sync(NumericsMatrix* M);

/* Check if an entry in the matrix is NaN .
 *\param M the NumericsMatrix
 *\return int = 1 if a NaN is found, 0 otherwise
 */
int NM_isnan(NumericsMatrix* M);

#ifdef WITH_OPENSSL
/** Compute sha1 hash of matrix values. Matrices of differents size and same
 *  values have the same hash.
 *
 *  \param[in] A the matrix
 *  \param[in,out] digest an allocated space of size SHA_DIGEST_LENGTH
 */
void NM_compute_values_sha1(NumericsMatrix* A, unsigned char* digest);

/** Get stored sha1 hash of a matrix.
 *
 *  \param[in] A the matrix
 *  \return a pointer on the current raw sha1 hash
 */
unsigned char* NM_values_sha1(NumericsMatrix* A);

/** Set sha1 hash of a matrix. Matrices of differents size and same
 *  values have the same hash.
 *
 *  \param[in] A the matrix
 */
void NM_set_values_sha1(NumericsMatrix* A);

/** Clear sha1 hash of a matrix.
 *
 *  \param[in] A the matrix
 */
void NM_clear_values_sha1(NumericsMatrix* A);

/** Check if matrix has beend modified after a previous NM_set_values_sha1.
 *
 *  \param[in] A the NumericsMatrix
 *  \return true if the matrix is the same
 */
bool NM_check_values_sha1(NumericsMatrix* A);

/** Compare two matrices with sha1. NM_set_values_sha1 must be called
 *  on the two matrices before.
 *
 *  \param[in] A a NumericsMatrix
 *  \param[in] B a NumericsMatrix
 *  \return true if the matrices have the same values
 */
bool NM_equal_values_sha1(NumericsMatrix* A, NumericsMatrix* B);
#endif
/** Delete absolute values less than tol.
 *
 *  \param[in] A a NumericsMatrix
 *  \param[in] tol a tolerance that defines zero
 *  \param[in,out] C a NumericsMatrix having the same size
 */
RawNumericsMatrix* NM_clear_zero(NumericsMatrix* A, const double tol);

struct Triplet {
  int row_index;
  int col_index;
  double value;
};

int compareTriplets(const void* a, const void* b);
void sortTriplets(struct Triplet* triplets, size_t num_triplets);
void NM_clear_cone_matrix_H(NumericsMatrix* H, int n_cones_to_clear, int* cones_to_clear);

struct HashSet {
  int capacity;
  int* allElements;
};

struct HashSet* createHashSet(int capacity);
void addToHashSet(struct HashSet* set, int element, int index);  // Constructor
bool isInHashSet(struct HashSet* set, int element);
void freeHashSet(struct HashSet* set);  // Destructor

/* This function is to extract some rows and columns of a matrix. The new one has a reduced
 * size. For example:
 *
 *     [ 1 0 3 0 ]                             [ 1 3 ]
 * A = [ 0 9 0 0 ]  => Ac = A(:, column 0 2) = [ 0 0 ]
 *     [ 0 0 0 4 ]                             [ 0 0 ]
 * An allocation is done. All matrices are stored as sparse.
 */
NumericsMatrix* NM_extract(NumericsMatrix* A, int n_rows, int* target_rows, int n_cols,
                           int* target_cols);

struct Graph* NM_create_adjacency_graph(NumericsMatrix* A);

struct connectedcomponent_node* NM_compute_connectedcomponents(NumericsMatrix* A);

int NM_is_diagonal_block_matrix(NumericsMatrix* A, size_t* block_number, size_t** blocksizes);

/** Finest partition of a sparse matrix into contiguous diagonal blocks of bounded size.
 *
 * One pass over the CSC form, O(nnz). Unlike NM_is_diagonal_block_matrix, a matrix that is
 * one connected component (a FEM stiffness or mass matrix) is not accepted as one block of
 * size n: the test fails as soon as a block exceeds max_block, so that a caller does not
 * invert it as a dense matrix.
 *
 * \param[in] A a NM_SPARSE matrix (any pattern); other storages return 0
 * \param[in] max_block largest accepted block size
 * \param[out] block_number number of blocks (set only on success)
 * \param[out] blocksizes sizes of the blocks, allocated (malloc) on success, to be freed by
 * the caller
 * \return 1 if A is block diagonal with contiguous blocks of size at most max_block, else 0
 */
int NM_is_small_diagonal_block_matrix(NumericsMatrix* A, size_t max_block,
                                      size_t* block_number, size_t** blocksizes);

/** Set the submatrix B into the matrix A on the position defined in
 *  (start_i, start_j) position. A sparse A is converted to (and kept in) triplet form; B is
 *  not modified (its entries are read in its origin storage).
 *
 *  \param[in,out] A a pointer to NumerixMatrix
 *  \param[in] B a pointer to NumericsMatrix
 *  \param[in] start_i a start row index
 *  \param[in] start_j a start column index
 */
int NM_insert(NumericsMatrix* A, const NumericsMatrix* const B, const int start_i,
              const int start_j);

//  Matrix - vector product

/** assert that a NumericsMatrix has the right structure given its type
 *
 *  \param type expected type
 *  \param M the matrix to check
 */
void NM_assert(NM_types type, NumericsMatrix* M);

/** Solve A x = b by the conjugate gradient with the Jacobi (diagonal) preconditioner, from
 *  x = 0, for a symmetric positive definite A (not checked: a nonpositive diagonal entry or
 *  curvature stops it with -1)
 *  \param A the matrix (any storage, square)
 *  \param b the right-hand side
 *  \param[out] x the solution
 *  \param tol stopping test |b - A x| <= tol |b|
 *  \param max_iter maximum number of iterations
 *  \param[out] iter number of iterations done (may be NULL)
 *  \return 0 if converged, 1 if not converged in max_iter iterations, -1 if A is not
 *  positive definite (diagonal or curvature) or on allocation failure
 */
int NM_pcg_jacobi(NumericsMatrix* A, const double* b, double* x, double tol, int max_iter,
                  int* iter);

/** Check the matrix (the sparse format for now)
 *
 *  \param A the matrix to check
 *  \return 0 if the matrix storage is fine, 1 if not*/
int NM_check(const NumericsMatrix* const A);

#if defined(__cplusplus)
}
#endif

#endif
