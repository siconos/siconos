// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef NumericsSparseMatrix_H
#define NumericsSparseMatrix_H

/*!\file NumericsSparseMatrix.h
 * Data structures and functions for sparse matrices
 *
 */

#include <stdio.h>  // for size_t, FILE

#include "CSparseMatrix.h"  // for CSparseMatrix, CS_INT
#include "NumericsDataVersion.h"
#include "NumericsFwd.h"  // for NumericsSparseMatrix, NSM_linear_solver_p...

/**\struct linalg_data_t NumericsSparseMatrix.h
 * generic data struct for linear algebra operations
 */
typedef struct linalg_data_t {
  int id;
  void (*free_fn)(struct linalg_data_t*);
} linalg_data_t;

typedef enum { SN_LINALG_UNKNOWN, SN_LINALG_MKL } linalg_data_id;

#if defined(__cplusplus)
extern "C" {
#endif

/** \enum NSM_linear_solver NumericsSparseMatrix.h
 * id for linear algebra solvers */
typedef enum {
  NSM_CSPARSE,
  NSM_MUMPS,
  NSM_UMFPACK,
  NSM_MKL_PARDISO,
  NSM_SUPERLU,
  NSM_SUPERLU_MT,
  NSM_HSL,
  NSM_KLU /**< KLU (SuiteSparse, when found); LU only (NM_LU_*, NM_gesv), the Cholesky /
             posv / LDLT functions use CSparse for it */
} NSM_linear_solver;

typedef void (*freeNSLSP)(void* p);

/** \enum NumericsSparseTypesNZ
 * value of nz for some matrix storage type */
typedef enum { NSM_CS_CSC = -1, NSM_CS_CSR = -2 } NumericsSparseTypesNZ;

/** \struct NSM_linear_solver_params NumericsSparseMatrix.h
 * solver-specific parameters*/
struct NSM_linear_solver_params {
  NumericsMatrix* parent_matrix;
  NSM_linear_solver solver;
  NSM_linear_solver LDLT_solver;

  void* linear_solver_data;   /**< solver-specific data (or workspace) */
  freeNSLSP solver_free_hook; /**< solver-specific hook to free linear_solver_data  */

  int* iWork;    /**< integer work vector array (internal) */
  int iWorkSize; /**< size of integer work vector array */
  double* dWork;
  int dWorkSize;

  linalg_data_t* linalg_data; /**< data for the linear algebra */
};

/**\enum NumericsSparseOrigin NumericsSparseMatrix.h
 * matrix storage types */
typedef enum {
  NSM_UNKNOWN,
  NSM_TRIPLET,
  NSM_CSC,
  NSM_CSR,
  NSM_HALF_TRIPLET
} NumericsSparseOrigin;

typedef NumericsSparseOrigin NSM_t;

/** \struct NumericsSparseMatrix NumericsSparseMatrix.h
 * Sparse matrix representation in Numerics. The supported format are:
 * triplet (aka coordinate, COO), CSC (via CSparse) and CSR if MKL is used */
struct NumericsSparseMatrix {
  CSparseMatrix* triplet;      /**< triplet format, aka coordinate */
  CSparseMatrix* half_triplet; /**< half triplet format for symmetric matrices */
  CSparseMatrix* csc;          /**< csc matrix */
  CSparseMatrix* trans_csc;    /**< transpose of a csc matrix (used by CSparse) */
  CSparseMatrix* csr;          /**< csr matrix, only supported with mkl */
  CS_INT* diag_indx;           /**< indices for the diagonal terms.
                                    Very useful for the proximal perturbation */
  NSM_t origin;                /**< original format of the matrix */
  NSM_linear_solver_params* linearSolverParams;
  /**< solver-specific parameters */

  NumericsDataVersion versions[5];
};

/** Initialize the fields of a NumericsSparseMatrix
 *
 *  \param A the sparse matrix
 */
void NSM_null(NumericsSparseMatrix* A);

/** New and empty NumericsSparseMatrix with correctly initialized fields.
 *
 *  \return a pointer on the allocated space.
 */
NumericsSparseMatrix* NSM_new(void);

NumericsSparseMatrix* NSM_triplet_eye(size_t size);

NumericsSparseMatrix* NSM_triplet_scalar(size_t size, double s);

/** @brief free allocated space for a NumericsSparseMatrix.
 *
 *  @param A a NumericsSparseMatrix
 */
void NSM_clear(NumericsSparseMatrix* A);

/** @brief Free allocated space for a NumericsSparseMatrix and free the object itself
 *
 *  @param A a NumericsSparseMatrix
 *  @return NULL on success
 */
NumericsSparseMatrix* NSM_free(NumericsSparseMatrix* A);

/** Copy NumericsSparseMatrix version.
 *
 *  \param A a NumericsSparseMatrix
 *  \param B a NumericsSparseMatrix
 *  \return error code
 */
int NSM_version_copy(const NumericsSparseMatrix* const A, NumericsSparseMatrix* B);

/** Copy a NumericsSparseMatrix.
 *
 *  \param A a NumericsSparseMatrix
 *  \param B a NumericsSparseMatrix
 */
void NSM_copy(NumericsSparseMatrix* A, NumericsSparseMatrix* B);

/** Free a workspace related to a LU factorization
 *
 *  \param p the structure to free
 */
void NSM_clear_p(void* p);

/** Get the data part of sparse matrix
 *
 *  \param A the sparse matrix
 *  \return a pointer to the data array
 */
double* NSM_data(NumericsSparseMatrix* A);

/** Get the LU factors for cs_lusol
 *
 *  \param p the structure holding the data for the solver
 */
static inline void* NSM_linear_solver_data(NSM_linear_solver_params* p) {
  return p->linear_solver_data;
}

/** Get the workspace for the sparse solver
 *
 *  \param p the structure holding the data for the solver
 *  \return the (double) workspace
 */
static inline double* NSM_workspace(NSM_linear_solver_params* p)

{
  return p->dWork;
}

/** get the number of non-zero (nnz) in a sparse matrix
 *
 *  \param A the matrix
 *  \return the number of non-zero elements in the matrix
 */
size_t NSM_nnz(const CSparseMatrix* const A);

/** return the set of indices corresponding to the diagonal elements of the
 *  matrix
 *  \warning should be better tested
 *
 *  \param M the matrix
 *  \return the list of indices for the diagonal elements
 */
CS_INT* NSM_diag_indices(NumericsMatrix* M);

/** Extract a block from a sparse matrix
 *
 *  \param M matrix
 *  \param blockM dense storage for the block
 *  \param pos_row starting row for the block
 *  \param pos_col starting column for the block
 *  \param block_row_size block width
 *  \param block_col_size block height
 */
void NSM_extract_block(NumericsMatrix* M, double* blockM, size_t pos_row, size_t pos_col,
                       size_t block_row_size, size_t block_col_size);
double** NSM_extract_diagonal_blocks(NumericsMatrix* M, size_t block_size);
CSparseMatrix* NSM_remove_diagonal_blocks(NumericsMatrix* M, size_t block_size);

/** Free allocated space for NSM_linear_solver_params.
 *
 *  \param p a NSM_linear_solver_params
 *  \return NULL on success
 */
NSM_linear_solver_params* NSM_linearSolverParams_free(NSM_linear_solver_params* p);

/** New and empty NSM_linear_solver_params.
 *
 *  \return a pointer on the allocated space.
 */
NSM_linear_solver_params* NSM_linearSolverParams_new(void);

/** Default sparse linear solver, given to the new sparse matrices
 *  (NSM_linearSolverParams_new; the solver of one matrix can still be set with
 *  NSM_linearSolverParams(A)->solver). Chosen, in this order, by
 *  NSM_set_default_linear_solver, by the environment variable SICONOS_SPARSE_LINEAR_SOLVER
 *  (read at the first call: csparse, klu, umfpack, superlu, superlu_mt, mumps, mkl_pardiso,
 *  case ignored), or at compile time: MUMPS, SuperLU, SuperLU_MT or MKL PARDISO if built,
 *  CSparse otherwise. The LU-only solvers (KLU, UMFPACK, SuperLU) use CSparse for the
 *  Cholesky / LDLT functions.
 *  \return the default solver
 */
NSM_linear_solver NSM_default_linear_solver(void);

/** set the default sparse linear solver of the new matrices (see NSM_default_linear_solver)
 *  \param solver the solver
 *  \return 0, or 1 if the solver is not available in this build (default unchanged)
 */
int NSM_set_default_linear_solver(NSM_linear_solver solver);

/** \param solver a solver id
 *  \return 1 if the solver is built in numerics (and can be a default), 0 otherwise
 */
int NSM_linear_solver_is_available(NSM_linear_solver solver);

/** \param solver a solver id
 *  \return its name (csparse, klu, umfpack, ...), as accepted by
 *  NSM_linear_solver_from_name
 */
const char* NSM_linear_solver_name(NSM_linear_solver solver);

/** solver id from its name (case ignored)
 *  \param name the name (csparse, klu, umfpack, superlu, superlu_mt, mumps, mkl_pardiso, hsl)
 *  \param[out] solver the solver id
 *  \return 0, or 1 if the name is unknown
 */
int NSM_linear_solver_from_name(const char* name, NSM_linear_solver* solver);

/** Get linear solver parameters with initialization if needed.
 *
 *  \param[in,out] A a NumericsMatrix.
 *  \return a pointer on parameters.
 */
NSM_linear_solver_params* NSM_linearSolverParams(NumericsMatrix* A);

/** Check and fix a matrix, if needed
 *
 *  \param A the matrix to check, modified if necessary to have ordered indices
 */
void NSM_fix_csc(CSparseMatrix* A);

void NSM_sort_csc(CSparseMatrix* A);

/** return the origin of a sparse part of a matrix
 *
 *  \param M the matrix
 *  \return -1 if the matrix has no sparse representation, the origin
 * otherwise*/
NSM_t NSM_origin(const NumericsSparseMatrix* M);

/** return the sparse matrix that has the original label
 *
 *  \param M the matrix
 *  \return the sparse matrix that is at the origin, or NULL if an error occur
 **/
CSparseMatrix* NSM_get_origin(const NumericsSparseMatrix* M);

void NSM_write_in_file(const NumericsSparseMatrix* m, FILE* file);

/** New and empty NumericsSparseMatrix with correctly initialized fields.
 *
 *  \return a pointer on the allocated space.
 */
NumericsSparseMatrix* NSM_new_from_file(FILE* file);

int NSM_to_dense(const NumericsSparseMatrix* const A, double* B);

/** Get current version of a type of csparse matrix.
 *
 *  \param M the NumericsSparseMatrix,
 *  \param type the type of sparse storage from NumericsSparseOrigin
 *  \return a comparable version. */
version_t NSM_version(const NumericsSparseMatrix* M, NSM_t type);

/** Get the maximum of versions of csparse matrices.
 *
 *  \param M the NumericsSparseMatrix,
 *  \return a comparable version. */
version_t NSM_max_version(const NumericsSparseMatrix* M);

/** Set the version of a NumericsSparseMatrix.
 *
 *  \param M the NumericsSparseMatrix,
 *  \param type the NumericsSparseOrigin of storage,
 *  \param value the new version.
 */
void NSM_set_version(NumericsSparseMatrix* M, NSM_t type, version_t value);

/** Reset all versions of a NumericsSparseMatrix.
 *
 *  \param M the NumericsSparseMatrix.
 */
void NSM_reset_versions(NumericsSparseMatrix* M);

/** Reset version of a sparse storage.
 *
 *  \param M the NumericsSparseMatrix,
 *  \param type the NumericsSparseOrigin of storage.
 */
void NSM_reset_version(NumericsSparseMatrix* M, NSM_t type);

/** Get the NumericsSparseOrigin with the latest version.
 *
 *  \param M the NumericsSparseMatrix
 *  \return the NumericsSparseOrigin.
 */
NSM_t NSM_latest_id(const NumericsSparseMatrix* M);

/** Get current version of a type of csparse matrix.
 *
 *  \param M the NumericsSparseMatrix,
 *  \param type the type of sparse storage from NumericsSparseOrigin
 *  \return a comparable version. */
version_t NSM_version(const NumericsSparseMatrix* M, NSM_t type);

/** Get most recent CSparseMatrix.
 *
 *  \param M the NumericsSparseMatrix
 *  \return a pointer on a CSparseMatrix.
 */
CSparseMatrix* NSM_latest(const NumericsSparseMatrix* M);

/** Increment the version of a NumericsSparseMatrix.
 *
 *  \param M the NumericsSparseMatrix,
 *  \param type the NumericsSparseOrigin of storage
 */
void NSM_inc_version(NumericsSparseMatrix* M, NSM_t type);

/** Sync matrix origin and version
 *  \param M the NumericsSparseMatrix
 */
void NSM_version_sync(NumericsSparseMatrix* M);

#if defined(__cplusplus)
}
#endif

#endif
