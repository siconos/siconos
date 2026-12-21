// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef NumericsMatrix_internal_H
#define NumericsMatrix_internal_H

/*!\file NumericsMatrix_internal.h
 * \brief non-public functions and data structures
 */

#include "NumericsMatrix.h"  // IWYU pragma: keep

#if defined(__cplusplus)
extern "C" {
#endif

/** Free the internalData of a NumericsMatrix
 * \param m the matrix */
void NM_internalData_free(NumericsMatrix* m);

#ifdef WITH_UMFPACK
#include <umfpack.h>

#ifdef CS_LONG
#define UMFPACKPREFIX(X) umfpack_dl##X
#else
#define UMFPACKPREFIX(X) umfpack_di##X
#endif

#define UMFPACK_FN(X) UMFPACKPREFIX(_##X)

/** \struct NM_UMFPACK_WS NumericsMatrix_internal.h
 * Structure for holding the data UMFPACK needs
 */
typedef struct {
  void* symbolic;                  /**< for the symbolic analysis */
  void* numeric;                   /**< for the numerical factorization */
  double control[UMFPACK_CONTROL]; /**< control parameters */
  double info[UMFPACK_INFO];       /**< information from UMFPACK */
  CS_INT* wi;                      /**< integer workspace, size n */
  double* wd; /**< double workspace, size: with iterative refinement: 5n, without: n */
  double* x;  /**< solution of the problem, size n */
} NM_UMFPACK_WS;

/** Get (and create if necessary) the working data for UMPFACK
 * \param A the matrix to be factorized
 */
NM_UMFPACK_WS* NM_UMFPACK_ws(NumericsMatrix* A);

/** Free the working data for UMFPACK
 * \param p a NSM_linear_solver_params object holding the data
 */
void NM_UMFPACK_free(void* p);

/** Display extra information about the solve
 * \param umfpack_ws the working space of UMFPACK
 */
void NM_UMFPACK_extra_display(NM_UMFPACK_WS* umfpack_ws);

/** Factorize a matrix
 * \param A the matrix to factorize
 * \return the workspace containing the factorized form and other infos
 */
NM_UMFPACK_WS* NM_UMFPACK_factorize(NumericsMatrix* A);

/** numeric factorization of A with the symbolic analysis kept in its UMFPACK workspace (the
 * pattern of A unchanged since NM_UMFPACK_factorize; new values)
 * \param A the matrix
 * \return 0 on success (1: no workspace or failure, the workspace is then freed)
 */
int NM_UMFPACK_refactorize(NumericsMatrix* A);

#endif

#ifdef SICONOS_HAS_KLU
#include <klu.h>

/** \struct NM_KLU_WS NumericsMatrix_internal.h
 * Factors of a sparse matrix computed by KLU (kept in the linear solver data)
 */
typedef struct {
#ifdef CS_LONG
  klu_l_common common;
  klu_l_symbolic* symbolic;
  klu_l_numeric* numeric;
#else
  klu_common common;
  klu_symbolic* symbolic;
  klu_numeric* numeric;
#endif
} NM_KLU_WS;

/** LU factorization of A (csc) with KLU, stored in its linear solver data
 * \param A the matrix
 * \return the factors, or NULL on failure (nothing left allocated)
 */
NM_KLU_WS* NM_KLU_factorize(NumericsMatrix* A);

/** LU factorization of A with the symbolic analysis and the pivot sequence of its previous KLU
 * factorization (klu_refactor; the pattern of A unchanged, new values); a new numeric
 * factorization when the pivot growth or the condition estimate shows the old pivots unstable
 * for the new values
 * \param A the matrix
 * \return 0 on success (1: no previous factorization or failure, the factors are then freed)
 */
int NM_KLU_refactorize(NumericsMatrix* A);

/** NM_KLU_refactorize, with the pivot growth test (O(nnz)) only if check_growth (the
 * condition estimate is always checked)
 * \param A the matrix
 * \param check_growth 1: NM_KLU_refactorize; 0: for callers checking their residuals
 * \return 0 on success (1: no previous factorization or failure, the factors are then freed)
 */
int NM_KLU_refactorize_check(NumericsMatrix* A, int check_growth);

/** solve A X = B in place with the factors of NM_KLU_factorize
 * \param A the factorized matrix
 * \param b right-hand sides (column major, A->size0 x nrhs), overwritten by X
 * \param nrhs number of right-hand sides
 * \return 0 on success
 */
int NM_KLU_solve(NumericsMatrix* A, double* b, size_t nrhs);

/** solve A x = b once with KLU (factors not kept, linear solver data untouched)
 * \param A the matrix
 * \param b right-hand side, overwritten by x
 * \return 0 on success
 */
int NM_KLU_lusol(NumericsMatrix* A, double* b);

/** free the KLU factors
 * \param p a NSM_linear_solver_params object holding the data
 */
void NM_KLU_free(void* p);
#endif

#ifdef SICONOS_HAS_CHOLMOD
/** \struct NM_CHOLMOD_WS NumericsMatrix_internal.h
 * Sparse Cholesky factorization K = L L^T of a symmetric positive definite matrix by CHOLMOD
 * (SuiteSparse), simplicial (the LGPL modules Core, Cholesky and Partition only: the
 * supernodal factorization is GPL). The symbolic analysis (the ordering of smallest fill
 * among AMD and METIS) is kept while the pattern of K does not change
 * (docs/devel/GLOBAL_FRICTION_CONTACT.md#ipm-linear-systems).
 */
typedef struct NM_CHOLMOD_WS NM_CHOLMOD_WS;

/** \return a new CHOLMOD workspace (nothing factorized), NULL on failure */
NM_CHOLMOD_WS* NM_CHOLMOD_new(void);

/** factorize K = L L^T, keeping the symbolic analysis of the previous call when the pattern
 * of K is the same (a new analysis otherwise)
 * \param ws the workspace
 * \param K the matrix (csc, symmetric: both triangles stored, only the lower one is read)
 * \return 0 on success, 1 if K is not positive definite or on failure
 */
int NM_CHOLMOD_factorize(NM_CHOLMOD_WS* ws, const CSparseMatrix* K);

/** solve K x = b with the factors of the last successful NM_CHOLMOD_factorize
 * \param ws the workspace
 * \param b right-hand side, overwritten by x
 * \return 0 on success
 */
int NM_CHOLMOD_solve(NM_CHOLMOD_WS* ws, double* b);

/** cost of the factorization of the last analysis (deterministic, for the choice of how
 *  often a factorization may be redone, e.g. the penalty updates of GFC3D_ADMM)
 * \param ws the workspace
 * \param[out] flops floating-point operations of one numerical factorization
 * \param[out] lnz number of nonzeros of the factor L (a solve costs about 4 lnz flops)
 * \return 0 on success, 1 if no analysis was done
 */
int NM_CHOLMOD_cost(const NM_CHOLMOD_WS* ws, double* flops, double* lnz);

/** free the workspace and its factors
 * \param ws the workspace (may be NULL)
 */
void NM_CHOLMOD_free(NM_CHOLMOD_WS* ws);
#endif

#ifdef WITH_SUPERLU

typedef struct NM_SuperLU_WS NM_SuperLU_WS;

/** Get (and create if necessary) the working data for SuperLU
 * \param A the matrix to be factorized
 */
NM_SuperLU_WS* NM_SuperLU_ws(NumericsMatrix* A);

/** Free the working data for SuperLU
 * \param p a NSM_linear_solver_params object holding the data
 */
void NM_SuperLU_free(void* p);

/** Display extra information about the solve
 * \param superlu_ws the working space of SuperLU
 */
void NM_SuperLU_extra_display(NM_SuperLU_WS* superlu_ws);

/** Factorize a matrix using SuperLU (factors stored in its linear solver data; existing
 * factors are returned as they are: free them first to refactorize)
 * \param A the matrix to factorize
 * \return the workspace containing the factorized form and other infos, NULL on failure
 */
NM_SuperLU_WS* NM_SuperLU_factorize(NumericsMatrix* A);

/** Solve AX = B using SuperLU
 * \param A the matrix
 * \param[in,out] b on input the rhs (column major, A->size0 x nrhs), on output the solution
 * \param nrhs number of right-hand sides
 * \param superlu_ws the workspace for SuperLU (factors of NM_SuperLU_factorize)
 * \return the information code (0: success)
 */
int NM_SuperLU_solve(NumericsMatrix* A, double* b, size_t nrhs, NM_SuperLU_WS* superlu_ws);

#endif

#ifdef WITH_SUPERLU_MT

typedef struct NM_SuperLU_MT_WS NM_SuperLU_MT_WS;

/** Get (and create if necessary) the working data for SuperLU_MT
 * \param A the matrix to be factorized
 */
NM_SuperLU_MT_WS* NM_SuperLU_MT_ws(NumericsMatrix* A);

/** Free the working data for SuperLU_MT
 * \param p a NSM_linear_solver_params object holding the data
 */
void NM_SuperLU_MT_free(void* p);

/** Display extra information about the solve
 * \param superlu_mt_ws the working space of SuperLU_MT
 */
void NM_SuperLU_MT_extra_display(NM_SuperLU_MT_WS* superlu_mt_ws);

/** Factorize a matrix using SuperLU_MT
 * \param A the matrix to factorize
 * \return the workspace containing the factorized form and other infos
 */
NM_SuperLU_MT_WS* NM_SuperLU_MT_factorize(NumericsMatrix* A);

/** Solve Ax = b using SuperLU_MT
 * \param A the matrix
 * \param[in,out] b on input the rhs, on output the solution
 * \param superlu_mt_ws the workspace for SuperLU_MT
 * \return the information code
 */
int NM_SuperLU_MT_solve(NumericsMatrix* A, double* b, NM_SuperLU_MT_WS* superlu_mt_ws);

#endif

#ifdef WITH_MKL_PARDISO

typedef struct NM_MKL_pardiso_WS NM_MKL_pardiso_WS;

/** Get (and create if necessary) the working data for MKL_pardiso
 * \param A the matrix to be factorized
 */
NM_MKL_pardiso_WS* NM_MKL_pardiso_ws(NumericsMatrix* A);

/** Free the working data for MKL_pardiso
 * \param p a NSM_linear_solver_params object holding the data
 */
void NM_MKL_pardiso_free(void* p);

/** Display extra information about the solve
 * \param MKL_pardiso_ws the working space of MKL_pardiso
 */
void NM_MKL_pardiso_extra_display(NM_MKL_pardiso_WS* MKL_pardiso_ws);

/** Factorize a matrix using MKL_pardiso
 * \param A the matrix to factorize
 * \return the workspace containing the factorized form and other infos
 */
NM_MKL_pardiso_WS* NM_MKL_pardiso_factorize(NumericsMatrix* A);

/** Solve Ax = b using MKL_pardiso
 * \param A the matrix
 * \param[in,out] b on input the rhs, on output the solution
 * \param superlu_ws the workspace for MKL_pardiso
 * \return the information code
 */
int NM_MKL_pardiso_solve(NumericsMatrix* A, double* b, NM_MKL_pardiso_WS* superlu_ws);

#endif

#if defined(__cplusplus)
}
#endif

#endif
