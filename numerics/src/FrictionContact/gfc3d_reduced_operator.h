// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef GFC3D_REDUCED_OPERATOR_H
#define GFC3D_REDUCED_OPERATOR_H

/** \file gfc3d_reduced_operator.h
 *  The reduced problem of a global friction-contact problem without the Delassus matrix
 *  (internal to the velocity-update solvers gfc3d_nsgs() and gfc3d_apgd()):
 *
 *    M v = q + H r,  u = H^T v + b,   v = v_free + Z r,  v_free = M^{-1} q,  Z = M^{-1} H,
 *    W = H^T Z,  q_red = H^T v_free + b,   W x = H^T (Z x),
 *
 *  Z by the inverse of a block-diagonal M (blocks <= 64), the given M_inverse, or one sparse
 *  LU of M and 3 solves per contact; the diagonal blocks W_ii = H_i^T Z_i in an
 *  NM_SPARSE_BLOCK matrix (the balance rho of the error, the local problems of NSGS).
 *  See docs/devel/GLOBAL_FRICTION_CONTACT.md#nsgs-velocity.
 */

#include "CSparseMatrix.h"  // for CSparseMatrix
#include "NumericsFwd.h"    // for GlobalFrictionContactProblem, NumericsMatrix

#if defined(__cplusplus)
extern "C" {
#endif

/** The reduced operator of a global problem (all members owned) */
typedef struct {
  int n;                  /**< number of global dofs */
  int m;                  /**< 3 nc */
  int nc;                 /**< number of contacts */
  NumericsMatrix* Hs;     /**< sparse copy of H (CSC) */
  CSparseMatrix* Hc;      /**< its CSC arrays */
  NumericsMatrix* Z;      /**< M^{-1} H */
  CSparseMatrix* Zc;      /**< its CSC arrays */
  double* v_free;         /**< M^{-1} q */
  double* q_red;          /**< H^T v_free + b */
  NumericsMatrix* W_diag; /**< diagonal blocks W_ii (NM_SPARSE_BLOCK, block diagonal) */
  double* work_n;         /**< work vector of size n */
} GFC3D_ReducedOperator;

/** Build Z, v_free, q_red and the diagonal blocks of W (nc > 0).
    \return 0, or an error code (factorization of M) */
int gfc3d_reduced_operator_init(GFC3D_ReducedOperator* op,
                                GlobalFrictionContactProblem* problem);

/** Free the members (op may be partially built). */
void gfc3d_reduced_operator_free(GFC3D_ReducedOperator* op);

/** v = v_free + Z r */
void gfc3d_reduced_operator_velocity(const GFC3D_ReducedOperator* op, const double* r,
                                     double* v);

/** y = W x = H^T (Z x) (op: a GFC3D_ReducedOperator*; the signature of FC3D_APGD_Product) */
void gfc3d_reduced_operator_product(void* op, const double* x, double* y);

#if defined(__cplusplus)
}
#endif

#endif
