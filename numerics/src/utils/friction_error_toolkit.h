// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef FRICTION_ERROR_TOOLKIT_H
#define FRICTION_ERROR_TOOLKIT_H

/*!\file friction_error_toolkit.h
 * \brief Shared helpers for friction contact error computations.
 */

#include <math.h>  // for fabs

#include "NumericsMatrix.h"
#include "NumericsVector.h"
#include "SiconosBlas.h"  // for cblas_dcopy, cblas_dnrm2, cblas_daxpy
#include "natural_map_error.h"  // for natural_map_error_affine_terms  // for NumericsMatrix, NM_gemv, NM_tgemv
#include "sanitizer.h"  // for cblas_dcopy_msan

/** Recompute the local velocity from the global one.
 *
 * Computes velocity = b + H^T * globalVelocity.
 *
 * \param[in] H localization matrix
 * \param[in] b local offset vector (size m)
 * \param[in] globalVelocity global velocity vector (size n)
 * \param[in] m dimension of the local velocity vector
 * \param[in,out] velocity local velocity vector (size m), overwritten on output
 */
static inline void friction_error_toolkit_recompute_local_velocity(
    NumericsMatrix* H, const double* b, const double* globalVelocity, int m,
    double* velocity) {
  NV_copy(m, b, velocity);
  NM_tgemv(1, H, globalVelocity, 1.0, velocity);
}

/** Local velocity u = H^T v + b and its reference |H^T v| + |b| (component-wise) for the
 *  scaled natural-map error (natural_map_error_add()).
 *
 * \param[in] H localization matrix
 * \param[in] b local right-hand side (size m)
 * \param[in] globalVelocity global velocity v
 * \param[in] m local dimension
 * \param[out] velocity u (size m)
 * \param[out] velocity_ref |H^T v| + |b| (size m)
 */
static inline void friction_error_toolkit_local_velocity_with_reference(
    NumericsMatrix* H, const double* b, const double* globalVelocity, int m, double* velocity,
    double* velocity_ref) {
  for (int k = 0; k < m; k++) velocity_ref[k] = 0.0;
  NM_tgemv(1, H, globalVelocity, 1.0, velocity_ref);
  natural_map_error_affine_terms(m, velocity_ref, b, velocity);
}

/** Local velocity u = H^T v + b and the reference of the reduced problem for the scaled
 *  natural-map error: u_ref = |H^T v - Hq| + |Hq + b| (component-wise), Hq = H^T M^{-1} q
 *  (globalFrictionContact_compute_error_Hq()). At equilibrium H^T v - Hq = W r, so u_ref =
 *  |W r| + |q_W| as in fc3d_compute_error(): the global and the reduced errors coincide. The
 *  reference |H^T v| + |b| would miss the cancellation between M^{-1} q and M^{-1} H r inside
 * v and give a tiny scale on the lightly loaded contacts. Hq == NULL: that reference.
 *
 * \param[in] H localization matrix
 * \param[in] b local right-hand side (size m)
 * \param[in] globalVelocity global velocity v
 * \param[in] Hq H^T M^{-1} q (size m), may be NULL
 * \param[in] m local dimension
 * \param[out] velocity u (size m)
 * \param[out] velocity_ref u_ref (size m)
 */
static inline void friction_error_toolkit_local_velocity_with_reduced_reference(
    NumericsMatrix* H, const double* b, const double* globalVelocity, const double* Hq, int m,
    double* velocity, double* velocity_ref) {
  if (!Hq) {
    friction_error_toolkit_local_velocity_with_reference(H, b, globalVelocity, m, velocity,
                                                         velocity_ref);
    return;
  }
  for (int k = 0; k < m; k++) velocity_ref[k] = 0.0;
  NM_tgemv(1, H, globalVelocity, 1.0, velocity_ref);
  for (int k = 0; k < m; k++) {
    const double Htv = velocity_ref[k];
    velocity[k] = Htv + b[k];
    velocity_ref[k] = fabs(Htv - Hq[k]) + fabs(Hq[k] + b[k]);
  }
}

/** Compute the global primal residual for a global friction contact problem.
 *
 * Computes rhs = -M * globalVelocity + H * reaction + q and returns its Euclidean norm.
 * Optionally returns the norms of H * reaction and M * globalVelocity, which are needed
 * for relative scaling.  If has_reaction is zero the H * reaction term is skipped
 * (used for problems with no contacts).
 *
 * \param[in] M global mass/dynamics matrix
 * \param[in] H localization matrix
 * \param[in] q global right-hand side vector (size n)
 * \param[in] reaction local reaction vector (size m)
 * \param[in] globalVelocity global velocity vector (size n)
 * \param[in] n global dimension
 * \param[in] has_reaction if non-zero, include H * reaction; otherwise skip it
 * \param[in,out] work workspace vector of size n (overwritten)
 * \param[in,out] rhs output residual vector of size n (overwritten)
 * \param[out] norm_Hr optional output for ||H * reaction|| (may be NULL)
 * \param[out] norm_Mv optional output for ||M * globalVelocity|| (may be NULL)
 * \return Euclidean norm of the residual vector rhs
 */
static inline double friction_error_toolkit_global_primal_residual(
    NumericsMatrix* M, NumericsMatrix* H, const double* q, const double* reaction,
    const double* globalVelocity, size_t n, int has_reaction, double* work, double* rhs,
    double* norm_Hr, double* norm_Mv) {
  const int ni = (int)n;
  cblas_dcopy_msan(ni, q, 1, rhs, 1);

  if (has_reaction) {
    NM_gemv(1.0, H, reaction, 0.0, work);
    const double nHr = NV_nrm2(ni, work);
    NV_axpy(ni, 1.0, work, rhs);
    if (norm_Hr) *norm_Hr = nHr;
  } else {
    if (norm_Hr) *norm_Hr = 0.0;
  }

  NM_gemv(-1.0, M, globalVelocity, 0.0, work);
  const double nMv = NV_nrm2(ni, work);
  NV_axpy(ni, 1.0, work, rhs);

  if (norm_Mv) *norm_Mv = nMv;

  return NV_nrm2(ni, rhs);
}

/** Compute the global dual residual for a global friction contact problem.
 *
 * Computes rhs = H^T * globalVelocity + b - velocity and returns its Euclidean norm.
 * Optionally returns the norm of H^T * globalVelocity for relative scaling.
 *
 * \param[in] H localization matrix
 * \param[in] b local offset vector (size m)
 * \param[in] globalVelocity global velocity vector (size n)
 * \param[in] velocity local velocity vector (size m)
 * \param[in] m local dimension
 * \param[in,out] work workspace vector of size m (overwritten)
 * \param[in,out] rhs output residual vector of size m (overwritten)
 * \param[out] norm_Htv optional output for ||H^T * globalVelocity|| (may be NULL)
 * \return Euclidean norm of the residual vector rhs
 */
static inline double friction_error_toolkit_global_dual_residual(
    NumericsMatrix* H, const double* b, const double* globalVelocity, const double* velocity,
    size_t m, double* work, double* rhs, double* norm_Htv) {
  const int mi = (int)m;
  cblas_dcopy_msan(mi, b, 1, rhs, 1);

  NM_tgemv(1, H, globalVelocity, 0.0, work);
  const double nHtv = NV_nrm2(mi, work);
  NV_axpy(mi, 1.0, work, rhs);

  NV_axpy(mi, -1.0, velocity, rhs);

  if (norm_Htv) *norm_Htv = nHtv;

  return NV_nrm2(mi, rhs);
}

#endif /* FRICTION_ERROR_TOOLKIT_H */
