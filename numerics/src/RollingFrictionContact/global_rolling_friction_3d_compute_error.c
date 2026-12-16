// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "global_rolling_friction_3d_compute_error.h"

#include <assert.h>  // for assert
#include <float.h>   // for DBL_EPSILON
#include <math.h>    // for sqrt, fabs
#include <stdlib.h>  // for NULL, calloc

#include "GlobalFrictionContactProblem.h"  // for globalFrictionContact_compute_error_Hq_cached
#include "GlobalRollingFrictionContactProblem.h"  // for GlobalRollingFrictionContactPro...
#include "NumericsMatrix.h"                       // for NM_gemv, NM_tgemv, Numeric...
#include "NumericsVector.h"
#include "SiconosBlas.h"             // for cblas_dcopy
#include "convex_set.h"              // for convex_set
#include "error_computation.h"       // for error_compute_alloc_pair
#include "friction_error_toolkit.h"  // for friction_error_toolkit_...
#include "natural_map_error.h"       // for natural_map_error
#include "numerics_errors.h"
#include "numerics_verbose.h"         // for numerics_error, numerics_w...
#include "projection_rolling_cone.h"  // for rolling_cone_projection
#include "rolling_friction_3d_compute_error.h"  // for rolling_friction_3d_compute_modified_local_velocity
#include "sanitizer.h"                          // for cblas_dcopy_msan
#include "siconos_debug.h"                      // for DEBUG_EXPR, DEBUG_PRINTF

#define MIN_RELATIVE_SCALING sqrt(DBL_EPSILON)  // = sqrt(1e-16)

void global_rolling_friction_3d_unitary_compute_and_add_error(double* r, double* u, double mu,
                                                              double mur, double* error,
                                                              double* worktmp,
                                                              int problemIsNotConvex) {
  DEBUG_BEGIN("global_rolling_friction_3d_unitary_compute_and_add_error(...)\n");

  if (problemIsNotConvex == 0) {
    worktmp[0] = r[0] - u[0];
  } else {
    worktmp[0] = r[0] - u[0] - mu * sqrt(u[1] * u[1] + u[2] * u[2]) -
                 mur * sqrt(u[3] * u[3] + u[4] * u[4]);
  }

  worktmp[1] = r[1] - u[1];
  worktmp[2] = r[2] - u[2];
  worktmp[3] = r[3] - u[3];
  worktmp[4] = r[4] - u[4];

  rolling_cone_projection(worktmp, mu, mur);

  worktmp[0] = r[0] - worktmp[0];
  worktmp[1] = r[1] - worktmp[1];
  worktmp[2] = r[2] - worktmp[2];
  worktmp[3] = r[3] - worktmp[3];
  worktmp[4] = r[4] - worktmp[4];

  *error += worktmp[0] * worktmp[0] + worktmp[1] * worktmp[1] + worktmp[2] * worktmp[2] +
            worktmp[3] * worktmp[3] + worktmp[4] * worktmp[4];

  DEBUG_END("global_rolling_friction_3d_unitary_compute_and_add_error(...)\n");
}

int global_rolling_friction_3d_compute_error(GlobalRollingFrictionContactProblem* problem,
                                             double* reaction, double* velocity,
                                             double* globalVelocity, double tolerance,
                                             SolverOptions* options, double* error,
                                             int problemIsNotConvex) {
  DEBUG_BEGIN("global_rolling_friction_3d_compute_error(...)\n");
  if (problem == NULL || globalVelocity == NULL || velocity == NULL || reaction == NULL ||
      error == NULL)
    return numerics_error("global_rolling_friction_3d_compute_error", "null input");
  const int nc = problem->numberOfContacts;
  const int nd = nc * 5;
  const size_t m = (size_t)problem->M->size0;
  NumericsMatrix* H = problem->H;
  NumericsMatrix* M = problem->M;

  /* --- relative primal residual |-Mv + Hr + q| / max(|Mv|, |Hr|, |q|) (as GFC3D) --- */
  double* tmp_m_1 = NULL;
  double* tmp_m_2 = NULL;
  if (error_compute_alloc_pair(m, m, &tmp_m_1, &tmp_m_2))
    return numerics_error("global_rolling_friction_3d_compute_error", "bad alloc");
  double norm_Hr = 0.0, norm_Mv = 0.0;
  double error_primal = friction_error_toolkit_global_primal_residual(
      M, H, problem->q, reaction, globalVelocity, m, nc > 0, tmp_m_1, tmp_m_2, &norm_Hr,
      &norm_Mv);
  free(tmp_m_1);
  free(tmp_m_2);
  const double relative_scaling =
      fmax(NV_nrm2((int)m, problem->q), fmax(norm_Mv, norm_Hr));
  *error = (relative_scaling > MIN_RELATIVE_SCALING) ? error_primal / relative_scaling
                                                     : error_primal;
  if (nc == 0) return (*error > tolerance);

  /* --- complementarity: scaled natural-map error on the rolling cones, as GFC3D
     (docs/devel/NATURAL_MAP_ERROR.md): u = H^T v + b recomputed (no dual residual), reference
     of the reduced problem |H^T v - H^T M^{-1} q| + |H^T M^{-1} q + b|, rho_c = 1 /
     ||H_c^T diag(M)^{-1} H_c||_F; De Saxce velocity u + (mu ||u_T|| + mu_r ||u_R||) e_N in the
     non-convex case. The rho and H^T M^{-1} q of GFC3D are computed on a view of the problem
     (same M, H, q, b; dimension 5), cached per driver call. --- */
  GlobalFrictionContactProblem view = {0};
  view.dimension = 5;
  view.numberOfContacts = nc;
  view.M = M;
  view.H = H;
  view.q = problem->q;
  view.b = problem->b;
  view.mu = problem->mu;
  /* u_ref (nd), v modified (nd), H^T M^{-1} q (nd), rho (nc) */
  double* buffer = (double*)malloc((size_t)(3 * nd + nc + 1) * sizeof(double));
  if (!buffer) return numerics_error("global_rolling_friction_3d_compute_error", "bad alloc");
  double *velocity_ref = buffer, *v = buffer + nd;
  const double* Hq =
      globalFrictionContact_compute_error_Hq_cached(options, &view, buffer + 2 * nd);
  friction_error_toolkit_local_velocity_with_reduced_reference(H, problem->b, globalVelocity,
                                                               Hq, nd, velocity, velocity_ref);
  if (problemIsNotConvex)
    rolling_friction_3d_compute_modified_local_velocity(nc, velocity, problem->mu,
                                                        problem->mu_r, v);
  else
    NV_copy(nd, velocity, v);
  const NaturalMapErrorScaling defaults = NATURAL_MAP_ERROR_DEFAULT_SCALING;
  NaturalMapErrorScaling sc = natural_map_error_scaling(options, defaults);
  const double* rho = globalFrictionContact_compute_error_rho_cached(
      options, &view, sc.rho_mode, buffer + 3 * nd);
  ConvexSet K = convex_set(CONVEX_SET_ROLLING_CONE, 5, nc, problem->mu, problem->mu_r);
  const double error_complementarity =
      natural_map_error(&sc, &K, reaction, v, velocity_ref, rho);
  free(buffer);
  DEBUG_PRINTF("primal %e, complementarity %e\n", *error, error_complementarity);
  *error += error_complementarity;

  DEBUG_END("global_rolling_friction_3d_compute_error(...)\n");
  if (*error > tolerance) return 1;
  return 0;
}
