// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "rolling_friction_3d_compute_error.h"

#include <assert.h>  // for assert
#include <float.h>   // for DBL_EPSILON
#include <math.h>    // for sqrt, fabs
#include <stdlib.h>  // for malloc, free

#include "NumericsMatrix.h"                 // for NM_gemv
#include "NumericsVector.h"                 // for NV_alloc, NV_memcpy...
#include "RollingFrictionContactProblem.h"  // for RollingFrictionContactPro...
#include "SiconosBlas.h"                    // for cblas_dcopy
#include "convex_set.h"                     // for ConvexSet, convex_set_natural_map_block
#include "natural_map_error.h"              // for natural_map_error
#include "numerics_errors.h"
#include "numerics_verbose.h"  // for numerics_error

// #define DEBUG_MESSAGES                                       //
#include "siconos_debug.h"  // for DEBUG_EXPR, DEBUG_PRINTF
#ifdef DEBUG_MESSAGES
#include "NumericsVector.h"
#endif

void rolling_friction_3d_unitary_compute_and_add_error(double r[5], double u[5], double mu,
                                                       double mur, double* restrict error,
                                                       double* worktmp) {
  /* natural map r - P_K(r - u_mod), u_mod = u + (mu ||u_T|| + mur ||u_R||) e_N the modified
     velocity, K the rolling friction cone */
  worktmp[0] =
      u[0] + mu * sqrt(u[1] * u[1] + u[2] * u[2]) + mur * sqrt(u[3] * u[3] + u[4] * u[4]);
  for (int k = 1; k < 5; k++) worktmp[k] = u[k];
  ConvexSet K = convex_set(CONVEX_SET_ROLLING_CONE, 5, 1, &mu, &mur);
  *error += convex_set_natural_map_block(&K, 0, r, worktmp, NULL);
}

void rolling_friction_3d_compute_modified_local_velocity(int nc, const double* u,
                                                         const double* mu, const double* mur,
                                                         double* u_modified) {
  for (int i = 0, i5 = 0; i < nc; i++, i5 += 5) {
    const double shift = mu[i] * sqrt(u[i5 + 1] * u[i5 + 1] + u[i5 + 2] * u[i5 + 2]) +
                         mur[i] * sqrt(u[i5 + 3] * u[i5 + 3] + u[i5 + 4] * u[i5 + 4]);
    for (int k = 1; k < 5; k++) u_modified[i5 + k] = u[i5 + k];
    u_modified[i5] = u[i5] + shift;
  }
}

int rolling_friction_3d_compute_error(RollingFrictionContactProblem* problem, double* reaction,
                                      double* velocity, double tolerance,
                                      SolverOptions* options, double norm, double* error) {
  DEBUG_BEGIN("rolling_friction_3d_compute_error(...)\n");
  CHECK_NULL(problem);
  CHECK_NULL(reaction);
  CHECK_NULL(velocity);
  CHECK_NULL(error);

  /* Computes velocity = Mreaction + q */
  int incx = 1, incy = 1;
  int nc = problem->numberOfContacts;
  int n = nc * 5;
  double* mu = problem->mu;
  double* mur = problem->mu_r;

  /* velocity = M reaction + q, and its reference |M reaction| + |q| for the scale */
  (void)incx;
  (void)incy;
  double* w_ref = NV_calloc(n + nc + 1); /* + rho */
  if (!w_ref) return numerics_error("rolling_friction_3d_compute_error", "bad alloc");
  NM_gemv(1.0, problem->M, reaction, 1.0, w_ref);
  natural_map_error_affine_terms(n, w_ref, problem->q, velocity);
  DEBUG_EXPR(NV_display(problem->q, n););
  DEBUG_EXPR(NV_display(velocity, n););
  DEBUG_EXPR(NV_display(reaction, n););

  /* Scaled natural-map error (natural_map_error.h): r - P_K(r - v), K the rolling cones,
     v = u + (mu ||u_T|| + mu_r ||u_R||) e_N the modified velocity; scaling read from
     options->iparam[NATURAL_MAP_ERROR_IPARAM_*] (default: Euclidean norm, per contact, max
     reduction, as fc3d_compute_error). The argument norm is no longer used. */
  (void)norm;
  double* v = NV_alloc(n);
  if (!v) {
    free(w_ref);
    return numerics_error("rolling_friction_3d_compute_error", "bad alloc");
  }
  rolling_friction_3d_compute_modified_local_velocity(nc, velocity, mu, mur, v);
  const NaturalMapErrorScaling defaults = {
      NATURAL_MAP_ERROR_NORM_EUCLIDEAN,  NATURAL_MAP_ERROR_SCOPE_PER_BLOCK,
      NATURAL_MAP_ERROR_REDUCTION_MIXED, 1.0,
      NATURAL_MAP_ERROR_RHO_BLOCK,       0.0};
  NaturalMapErrorScaling scaling = natural_map_error_scaling(options, defaults);
  ConvexSet K = convex_set(CONVEX_SET_ROLLING_CONE, 5, nc, mu, mur);
  const double* rho = natural_map_error_rho_cached(options, problem->M, nc, 5, NULL,
                                                   scaling.rho_mode, w_ref + n);
  /* the s_min of the local errors goes to the cache of the options, where the NSGS solver
     reads it for its local solver (docs/devel/NATURAL_MAP_ERROR.md section 7) */
  double local_smin = 0.0;
  *error =
      natural_map_error_with_local_smin(&scaling, &K, reaction, v, w_ref, rho, &local_smin);
  natural_map_error_cache_set_local_smin(options, local_smin);
  free(v);
  free(w_ref);
  DEBUG_PRINTF("relative error = %12.8e\n", *error);

  DEBUG_END("rolling_friction_3d_compute_error(...)\n");
  if (*error > tolerance) return 1;

  return 0;
}

double rolling_friction_3d_local_error(const double W[25], const double q[5], double mu,
                                       double mu_r, const double r[5], double smin) {
  double v[5], vref[5];
  const double rho = natural_map_error_local_terms(5, W, q, r, v, vref);
  v[0] += mu * sqrt(v[1] * v[1] + v[2] * v[2]) + mu_r * sqrt(v[3] * v[3] + v[4] * v[4]);
  const NaturalMapErrorScaling scaling = NATURAL_MAP_ERROR_DEFAULT_SCALING;
  ConvexSet K = convex_set(CONVEX_SET_ROLLING_CONE, 5, 1, &mu, &mu_r);
  return natural_map_error_block(&scaling, &K, r, v, vref, rho, smin);
}
