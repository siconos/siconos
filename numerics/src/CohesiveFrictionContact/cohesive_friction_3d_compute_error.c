// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "cohesive_friction_3d_compute_error.h"

#include <assert.h>
#include <float.h>
#include <math.h>
#include <stdlib.h>  // for malloc, free

#include "CohesiveFrictionContact_options.h"
#include "NumericsMatrix.h"
#include "SiconosBlas.h"
#include "SolverOptions.h"
#include "convex_set.h"          // for ConvexSet
#include "fc3d_compute_error.h"  // for fc3d_compute_modified_local_velocity
#include "natural_map_error.h"   // for natural_map_error
#include "numerics_errors.h"
#include "numerics_verbose.h"
#include "projection_ball.h"

/* #define DEBUG_NOCOLOR */
/* #define DEBUG_STDOUT */
/* #define DEBUG_MESSAGES */
#include "siconos_debug.h"

void cohesive_friction_3d_unitary_compute_and_add_error(double r[3], double u[3], double mu,
                                                        double* error, double worktmp[3]) {
  /* Compute the modified local velocity: w = r - u */
  worktmp[0] = r[0] - u[0];
  worktmp[1] = r[1] - u[1];
  worktmp[2] = r[2] - u[2];

  /* Project onto the friction cone */
  ball_projection(&worktmp[1], 2, mu);

  /* Compute residual: r - P_C(r - u) */
  worktmp[0] = 0.0;
  worktmp[1] = r[1] - worktmp[1];
  worktmp[2] = r[2] - worktmp[2];

  /* Accumulate squared error */
  *error += worktmp[0] * worktmp[0] + worktmp[1] * worktmp[1] + worktmp[2] * worktmp[2];
}

int cohesive_friction_3d_compute_error(CohesiveFrictionContactProblem* problem,
                                       double* reaction, double* velocity, double tolerance,
                                       SolverOptions* options, double norm, double* error) {
  DEBUG_BEGIN("cohesive_friction_3d_compute_error(...)\n");

  CHECK_NULL(problem);
  CHECK_NULL(reaction);
  CHECK_NULL(velocity);
  CHECK_NULL(error);
  CHECK_MATRIX(problem->M);
  CHECK_NULL(problem->q);

  int nc = problem->numberOfContacts;
  int ncoh = problem->numberOfCohesivePoints;

  int dim = problem->dimension;
  int n = dim * (nc + ncoh);
  double* mu = problem->mu;

  *error = 0.0;
  double worktmp[3];
  int incx = 1, incy = 1;

  /* Compute the current velocity */
  /* w = Mz + q, and its reference |Mz| + |q| for the scale of the error */
  (void)incx;
  (void)incy;
  double* w_ref = (double*)calloc((size_t)(n + nc + ncoh), sizeof(double)); /* + rho */
  if (!w_ref) return numerics_error("cohesive_friction_3d_compute_error", "bad alloc");
  NM_prod_mv_3x3(n, n, problem->M, reaction, w_ref);  // w_ref = Mz
  natural_map_error_affine_terms(n, w_ref, problem->q, velocity);

  /* Compliance: w += epsilon D z (see SICONOS_COHESIVE_FRICTION_COMPLIANCE) */
  if (options) {
    const int compliance = options->iparam[SICONOS_COHESIVE_FRICTION_IPARAM_COMPLIANCE];
    const double eps = options->dparam[SICONOS_COHESIVE_FRICTION_DPARAM_COMPLIANCE];
    if (compliance != SICONOS_COHESIVE_FRICTION_COMPLIANCE_NO && eps != 0.0) {
      const int start =
          (compliance == SICONOS_COHESIVE_FRICTION_COMPLIANCE_ALL) ? 0 : dim * nc;
      for (int i = start; i < n; i++) {
        velocity[i] += eps * reaction[i];
        w_ref[i] += fabs(eps * reaction[i]);
      }
    }
  }

  /* Scaled natural-map error (natural_map_error.h) on the product of the sets:
   *  - contacts: r - P_K(r - v), K the friction cone, v = u + mu ||u_T|| e_N;
   *  - cohesive points: tangential part only, r_T - P_B(r_T - u_T), B the disk of radius
   *    c_t (the normal component is not measured, as before).
   * Scaling read from options->iparam[NATURAL_MAP_ERROR_IPARAM_*] (default: Euclidean norm,
   * per point, max reduction, as fc3d_compute_error). The argument norm is no longer used. */
  (void)norm;
  (void)worktmp;
  const NaturalMapErrorScaling defaults = {
      NATURAL_MAP_ERROR_NORM_EUCLIDEAN,  NATURAL_MAP_ERROR_SCOPE_PER_BLOCK,
      NATURAL_MAP_ERROR_REDUCTION_MIXED, 1.0,
      NATURAL_MAP_ERROR_RHO_BLOCK,       0.0};
  NaturalMapErrorScaling scaling = natural_map_error_scaling(options, defaults);
  double* buffer = (double*)malloc((size_t)(3 * nc + 6 * ncoh + 1) * sizeof(double));
  if (!buffer) {
    free(w_ref);
    return numerics_error("cohesive_friction_3d_compute_error", "bad alloc");
  }
  double* v = buffer;             /* modified velocity of the contacts, 3 nc */
  double* rt = buffer + 3 * nc;   /* tangential reactions of the cohesive points, 2 ncoh */
  double* ut = rt + 2 * ncoh;     /* tangential velocities of the cohesive points */
  double* ut_ref = ut + 2 * ncoh; /* their references */
  fc3d_compute_modified_local_velocity(nc, velocity, mu, v, NULL);
  for (int ic = 0; ic < ncoh; ic++) {
    const int pos = 3 * (nc + ic);
    rt[2 * ic] = reaction[pos + 1];
    rt[2 * ic + 1] = reaction[pos + 2];
    ut[2 * ic] = velocity[pos + 1];
    ut[2 * ic + 1] = velocity[pos + 2];
    ut_ref[2 * ic] = w_ref[pos + 1];
    ut_ref[2 * ic + 1] = w_ref[pos + 2];
  }
  /* balance of the units per point (contacts, then cohesive points: blocks of 3) */
  const double* rho = natural_map_error_rho_cached(options, problem->M, nc + ncoh, 3, NULL,
                                                   scaling.rho_mode, w_ref + n);
  NaturalMapErrorSum sum;
  natural_map_error_init(&sum);
  ConvexSet Kc = convex_set(CONVEX_SET_SOC, 3, nc, mu, NULL);
  ConvexSet Kt = convex_set(CONVEX_SET_BALL, 2, ncoh, problem->c_t, NULL);
  natural_map_error_scale_add(&scaling, &Kc, reaction, v, w_ref, rho, &sum);
  natural_map_error_scale_add(&scaling, &Kt, rt, ut, ut_ref, rho ? rho + nc : NULL, &sum);
  natural_map_error_add(&scaling, &Kc, reaction, v, w_ref, rho, &sum);
  natural_map_error_add(&scaling, &Kt, rt, ut, ut_ref, rho ? rho + nc : NULL, &sum);
  *error = natural_map_error_value(&scaling, &sum);
  free(buffer);
  free(w_ref);

  DEBUG_PRINTF("relative error = %12.8e\n", *error);
  DEBUG_END("cohesive_friction_3d_compute_error(...)\n");

  return (*error > tolerance) ? 1 : 0;
}

double cohesive_friction_3d_cohesive_point_local_error(const double W[9], const double q[3],
                                                       double c_t, const double r[3],
                                                       double smin) {
  double v[3], vref[3];
  const double rho = natural_map_error_local_terms(3, W, q, r, v, vref);
  const NaturalMapErrorScaling scaling = NATURAL_MAP_ERROR_DEFAULT_SCALING;
  ConvexSet K = convex_set(CONVEX_SET_BALL, 2, 1, &c_t, NULL);
  return natural_map_error_block(&scaling, &K, r + 1, v + 1, vref + 1, rho, smin);
}
