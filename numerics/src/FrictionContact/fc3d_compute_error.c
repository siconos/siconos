// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "fc3d_compute_error.h"

#include <assert.h>  // for assert
#include <float.h>   // for DBL_EPSILON
#include <math.h>    // for sqrt, fabs
#include <stddef.h>  // for NULL
#include <stdlib.h>  // for malloc, free

#include "FrictionContactProblem.h"  // IWYU pragma: keep - For FrictionContactProblem
#include "FrictionContact_options.h"
#include "NumericsMatrix.h"     // for NM_prod_mv_3x3, NM_gemv
#include "NumericsVector.h"     // for NV_alloc, NV_memcpy...
#include "SolverOptions.h"      // IWYU pragma: keep - for SolverOptions
#include "error_computation.h"  // for error_compute_alloc_pair
/* #define DEBUG_NOCOLOR */
/* #define DEBUG_STDOUT */
/* #define DEBUG_MESSAGES */
#include "convex_set.h"         // for ConvexSet, convex_set_natural_map_block
#include "natural_map_error.h"  // for natural_map_error
#include "numerics_errors.h"
#include "numerics_verbose.h"
#include "projection_soc.h"  // for soc_dual_projection_3d
#include "siconos_debug.h"   // for DEBUG_PRINTF, DEBUG_EXPR, DEBUG_...
#ifdef DEBUG_MESSAGES
#include "NumericsVector.h"
#endif
#include "SiconosBlas.h"  // for cblas_dcopy, cblas_dnrm2

void fc3d_unitary_compute_and_add_error(const double r[3], const double u[3], double mu,
                                        double* restrict error, double worktmp[3]) {
  /* natural map r - P_K(r - u_mod), u_mod = u + mu ||u_T|| e_N the modified velocity */
  worktmp[0] = u[0] + mu * sqrt(u[1] * u[1] + u[2] * u[2]);
  worktmp[1] = u[1];
  worktmp[2] = u[2];
  ConvexSet K = convex_set(CONVEX_SET_SOC, 3, 1, &mu, NULL);
  *error += convex_set_natural_map_block(&K, 0, r, worktmp, NULL);
}

void fc3d_compute_modified_local_velocity(int nc, const double* u, const double* mu,
                                          double* u_modified, double* work) {
  int alloc_work = 0;
  if (work == NULL) {
    work = NV_alloc(nc);
    alloc_work = 1;
  }

  /* Tangential norms of the local velocity, all contacts at once.
     A plain loop is faster than per-block BLAS calls for these short vectors. */
  for (int i = 0; i < nc; ++i) {
    const double t1 = u[3 * i + 1];
    const double t2 = u[3 * i + 2];
    work[i] = sqrt(t1 * t1 + t2 * t2);
  }

  for (int i = 0; i < nc; ++i) {
    const int pos = 3 * i;
    u_modified[pos] = u[pos] + mu[i] * work[i];
    u_modified[pos + 1] = u[pos + 1];
    u_modified[pos + 2] = u[pos + 2];
  }

  if (alloc_work) free(work);
}

/* fc3d_compute_complementarity_error(), and the s_min of the local errors consistent with it
   (natural_map_error_local_smin_of_sum(), may be NULL) */
static double fc3d_complementarity_error_with_local_smin(int nc, const double* r,
                                                         const double* u, const double* u_ref,
                                                         const double* rho, const double* mu,
                                                         const NaturalMapErrorScaling* scaling,
                                                         double* work, double* tmp,
                                                         double* local_smin) {
  /* modified local velocity u_mod in tmp, then the scaled natural-map error on the stack of
     friction cones (natural_map_error.h) */
  fc3d_compute_modified_local_velocity(nc, u, mu, tmp, work);
  ConvexSet K = convex_set(CONVEX_SET_SOC, 3, nc, mu, NULL);
  return natural_map_error_with_local_smin(scaling, &K, r, tmp, u_ref, rho, local_smin);
}

double fc3d_compute_complementarity_error(int nc, const double* r, const double* u,
                                          const double* u_ref, const double* rho,
                                          const double* mu,
                                          const NaturalMapErrorScaling* scaling, double* work,
                                          double* tmp) {
  return fc3d_complementarity_error_with_local_smin(nc, r, u, u_ref, rho, mu, scaling, work,
                                                    tmp, NULL);
}

void fc3d_unitary_compute_dual_and_add_error(double* restrict r, double* restrict u, double mu,
                                             double* restrict error, double* worktmp) {
  worktmp[0] = u[0] + mu * sqrt(u[1] * u[1] + u[2] * u[2]) - r[0];
  worktmp[1] = u[1] - r[1];
  worktmp[2] = u[2] - r[2];
  soc_dual_projection_3d(worktmp, mu);
  worktmp[0] = u[0] + mu * sqrt(u[1] * u[1] + u[2] * u[2]) - worktmp[0];
  worktmp[1] = u[1] - worktmp[1];
  worktmp[2] = u[2] - worktmp[2];
  *error += worktmp[0] * worktmp[0] + worktmp[1] * worktmp[1] + worktmp[2] * worktmp[2];
}

/* Error from w_ref = Mz (array of n + nc doubles; the last nc are a work array for rho):
 * w = Mz + q, then the scaled natural-map error. w_ref is overwritten. */
static int fc3d_compute_error_from_Mz(FrictionContactProblem* problem, double* z,
                                      double* w_ref, double* w, double tolerance,
                                      SolverOptions* options, double* error) {
  int nc = problem->numberOfContacts;
  int n = nc * 3;
  double* mu = problem->mu;

  /* w = Mz + q, and its reference |Mz| + |q| for the scale of the error */
  natural_map_error_affine_terms(n, w_ref, problem->q, w);

  DEBUG_PRINTF("norm of the reaction %e\n", NV_nrm2(n, z));
  DEBUG_PRINTF("norm of the velocity %e\n", NV_nrm2(n, w));

  const NaturalMapErrorScaling defaults = {SICONOS_FRICTION_3D_SCALING_EUCLIDEAN,
                                           SICONOS_FRICTION_3D_SCALING_SCOPE_PER_CONE,
                                           SICONOS_FRICTION_3D_SCALING_REDUCTION_MIXED,
                                           1.0,
                                           NATURAL_MAP_ERROR_RHO_BLOCK,
                                           0.0};
  NaturalMapErrorScaling sc = natural_map_error_scaling(options, defaults);
  double* comp_work = NULL;
  double* comp_tmp = NULL;
  if (error_compute_alloc_pair((size_t)nc, (size_t)n, &comp_work, &comp_tmp)) {
    return numerics_error("fc3d_compute_error", "bad alloc");
  }
  const double* rho =
      natural_map_error_rho_cached(options, problem->M, nc, 3, NULL, sc.rho_mode, w_ref + n);
  /* the s_min of the local errors goes to the cache of the options, where the NSGS solvers
     read it for their local solvers (docs/devel/NATURAL_MAP_ERROR.md section 7) */
  double local_smin = 0.0;
  *error = fc3d_complementarity_error_with_local_smin(nc, z, w, w_ref, rho, mu, &sc, comp_work,
                                                      comp_tmp, &local_smin);
  natural_map_error_cache_set_local_smin(options, local_smin);
  free(comp_work);
  free(comp_tmp);
  DEBUG_PRINTF("scaled error in complementarity = %12.8e\n", *error);

  if (*error > tolerance) return 1;
  return 0;
}

int fc3d_compute_error(FrictionContactProblem* problem, double* z, double* w, double tolerance,
                       SolverOptions* options, double* error) {
  DEBUG_BEGIN("fc3d_compute_error(...)\n");
  CHECK_NULL(problem);
  CHECK_NULL(z);
  CHECK_NULL(w);
  CHECK_NULL(error);
  CHECK_MATRIX(problem->M);
  CHECK_NULL(problem->q);
  CHECK_NULL(problem->mu);

  int nc = problem->numberOfContacts;
  int n = nc * 3;

  double* w_ref = NV_calloc(n + nc); /* + rho */
  if (!w_ref) return numerics_error("fc3d_compute_error", "bad alloc");
  NM_prod_mv_3x3(n, n, problem->M, z, w_ref);  // w_ref = Mz
  int info = fc3d_compute_error_from_Mz(problem, z, w_ref, w, tolerance, options, error);
  free(w_ref);

  DEBUG_END("fc3d_compute_error(...)\n");
  return info;
}

int fc3d_compute_error_given_Mz(FrictionContactProblem* problem, double* z, const double* Mz,
                                double* w, double tolerance, SolverOptions* options,
                                double* error) {
  CHECK_NULL(problem);
  CHECK_NULL(z);
  CHECK_NULL(Mz);
  CHECK_NULL(w);
  CHECK_NULL(error);
  CHECK_MATRIX(problem->M);
  CHECK_NULL(problem->q);
  CHECK_NULL(problem->mu);

  int nc = problem->numberOfContacts;
  int n = nc * 3;

  double* w_ref = NV_calloc(n + nc); /* + rho */
  if (!w_ref) return numerics_error("fc3d_compute_error_given_Mz", "bad alloc");
  NV_memcpy(w_ref, Mz, n);
  int info = fc3d_compute_error_from_Mz(problem, z, w_ref, w, tolerance, options, error);
  free(w_ref);
  return info;
}

int fc3d_compute_error_norm_infinity_conic(FrictionContactProblem* problem, double* z,
                                           double* w, double tolerance, SolverOptions* options,
                                           double norm, double* error, int on_dual_cone) {
  DEBUG_BEGIN("fc3d_compute_error_norm_infinity_conic(...)\n");
  CHECK_NULL(problem);
  CHECK_NULL(z);
  CHECK_NULL(w);
  CHECK_NULL(error);

  /* Computes w = Mz + q */
  int nc = problem->numberOfContacts;
  int n = nc * 3;
  double* mu = problem->mu;
  double error_unitary = 0.;

  /* Compute the current velocity */
  NV_copy(n, problem->q, w);               // w <-q
  NM_prod_mv_3x3(n, n, problem->M, z, w);  // w = Mz +q

  *error = -1.;
  int ic, ic3;
  double worktmp[3];
  for (ic = 0, ic3 = 0; ic < nc; ic++, ic3 += 3) {
    error_unitary = 0.;
    if (on_dual_cone) {
      fc3d_unitary_compute_dual_and_add_error(z + ic3, w + ic3, mu[ic], &error_unitary,
                                              worktmp);
    } else {
      fc3d_unitary_compute_and_add_error(z + ic3, w + ic3, mu[ic], &error_unitary, worktmp);
    }

    *error = fmax(*error, error_unitary);
  }
  *error = sqrt(*error);

  return 0;
}

int fc3d_compute_error_velocity(FrictionContactProblem* problem, double* z, double* w,
                                double tolerance, SolverOptions* options, double* error) {
  (void)options; /* unused */
  /* Checks inputs */
  if (problem == NULL || z == NULL || w == NULL)
    return numerics_error("fc3d_compute_error", "null input for problem and/or z and/or w");

  /* Computes w = Mz + q */
  int nc = problem->numberOfContacts;
  int n = nc * 3;
  double* mu = problem->mu;
  double worktmp[3] = {0.0, 0.0, 0.0};
  double invmu = 0.0;
  NV_copy(n, problem->q, z);  // z <-q

  // Compute the current reaction
  NM_gemv(1.0, problem->M, w, 1.0, z);

  *error = 0.;
  double normUT = 0.0;
  double rho = 1.0;
  for (int ic = 0; ic < nc; ic++) {
    /* Compute the modified local velocity */
    normUT = sqrt(w[ic * 3 + 1] * w[ic * 3 + 1] + w[ic * 3 + 2] * w[ic * 3 + 2]);
    worktmp[0] = w[ic * 3] + mu[ic] * normUT - rho * (z[ic * 3]);
    worktmp[1] = w[ic * 3 + 1] - rho * z[ic * 3 + 1];
    worktmp[2] = w[ic * 3 + 2] - rho * z[ic * 3 + 2];
    invmu = 1.0 / mu[ic];
    soc_projection_3d(worktmp, invmu);
    normUT = sqrt(worktmp[1] * worktmp[1] + worktmp[2] * worktmp[2]);
    worktmp[0] = w[ic * 3] - (worktmp[0] - mu[ic] * normUT);
    worktmp[1] = w[ic * 3 + 1] - worktmp[1];
    worktmp[2] = w[ic * 3 + 2] - worktmp[2];
    *error += worktmp[0] * worktmp[0] + worktmp[1] * worktmp[1] + worktmp[2] * worktmp[2];
  }
  *error = sqrt(*error);

  /* Computes error */
  double norm_q = NV_nrm2(n, problem->q);
  *error = *error / (norm_q + 1.0);
  if (*error > tolerance) {
    /*      if (verbose > 0) printf(" Numerics - fc3d_compute_error_velocity failed: error = %g
     * > tolerance = %g.\n",*error, tolerance); */
    return 1;
  } else
    return 0;
}

void fc3d_Tresca_unitary_compute_and_add_error(double z[3], double w[3], double R,
                                               double* error, double* worktmp) {
  /* natural map z - P_C(z - w), C = R+ x B(0, R) the Tresca cylinder */
  (void)worktmp;
  ConvexSet K = convex_set(CONVEX_SET_POSITIVE_CYLINDER, 3, 1, &R, NULL);
  *error += convex_set_natural_map_block(&K, 0, z, w, NULL);
}
int fc3d_Tresca_compute_error(FrictionContactProblem* problem, double* z, double* w,
                              double tolerance, SolverOptions* options, double* error) {
  /* Checks inputs */
  if (problem == NULL || z == NULL || w == NULL)
    return numerics_error("fc3d_Tresca_compute_error",
                          "null input for problem and/or z and/or w");

  /* Computes w = Mz + q */
  int nc = problem->numberOfContacts;
  int n = nc * 3;
  double* w_ref = NV_calloc(n + nc); /* + rho */
  if (!w_ref) return numerics_error("fc3d_Tresca_compute_error", "bad alloc");
  NM_prod_mv_3x3(n, n, problem->M, z, w_ref);  // w_ref = Mz
  natural_map_error_affine_terms(n, w_ref, problem->q, w);

  /* Scaled natural-map error z - P_C(z - w) on the Tresca cylinders C = R+ x B(0, R_i),
     R_i = options->dWork[i] (natural_map_error.h, scaling of fc3d_compute_error) */
  const NaturalMapErrorScaling defaults = {SICONOS_FRICTION_3D_SCALING_EUCLIDEAN,
                                           SICONOS_FRICTION_3D_SCALING_SCOPE_PER_CONE,
                                           SICONOS_FRICTION_3D_SCALING_REDUCTION_MIXED,
                                           1.0,
                                           NATURAL_MAP_ERROR_RHO_BLOCK,
                                           0.0};
  NaturalMapErrorScaling sc = natural_map_error_scaling(options, defaults);
  ConvexSet K = convex_set(CONVEX_SET_POSITIVE_CYLINDER, 3, nc, options->dWork, NULL);
  const double* rho =
      natural_map_error_rho_cached(options, problem->M, nc, 3, NULL, sc.rho_mode, w_ref + n);
  *error = natural_map_error(&sc, &K, z, w, w_ref, rho);
  free(w_ref);

  return (*error > tolerance) ? 1 : 0;
}

double fc3d_local_error(const double W[9], const double q[3], double mu, const double r[3],
                        double smin) {
  double v[3], vref[3];
  const double rho = natural_map_error_local_terms(3, W, q, r, v, vref);
  v[0] += mu * sqrt(v[1] * v[1] + v[2] * v[2]); /* modified (De Saxce) velocity */
  const NaturalMapErrorScaling scaling = NATURAL_MAP_ERROR_DEFAULT_SCALING;
  ConvexSet K = convex_set(CONVEX_SET_SOC, 3, 1, &mu, NULL);
  return natural_map_error_block(&scaling, &K, r, v, vref, rho, smin);
}
