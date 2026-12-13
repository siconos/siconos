// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "soclcp_compute_error.h"

#include <assert.h>  // for assert
#include <math.h>    // for sqrt
#include <stdio.h>   // for printf
#include <stdlib.h>  // for free, NULL

#include "NumericsMatrix.h"                               // for NM_gemv
#include "SecondOrderConeLinearComplementarityProblem.h"  // for SecondOrder...
/* #define DEBUG_STDOUT */
/* #define DEBUG_MESSAGES */
#include "NSSTools.h"           // for max
#include "SiconosBlas.h"        // for cblas_dcopy
#include "convex_set.h"         // for ConvexSet
#include "natural_map_error.h"  // for natural_map_error
#include "numerics_errors.h"
#include "numerics_verbose.h"
#include "projection_soc.h"  // for soc_projection
#include "siconos_debug.h"   // for DEBUG_PRINTF

void soclcp_unitary_compute_and_add_error(double z[3], double w[3], unsigned int dim,
                                          double mu, double* error, double* worktmp) {
  double rho = 1.0;
  for (unsigned int i = 0; i < dim; ++i) {
    worktmp[i] = z[i] - rho * w[i];
  }
  /* printf("mu = %f\n", mu); */
  /* for (int i=0; i < dim; i++ ) */
  /* { */
  /*   printf("-- worktmp[%i]=%e\t\t\t",i,(worktmp)[i]); */
  /*   printf("z[%i]=%e\n",i,(z)[i]); */
  /* } */
  soc_projection(worktmp, mu, (int)dim);
  /* for (int i=0; i < dim; i++ ) */
  /* { */
  /*   printf("-- worktmp[%i]=%e\t\t\n",i,(worktmp)[i]); */
  /* } */

  for (unsigned int i = 0; i < dim; ++i) {
    worktmp[i] = z[i] - worktmp[i];
    *error += worktmp[i] * worktmp[i];
  }
}
int soclcp_compute_error(SecondOrderConeLinearComplementarityProblem* problem, double* z,
                         double* w, double tolerance, SolverOptions* options, double* error) {
  CHECK_NULL(problem);
  CHECK_NULL(z);
  CHECK_NULL(w);
  CHECK_NULL(error);

  /* Computes w = Mz + q */
  int incx = 1, incy = 1;
  int nc = problem->nc;
  double* mu = problem->tau;
  int n = problem->n;

  /* w = Mz + q, and its reference |Mz| + |q| for the scale of the error */
  (void)incx;
  (void)incy;
  double* w_ref = (double*)calloc((size_t)(n + nc), sizeof(double)); /* + rho */
  if (!w_ref) return numerics_error("soclcp_compute_error", "bad alloc");
  NM_gemv(1.0, problem->M, z, 1.0, w_ref);
  natural_map_error_affine_terms(n, w_ref, problem->q, w);

  /* for (int i=0; i < n ; i++ ) */
  /* { */
  /*   printf("w[%i]=%e\t\t\t",i,w[i]); */
  /*   printf("z[%i]=%e\n",i,z[i]); */
  /* } */
  /* printf("\n"); */

  /* Scaled natural-map error z - P_K(z - w) on the cones K_i of coefficient tau_i and
     dimension coneIndex[i+1] - coneIndex[i] (natural_map_error.h); scaling read from
     options->iparam[NATURAL_MAP_ERROR_IPARAM_*] (default: Euclidean norm, per cone, mixed
     reduction, balance rho, as fc3d_compute_error) */
  const NaturalMapErrorScaling defaults = {
      NATURAL_MAP_ERROR_NORM_EUCLIDEAN,  NATURAL_MAP_ERROR_SCOPE_PER_BLOCK,
      NATURAL_MAP_ERROR_REDUCTION_MIXED, 1.0,
      NATURAL_MAP_ERROR_RHO_BLOCK,       0.0};
  NaturalMapErrorScaling scaling = natural_map_error_scaling(options, defaults);
  const double* rho = natural_map_error_rho_cached(
      options, problem->M, nc, 0, problem->coneIndex, scaling.rho_mode, w_ref + n);
  NaturalMapErrorSum sum;
  natural_map_error_init(&sum);
  for (int ic = 0; ic < nc; ic++) {
    const int start = (int)problem->coneIndex[ic];
    ConvexSet K =
        convex_set(CONVEX_SET_SOC, (int)(problem->coneIndex[ic + 1] - (unsigned int)start), 1,
                   &mu[ic], NULL);
    natural_map_error_scale_add(&scaling, &K, z + start, w + start, w_ref + start,
                                rho ? rho + ic : NULL, &sum);
  }
  for (int ic = 0; ic < nc; ic++) {
    const int start = (int)problem->coneIndex[ic];
    ConvexSet K =
        convex_set(CONVEX_SET_SOC, (int)(problem->coneIndex[ic + 1] - (unsigned int)start), 1,
                   &mu[ic], NULL);
    natural_map_error_add(&scaling, &K, z + start, w + start, w_ref + start,
                          rho ? rho + ic : NULL, &sum);
  }
  *error = natural_map_error_value(&scaling, &sum);
  free(w_ref);

  if (*error > tolerance) {
    if (verbose > 1)
      printf(" Numerics - soclcp_compute_error: error = %g > tolerance = %g.\n", *error,
             tolerance);
    return 1;
  } else
    return 0;
}

int soclcp_compute_error_v(SecondOrderConeLinearComplementarityProblem* problem, double* z,
                           double* w, double tolerance, SolverOptions* options,
                           double* error) {
  /* Checks inputs */
  if (problem == NULL || z == NULL || w == NULL)
    return numerics_error("soclcp_compute_error", "null input for problem and/or z and/or w");

  /* Computes w = Mz + q */
  int incx = 1, incy = 1;
  int nc = problem->nc;
  int n = problem->n;
  double* mu = problem->tau;

  double invmu = 0.0;
  /* z = Mw + q, and its reference |Mw| + |q| for the scale of the error */
  (void)incx;
  (void)incy;
  double* z_ref = (double*)calloc((size_t)(n + nc), sizeof(double)); /* + rho */
  if (!z_ref) return numerics_error("soclcp_compute_error_v", "bad alloc");
  NM_gemv(1.0, problem->M, w, 1.0, z_ref);
  natural_map_error_affine_terms(n, z_ref, problem->q, z);

  /* Scaled natural-map error in velocity, w - P_{K*}(w - z), K*_i the dual cone of
     coefficient 1/tau_i (same scaling as soclcp_compute_error) */
  (void)invmu;
  const NaturalMapErrorScaling defaults = {
      NATURAL_MAP_ERROR_NORM_EUCLIDEAN,  NATURAL_MAP_ERROR_SCOPE_PER_BLOCK,
      NATURAL_MAP_ERROR_REDUCTION_MIXED, 1.0,
      NATURAL_MAP_ERROR_RHO_BLOCK,       0.0};
  NaturalMapErrorScaling scaling = natural_map_error_scaling(options, defaults);
  const double* rho = natural_map_error_rho_cached(
      options, problem->M, nc, 0, problem->coneIndex, scaling.rho_mode, z_ref + n);
  NaturalMapErrorSum sum;
  natural_map_error_init(&sum);
  for (int ic = 0; ic < nc; ic++) {
    const int start = (int)problem->coneIndex[ic];
    const double inv = 1.0 / mu[ic];
    ConvexSet K =
        convex_set(CONVEX_SET_SOC, (int)(problem->coneIndex[ic + 1] - (unsigned int)start), 1,
                   &inv, NULL);
    natural_map_error_scale_add(&scaling, &K, w + start, z + start, z_ref + start,
                                rho ? rho + ic : NULL, &sum);
  }
  for (int ic = 0; ic < nc; ic++) {
    const int start = (int)problem->coneIndex[ic];
    const double inv = 1.0 / mu[ic];
    ConvexSet K =
        convex_set(CONVEX_SET_SOC, (int)(problem->coneIndex[ic + 1] - (unsigned int)start), 1,
                   &inv, NULL);
    natural_map_error_add(&scaling, &K, w + start, z + start, z_ref + start,
                          rho ? rho + ic : NULL, &sum);
  }
  *error = natural_map_error_value(&scaling, &sum);
  free(z_ref);

  if (*error > tolerance) {
    /*      if (verbose > 0) printf(" Numerics - soclcp_compute_error_velocity failed: error =
     * %g > tolerance = %g.\n",*error, tolerance); */
    return 1;
  } else
    return 0;
}

double soclcp_local_error(int n, const double* W, const double* q, double mu, const double* z,
                          double smin) {
  double buffer[2 * 8];
  double* w = (n > 8) ? (double*)malloc(2 * (size_t)n * sizeof(double)) : buffer;
  if (!w) return INFINITY;
  double* wref = w + n;
  const double rho = natural_map_error_local_terms(n, W, q, z, w, wref);
  const NaturalMapErrorScaling scaling = NATURAL_MAP_ERROR_DEFAULT_SCALING;
  ConvexSet K = convex_set(CONVEX_SET_SOC, n, 1, &mu, NULL);
  const double e = natural_map_error_block(&scaling, &K, z, w, wref, rho, smin);
  if (w != buffer) free(w);
  return e;
}
