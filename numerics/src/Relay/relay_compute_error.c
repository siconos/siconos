// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include <assert.h>  // for assert
#include <stdio.h>   // for printf
#include <stdlib.h>  // for free, malloc

#include "NumericsFwd.h"        // for RelayProblem
#include "NumericsMatrix.h"     // for NM_gemv
#include "NumericsVector.h"     // for NV_alloc, NV_memcpy...
#include "Relay_Solvers.h"      // for relay_compute_error
#include "SiconosBlas.h"        // for cblas_daxpy, cblas_dnrm2, cblas_dcopy
#include "convex_set.h"         // for ConvexSet
#include "natural_map_error.h"  // for natural_map_error
#include "numerics_errors.h"
#include "numerics_verbose.h"  // for verbose

int relay_compute_error(RelayProblem* problem, const double* restrict z, double* restrict w,
                        double tolerance, double* restrict error) {
  /* Checks inputs */
  CHECK_NULL(problem);
  CHECK_NULL(z);
  CHECK_NULL(w);

  /* Computes w = Mz + q */
  int n = problem->size;
  /* w = Mz + q, and its reference |Mz| + |q| for the scale of the error */
  double* w_ref = NV_calloc(2 * n + 1); /* + rho */
  if (!w_ref) return numerics_error("relay_compute_error", "bad alloc");
  NM_gemv(1.0, problem->M, z, 1.0, w_ref);
  natural_map_error_affine_terms(n, w_ref, problem->q, w);
  /* Scaled natural-map error z - P_{[lb, ub]}(z - w) (natural_map_error.h): Euclidean norm,
     per component, max reduction, as fc3d_compute_error */
  ConvexSet K = convex_set(CONVEX_SET_BOX, 1, n, problem->lb, problem->ub);
  const NaturalMapErrorScaling scaling = {
      NATURAL_MAP_ERROR_NORM_EUCLIDEAN,  NATURAL_MAP_ERROR_SCOPE_PER_BLOCK,
      NATURAL_MAP_ERROR_REDUCTION_MIXED, 1.0,
      NATURAL_MAP_ERROR_RHO_BLOCK,       0.0};
  /* balance of the units: rho_i = 1/|M_ii| */
  const double* rho =
      natural_map_error_rho(problem->M, n, 1, NULL, scaling.rho_mode, w_ref + n);
  *error = natural_map_error(&scaling, &K, z, w, w_ref, rho);
  free(w_ref);
  if (*error > tolerance) {
    if (verbose > 0)
      printf(" Numerics - relay_compute_error: error = %g > tolerance = %g.\n", *error,
             tolerance);
    return 1;
  } else
    return 0;
}
