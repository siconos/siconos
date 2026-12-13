// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include <float.h>   // for DBL_EPSILON
#include <math.h>    // for fabs, fmax, pow, sqrt
#include <stddef.h>  // for NULL
#include <stdlib.h>  // for calloc, free

#include "LCP_Solvers.h"                   // for lcp_compute_error, lcp_com...
#include "LinearComplementarityProblem.h"  // for LinearComplementarityProblem
#include "NumericsFwd.h"                   // for LinearComplementarityProblem
#include "NumericsMatrix.h"                // for NM_gemv
#include "NumericsVector.h"                // for NV_alloc, NV_memcpy...
#include "SiconosBlas.h"                   // for cblas_dcopy, cblas_dnrm2
#include "convex_set.h"                    // for ConvexSet
#include "natural_map_error.h"             // for natural_map_error
#include "numerics_errors.h"
#include "numerics_verbose.h"  // for numerics_error, numerics_p...

void lcp_compute_error_only(unsigned int n, const double* restrict z, const double* restrict w,
                            double* restrict error) {
  /* natural map z - P_{R^n_+}(z - w) = z - max(0, z - w) */
  ConvexSet K = convex_set(CONVEX_SET_ORTHANT, 1, (int)n, NULL, NULL);
  const NaturalMapErrorScaling no_scaling = {NATURAL_MAP_ERROR_NORM_NO,   0,  0, 0.0,
                                             NATURAL_MAP_ERROR_RHO_BLOCK, 0.0};
  *error = natural_map_error(&no_scaling, &K, z, w, NULL, NULL);
}

int lcp_compute_error(LinearComplementarityProblem* problem, double* z, double* w,
                      double tolerance, double* error) {
  /* Input validation using standardized macros */
  CHECK_NULL(problem);
  CHECK_NULL(z);
  CHECK_NULL(w);
  CHECK_NULL(error);
  CHECK_MATRIX(problem->M);
  CHECK_NULL(problem->q);

  /* Computes w = Mz + q */
  int incx = 1, incy = 1;
  unsigned int n = (unsigned int)problem->size;
  /* w = Mz + q, and its reference |Mz| + |q| for the scale of the error */
  (void)incx;
  (void)incy;
  double* w_ref = NV_calloc(2 * n + 1); /* + rho */
  if (!w_ref) return numerics_error("lcp_compute_error", "bad alloc");
  NM_gemv(1.0, problem->M, z, 1.0, w_ref);
  natural_map_error_affine_terms((int)n, w_ref, problem->q, w);
  /* Scaled natural-map error z - max(0, z - w) on the orthant (natural_map_error.h):
     Euclidean norm, per component, max reduction, as fc3d_compute_error */
  const NaturalMapErrorScaling scaling = {
      NATURAL_MAP_ERROR_NORM_EUCLIDEAN,  NATURAL_MAP_ERROR_SCOPE_PER_BLOCK,
      NATURAL_MAP_ERROR_REDUCTION_MIXED, 1.0,
      NATURAL_MAP_ERROR_RHO_BLOCK,       0.0};
  ConvexSet K = convex_set(CONVEX_SET_ORTHANT, 1, (int)n, NULL, NULL);
  /* balance of the units: rho_i = 1/|M_ii| */
  const double* rho =
      natural_map_error_rho(problem->M, (int)n, 1, NULL, scaling.rho_mode, w_ref + n);
  *error = natural_map_error(&scaling, &K, z, w, w_ref, rho);
  free(w_ref);

  if (*error > tolerance) {
    numerics_printf("lcp_compute_error : error = %g > tolerance = %g.", *error, tolerance);
    return 1;
  } else
    return 0;
}
