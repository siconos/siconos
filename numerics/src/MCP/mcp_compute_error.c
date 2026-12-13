// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include <math.h>    // for fmax, pow, sqrt
#include <stddef.h>  // for NULL

#include "LCP_Solvers.h"                  // for lcp_compute_error_only
#include "MCP_Solvers.h"                  // for mcp_compute_error, mcp_old_...
#include "MixedComplementarityProblem.h"  // for MixedComplementarityProblem
#include "NumericsFwd.h"                  // for MixedComplementarityProblem
#include "SiconosBlas.h"                  // for cblas_dnrm2
#include "numerics_errors.h"
#include "numerics_verbose.h"  // for numerics_error

int mcp_compute_error(MixedComplementarityProblem* problem, double* z, double* w,
                      double* error) {
  /* Checks inputs */
  if (problem == NULL || z == NULL || w == NULL)
    return numerics_error("mcp_compute_error", "null input for problem and/or z and/or w");

  int size = problem->n1 + problem->n2;
  /* Computes w = F(z) */
  problem->compute_Fmcp(problem->env, size, z, w);

  /* error of the inequality constraints (rows n1..n1+n2-1): natural map on the orthant,
     z - max(0, z - w) */
  lcp_compute_error_only((int)((unsigned int)problem->n2), z + problem->n1, w + problem->n1,
                         error);
  /* add the error of the equality constraints */
  *error += cblas_dnrm2(problem->n1, w, 1);

  /* int incx = 1, incy = 1; */
  /* unsigned int n = problem->size; */
  /* cblas_dcopy(n , problem->q , incx , w , incy);  // w <-q */
  /* NM_gemv(1.0, problem->M, z, 1.0, w); */
  /* double norm_q = cblas_dnrm2(n , problem->q , incx); */
  /* lcp_compute_error_only(n, z, w, error); */
  /* if (fabs(norm_q) > DBL_EPSILON) */
  /*   *error /= norm_q; */

  return 0;
}
int mcp_old_compute_error(MixedComplementarityProblem_old* problem, double* z, double* w,
                          double* error) {
  /* Checks inputs */
  if (problem == NULL || z == NULL || w == NULL)
    return numerics_error("mcp_old_compute_error", "null input for problem and/or z and/or w");

  int size = problem->sizeEqualities + problem->sizeInequalities;
  /* Computes w = F(z) */
  problem->computeFmcp(size, z, w);

  /* error of the inequality constraints (rows sizeEqualities..size-1; the loop started at
     sizeInequalities before) */
  lcp_compute_error_only((int)((unsigned int)problem->sizeInequalities),
                         z + problem->sizeEqualities, w + problem->sizeEqualities, error);
  /* add the error of the equality constraints */
  *error += cblas_dnrm2(problem->sizeEqualities, w, 1);

  /* int incx = 1, incy = 1; */
  /* unsigned int n = problem->size; */
  /* cblas_dcopy(n , problem->q , incx , w , incy);  // w <-q */
  /* NM_gemv(1.0, problem->M, z, 1.0, w); */
  /* double norm_q = cblas_dnrm2(n , problem->q , incx); */
  /* lcp_compute_error_only(n, z, w, error); */
  /* if (fabs(norm_q) > DBL_EPSILON) */
  /*   *error /= norm_q; */

  return 0;
}
