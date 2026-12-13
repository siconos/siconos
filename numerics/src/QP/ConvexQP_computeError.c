// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "ConvexQP_computeError.h"

#include <assert.h>  // for assert
#include <float.h>   // for DBL_EPSILON
#include <math.h>    // for fabs, sqrt
#include <stdio.h>   // for printf
#include <stdlib.h>  // for calloc

#include "ConvexQP.h"        // IWYU pragma: keep
#include "NumericsMatrix.h"  // for NM_gemv, NM_tgemv
#include "NumericsVector.h"  // for NV_display
#include "SiconosBlas.h"     // for cblas_dcopy, cblas_daxpy, cblas_dnrm2
#include "SolverOptions.h"   // IWYU pragma: keep
#include "numerics_errors.h"
#include "numerics_verbose.h"
/* #define DEBUG_NOCOLOR */
/* #define DEBUG_STDOUT */
/* #define DEBUG_MESSAGES */
#include "siconos_debug.h"  // for DEBUG_EXPR, DEBUG_PRINTF

int convexQP_compute_error_reduced(ConvexQP* problem, double* z, double* w, double tolerance,
                                   SolverOptions* options, double norm, double* error) {
  CHECK_NULL(problem);
  CHECK_NULL(z);
  CHECK_NULL(w);
  CHECK_NULL(error);

  int incx = 1;
  int n = problem->size;

  *error = 0.;
  if (!options->dWork) {
    options->dWork = NV_calloc(2 * n);
  }
  double* ztmp = options->dWork;
  double* wtmp = &(options->dWork[n]);

  /* q --> w */
  NV_copy(n, problem->q, w);

  /* M z + q --> w */
  NM_gemv(1.0, problem->M, z, 1.0, w);
  DEBUG_EXPR(NV_display(w, n));
  DEBUG_EXPR(NM_display(problem->M));
  NV_copy(n, z, ztmp);
  NV_axpy(n, -1.0, w, ztmp);
  DEBUG_EXPR(NV_display(w, n));
  problem->ProjectionOnC(problem, ztmp, wtmp);

  NV_axpy(n, -1.0, z, wtmp);
  *error = cblas_dnrm2(n, wtmp, incx);

  /* Computes error */
  if (fabs(norm) > DBL_EPSILON) *error /= norm;

  DEBUG_PRINTF("error = %e\n", *error);
  if (*error > tolerance) {
    numerics_printf_verbose(
        2, " Numerics - convexQP_compute_error: error = %g > tolerance = %g.\n", *error,
        tolerance);
    return 1;
  } else
    return 0;
}

int convexQP_compute_error(ConvexQP* problem, double* z, double* xi, double* w, double* u,
                           double tolerance, double scaling, SolverOptions* options,
                           double norm_q, double norm_b, double* error) {
  DEBUG_BEGIN("convexQP_compute_error(...)\n");
  CHECK_NULL(problem);
  CHECK_NULL(z);
  CHECK_NULL(u);
  CHECK_NULL(xi);
  CHECK_NULL(error);

  int incx = 1;
  size_t n = (size_t)problem->size;
  size_t m = (size_t)problem->m;

  DEBUG_PRINTF("scaling= %12.8e\n", scaling);
  DEBUG_PRINTF("norm_b = %12.8e\n", norm_b);
  DEBUG_PRINTF("norm_q = %12.8e\n", norm_q);

  double norm_xi = NV_nrm2((int)m, xi);
  DEBUG_PRINTF("norm of xi %e\n", norm_xi);
  double norm_u = NV_nrm2((int)m, u);
  DEBUG_PRINTF("norm of u %e\n", norm_u);
  DEBUG_PRINTF("norm of z  %e\n", NV_nrm2(n, z));

  double tmp = 0.0;

  *error = 0.;

  if (!options->dWork || options->dWorkSize < 2 * m + n) {
    if (options->dWork) free(options->dWork);
    options->dWork = NV_calloc(2 * n);
    options->dWorkSize = 2 * m + n;
  }

  double* tmp_m = options->dWork;
  double* tmp_m1 = &(options->dWork[m]);

  double* tmp_n = &(options->dWork[m + m]);

  /****************************************/
  /* error in Mz + q - rho A^T xi =0      */
  /****************************************/

  /* q --> w */
  NV_copy((int)n, problem->q, w);

  /* M z + q --> w */
  NM_gemv(1.0, problem->M, z, 0.0, w);
  double norm_Mz = NV_nrm2((int)n, w);
  DEBUG_PRINTF("norm of Mz %e\n", norm_Mz);
  NV_axpy((int)n, 1.0, problem->q, w);

  /* Check that w= A^T xi */
  if (!problem->A) {
    NV_axpy((int)n, scaling, xi, tmp_n);
  } else {
    NM_tgemv(scaling, problem->A, xi, 0.0, tmp_n);
  }
  double norm_rhoATxi = NV_nrm2((int)n, tmp_n);
  DEBUG_PRINTF("norm of rhoATxi %e, ATxi = %e \n", norm_rhoATxi, norm_rhoATxi / scaling);

  NV_axpy((int)n, -1.0, w, tmp_n);
  *error = cblas_dnrm2((blasint)n, tmp_n, incx);
  DEBUG_PRINTF("absolute error of Mz + q - rho A^T xi  = %e\n", *error);

  double relative_scaling = fmax(norm_q, fmax(norm_Mz, norm_rhoATxi));
  if (fabs(relative_scaling) > DBL_EPSILON) *error = *error / relative_scaling;
  DEBUG_PRINTF("relatice error of Mz + q - rho A^T xi  = %e\n", *error);

  /****************************************/
  /* error in u = A z + b                 */
  /****************************************/

  if (!problem->A) {
    NV_copy((int)n, z, tmp_m);
  } else {
    /* A z + b --> u */
    NM_gemv(1.0, problem->A, z, 0.0, tmp_m);
  }
  double norm_Az = NV_nrm2((int)m, tmp_m);
  /* b --> u */
  NV_axpy((int)m, 1.0, problem->b, tmp_m);

  NV_axpy((int)m, -1.0, u, tmp_m);
  tmp = cblas_dnrm2((blasint)m, tmp_m, incx);
  DEBUG_PRINTF("absolute error of u = A z + b  %e\n", tmp);

  relative_scaling = fmax(norm_b, norm_Az);
  if (fabs(relative_scaling) > DBL_EPSILON) tmp = tmp / relative_scaling;

  DEBUG_PRINTF("relative error of u = A z + b  %e\n", tmp);
  *error += tmp;

  /****************************************/
  /* error in  - xi \in \partial \Psi_C(u)*/
  /****************************************/

  /* Check that - xi \in \partial \Psi_C(u) */
  NV_copy((int)m, u, tmp_m);
  NV_axpy((int)m, -1.0, xi, tmp_m);

  problem->ProjectionOnC(problem, tmp_m, tmp_m1);

  NV_axpy((int)m, -1.0, u, tmp_m1);

  tmp = cblas_dnrm2((blasint)m, tmp_m1, incx);
  DEBUG_PRINTF("absolute error in complementarity= %e\n", tmp);

  relative_scaling = fmax(norm_u, norm_xi);
  if (fabs(relative_scaling) > DBL_EPSILON) tmp = tmp / relative_scaling;
  DEBUG_PRINTF("relative error in complementarity= %e\n", tmp);

  *error += tmp;
  DEBUG_PRINTF("error = %e\n", *error);

  if (*error > tolerance) {
    if (verbose > 1)
      printf(" Numerics - convexQP_compute_error: error = %g > tolerance = %g.\n", *error,
             tolerance);
    DEBUG_END("convexQP_compute_error(...)\n");
    return 1;
  } else {
    DEBUG_END("convexQP_compute_error(...)\n");
    return 0;
  }
}
