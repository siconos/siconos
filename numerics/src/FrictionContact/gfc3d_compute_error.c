// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "gfc3d_compute_error.h"

#include <float.h>   // for DBL_EPSILON
#include <math.h>    // for fabs, sqrt
#include <stdlib.h>  // for NULL, calloc

#include "GlobalFrictionContactProblem.h"  // IWYU pragma: keep
#include "NumericsMatrix.h"                // for NM_gemv, NM_tgemv, Numeric...
#include "NumericsVector.h"                // for NV_alloc, NV_memcpy...
#include "SiconosBlas.h"                   // for cblas_dcopy, cblas_dnrm2
#include "SolverOptions.h"                 // IWYU pragma: keep
#include "error_computation.h"             // for error_compute_alloc_pair
#include "fc3d_compute_error.h"            // for fc3d_unitary_compute_and_a...
#include "friction_error_toolkit.h"        // for friction_error_toolkit_...
#include "gfc3d_ipm_tools.h"               // for gfc3d_compute_error_r
#include "numerics_errors.h"
#include "numerics_verbose.h"
#include "projection_soc.h"
#include "sanitizer.h"  // for cblas_dcopy_msan
/* #define DEBUG_NOCOLOR */
/* #define DEBUG_STDOUT */
/* #define DEBUG_MESSAGES */
#include "siconos_debug.h"

#define MIN_RELATIVE_SCALING sqrt(DBL_EPSILON)

/* complementarity part of gfc3d_compute_error(): u = H^T v + b recomputed, natural map
   error scaled by the reference of the reduced problem */
int gfc3d_compute_error_complementarity(GlobalFrictionContactProblem* problem,
                                        double* reaction, double* velocity,
                                        double* globalVelocity, SolverOptions* options,
                                        double* error) {
  const int nc = problem->numberOfContacts;
  const int m = 3 * nc;
  NumericsMatrix* H = problem->H;
  double* mu = problem->mu;
  double error_complementarity = 0.0;

  /* Checks inputs */
  if (reaction == NULL || velocity == NULL)
    return numerics_error("gfc3d_compute_error_complementarity", "null input");

  /* we re-compute local velocity */
  /* the error in the equation u = H^T v +b is then accurate at the machine precision */

  /* u = H^T v + b and the reference of the reduced problem for the scale of the error:
     |H^T v - H^T M^{-1} q| + |H^T M^{-1} q + b| (= |W r| + |q_W| at equilibrium) */
  /* u_ref, then H^T M^{-1} q and rho as work arrays when no cache is open */
  double* velocity_ref = NV_alloc(2 * m + nc + 1);
  if (!velocity_ref) return numerics_error("gfc3d_compute_error_complementarity", "bad alloc");
  const double* Hq = (nc > 0) ? globalFrictionContact_compute_error_Hq_cached(options, problem,
                                                                              velocity_ref + m)
                              : NULL;
  friction_error_toolkit_local_velocity_with_reduced_reference(H, problem->b, globalVelocity,
                                                               Hq, m, velocity, velocity_ref);
  DEBUG_PRINTF("norm of velocity %e\n", NV_nrm2(m, velocity));

  const NaturalMapErrorScaling defaults = {SICONOS_FRICTION_3D_SCALING_EUCLIDEAN,
                                           SICONOS_FRICTION_3D_SCALING_SCOPE_PER_CONE,
                                           SICONOS_FRICTION_3D_SCALING_REDUCTION_MIXED,
                                           1.0,
                                           NATURAL_MAP_ERROR_RHO_BLOCK,
                                           0.0};
  NaturalMapErrorScaling sc = natural_map_error_scaling(options, defaults);
  double* comp_work = NULL;
  double* comp_tmp = NULL;
  if (error_compute_alloc_pair((size_t)nc, (size_t)m, &comp_work, &comp_tmp)) {
    free(velocity_ref);
    return numerics_error("gfc3d_compute_error_complementarity", "bad alloc");
  }
  const double* rho = globalFrictionContact_compute_error_rho_cached(
      options, problem, sc.rho_mode, velocity_ref + 2 * m);
  error_complementarity = fc3d_compute_complementarity_error(
      nc, reaction, velocity, velocity_ref, rho, mu, &sc, comp_work, comp_tmp);
  free(comp_work);
  free(comp_tmp);
  free(velocity_ref);

  *error = error_complementarity;
  return 0;
}

int gfc3d_compute_error(GlobalFrictionContactProblem* problem, double* reaction,
                        double* velocity, double* globalVelocity, double tolerance,
                        SolverOptions* options, double norm_q, double norm_b,
                        double* restrict error)

{
  DEBUG_BEGIN("gfc3d_compute_error(...)\n");
  /* Input validation using standardized macros */
  CHECK_NULL(problem);
  CHECK_NULL(reaction);
  CHECK_NULL(velocity);
  CHECK_NULL(globalVelocity);
  CHECK_NULL(error);
  CHECK_MATRIX(problem->M);
  CHECK_MATRIX(problem->H);
  CHECK_NULL(problem->q);
  CHECK_NULL(problem->mu);

  /* Computes error = dnorm2( GlobalVelocity -M^-1( q + H reaction)*/
  int nc = problem->numberOfContacts;
  size_t n = (size_t)problem->M->size0;
  double* q = problem->q;

  DEBUG_PRINTF("norm_b = %12.8e\n", norm_b);
  DEBUG_PRINTF("norm_q = %12.8e\n", norm_q);
  DEBUG_PRINTF("norm of reaction %e\n", NV_nrm2(3 * nc, reaction));
  DEBUG_PRINTF("norm of global velocity  %e\n", NV_nrm2(n, globalVelocity));

  /* DEBUG_EXPR(NV_display(globalVelocity,n)); */
  /* DEBUG_EXPR(NV_display(reaction,m)); */
  /* DEBUG_EXPR(NV_display(velocity,m)); */

  NumericsMatrix* H = problem->H;
  NumericsMatrix* M = problem->M;

  if (!options->dWork || options->dWorkSize < 2 * n) {
    double* p = (double*)realloc(options->dWork, 2 * n * sizeof(double));
    if (!p) {
      numerics_error_log("gfc3d_compute_error", "bad alloc");
      return 0;
    }
    options->dWork = p;
    options->dWorkSize = 2 * n;
  }
  double* tmp = options->dWork;
  double* tmp_1 = &options->dWork[n];

  double norm_Hr = 0.0, norm_Mv = 0.0;
  *error = friction_error_toolkit_global_primal_residual(
      M, H, q, reaction, globalVelocity, n, nc > 0, tmp, tmp_1, &norm_Hr, &norm_Mv);
  DEBUG_PRINTF("norm of H r %e\n", norm_Hr);
  DEBUG_PRINTF("norm of M v %e\n", norm_Mv);

  double relative_scaling = fmax(norm_q, fmax(norm_Mv, norm_Hr));
  DEBUG_PRINTF("absolute error  of -M v + H R + q = %e\n", *error);
  if (fabs(relative_scaling) > MIN_RELATIVE_SCALING) *error = *error / relative_scaling;

  DEBUG_PRINTF("relative error  of -M v + H R + q = %e\n", *error);

  /* CHECK_RETURN(!NM_gesv_expert(problem->M, globalVelocity, NM_KEEP_FACTORS)); */

  double error_complementarity = 0.0;
  if (gfc3d_compute_error_complementarity(problem, reaction, velocity, globalVelocity, options,
                                          &error_complementarity))
    return numerics_error("gfc3d_compute_error", "complementarity error failed");

  DEBUG_PRINTF("scaled error in complementarity= %e\n", error_complementarity);

  *error += error_complementarity;
  DEBUG_PRINTF("relative error = %e\n", *error);
  if (*error > tolerance) {
    DEBUG_END("gfc3d_compute_error(...)\n");
    return 1;
  } else {
    DEBUG_END("gfc3d_compute_error(...)\n");
    return 0;
  }
}

int gfc3d_compute_error_r(GlobalFrictionContactProblem* problem, double* reaction,
                          double* velocity, double* globalVelocity, double tolerance,
                          SolverOptions* options, double norm_q, double norm_b,
                          double* restrict error)

{
  DEBUG_BEGIN("gfc3d_compute_error(...)\n");
  /* Checks inputs */
  if (problem == NULL || globalVelocity == NULL)
    return numerics_error("gfc3d_compute_error", "null input");

  /* Computes error = dnorm2( GlobalVelocity -M^-1( q + H reaction)*/
  int nc = problem->numberOfContacts;
  int m = nc * 3;
  size_t n = (size_t)problem->M->size0;
  double* mu = problem->mu;
  double* q = problem->q;

  DEBUG_PRINTF("norm_b = %12.8e\n", norm_b);
  DEBUG_PRINTF("norm_q = %12.8e\n", norm_q);
  double norm_r = NV_nrm2(m, reaction);
  DEBUG_PRINTF("norm of reaction %e\n", NV_nrm2(m, reaction));
  DEBUG_PRINTF("norm of global velocity  %e\n", NV_nrm2(n, globalVelocity));

  /* DEBUG_EXPR(NV_display(globalVelocity,n)); */
  /* DEBUG_EXPR(NV_display(reaction,m)); */
  /* DEBUG_EXPR(NV_display(velocity,m)); */

  NumericsMatrix* H = problem->H;
  NumericsMatrix* M = problem->M;

  if (!options->dWork || options->dWorkSize < 2 * n) {
    double* p = (double*)realloc(options->dWork, 2 * n * sizeof(double));
    if (!p) {
      return numerics_error("gfc3d_compute_error_r", "bad alloc");
    }
    options->dWork = p;
    options->dWorkSize = 2 * n;
  }
  double* tmp = options->dWork;
  double* tmp_1 = &options->dWork[n];

  cblas_dcopy_msan((int)n, q, 1, tmp, 1);
  // if(nc >0)
  // {
  //   NM_gemv(1.0, H, reaction, 0.0, tmp);
  // }
  // double norm_Hr = NV_nrm2(n, tmp);
  // DEBUG_PRINTF("norm of H r %e\n", norm_Hr);

  // NV_axpy(n, 1.0, tmp, tmp_1);

  // NM_gemv(-1.0, M, globalVelocity, 0.0, tmp);
  // double norm_Mv = NV_nrm2(n, tmp);
  // DEBUG_PRINTF("norm of M v %e\n", norm_Mv);

  // NV_axpy(n, 1.0, tmp, tmp_1);

  double relative_scaling;
  *error = 0;
  // *error = NV_nrm2(n, tmp_1);
  // DEBUG_PRINTF("absolute error  of -M v + H R + q = %e\n", *error);
  // if(fabs(relative_scaling) > MIN_RELATIVE_SCALING)
  //   *error = *error/relative_scaling;

  // DEBUG_PRINTF("relative error  of -M v + H R + q = %e\n", *error);

  /* CHECK_RETURN(!NM_gesv_expert(problem->M, globalVelocity, NM_KEEP_FACTORS)); */

  double error_complementarity = 0.0;

  /* Checks inputs */
  if (reaction == NULL || velocity == NULL)
    return numerics_error("gfc3d_compute_error", "null input");

  /* we re-compute local velocity */
  /* the error in the equation u = H^T v +b is then accurate at the machine precision */

  friction_error_toolkit_recompute_local_velocity(H, problem->b, globalVelocity, m, velocity);
  double norm_u = NV_nrm2(m, velocity);
  DEBUG_PRINTF("norm of velocity %e\n", norm_u);

  double worktmp[3];
  for (int ic = 0; ic < nc; ic++) {
    fc3d_unitary_compute_and_add_error(&reaction[ic * 3], &velocity[ic * 3], mu[ic],
                                       &error_complementarity, worktmp);
  }

  error_complementarity = sqrt(error_complementarity);

  DEBUG_PRINTF("absolute error in complementarity= %e\n", error_complementarity);

  int info_cholesky = NM_Cholesky_solve(NM_preserve(M), tmp, 1);
  if (info_cholesky) {
    numerics_error_log("gfc3d_compute_error_r", "NM_Cholesky_solve failed, we switch to LU");
    int info_lu = NM_LU_solve(NM_preserve(M), tmp, 1);
    if (info_lu) {
      numerics_error_log("gfc3d_compute_error_r", "NM_LU_solve failed");
    }
  }

  friction_error_toolkit_recompute_local_velocity(H, problem->b, tmp, m, tmp_1);
  double norm_q_local = NV_nrm2(m, tmp_1);

  // relative_scaling = fmax(norm_u, norm_r);
  relative_scaling = fmax(fmax(norm_u, norm_r), norm_q_local);
  if (fabs(relative_scaling) > MIN_RELATIVE_SCALING)
    error_complementarity = error_complementarity / relative_scaling;
  DEBUG_PRINTF("relative error in complementarity= %e\n", error_complementarity);

  *error += error_complementarity;
  DEBUG_PRINTF("relative error = %e\n", *error);
  if (*error > tolerance) {
    DEBUG_END("gfc3d_compute_error(...)\n");
    return 1;
  } else {
    DEBUG_END("gfc3d_compute_error(...)\n");
    return 0;
  }
}

int gfc3d_compute_error_norm_infinity_conic(GlobalFrictionContactProblem* problem,
                                            double* reaction, double* velocity,
                                            double* globalVelocity, double tolerance,
                                            SolverOptions* options, double norm_q,
                                            double norm_b, double* restrict error)

{
  /* Checks inputs */
  if (problem == NULL || globalVelocity == NULL || reaction == NULL)
    return numerics_error("gfc3d_compute_error_norm_infinity_conic", "null input");

  /* Computes error = dnorm2( GlobalVelocity -M^-1( q + H reaction)*/
  int nc = problem->numberOfContacts;
  int m = nc * 3;
  // size_t n = problem->M->size0;
  double* mu = problem->mu;
  // double* q = problem->q;
  double error_unitary = 0.;

  /* we re-compute local velocity */
  /* the error in the equation u = H^T v +b is then accurate at the machine precision */
  friction_error_toolkit_recompute_local_velocity(problem->H, problem->b, globalVelocity, m,
                                                  velocity);

  *error = 0.;
  double worktmp[3];
  for (int ic = 0; ic < nc; ic++) {
    fc3d_unitary_compute_and_add_error(&reaction[ic * 3], &velocity[ic * 3], mu[ic],
                                       &error_unitary, worktmp);
    *error = fmax(*error, error_unitary);
  }
  *error = sqrt(*error);

  if (*error > tolerance) {
    return 1;
  } else {
    return 0;
  }
}

static inline void fc3d_unitary_compute_and_add_error_convex(double* restrict r,
                                                             double* restrict u, double mu,
                                                             double* restrict error,
                                                             double* worktmp) {
  // double normUT;
  // double worktmp[3];

  /* Compute the modified local velocity */
  /* worktmp[0] = r[0] - u[0] - mu *  hypot(u[1], u[2]); */
  worktmp[0] = r[0] - u[0];
  worktmp[1] = r[1] - u[1];
  worktmp[2] = r[2] - u[2];
  soc_projection_3d(worktmp, mu);
  worktmp[0] = r[0] - worktmp[0];
  worktmp[1] = r[1] - worktmp[1];
  worktmp[2] = r[2] - worktmp[2];
  *error += worktmp[0] * worktmp[0] + worktmp[1] * worktmp[1] + worktmp[2] * worktmp[2];
}
int gfc3d_compute_error_convex(GlobalFrictionContactProblem* problem, double* reaction,
                               double* velocity, double* globalVelocity, double tolerance,
                               SolverOptions* options, double norm_q, double norm_b,
                               double* restrict error)

{
  DEBUG_BEGIN("gfc3d_compute_error_convex(...)\n");
  /* Checks inputs */
  if (problem == NULL || globalVelocity == NULL)
    return numerics_error("gfc3d_compute_error", "null input");

  /* Computes error = dnorm2( GlobalVelocity -M^-1( q + H reaction)*/
  int nc = problem->numberOfContacts;
  int m = nc * 3;
  int n = (int)problem->M->size0;
  double* mu = problem->mu;
  double* q = problem->q;

  DEBUG_PRINTF("norm_b = %12.8e\n", norm_b);
  DEBUG_PRINTF("norm_q = %12.8e\n", norm_q);
  double norm_r = NV_nrm2(m, reaction);
  DEBUG_PRINTF("norm of reaction %e\n", NV_nrm2(m, reaction));
  DEBUG_PRINTF("norm of global velocity  %e\n", NV_nrm2(n, globalVelocity));

  /* DEBUG_EXPR(NV_display(globalVelocity,n)); */
  /* DEBUG_EXPR(NV_display(reaction,m)); */
  /* DEBUG_EXPR(NV_display(velocity,m)); */

  NumericsMatrix* H = problem->H;
  NumericsMatrix* M = problem->M;

  size_t d_work_size = 2 * n > m ? (size_t)(2 * n) : (size_t)m;
  if (!options->dWork || options->dWorkSize < d_work_size) {
    double* p = (double*)realloc(options->dWork, d_work_size * sizeof(double));
    if (!p) {
      return numerics_error("gfc3d_compute_error_convex", "bad alloc");
    }
    options->dWork = p;
    options->dWorkSize = d_work_size;
  }

  double* tmp = options->dWork;
  double* tmp_1 = &options->dWork[n];

  double norm_Hr = 0.0, norm_Mv = 0.0;
  *error = friction_error_toolkit_global_primal_residual(
      M, H, q, reaction, globalVelocity, (size_t)n, nc > 0, tmp, tmp_1, &norm_Hr, &norm_Mv);
  DEBUG_PRINTF("norm of H r %e\n", norm_Hr);
  DEBUG_PRINTF("norm of M v %e\n", norm_Mv);

  double relative_scaling = fmax(norm_q, fmax(norm_Mv, norm_Hr));
  DEBUG_PRINTF("absolute error  of -M v + H R + q = %e\n", *error);
  if (fabs(relative_scaling) > MIN_RELATIVE_SCALING) *error = *error / relative_scaling;

  DEBUG_PRINTF("relative error  of -M v + H R + q = %e\n", *error);
  // printf("relative error  of -M v + H R + q = %e\n", *error);
  /* CHECK_RETURN(!NM_gesv_expert(problem->M, globalVelocity, NM_KEEP_FACTORS)); */

  double error_complementarity = 0.0;

  /* Checks inputs */
  if (reaction == NULL || velocity == NULL)
    return numerics_error("gfc3d_compute_error", "null input");

  /* we re-compute local velocity */
  /* the error in the equation u = H^T v +b is then accurate at the machine precision */

  /* NV_copy(m, problem->b, velocity); */
  /* NM_tgemv(1, H, globalVelocity, 1.0, velocity); */
  /* double norm_u = NV_nrm2(m, velocity); */
  /* DEBUG_PRINTF("norm of velocity %e\n", norm_u); */

  /* computation of the relative feasibility error = relative norm of the primal residual*/
  /* |H*v+w-u|/max{|H*v|, |w|, |u|}*/
  double* primal_residual = tmp;
  NM_tgemv(1, H, globalVelocity, 0.0, primal_residual);
  double norm_Hv = NV_nrm2(m, primal_residual);
  DEBUG_PRINTF(" norm_Hv  =  %e\n", norm_Hv);

  NV_axpy(m, 1.0, problem->b, primal_residual);
  NV_axpy(m, -1.0, velocity, primal_residual);
  double norm_w = NV_nrm2(m, problem->b);
  double norm_u = NV_nrm2(m, velocity);
  DEBUG_PRINTF(" norm_u  = %e, norm_b  = %e\n", norm_u, norm_b);

  relative_scaling = fmax(norm_Hv, fmax(norm_w, norm_u));
  double norm_primal_residual = NV_nrm2(m, primal_residual);

  DEBUG_PRINTF(" norm primal_residual  = %e\n", norm_primal_residual);
  DEBUG_PRINTF(" relative scaling   = %e\n", relative_scaling);
  if (fabs(relative_scaling) > MIN_RELATIVE_SCALING) {
    DEBUG_PRINT(" compute relative error\n");
    *error += norm_primal_residual / relative_scaling;
  } else
    *error += norm_primal_residual;

  DEBUG_PRINTF(" error with primal_residual  = %e\n", *error);

  double worktmp[3];
  for (int ic = 0; ic < nc; ic++) {
    fc3d_unitary_compute_and_add_error_convex(&reaction[ic * 3], &velocity[ic * 3], mu[ic],
                                              &error_complementarity, worktmp);
  }

  error_complementarity = sqrt(error_complementarity);

  //  error_complementarity = NV_dot(m, velocity, reaction)/m;

  DEBUG_PRINTF("absolute error in complementarity= %e\n", error_complementarity);

  relative_scaling = fmax(norm_u, norm_r);
  // relative_scaling = fmax(1.0, relative_scaling);
  if (fabs(relative_scaling) > MIN_RELATIVE_SCALING)
    error_complementarity = error_complementarity / relative_scaling;
  DEBUG_PRINTF("relative error in complementarity= %e\n", error_complementarity);

  *error += error_complementarity;

  DEBUG_PRINTF("relative error = %e\n", *error);
  numerics_printf_verbose(1, "---- GFC3D - Compute Error Convex case");
  if (*error > tolerance)

  {
    DEBUG_END("gfc3d_compute_error_convex(...)\n");
    return 1;
  } else {
    DEBUG_END("gfc3d_compute_error_convex(...)\n");
    return 0;
  }
}
