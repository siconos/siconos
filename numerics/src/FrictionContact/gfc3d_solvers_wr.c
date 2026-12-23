// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include <assert.h>  // for assert
#include <stdio.h>   // for printf, fclose, fopen
#include <stdlib.h>  // for malloc, free, exit

#include "FrictionContactProblem.h"  // for FrictionContactProblem
#include "FrictionContact_options.h"
#include "GlobalFrictionContactProblem.h"  // for GlobalFrictionContac...
#include "NumericsFwd.h"                   // for NumericsMatrix, Fric...
#include "NumericsVector.h"
#include "SiconosBlas.h"                         // for cblas_dcopy, cblas_d...
#include "SolverOptions.h"                       // for SICONOS_DPARAM_TOL
#include "fc3d_Solvers.h"                        // for fc3d_DeSaxceFixedPoint
#include "fc3d_nonsmooth_Newton_AlartCurnier.h"  // for fc3d_nonsmooth_Newto...
#include "gfc3d_Solvers.h"                       // for gfc3d_DeSaxceFixedPo...
#include "gfc3d_compute_error.h"
#include "natural_map_error.h"
#include "numerics_errors.h"
#include "numerics_verbose.h"
/* Solver registration system */
#include "numerics_errors.h"
#include "solver_registry.h"

/* #define DEBUG_MESSAGES */
/* #define DEBUG_STDOUT */

#include <float.h>
#include <string.h>
#include <time.h>

#include "fc3d_nsgs_acceleration.h"  // for fc3d_nsgs_acceleration_resolve_auto
#include "gfc3d_ipm_tools.h"         // for primalResidual, dualResidual ...
#include "siconos_debug.h"           // for DEBUG_EXPR, DEBUG_P...

#pragma GCC diagnostic ignored "-Wmissing-prototypes"

/* The reduction gives q_W = H^T M^{-1} q + b: H^T M^{-1} q is the reference of the error
   (globalFrictionContact_compute_error_Hq_cached()), stored in the cache of the options so
   that gfc3d_compute_error() does not factorize M again. Taken right after the reduction and
   stored just before the error: the fc3d solver works with the same options (and cache). */
static double* gfc3d_wr_reference(GlobalFrictionContactProblem* problem,
                                  FrictionContactProblem* reduced) {
  if (!reduced || !reduced->q) return NULL;
  const int m = problem->H->size1;
  double* Hq = NV_alloc(m);
  if (!Hq) return NULL;
  for (int i = 0; i < m; i++) Hq[i] = reduced->q[i] - problem->b[i];
  return Hq;
}

static void gfc3d_wr_store_reference(GlobalFrictionContactProblem* problem,
                                     SolverOptions* options, double* Hq) {
  if (!Hq) return;
  natural_map_error_cache_store_reference(options, problem->M, problem->H, problem->q,
                                          problem->H->size1, Hq);
  free(Hq);
}

void gfc3d_nsgs_wr(GlobalFrictionContactProblem* problem, double* reaction, double* velocity,
                   double* globalVelocity, int* info, SolverOptions* options) {
  /* verbose = 1; */

  DEBUG_BEGIN("gfc3d_nsgs_wr\n");
  NumericsMatrix* H = problem->H;
  // We compute only if the local problem has contacts
  DEBUG_PRINTF("Number of contacts = %i \n", H->size1 / 3);
  if (H->size1 > 0) {
    // Reformulation
    numerics_printf_verbose(1,
                            "Reformulation info a reduced problem onto local variables ...\n");
    GlobalFrictionContactFactors* factors = NULL;
    FrictionContactProblem* reduced_problem =
        globalFrictionContact_reduce_to_FrictionContact_with_factors(problem, &factors);
    double* Hq = gfc3d_wr_reference(problem, reduced_problem);

    DEBUG_EXPR(frictionContactProblem_display(reduced_problem););
    if (verbose) {
      printf("Call to the fc3d solver ...\n");
    }
    // call nsgs solver for the local problem
    // long clk_tck = CLOCKS_PER_SEC;
    // clock_t t1 = clock();
    /* AUTO acceleration: Nesterov on rigid bodies only */
    const int acceleration =
        fc3d_nsgs_acceleration_resolve_auto(options, gfc3d_rigid_bodies_mass(problem->M));
    fc3d_nsgs(reduced_problem, reaction, velocity, info, options);
    options->iparam[SICONOS_FRICTION_3D_NSGS_IPARAM_ACCELERATION] = acceleration;
    // clock_t t2 = clock();
    // printf("\nTIME = %10.4f\n", (double)(t2 - t1) / (double)clk_tck);

    // // printf("\n\n Compute v of NSGS: \n");
    // FILE *sol_file = fopen("sol_data.res", "r");
    // for (int i=0; i < problem->numberOfContacts*3; i++)
    // {
    //   fscanf(sol_file, "%lf ", reaction+i);
    // }
    // fscanf(sol_file, "\n");
    // fclose(sol_file);

    globalFrictionContact_computeGlobalVelocity_with_factors(problem, factors, reaction,
                                                             globalVelocity);

    // printf("\n\nNSGS v = "); printBlockVec(globalVelocity, problem->M->size0, 3, 0);
    // printf("\n\n");

    /* Number of contacts */
    int nc = problem->numberOfContacts;
    /* Dimension of the problem */
    int m = 3 * nc;
    int n = problem->M->size0;
    double norm_q = NV_nrm2(n, problem->q);
    double norm_b = NV_nrm2(m, problem->b);
    double error;

    gfc3d_wr_store_reference(problem, options, Hq);
    gfc3d_compute_error(problem, reaction, velocity, globalVelocity,
                        options->dparam[SICONOS_DPARAM_TOL], options, norm_q, norm_b, &error);
    options->dparam[SICONOS_DPARAM_RESIDU] = error;

    frictionContactProblem_free(reduced_problem);
    globalFrictionContact_factors_free(factors);
  } else {
    globalFrictionContact_computeGlobalVelocity(problem, reaction, globalVelocity);
    *info = 0;
  }
  DEBUG_END("gfc3d_nsgs_wr\n");
}

REGISTER_SOLVER_3VAR(SICONOS_GLOBAL_FRICTION_3D_NSGS_WR, "GFC3D_NSGS_WR",
                     "Non-smooth Gauss-Seidel for Global 3D Friction Contact with reduction",
                     NULL, NULL, NULL, NULL, /* error function */
                     fc3d_nsgs_set_default,  /* set_default */
                     10000,                  /* default_max_iter */
                     1e-4,                   /* default_tol */
                     0 /* is_local_solver */);

void gfc3d_admm_wr(GlobalFrictionContactProblem* problem, double* reaction, double* velocity,
                   double* globalVelocity, int* info, SolverOptions* options) {
  DEBUG_BEGIN("gfc3d_admm_wr\n");
  NumericsMatrix* H = problem->H;
  // We compute only if the local problem has contacts
  DEBUG_PRINTF("Number of contacts = %i \n", H->size1 / 3);
  if (H->size1 > 0) {
    // Reformulation

    numerics_printf_verbose(1,
                            "Reformulation info a reduced problem onto local variables ...\n");
    GlobalFrictionContactFactors* factors = NULL;
    FrictionContactProblem* reduced_problem =
        globalFrictionContact_reduce_to_FrictionContact_with_factors(problem, &factors);
    double* Hq = gfc3d_wr_reference(problem, reduced_problem);
    DEBUG_EXPR(frictionContactProblem_display(reduced_problem););

    if (verbose) {
      printf("Call to the fc3d solver ...\n");
    }
    fc3d_admm(reduced_problem, reaction, velocity, info, options);
    globalFrictionContact_computeGlobalVelocity_with_factors(problem, factors, reaction,
                                                             globalVelocity);
    /* Number of contacts */
    int nc = problem->numberOfContacts;
    /* Dimension of the problem */
    int m = 3 * nc;
    int n = problem->M->size0;
    double norm_q = NV_nrm2(n, problem->q);
    double norm_b = NV_nrm2(m, problem->b);
    double error;

    gfc3d_wr_store_reference(problem, options, Hq);
    gfc3d_compute_error(problem, reaction, velocity, globalVelocity,
                        options->dparam[SICONOS_DPARAM_TOL], options, norm_q, norm_b, &error);
    options->dparam[SICONOS_DPARAM_RESIDU] = error;
    frictionContactProblem_free(reduced_problem);
    globalFrictionContact_factors_free(factors);
  } else {
    globalFrictionContact_computeGlobalVelocity(problem, reaction, globalVelocity);
    *info = 0;
  }
  DEBUG_END("gfc3d_admm_wr\n");
}
REGISTER_SOLVER_3VAR(SICONOS_GLOBAL_FRICTION_3D_ADMM_WR, "GFC3D_ADMM_WR",
                     "ADMM for Global 3D Friction Contact with reduction", NULL, NULL, NULL,
                     NULL,                  /* error function */
                     fc3d_admm_set_default, /* set_default */
                     1000,                  /* default_max_iter */
                     1e-4,                  /* default_tol */
                     0 /* is_local_solver */);

void gfc3d_apgd_wr(GlobalFrictionContactProblem* problem, double* reaction, double* velocity,
                   double* globalVelocity, int* info, SolverOptions* options) {
  DEBUG_BEGIN("gfc3d_apgd_wr\n");
  NumericsMatrix* H = problem->H;
  // We compute only if the local problem has contacts
  DEBUG_PRINTF("Number of contacts = %i \n", H->size1 / 3);
  if (H->size1 > 0) {
    // Reformulation

    numerics_printf_verbose(1,
                            "Reformulation info a reduced problem onto local variables ...\n");
    GlobalFrictionContactFactors* factors = NULL;
    FrictionContactProblem* reduced_problem =
        globalFrictionContact_reduce_to_FrictionContact_with_factors(problem, &factors);
    double* Hq = gfc3d_wr_reference(problem, reduced_problem);
    DEBUG_EXPR(frictionContactProblem_display(reduced_problem););

    if (verbose) {
      printf("Call to the fc3d solver ...\n");
    }
    fc3d_apgd(reduced_problem, reaction, velocity, info, options);
    globalFrictionContact_computeGlobalVelocity_with_factors(problem, factors, reaction,
                                                             globalVelocity);
    /* Number of contacts */
    int nc = problem->numberOfContacts;
    /* Dimension of the problem */
    int m = 3 * nc;
    int n = problem->M->size0;
    double norm_q = NV_nrm2(n, problem->q);
    double norm_b = NV_nrm2(m, problem->b);
    double error;

    gfc3d_wr_store_reference(problem, options, Hq);
    gfc3d_compute_error(problem, reaction, velocity, globalVelocity,
                        options->dparam[SICONOS_DPARAM_TOL], options, norm_q, norm_b, &error);
    options->dparam[SICONOS_DPARAM_RESIDU] = error;
    frictionContactProblem_free(reduced_problem);
    globalFrictionContact_factors_free(factors);
  } else {
    globalFrictionContact_computeGlobalVelocity(problem, reaction, globalVelocity);
    *info = 0;
  }
  DEBUG_END("gfc3d_apgd_wr\n");
}
REGISTER_SOLVER_3VAR(SICONOS_GLOBAL_FRICTION_3D_APGD_WR, "GFC3D_APGD_WR",
                     "APGD for Global 3D Friction Contact with reduction", NULL, NULL, NULL,
                     NULL,                  /* error function */
                     fc3d_apgd_set_default, /* set_default */
                     20000,                 /* default_max_iter */
                     1e-6,                  /* default_tol */
                     0 /* is_local_solver */);

void gfc3d_nonsmooth_Newton_AlartCurnier_wr(GlobalFrictionContactProblem* problem,
                                            double* reaction, double* velocity,
                                            double* globalVelocity, int* info,
                                            SolverOptions* options) {
  DEBUG_BEGIN("gfc3d_nonsmooth_Newton_AlartCurnier_wr(...)\n");
  NumericsMatrix* H = problem->H;
  // We compute only if the local problem has contacts
  DEBUG_PRINTF("Number of contacts = %i \n", H->size1 / 3);
  if (H->size1 > 0) {
    // Reformulation
    numerics_printf_verbose(1,
                            "Reformulation info a reduced problem onto local variables ...\n");
    GlobalFrictionContactFactors* factors = NULL;
    FrictionContactProblem* reduced_problem =
        globalFrictionContact_reduce_to_FrictionContact_with_factors(problem, &factors);
    double* Hq = gfc3d_wr_reference(problem, reduced_problem);
    DEBUG_EXPR(frictionContactProblem_display(reduced_problem););

    numerics_printf("gfc3d_nonsmooth_Newton_AlartCurnier_wr - Call to the fc3d solver ...\n");

    fc3d_nonsmooth_Newton_AlartCurnier(reduced_problem, reaction, velocity, info, options);

    globalFrictionContact_computeGlobalVelocity_with_factors(problem, factors, reaction,
                                                             globalVelocity);

    /* Number of contacts */
    int nc = problem->numberOfContacts;
    /* Dimension of the problem */
    int m = 3 * nc;
    int n = problem->M->size0;
    double norm_q = NV_nrm2(n, problem->q);
    double norm_b = NV_nrm2(m, problem->b);
    double error;

    gfc3d_wr_store_reference(problem, options, Hq);
    gfc3d_compute_error(problem, reaction, velocity, globalVelocity,
                        options->dparam[SICONOS_DPARAM_TOL], options, norm_q, norm_b, &error);
    options->dparam[SICONOS_DPARAM_RESIDU] = error;

    frictionContactProblem_free(reduced_problem);
    globalFrictionContact_factors_free(factors);
  } else {
    globalFrictionContact_computeGlobalVelocity(problem, reaction, globalVelocity);
    *info = 0;
  }

  DEBUG_END("gfc3d_nonsmooth_Newton_AlartCurnier_wr(...)\n")
}

REGISTER_SOLVER_3VAR(SICONOS_GLOBAL_FRICTION_3D_NSN_AC_WR, "GFC3D_NSN_AC_WR",
                     "Non-smooth Newton for Global 3D Friction Contact with reduction", NULL,
                     NULL, NULL, NULL,                                /* error function */
                     fc3d_nonsmooth_newton_alart_curnier_set_default, /* set_default */
                     1000,                                            /* default_max_iter */
                     1e-4,                                            /* default_tol */
                     0 /* is_local_solver */);

void gfc3d_nonsmooth_Newton_AlartCurnier_reformulated_wr(GlobalFrictionContactProblem* problem,
                                                         double* reaction, double* velocity,
                                                         double* globalVelocity, int* info,
                                                         SolverOptions* options) {
  DEBUG_BEGIN("gfc3d_nonsmooth_Newton_AlartCurnier_reformulated_wr(...)\n");
  NumericsMatrix* H = problem->H;
  // We compute only if the local problem has contacts
  DEBUG_PRINTF("Number of contacts = %i \n", H->size1 / 3);
  if (H->size1 > 0) {
    // Reformulation
    numerics_printf_verbose(1,
                            "Reformulation info a reduced problem onto local variables ... "
                            "this make take a while");
    GlobalFrictionContactFactors* factors = NULL;
    FrictionContactProblem* reduced_problem =
        globalFrictionContact_reduce_to_FrictionContact_with_factors(problem, &factors);
    double* Hq = gfc3d_wr_reference(problem, reduced_problem);
    DEBUG_EXPR(frictionContactProblem_display(reduced_problem););

    numerics_printf(
        "gfc3d_nonsmooth_Newton_AlartCurnier_reformulated_wr - Call to the fc3d solver ...\n");

    fc3d_nonsmooth_Newton_AlartCurnier_reformulated(reduced_problem, reaction, velocity, info,
                                                    options);

    globalFrictionContact_computeGlobalVelocity_with_factors(problem, factors, reaction,
                                                             globalVelocity);
    /* Number of contacts */
    int nc = problem->numberOfContacts;
    /* Dimension of the problem */
    int m = 3 * nc;
    int n = problem->M->size0;
    double norm_q = NV_nrm2(n, problem->q);
    double norm_b = NV_nrm2(m, problem->b);
    double error;

    gfc3d_wr_store_reference(problem, options, Hq);
    gfc3d_compute_error(problem, reaction, velocity, globalVelocity,
                        options->dparam[SICONOS_DPARAM_TOL], options, norm_q, norm_b, &error);
    options->dparam[SICONOS_DPARAM_RESIDU] = error;
    frictionContactProblem_free(reduced_problem);
    globalFrictionContact_factors_free(factors);
  } else {
    globalFrictionContact_computeGlobalVelocity(problem, reaction, globalVelocity);
    *info = 0;
  }

  DEBUG_END("gfc3d_nonsmooth_Newton_AlartCurnier_wr(...)\n")
}

void gfc3d_nsgs_velocity_wr(GlobalFrictionContactProblem* problem, double* reaction,
                            double* velocity, double* globalVelocity, int* info,
                            SolverOptions* options) {
  NumericsMatrix* H = problem->H;

  // We compute only if the local problem has contacts
  DEBUG_PRINTF("Number of contacts = %i \n", H->size1 / 3);
  if (H->size1 > 0) {
    // Reformulation

    numerics_printf_verbose(1,
                            "Reformulation info a reduced problem onto local variables ... "
                            "this make take a while");
    GlobalFrictionContactFactors* factors = NULL;
    FrictionContactProblem* reduced_problem =
        globalFrictionContact_reduce_to_FrictionContact_with_factors(problem, &factors);
    double* Hq = gfc3d_wr_reference(problem, reduced_problem);

    DEBUG_EXPR(frictionContactProblem_display(reduced_problem););
    if (verbose) {
      printf("Call to the fc3d solver ...\n");
    }
    fc3d_nsgs_velocity(reduced_problem, reaction, velocity, info, options);

    globalFrictionContact_computeGlobalVelocity_with_factors(problem, factors, reaction,
                                                             globalVelocity);
    /* Number of contacts */
    int nc = problem->numberOfContacts;
    /* Dimension of the problem */
    int m = 3 * nc;
    int n = problem->M->size0;
    double norm_q = NV_nrm2(n, problem->q);
    double norm_b = NV_nrm2(m, problem->b);
    double error;

    gfc3d_wr_store_reference(problem, options, Hq);
    gfc3d_compute_error(problem, reaction, velocity, globalVelocity,
                        options->dparam[SICONOS_DPARAM_TOL], options, norm_q, norm_b, &error);
    options->dparam[SICONOS_DPARAM_RESIDU] = error;
    frictionContactProblem_free(reduced_problem);
    globalFrictionContact_factors_free(factors);
  } else {
    globalFrictionContact_computeGlobalVelocity(problem, reaction, globalVelocity);
    *info = 0;
  }
}
REGISTER_SOLVER_3VAR(SICONOS_GLOBAL_FRICTION_3D_NSGSV_WR, "GFC3D_NSGSV_WR",
                     "Global 3D Friction Contact with reduction", NULL, NULL, NULL,
                     NULL,                           /* error function */
                     fc3d_nsgs_velocity_set_default, /* set_default */
                     1000,                           /* default_max_iter */
                     1e-4,                           /* default_tol */
                     0 /* is_local_solver */);

void gfc3d_proximal_wr(GlobalFrictionContactProblem* problem, double* reaction,
                       double* velocity, double* globalVelocity, int* info,
                       SolverOptions* options) {
  NumericsMatrix* H = problem->H;
  // We compute only if the local problem has contacts
  DEBUG_PRINTF("Number of contacts = %i \n", H->size1 / 3);
  if (H->size1 > 0) {
    // Reformulation

    numerics_printf_verbose(1,
                            "Reformulation info a reduced problem onto local variables ...\n");
    GlobalFrictionContactFactors* factors = NULL;
    FrictionContactProblem* reduced_problem =
        globalFrictionContact_reduce_to_FrictionContact_with_factors(problem, &factors);
    double* Hq = gfc3d_wr_reference(problem, reduced_problem);

    DEBUG_EXPR(frictionContactProblem_display(reduced_problem););
    DEBUG_EXPR(frictionContactProblem_display(reduced_problem););
    if (verbose) {
      printf("Call to the fc3d solver ...\n");
    }
    fc3d_proximal(reduced_problem, reaction, velocity, info, options);

    globalFrictionContact_computeGlobalVelocity_with_factors(problem, factors, reaction,
                                                             globalVelocity);
    /* Number of contacts */
    int nc = problem->numberOfContacts;
    /* Dimension of the problem */
    int m = 3 * nc;
    int n = problem->M->size0;
    double norm_q = NV_nrm2(n, problem->q);
    double norm_b = NV_nrm2(m, problem->b);
    double error;

    gfc3d_wr_store_reference(problem, options, Hq);
    gfc3d_compute_error(problem, reaction, velocity, globalVelocity,
                        options->dparam[SICONOS_DPARAM_TOL], options, norm_q, norm_b, &error);
    options->dparam[SICONOS_DPARAM_RESIDU] = error;
    frictionContactProblem_free(reduced_problem);
    globalFrictionContact_factors_free(factors);
  } else {
    globalFrictionContact_computeGlobalVelocity(problem, reaction, globalVelocity);
    *info = 0;
  }
}
REGISTER_SOLVER_3VAR(SICONOS_GLOBAL_FRICTION_3D_PROX_WR, "GFC3D_PROX_WR",
                     "Global 3D Friction Contact with reduction", NULL, NULL, NULL,
                     NULL,                      /* error function */
                     fc3d_proximal_set_default, /* set_default */
                     1000,                      /* default_max_iter */
                     1e-4,                      /* default_tol */
                     0 /* is_local_solver */);

void gfc3d_DeSaxceFixedPoint_wr(GlobalFrictionContactProblem* problem, double* reaction,
                                double* velocity, double* globalVelocity, int* info,
                                SolverOptions* options) {
  NumericsMatrix* H = problem->H;
  // We compute only if the local problem has contacts
  DEBUG_PRINTF("Number of contacts = %i \n", H->size1 / 3);
  if (H->size1 > 0) {
    // Reformulation

    numerics_printf_verbose(1,
                            "Reformulation info a reduced problem onto local variables ... "
                            "this make take a while");
    GlobalFrictionContactFactors* factors = NULL;
    FrictionContactProblem* reduced_problem =
        globalFrictionContact_reduce_to_FrictionContact_with_factors(problem, &factors);
    double* Hq = gfc3d_wr_reference(problem, reduced_problem);

    DEBUG_EXPR(frictionContactProblem_display(reduced_problem););

    if (verbose) {
      printf("Call to the fc3d solver ...\n");
    }
    fc3d_DeSaxceFixedPoint(reduced_problem, reaction, velocity, info, options);
    globalFrictionContact_computeGlobalVelocity_with_factors(problem, factors, reaction,
                                                             globalVelocity);
    /* Number of contacts */
    int nc = problem->numberOfContacts;
    /* Dimension of the problem */
    int m = 3 * nc;
    int n = problem->M->size0;
    double norm_q = NV_nrm2(n, problem->q);
    double norm_b = NV_nrm2(m, problem->b);
    double error;

    gfc3d_wr_store_reference(problem, options, Hq);
    gfc3d_compute_error(problem, reaction, velocity, globalVelocity,
                        options->dparam[SICONOS_DPARAM_TOL], options, norm_q, norm_b, &error);
    options->dparam[SICONOS_DPARAM_RESIDU] = error;
    frictionContactProblem_free(reduced_problem);
    globalFrictionContact_factors_free(factors);
  } else {
    globalFrictionContact_computeGlobalVelocity(problem, reaction, globalVelocity);
    *info = 0;
  }
}
REGISTER_SOLVER_3VAR(SICONOS_GLOBAL_FRICTION_3D_DSFP_WR, "GFC3D_DSFP_WR",
                     "Global 3D Friction Contact with reduction", NULL, NULL, NULL,
                     NULL,                                  /* error function */
                     fc3d_de_saxce_fixed_point_set_default, /* set_default */
                     1000,                                  /* default_max_iter */
                     1e-4,                                  /* default_tol */
                     0 /* is_local_solver */);

void gfc3d_TrescaFixedPoint_wr(GlobalFrictionContactProblem* problem, double* reaction,
                               double* velocity, double* globalVelocity, int* info,
                               SolverOptions* options) {
  NumericsMatrix* H = problem->H;
  // We compute only if the local problem has contacts
  DEBUG_PRINTF("Number of contacts = %i \n", H->size1 / 3);
  if (H->size1 > 0) {
    // Reformulation
    numerics_printf_verbose(1,
                            "Reformulation info a reduced problem onto local variables ... "
                            "this make take a while");
    GlobalFrictionContactFactors* factors = NULL;
    FrictionContactProblem* reduced_problem =
        globalFrictionContact_reduce_to_FrictionContact_with_factors(problem, &factors);
    double* Hq = gfc3d_wr_reference(problem, reduced_problem);

    DEBUG_EXPR(frictionContactProblem_display(reduced_problem););

    if (verbose) {
      printf("Call to the fc3d solver ...\n");
    }
    fc3d_TrescaFixedPoint(reduced_problem, reaction, velocity, info, options);
    globalFrictionContact_computeGlobalVelocity_with_factors(problem, factors, reaction,
                                                             globalVelocity);
    /* Number of contacts */
    int nc = problem->numberOfContacts;
    /* Dimension of the problem */
    int m = 3 * nc;
    int n = problem->M->size0;
    double norm_q = NV_nrm2(n, problem->q);
    double norm_b = NV_nrm2(m, problem->b);
    double error;

    gfc3d_wr_store_reference(problem, options, Hq);
    gfc3d_compute_error(problem, reaction, velocity, globalVelocity,
                        options->dparam[SICONOS_DPARAM_TOL], options, norm_q, norm_b, &error);
    options->dparam[SICONOS_DPARAM_RESIDU] = error;
    frictionContactProblem_free(reduced_problem);
    globalFrictionContact_factors_free(factors);
  } else {
    globalFrictionContact_computeGlobalVelocity(problem, reaction, globalVelocity);
    *info = 0;
  }
}
REGISTER_SOLVER_3VAR(SICONOS_GLOBAL_FRICTION_3D_TFP_WR, "GFC3D_TFP_WR",
                     "Global 3D Friction Contact with reduction", NULL, NULL, NULL,
                     NULL,                                /* error function */
                     fc3d_tresca_fixed_point_set_default, /* set_default */
                     1000,                                /* default_max_iter */
                     1e-4,                                /* default_tol */
                     0 /* is_local_solver */);
void gfc3d_ipm_snm_wr(GlobalFrictionContactProblem* problem, double* reaction,
                      double* velocity, double* globalVelocity, int* info,
                      SolverOptions* options) {
  NumericsMatrix* H = problem->H;
  // We compute only if the local problem has contacts
  DEBUG_PRINTF("Number of contacts = %i \n", H->size1 / 3);
  if (H->size1 > 0) {
    // Reformulation
    numerics_printf_verbose(1,
                            "Reformulation info a reduced problem onto local variables ... "
                            "this make take a while");
    GlobalFrictionContactFactors* factors = NULL;
    FrictionContactProblem* reduced_problem =
        globalFrictionContact_reduce_to_FrictionContact_with_factors(problem, &factors);
    double* Hq = gfc3d_wr_reference(problem, reduced_problem);
    DEBUG_EXPR(frictionContactProblem_display(reduced_problem););

    if (verbose) {
      printf("Call to the fc3d solver ...\n");
    }
    fc3d_IPM_SNM(reduced_problem, reaction, velocity, info, options);
    globalFrictionContact_computeGlobalVelocity_with_factors(problem, factors, reaction,
                                                             globalVelocity);
    /* Number of contacts */
    int nc = problem->numberOfContacts;
    /* Dimension of the problem */
    int m = 3 * nc;
    int n = problem->M->size0;
    double norm_q = NV_nrm2(n, problem->q);
    double norm_b = NV_nrm2(m, problem->b);
    double error;

    gfc3d_wr_store_reference(problem, options, Hq);
    gfc3d_compute_error(problem, reaction, velocity, globalVelocity,
                        options->dparam[SICONOS_DPARAM_TOL], options, norm_q, norm_b, &error);
    options->dparam[SICONOS_DPARAM_RESIDU] = error;
    frictionContactProblem_free(reduced_problem);
    globalFrictionContact_factors_free(factors);
  } else {
    globalFrictionContact_computeGlobalVelocity(problem, reaction, globalVelocity);
    *info = 0;
  }
}
REGISTER_SOLVER_3VAR(SICONOS_GLOBAL_FRICTION_3D_IPM_SNM_WR, "GFC3D_IPM_SNM_WR",
                     "Global 3D Friction Contact with reduction", NULL, NULL, NULL,
                     NULL,                     /* error function */
                     fc3d_IPM_SNM_set_default, /* set_default */
                     1000,                     /* default_max_iter */
                     1e-4,                     /* default_tol */
                     0 /* is_local_solver */);
