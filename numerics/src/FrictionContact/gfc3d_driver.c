// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include <assert.h>  // for assert
#include <math.h>    // for fmin
#include <stdio.h>   // for NULL, fprintf, stderr

#include "natural_map_error.h"  // for natural_map_error_cache_begin
// #include <stdlib.h>  // for exit, EXIT_FAILURE
// #include <string.h>
// #include <time.h>

#include "FrictionContact_options.h"       // for SICONOS_GLOBAL_FRICTION_3D...
#include "GlobalFrictionContactProblem.h"  // for GlobalFrictionContactProblem
#include "NonSmoothDrivers.h"              // for gfc3d_driver
#include "NumericsFwd.h"                   // for SolverOptions, GlobalFrict...
#include "NumericsVector.h"
#include "SiconosBlas.h"    // for cblas_dcopy, cblas_dscal
#include "SolverOptions.h"  // for SolverOptions, solver_opti...
#include "gfc3d_Solvers.h"  // for gfc3d_ACLMFixedPoint, gfc3...
#include "gfc3d_balancing.h"
#include "gfc3d_compute_error.h"
#include "gfc3d_ipm_tools.h"
#include "numerics_errors.h"
#include "numerics_verbose.h"
#include "siconos_debug.h"

#ifdef DEBUG_MESSAGES
#include "NumericsMatrix.h"
#include "NumericsVector.h"
#endif

/* Solver of a global friction-contact problem, as called by the driver. */
typedef void (*gfc3d_solver_fn)(GlobalFrictionContactProblem*, double*, double*, double*, int*,
                                SolverOptions*);

/* At most this number of runs of a warm-started solver in gfc3d_solve_rescaled() */
#define GFC3D_RESCALED_MAX_RUNS 3

/* Run solver on the problem rescaled as options->iparam[SICONOS_FRICTION_3D_IPARAM_RESCALING]
   says (gfc3d_balancing_problem()), then go back to the variables of problem. The solver
   stops on the error of the rescaled problem: the error reported (dparam[RESIDU], and info)
   is that of the original problem, recomputed here by compute_error, which must be the error
   the solver stops on (gfc3d_compute_error_convex() for GFC3D_ADMM on the associated convex
   problem, ADMM_IPARAM_UPDATE_S = NO). The two errors differ by the scaling: when the solver
   converged on the rescaled problem but the error of the original one is above the
   tolerance, a solver that starts from the given point (warm_start) runs again from it, on
   the rescaled problem, with the tolerance divided by twice the ratio of the two errors (at
   most GFC3D_RESCALED_MAX_RUNS runs in all, within iparam[MAX_ITER] iterations; ITER_DONE
   is their sum). Without rescaling, solver is called on problem directly. */
static void gfc3d_solve_rescaled(gfc3d_solver_fn solver, ComputeErrorGlobalPtr compute_error,
                                 int warm_start, GlobalFrictionContactProblem* problem,
                                 double* reaction, double* velocity, double* globalVelocity,
                                 int* info, SolverOptions* options) {
  if (options->iparam[SICONOS_FRICTION_3D_IPARAM_RESCALING] <= 0) {
    solver(problem, reaction, velocity, globalVelocity, info, options);
    return;
  }

  int n = problem->M->size0;
  int m = problem->dimension * problem->numberOfContacts;
  const double tolerance = options->dparam[SICONOS_DPARAM_TOL];
  const int max_iter = options->iparam[SICONOS_IPARAM_MAX_ITER];
  const double norm_q = NV_nrm2(n, problem->q);
  const double norm_b = NV_nrm2(m, problem->b);
  double tolerance_run = tolerance;
  double error = 0.0;
  int iter_done = 0;
  for (int run = 0; run < GFC3D_RESCALED_MAX_RUNS; run++) {
    GlobalFrictionContactProblem* balanced_problem = gfc3d_balancing_problem(problem, options);
    gfc3d_balancing_go_to_balanced_variables(balanced_problem, options, reaction, velocity,
                                             globalVelocity);
    options->dparam[SICONOS_DPARAM_TOL] = tolerance_run;
    options->iparam[SICONOS_IPARAM_MAX_ITER] = max_iter - iter_done;
    solver(balanced_problem, reaction, velocity, globalVelocity, info, options);
    iter_done += options->iparam[SICONOS_IPARAM_ITER_DONE];

    const double error_balanced = options->dparam[SICONOS_DPARAM_RESIDU];
    gfc3d_balancing_back_to_original_variables(balanced_problem, options, reaction, velocity,
                                               globalVelocity);
    balanced_problem = gfc3d_balancing_free(balanced_problem, options);

    compute_error(problem, reaction, velocity, globalVelocity, tolerance, options, norm_q,
                  norm_b, &error);
    numerics_printf_verbose(1,
                            "---- GFC3D - rescaling: run %d, error of the rescaled problem "
                            "%8.4e (tolerance %8.4e), of the original problem %8.4e",
                            run, error_balanced, tolerance_run, error);
    /* stop when converged, when the solver did not (more runs would not help), or when the
       error cannot be compared */
    if (error <= tolerance || *info != 0 || !warm_start || !(error_balanced > 0.0) ||
        iter_done >= max_iter)
      break;
    tolerance_run = 0.5 * tolerance_run * fmin(error_balanced / error, 1.0);
  }
  options->dparam[SICONOS_DPARAM_TOL] = tolerance;
  options->iparam[SICONOS_IPARAM_MAX_ITER] = max_iter;
  options->iparam[SICONOS_IPARAM_ITER_DONE] = iter_done;
  options->dparam[SICONOS_DPARAM_RESIDU] = error;
  *info = (error <= tolerance) ? 0 : 1;
}

static int gfc3d_driver_body(GlobalFrictionContactProblem* problem, double* reaction,
                             double* velocity, double* globalVelocity,
                             SolverOptions* options) {
  // verbose = 1;

  /* Input validation using standardized macros */
  CHECK_NULL(problem);
  CHECK_NULL(globalVelocity);
  CHECK_OPTIONS(options);
  CHECK_MATRIX(problem->M);

  CHECK_NULL(problem->q);

  assert(options->isSet);
  DEBUG_EXPR(NV_display(globalVelocity, problem->M->size0););
  if (verbose > 0) solver_options_print(options);

  /* Solver name */
  /*  const char* const  name = options->solverName;*/

  if (problem->name) {
    FILE* fileName = fopen("problem_name.res", "w");
    char* problem_name = problem->name;
    fprintf(fileName, "%s", problem_name);
    fclose(fileName);
  }
  int info = -1;

  /* Check dimension */
  CHECK_DIMENSION(problem->dimension, 3);

  /* if there is no contact, we compute directly the global velocity as M^{-1}q */
  int m = problem->H->size1;
  if (m == 0) {
    numerics_printf_verbose(
        1, "---- GFC3D - DRIVER . No contact case. Direct computation of global velocity");
    globalFrictionContact_computeGlobalVelocity(problem, reaction, globalVelocity);
    return 0;
  }
  CHECK_NULL(reaction);
  CHECK_NULL(velocity);
  CHECK_MATRIX(problem->H);
  CHECK_NULL(problem->b);
  /* Non Smooth Gauss Seidel (NSGS) */
  switch (options->solverId) {
    case SICONOS_GLOBAL_FRICTION_3D_NSGS_WR: {
      numerics_printf_verbose(
          1,
          " ========================== Call NSGS_WR solver with reformulation into "
          "Friction-Contact 3D problem ==========================\n");
      gfc3d_nsgs_wr(problem, reaction, velocity, globalVelocity, &info, options);
      break;
    }
    case SICONOS_GLOBAL_FRICTION_3D_NSGSV_WR: {
      numerics_printf_verbose(
          1,
          " ========================== Call NSGSV_WR solver with reformulation into "
          "Friction-Contact 3D problem ==========================\n");
      gfc3d_nsgs_velocity_wr(problem, reaction, velocity, globalVelocity, &info, options);
      break;
    }
    case SICONOS_GLOBAL_FRICTION_3D_NSN_AC_WR: {
      numerics_printf_verbose(
          1,
          " ========================== Call NSN_AC_WR solver with reformulation into "
          "Friction-Contact 3D problem ==========================\n");
      gfc3d_nonsmooth_Newton_AlartCurnier_wr(problem, reaction, velocity, globalVelocity,
                                             &info, options);
      break;
    }
    case SICONOS_GLOBAL_FRICTION_3D_PROX_WR: {
      numerics_printf_verbose(
          1,
          " ========================== Call PROX_WR solver with reformulation into "
          "Friction-Contact 3D problem ==========================\n");
      gfc3d_proximal_wr(problem, reaction, velocity, globalVelocity, &info, options);
      break;
    }
    case SICONOS_GLOBAL_FRICTION_3D_DSFP_WR: {
      numerics_printf_verbose(
          1,
          " ========================== Call DSFP_WR solver with reformulation into "
          "Friction-Contact 3D problem ==========================\n");
      gfc3d_DeSaxceFixedPoint_wr(problem, reaction, velocity, globalVelocity, &info, options);
      break;
    }
    case SICONOS_GLOBAL_FRICTION_3D_TFP_WR: {
      numerics_printf_verbose(
          1,
          " ========================== Call TFP_WR solver with reformulation into "
          "Friction-Contact 3D problem ==========================\n");
      gfc3d_TrescaFixedPoint_wr(problem, reaction, velocity, globalVelocity, &info, options);
      break;
    }
    case SICONOS_GLOBAL_FRICTION_3D_NSGS: {
      gfc3d_nsgs(problem, reaction, velocity, globalVelocity, &info, options);
      break;
    }
    case SICONOS_GLOBAL_FRICTION_3D_NSN_AC: {
      gfc3d_solve_rescaled(gfc3d_nonsmooth_Newton_AlartCurnier, gfc3d_compute_error, 1,
                           problem, reaction, velocity, globalVelocity, &info, options);
      break;
    }
    case SICONOS_GLOBAL_FRICTION_3D_GAMS_PATH: {
      numerics_printf_verbose(1,
                              " ========================== Call PATH solver via GAMS for an "
                              "AVI Friction-Contact 3D problem ==========================\n");
      gfc3d_AVI_gams_path(problem, reaction, velocity, &info, options);
      break;
    }
    case SICONOS_GLOBAL_FRICTION_3D_GAMS_PATHVI: {
      numerics_printf_verbose(1,
                              " ========================== Call PATHVI solver via GAMS for an "
                              "AVI Friction-Contact 3D problem ==========================\n");
      gfc3d_AVI_gams_pathvi(problem, reaction, globalVelocity, &info, options);
      break;
    }
    case SICONOS_GLOBAL_FRICTION_3D_VI_FPP: {
      gfc3d_VI_FixedPointProjection(problem, reaction, velocity, globalVelocity, &info,
                                    options);
      break;
    }
    case SICONOS_GLOBAL_FRICTION_3D_VI_EG: {
      gfc3d_VI_ExtraGradient(problem, reaction, velocity, globalVelocity, &info, options);
      break;
    }
    case SICONOS_GLOBAL_FRICTION_3D_ACLMFP: {
      gfc3d_ACLMFixedPoint(problem, reaction, velocity, globalVelocity, &info, options);
      break;
    }
    case SICONOS_GLOBAL_FRICTION_3D_ADMM: {
      /* the error ADMM stops on: Coulomb's law, or the associated convex problem */
      gfc3d_solve_rescaled(gfc3d_ADMM,
                           options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_UPDATE_S] ==
                                   SICONOS_FRICTION_3D_ADMM_UPDATE_S_YES
                               ? gfc3d_compute_error
                               : gfc3d_compute_error_convex,
                           1, problem, reaction, velocity, globalVelocity, &info, options);
      break;
    }
    case SICONOS_GLOBAL_FRICTION_3D_ADMM_WR: {
      numerics_printf_verbose(
          1,
          " ========================== Call NSGS_WR solver with reformulation into "
          "Friction-Contact 3D problem ==========================\n");
      gfc3d_admm_wr(problem, reaction, velocity, globalVelocity, &info, options);
      break;
    }
    case SICONOS_GLOBAL_FRICTION_3D_APGD: {
      gfc3d_apgd(problem, reaction, velocity, globalVelocity, &info, options);
      break;
    }
    case SICONOS_GLOBAL_FRICTION_3D_APGD_WR: {
      numerics_printf_verbose(1,
                              " ========== Call APGD_WR solver with reformulation into "
                              "Friction-Contact 3D problem ==========\n");
      gfc3d_apgd_wr(problem, reaction, velocity, globalVelocity, &info, options);
      break;
    }
    case SICONOS_GLOBAL_FRICTION_3D_IPM_FP: {
      gfc3d_solve_rescaled(gfc3d_IPM_FP, gfc3d_compute_error, 0, problem, reaction, velocity,
                           globalVelocity, &info, options);
      break;
    }

    case SICONOS_GLOBAL_FRICTION_3D_IPM_SNM: {
      gfc3d_IPM_SNM(problem, reaction, velocity, globalVelocity, &info, options);
      break;
    }
    case SICONOS_GLOBAL_FRICTION_3D_IPM_SNM_PROX: {
      gfc3d_IPM_SNM(problem, reaction, velocity, globalVelocity, &info, options);
      const int ipm_iter_done = options->iparam[SICONOS_IPARAM_ITER_DONE];

      SolverOptions* nsn_options = options->internalSolvers[0];

      gfc3d_proximal_wr(problem, reaction, velocity, globalVelocity, &info, nsn_options);

      if (problem->name) {
        numerics_printf_verbose(
            1,
            "problem = %s --  NSN_PROX gfc3d_error = %e, prox iterations %i, cumulative "
            "newton iterations %i \n",
            problem->name, nsn_options->dparam[1], nsn_options->iparam[1],
            nsn_options->iparam[SICONOS_FRICTION_3D_PROXIMAL_IPARAM_CUMULATIVE_ITER_DONE]);
      } else {
        numerics_printf_verbose(
            1,
            " --  NSN_PROX gfc3d_error = %e, prox iterations %i, cumulative newton iterations "
            "%i \n",
            nsn_options->dparam[1], nsn_options->iparam[1],
            nsn_options->iparam[SICONOS_FRICTION_3D_PROXIMAL_IPARAM_CUMULATIVE_ITER_DONE]);
      }

      /* IPM iterations + Newton iterations of the proximal stage (iparam[0] is the maximum
         number of iterations, not the number done) */
      options->iparam[SICONOS_IPARAM_ITER_DONE] =
          ipm_iter_done +
          nsn_options->iparam[SICONOS_FRICTION_3D_PROXIMAL_IPARAM_CUMULATIVE_ITER_DONE];
      options->dparam[SICONOS_DPARAM_RESIDU] = nsn_options->dparam[SICONOS_DPARAM_RESIDU];
      /* the info of the proximal stage is that of the reduced problem: stop on the error of
         the original problem (gfc3d_compute_error in gfc3d_proximal_wr), as the IPMs do */
      if (!(options->dparam[SICONOS_DPARAM_RESIDU] <= options->dparam[SICONOS_DPARAM_TOL]))
        info = 1;

      break;
    }
    case SICONOS_GLOBAL_FRICTION_3D_IPM_SNM_WR: {
      gfc3d_ipm_snm_wr(problem, reaction, velocity, globalVelocity, &info, options);
      break;
    }
    case SICONOS_GLOBAL_FRICTION_3D_IPM_ANM: {
      gfc3d_IPM_ANM(problem, reaction, velocity, globalVelocity, &info, options);
      break;
    }
    default: {
      CHECK_ARG(0, "Numerics, gfc3d_driver failed. Unknown solver %d.\n");
    }
  }

  return info;
}

int gfc3d_checkTrivialCaseGlobal(int n, double* q, double* velocity, double* reaction,
                                 double* globalVelocity, SolverOptions* options) {
  /* norm of vector q */
  /*   double qs = NV_nrm2(n, q); */
  /*   int i; */
  int info = -1;
  /*   if( qs <= DBL_EPSILON )  */
  /*     { */
  /*       // q norm equal to zero (less than DBL_EPSILON) */
  /*       // -> trivial solution: reaction = 0 and velocity = q */
  /*       for( i = 0 ; i < n ; ++i ) */
  /*  { */
  /*    velocity[i] = q[i]; */
  /*    reaction[i] = 0.; */
  /*  } */
  /*       iparam[2] = 0; */
  /*       iparam[4]= 0; */
  /*       dparam[1] = 0.0; */
  /*       dparam[3] = 0.0; */
  /*       info = 0; */
  /*       if(iparam[1]>0) */
  /*  printf("fc3d driver, norm(q) = 0, trivial solution reaction = 0, velocity = q.\n"); */
  /*     } */
  return info;
}

/* The driver call opens the cache of the error (rho computed once per solve, see
 * natural_map_error_cache_begin). */
int gfc3d_driver(GlobalFrictionContactProblem* problem, double* reaction, double* velocity,
                 double* globalVelocity, SolverOptions* options) {
  natural_map_error_cache_begin(options);
  int info = gfc3d_driver_body(problem, reaction, velocity, globalVelocity, options);
  natural_map_error_cache_end(options);
  return info;
}
