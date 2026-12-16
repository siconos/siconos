// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include <assert.h>  // for assert
#include <float.h>   // for DBL_EPSILON
#include <math.h>    // for pow, fabs, sqrt, isinf
#include <stdlib.h>  // for calloc, malloc, srand
#include <string.h>  // for NULL, memcpy

#include "FrictionContact_options.h"  // for SICONOS_FRICTION_3D_IP...
#include "NumericsArrays.h"           // for int_shuffle
#include "NumericsFwd.h"              // for SolverOptions, Rolling...
#include "NumericsVector.h"           // for NV_alloc, NV_memcpy...
#include "RollingFrictionContact_options.h"
#include "SiconosBlas.h"    // for cblas_dnrm2
#include "SolverOptions.h"  // for SolverOptions, SICONOS...
#include "naming_conventions.h"
#include "natural_map_error.h"  // for natural_map_error_request_local_residual
#include "nsgs_utils.h"         // for NSGSFullCheckSchedule
#include "numerics_errors.h"
#include "numerics_verbose.h"                         // for numerics_printf, numer...
#include "rolling_fc_Solvers.h"                       // for RollingComputeErrorPtr
#include "rolling_friction_2d_compute_error.h"        // for rolling_friction_3d_compute_e...
#include "rolling_friction_2d_enum.h"                 // for rolling_friction_2d_enum_solve
#include "rolling_friction_2d_local_problem_tools.h"  // for rolling_friction_3d_local_pro...
#include "rolling_friction_2d_projection.h"           // for rolling_friction_3d_projectio...
#include "siconos_debug.h"                            // for DEBUG_PRINTF, DEBUG_BEGIN
#include "solver_registry.h"

// #define FCLIB_OUTPUT

#ifdef FCLIB_OUTPUT
static int fccounter = -1;
#include "fclib_interface.h"
#endif

#pragma GCC diagnostic ignored "-Wmissing-prototypes"

/* static void rolling_friction_2d_nsgs_update(int contact, RollingFrictionContactProblem*
 * problem, RollingFrictionContactProblem* localproblem, double * reaction, SolverOptions*
 * options) */
/* { */
/*   /\* Build a local problem for a specific contact */
/*      reaction corresponds to the global vector (size n) of the global problem. */
/*   *\/ */
/*   /\* Call the update function which depends on the storage for MGlobal/MBGlobal *\/ */
/*   /\* Build a local problem for a specific contact */
/*      reaction corresponds to the global vector (size n) of the global problem. */
/*   *\/ */

/*   /\* The part of MGlobal which corresponds to the current block is copied into MLocal *\/
 */
/*   rolling_friction_2d_local_problem_fill_M(problem, localproblem, contact); */

/*   /\****  Computation of qLocal = qBlock + sum over a row of blocks in MGlobal of the
 * products MLocal.reactionBlock, */
/*          excluding the block corresponding to the current contact. ****\/ */
/*   rolling_friction_2d_local_problem_compute_q(problem, localproblem, reaction, contact); */

/*   /\* Friction coefficient for current block*\/ */
/*   localproblem->mu[0] = problem->mu[contact]; */
/*   /\* Rolling Friction coefficient for current block*\/ */
/*   localproblem->mu_r[0] = problem->mu_r[contact]; */

/* } */

int rolling_friction_2d_nsgs_initialize_local_solver(
    RollingSolverPtr* solve, RollingUpdatePtr* update, RollingFreeSolverNSGSPtr* freeSolver,
    RollingComputeErrorPtr* computeError, RollingFrictionContactProblem* problem,
    RollingFrictionContactProblem* localproblem, SolverOptions* options) {
  SolverOptions* localsolver_options = options->internalSolvers[0];
  /** Connect to local solver */
  switch (localsolver_options->solverId) {
    case SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnConeWithLocalIteration: {
      *solve = &rolling_friction_2d_projectionOnConeWithLocalIteration_solve;
      *update = &rolling_friction_2d_projection_update;
      *freeSolver =
          (RollingFreeSolverNSGSPtr)&rolling_friction_2d_projectionOnConeWithLocalIteration_free;
      *computeError = &rolling_friction_2d_compute_error;
      rolling_friction_2d_projectionOnConeWithLocalIteration_initialize(problem, localproblem,
                                                                        localsolver_options);
      break;
    }
    case SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnCone: {
      *solve = &rolling_friction_2d_projectionOnCone_solve;
      *update = &rolling_friction_2d_projection_update;
      *freeSolver = (RollingFreeSolverNSGSPtr)&rolling_friction_2d_projection_free;
      *computeError = &rolling_friction_2d_compute_error;
      rolling_friction_2d_projection_initialize(problem, localproblem);
      break;
    }
    case SICONOS_ROLLING_FRICTION_2D_ONECONTACT_ENUM: {
      *solve = &rolling_friction_2d_enum_solve;
      *update = &rolling_friction_2d_enum_update;
      *freeSolver = (RollingFreeSolverNSGSPtr)&rolling_friction_2d_enum_free;
      *computeError = &rolling_friction_2d_compute_error;
      rolling_friction_2d_enum_initialize(problem, localproblem, localsolver_options);
      break;
    }
    default: {
      return numerics_error(
          "rolling_friction_2d_nsgs_initialize_local_solver",
          "Numerics, rolling_friction_2d_nsgs failed. Unknown internal solver : %s.\n",
          solver_options_id_to_name(localsolver_options->solverId));
    }
  }
  return 0;
}

static int* alloc_shuffled_contacts(RollingFrictionContactProblem* problem,
                                    SolverOptions* options) {
  int* scontacts = 0;
  int nc = problem->numberOfContacts;
  if (options->iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE] ==
          SICONOS_FRICTION_3D_NSGS_SHUFFLE_TRUE ||
      options->iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE] ==
          SICONOS_FRICTION_3D_NSGS_SHUFFLE_TRUE_EACH_LOOP) {
    if (options->iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE_SEED] > 0) {
      srand((unsigned int)options->iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE_SEED]);
    } else
      srand(1);
    scontacts = (int*)malloc((size_t)nc * sizeof(int));
    for (int i = 0; i < nc; ++i) {
      scontacts[i] = i;
    }
    int_shuffle(scontacts, nc);
  }
  return scontacts;
}

static int solve_local_reaction(RollingUpdatePtr update_localproblem,
                                RollingSolverPtr local_solver, int contact,
                                RollingFrictionContactProblem* problem,
                                RollingFrictionContactProblem* localproblem, double* reaction,
                                SolverOptions* localsolver_options, double localreaction[3]) {
  (*update_localproblem)(contact, problem, localproblem, reaction, localsolver_options);

  localsolver_options->iparam[SICONOS_FRICTION_3D_CURRENT_CONTACT_NUMBER] = contact;

  localreaction[0] = reaction[contact * 3 + 0];
  localreaction[1] = reaction[contact * 3 + 1];
  localreaction[2] = reaction[contact * 3 + 2];

  return (*local_solver)(localproblem, localreaction, localsolver_options);
}

static void perform_relaxation(double localreaction[3], double* oldreaction, double omega) {
  localreaction[0] = omega * localreaction[0] + (1.0 - omega) * oldreaction[0];
  localreaction[1] = omega * localreaction[1] + (1.0 - omega) * oldreaction[1];
  localreaction[2] = omega * localreaction[2] + (1.0 - omega) * oldreaction[2];
}

static void accumulate_light_error_sum(double* light_error_sum, double localreaction[3],
                                       double* oldreaction) {
  *light_error_sum +=
      (pow(oldreaction[0] - localreaction[0], 2) + pow(oldreaction[1] - localreaction[1], 2) +
       pow(oldreaction[2] - localreaction[2], 2));
}

static void accept_local_reaction_filtered(RollingFrictionContactProblem* localproblem,
                                           SolverOptions* localsolver_options, int contact,
                                           int iter, double* reaction,
                                           double localreaction[3]) {
  if (isnan(SOLVER_RESIDUAL(localsolver_options)) ||
      isinf(SOLVER_RESIDUAL(localsolver_options)) ||
      SOLVER_RESIDUAL(localsolver_options) > 1.0) {
    DEBUG_EXPR(rollingFrictionContact_display(localproblem));
    DEBUG_PRINTF(
        "Discard local reaction for contact %i at iteration %i "
        "with local_error = %e\n",
        contact, iter, SOLVER_RESIDUAL(localsolver_options));

    numerics_printf(
        "Discard local reaction for contact %i at iteration %i "
        "with local_error = %e",
        contact, iter, SOLVER_RESIDUAL(localsolver_options));
  } else
    NV_memcpy(&reaction[contact * 3], localreaction, 3);
}

static void accept_local_reaction_unconditionally(int contact, double* reaction,
                                                  double localreaction[3]) {
  NV_memcpy(&reaction[contact * 3], localreaction, 3);
}

static double calculate_light_error(double light_error_sum, int nc, double* reaction) {
  DEBUG_BEGIN("calculate_light_error(...)\n");
  double error = sqrt(light_error_sum);
  double norm_r = NV_nrm2((nc * 3), reaction);
  if (fabs(norm_r) > DBL_EPSILON) error /= norm_r;
  DEBUG_PRINTF("error = %f\n", error);
  DEBUG_END("calculate_light_error(...)\n");
  return error;
}

static double calculate_full_error_adaptive_interval(RollingFrictionContactProblem* problem,
                                                     RollingComputeErrorPtr computeError,
                                                     SolverOptions* options, int iter,
                                                     double* reaction, double* velocity,
                                                     double tolerance, double norm_q) {
  double error = 1e+24;
  if (options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION_FREQUENCY] > 0) {
    if (iter % options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION_FREQUENCY] == 0) {
      (*computeError)(problem, reaction, velocity, tolerance, options, norm_q, &error);
      if (error > tolerance && options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
                                   SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_ADAPTIVE)
        options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION_FREQUENCY] *= 2;
    }
    numerics_printf(
        "--------------- RFC2D - NSGS - Iteration %i "
        "options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION_FREQUENCY] = %i, "
        "options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] = % i",
        iter, options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION_FREQUENCY],
        options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION]);
  } else
    (*computeError)(problem, reaction, velocity, tolerance, options, norm_q, &error);

  return error;
}

static double calculate_full_error_final(RollingFrictionContactProblem* problem,
                                         SolverOptions* options,
                                         RollingComputeErrorPtr computeError, double* reaction,
                                         double* velocity, double tolerance, double norm_q) {
  double absolute_error;
  (*computeError)(problem, reaction, velocity, tolerance, options, norm_q, &absolute_error);

  if (verbose > 0) {
    if (absolute_error > SOLVER_TOL(options)) {
      numerics_printf(
          "------- RFC2D - NSGS - Warning absolute "
          "Residual = %14.7e is larger than required precision = %14.7e",
          absolute_error, SOLVER_TOL(options));
    } else {
      numerics_printf(
          "------- RFC2D - NSGS - absolute "
          "Residual = %14.7e is smaller than required precision = %14.7e",
          absolute_error, SOLVER_TOL(options));
    }
  }
  return absolute_error;
}

static int determine_convergence(double error, double tolerance, int iter,
                                 SolverOptions* options) {
  int hasNotConverged = 1;
  if (error < tolerance) {
    hasNotConverged = 0;
    numerics_printf(
        "--------------- RFC2D - NSGS - Iteration %i "
        "Residual = %14.7e < %7.3e\n",
        iter, error, tolerance);
  } else {
    numerics_printf(
        "--------------- RFC2D - NSGS - Iteration %i "
        "Residual = %14.7e > %7.3e\n",
        iter, error, tolerance);
  }
  return hasNotConverged;
}

static int determine_convergence_with_full_final(RollingFrictionContactProblem* problem,
                                                 SolverOptions* options,
                                                 RollingComputeErrorPtr computeError,
                                                 double* reaction, double* velocity,
                                                 double* tolerance, double norm_q,
                                                 double error, int iter) {
  int hasNotConverged = 1;
  if (error < *tolerance) {
    hasNotConverged = 0;
    numerics_printf("---- RFC2D - NSGS - | %3d | %14.7e | %7.3e |", iter, error, *tolerance);

    double absolute_error = calculate_full_error_final(
        problem, options, computeError, reaction, velocity, SOLVER_TOL(options), norm_q);
    if (absolute_error > SOLVER_TOL(options)) {
      if (error < DBL_EPSILON) {
        /* in this case, the relative error is very small
           (meaning that the nsgs loop does not
           improve accuracy).
           We try to tighten the local solver tolerance */
        SET_LOCAL_SOLVER_TOL(
            options->internalSolvers[0],
            fmax(LOCAL_SOLVER_TOL(options->internalSolvers[0]) / 100., DBL_EPSILON * 1e-6));
        numerics_printf(
            "------- RFC2D - NSGS - We modify the local solver tolerance precision to reach "
            "accuracy to %e",
            LOCAL_SOLVER_TOL(options->internalSolvers[0]));

      } else {
        *tolerance = error / absolute_error * SOLVER_TOL(options);
        assert(*tolerance > 0.0 && "tolerance has to be positive");
        numerics_printf(
            "------- RFC2D - NSGS - We modify the required incremental precision to reach "
            "accuracy to %e",
            *tolerance);
      }
      hasNotConverged = 1;
    } else {
      numerics_printf(
          "------- RFC2D - NSGS - The incremental precision is sufficient to reach accuracy "
          "to %e",
          *tolerance);
    }

  } else {
    numerics_printf("---- RFC2D - NSGS - | %3d | %14.7e | %7.3e |", iter, error, *tolerance);
  }
  return hasNotConverged;
}

static void stats_iteration_callback(RollingFrictionContactProblem* problem,
                                     SolverOptions* options, double* reaction,
                                     double* velocity, double error) {
  if (options->callback) {
    options->callback->collectStatsIteration(options->callback->env,
                                             (size_t)(problem->numberOfContacts * 3), reaction,
                                             velocity, error, NULL);
  }
}

void rolling_friction_2d_nsgs(RollingFrictionContactProblem* problem, double* reaction,
                              double* velocity, int* info, SolverOptions* options) {
  /* problem->mu_r[0]=0.1; */
  /* problem->mu[0]=1.0; */

  /* verbose=1; */
  /* int and double parameters */
  int* iparam = options->iparam;
  double* dparam = options->dparam;

  /* Number of contacts */
  int nc = problem->numberOfContacts;

  /* Maximum number of iterations */
  int itermax = SOLVER_MAX_ITER(options);

  /* Tolerance */
  double tolerance = SOLVER_TOL(options);
  double local_tolerance_save = LOCAL_SOLVER_TOL(options->internalSolvers[0]);
  double norm_q = NV_nrm2((nc * 3), problem->q);
  double omega = dparam[SICONOS_FRICTION_3D_NSGS_RELAXATION_VALUE];

  RollingSolverPtr local_solver = NULL;
  RollingUpdatePtr update_localproblem = NULL;
  RollingFreeSolverNSGSPtr freeSolver = NULL;
  RollingComputeErrorPtr computeError = NULL;

  RollingFrictionContactProblem* localproblem;
  double localreaction[3];

  /*****  NSGS Iterations *****/
  int iter = 0;      /* Current iteration number */
  double error = 1.; /* Current error */
  int hasNotConverged = 1;
  int contact; /* Number of the current row of blocks in M */
  int* scontacts = NULL;

  /* Solver initialization continues below */

  if (options->numberOfInternalSolvers < 1) {
    *info = numerics_error("rolling_friction_2d_nsgs",
                           "The NSGS method needs options for the internal solvers, "
                           "options[0].numberOfInternalSolvers should be >= 1");
    return;
  }
  SolverOptions* localsolver_options = options->internalSolvers[0];
  /* the local solvers compute their residual only if the filter reads it */
  natural_map_error_request_local_residual(
      localsolver_options, iparam[SICONOS_FRICTION_3D_NSGS_FILTER_LOCAL_SOLUTION] ==
                               SICONOS_FRICTION_3D_NSGS_FILTER_LOCAL_SOLUTION_TRUE);

  /*****  Initialize various solver options *****/
  localproblem = rolling_friction_2d_local_problem_allocate(problem);

  rolling_friction_2d_nsgs_initialize_local_solver(
      &local_solver, &update_localproblem, (RollingFreeSolverNSGSPtr*)&freeSolver,
      &computeError, problem, localproblem, options);

  scontacts = alloc_shuffled_contacts(problem, options);

  /*****  Check solver options *****/
  if (!(iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE] == SICONOS_FRICTION_3D_NSGS_SHUFFLE_FALSE ||
        iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE] == SICONOS_FRICTION_3D_NSGS_SHUFFLE_TRUE ||
        iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE] ==
            SICONOS_FRICTION_3D_NSGS_SHUFFLE_TRUE_EACH_LOOP)) {
    *info = numerics_error("rolling_friction_2d_nsgs",
                           "iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE] must be equal to "
                           "SICONOS_FRICTION_3D_NSGS_SHUFFLE_FALSE (0), "
                           "SICONOS_FRICTION_3D_NSGS_SHUFFLE_TRUE (1) or "
                           "SICONOS_FRICTION_3D_NSGS_SHUFFLE_TRUE_EACH_LOOP (2)");
    return;
  }

  if (!(iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
            SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_FULL ||
        iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
            SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT_WITH_FULL_FINAL ||
        iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
            SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT ||
        iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
            SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_ADAPTIVE)) {
    *info =
        numerics_error("rolling_friction_2d_nsgs",
                       "iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] must be equal to "
                       "SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_FULL (0), "
                       "SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT_WITH_FULL_FINAL (1), "
                       "SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT (2) or "
                       "SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_ADAPTIVE (3)");
    return;
  }

  /*****  NSGS Iterations *****/

  /* loose local solves (local tolerance driven by NSGS): scheduled full-error checks, and the
     s_min of the local errors from the global evaluations (nsgs_utils.h, natural_map_error.h,
     docs/devel/NATURAL_MAP_ERROR.md section 7) */
  const int with_full_check_schedule =
      iparam[SICONOS_FRICTION_3D_IPARAM_INTERNAL_ERROR_STRATEGY] !=
      SICONOS_FRICTION_3D_INTERNAL_ERROR_STRATEGY_GIVEN_VALUE;
  NSGSFullCheckSchedule full_check = nsgs_full_check_schedule_init();
  const double local_smin_original = natural_map_error_local_smin(localsolver_options);
  double local_tolerance_cap = DBL_MAX;
  natural_map_error_cache_begin(options);

  /* A special case for the most common options (should correspond
   * with mechanics_run.py **/
  if (iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE] == SICONOS_FRICTION_3D_NSGS_SHUFFLE_FALSE &&
      iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE] == SICONOS_FRICTION_3D_NSGS_RELAXATION_FALSE &&
      iparam[SICONOS_FRICTION_3D_NSGS_FILTER_LOCAL_SOLUTION] ==
          SICONOS_FRICTION_3D_NSGS_FILTER_LOCAL_SOLUTION_TRUE &&
      iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
          SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT) {
    while ((iter < itermax) && (hasNotConverged > 0)) {
      ++iter;
      double light_error_sum = 0.0;

      rolling_friction_2d_set_internalsolver_tolerance(problem, options, localsolver_options,
                                                       error);
      if (with_full_check_schedule)
        nsgs_local_tolerance_cap(&local_tolerance_cap, localsolver_options);
      natural_map_error_pass_local_smin(options, localsolver_options);

      for (int i = 0; i < nc; ++i) {
        contact = i;

        solve_local_reaction(update_localproblem, local_solver, contact, problem, localproblem,
                             reaction, localsolver_options, localreaction);

        accumulate_light_error_sum(&light_error_sum, localreaction, &reaction[contact * 3]);

        /* #if 0 */
        accept_local_reaction_filtered(localproblem, localsolver_options, contact, iter,
                                       reaction, localreaction);
      }

      error = calculate_light_error(light_error_sum, nc, reaction);

      hasNotConverged = determine_convergence(error, tolerance, iter, options);

      stats_iteration_callback(problem, options, reaction, velocity, error);
    }
  }

  /* All other cases, we put all the ifs inline.. otherwise, too many
   * variations to have dedicated loops, but add more if there are
   * common cases to avoid checking booleans on every iteration. **/
  else {
    while ((iter < itermax) && (hasNotConverged > 0)) {
      ++iter;
      double light_error_sum = 0.0;
      rolling_friction_2d_set_internalsolver_tolerance(problem, options, localsolver_options,
                                                       error);
      if (with_full_check_schedule)
        nsgs_local_tolerance_cap(&local_tolerance_cap, localsolver_options);
      natural_map_error_pass_local_smin(options, localsolver_options);

      for (int i = 0; i < nc; ++i) {
        if (iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE] ==
                SICONOS_FRICTION_3D_NSGS_SHUFFLE_TRUE ||
            iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE] ==
                SICONOS_FRICTION_3D_NSGS_SHUFFLE_TRUE_EACH_LOOP) {
          if (iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE] ==
              SICONOS_FRICTION_3D_NSGS_SHUFFLE_TRUE_EACH_LOOP)
            int_shuffle(scontacts, nc);
          contact = scontacts[i];
        } else
          contact = i;

        solve_local_reaction(update_localproblem, local_solver, contact, problem, localproblem,
                             reaction, localsolver_options, localreaction);

        if (iparam[SICONOS_FRICTION_3D_NSGS_RELAXATION] ==
            SICONOS_FRICTION_3D_NSGS_RELAXATION_TRUE)
          perform_relaxation(localreaction, &reaction[contact * 3], omega);

        accumulate_light_error_sum(&light_error_sum, localreaction, &reaction[contact * 3]);

        /* int test =100; */
        /* if (contact == test) */
        /* { */
        /*   printf("reaction[%i] = %16.8e\t",3*contact-1,reaction[3*contact]); */
        /*   printf("localreaction[%i] = %16.8e\n",2,localreaction[0]); */
        /* } */

        if (iparam[SICONOS_FRICTION_3D_NSGS_FILTER_LOCAL_SOLUTION] ==
            SICONOS_FRICTION_3D_NSGS_FILTER_LOCAL_SOLUTION_TRUE)
          accept_local_reaction_filtered(localproblem, localsolver_options, contact, iter,
                                         reaction, localreaction);
        else
          accept_local_reaction_unconditionally(contact, reaction, localreaction);
      }

      if (iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
          SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT) {
        error = calculate_light_error(light_error_sum, nc, reaction);
        hasNotConverged = determine_convergence(error, tolerance, iter, options);
      } else if (iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
                 SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT_WITH_FULL_FINAL) {
        error = calculate_light_error(light_error_sum, nc, reaction);
        if (with_full_check_schedule && error >= tolerance &&
            nsgs_full_check_due(&full_check, iter)) {
          /* loose local solves: scheduled full check (error stays the incremental one, which
             drives the local tolerance) */
          double full_error = calculate_full_error_final(
              problem, options, computeError, reaction, velocity, SOLVER_TOL(options), norm_q);
          hasNotConverged = (full_error > SOLVER_TOL(options));
          nsgs_full_check_schedule_update(&full_check, iter);
          numerics_printf_verbose(1,
                                  "---- RFC2D - NSGS - Iteration %i scheduled full error %e,"
                                  " next check at %i",
                                  iter, full_error, full_check.next);
        } else
          hasNotConverged =
              determine_convergence_with_full_final(problem, options, computeError, reaction,
                                                    velocity, &tolerance, norm_q, error, iter);

      } else if (iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
                 SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_FULL) {
        error = calculate_full_error_adaptive_interval(problem, computeError, options, iter,
                                                       reaction, velocity, tolerance, norm_q);
        hasNotConverged = determine_convergence(error, tolerance, iter, options);
      }

      stats_iteration_callback(problem, options, reaction, velocity, error);
    }
  }

  /* Full criterium */
  if (iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
      SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT_WITH_FULL_FINAL) {
    error = calculate_full_error_final(problem, options, computeError, reaction, velocity,
                                       tolerance, norm_q);

    hasNotConverged = determine_convergence(error, SOLVER_TOL(options), iter, options);
  }

  *info = hasNotConverged;

  /** return parameter values */
  /* dparam[SICONOS_DPARAM_TOL] = tolerance; */
  SET_SOLVER_RESIDUAL(options, error);
  SET_SOLVER_ITER_DONE(options, iter);
  SET_LOCAL_SOLVER_TOL(options->internalSolvers[0], local_tolerance_save);
  if (localsolver_options->dSize > NATURAL_MAP_ERROR_DPARAM_LOCAL_SMIN)
    localsolver_options->dparam[NATURAL_MAP_ERROR_DPARAM_LOCAL_SMIN] = local_smin_original;
  natural_map_error_cache_end(options);
  numerics_printf_verbose(1, "---- RFC2D - NSGS - %i scheduled full-error checks",
                          full_check.count);

  /** Free memory **/
  (*freeSolver)(problem, localproblem, localsolver_options);
  rolling_friction_2d_local_problem_free(localproblem, problem);
  if (scontacts) free(scontacts);
}

void rolling_friction_2d_nsgs_set_default(SolverOptions* options) {
  options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] =
      SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT_WITH_FULL_FINAL;
  options->iparam[SICONOS_FRICTION_3D_IPARAM_INTERNAL_ERROR_STRATEGY] =
      SICONOS_FRICTION_3D_INTERNAL_ERROR_STRATEGY_GIVEN_VALUE;
  /* options->iparam[SICONOS_FRICTION_3D_IPARAM_INTERNAL_ERROR_STRATEGY] =
   * SICONOS_FRICTION_3D_INTERNAL_ERROR_STRATEGY_ADAPTIVE; */
  /* options->iparam[SICONOS_FRICTION_3D_IPARAM_INTERNAL_ERROR_STRATEGY] =
   * SICONOS_FRICTION_3D_INTERNAL_ERROR_STRATEGY_ADAPTIVE_N_CONTACT; */
  options->iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE] = SICONOS_FRICTION_3D_NSGS_SHUFFLE_FALSE;
  options->iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE_SEED] = 0;
  options->iparam[SICONOS_FRICTION_3D_NSGS_FILTER_LOCAL_SOLUTION] =
      SICONOS_FRICTION_3D_NSGS_FILTER_LOCAL_SOLUTION_FALSE;
  options->iparam[SICONOS_FRICTION_3D_NSGS_RELAXATION] =
      SICONOS_FRICTION_3D_NSGS_RELAXATION_FALSE;
  options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION_FREQUENCY] = 0;
  SOLVER_TOL(options) = 1e-4;
  /* ADAPTIVE: local tolerance error / 50. Tuned for the scaled residual of the projection with
   * local iterations (test_rfc2d_nsgs, ADAPTIVE: ratio 10 → 50 gives 1184/4229/11392 →
   * 838/3606/9447 sweeps for nc = 2/5/20; see docs/devel/NATURAL_MAP_ERROR.md) */
  options->dparam[SICONOS_FRICTION_3D_DPARAM_INTERNAL_ERROR_RATIO] = 50.0;
  if (options->numberOfInternalSolvers == 0) {
    options->numberOfInternalSolvers = 1;
    options->internalSolvers = calloc(1, sizeof(SolverOptions*));
  } else {
    solver_options_delete(options->internalSolvers[0]);
  }
  options->internalSolvers[0] =
      solver_options_create(SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnConeWithLocalIteration);
  /* the rolling 2D local projection keeps its own loop test: it needs more local iterations
     than the default (2) of the FC3D one */
  options->internalSolvers[0]->iparam[SICONOS_IPARAM_MAX_ITER] = 1000;
  assert(options->numberOfInternalSolvers == 1);
}

/* Solver registration wrapper functions */
static int rolling_friction_2d_nsgs_init_wrap(void* problem, SolverOptions* options) {
  (void)problem;
  (void)options;
  return NUMERICS_OK;
}

static int rolling_friction_2d_nsgs_solve_wrap(void* problem, double* reaction,
                                               double* velocity, SolverOptions* options) {
  int info = NUMERICS_OK;
  rolling_friction_2d_nsgs((RollingFrictionContactProblem*)problem, reaction, velocity, &info,
                           options);
  return info;
}

static void rolling_friction_2d_nsgs_free_wrap(void* problem, SolverOptions* options) {
  /* Cleanup if needed */
  (void)problem;
  (void)options;
}

REGISTER_SOLVER(SICONOS_ROLLING_FRICTION_2D_NSGS, "RFC2D_NSGS",
                "Non-smooth Gauss-Seidel for 2D Rolling Friction Contact",
                rolling_friction_2d_nsgs_init_wrap, rolling_friction_2d_nsgs_solve_wrap,
                rolling_friction_2d_nsgs_free_wrap, NULL,   /* error function */
                rolling_friction_2d_nsgs_set_default, 1000, /* default_max_iter */
                1e-4,                                       /* default_tol */
                0 /* is_local_solver */);
