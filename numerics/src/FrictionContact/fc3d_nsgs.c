// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include <assert.h>  // for assert
#include <float.h>   // for DBL_EPSILON
#include <math.h>    // for fabs, sqrt
#include <stdio.h>   // for fclose, fopen
#include <stdlib.h>  // for calloc, malloc
#include <string.h>  // for NULL, memcpy
#include <time.h>

#include "FrictionContact_options.h"  // for SICONOS_FRICTI...
#include "Friction_tools.h"  // for ComputeErrorPtr                                     //
#include "NumericsArrays.h"  // for int_shuffle
#include "NumericsMatrix.h"
#include "NumericsVector.h"  // for NV_alloc, NV_memcpy...
#include "SiconosBlas.h"     // for cblas_dnrm2
#include "SolverOptions.h"   // for SolverOptions
#include "SparseBlockMatrix.h"
#include "fc3d_2NCP_Glocker.h"                         // for NCPGlocker_update
#include "fc3d_NCPGlockerFixedPoint.h"                 // for fc3d_FixedP_in...
#include "fc3d_Path.h"                                 // for fc3d_Path_init...
#include "fc3d_compute_error.h"                        // for fc3d_compute_e...
#include "fc3d_local_problem_tools.h"                  // for fc3d_local_pro...
#include "fc3d_nsgs_acceleration.h"                    // for FC3D_NSGS_Acceleration
#include "fc3d_nsgs_hooks.h"                           // for FC3D_NSGS_Hooks
#include "fc3d_onecontact_nonsmooth_Newton_solvers.h"  // for fc3d_onecontac...
#include "fc3d_projection.h"                           // for fc3d_projectio...
#include "fc3d_unitary_enumerative.h"
#include "gfc3d_ipm_tools.h"
#include "naming_conventions.h"
#include "natural_map_error.h"  // for the local error
#include "nsgs_utils.h"
#include "numerics_errors.h"
#include "numerics_verbose.h"  // for numerics_printf
#include "op3x3.h"             // For cpy3
#include "safe_casts.h"
#include "siconos_debug.h"  // for DEBUG_EXPR
#include "solver_registry.h"
#include "tolerance_manager.h"

#ifdef FCLIB_OUTPUT
static int fccounter = -1;
#include "fclib_interface.h"
#endif

#pragma GCC diagnostic ignored "-Wmissing-prototypes"

/* static void fake_compute_error_nsgs(FrictionContactProblem* problem, double *reaction,
 * double *velocity, double tolerance, SolverOptions  *options,  double* error) */
/* { */
/*   int n = 3 * problem->numberOfContacts; */
/*   *error = 0.; */
/*   int i, m; */
/*   m = 5 * n / 3; */
/*   double err = INFINITY; */
/*   for (i = 0 ; i < m ; ++i) */
/*   { */
/*   } */
/* } */

static void perform_relaxation_3(double localreaction[3], double* oldreaction, double omega) {
  nsgs_relaxation(localreaction, oldreaction, 3, omega);
}

static double light_error_squared_3(double localreaction[3], double* oldreaction) {
  return nsgs_light_error_squared(localreaction, oldreaction, 3);
}

static double squared_norm_3(double localreaction[3]) {
  return nsgs_squared_norm(localreaction, 3);
}

static double calculate_light_error(double light_error_sum, int nc, double* reaction,
                                    double* norm_r) {
  double error = sqrt(light_error_sum);
  *norm_r = NV_nrm2((nc * 3), reaction);
  if (fabs(*norm_r) > DBL_EPSILON) error /= (*norm_r);
  return error;
}

static void accept_local_reaction_unconditionally(int contact, double* reaction,
                                                  double localreaction[3]) {
  NV_memcpy(&reaction[contact * 3], localreaction, 3);
}

static void stats_iteration_callback(FrictionContactProblem* problem, SolverOptions* options,
                                     double* reaction, double* velocity, double error) {
  if (options->callback) {
    options->callback->collectStatsIteration(options->callback->env,
                                             to_size_t(problem->numberOfContacts * 3),
                                             reaction, velocity, error, NULL);
  }
}

void fc3d_nsgs_update(int contact, FrictionContactProblem* problem,
                      FrictionContactProblem* localproblem, double* reaction,
                      SolverOptions* options) {
  /* Build a local problem for a specific contact
     reaction corresponds to the global vector (size n) of the global problem.
  */
  /* Call the update function which depends on the storage for MGlobal/MBGlobal */
  /* Build a local problem for a specific contact
     reaction corresponds to the global vector (size n) of the global problem.
  */

  /* The part of MGlobal which corresponds to the current block is copied into MLocal */
  fc3d_local_problem_fill_M(problem, localproblem, contact);

  /****  Computation of qLocal = qBlock + sum over a row of blocks in MGlobal of the products
     MLocal.reactionBlock, excluding the block corresponding to the current contact. ****/
  fc3d_local_problem_compute_q(problem, localproblem, reaction, contact);

  /* Friction coefficient for current block*/
  localproblem->mu[0] = problem->mu[contact];
}

int fc3d_nsgs_initialize_local_solver(
    struct LocalProblemFunctionToolkit* local_function_toolkit, ComputeErrorPtr* computeError,
    FrictionContactProblem* problem, FrictionContactProblem* localproblem,
    SolverOptions* options) {
  SolverOptions* local_opts = options->internalSolvers[0];

  *computeError = &fc3d_compute_error;

  if (problem->dimension == 3) {
    local_function_toolkit->copy_local_reaction = cpy3;
    local_function_toolkit->perform_relaxation = &perform_relaxation_3;
    local_function_toolkit->light_error_squared = &light_error_squared_3;
    local_function_toolkit->squared_norm = &squared_norm_3;
  }

  /** Connect to local solver */
  switch (local_opts->solverId) {
    /* Projection */
    case SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnConeWithDiagonalization: {
      local_function_toolkit->local_solver = &fc3d_projectionWithDiagonalization_solve;
      local_function_toolkit->update_local_problem =
          &fc3d_projectionWithDiagonalization_update;
      local_function_toolkit->free_local_solver = &fc3d_projection_free;
      fc3d_projection_initialize(problem);
      break;
    }
    case SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnCone: {
      local_function_toolkit->local_solver = &fc3d_projectionOnCone_solve;
      local_function_toolkit->update_local_problem = &fc3d_nsgs_update;
      local_function_toolkit->free_local_solver = &fc3d_projection_free;
      fc3d_projection_initialize(problem);
      break;
    }
    case SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnConeWithLocalIteration: {
      local_function_toolkit->local_solver = &fc3d_projectionOnConeWithLocalIteration_solve;
      local_function_toolkit->update_local_problem = &fc3d_nsgs_update;
      local_function_toolkit->free_local_solver =
          &fc3d_projectionOnConeWithLocalIteration_free;
      fc3d_projectionOnConeWithLocalIteration_initialize(problem, local_opts);
      break;
    }
    case SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnConeWithRegularization: {
      local_function_toolkit->local_solver = &fc3d_projectionOnCone_solve;
      local_function_toolkit->update_local_problem =
          &fc3d_projection_update_with_regularization;
      local_function_toolkit->free_local_solver = &fc3d_projection_with_regularization_free;
      fc3d_projection_initialize_with_regularization(problem, localproblem);
      break;
    }
    /* Newton solver (Alart-Curnier) */
    case SICONOS_FRICTION_3D_ONECONTACT_NSN: {
      local_function_toolkit->local_solver = &fc3d_onecontact_nonsmooth_Newton_solvers_solve;
      local_function_toolkit->update_local_problem = &fc3d_nsgs_update;
      local_function_toolkit->free_local_solver =
          &fc3d_onecontact_nonsmooth_Newton_solvers_free;
      fc3d_onecontact_nonsmooth_Newton_solvers_initialize(problem, local_opts);
      break;
    }
    case SICONOS_FRICTION_3D_ONECONTACT_NSN_GP: {
      local_function_toolkit->local_solver = &fc3d_onecontact_nonsmooth_Newton_solvers_solve;
      local_function_toolkit->update_local_problem = &fc3d_nsgs_update;
      local_function_toolkit->free_local_solver =
          &fc3d_onecontact_nonsmooth_Newton_solvers_free;
      fc3d_onecontact_nonsmooth_Newton_solvers_initialize(problem, local_opts);
      break;
    }
    case SICONOS_FRICTION_3D_ONECONTACT_NSN_GP_HYBRID: {
      local_function_toolkit->local_solver = &fc3d_onecontact_nonsmooth_Newton_solvers_solve;
      local_function_toolkit->update_local_problem = &fc3d_nsgs_update;
      local_function_toolkit->free_local_solver =
          &fc3d_onecontact_nonsmooth_Newton_solvers_free;
      fc3d_onecontact_nonsmooth_Newton_solvers_initialize(problem, local_opts);
      break;
    } /* Newton solver (Glocker-Fischer-Burmeister)*/
    case SICONOS_FRICTION_3D_NCPGlockerFBNewton: {
      local_function_toolkit->local_solver = &fc3d_onecontact_nonsmooth_Newton_solvers_solve;
      local_function_toolkit->update_local_problem = &NCPGlocker_update;
      local_function_toolkit->free_local_solver =
          &fc3d_onecontact_nonsmooth_Newton_solvers_free;
      // *computeError = &fake_compute_error;
      fc3d_onecontact_nonsmooth_Newton_solvers_initialize(problem, local_opts);
      break;
    }
    /* Path solver (Glocker Formulation) */
    case SICONOS_FRICTION_3D_NCPGlockerFBPATH: {
      local_function_toolkit->local_solver = &fc3d_Path_solve;
      local_function_toolkit->free_local_solver = &fc3d_Path_free;
      local_function_toolkit->update_local_problem = &NCPGlocker_update;

      // *computeError = &fake_compute_error;
      fc3d_Path_initialize(problem, localproblem, local_opts);
      break;
    }

    /* Fixed Point solver (Glocker Formulation) */
    case SICONOS_FRICTION_3D_NCPGlockerFBFixedPoint: {
      local_function_toolkit->local_solver = &fc3d_fixed_point_solve;
      local_function_toolkit->update_local_problem = &NCPGlocker_update;
      local_function_toolkit->free_local_solver = &fc3d_fixed_point_free;
      /* *computeError = &fake_compute_error_nsgs; */
      fc3d_fixed_point_initialize(problem, localproblem, local_opts);
      break;
    }
    case SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnCylinder: {
      local_function_toolkit->local_solver = &fc3d_projectionOnCylinder_solve;
      local_function_toolkit->update_local_problem = &fc3d_projectionOnCylinder_update;
      local_function_toolkit->free_local_solver = &fc3d_projectionOnCylinder_free;
      *computeError = &fc3d_Tresca_compute_error;
      fc3d_projectionOnCylinder_initialize(problem, localproblem, options);
      break;
    }
    case SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnCylinderWithLocalIteration: {
      local_function_toolkit->local_solver =
          &fc3d_projectionOnCylinderWithLocalIteration_solve;
      local_function_toolkit->update_local_problem = &fc3d_projectionOnCylinder_update;
      local_function_toolkit->free_local_solver =
          &fc3d_projectionOnCylinderWithLocalIteration_free;
      *computeError = &fc3d_Tresca_compute_error;
      fc3d_projectionOnCylinderWithLocalIteration_initialize(problem, localproblem, options,
                                                             local_opts);
      break;
    }
    case SICONOS_FRICTION_3D_ONECONTACT_QUARTIC: {
      local_function_toolkit->local_solver = &fc3d_unitary_enumerative_solve;
      local_function_toolkit->update_local_problem = &fc3d_nsgs_update;
      local_function_toolkit->free_local_solver = &fc3d_unitary_enumerative_free;
      fc3d_unitary_enumerative_initialize(localproblem);
      break;
    }
    case SICONOS_FRICTION_3D_ONECONTACT_QUARTIC_NU: {
      local_function_toolkit->local_solver = &fc3d_unitary_enumerative_solve;
      local_function_toolkit->update_local_problem = &fc3d_nsgs_update;
      local_function_toolkit->free_local_solver = &fc3d_unitary_enumerative_free;
      fc3d_unitary_enumerative_initialize(localproblem);
      break;
    }
    default: {
      return numerics_error("fc3d_nsgs_initialize_local_solver",
                            "Numerics, fc3d_nsgs failed. Unknown internal solver : %s.\n",
                            solver_options_id_to_name(local_opts->solverId));
    }
  }
  return 0;
}

static int* alloc_shuffled_contacts(FrictionContactProblem* problem, SolverOptions* options) {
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
static int* alloc_freezing_contacts(FrictionContactProblem* problem, SolverOptions* options) {
  int* fcontacts = 0;
  int nc = problem->numberOfContacts;
  if (options->iparam[SICONOS_FRICTION_3D_NSGS_FREEZING_CONTACT] > 0) {
    fcontacts = (int*)malloc((size_t)nc * sizeof(int));
    for (int i = 0; i < nc; ++i) {
      fcontacts[i] = 0;
    }
  }
  return fcontacts;
}

static int solve_local_reaction(UpdatePtr update_localproblem, SolverPtr local_solver,
                                CopyLocalReactionPtr copyLocalReaction, int contact,
                                FrictionContactProblem* problem,
                                FrictionContactProblem* localproblem, double* reaction,
                                SolverOptions* local_opts, double localreaction[3]) {
  (*update_localproblem)(contact, problem, localproblem, reaction, local_opts);

  local_opts->iparam[SICONOS_FRICTION_3D_CURRENT_CONTACT_NUMBER] = contact;

  copyLocalReaction(&(reaction[contact * problem->dimension]), localreaction);

  return (*local_solver)(localproblem, localreaction, local_opts);
}

int file_exists(const char* fname) {
  FILE* file;
  if ((file = fopen(fname, "r"))) {
    fclose(file);
    return 1;
  }
  return 0;
}

static void accept_local_reaction_filtered(FrictionContactProblem* localproblem,
                                           SolverOptions* local_opts, int contact, int iter,
                                           double* reaction, double localreaction[3]) {
  if (isnan(SOLVER_RESIDUAL(local_opts)) || isinf(SOLVER_RESIDUAL(local_opts)) ||
      SOLVER_RESIDUAL(local_opts) > 1.0) {
    DEBUG_EXPR(frictionContactProblem_display(localproblem));

    DEBUG_PRINTF(
        "Discard local reaction for contact %i at iteration %i "
        "with local_error = %e\n",
        contact, iter, SOLVER_RESIDUAL(local_opts));

#ifdef FCLIB_OUTPUT

    /* printf("step counter value = %i\n", local_opts->options->iparam[19]); */
    char fname[256];
    fccounter++;
    snprintf(fname, sizeof(fname), "./local_problem/localproblem_%i_%i.hdf5", contact,
             local_opts->options->iparam[19]);

    if (file_exists(fname)) {
      /* printf(" %s already dumped\n", fname); */
    } else {
      printf("Dump %s\n", fname);
      int n = 100;
      char* title = (char*)malloc(n * sizeof(char));
      strcpy(title, "Bad local problem dump in hdf5");
      char* description = (char*)malloc(n * sizeof(char));
      strcpy(description, "Rewriting in hdf5 from siconos ");
      strcat(description, fname);
      strcat(description, " in FCLIB format");
      char* mathInfo = (char*)malloc(n * sizeof(char));
      strcpy(mathInfo, "unknown");

      frictionContact_fclib_write(localproblem, title, description, mathInfo, fname, 3);

      printf("end of dump %s\n", fname);
      free(title);
      free(description);
      free(mathInfo);
    }

#endif

    numerics_printf(
        "Discard local reaction for contact %i at iteration %i "
        "with local_error = %e",
        contact, iter, SOLVER_RESIDUAL(local_opts));
  } else
    NV_memcpy(&reaction[contact * localproblem->dimension], localreaction,
              localproblem->dimension);
}

static double calculate_full_error_adaptive_interval(FrictionContactProblem* problem,
                                                     ComputeErrorPtr computeError,
                                                     SolverOptions* options, int iter,
                                                     double* reaction, double* velocity,
                                                     double tolerance, double norm_q) {
  double error = 1e+24;
  if (options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION_FREQUENCY] > 0) {
    if (iter % options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION_FREQUENCY] == 0) {
      (*computeError)(problem, reaction, velocity, tolerance, options, &error);
      if (error > tolerance && options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
                                   SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_ADAPTIVE)
        options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION_FREQUENCY] *= 2;
    }
    numerics_printf(
        "--------------- FC3D - NSGS - Iteration %i "
        "options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION_FREQUENCY] = %i, "
        "options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] = % i",
        iter, options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION_FREQUENCY],
        options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION]);
  } else
    (*computeError)(problem, reaction, velocity, tolerance, options, &error);

  return error;
}

static double calculate_full_error_final(FrictionContactProblem* problem,
                                         SolverOptions* options, ComputeErrorPtr computeError,
                                         double* reaction, double* velocity, double tolerance,
                                         double norm_q) {
  double absolute_error;
  (*computeError)(problem, reaction, velocity, tolerance, options, &absolute_error);

  if (verbose > 0) {
    if (absolute_error > SOLVER_TOL(options)) {
      numerics_printf(
          "------- FC3D - NSGS - Warning absolute "
          "Residual = %14.7e is larger than required precision = %14.7e",
          absolute_error, SOLVER_TOL(options));
    } else {
      numerics_printf(
          "------- FC3D - NSGS - absolute "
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
    /* numerics_printf( */
    /*     "--------------- FC3D - NSGS - Iteration %i " */
    /*     "Residual = %14.7e < %7.3e\n", */
    /*     iter, error, tolerance); */
  } else {
    /* numerics_printf( */
    /*     "--------------- FC3D - NSGS - Iteration %i " */
    /*     "Residual = %14.7e > %7.3e\n", */
    /*     iter, error, tolerance); */
  }
  return hasNotConverged;
}

static inline void fc3d_nsgs_print_iteration_stats(int iter, double incremental_error,
                                                   double full_error, double tolerance,
                                                   double user_tolerance, int frozen, int nc,
                                                   int hasNotConverged, int verbose) {
  if (verbose <= 0 || iter % verbose != 0) return;

  /* Print header on first iteration */
  if (iter == 1) {
    printf("\n--------------- FC3D - NSGS - %-8s %-12s %-12s %-12s %-12s %-8s %-8s %-8s\n",
           "Iter", "IncrError", "WorkTol", "FullError", "UserTol", "Frozen", "nc", "Status");
    printf("--------------- FC3D - NSGS - %-8s %-12s %-12s %-12s %-12s %-8s %-8s %-8s \n",
           "--------", "------------", "------------", "------------", "------------",
           "--------", "--------", "--------");
  }

  const char* status = hasNotConverged ? "..." : "CONV";

  printf(
      "--------------- FC3D - NSGS - %-8d %-12.4e %-12.4e %-12.4e %-12.4e %-8d %-8d  %-8s\n",
      iter, incremental_error, tolerance, full_error, user_tolerance, frozen, nc, status);
}

/** Check convergence with full error verification and tolerance adaptation
 *
 * This function checks if the NSGS solver has converged by:
 * 1. Checking if incremental error is below working tolerance
 * 2. If yes, computing full error and checking against user tolerance
 * 3. Adapting tolerance if incremental converged but full didn't
 *
 * \param[in] problem Friction contact problem
 * \param[in] options Solver options
 * \param[in] computeError Function to compute full error
 * \param[in] reaction Current reaction vector
 * \param[in] velocity Current velocity vector
 * \param[in,out] tm Tolerance manager (handles adaptation)
 * \param[in] norm_q Norm of q vector
 * \param[in] incr_error Incremental error
 * \param[in] iter Current iteration
 * \return 0 if converged, 1 if not converged
 */
static int check_convergence_with_adaptation(FrictionContactProblem* problem,
                                             SolverOptions* options,
                                             ComputeErrorPtr computeError, double* reaction,
                                             double* velocity, ToleranceManager* tm,
                                             double norm_q, double incr_error,
                                             double* full_error, int iter) {
  /* Check if incremental error is below working tolerance */
  if (incr_error >= tm->working_tolerance) {
    /* numerics_printf( */
    /*     "--------------- FC3D - NSGS - Iteration %i " */
    /*     "Residual = %14.7e > %7.3e", */
    /*     iter, incr_error, tm->working_tolerance); */
    return 1; /* Not converged */
  }

  /* Incremental error converged - check full error */
  /* numerics_printf( */
  /*     "--------------- FC3D - NSGS - Iteration %i " */
  /*     "Residual = %14.7e < %7.3e", */
  /*     iter, incr_error, tm->working_tolerance); */

  *full_error = calculate_full_error_final(problem, options, computeError, reaction, velocity,
                                           SOLVER_TOL(options), norm_q);

  /* Use tolerance manager to handle adaptation logic */
  SolverOptions* local_opts =
      (options->numberOfInternalSolvers > 0) ? options->internalSolvers[0] : NULL;
  int converged =
      tolerance_manager_check_convergence(tm, local_opts, *full_error, incr_error, verbose);

  if (converged == 0) {
    numerics_printf(
        "------- FC3D - NSGS - The incremental precision is sufficient to reach accuracy "
        "to %e",
        tm->working_tolerance);
  }

  return converged;
}

/* Deprecated: Use check_convergence_with_adaptation() with ToleranceManager */
static int determine_convergence_with_full_final(FrictionContactProblem* problem,
                                                 SolverOptions* options,
                                                 ComputeErrorPtr computeError,
                                                 double* reaction, double* velocity,
                                                 double* tolerance, double norm_q,
                                                 double error, double* full_error, int iter) {
  /* Create temporary tolerance manager for backward compatibility */
  ToleranceManager tm;
  SolverOptions* local_opts =
      (options->numberOfInternalSolvers > 0) ? options->internalSolvers[0] : NULL;
  tolerance_manager_init(&tm, SOLVER_TOL(options), local_opts);
  tm.working_tolerance = *tolerance;

  int result =
      check_convergence_with_adaptation(problem, options, computeError, reaction, velocity,
                                        &tm, norm_q, error, full_error, iter);

  /* Sync back the adapted tolerance */
  *tolerance = tm.working_tolerance;

  return result;
}

void fc3d_nsgs_with_hooks(FrictionContactProblem* problem, double* reaction, double* velocity,
                          int* info, SolverOptions* options, const FC3D_NSGS_Hooks* hooks) {
  /* verbose=1; */

  /* Number of contacts */
  int nc = problem->numberOfContacts;

  /* Maximum number of iterations */
  int itermax = SOLVER_MAX_ITER(options);

  /* Tolerance setup with unified tolerance manager */
  double norm_q = NV_nrm2((nc * 3), problem->q);
  double omega = options->dparam[SICONOS_FRICTION_3D_NSGS_RELAXATION_VALUE];

  double norm_r[] = {1e24};
  if (options->numberOfInternalSolvers < 1) {
    *info = numerics_error("fc3d_nsgs",
                           "The NSGS method needs options for the internal solvers, "
                           "options[0].numberOfInternalSolvers should be >= 1");
    return;
  }

  /* Get local solver options - use consistent naming */
  SolverOptions* local_opts = options->internalSolvers[0];

  /* Initialize tolerance manager for unified tolerance handling */
  ToleranceManager tol_manager;
  tolerance_manager_init(&tol_manager, SOLVER_TOL(options), local_opts);

  /* Working tolerance (may be adapted during iterations) */
  double tolerance = tol_manager.working_tolerance;

  ComputeErrorPtr computeError = NULL;

  struct LocalProblemFunctionToolkit* localProblemFunctionToolkit =
      localProblemFunctionToolkit_new();
  /* localProblemFunctionToolkit_display(localProblemFunctionToolkit); */

  FrictionContactProblem* localproblem;

  double localreaction[3];

  /*****  NSGS Iterations *****/
  int iter = 0; /* Current iteration number */

  double incr_error = INFINITY; /* Current error */
  double full_error = INFINITY; /* Current error */
  int hasNotConverged = 1;
  int contact; /* Number of the current row of blocks in M */
  int* scontacts = NULL;
  int* freeze_contacts = NULL;
  int frozen_contact = 0;

  SparseBlockStructuredMatrix* matrix1 = problem->M->sparse_block;
  if (problem->M->storageType == NM_SPARSE) {
    if (problem->M->sparse_block) {
      printf("Warning matrix 1 different from NULL");
    }

    problem->M->sparse_block = NM_extract_diagonal_blocks(problem->M, problem->dimension);
  }

  /*****  Initialize various solver options *****/
  localproblem = fc3d_local_problem_allocate(problem->M->storageType);

  fc3d_nsgs_initialize_local_solver(localProblemFunctionToolkit, &computeError, problem,
                                    localproblem, options);
  if (hooks && hooks->compute_error) computeError = hooks->compute_error;

  /* localProblemFunctionToolkit_display(localProblemFunctionToolkit); */
  scontacts = alloc_shuffled_contacts(problem, options);
  freeze_contacts = alloc_freezing_contacts(problem, options);
  /*****  Check solver options *****/
  if (!(options->iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE] ==
            SICONOS_FRICTION_3D_NSGS_SHUFFLE_FALSE ||
        options->iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE] ==
            SICONOS_FRICTION_3D_NSGS_SHUFFLE_TRUE ||
        options->iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE] ==
            SICONOS_FRICTION_3D_NSGS_SHUFFLE_TRUE_EACH_LOOP)) {
    *info =
        numerics_error("fc3d_nsgs",
                       "options->iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE] must be equal to "
                       "SICONOS_FRICTION_3D_NSGS_SHUFFLE_FALSE (0), "
                       "SICONOS_FRICTION_3D_NSGS_SHUFFLE_TRUE (1) or "
                       "SICONOS_FRICTION_3D_NSGS_SHUFFLE_TRUE_EACH_LOOP (2)");
    return;
  }

  if (!(options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
            SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_FULL ||
        options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
            SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT_WITH_FULL_FINAL ||
        options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
            SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT ||
        options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
            SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_ADAPTIVE)) {
    *info = numerics_error(
        "fc3d_nsgs",
        "options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] must be equal to "
        "SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_FULL (0), "
        "SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT_WITH_FULL_FINAL (1), "
        "SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT (2) or "
        "SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_ADAPTIVE (3)");

    return;
  }
  // FILE *iterates = NULL;
  /*****  NSGS Iterations *****/

  /* Main NSGS loop. */

  /* short cut on options */
  int with_freezing_contact = options->iparam[SICONOS_FRICTION_3D_NSGS_FREEZING_CONTACT] > 0;
  int with_shuffle = options->iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE] ==
                         SICONOS_FRICTION_3D_NSGS_SHUFFLE_TRUE ||
                     options->iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE] ==
                         SICONOS_FRICTION_3D_NSGS_SHUFFLE_TRUE_EACH_LOOP;
  int with_shuffle_each_loop = options->iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE] ==
                               SICONOS_FRICTION_3D_NSGS_SHUFFLE_TRUE_EACH_LOOP;
  int with_relaxation = options->iparam[SICONOS_FRICTION_3D_NSGS_RELAXATION] ==
                        SICONOS_FRICTION_3D_NSGS_RELAXATION_TRUE;
  int with_filter_local_solution =
      options->iparam[SICONOS_FRICTION_3D_NSGS_FILTER_LOCAL_SOLUTION] ==
      SICONOS_FRICTION_3D_NSGS_FILTER_LOCAL_SOLUTION_TRUE;
  /* the local solvers compute their residual only if the filter reads it (its cost is not
     negligible for cheap local solvers) */
  natural_map_error_request_local_residual(local_opts, (int)with_filter_local_solution);
  /* loose local solves (local tolerance driven by NSGS): scheduled full-error checks */
  const int with_full_check_schedule =
      options->iparam[SICONOS_FRICTION_3D_IPARAM_INTERNAL_ERROR_STRATEGY] !=
      SICONOS_FRICTION_3D_INTERNAL_ERROR_STRATEGY_GIVEN_VALUE;
  NSGSFullCheckSchedule full_check = nsgs_full_check_schedule_init();
  /* s_min of the local errors: from the global evaluations (cache of the options), restored at
     the end */
  const double local_smin_original = natural_map_error_local_smin(local_opts);
  natural_map_error_cache_begin(options);

  int with_error_evaluation_light =
      options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
      SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT;
  int with_error_evaluation_light_with_full_final =
      options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
      SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT_WITH_FULL_FINAL;

  int with_error_evaluation_light_with_full =
      options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
      SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_FULL;

  /* acceleration of the sweeps: the full error after each sweep replaces the error
     evaluation chosen above */
  FC3D_NSGS_Acceleration acceleration;
  const int with_acceleration =
      fc3d_nsgs_acceleration_init(&acceleration, nc, options, reaction);
  if (with_acceleration && with_freezing_contact) {
    /* a frozen contact is not solved, so its extrapolated value would never be projected
       back on the cone, and the sweep map changes between sweeps: no freezing */
    numerics_printf_verbose(1,
                            "------- FC3D - NSGS - freezing of contacts ignored with the "
                            "acceleration of the sweeps");
    with_freezing_contact = 0;
  }

#ifdef NSGS_FC3D_BATCHED_PASSES
  {
    double* light_error_2 = NV_calloc(nc);
    double* local_solutions = NV_calloc(nc * 3);
    double* reaction_old = NV_calloc(nc * 3);
    double* local_residuals = NULL;
    int* freeze_contacts_start = NULL;
    if (with_filter_local_solution) local_residuals = NV_calloc(nc);
    if (with_freezing_contact) freeze_contacts_start = calloc(nc, sizeof(int));

    while ((iter < itermax) && (hasNotConverged > 0)) {
      ++iter;
      double light_error_sum = 0.0;
      if (hooks && hooks->start_sweep) hooks->start_sweep(hooks->data, iter, reaction);

      fc3d_set_internalsolver_tolerance(nc, options, local_opts, incr_error);
      natural_map_error_pass_local_smin(options, local_opts);

      int number_of_freezed_contact = 0;
      double tmp = (double)nc * (double)nc / 1000.;
      double tmp_criteria1 = tolerance * tolerance / tmp;
      double tmp_criteria2 = *norm_r * *norm_r / tmp;

      if (with_freezing_contact) {
        for (int i = 0; i < nc; ++i) {
          if (freeze_contacts[i] > 0) number_of_freezed_contact++;
        }

        if (number_of_freezed_contact >= nc - 1) {
          numerics_printf_verbose(1, "number of freezed contact is too large : %i\n",
                                  number_of_freezed_contact);
          for (int c = 0; c < nc; ++c) freeze_contacts[c] = 0;
        }

        memcpy(freeze_contacts_start, freeze_contacts, nc * sizeof(int));
      }

      /* Save old reaction for batched passes. */
      NV_memcpy(reaction_old, reaction, nc * 3);

      /* Pass 1: local solve and accept (preserves GS update semantics).
         Only this pass follows the (possibly shuffled) contact order. */
      for (int i = 0; i < nc; ++i) {
        if (with_shuffle) {
          if (with_shuffle_each_loop) int_shuffle(scontacts, nc);
          contact = scontacts[i];
        } else
          contact = i;

        if (freeze_contacts_start && freeze_contacts_start[contact] > 0) {
          freeze_contacts[contact] -= 1;
          continue;
        }

        /* Solve directly into local_solutions[contact] to avoid the extra
           localreaction -> local_solutions copy. copyLocalReaction still
           writes the old reaction into that slot before the solver runs. */
        if (hooks && hooks->before_local) hooks->before_local(hooks->data, contact, reaction);
        solve_local_reaction(localProblemFunctionToolkit->update_local_problem,
                             localProblemFunctionToolkit->local_solver,
                             localProblemFunctionToolkit->copy_local_reaction, contact,
                             problem, localproblem, reaction, local_opts,
                             &local_solutions[contact * 3]);

        if (local_residuals) local_residuals[contact] = SOLVER_RESIDUAL(local_opts);

        if (with_filter_local_solution)
          accept_local_reaction_filtered(localproblem, local_opts, contact, iter, reaction,
                                         &local_solutions[contact * 3]);
        else
          accept_local_reaction_unconditionally(contact, reaction,
                                                &local_solutions[contact * 3]);
        if (hooks && hooks->reaction_changed)
          hooks->reaction_changed(hooks->data, contact, &reaction_old[contact * 3], reaction);
      }

      /* Pass 2: error and freezing state.
         To match the original single-loop criteria, the light error and the
         freezing decision are evaluated on the *relaxed* local value.
         No shuffle here: contiguous memory access. */
      {
        for (contact = 0; contact < nc; ++contact) {
          if (freeze_contacts_start && freeze_contacts_start[contact] > 0) {
            light_error_sum += light_error_2[contact];
            continue;
          }

          double relaxed_local[3];
          NV_memcpy(relaxed_local, &local_solutions[contact * 3], 3);
          if (with_relaxation)
            localProblemFunctionToolkit->perform_relaxation(relaxed_local,
                                                            &reaction_old[contact * 3], omega);

          light_error_2[contact] = localProblemFunctionToolkit->light_error_squared(
              relaxed_local, &reaction_old[contact * 3]);

          light_error_sum += light_error_2[contact];

          if (with_freezing_contact) {
            double squared_norm_localreaction =
                localProblemFunctionToolkit->squared_norm(relaxed_local);
            int relative_convergence_criteria =
                light_error_2[contact] <= tmp_criteria1 * squared_norm_localreaction;
            int small_reaction_criteria = squared_norm_localreaction <= tmp_criteria2;

            if ((relative_convergence_criteria || small_reaction_criteria) && iter >= 10) {
              freeze_contacts[contact] =
                  options->iparam[SICONOS_FRICTION_3D_NSGS_FREEZING_CONTACT];
            }
          }
        }
      }

      /* Pass 3: relaxation applied as a separate pass over the accepted reaction.
         No shuffle here: contiguous memory access. */
      if (with_relaxation) {
        for (contact = 0; contact < nc; ++contact) {
          if (freeze_contacts_start && freeze_contacts_start[contact] > 0) continue;

          localProblemFunctionToolkit->perform_relaxation(&local_solutions[contact * 3],
                                                          &reaction_old[contact * 3], omega);
          double r_accepted[3];
          NV_memcpy(r_accepted, &reaction[contact * 3], 3);
          NV_memcpy(&reaction[contact * 3], &local_solutions[contact * 3], 3);
          if (hooks && hooks->reaction_changed)
            hooks->reaction_changed(hooks->data, contact, r_accepted, reaction);
        }
      }

      if (with_acceleration) {
        /* full error of the sweep result (convergence test), then the start of the next
           sweep (fc3d_nsgs_acceleration.h) */
        incr_error = calculate_light_error(light_error_sum, nc, reaction, norm_r);
        hasNotConverged = fc3d_nsgs_acceleration_step(&acceleration, problem, options,
                                                      computeError, reaction, velocity,
                                                      SOLVER_TOL(options), &full_error, hooks);
      } else if (with_error_evaluation_light) {
        incr_error = calculate_light_error(light_error_sum, nc, reaction, norm_r);
        hasNotConverged = determine_convergence(incr_error, tolerance, iter, options);
      } else if (with_error_evaluation_light_with_full_final) {
        incr_error = calculate_light_error(light_error_sum, nc, reaction, norm_r);
        if (with_full_check_schedule && incr_error >= tolerance &&
            nsgs_full_check_due(&full_check, iter)) {
          /* loose local solves: scheduled full check (the full error remains the only
             convergence test) */
          full_error = calculate_full_error_final(problem, options, computeError, reaction,
                                                  velocity, SOLVER_TOL(options), norm_q);
          hasNotConverged = (full_error > SOLVER_TOL(options));
          nsgs_full_check_schedule_update(&full_check, iter);
          numerics_printf_verbose(1,
                                  "------- FC3D - NSGS - Iteration %i scheduled full error %e,"
                                  " next check at %i",
                                  iter, full_error, full_check.next);
        } else
          hasNotConverged = determine_convergence_with_full_final(
              problem, options, computeError, reaction, velocity, &tolerance, norm_q,
              incr_error, &full_error, iter);

        if (!(tolerance > 0.0)) {
          numerics_warning("fc3d_nsgs", "tolerance has to be positive!!");
          numerics_warning("fc3d_nsgs", "we stop the iterations");
          break;
        }
      } else if (with_error_evaluation_light_with_full) {
        full_error = calculate_full_error_adaptive_interval(
            problem, computeError, options, iter, reaction, velocity, tolerance, norm_q);
        incr_error = full_error;
        hasNotConverged = determine_convergence(full_error, tolerance, iter, options);
      }

      stats_iteration_callback(problem, options, reaction, velocity, incr_error);
      if (verbose > 0) {
        frozen_contact = 0;
        if (options->iparam[SICONOS_FRICTION_3D_NSGS_FREEZING_CONTACT] > 0) {
          for (int i = 0; i < nc; ++i) {
            if (freeze_contacts[i] > 0) {
              frozen_contact++;
            }
          }
        }
      }
      fc3d_nsgs_print_iteration_stats(iter, incr_error, full_error, tolerance,
                                      SOLVER_TOL(options), frozen_contact, nc, hasNotConverged,
                                      verbose);
    }
    free(light_error_2);
    free(local_solutions);
    free(reaction_old);
    free(local_residuals);
    free(freeze_contacts_start);
  }
#else
  {
    double* light_error_2 = light_error_2 = NV_calloc(nc);

    //  verbose=1;
    while ((iter < itermax) && (hasNotConverged > 0)) {
      ++iter;
      double light_error_sum = 0.0;
      if (hooks && hooks->start_sweep) hooks->start_sweep(hooks->data, iter, reaction);

      fc3d_set_internalsolver_tolerance((int)nc, options, local_opts, incr_error);
      natural_map_error_pass_local_smin(options, local_opts);

      int number_of_freezed_contact = 0;
      double tmp = (double)nc * (double)nc / 1000.;
      double tmp_criteria1 = tolerance * tolerance / tmp;
      double tmp_criteria2 = *norm_r * *norm_r / tmp;

      if (with_freezing_contact) {
        for (int i = 0; i < nc; ++i) {
          if (freeze_contacts[i] > 0) number_of_freezed_contact++;
        }

        if (number_of_freezed_contact >= nc - 1) {
          numerics_printf_verbose(1, "number of freezed contact is too large : %i\n",
                                  number_of_freezed_contact);
          for (int c = 0; c < nc; ++c) freeze_contacts[c] = 0;
        }
      }
      for (int i = 0; i < nc; ++i) {
        if (with_shuffle) {
          if (with_shuffle_each_loop) int_shuffle(scontacts, nc);
          contact = scontacts[i];
        } else
          contact = i;

        if (with_freezing_contact) {
          if (freeze_contacts[contact] > 0) {
            /* we skip freeze contacts */
            freeze_contacts[contact] -= 1;
            light_error_sum += light_error_2[contact];
            continue;
          }
        }

        if (hooks && hooks->before_local) hooks->before_local(hooks->data, contact, reaction);
        solve_local_reaction(localProblemFunctionToolkit->update_local_problem,
                             localProblemFunctionToolkit->local_solver,
                             localProblemFunctionToolkit->copy_local_reaction, contact,
                             problem, localproblem, reaction, local_opts, localreaction);

        if (with_relaxation)
          localProblemFunctionToolkit->perform_relaxation(localreaction,
                                                          &reaction[contact * 3], omega);

        light_error_2[contact] = localProblemFunctionToolkit->light_error_squared(
            localreaction, &reaction[contact * 3]);

        light_error_sum += light_error_2[contact];

        /* int test =100; */
        /* if (contact == test) */
        /* { */
        /*   printf("reaction[%i] = %16.8e\t",3*contact-1,reaction[3*contact]); */
        /*   printf("localreaction[%i] = %16.8e\n",2,localreaction[0]); */
        /* } */

        if (with_freezing_contact) {
          double squared_norm_localreaction =
              localProblemFunctionToolkit->squared_norm(localreaction);
          int relative_convergence_criteria =
              light_error_2[contact] <= tmp_criteria1 * squared_norm_localreaction;
          int small_reaction_criteria = squared_norm_localreaction <= tmp_criteria2;

          if ((relative_convergence_criteria || small_reaction_criteria) && iter >= 10)
          /* if ((light_error_2 *squared_norm(localreaction) <= tolerance*tolerance/(nc*nc*10)
           */
          /*      || squared_norm(localreaction) <=  (*norm_r* *norm_r/(nc*nc*1000))) */
          /*     && iter >=10) */
          {
            /* we  freeze the contact for n iterations*/

            freeze_contacts[contact] =
                options->iparam[SICONOS_FRICTION_3D_NSGS_FREEZING_CONTACT];

            DEBUG_EXPR(
                NV_display(localreaction, 3); NV_display(&reaction[contact * 3], 3);
                printf("light_error_2 = %e\n", light_error_2[contact]);
                printf("tmp_criteria1 = %e\n", tmp_criteria1);
                printf("tmp_criteria2 = %e\n", tmp_criteria2);
                printf("first criteria relative_convergence_criteria : light_error_2 <= "
                       "tmp_criteria1 * squared_norm_localreaction ==> %e <= %e, bool =%i\n",
                       light_error_2[contact], tmp_criteria1 * squared_norm_localreaction,
                       relative_convergence_criteria);
                printf("second criteria :  squared_norm_localreaction <= tmp_criteria2 ==> %e "
                       "<= %e, bool =%i \n",
                       squared_norm_localreaction, tmp_criteria2, small_reaction_criteria);
                printf("Contact % i is freezed for %i steps\n", contact,
                       options->iparam[SICONOS_FRICTION_3D_NSGS_FREEZING_CONTACT]););
          }
        }

        double r_old[3];
        if (hooks && hooks->reaction_changed)
          memcpy(r_old, &reaction[contact * 3], sizeof(double) * 3);
        if (with_filter_local_solution)
          accept_local_reaction_filtered(localproblem, local_opts, contact, iter, reaction,
                                         localreaction);
        else
          accept_local_reaction_unconditionally(contact, reaction, localreaction);
        if (hooks && hooks->reaction_changed)
          hooks->reaction_changed(hooks->data, contact, r_old, reaction);
      }

      if (with_acceleration) {
        /* full error of the sweep result (convergence test), then the start of the next
           sweep (fc3d_nsgs_acceleration.h) */
        incr_error = calculate_light_error(light_error_sum, nc, reaction, norm_r);
        hasNotConverged = fc3d_nsgs_acceleration_step(&acceleration, problem, options,
                                                      computeError, reaction, velocity,
                                                      SOLVER_TOL(options), &full_error, hooks);
      } else if (with_error_evaluation_light) {
        incr_error = calculate_light_error(light_error_sum, nc, reaction, norm_r);
        hasNotConverged = determine_convergence(incr_error, tolerance, iter, options);
      } else if (with_error_evaluation_light_with_full_final) {
        incr_error = calculate_light_error(light_error_sum, nc, reaction, norm_r);
        if (with_full_check_schedule && incr_error >= tolerance &&
            nsgs_full_check_due(&full_check, iter)) {
          /* loose local solves: scheduled full check (the full error remains the only
             convergence test) */
          full_error = calculate_full_error_final(problem, options, computeError, reaction,
                                                  velocity, SOLVER_TOL(options), norm_q);
          hasNotConverged = (full_error > SOLVER_TOL(options));
          nsgs_full_check_schedule_update(&full_check, iter);
          numerics_printf_verbose(1,
                                  "------- FC3D - NSGS - Iteration %i scheduled full error %e,"
                                  " next check at %i",
                                  iter, full_error, full_check.next);
        } else
          hasNotConverged = determine_convergence_with_full_final(
              problem, options, computeError, reaction, velocity, &tolerance, norm_q,
              incr_error, &full_error, iter);

        if (!(tolerance > 0.0)) {
          numerics_warning("fc3d_nsgs", "tolerance has to be positive!!");
          numerics_warning("fc3d_nsgs", "we stop the iterations");
          break;
        }

      } else if (with_error_evaluation_light_with_full) {
        full_error = calculate_full_error_adaptive_interval(
            problem, computeError, options, iter, reaction, velocity, tolerance, norm_q);
        incr_error = full_error;
        hasNotConverged = determine_convergence(full_error, tolerance, iter, options);
      }

      stats_iteration_callback(problem, options, reaction, velocity, incr_error);
      if (verbose > 0) {
        frozen_contact = 0;
        if (with_freezing_contact) {
          for (int i = 0; i < nc; ++i) {
            if (freeze_contacts[i] > 0) {
              frozen_contact++;
            }
          }
        }
      }
      fc3d_nsgs_print_iteration_stats(iter, incr_error, full_error, tolerance,
                                      SOLVER_TOL(options), frozen_contact, nc, hasNotConverged,
                                      verbose);
    }
    free(light_error_2);
  }
#endif
  /* Full criterium */
  if (with_acceleration) {
    fc3d_nsgs_acceleration_finish(&acceleration, problem, options, computeError, reaction,
                                  velocity, SOLVER_TOL(options), &full_error, hooks);
    hasNotConverged = (full_error > SOLVER_TOL(options));
    fc3d_nsgs_acceleration_free(&acceleration);
  } else if (with_error_evaluation_light_with_full_final) {
    full_error = calculate_full_error_final(problem, options, computeError, reaction, velocity,
                                            tolerance, norm_q);

    hasNotConverged = determine_convergence(full_error, SOLVER_TOL(options), iter, options);
  }
  /* if (iter == itermax) */
  /*   {             */
  /*     char fname[256];           */
  /*     fccounter++; */
  /*     snprintf(fname, sizeof(fname), "problem_%i_%i.dat", nc,itermax); */
  /*     FILE * file = fopen(fname, "w"); */
  /*     frictionContactProblem_printInFile(problem, file); */
  /*     fclose(file); */
  /*   }  */

  *info = hasNotConverged;
  if (iter == itermax && hasNotConverged > 0) *info = NUMERICS_ERR_MAX_ITER;

  /** return parameter values */
  /* SOLVER_TOL(options) = tolerance; */
  SET_SOLVER_RESIDUAL(options, full_error);
  SET_SOLVER_ITER_DONE(options, iter);

  /* Restore original local solver tolerance */
  tolerance_manager_restore_local(&tol_manager, local_opts);
  if (local_opts->dSize > NATURAL_MAP_ERROR_DPARAM_LOCAL_SMIN)
    local_opts->dparam[NATURAL_MAP_ERROR_DPARAM_LOCAL_SMIN] = local_smin_original;
  natural_map_error_cache_end(options);
  numerics_printf_verbose(1, "------- FC3D - NSGS - %i scheduled full-error checks",
                          full_check.count);

  /** Free memory **/
  if (problem->M->storageType == NM_SPARSE) {
    SBM_free(problem->M->sparse_block, SBM_FREE_ALL);
    problem->M->sparse_block = matrix1;
  }

  localProblemFunctionToolkit->free_local_solver(localproblem, local_opts);
  free(localProblemFunctionToolkit);
  if (freeze_contacts) free(freeze_contacts);
  freeze_contacts = NULL;

  fc3d_local_problem_free(localproblem, problem);

  if (scontacts) free(scontacts);
}

void fc3d_nsgs(FrictionContactProblem* problem, double* reaction, double* velocity, int* info,
               SolverOptions* options) {
  fc3d_nsgs_with_hooks(problem, reaction, velocity, info, options, NULL);
}

void fc3d_nsgs_set_default(SolverOptions* options) {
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
  options->iparam[SICONOS_FRICTION_3D_NSGS_FREEZING_CONTACT] = 0;
  options->iparam[SICONOS_FRICTION_3D_NSGS_IPARAM_ACCELERATION_WINDOW] = 200;
  options->iparam[SICONOS_FRICTION_3D_NSGS_IPARAM_ACCELERATION] =
      SICONOS_FRICTION_3D_NSGS_ACCELERATION_AUTO;
  options->iparam[SICONOS_FRICTION_3D_NSGS_FILTER_LOCAL_SOLUTION] =
      SICONOS_FRICTION_3D_NSGS_FILTER_LOCAL_SOLUTION_FALSE;
  options->iparam[SICONOS_FRICTION_3D_NSGS_RELAXATION] =
      SICONOS_FRICTION_3D_NSGS_RELAXATION_FALSE;
  options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION_FREQUENCY] = 0;
  SOLVER_TOL(options) = 1e-4;
  options->dparam[SICONOS_FRICTION_3D_DPARAM_INTERNAL_ERROR_RATIO] = 10.0;
  // Internal solver - allocate if needed
  if (options->numberOfInternalSolvers == 0) {
    options->numberOfInternalSolvers = 1;
    options->internalSolvers = calloc(1, sizeof(SolverOptions*));
  } else {
    solver_options_delete(options->internalSolvers[0]);
  }
  assert(options->numberOfInternalSolvers == 1);
  /* nonsmooth Newton with Goldstein-Price line search (NSN_GP_HYBRID before 2026-12-14) */
  options->internalSolvers[0] = solver_options_create(SICONOS_FRICTION_3D_ONECONTACT_NSN_GP);
  // Printing in the same style as in IPM solver
  options->iparam[SICONOS_FRICTION_3D_NSGS_PRINTING_LIKE_IPM] =
      SICONOS_FRICTION_3D_NSGS_PRINTING_LIKE_IPM_TRUE;
}

/* ===========================================================================
 * Solver Registration
 * ===========================================================================
 * This registers SICONOS_FRICTION_3D_NSGS in the global solver registry, enabling:
 * - Dynamic solver lookup by ID
 * - Runtime solver introspection
 * - Elimination of giant switch statements in drivers
 */

static int fc3d_nsgs_init_wrap(void* problem, SolverOptions* options) {
  /* set_default already called by solver_options_create */
  (void)problem;
  (void)options;
  return NUMERICS_OK;
}

static int fc3d_nsgs_solve_wrap(void* problem, double* reaction, double* velocity,
                                SolverOptions* options) {
  int info = NUMERICS_OK;
  fc3d_nsgs((FrictionContactProblem*)problem, reaction, velocity, &info, options);
  return info;
}

static void fc3d_nsgs_free_wrap(void* problem, SolverOptions* options) {
  /* Cleanup if needed */
  (void)problem;
  (void)options;
}

REGISTER_SOLVER(SICONOS_FRICTION_3D_NSGS, "FC3D_NSGS",
                "Non-smooth Gauss-Seidel for 3D Friction Contact", fc3d_nsgs_init_wrap,
                fc3d_nsgs_solve_wrap, fc3d_nsgs_free_wrap, NULL, /* error function */
                fc3d_nsgs_set_default,                           /* set_default */
                10000,                                           /* default_max_iter */
                1e-4,                                            /* default_tol */
                0 /* is_local_solver */);
