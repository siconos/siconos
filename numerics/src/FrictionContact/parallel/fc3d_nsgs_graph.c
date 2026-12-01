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
#include "Friction_tools.h"           // for ComputeErrorPtr
#include "NumericsArrays.h"           // for uint_shuffle
#include "NumericsFwd.h"              // for SolverOptions
#include "SiconosBlas.h"              // for cblas_dnrm2
#include "SolverOptions.h"            // for SolverOptions
#include "SparseBlockMatrix.h"
#include "fc3d_2NCP_Glocker.h"          // for NCPGlocker_update
#include "fc3d_NCPGlockerFixedPoint.h"  // for fc3d_FixedP_in...
#include "fc3d_Path.h"
#include "fc3d_Path.h"                                 // for fc3d_Path_init...
#include "fc3d_Solvers.h"                              // for fc3d_nsgs_set_default
#include "fc3d_compute_error.h"                        // for fc3d_compute_e...
#include "fc3d_local_problem_tools.h"                  // for fc3d_local_pro...
#include "fc3d_onecontact_nonsmooth_Newton_solvers.h"  // for fc3d_onecontac...
#include "fc3d_projection.h"                           // for fc3d_projectio...
#include "fc3d_unitary_enumerative.h"                  // for fc3d_unitary_e...
#include "gfc3d_ipm.h"
#include "graph_tools.h"
#include "naming_conventions.h"
#include "natural_map_error.h"  // for NATURAL_MAP_ERROR_IPARAM_LOCAL_RESIDUAL
#include "nsgs_utils.h"
#include "numerics_errors.h"
#include "numerics_verbose.h"  // for numerics_printf
#include "op3x3.h"
// #include "projection_soc.h"  // for soc_projection_3d
#include "siconos_debug.h"  // for DEBUG_EXPR
#include "solver_registry.h"
#include "tolerance_manager.h"

// #define FCLIB_OUTPUT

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

static void fc3d_nsgs_update_parallel(int contact, FrictionContactProblem* problem,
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
  fc3d_local_problem_compute_q_parallel(problem, localproblem, reaction, contact);

  /* Friction coefficient for current block*/
  localproblem->mu[0] = problem->mu[contact];
}

static void fc3d_nsgs_initialize_local_solver_parallel(
    struct LocalProblemFunctionToolkit* local_function_toolkit, ComputeErrorPtr* computeError,
    FrictionContactProblem* problem, FrictionContactProblem* localproblem,
    SolverOptions* options, SolverOptions* local_opts) {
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
      local_function_toolkit->update_local_problem = &fc3d_nsgs_update_parallel;
      local_function_toolkit->free_local_solver = &fc3d_projection_free;
      fc3d_projection_initialize(problem);
      break;
    }
    case SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnConeWithLocalIteration: {
      local_function_toolkit->local_solver = &fc3d_projectionOnConeWithLocalIteration_solve;
      local_function_toolkit->update_local_problem = &fc3d_nsgs_update_parallel;
      local_function_toolkit->free_local_solver =
          &fc3d_projectionOnConeWithLocalIteration_free;
      fc3d_projectionOnConeWithLocalIteration_initialize(problem, local_opts);
      break;
    }
    case SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnConeWithRegularization: {
      local_function_toolkit->local_solver = &fc3d_projectionOnCone_solve;
      local_function_toolkit->update_local_problem =
          &fc3d_projection_update_with_regularization_parallel;
      local_function_toolkit->free_local_solver = &fc3d_projection_with_regularization_free;
      fc3d_projection_initialize_with_regularization(problem, localproblem);
      break;
    }
    /* Newton solver (Alart-Curnier) */
    case SICONOS_FRICTION_3D_ONECONTACT_NSN: {
      local_function_toolkit->local_solver = &fc3d_onecontact_nonsmooth_Newton_solvers_solve;
      local_function_toolkit->update_local_problem =
          &fc3d_onecontact_nonsmooth_Newton_AC_update_parallel;
      local_function_toolkit->free_local_solver =
          &fc3d_onecontact_nonsmooth_Newton_solvers_free;
      fc3d_onecontact_nonsmooth_Newton_solvers_initialize(problem, local_opts);
      break;
    }
    case SICONOS_FRICTION_3D_ONECONTACT_NSN_GP: {
      local_function_toolkit->local_solver = &fc3d_onecontact_nonsmooth_Newton_solvers_solve;
      local_function_toolkit->update_local_problem =
          &fc3d_onecontact_nonsmooth_Newton_AC_update_parallel;
      local_function_toolkit->free_local_solver =
          &fc3d_onecontact_nonsmooth_Newton_solvers_free;
      fc3d_onecontact_nonsmooth_Newton_solvers_initialize(problem, local_opts);
      break;
    }
    case SICONOS_FRICTION_3D_ONECONTACT_NSN_GP_HYBRID: {
      local_function_toolkit->local_solver = &fc3d_onecontact_nonsmooth_Newton_solvers_solve;
      local_function_toolkit->update_local_problem =
          &fc3d_onecontact_nonsmooth_Newton_AC_update_parallel;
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
      local_function_toolkit->update_local_problem =
          &fc3d_projectionOnCylinder_update_parallel;
      local_function_toolkit->free_local_solver = &fc3d_projectionOnCylinder_free;
      *computeError = &fc3d_Tresca_compute_error;
      fc3d_projectionOnCylinder_initialize(problem, localproblem, options);
      break;
    }
    case SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnCylinderWithLocalIteration: {
      local_function_toolkit->local_solver =
          &fc3d_projectionOnCylinderWithLocalIteration_solve;
      local_function_toolkit->update_local_problem =
          &fc3d_projectionOnCylinder_update_parallel;
      local_function_toolkit->free_local_solver =
          &fc3d_projectionOnCylinderWithLocalIteration_free;
      *computeError = &fc3d_Tresca_compute_error;
      fc3d_projectionOnCylinderWithLocalIteration_initialize(problem, localproblem, options,
                                                             local_opts);
      break;
    }
    case SICONOS_FRICTION_3D_ONECONTACT_QUARTIC: {
      local_function_toolkit->local_solver = &fc3d_unitary_enumerative_solve;
      local_function_toolkit->update_local_problem = &fc3d_nsgs_update_parallel;
      local_function_toolkit->free_local_solver = &fc3d_unitary_enumerative_free;
      fc3d_unitary_enumerative_initialize(localproblem);
      break;
    }
    case SICONOS_FRICTION_3D_ONECONTACT_QUARTIC_NU: {
      local_function_toolkit->local_solver = &fc3d_unitary_enumerative_solve;
      local_function_toolkit->update_local_problem = &fc3d_nsgs_update_parallel;
      local_function_toolkit->free_local_solver = &fc3d_unitary_enumerative_free;
      fc3d_unitary_enumerative_initialize(localproblem);
      break;
    }
    default: {
      numerics_error("fc3d_nsgs_initialize_local_solver",
                     "Numerics, fc3d_nsgs failed. Unknown internal solver : %s.\n",
                     solver_options_id_to_name(local_opts->solverId));
    }
  }
}

static unsigned int* alloc_shuffled_contacts(FrictionContactProblem* problem,
                                             SolverOptions* options) {
  unsigned int* scontacts = 0;
  unsigned int nc = (unsigned int)problem->numberOfContacts;
  if (options->iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE] ==
          SICONOS_FRICTION_3D_NSGS_SHUFFLE_TRUE ||
      options->iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE] ==
          SICONOS_FRICTION_3D_NSGS_SHUFFLE_TRUE_EACH_LOOP) {
    if (options->iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE_SEED] > 0) {
      srand((unsigned int)options->iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE_SEED]);
    } else
      srand(1);
    scontacts = (unsigned int*)malloc(nc * sizeof(unsigned int));
    for (unsigned int i = 0; i < nc; ++i) {
      scontacts[i] = i;
    }
    uint_shuffle(scontacts, nc);
  }
  return scontacts;
}
static unsigned int* alloc_freezing_contacts(FrictionContactProblem* problem,
                                             SolverOptions* options) {
  unsigned int* fcontacts = 0;
  unsigned int nc = (unsigned int)problem->numberOfContacts;
  if (options->iparam[SICONOS_FRICTION_3D_NSGS_FREEZING_CONTACT] > 0) {
    fcontacts = (unsigned int*)malloc(nc * sizeof(unsigned int));
    for (unsigned int i = 0; i < nc; ++i) {
      fcontacts[i] = 0;
    }
  }
  return fcontacts;
}

static int solve_local_reaction(UpdatePtr update_localproblem, SolverPtr local_solver,
                                CopyLocalReactionPtr copyLocalReaction, unsigned int contact,
                                FrictionContactProblem* problem,
                                FrictionContactProblem* localproblem, double* reaction,
                                SolverOptions* local_opts, double localreaction[3]) {
  (*update_localproblem)((int)contact, problem, localproblem, reaction, local_opts);

  local_opts->iparam[SICONOS_FRICTION_3D_CURRENT_CONTACT_NUMBER] = (int)contact;

  copyLocalReaction(&(reaction[contact * (unsigned int)problem->dimension]), localreaction);

  return (*local_solver)(localproblem, localreaction, local_opts);
}

static void accept_local_reaction_filtered(FrictionContactProblem* localproblem,
                                           SolverOptions* localsolver_options,
                                           unsigned int contact, unsigned int iter,
                                           double* reaction, double localreaction[3]) {
  if (isnan(localsolver_options->dparam[SICONOS_DPARAM_RESIDU]) ||
      isinf(localsolver_options->dparam[SICONOS_DPARAM_RESIDU]) ||
      localsolver_options->dparam[SICONOS_DPARAM_RESIDU] > 1.0) {
    DEBUG_EXPR(frictionContactProblem_display(localproblem));
    DEBUG_PRINTF(
        "Discard local reaction for contact %i at iteration %i "
        "with local_error = %e\n",
        contact, iter, localsolver_options->dparam[SICONOS_DPARAM_RESIDU]);

#ifdef FCLIB_OUTPUT

    /* printf("step counter value = %i\n", localsolver_options->iparam[19]); */
    char fname[256];
    fccounter++;
    snprintf(fname, sizeof(fname), "./local_problem/localproblem_%i_%i.hdf5", contact,
             localsolver_options->iparam[19]);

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
        contact, iter, localsolver_options->dparam[SICONOS_DPARAM_RESIDU]);
  } else
    memcpy(&reaction[contact * 3], localreaction, sizeof(double) * 3);
}

static void accept_local_reaction_unconditionally(unsigned int contact, double* reaction,
                                                  double localreaction[3]) {
  memcpy(&reaction[contact * 3], localreaction, sizeof(double) * 3);
}

static double calculate_light_error(double light_error_sum, unsigned int nc, double* reaction,
                                    double* norm_r) {
  double error = sqrt(light_error_sum);
  *norm_r = cblas_dnrm2((int32_t)nc * 3, reaction, 1);
  // printf("error = %e, norm_r = %e\n", error, *norm_r);
  if (fabs(*norm_r) > DBL_EPSILON) error /= (*norm_r);
  return error;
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
    if (absolute_error > options->dparam[SICONOS_DPARAM_TOL]) {
      numerics_printf(
          "------- FC3D - NSGS - Warning absolute "
          "Residual = %14.7e is larger than required precision = %14.7e",
          absolute_error, options->dparam[SICONOS_DPARAM_TOL]);
    } else {
      numerics_printf(
          "------- FC3D - NSGS - absolute "
          "Residual = %14.7e is smaller than required precision = %14.7e",
          absolute_error, options->dparam[SICONOS_DPARAM_TOL]);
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
        "--------------- FC3D - NSGS - Iteration %i "
        "Residual = %14.7e < %7.3e\n",
        iter, error, tolerance);
  } else {
    numerics_printf(
        "--------------- FC3D - NSGS - Iteration %i "
        "Residual = %14.7e > %7.3e\n",
        iter, error, tolerance);
  }
  return hasNotConverged;
}

static int determine_convergence_with_full_final(FrictionContactProblem* problem,
                                                 SolverOptions* options,
                                                 ComputeErrorPtr computeError,
                                                 double* reaction, double* velocity,
                                                 double* tolerance, double norm_q,
                                                 double error, int iter) {
  int hasNotConverged = 1;
  if (error < *tolerance) {
    hasNotConverged = 0;
    numerics_printf(
        "--------------- FC3D - NSGS - Iteration %i "
        "Residual = %14.7e < %7.3e",
        iter, error, *tolerance);

    double absolute_error =
        calculate_full_error_final(problem, options, computeError, reaction, velocity,
                                   options->dparam[SICONOS_DPARAM_TOL], norm_q);
    if (absolute_error > options->dparam[SICONOS_DPARAM_TOL]) {
      *tolerance = error / absolute_error * options->dparam[SICONOS_DPARAM_TOL];
      /* assert(*tolerance > 0.0 && "tolerance has to be positive"); */

      /* if (*tolerance < DBL_EPSILON) */
      /* { */
      /*   numerics_warning("determine_convergence_with_full_fina", "We try to set a very smal
       * tolerance"); */
      /*   *tolerance = DBL_EPSILON; */
      /* } */
      numerics_printf(
          "------- FC3D - NSGS - We modify the required incremental precision to reach "
          "accuracy to %e",
          *tolerance);
      hasNotConverged = 1;
    } else {
      numerics_printf(
          "------- FC3D - NSGS - The incremental precision is sufficient to reach accuracy to "
          "%e",
          *tolerance);
    }

  } else {
    numerics_printf(
        "--------------- FC3D - NSGS - Iteration %i "
        "Residual = %14.7e > %7.3e",
        iter, error, *tolerance);
  }
  return hasNotConverged;
}

static void stats_iteration_callback(FrictionContactProblem* problem, SolverOptions* options,
                                     double* reaction, double* velocity, double error) {
  if (options->callback) {
    options->callback->collectStatsIteration(options->callback->env,
                                             problem->numberOfContacts * 3, reaction, velocity,
                                             error, NULL);
  }
}

void fc3d_nsgs_graph(FrictionContactProblem* problem, double* reaction, double* velocity,
                     int* info, SolverOptions* options) {
  /* verbose=1; */

  /* Number of contacts */
  unsigned int nc = (unsigned int)problem->numberOfContacts;

  /* Maximum number of iterations */
  int itermax = SOLVER_MAX_ITER(options);

  /* Tolerance */
  double norm_q = cblas_dnrm2((int32_t)nc * 3, problem->q, 1);
  double omega = options->dparam[SICONOS_FRICTION_3D_NSGS_RELAXATION_VALUE];

  double norm_r[] = {1e24};
  if (options->numberOfInternalSolvers < 1) {
    numerics_error("fc3d_nsgs",
                   "The NSGS method needs options for the internal solvers, "
                   "options[0].numberOfInternalSolvers should be >= 1");
  }

  /* Get local solver options - use consistent naming */
  SolverOptions* local_opts = options->internalSolvers[0];
  /* the local solvers compute their residual only if the filter reads it */
  if (local_opts->iSize > NATURAL_MAP_ERROR_IPARAM_LOCAL_RESIDUAL)
    local_opts->iparam[NATURAL_MAP_ERROR_IPARAM_LOCAL_RESIDUAL] =
        (options->iparam[SICONOS_FRICTION_3D_NSGS_FILTER_LOCAL_SOLUTION] ==
         SICONOS_FRICTION_3D_NSGS_FILTER_LOCAL_SOLUTION_TRUE);

  /* Initialize tolerance manager for unified tolerance handling */
  ToleranceManager tol_manager;
  tolerance_manager_init(&tol_manager, SOLVER_TOL(options), local_opts);

  /* Working tolerance (may be adapted during iterations) */
  double tolerance = tol_manager.working_tolerance;

  ComputeErrorPtr computeError = NULL;

  struct LocalProblemFunctionToolkit* localProblemFunctionToolkit =
      localProblemFunctionToolkit_new();

  FrictionContactProblem* localproblem;

  double localreaction[3];

  /*****  NSGS Iterations *****/
  int iter = 0;      /* Current iteration number */
  double error = 1.; /* Current error */
  int hasNotConverged = 1;
  unsigned int contact; /* Number of the current row of blocks in M */
  unsigned int* scontacts = NULL;
  unsigned int* freeze_contacts = NULL;

  SparseBlockStructuredMatrix* matrix1 = problem->M->sparse_block;
  if (problem->M->storageType == NM_SPARSE) {
    if (problem->M->sparse_block) {
      printf("Warning matrix 1 different from NULL");
    }

    problem->M->sparse_block =
        NM_extract_diagonal_blocks(problem->M, (size_t)problem->dimension);
  }

  /*****  Initialize various solver options *****/
  localproblem = fc3d_local_problem_allocate(problem->M->storageType);

  fc3d_nsgs_initialize_local_solver_parallel(localProblemFunctionToolkit, &computeError,
                                             problem, localproblem, options, local_opts);

  scontacts = alloc_shuffled_contacts(problem, options);
  freeze_contacts = alloc_freezing_contacts(problem, options);

  /*****  Check solver options *****/
  if (!(options->iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE] ==
            SICONOS_FRICTION_3D_NSGS_SHUFFLE_FALSE ||
        options->iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE] ==
            SICONOS_FRICTION_3D_NSGS_SHUFFLE_TRUE ||
        options->iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE] ==
            SICONOS_FRICTION_3D_NSGS_SHUFFLE_TRUE_EACH_LOOP)) {
    numerics_error("fc3d_nsgs",
                   "iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE] must be equal to "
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
    numerics_error("fc3d_nsgs",
                   "iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] must be equal to "
                   "SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_FULL (0), "
                   "SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT_WITH_FULL_FINAL (1), "
                   "SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT (2) or "
                   "SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_ADAPTIVE (3)");
    return;
  }

  /* Coloring */
  size_t n_colors = 0;
  size_t* partition_size = NULL;
  size_t** partitions = NULL;
  color_graph_block((size_t)problem->numberOfContacts, problem->M, &n_colors, &partition_size,
                    &partitions);

  /*****  NSGS Iterations *****/

  /* A special case for the most common options (should correspond
   * with mechanics_run.py **/
  if (options->iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE] ==
          SICONOS_FRICTION_3D_NSGS_SHUFFLE_FALSE &&
      options->iparam[SICONOS_FRICTION_3D_NSGS_FREEZING_CONTACT] == 0 &&
      options->iparam[SICONOS_FRICTION_3D_NSGS_RELAXATION] ==
          SICONOS_FRICTION_3D_NSGS_RELAXATION_FALSE &&
      options->iparam[SICONOS_FRICTION_3D_NSGS_FILTER_LOCAL_SOLUTION] ==
          SICONOS_FRICTION_3D_NSGS_FILTER_LOCAL_SOLUTION_TRUE &&
      options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
          SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT) {
    double light_error_sum = 0.;
#pragma omp parallel default(none) private(contact, localproblem, localreaction, local_opts)  \
    shared(problem, localProblemFunctionToolkit, computeError, options, iter, itermax,        \
               hasNotConverged, error, n_colors, light_error_sum, partition_size, partitions, \
               reaction, nc, norm_r, tolerance, velocity)
    {
      /* Allocate localproblem for each thread */
      localproblem = fc3d_local_problem_allocate(problem->M->storageType);

      local_opts = solver_options_create(options->internalSolvers[0]->solverId);

      if (local_opts->iSize > NATURAL_MAP_ERROR_IPARAM_LOCAL_RESIDUAL)

        local_opts->iparam[NATURAL_MAP_ERROR_IPARAM_LOCAL_RESIDUAL] =

            (options->iparam[SICONOS_FRICTION_3D_NSGS_FILTER_LOCAL_SOLUTION] ==

             SICONOS_FRICTION_3D_NSGS_FILTER_LOCAL_SOLUTION_TRUE);

      fc3d_nsgs_initialize_local_solver_parallel(localProblemFunctionToolkit, &computeError,
                                                 problem, localproblem, options, local_opts);

      while ((iter < itermax) && (hasNotConverged > 0)) {
        fc3d_set_internalsolver_tolerance(nc, options, local_opts, error);

        for (size_t color = 0; color < n_colors; color++) {
#pragma omp for schedule(static) reduction(+ : light_error_sum)
          for (size_t v = 0; v < partition_size[color]; v++) {
            contact = (unsigned int)partitions[color][v];

            solve_local_reaction(localProblemFunctionToolkit->update_local_problem,
                                 localProblemFunctionToolkit->local_solver,
                                 localProblemFunctionToolkit->copy_local_reaction, contact,
                                 problem, localproblem, reaction, local_opts, localreaction);

            light_error_sum += localProblemFunctionToolkit->light_error_squared(
                localreaction, &reaction[contact * 3]);

            /* #if 0 */
            accept_local_reaction_filtered(localproblem, local_opts, contact,
                                           (unsigned int)iter, reaction, localreaction);
          }
        }

#pragma omp single
        {
          error = calculate_light_error(light_error_sum, nc, reaction, norm_r);

          hasNotConverged = determine_convergence(error, tolerance, iter, options);

          stats_iteration_callback(problem, options, reaction, velocity, error);
          ++iter;
          light_error_sum = 0.;
        }
      }  // end of while loop

      // Clear memory
      solver_options_delete(local_opts);
      fc3d_local_problem_free(localproblem, problem);
    }
  }

  /* All other cases, we put all the ifs inline.. otherwise, too many
   * variations to have dedicated loops, but add more if there are
   * common cases to avoid checking booleans on every iteration. **/
  else {
    /* verbose=1; */
    double light_error_sum = 0.;
    double light_error_2;
    double tmp_criteria1, tmp_criteria2;
    unsigned int number_of_freezed_contact;

#pragma omp parallel default(none)                                                     \
    private(contact, localproblem, localreaction, light_error_2, local_opts)           \
    shared(problem, localProblemFunctionToolkit, computeError, options, iter, itermax, \
               hasNotConverged, error, number_of_freezed_contact, tmp_criteria1,       \
               tmp_criteria2, norm_r, nc, n_colors, light_error_sum, partition_size,   \
               partitions, reaction, freeze_contacts, norm_q, omega, tolerance, velocity)
    {
      /* Allocate localproblem for each thread */
      localproblem = fc3d_local_problem_allocate(problem->M->storageType);

      local_opts = solver_options_create(options->internalSolvers[0]->solverId);

      if (local_opts->iSize > NATURAL_MAP_ERROR_IPARAM_LOCAL_RESIDUAL)

        local_opts->iparam[NATURAL_MAP_ERROR_IPARAM_LOCAL_RESIDUAL] =

            (options->iparam[SICONOS_FRICTION_3D_NSGS_FILTER_LOCAL_SOLUTION] ==

             SICONOS_FRICTION_3D_NSGS_FILTER_LOCAL_SOLUTION_TRUE);

      fc3d_nsgs_initialize_local_solver_parallel(localProblemFunctionToolkit, &computeError,
                                                 problem, localproblem, options, local_opts);

      while ((iter < itermax) && (hasNotConverged > 0)) {
        fc3d_set_internalsolver_tolerance(nc, options, local_opts, error);

#pragma omp single
        {
          number_of_freezed_contact = 0;
          tmp_criteria1 = tolerance * tolerance * 100 * 100;
          tmp_criteria2 = *norm_r * *norm_r / (nc * nc * 1000);

          if (options->iparam[SICONOS_FRICTION_3D_NSGS_FREEZING_CONTACT] > 0) {
            for (unsigned int i = 0; i < nc; ++i) {
              if (freeze_contacts[i] > 0) number_of_freezed_contact++;
            }
            if (number_of_freezed_contact >= nc - 1) {
              // printf("number of freezed contact too large\n");
              for (unsigned int c = 0; c < nc; ++c) freeze_contacts[c] = 0;
            }
          }
        }

        /* Inside each color group, update contacts in parallel */
        for (size_t color = 0; color < n_colors; color++) {
#pragma omp for schedule(static) reduction(+ : light_error_sum)
          for (int v = 0; v < partition_size[color]; v++) {
            unsigned int i = (unsigned int)partitions[color][v];

            contact = i;

            if (options->iparam[SICONOS_FRICTION_3D_NSGS_FREEZING_CONTACT] > 0) {
              if (freeze_contacts[contact] > 0) {
                /* we skip freeze contacts */
                freeze_contacts[contact] -= 1;
                continue;
              }
            }

            solve_local_reaction(localProblemFunctionToolkit->update_local_problem,
                                 localProblemFunctionToolkit->local_solver,
                                 localProblemFunctionToolkit->copy_local_reaction, contact,
                                 problem, localproblem, reaction, local_opts, localreaction);

            if (options->iparam[SICONOS_FRICTION_3D_NSGS_RELAXATION] ==
                SICONOS_FRICTION_3D_NSGS_RELAXATION_TRUE)
              localProblemFunctionToolkit->perform_relaxation(localreaction,
                                                              &reaction[contact * 3], omega);

            light_error_2 = localProblemFunctionToolkit->light_error_squared(
                localreaction, &reaction[contact * 3]);
            light_error_sum += light_error_2;

            /* int test =100; */
            /* if (contact == test) */
            /* { */
            /*   printf("reaction[%i] = %16.8e\t",3*contact-1,reaction[3*contact]); */
            /*   printf("localreaction[%i] = %16.8e\n",2,localreaction[0]); */
            /* } */

            if (options->iparam[SICONOS_FRICTION_3D_NSGS_FREEZING_CONTACT] > 0) {
              double squared_norm_localreaction =
                  localProblemFunctionToolkit->squared_norm(localreaction);
              int relative_convergence_criteria =
                  light_error_2 <= tmp_criteria1 * squared_norm_localreaction;
              int small_reaction_criteria = squared_norm_localreaction <= tmp_criteria2;

              if ((relative_convergence_criteria || small_reaction_criteria) && iter >= 10)
              /* if ((light_error_2 *squared_norm(localreaction) <=
               * tolerance*tolerance/(nc*nc*10)
               */
              /*      || squared_norm(localreaction) <=  (*norm_r* *norm_r/(nc*nc*1000))) */
              /*     && iter >=10) */
              {
                /* we  freeze the contact for n iterations*/
                freeze_contacts[contact] =
                    (unsigned int)options->iparam[SICONOS_FRICTION_3D_NSGS_FREEZING_CONTACT];

                DEBUG_EXPR(
                    printf("first criteria : light_error_2*squared_norm(localreaction) <= "
                           "tolerance*tolerance/(nc*nc*10) ==> %e <= %e, bool =%i\n",
                           light_error_2 * squared_norm(localreaction),
                           tolerance * tolerance / (nc * nc * 10),
                           relative_convergence_criteria);
                    printf("second criteria :  squared_norm(localreaction) <=  (*norm_r* "
                           "*norm_r/(nc*nc))/1000. ==> %e <= %e, bool =%i \n",
                           squared_norm(localreaction), *norm_r * *norm_r / (nc * nc * 1000),
                           small_reaction_criteria);
                    printf("Contact % i is freezed for %i steps\n", contact,
                           options->iparam[SICONOS_FRICTION_3D_NSGS_FREEZING_CONTACT]););
              }
            }

            if (options->iparam[SICONOS_FRICTION_3D_NSGS_FILTER_LOCAL_SOLUTION] ==
                SICONOS_FRICTION_3D_NSGS_FILTER_LOCAL_SOLUTION_TRUE)
              accept_local_reaction_filtered(localproblem, local_opts, contact,
                                             (unsigned int)iter, reaction, localreaction);
            else
              accept_local_reaction_unconditionally(contact, reaction, localreaction);
          }
        }

        /* DEBUG_EXPR( */
        /*   if(iparam[SICONOS_FRICTION_3D_NSGS_FREEZING_CONTACT] >0) */
        /*   { */
        /*     int frozen_contact=0; */
        /*     for(unsigned int ii = 0 ; ii < nc ; ++ii) if (freeze_contacts[ii] >0)
         * frozen_contact++; */
        /*     numerics_printf_verbose(1,"number of frozen contacts %i at iter : %i",
         * frozen_contact, iter ); */
        /*   } */
        /*   ); */

#pragma omp single
        {
          if (options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
              SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT) {
            error = calculate_light_error(light_error_sum, nc, reaction, norm_r);
            hasNotConverged = determine_convergence(error, tolerance, iter, options);
          } else if (options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
                     SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT_WITH_FULL_FINAL) {
            error = calculate_light_error(light_error_sum, nc, reaction, norm_r);

            hasNotConverged = determine_convergence_with_full_final(
                problem, options, computeError, reaction, velocity, &tolerance, norm_q, error,
                iter);

            if (!(tolerance > 0.0)) {
              numerics_warning("fc3d_nsgs", "tolerance has to be positive!!");
              numerics_warning("fc3d_nsgs", "we stop the iterations");
              // I had to remove the break because OpenMP does not allow it.
              // break;
            }

          } else if (options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
                     SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_FULL) {
            error = calculate_full_error_adaptive_interval(
                problem, computeError, options, iter, reaction, velocity, tolerance, norm_q);
            hasNotConverged = determine_convergence(error, tolerance, iter, options);
          }

          stats_iteration_callback(problem, options, reaction, velocity, error);

          ++iter;
          light_error_sum = 0.0;
        }

        /* if(iparam[SICONOS_FRICTION_3D_NSGS_FREEZING_CONTACT] >0) */
        /* { */
        /*   int frozen_contact=0; */
        /*   for(unsigned int i = 0 ; i < nc ; ++i) */
        /*   { */
        /*     if (freeze_contacts[i] >0) */
        /*     { */
        /*       frozen_contact++; */
        /*     } */
        /*   } */
        /*   printf("number of frozen contacts %i at iter : %i over number of contacts: %i\n",
         * frozen_contact, iter, nc ); */
        /* } */
      }

      // Clear memory
      solver_options_delete(local_opts);
      fc3d_local_problem_free(localproblem, problem);
    }
  }

  /* Full criterium */
  if (options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
      SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT_WITH_FULL_FINAL) {
    error = calculate_full_error_final(problem, options, computeError, reaction, velocity,
                                       tolerance, norm_q);

    hasNotConverged = determine_convergence(error, SOLVER_TOL(options), iter, options);
  }

  *info = hasNotConverged;

  /** return parameter values */
  /* SOLVER_TOL(options) = tolerance; */
  SET_SOLVER_RESIDUAL(options, error);
  SET_SOLVER_ITER_DONE(options, iter);

  /* Restore original local solver tolerance */
  tolerance_manager_restore_local(&tol_manager, local_opts);

  /** Free memory **/

  if (problem->M->storageType == NM_SPARSE) {
    SBM_free(problem->M->sparse_block, SBM_FREE_ALL);
    problem->M->sparse_block = matrix1;
  }
  localProblemFunctionToolkit->free_local_solver(localproblem, local_opts);

  free(localProblemFunctionToolkit);

  fc3d_local_problem_free(localproblem, problem);

  if (scontacts) free(scontacts);

  free(partition_size);
  for (size_t i = 0; i < n_colors; i++) free(partitions[i]);
  free(partitions);
}

/* ===========================================================================
 * Solver Registration
 * ===========================================================================
 * This registers FC3D_NSGS_GRAPH in the global solver registry, enabling:
 * - Dynamic solver lookup by ID
 * - Runtime solver introspection
 * - Elimination of giant switch statements in drivers
 */

static int fc3d_nsgs_graph_init_wrap(void* problem, SolverOptions* options) {
  /* set_default already called by solver_options_create */
  (void)problem;
  (void)options;
  return NUMERICS_OK;
}

static int fc3d_nsgs_graph_solve_wrap(void* problem, double* reaction, double* velocity,
                                      SolverOptions* options) {
  int info = NUMERICS_OK;
  fc3d_nsgs_graph((FrictionContactProblem*)problem, reaction, velocity, &info, options);
  return info;
}

static void fc3d_nsgs_graph_free_wrap(void* problem, SolverOptions* options) {
  /* Cleanup if needed */
  (void)problem;
  (void)options;
}

REGISTER_SOLVER(SICONOS_FRICTION_3D_NSGS_GRAPH, "SICONOS_FRICTION_3D_NSGS_GRAPH",
                "Parallel FC3D_NSGS using graph coloring", fc3d_nsgs_graph_init_wrap,
                fc3d_nsgs_graph_solve_wrap, fc3d_nsgs_graph_free_wrap,
                NULL,                  /* error function */
                fc3d_nsgs_set_default, /* set_default */
                1000,                  /* default_max_iter */
                1e-4,                  /* default_tol */
                0 /* is_local_solver */)
