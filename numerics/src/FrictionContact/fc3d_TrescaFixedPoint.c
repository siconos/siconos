// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include <assert.h>  // for assert
#include <math.h>    // for fmax
#include <stdio.h>   // for printf, NULL
#include <stdlib.h>  // for malloc

#include "FrictionContact_options.h"
#include "Friction_tools.h"      // for ComputeErrorPtr
#include "NumericsFwd.h"         // for SolverOptions, FrictionContactPr...
#include "NumericsVector.h"      // for NV_alloc, NV_memcpy...
#include "SiconosBlas.h"         // for cblas_dnrm2
#include "SolverOptions.h"       // for SolverOptions, solver_options_cr...
#include "fc3d_Solvers.h"        // for fc3d_set_internalsolver_tolerance
#include "fc3d_compute_error.h"  // for fc3d_compute_error
#include "numerics_errors.h"
#include "numerics_verbose.h"
#include "safe_casts.h"
#include "solver_registry.h"

int fc3d_TrescaFixedPoint(FrictionContactProblem* problem, double* reaction, double* velocity,
                          int* info, SolverOptions* options) {
  /* int and double parameters */
  int* iparam = options->iparam;
  double* dparam = options->dparam;

  /* Number of contacts */
  size_t nc = to_size_t(problem->numberOfContacts);

  /* Maximum number of iterations */
  int itermax = iparam[SICONOS_IPARAM_MAX_ITER];
  /* Tolerance */
  double tolerance = dparam[SICONOS_DPARAM_TOL];

  if (options->numberOfInternalSolvers < 1) {
    return numerics_error(
        "fc3d_TrescaFixedpoint",
        "The Tresca Fixed Point method needs options for the internal solvers; "
        "please check your options.");
  }

  SolverOptions* internalsolver_options = options->internalSolvers[0];

  if (verbose) solver_options_print(options);

  /*****  Fixed Point Iterations *****/
  int iter = 0;      /* Current iteration number */
  double error = 1.; /* Current error */
  int hasNotConverged = 1;

  internalSolverPtr internalsolver = 0;
  // dwork will be used to save friction threshold
  options->dWork = NV_alloc(nc);
  options->dWorkSize = nc;
  double* mu = options->dWork;
  // Warning : same dwork for current and internal solver !!
  internalsolver_options->dWork = mu;

  if (internalsolver_options->solverId == SICONOS_FRICTION_3D_NSGS) {
    if (verbose > 0)
      printf(
          " ========================== Call NSGS solver for Friction-Contact 3D problem "
          "==========================\n");
    internalsolver = &fc3d_nsgs;
  } else if (internalsolver_options->solverId == SICONOS_FRICTION_3D_CONVEXQP_PG_CYLINDER) {
    if (verbose > 0)
      printf(
          " ========================== Call ConvexQP PG solver for Friction-Contact 3D "
          "problem ==========================\n");
    internalsolver = &fc3d_ConvexQP_ProjectedGradient_Cylinder;
  } else if (internalsolver_options->solverId == SICONOS_FRICTION_3D_VI_FPP_Cylinder) {
    if (verbose > 0)
      printf(
          " ========================== Call VI FPP solver for Friction-Contact 3D problem "
          "==========================\n");
    internalsolver = &fc3d_VI_FixedPointProjection_Cylinder;
  } else {
    return numerics_error("fc3d_TrescaFixedpoint", "Unknown internal solver.");
  }

  int cumul_internal = 0;

  while ((iter < itermax) && (hasNotConverged > 0)) {
    ++iter;

    /* Compute the value of the initial value friction threshold*/
    for (size_t ic = 0; ic < nc; ic++) mu[ic] = fmax(0.0, problem->mu[ic] * reaction[ic * 3]);

    if (verbose > 0) printf("norm of mu = %10.5e \n", NV_nrm2(to_blasint(nc), mu));

    fc3d_set_internalsolver_tolerance((int)nc, options, internalsolver_options, error);

    (*internalsolver)(problem, reaction, velocity, info, internalsolver_options);

    cumul_internal += internalsolver_options->iparam[SICONOS_IPARAM_ITER_DONE];

    /* **** Criterium convergence **** */

    fc3d_compute_error(problem, reaction, velocity, tolerance, options, &error);

    if (options->callback) {
      options->callback->collectStatsIteration(options->callback->env, nc * 3, reaction,
                                               velocity, error, NULL);
    }

    if (error < tolerance) hasNotConverged = 0;
    *info = hasNotConverged;

    if (verbose > 0) {
      numerics_printf("---- FC3D - TFP - | %3d | %14.7e | %7.3e |", iter, error, tolerance);
      if (!hasNotConverged) {
        numerics_printf("---- FC3D - TFP - Internal iteration = %i", cumul_internal);
      }
    }
  }
  mu = NULL;
  internalsolver_options->dWork = NULL;
  dparam[SICONOS_DPARAM_RESIDU] = error;
  iparam[SICONOS_IPARAM_ITER_DONE] = iter;
  return 0;
}

void fc3d_tresca_fixed_point_set_default(SolverOptions* options) {
  options->iparam[SICONOS_FRICTION_3D_IPARAM_INTERNAL_ERROR_STRATEGY] =
      SICONOS_FRICTION_3D_INTERNAL_ERROR_STRATEGY_ADAPTIVE;
  options->dparam[SICONOS_FRICTION_3D_DPARAM_INTERNAL_ERROR_RATIO] = 10.0;

  // Internal solver - allocate if needed
  if (options->numberOfInternalSolvers == 0) {
    options->numberOfInternalSolvers = 1;
    options->internalSolvers = calloc(1, sizeof(SolverOptions*));
  } else {
    solver_options_delete(options->internalSolvers[0]);
  }
  // internal solver
  assert(options->numberOfInternalSolvers == 1);
  options->internalSolvers[0] = solver_options_create(SICONOS_FRICTION_3D_NSGS);
  options->internalSolvers[0]->iparam[SICONOS_IPARAM_MAX_ITER] = 1000;
  /* plain sweeps on the Tresca subproblems (the default AUTO of FC3D_NSGS is Nesterov) */
  options->internalSolvers[0]->iparam[SICONOS_FRICTION_3D_NSGS_IPARAM_ACCELERATION] =
      SICONOS_FRICTION_3D_NSGS_ACCELERATION_NONE;

  // internal solver of the internal solver
  assert(options->internalSolvers[0]->numberOfInternalSolvers == 1);
  solver_options_delete(options->internalSolvers[0]->internalSolvers[0]);
  options->internalSolvers[0]->internalSolvers[0] = solver_options_create(
      SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnCylinderWithLocalIteration);
  options->internalSolvers[0]->internalSolvers[0]->iparam[SICONOS_IPARAM_MAX_ITER] = 50;
  options->internalSolvers[0]->internalSolvers[0]->dparam[SICONOS_DPARAM_TOL] = 1e-14;
}

/* ===========================================================================
 * Solver Registration
 * ===========================================================================
 */

static int fc3d_tfp_init_wrap(void* problem, SolverOptions* options) {
  /* fc3d_tresca_fixed_point_set_default already called by solver_options_create: calling it
   * again here, at each driver call, reset the options set by the user */
  (void)problem;
  (void)options;
  return NUMERICS_OK;
}

static int fc3d_tfp_solve_wrap(void* problem, double* reaction, double* velocity,
                               SolverOptions* options) {
  int info = NUMERICS_OK;
  fc3d_TrescaFixedPoint((FrictionContactProblem*)problem, reaction, velocity, &info, options);
  return info;
}

static void fc3d_tfp_free_wrap(void* problem, SolverOptions* options) {
  (void)problem;
  (void)options;
}

REGISTER_SOLVER(SICONOS_FRICTION_3D_TFP, "FC3D_TFP",
                "Tresca Fixed Point for 3D Friction Contact", fc3d_tfp_init_wrap,
                fc3d_tfp_solve_wrap, fc3d_tfp_free_wrap, NULL,
                fc3d_tresca_fixed_point_set_default, /* set_default */
                1000,                                /* default_max_iter */
                1e-4,                                /* default_tol */
                0 /* is_local_solver */);
