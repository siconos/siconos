// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include <math.h>    // for fabs
#include <stdio.h>   // for printf
#include <stdlib.h>  // for free, malloc
#include <string.h>  // for NULL, memcpy

#include "FrictionContactProblem.h"                       // for FrictionCon...
#include "NumericsFwd.h"                                  // for SecondOrder...
#include "NumericsVector.h"                               // for NV_alloc, NV_memcpy...
#include "SOCLCP_Solvers.h"                               // for soclcp_nsgs
#include "SOCLCP_cst.h"                                   // for SICONOS_SOC...
#include "SecondOrderConeLinearComplementarityProblem.h"  // for SecondOrder...
#include "SiconosBlas.h"                                  // for cblas_dnrm2
#include "SolverOptions.h"                                // for SolverOptions
#include "fc3d_Solvers.h"
#include "fc3d_compute_error.h"  // for fc3d_comput...
#include "numerics_verbose.h"

/* Solver registration system */
#include "numerics_errors.h"
#include "solver_registry.h"

/** pointer to function used to call internal solver for proximal point solver */
typedef void (*soclcp_InternalSolverPtr)(SecondOrderConeLinearComplementarityProblem*, double*,
                                         double*, int*, SolverOptions*);

void fc3d_SOCLCP(FrictionContactProblem* problem, double* reaction, double* velocity,
                 int* info, SolverOptions* options) {
  /* int and double parameters */
  double* dparam = options->dparam;

  /* Number of contacts */
  int nc = problem->numberOfContacts;

  /* Tolerance */
  double tolerance = dparam[SICONOS_DPARAM_TOL];
  /*****  Fixed Point Iterations *****/
  double error = 1.; /* Current error */

  soclcp_InternalSolverPtr internalsolver;

  SecondOrderConeLinearComplementarityProblem* soclcp =
      (SecondOrderConeLinearComplementarityProblem*)malloc(
          sizeof(SecondOrderConeLinearComplementarityProblem));
  soclcp->n = problem->numberOfContacts * problem->dimension;
  soclcp->nc = problem->numberOfContacts;
  soclcp->M = problem->M;
  soclcp->q = NV_alloc(soclcp->n);
  soclcp->tau = problem->mu;
  soclcp->coneIndex = (unsigned int*)malloc((size_t)(soclcp->nc + 1) * sizeof(unsigned int));

  NV_memcpy(soclcp->q, problem->q, soclcp->n);

  for (int i = 0; i <= soclcp->nc; ++i) {
    soclcp->coneIndex[i] = (unsigned int)(3 * i);
  }

  options->solverId = SICONOS_SOCLCP_NSGS;
  // if (options->solverId == SICONOS_SOCLCP_NSGS)
  // This is the only allowed option, at the time
  {
    if (verbose == 1)
      printf(
          " ========================== Call NSGS solver SOCLCP problem "
          "==========================\n");
    internalsolver = &soclcp_nsgs;
    // internalsolver_options->internalSolvers->dWork = options->dWork;
  }
  /* else */
  /* { */
  /*   fprintf(stderr, "Numerics, fc3d_SOCLCP failed. Unknown internal solver.\n"); */
  /*   exit(EXIT_FAILURE); */
  /* } */
  (*internalsolver)(soclcp, reaction, velocity, info, options);

  error = options->dparam[SICONOS_DPARAM_RESIDU];
  double real_error = 0.0;

  fc3d_compute_error(problem, reaction, velocity, tolerance, options, &real_error);

  if (options->callback) {
    options->callback->collectStatsIteration(options->callback->env, (size_t)(nc * 3),
                                             reaction, velocity, error, NULL);
  }

  if (verbose > 0) {
    printf("--------------- FC3D - SOCLCP - # Iteration %i Final Residual = %14.7e\n",
           options->iparam[SICONOS_IPARAM_ITER_DONE], error);
    printf(
        "--------------- FC3D - SOCLCP - #              error of the real problem = %14.7e\n",
        real_error);
    printf(
        "--------------- FC3D - SOCLCP - #              gap with the real problem = %14.7e\n",
        fabs(real_error - error));
  }

  free(soclcp->q);
  free(soclcp->coneIndex);
  free(soclcp);
  dparam[SICONOS_DPARAM_RESIDU] = error;
  dparam[2] = fabs(real_error - error);
}

/* ===========================================================================
 * Solver Registration
 * ===========================================================================
 */

static int fc3d_soclcp_solve_wrap(void* problem, double* reaction, double* velocity,
                                  SolverOptions* options) {
  int info = NUMERICS_OK;
  fc3d_SOCLCP((FrictionContactProblem*)problem, reaction, velocity, &info, options);
  return info;
}

static void fc3d_soclcp_set_default(SolverOptions* options) {
  /* Set up internal solver for SOCLCP NSGS */
  options->numberOfInternalSolvers = 1;
  options->internalSolvers = calloc(1, sizeof(SolverOptions*));
  options->internalSolvers[0] =
      solver_options_create(SICONOS_SOCLCP_ProjectionOnConeWithLocalIteration);
  options->internalSolvers[0]->dparam[SICONOS_DPARAM_SOCLCP_PROJECTION_RHO] = 0.;
}

REGISTER_SOLVER(SICONOS_FRICTION_3D_SOCLCP, "FC3D_SOCLCP",
                "Second Order Cone LCP for 3D Friction Contact", NULL, /* init_wrap */
                fc3d_soclcp_solve_wrap, NULL,                          /* free_wrap */
                NULL,                                                  /* err_fn */
                fc3d_soclcp_set_default, 1000,                         /* default_max_iter */
                1e-4,                                                  /* default_tol */
                0);                                                    /* is_local_solver */
