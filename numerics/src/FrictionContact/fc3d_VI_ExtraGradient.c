// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include <stdio.h>   // for printf
#include <stdlib.h>  // for free, malloc

#include "FrictionContactProblem.h"        // for FrictionContactProblem
#include "FrictionContactProblem_as_VI.h"  // for FrictionContactProblem_as_VI
#include "NumericsFwd.h"                   // for VariationalInequality
#include "NumericsVector.h"
#include "SiconosBlas.h"                    // for cblas_dnrm2
#include "SolverOptions.h"                  // for SolverOptions, SICONOS_DP...
#include "VariationalInequality.h"          // for VariationalInequality
#include "VariationalInequality_Solvers.h"  // for variationalInequality_Ext...
#include "fc3d_Solvers.h"
#include "fc3d_compute_error.h"  // for fc3d_compute_error
#include "numerics_verbose.h"

/* Solver registration system */
#include "numerics_errors.h"
#include "solver_registry.h"

void fc3d_VI_ExtraGradient(FrictionContactProblem* problem, double* reaction, double* velocity,
                           int* info, SolverOptions* options) {
  /* Number of contacts */
  int nc = problem->numberOfContacts;
  /* Dimension of the problem */
  int n = 3 * nc;

  VariationalInequality* vi = (VariationalInequality*)malloc(sizeof(VariationalInequality));

  // vi.self = &vi;
  vi->F = &Function_VI_FC3D;
  vi->ProjectionOnX = &Projection_VI_FC3D;

  double error = 1e24;

  FrictionContactProblem_as_VI* fc3d_as_vi =
      (FrictionContactProblem_as_VI*)malloc(sizeof(FrictionContactProblem_as_VI));
  vi->env = fc3d_as_vi;
  vi->size = n;

  /*Set the norm of the VI to the norm of problem->q  */
  vi->normVI = NV_nrm2(n, problem->q);
  vi->istheNormVIset = 1;

  fc3d_as_vi->vi = vi;
  fc3d_as_vi->fc3d = problem;

  variationalInequality_ExtraGradient(vi, reaction, velocity, info, options);

  /* **** Criterium convergence **** */
  fc3d_compute_error(problem, reaction, velocity, options->dparam[SICONOS_DPARAM_TOL], options,
                     &error);

  if (verbose > 0) {
    printf(
        "--------------- FC3D - VI Extra Gradient (VI_EG) - #Iteration %i Final Residual = "
        "%14.7e\n",
        options->iparam[SICONOS_IPARAM_ITER_DONE], options->dparam[SICONOS_DPARAM_RESIDU]);
  }
  free(vi);
  free(fc3d_as_vi);
}

/* ===========================================================================
 * Solver Registration
 * ===========================================================================
 */

static int fc3d_vi_eg_solve_wrap(void* problem, double* reaction, double* velocity,
                                 SolverOptions* options) {
  int info = NUMERICS_OK;
  fc3d_VI_ExtraGradient((FrictionContactProblem*)problem, reaction, velocity, &info, options);
  return info;
}

static void fc3d_vi_eg_set_default(SolverOptions* options) {
  (void)options;
  /* No special defaults needed - uses standard SolverOptions */
  variationalInequality_ExtraGradient_set_default(options);
}

REGISTER_SOLVER(SICONOS_FRICTION_3D_VI_EG, "FC3D_VI_EG",
                "VI Extra Gradient for 3D Friction Contact", NULL, /* init_wrap */
                fc3d_vi_eg_solve_wrap, NULL,                       /* free_wrap */
                NULL,                                              /* err_fn */
                fc3d_vi_eg_set_default, 1000,                      /* default_max_iter */
                1e-4,                                              /* default_tol */
                0);                                                /* is_local_solver */
