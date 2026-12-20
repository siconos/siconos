// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/* APGD for the global friction-contact problem without W (velocity update, as gfc3d_nsgs()):
 * fc3d_apgd_with_product() on the reduced problem with the product W x = H^T (Z x),
 * Z = M^{-1} H (gfc3d_reduced_operator.h); the global velocity v = v_free + Z r at the end.
 * Same iterates as GFC3D_APGD_WR up to rounding. docs/devel/FRICTION_CONTACT.md#apgd-global */

#include <assert.h>  // for assert
#include <string.h>  // for memset

#include "FrictionContactProblem.h"        // for FrictionContactProblem
#include "FrictionContact_options.h"       // for SICONOS_GLOBAL_FRICTION_3D_APGD
#include "GlobalFrictionContactProblem.h"  // for GlobalFrictionContactProblem
#include "NumericsMatrix.h"                // for NM_tgemv, NM_LU_solve
#include "NumericsVector.h"                // for NV_copy, NV_nrm2
#include "SolverOptions.h"                 // for SolverOptions
#include "fc3d_Solvers.h"                  // for fc3d_apgd_with_product
#include "gfc3d_Solvers.h"                 // for gfc3d_apgd
#include "gfc3d_compute_error.h"           // for gfc3d_compute_error
#include "gfc3d_reduced_operator.h"        // for GFC3D_ReducedOperator
#include "numerics_errors.h"               // for NUMERICS_OK
#include "solver_registry.h"               // for REGISTER_SOLVER_3VAR

void gfc3d_apgd(GlobalFrictionContactProblem* problem, double* reaction, double* velocity,
                double* globalVelocity, int* info, SolverOptions* options) {
  const int nc = problem->numberOfContacts;
  const int n = problem->M->size0;
  const int m = 3 * nc;
  assert(problem->dimension == 3);

  if (nc == 0) {
    /* no contact: v = M^{-1} q */
    NV_copy(n, problem->q, globalVelocity);
    NumericsMatrix* Ms = NM_copy(problem->M);
    *info = NM_LU_solve(Ms, globalVelocity, 1);
    NM_free(Ms);
    options->dparam[SICONOS_DPARAM_RESIDU] = 0.0;
    options->iparam[SICONOS_IPARAM_ITER_DONE] = 0;
    return;
  }

  GFC3D_ReducedOperator op;
  *info = gfc3d_reduced_operator_init(&op, problem);
  if (*info) {
    gfc3d_reduced_operator_free(&op);
    return;
  }

  /* reduced problem seen by APGD: diagonal blocks of W (balance of the error), q_red, mu */
  FrictionContactProblem reduced;
  memset(&reduced, 0, sizeof(reduced));
  reduced.dimension = 3;
  reduced.numberOfContacts = nc;
  reduced.M = op.W_diag;
  reduced.q = op.q_red;
  reduced.mu = problem->mu;

  fc3d_apgd_with_product(&reduced, reaction, velocity, info, options,
                         gfc3d_reduced_operator_product, &op);

  /* global velocity and local velocity from the final reaction */
  gfc3d_reduced_operator_velocity(&op, reaction, globalVelocity);
  NV_copy(m, problem->b, velocity);
  NM_tgemv(1.0, op.Hs, globalVelocity, 1.0, velocity);

  /* error of the global problem, as the _WR solvers */
  double norm_q = NV_nrm2(n, problem->q);
  double norm_b = NV_nrm2(m, problem->b);
  double error = 0.0;
  gfc3d_compute_error(problem, reaction, velocity, globalVelocity,
                      options->dparam[SICONOS_DPARAM_TOL], options, norm_q, norm_b, &error);
  options->dparam[SICONOS_DPARAM_RESIDU] = error;

  gfc3d_reduced_operator_free(&op);
}

REGISTER_SOLVER_3VAR(SICONOS_GLOBAL_FRICTION_3D_APGD, "GFC3D_APGD",
                     "APGD for 3D Global Friction Contact, product W x = H^T M^{-1} H x "
                     "without W (velocity update)",
                     NULL, NULL, NULL, NULL, /* dispatched by gfc3d_driver */
                     fc3d_apgd_set_default,  /* set_default */
                     20000,                  /* default_max_iter */
                     1e-6,                   /* default_tol */
                     0 /* is_local_solver */);
