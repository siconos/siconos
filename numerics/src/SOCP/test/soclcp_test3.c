// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include <stdio.h>  // for printf, fclose, fopen, FILE

#include "NumericsFwd.h"           // for SolverOptions
#include "SOCLCP_cst.h"            // for SICONOS_SOCLCP_NSGS, SICONOS_SOCLC...
#include "SolverOptions.h"         // for SolverOptions, solver_options_delete
#include "soclcp_test_function.h"  // for soclcp_test_function

int main(void) {
  int info = 0;
  printf("Test on ./data/Capsules-i122-1617.dat \n");

  FILE* finput = fopen("./data/Capsules-i122-1617.dat", "r");
  SolverOptions* options = solver_options_create(SICONOS_SOCLCP_NSGS);
  /* regression test of the solver path (NSGS, projection with local iterations, relaxation): a
     loose tolerance keeps it short. With the per-contact error, 1e-3 takes ~200 sweeps
     (0.2 s); 1e-5 needs 1.4e5 to 2e5 sweeps (30 to 50 s) on this problem, whose lightly
     loaded contacts converge last. */
  options->dparam[SICONOS_DPARAM_TOL] = 1e-03;
  options->iparam[SICONOS_IPARAM_MAX_ITER] = 10000;
  options->iparam[8] = 1;
  options->dparam[8] = 1.3;
  solver_options_update_internal(options, 0,
                                 SICONOS_SOCLCP_ProjectionOnConeWithLocalIteration);
  options->internalSolvers[0]->dparam[SICONOS_DPARAM_TOL] = 1e-16;
  options->internalSolvers[0]->iparam[SICONOS_IPARAM_MAX_ITER] = 100;
  info = soclcp_test_function(finput, options);

  solver_options_delete(options);
  options = NULL;

  fclose(finput);
  printf("\nEnd of test on ./data/Capsules-i122-1617.dat \n");
  return info;
}
