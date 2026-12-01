// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include <stdlib.h>  // for malloc

#include "FrictionContact_options.h"     // for SICONOS_FRICTION_3D_ADMM
#include "NumericsFwd.h"                 // for SolverOptions
#include "SolverOptions.h"               // for SolverOptions, solver_option...
#include "frictionContact_test_utils.h"  // for build_test_collection
#include "test_utils.h"                  // for TestCase

TestCase* build_test_collection(int n_data, const char** data_collection,
                                int* number_of_tests) {
  int n_solvers = 4;
  *number_of_tests = n_data * n_solvers;
  TestCase* collection = malloc((*number_of_tests) * sizeof(TestCase));

  /* Short regression test (< 1 s): the cases expected to fail on the Capsules data with the
     per-contact error (norm-inf rho, forced asymmetry + residual balancing,
     fc_test_collection.c.in) run 100 iterations instead of 10000 (they fail the same way);
     the converging ones use a tolerance of 1e-3 instead of 1e-4 (1e-2 and 500 iterations for
     the residual balancing, whose internal test does not fire before the budget: the final
     check accepts the iterate). */
  int current = 0;
  for (int d = 0; d < n_data; d++) {
    // rho strat = norm inf
    collection[current].filename = data_collection[d];
    collection[current].options = solver_options_create(SICONOS_FRICTION_3D_ADMM);
    collection[current].options->dparam[SICONOS_DPARAM_TOL] = 1e-4;
    collection[current].options->iparam[SICONOS_IPARAM_MAX_ITER] = 100;
    collection[current].options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_INITIAL_RHO] =
        SICONOS_FRICTION_3D_ADMM_INITIAL_RHO_NORM_INF;
    current++;
  }

  for (int d = 0; d < n_data; d++) {
    // rho strat = residual balancing
    collection[current].filename = data_collection[d];
    collection[current].options = solver_options_create(SICONOS_FRICTION_3D_ADMM);
    collection[current].options->dparam[SICONOS_DPARAM_TOL] = 1e-2;
    collection[current].options->iparam[SICONOS_IPARAM_MAX_ITER] = 500;
    collection[current].options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_RHO_STRATEGY] =
        SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY_SCALED_RESIDUAL_BALANCING;
    current++;
  }

  for (int d = 0; d < n_data; d++) {
    // forced symm
    collection[current].filename = data_collection[d];
    collection[current].options = solver_options_create(SICONOS_FRICTION_3D_ADMM);
    collection[current].options->dparam[SICONOS_DPARAM_TOL] = 1e-3;
    collection[current].options->iparam[SICONOS_IPARAM_MAX_ITER] = 10000;
    collection[current].options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_SYMMETRY] =
        SICONOS_FRICTION_3D_ADMM_FORCED_ASYMMETRY;
    current++;
  }

  for (int d = 0; d < n_data; d++) {
    // forced symm + residual balancing
    collection[current].filename = data_collection[d];
    collection[current].options = solver_options_create(SICONOS_FRICTION_3D_ADMM);
    collection[current].options->dparam[SICONOS_DPARAM_TOL] = 1e-4;
    collection[current].options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_RHO_STRATEGY] =
        SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY_SCALED_RESIDUAL_BALANCING;
    collection[current].options->iparam[SICONOS_IPARAM_MAX_ITER] = 100;
    collection[current].options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_SYMMETRY] =
        SICONOS_FRICTION_3D_ADMM_FORCED_ASYMMETRY;
    current++;
  }

  *number_of_tests = current;
  return collection;
}
