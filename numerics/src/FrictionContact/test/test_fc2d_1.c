// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include <stdlib.h>  // for malloc
#include <string.h>  // for strstr

#include "FrictionContact_options.h"     // for SICONOS_FRICTION_2D_CPG, SIC...
#include "NumericsFwd.h"                 // for SolverOptions
#include "SolverOptions.h"               // for solver_options_create, Solve...
#include "frictionContact_test_utils.h"  // for build_test_collection
#include "test_utils.h"                  // for TestCase

TestCase* build_test_collection(int n_data, const char** data_collection,
                                int* number_of_tests) {
  int solvers[] = {SICONOS_FRICTION_2D_NSGS};

  int n_solvers = (int)(sizeof(solvers) / sizeof(solvers[0]));

  *number_of_tests = n_data * (n_solvers + 1);
  TestCase* collection = (TestCase*)malloc((*number_of_tests) * sizeof(TestCase));

  int current = 0;
  // tol and maxiter used in tests are the same for all solvers.

  for (int s = 0; s < n_solvers; ++s) {
    for (int d = 0; d < n_data; d++) {
      collection[current].filename = data_collection[d];
      collection[current].options = solver_options_create(solvers[s]);
      collection[current].options->dparam[SICONOS_DPARAM_TOL] = 1e-5;
      collection[current].options->iparam[SICONOS_IPARAM_MAX_ITER] = 10000;
      current++;
    }
  }
  for (int d = 0; d < n_data; d++) {
    collection[current].filename = data_collection[d];
    collection[current].options = solver_options_create(SICONOS_FRICTION_2D_NSGS);
    collection[current].options->dparam[SICONOS_DPARAM_TOL] = 1e-5;
    collection[current].options->iparam[SICONOS_IPARAM_MAX_ITER] = 10000;
    collection[current].options->iparam[SICONOS_FRICTION_3D_NSGS_FREEZING_CONTACT] = 20;
    current++;
  }

  /* Short regression test (< 1 s): granularflowonwall_07002 (the largest problem, slow linear
     convergence) to 1e-2 with at most 1000 sweeps (1e-5 took 1800 sweeps, and 10000 with
     freezing: 1.7 s; 1e-3 still needs ~950 sweeps) */
  for (int i = 0; i < current; i++)
    if (strstr(collection[i].filename, "07002")) {
      collection[i].options->dparam[SICONOS_DPARAM_TOL] = 1e-2;
      collection[i].options->iparam[SICONOS_IPARAM_MAX_ITER] = 1000;
    }

  *number_of_tests = current;

  return collection;
}
