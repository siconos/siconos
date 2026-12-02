// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include <stdlib.h>  // for malloc

#include "MixedProblems_options.h"    // for SICONOS_MIXED_NSN
#include "Plasticity_options.h"       // for PLASTICITY_NSN_RHO_FACTOR, ...
#include "SolverOptions.h"            // for solver_options_create, ...
#include "mixedProblem_test_utils.h"  // for build_test_collection
#include "test_utils.h"               // for TestCase

/* SICONOS_MIXED_NSN from a cold start: default options (watchdog, rho factor 1 of the full
   steps), rho factor 10 (the watchdog falls back to 1 when the full steps stall), and full
   Newton steps only (PLASTICITY_NSN_GLOBALIZATION_NONE). The merit line search alone
   (PLASTICITY_NSN_GLOBALIZATION_MERIT) stalls at 3e-3 / 2e-2 after 500 iterations on the
   first and third problems: not in the collection. */
TestCase* build_test_collection(int n_data, const char** data_collection,
                                int* number_of_tests) {
  int n_solvers = 3;
  *number_of_tests = n_data * n_solvers;
  TestCase* collection = malloc((*number_of_tests) * sizeof(TestCase));

  int current = 0;
  for (int d = 0; d < n_data; d++) {
    collection[current].filename = data_collection[d];
    collection[current].will_fail = 0;
    collection[current].options = solver_options_create(SICONOS_MIXED_NSN);
    current++;
  }
  for (int d = 0; d < n_data; d++) {
    collection[current].filename = data_collection[d];
    collection[current].will_fail = 0;
    collection[current].options = solver_options_create(SICONOS_MIXED_NSN);
    collection[current].options->dparam[PLASTICITY_NSN_RHO_FACTOR] = 10.;
    current++;
  }
  for (int d = 0; d < n_data; d++) {
    collection[current].filename = data_collection[d];
    collection[current].will_fail = 0;
    collection[current].options = solver_options_create(SICONOS_MIXED_NSN);
    collection[current].options->iparam[PLASTICITY_NSN_GLOBALIZATION] =
        PLASTICITY_NSN_GLOBALIZATION_NONE;
    collection[current].options->iparam[SICONOS_IPARAM_MAX_ITER] = 100;
    current++;
  }
  return collection;
}
