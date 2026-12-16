// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include <stdlib.h>  // for malloc

#include "FrictionContact_options.h"     // for SICONOS_FRICTION_3D_NSN_AC
#include "NumericsFwd.h"                 // for SolverOptions
#include "SolverOptions.h"               // for solver_options_create, Solve...
#include "frictionContact_test_utils.h"  // for build_test_collection
#include "test_utils.h"                  // for TestCase

TestCase* build_test_collection(int n_data, const char** data_collection,
                                int* number_of_tests) {
  int n_solvers = 6;
  *number_of_tests = n_data * n_solvers;
  TestCase* collection = (TestCase*)calloc((size_t)(*number_of_tests), sizeof(TestCase));

  int current = 0;
  for (int d = 0; d < n_data; d++) {
    collection[current].filename = data_collection[d];
    collection[current].options = solver_options_create(SICONOS_FRICTION_3D_NSN_AC);
    collection[current].options->dparam[SICONOS_DPARAM_TOL] = 1e-5;
    collection[current].options->iparam[SICONOS_IPARAM_MAX_ITER] = 10000;
    current++;
  }

  for (int d = 0; d < n_data; d++) {
    collection[current].filename = data_collection[d];
    collection[current].options = solver_options_create(SICONOS_FRICTION_3D_NSN_AC_NEW);
    collection[current].options->dparam[SICONOS_DPARAM_TOL] = 1e-5;
    collection[current].options->iparam[SICONOS_IPARAM_MAX_ITER] = 10000;
    current++;
    if (d >= 4 && d < 9)  // Capsules: fail with or without MUMPS (4.9.2, 5.8.2)
      collection[current - 1].will_fail = 1;
  }

  for (int d = 0; d < n_data; d++) {
    collection[current].filename = data_collection[d];
    collection[current].options = solver_options_create(SICONOS_FRICTION_3D_NSN_AC);
    collection[current].options->dparam[SICONOS_DPARAM_TOL] = 1e-3;
    collection[current].options->iparam[SICONOS_IPARAM_MAX_ITER] = 1000;
    current++;
  }

  for (int d = 0; d < n_data; d++) {
    collection[current].filename = data_collection[d];
    collection[current].options = solver_options_create(SICONOS_FRICTION_3D_NSN_AC_NEW);
    collection[current].options->dparam[SICONOS_DPARAM_TOL] = 1e-3;
    collection[current].options->iparam[SICONOS_IPARAM_MAX_ITER] = 1000;
    current++;
    if (d >= 4 && d < 9)  // Capsules: fail with or without MUMPS (4.9.2, 5.8.2)
      collection[current - 1].will_fail = 1;
  }

  for (int d = 0; d < n_data; d++) {
    collection[current].filename = data_collection[d];
    collection[current].options = solver_options_create(SICONOS_FRICTION_3D_NSN_FB);
    collection[current].options->dparam[SICONOS_DPARAM_TOL] = 1e-3;
    collection[current].options->iparam[SICONOS_IPARAM_MAX_ITER] = 1000;
    current++;
  }

  for (int d = 0; d < n_data; d++) {
    collection[current].filename = data_collection[d];
    collection[current].options = solver_options_create(SICONOS_FRICTION_3D_NSN_NM);
    collection[current].options->dparam[SICONOS_DPARAM_TOL] = 1e-3;
    collection[current].options->iparam[SICONOS_IPARAM_MAX_ITER] = 1000;
    current++;
  }

  /* Not converged within the budgets below (10 iterations): reported as failures since
     the Newton loop sets info = 1 when the iterations run out (before, info stayed 0 and
     these cases "succeeded" with residuals up to 13). Data indices of data_collection_1.c:
     4-8 Capsules, 9-11, 14, 15, 18-20 Rover, 24 Confeti. Blocks: 0 AC (tol 1e-5), 1 AC_NEW,
     2 AC (tol 1e-3), 3 AC_NEW, 4 FB, 5 NM. */
  {
    const int capsules[] = {4, 5, 6, 7, 8};
    const int fb[] = {4, 5, 6, 7, 8, 9, 10, 11, 14, 15, 18, 19, 20, 24};
    const int nm[] = {4, 5, 6, 7, 8, 9, 10, 11, 14, 24};
    for (int k = 0; k < 5; k++) {
      collection[0 * n_data + capsules[k]].will_fail = 1;
      collection[2 * n_data + capsules[k]].will_fail = 1;
    }
    for (int k = 0; k < (int)(sizeof(fb) / sizeof(fb[0])); k++)
      collection[4 * n_data + fb[k]].will_fail = 1;
    for (int k = 0; k < (int)(sizeof(nm) / sizeof(nm[0])); k++)
      collection[5 * n_data + nm[k]].will_fail = 1;
  }

  /* Short regression test (< 1 s): at most 10 Newton iterations, 40 for NSN_AC_NEW (it
     needs ~30 on Confeti-ex13), 10 for the cases expected to fail; the budgets above were up
     to 10000, and on the Capsules data the iterations ran to the budget (15 s in all). */
  for (int i = 0; i < current; i++) {
    const int cap = collection[i].will_fail                                               ? 10
                    : (collection[i].options->solverId == SICONOS_FRICTION_3D_NSN_AC_NEW) ? 40
                                                                                          : 10;
    if (collection[i].options->iparam[SICONOS_IPARAM_MAX_ITER] > cap)
      collection[i].options->iparam[SICONOS_IPARAM_MAX_ITER] = cap;
  }

  *number_of_tests = current;
  return collection;
}
