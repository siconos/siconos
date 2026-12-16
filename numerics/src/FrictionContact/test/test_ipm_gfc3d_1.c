// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include <float.h>   // for DBL_EPSILON
#include <math.h>    // for fabs, sqrt
#include <stdlib.h>  // for malloc

#include "FrictionContact_options.h"     // for SICONOS_GLOBAL_FRICTION_3D_ADMM
#include "NumericsFwd.h"                 // for SolverOptions
#include "SolverOptions.h"               // for solver_options_create, Solve...
#include "frictionContact_test_utils.h"  // for build_test_collection
#include "test_utils.h"                  // for TestCase

TestCase* build_test_collection(int n_data, const char** data_collection,
                                int* number_of_tests) {
  /* with the NSN polishing (default), then without; with the LDL^T of the 2x2 matrix instead
     of the Cholesky of the Schur complement on v (default when CHOLMOD is built, used on the
     FEM problems: docs/devel/GLOBAL_FRICTION_CONTACT.md#ipm-linear-systems) */
  int n_solvers = 3;
  *number_of_tests = n_data * n_solvers;
  TestCase* collection = (TestCase*)malloc((*number_of_tests) * sizeof(TestCase));

  int current = 0;
  for (int d = 0; d < n_data; d++) {
    // GFC3D,IPM
    collection[current].filename = data_collection[d];
    collection[current].options = solver_options_create(SICONOS_GLOBAL_FRICTION_3D_IPM_FP);
    //   collection[current].options->dparam[SICONOS_DPARAM_TOL] = 1e-10;
    // collection[current].options->iparam[SICONOS_IPARAM_MAX_ITER] = 200;
    current++;
  }
  for (int d = 0; d < n_data; d++) {
    // GFC3D,IPM, without the NSN polishing: the IPM alone
    collection[current].filename = data_collection[d];
    collection[current].options = solver_options_create(SICONOS_GLOBAL_FRICTION_3D_IPM_FP);
    collection[current].options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_POLISH] =
        SICONOS_FRICTION_3D_IPM_POLISH_NO;
    current++;
  }
  for (int d = 0; d < n_data; d++) {
    collection[current].filename = data_collection[d];
    collection[current].options = solver_options_create(SICONOS_GLOBAL_FRICTION_3D_IPM_FP);
    collection[current].options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_NEWTON_FACTORIZATION] =
        SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_NEW;
    current++;
  }

  return collection;
}
