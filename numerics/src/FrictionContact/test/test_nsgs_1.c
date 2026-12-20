// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include <stdlib.h>  // for malloc

#include "FrictionContact_options.h"       // for SICONOS_FRICTION_3D_ONECONTA...
#include "NonSmoothGaussSeidel_options.h"  // for SICONOS_FRICTION_3D_INTERNAL_E...
#include "SolverOptions.h"                 // for SolverOptions, solver_option...
#include "frictionContact_test_utils.h"    // for build_test_collection
#include "test_utils.h"                    // for TestCase

TestCase* build_test_collection(int n_data, const char** data_collection,
                                int* number_of_tests) {
  int n_solvers = 8;
  *number_of_tests = n_data * n_solvers;
  TestCase* collection = calloc(*number_of_tests, sizeof(TestCase));

  // "External" solver parameters
  // -> same values for all tests.

  // The differences between tests are only for internal solvers and input data.
  int topsolver = SICONOS_FRICTION_3D_NSGS;
  int current = 0;

  // nsgs + default values for internal solver.
  for (int d = 0; d < n_data; d++) {
    collection[current].filename = data_collection[d];
    collection[current].options = solver_options_create(topsolver);
    collection[current].options->dparam[SICONOS_DPARAM_TOL] = 1e-5;
    current++;
  }

  // nonsmooth newton 'damped', Moreau-Jean formulation. Default for other parameters
  for (int d = 0; d < n_data; d++) {
    collection[current].filename = data_collection[d];
    collection[current].options = solver_options_create(topsolver);
    collection[current].options->dparam[SICONOS_DPARAM_TOL] = 1e-5;

    solver_options_update_internal(collection[current].options, 0,
                                   SICONOS_FRICTION_3D_ONECONTACT_NSN_GP);
    collection[current]
        .options->internalSolvers[0]
        ->iparam[SICONOS_FRICTION_3D_NSN_FORMULATION] =
        SICONOS_FRICTION_3D_NSN_FORMULATION_JEANMOREAU_STD;

    current++;
  }

  // Projection on cone with local iteration, set tol and max iter.
  for (int d = 0; d < n_data; d++) {
    collection[current].filename = data_collection[d];
    collection[current].options = solver_options_create(topsolver);
    collection[current].options->dparam[SICONOS_DPARAM_TOL] = 1e-5;
    collection[current].options->iparam[SICONOS_IPARAM_MAX_ITER] = 10000;

    solver_options_update_internal(
        collection[current].options, 0,
        SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnConeWithLocalIteration);
    collection[current].options->internalSolvers[0]->dparam[SICONOS_DPARAM_TOL] = 1e-12;
    collection[current].options->internalSolvers[0]->iparam[SICONOS_IPARAM_MAX_ITER] = 10;
    current++;
  }

  // nonsmooth Newton 'damped', set hybrid strategy
  for (int d = 0; d < n_data; d++) {
    collection[current].filename = data_collection[d];
    collection[current].options = solver_options_create(topsolver);
    collection[current].options->dparam[SICONOS_DPARAM_TOL] = 1e-5;
    collection[current].options->iparam[SICONOS_IPARAM_MAX_ITER] = 10000;

    solver_options_update_internal(collection[current].options, 0,
                                   SICONOS_FRICTION_3D_ONECONTACT_NSN_GP);
    collection[current]
        .options->internalSolvers[0]
        ->iparam[SICONOS_FRICTION_3D_NSN_HYBRID_STRATEGY] =
        SICONOS_FRICTION_3D_NSN_HYBRID_STRATEGY_NSN_AND_PLI_NSN_LOOP;
    current++;
    // notice that this strategy is the default one.
  }

  // nonsmooth Newton 'damped', set hybrid strategy
  for (int d = 0; d < n_data; d++) {
    collection[current].filename = data_collection[d];
    collection[current].options = solver_options_create(topsolver);
    collection[current].options->dparam[SICONOS_DPARAM_TOL] = 1e-5;
    collection[current].options->iparam[SICONOS_IPARAM_MAX_ITER] = 10000;

    solver_options_update_internal(collection[current].options, 0,
                                   SICONOS_FRICTION_3D_ONECONTACT_NSN_GP);
    collection[current]
        .options->internalSolvers[0]
        ->iparam[SICONOS_FRICTION_3D_NSN_HYBRID_STRATEGY] =
        SICONOS_FRICTION_3D_NSN_HYBRID_STRATEGY_PLI_NSN_LOOP;
    current++;
  }

  // nsgs + local tolerance driven by NSGS (ADAPTIVE): loose local solves, scheduled full-error
  // checks (docs/devel/NATURAL_MAP_ERROR.md section 7)
  for (int d = 0; d < n_data; d++) {
    collection[current].filename = data_collection[d];
    collection[current].options = solver_options_create(topsolver);
    collection[current].options->dparam[SICONOS_DPARAM_TOL] = 1e-5;
    collection[current].options->iparam[SICONOS_IPARAM_MAX_ITER] = 10000;
    collection[current].options->iparam[SICONOS_FRICTION_3D_IPARAM_INTERNAL_ERROR_STRATEGY] =
        SICONOS_FRICTION_3D_INTERNAL_ERROR_STRATEGY_ADAPTIVE;
    current++;
  }

  // nsgs + acceleration of the sweeps (Nesterov with restart, Anderson), full error after
  // each sweep (docs/devel/FRICTION_CONTACT.md#nsgs-acc)
  for (int acceleration = SICONOS_FRICTION_3D_NSGS_ACCELERATION_NESTEROV;
       acceleration <= SICONOS_FRICTION_3D_NSGS_ACCELERATION_ANDERSON; ++acceleration) {
    for (int d = 0; d < n_data; d++) {
      collection[current].filename = data_collection[d];
      collection[current].options = solver_options_create(topsolver);
      collection[current].options->dparam[SICONOS_DPARAM_TOL] = 1e-5;
      collection[current].options->iparam[SICONOS_IPARAM_MAX_ITER] = 10000;
      collection[current].options->iparam[SICONOS_FRICTION_3D_NSGS_IPARAM_ACCELERATION] =
          acceleration;
      current++;
    }
  }

  // ProjectionOnConeWithLocalIteration fails on Rover11211.dat (test #63)
  // collection[63].will_fail = 1;

  return collection;
}
