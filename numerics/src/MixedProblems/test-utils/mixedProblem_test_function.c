// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include <math.h>    // for isfinite
#include <stdio.h>   // for printf
#include <stdlib.h>  // for calloc, free
#include <time.h>    // for clock

#include "MixedProblem.h"             // for mixedProblem_new_from_filename, ...
#include "NumericsVector.h"           // for NV_alloc, NV_memcpy...
#include "SiconosBlas.h"              // for cblas_dnrm2
#include "SolverOptions.h"            // for SolverOptions, solver_options_id_to_name
#include "mixedProblem_test_utils.h"  // for mixedProblem_test_function
#include "test_utils.h"               // for TestCase

int mixedProblem_test_function(TestCase* current) {
  MixedProblem* problem = mixedProblem_new_from_filename(current->filename);
  if (!problem) {
    printf("Failed to load problem from %s\n", current->filename);
    return 1;
  }
  int n = problem->total_dimension;
  double* z = NV_calloc(n);
  double* w = NV_calloc(n);

  solver_options_print(current->options);
  clock_t t1 = clock();
  int info = mixedProblem_driver(problem, z, w, current->options);
  clock_t t2 = clock();
  for (int k = 0; k < n; ++k) info = info == 0 ? !(isfinite(z[k]) && isfinite(w[k])) : info;

  printf("Norm z: %12.8e, norm w: %12.8e\n", cblas_dnrm2(n, z, 1), cblas_dnrm2(n, w, 1));
  printf("test %s, residual = %9.2e, info = %d, nb iter = %i\n", info ? "failure" : "success",
         current->options->dparam[SICONOS_DPARAM_RESIDU], info,
         current->options->iparam[SICONOS_IPARAM_ITER_DONE]);
  printf("\nsumry: %d  %9.2e  %5i  %10.4f", info,
         current->options->dparam[SICONOS_DPARAM_RESIDU],
         current->options->iparam[SICONOS_IPARAM_ITER_DONE],
         (double)(t2 - t1) / (double)CLOCKS_PER_SEC);
  printf("%3i %6i     %s %s\n\n", problem->num_blocks, n,
         solver_options_id_to_name(current->options->solverId), current->filename);

  free(z);
  free(w);
  mixedProblem_free(problem);
  return info;
}
