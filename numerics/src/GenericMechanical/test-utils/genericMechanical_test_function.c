// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include <stdio.h>   // for printf
#include <stdlib.h>  // for free, calloc

#include "GenericMechanicalProblem.h"      // for GenericMechanicalProblem
#include "GenericMechanical_Solvers.h"     // for gmp_compute_error, gmp_driver
#include "NumericsFwd.h"                   // for SolverOptions, GenericMech...
#include "NumericsVector.h"                // for NV_alloc, NV_memcpy...
#include "SolverOptions.h"                 // for SolverOptions, SICONOS_IPA...
#include "genericMechanical_test_utils.h"  // for gmp_test_function
#include "test_utils.h"                    // for TestCase
int gmp_test_function(TestCase* current) {
  int k, info = -1;
  GenericMechanicalProblem* problem = genericMechanical_new_from_filename(current->filename);
  double* reaction = NV_calloc(problem->globalSize);
  double* velocity = NV_calloc(problem->globalSize);

  /* printf(" iparam: \n"); */
  /* for(size_t i=0;i<20;++i) */
  /*   printf(" %d \t ", current->options->internalSolvers[1]->iparam[i]); */
  /* printf(" dparam: \n"); */
  /* for(size_t i=0;i<20;++i) */
  /*   printf(" %g \t ", current->options->internalSolvers[1]->dparam[i]); */

  info = gmp_driver(problem, reaction, velocity, current->options);

  double error = 0;
  gmp_compute_error(problem, reaction, velocity, current->options->dparam[SICONOS_DPARAM_TOL],
                    current->options, &error);
  printf("\n");
  for (k = 0; k < problem->globalSize; k++) {
    printf("Velocity[%i] = %12.8e \t \t Reaction[%i] = %12.8e\n", k, velocity[k], k,
           reaction[k]);
  }
  printf("\n");

  if (!info) {
    if (error > current->options->dparam[SICONOS_DPARAM_TOL]) {
      printf("test unsuccessful, residual = %g, info = %d, number of iterations = %d\n", error,
             info, current->options->iparam[SICONOS_IPARAM_ITER_DONE]);
      info = 1;
    } else
      printf("test successful, residual = %g\t, number of iterations = %i \n", error,
             current->options->iparam[SICONOS_IPARAM_ITER_DONE]);

  } else {
    printf("test unsuccessful, residual = %g, info = %d, number of iterations = %d\n", error,
           info, current->options->iparam[SICONOS_IPARAM_ITER_DONE]);
  }
  printf("GMP TEST: number of GS iterations = %i\n",
         current->options->iparam[SICONOS_IPARAM_ITER_DONE]);
  genericMechanicalProblem_free(problem, GMP_FREE_MATRIX);
  free(reaction);
  free(velocity);
  return info;
}
