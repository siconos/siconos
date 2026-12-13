// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "soclcp_test_function.h"

#include <math.h>    // for isfinite
#include <stdio.h>   // for printf, fclose
#include <stdlib.h>  // for calloc, free

#include "NonSmoothDrivers.h"                             // for soclcp_driver
#include "NumericsVector.h"                               // for NV_alloc, NV_memcpy...
#include "SecondOrderConeLinearComplementarityProblem.h"  // for freeSecondO...
#include "assert.h"                                       // for assert

int soclcp_test_function(FILE* f, SolverOptions* options) {
  int k, info = -1;
  SecondOrderConeLinearComplementarityProblem* problem =
      (SecondOrderConeLinearComplementarityProblem*)malloc(
          sizeof(SecondOrderConeLinearComplementarityProblem));

  assert(f);
  assert(problem);

  info = secondOrderConeLinearComplementarityProblem_newFromFile(problem, f);

  FILE* foutput = fopen("checkinput.dat", "w");

  info = secondOrderConeLinearComplementarityProblem_printInFile(problem, foutput);

  /* secondOrderConeLinearComplementarityProblem_display(problem); */
  int n = problem->n;

  double* r = NV_calloc(n);
  double* v = NV_calloc(n);

  info = soclcp_driver(problem, r, v, options);

  printf("\n");
  for (k = 0; k < n; k++) {
    printf("v[%i] = %12.8e \t \t r[%i] = %12.8e\n", k, v[k], k, r[k]);
    info = info == 0 ? !(isfinite(v[k]) && isfinite(r[k])) : info;
  }
  printf("\n");

  if (!info) {
    printf("test succeeded\n");
  } else {
    printf("test unsuccessful\n");
  }
  free(r);
  free(v);

  freeSecondOrderConeLinearComplementarityProblem(problem);
  fclose(foutput);

  return info;
}
