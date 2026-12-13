// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "SecondOrderConeLinearComplementarityProblem.h"

#include <assert.h>  // for assert
#include <errno.h>   // for errno
#include <stdlib.h>  // for free, malloc, NULL, exit, EXIT_FAILURE

#include "NumericsMatrix.h"  // for NM_display, NM_clear, NM_new_from_file
#include "NumericsVector.h"  // for NV_alloc, NV_memcpy...
#include "safe_casts.h"
// #define DEBUG_STDOUT
// #define DEBUG_MESSAGES
#include "numerics_errors.h"
#include "numerics_verbose.h"  // for check_io
#include "siconos_debug.h"     // for DEBUG_PRINT

void secondOrderConeLinearComplementarityProblem_display(
    SecondOrderConeLinearComplementarityProblem* problem) {
  assert(problem);

  int i, n;

  n = problem->n;

  printf("SecondOrderConeLinearComplementarityProblem Display :\n-------------\n");
  printf("nc:%d \n", problem->nc);

  if (problem->M) {
    printf("M matrix:\n");
    NM_display(problem->M);
  } else
    printf("No M matrix:\n");

  if (problem->q) {
    printf("q vector:\n");
    for (i = 0; i < n; i++) printf("q[ %i ] = %12.8e\n", i, problem->q[i]);
  } else
    printf("No q vector:\n");

  if (problem->coneIndex) {
    printf("coneIndex vector:\n");
    for (i = 0; i < problem->nc + 1; i++)
      printf("coneIndex[ %i ] = %i\n", i, problem->coneIndex[i]);
  } else
    printf("No mu vector:\n");
  if (problem->tau) {
    printf("tau vector:\n");
    for (i = 0; i < problem->nc; i++) printf("mu[ %i ] = %12.8e\n", i, problem->tau[i]);
  } else
    printf("No tau vector:\n");
}

int secondOrderConeLinearComplementarityProblem_printInFile(
    SecondOrderConeLinearComplementarityProblem* problem, FILE* file) {
  if (!problem) {
    CHECK_ARG(
        0, "Numerics, SecondOrderConeLinearComplementarityProblem_printInFile failed, NULL ");
  }
  int i;
  int n = problem->n;
  fprintf(file, "%d\n", n);
  int nc = problem->nc;
  fprintf(file, "%d\n", nc);
  {
    int nm_info = NM_write_in_file(problem->M, file);
    if (nm_info != NUMERICS_OK) return nm_info;
  }
  for (i = 0; i < problem->M->size1; i++) {
    fprintf(file, "%32.24e ", problem->q[i]);
  }
  fprintf(file, "\n");
  for (i = 0; i < nc + 1; i++) {
    fprintf(file, "%i ", problem->coneIndex[i]);
  }
  fprintf(file, "\n");

  for (i = 0; i < nc; i++) {
    fprintf(file, "%32.24e ", problem->tau[i]);
  }
  fprintf(file, "\n");
  return 0;
}

int secondOrderConeLinearComplementarityProblem_printInFilename(
    SecondOrderConeLinearComplementarityProblem* problem, char* filename) {
  int info = 0;
  FILE* file = fopen(filename, "w");

  if (!file) {
    return errno;
  }

  info = secondOrderConeLinearComplementarityProblem_printInFile(problem, file);

  fclose(file);
  return info;
}

int secondOrderConeLinearComplementarityProblem_newFromFile(
    SecondOrderConeLinearComplementarityProblem* problem, FILE* file) {
  DEBUG_PRINT(
      "Start -- int "
      "secondOrderConeLinearComplementarityProblem_newFromFile("
      "SecondOrderConeLinearComplementarityProblem* problem, FILE* file)\n");
  int n = 0;
  int nc = 0;
  int i;

  check_io(fscanf(file, "%d\n", &n));
  problem->n = n;
  check_io(fscanf(file, "%d\n", &nc));
  problem->nc = nc;
  problem->M = NM_new_from_file(file);

  problem->q = NV_alloc(problem->M->size1);
  for (i = 0; i < problem->M->size1; i++) {
    check_io(fscanf(file, "%lf ", &(problem->q[i])));
  }
  problem->coneIndex = (unsigned int*)malloc((size_t)(nc + 1) * sizeof(unsigned int));
  for (i = 0; i < nc + 1; i++) {
    check_io(fscanf(file, "%u ", &(problem->coneIndex[i])));
  }

  problem->tau = NV_alloc(to_size_t(nc));
  for (i = 0; i < nc; i++) {
    check_io(fscanf(file, "%lf ", &(problem->tau[i])));
  }
  DEBUG_PRINT(
      "End --  int "
      "secondOrderConeLinearComplementarityProblem_newFromFile("
      "SecondOrderConeLinearComplementarityProblem* problem, FILE* file)\n");

  return 0;
}

int secondOrderConeLinearComplementarityProblem_newFromFilename(
    SecondOrderConeLinearComplementarityProblem* problem, char* filename) {
  int info = 0;
  FILE* file = fopen(filename, "r");

  if (!file) {
    return errno;
  }

  info = secondOrderConeLinearComplementarityProblem_newFromFile(problem, file);

  fclose(file);
  return info;
}

void freeSecondOrderConeLinearComplementarityProblem(
    SecondOrderConeLinearComplementarityProblem* problem) {
  if (problem->M) {
    NM_clear(problem->M);
    free(problem->M);
    problem->M = NULL;
  }
  if (problem->tau) {
    free(problem->tau);
    problem->tau = NULL;
  }
  if (problem->q) {
    free(problem->q);
    problem->q = NULL;
  }
  if (problem->coneIndex) {
    free(problem->coneIndex);
    problem->coneIndex = NULL;
  }
  free(problem);
}

SecondOrderConeLinearComplementarityProblem* secondOrderConeLinearComplementarityProblem_new(
    int n, int nc, NumericsMatrix* M, double* q, unsigned int* coneIndex, double* tau) {
  SecondOrderConeLinearComplementarityProblem* soclcp =
      (SecondOrderConeLinearComplementarityProblem*)malloc(
          sizeof(SecondOrderConeLinearComplementarityProblem));

  soclcp->n = n;
  soclcp->nc = nc;
  soclcp->M = M;
  soclcp->q = q;
  soclcp->coneIndex = coneIndex;
  soclcp->tau = tau;

  return soclcp;
}
