// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/* Text files of GlobalMixedProblem (the lifecycle and the driver: global_mixed_driver.c) */

#include "GlobalMixedProblem.h"

#include <stdlib.h>
#include <string.h>

#include "NumericsMatrix.h"
#include "numerics_verbose.h"  // for check_io, numerics_error_log

int globalMixedProblem_printInFile(GlobalMixedProblem* problem, FILE* file) {
  if (!problem || !file || !problem->plasticity) return 1;
  int nk = problem->numberOfContacts, mk = nk * problem->contactDimension;
  fprintf(file, "global_mixed\n");
  fprintf(file, "%d %d\n", nk, problem->contactDimension);
  if (nk > 0) {
    int info = NM_write_in_file(problem->Hk, file);
    if (info) return info;
    for (int i = 0; i < mk; i++) fprintf(file, "%32.24e ", problem->bk[i]);
    fprintf(file, "\n");
    for (int i = 0; i < nk; i++) fprintf(file, "%32.24e ", problem->mu[i]);
    fprintf(file, "\n");
  }
  return globalPlasticity_printInFile(problem->plasticity, file);
}

int globalMixedProblem_printInFilename(GlobalMixedProblem* problem, const char* filename) {
  FILE* file = fopen(filename, "w");
  if (!file) return 1;
  int info = globalMixedProblem_printInFile(problem, file);
  fclose(file);
  return info;
}

GlobalMixedProblem* globalMixedProblem_newFromFile(FILE* file) {
  if (!file) return NULL;
  char key[64];
  if (fscanf(file, " %63s", key) != 1 || strcmp(key, "global_mixed") != 0) {
    numerics_error_log("globalMixedProblem_newFromFile", "not a global mixed problem");
    return NULL;
  }
  GlobalMixedProblem* problem = globalMixedProblem_new();
  problem->owns_data = 1;
  check_io(fscanf(file, "%d %d", &problem->numberOfContacts, &problem->contactDimension));
  int nk = problem->numberOfContacts, mk = nk * problem->contactDimension;
  if (nk > 0) {
    problem->Hk = NM_new_from_file(file);
    if (!problem->Hk) {
      globalMixedProblem_free(problem);
      return NULL;
    }
    problem->bk = (double*)malloc((size_t)mk * sizeof(double));
    problem->mu = (double*)malloc((size_t)nk * sizeof(double));
    for (int i = 0; i < mk; i++) check_io(fscanf(file, "%lf", &problem->bk[i]));
    for (int i = 0; i < nk; i++) check_io(fscanf(file, "%lf", &problem->mu[i]));
  }
  problem->plasticity = globalPlasticity_newFromFile(file);
  if (!problem->plasticity) {
    globalMixedProblem_free(problem);
    return NULL;
  }
  return problem;
}

GlobalMixedProblem* globalMixedProblem_new_from_filename(const char* filename) {
  FILE* file = fopen(filename, "r");
  if (!file) {
    numerics_error_log("globalMixedProblem_new_from_filename", "cannot open %s", filename);
    return NULL;
  }
  GlobalMixedProblem* problem = globalMixedProblem_newFromFile(file);
  fclose(file);
  return problem;
}
