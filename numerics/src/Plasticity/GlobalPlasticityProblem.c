// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "GlobalPlasticityProblem.h"

#include <stdlib.h>
#include <string.h>

#include "NumericsMatrix.h"
#include "numerics_verbose.h"  // for check_io, numerics_error_log

GlobalPlasticityProblem* globalPlasticityProblem_new(void) {
  GlobalPlasticityProblem* problem =
      (GlobalPlasticityProblem*)calloc(1, sizeof(GlobalPlasticityProblem));
  problem->dimension = 3;
  problem->model_type = PLASTICITY_MODEL_UNKNOWN;
  problem->model.generic = NULL;
  problem->stress_coordinates = PLASTICITY_STRESS_COORDINATES_CONE;
  return problem;
}

/* view of the model part of a global problem as a PlasticityProblem (for the shared I/O
 * functions) */
static PlasticityProblem model_view(const GlobalPlasticityProblem* problem) {
  PlasticityProblem view;
  memset(&view, 0, sizeof(view));
  view.dimension = problem->dimension;
  view.numberOfCones = problem->numberOfCones;
  view.model_type = problem->model_type;
  view.model = problem->model;
  view.stress_coordinates = problem->stress_coordinates;
  return view;
}

void globalPlasticityProblem_free(GlobalPlasticityProblem* problem) {
  if (!problem) return;
  globalPlasticity_reset_condensation(problem);
  if (problem->W) NM_free(problem->W);
  if (problem->H) NM_free(problem->H);
  free(problem->q);
  free(problem->b);
  /* the model, through a PlasticityProblem owning only it */
  PlasticityProblem* view = plasticityProblem_new();
  *view = model_view(problem);
  plasticityProblem_free(view);
  free(problem);
}

int globalPlasticity_printInFile(GlobalPlasticityProblem* problem, FILE* file) {
  if (!problem || !file) return 1;
  int n = problem->W->size0, m = problem->H->size1;
  fprintf(file, "global_plasticity\n");
  fprintf(file, "%d\n%d\n%d\n", problem->dimension, problem->numberOfCones,
          (int)problem->model_type);
  int info = NM_write_in_file(problem->W, file);
  if (info) return info;
  info = NM_write_in_file(problem->H, file);
  if (info) return info;
  for (int i = 0; i < n; i++) fprintf(file, "%32.24e ", problem->q[i]);
  fprintf(file, "\n");
  for (int i = 0; i < m; i++) fprintf(file, "%32.24e ", problem->b[i]);
  fprintf(file, "\n");
  PlasticityProblem view = model_view(problem);
  return plasticity_model_printInFile(&view, file);
}

int globalPlasticity_printInFilename(GlobalPlasticityProblem* problem, const char* filename) {
  FILE* file = fopen(filename, "w");
  if (!file) return 1;
  int info = globalPlasticity_printInFile(problem, file);
  fclose(file);
  return info;
}

GlobalPlasticityProblem* globalPlasticity_newFromFile(FILE* file) {
  if (!file) return NULL;
  char key[64];
  if (fscanf(file, " %63s", key) != 1 || strcmp(key, "global_plasticity") != 0) {
    numerics_error_log("globalPlasticity_newFromFile", "not a global plasticity problem");
    return NULL;
  }
  GlobalPlasticityProblem* problem = globalPlasticityProblem_new();
  int model_type = 0;
  check_io(
      fscanf(file, "%d %d %d", &problem->dimension, &problem->numberOfCones, &model_type));
  problem->model_type = (PlasticityModelType)model_type;
  problem->W = NM_new_from_file(file);
  problem->H = NM_new_from_file(file);
  if (!problem->W || !problem->H) {
    globalPlasticityProblem_free(problem);
    return NULL;
  }
  int n = problem->W->size0, m = problem->H->size1;
  problem->q = (double*)malloc((size_t)n * sizeof(double));
  problem->b = (double*)malloc((size_t)m * sizeof(double));
  for (int i = 0; i < n; i++) check_io(fscanf(file, "%lf", &problem->q[i]));
  for (int i = 0; i < m; i++) check_io(fscanf(file, "%lf", &problem->b[i]));
  PlasticityProblem view = model_view(problem);
  if (plasticity_model_newFromFile(&view, file)) {
    problem->model = view.model;
    globalPlasticityProblem_free(problem);
    return NULL;
  }
  problem->model = view.model;
  problem->stress_coordinates = view.stress_coordinates;
  return problem;
}

GlobalPlasticityProblem* globalPlasticity_new_from_filename(const char* filename) {
  FILE* file = fopen(filename, "r");
  if (!file) {
    numerics_error_log("globalPlasticity_new_from_filename", "cannot open %s", filename);
    return NULL;
  }
  GlobalPlasticityProblem* problem = globalPlasticity_newFromFile(file);
  fclose(file);
  return problem;
}
