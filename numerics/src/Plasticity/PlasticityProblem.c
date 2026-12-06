// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "PlasticityProblem.h"

#include <assert.h>     // for assert
#include <stdio.h>      // for printf, fprintf, fscanf, NULL, fclose
#include <stdlib.h>     // for malloc, free, exit, EXIT_FAILURE
#include <string.h>     // for memcpy
#include <sys/errno.h>  // for errno

#include "NumericsMatrix.h"  // for NumericsMatrix, NM_create, RawNumeric...
#include "SiconosBlas.h"     // for cblas_dscal
#include "io_tools.h"
#include "numerics_errors.h"
#include "numerics_verbose.h"  // for check_io, numerics_error, numerics_pr...
#include "safe_casts.h"
// #define DEBUG_STDOUT
// #define DEBUG_MESSAGES
#include "siconos_debug.h"  // for DEBUG_PRINT, DEBUG_PRINTF
#if defined(WITH_FCLIB)
#include "fclib_interface.h"
#endif

/* ============================================================================
 * Helper macros for accessing model parameters with type checking
 * ============================================================================ */

#define CHECK_MODEL_TYPE(problem, expected_type)                               \
  do {                                                                         \
    if ((problem)->model_type != (expected_type)) {                            \
      numerics_error("PlasticityProblem", "Expected model type %s but got %s", \
                     plasticity_model_type_to_string(expected_type),           \
                     plasticity_model_type_to_string((problem)->model_type));  \
    }                                                                          \
  } while (0)

#define GET_DRUCKER_PRAGER(problem) ((problem)->model.drucker_prager)

#define GET_VON_MISES(problem) ((problem)->model.von_mises)

#define GET_ETA(problem) (GET_DRUCKER_PRAGER(problem)->eta)

#define GET_THETA(problem) (GET_DRUCKER_PRAGER(problem)->theta)

#define GET_SIGMA_Y(problem) (GET_VON_MISES(problem)->sigma_y)

/* ============================================================================
 * Model Type Functions
 * ============================================================================ */

const char* plasticity_model_type_to_string(PlasticityModelType model_type) {
  switch (model_type) {
    case PLASTICITY_MODEL_DRUCKER_PRAGER:
      return "Drucker-Prager";
    case PLASTICITY_MODEL_VON_MISES:
      return "Von Mises";
    case PLASTICITY_MODEL_UNKNOWN:
      return "Unknown";
    default:
      return "Invalid";
  }
}

/* ============================================================================
 * Drucker-Prager Model Functions
 * ============================================================================ */

Plasticity_DruckerPrager_model* plasticity_DruckerPrager_model_new(double* eta,
                                                                   double* theta) {
  Plasticity_DruckerPrager_model* model =
      (Plasticity_DruckerPrager_model*)calloc(1, sizeof(Plasticity_DruckerPrager_model));
  model->eta = eta;
  model->theta = theta;
  return model;
}

int plasticity_DruckerPrager_cohesion_shift(const PlasticityProblem* problem, double** shift) {
  *shift = NULL;
  if (problem->model_type != PLASTICITY_MODEL_DRUCKER_PRAGER || !problem->model.drucker_prager)
    return 0;
  const Plasticity_DruckerPrager_model* model = problem->model.drucker_prager;
  if (!model->cohesion) return 0;
  int nc = problem->numberOfCones;
  int has_cohesion = 0;
  for (int c = 0; c < nc; c++) {
    if (model->cohesion[c] != 0.0) {
      has_cohesion = 1;
      if (!(model->eta[c] > 0.0))
        return numerics_error("plasticity_DruckerPrager_cohesion_shift",
                              "cone %d: cohesion %g with eta = %g <= 0 (not a cone)", c,
                              model->cohesion[c], model->eta[c]);
    }
  }
  if (!has_cohesion) return 0;
  *shift = (double*)calloc(3 * (size_t)nc, sizeof(double));
  for (int c = 0; c < nc; c++)
    if (model->cohesion[c] != 0.0) (*shift)[3 * c] = model->cohesion[c] / model->eta[c];
  return 0;
}

void plasticity_DruckerPrager_model_free(Plasticity_DruckerPrager_model* model) {
  if (model) {
    free(model);
  }
}

/* ============================================================================
 * Von Mises Model Functions
 * ============================================================================ */

Plasticity_VonMises_model* plasticity_VonMises_model_new(double* sigma_y) {
  Plasticity_VonMises_model* model =
      (Plasticity_VonMises_model*)calloc(1, sizeof(Plasticity_VonMises_model));
  model->sigma_y = sigma_y;
  return model;
}

void plasticity_VonMises_model_free(Plasticity_VonMises_model* model) {
  if (model) {
    free(model);
  }
}

/* ============================================================================
 * Problem Functions
 * ============================================================================ */

void plasticity_display(PlasticityProblem* problem) {
  assert(problem);
  int n = problem->dimension * problem->numberOfCones;
  printf("PlasticityProblem Display :\n-------------\n");
  printf("dimension :%d \n", problem->dimension);
  printf("numberOfCones:%d \n", problem->numberOfCones);
  printf("model_type: %s\n", plasticity_model_type_to_string(problem->model_type));
  printf("stress_coordinates: %d\n", problem->stress_coordinates);

  if (problem->M) {
    printf("M matrix:\n");
    NM_display(problem->M);
  } else
    printf("No M matrix:\n");

  if (problem->q) {
    printf("q vector:\n");
    NM_vector_display(problem->q, n);
  } else
    printf("No q vector:\n");

  /* Display model-specific parameters based on model_type */
  switch (problem->model_type) {
    case PLASTICITY_MODEL_DRUCKER_PRAGER: {
      double* eta = GET_ETA(problem);
      double* theta = GET_THETA(problem);
      if (eta) {
        printf("eta vector (Drucker-Prager):\n");
        NM_vector_display(eta, problem->numberOfCones);
      } else
        printf("No eta vector\n");

      if (theta) {
        printf("theta vector (Drucker-Prager):\n");
        NM_vector_display(theta, problem->numberOfCones);
      } else
        printf("No theta vector\n");
      if (problem->model.drucker_prager->cohesion) {
        printf("cohesion vector (Drucker-Prager):\n");
        NM_vector_display(problem->model.drucker_prager->cohesion, problem->numberOfCones);
      }
      break;
    }
    case PLASTICITY_MODEL_VON_MISES: {
      double* sigma_y = GET_SIGMA_Y(problem);
      if (sigma_y) {
        printf("sigma_y vector (Von Mises):\n");
        NM_vector_display(sigma_y, problem->numberOfCones);
      } else
        printf("No sigma_y vector\n");
      break;
    }
    case PLASTICITY_MODEL_UNKNOWN:
    default:
      printf("No model parameters (model_type = %d)\n", problem->model_type);
      break;
  }
}

int plasticity_printInFile(PlasticityProblem* problem, FILE* file) {
  if (!problem) {
    CHECK_ARG(0, "Numerics, PlasticityProblem printInFile failed, NULL input.\n");
  }
  int i;

  int d = problem->dimension;
  fprintf(file, "%d\n", d);
  int nc = problem->numberOfCones;
  fprintf(file, "%d\n", nc);

  /* TODO: Add file format version marker for multiple model types
   * For now, we don't write model_type to maintain backward compatibility */
  PlasticityModelType model_type = problem->model_type;

  fprintf(file, "%d\n", model_type);

  {
    int nm_info = NM_write_in_file(problem->M, file);
    if (nm_info != NUMERICS_OK) return nm_info;
  }
  for (i = 0; i < problem->M->size1; i++) {
    fprintf(file, "%32.24e ", problem->q[i]);
  }
  fprintf(file, "\n");
  return plasticity_model_printInFile(problem, file);
}

int plasticity_model_printInFile(const PlasticityProblem* problem, FILE* file) {
  int i;
  int nc = problem->numberOfCones;
  /* Write model-specific parameters */
  switch (problem->model_type) {
    case PLASTICITY_MODEL_DRUCKER_PRAGER: {
      double* eta = GET_ETA(problem);
      double* theta = GET_THETA(problem);
      if (eta) {
        for (i = 0; i < nc; i++) {
          fprintf(file, "%32.24e ", eta[i]);
        }
        fprintf(file, "\n");
      }
      if (theta) {
        for (i = 0; i < nc; i++) {
          fprintf(file, "%32.24e ", theta[i]);
        }
        fprintf(file, "\n");
      }
      break;
    }
    case PLASTICITY_MODEL_VON_MISES: {
      double* sigma_y = GET_SIGMA_Y(problem);
      if (sigma_y) {
        for (i = 0; i < nc; i++) {
          fprintf(file, "%32.24e ", sigma_y[i]);
        }
        fprintf(file, "\n");
      }
      /* yield set (optional in the file: absent in older files, read as plane strain) */
      fprintf(file, "%d\n", (int)GET_VON_MISES(problem)->hypothesis);
      break;
    }
    default:
      break;
  }

  /* Optional keyword lines (written only when different from the defaults, so that the
   * files of the default problems are unchanged; older readers ignore what follows the
   * model parameters):
   *   stress_coordinates <int>         (default PLASTICITY_STRESS_COORDINATES_CONE)
   *   vonmises_hypothesis <int>        (default PLASTICITY_VONMISES_PLANE_STRAIN)
   *   cohesion <nc doubles>            (Drucker-Prager, default: no cohesion) */
  if (problem->stress_coordinates != PLASTICITY_STRESS_COORDINATES_CONE)
    fprintf(file, "stress_coordinates %d\n", (int)problem->stress_coordinates);
  if (problem->model_type == PLASTICITY_MODEL_VON_MISES && GET_VON_MISES(problem) &&
      GET_VON_MISES(problem)->hypothesis != PLASTICITY_VONMISES_PLANE_STRAIN)
    fprintf(file, "vonmises_hypothesis %d\n", (int)GET_VON_MISES(problem)->hypothesis);
  if (problem->model_type == PLASTICITY_MODEL_DRUCKER_PRAGER && GET_DRUCKER_PRAGER(problem) &&
      GET_DRUCKER_PRAGER(problem)->cohesion) {
    fprintf(file, "cohesion ");
    for (i = 0; i < nc; i++)
      fprintf(file, "%32.24e ", GET_DRUCKER_PRAGER(problem)->cohesion[i]);
    fprintf(file, "\n");
  }
  return 0;
}

int plasticity_printInFilename(PlasticityProblem* problem, char* filename) {
  int info = 0;
  FILE* file = fopen(filename, "w");
  printf("filename %s", filename);
  if (!file) {
    return errno;
  }

  info = plasticity_printInFile(problem, file);

  fclose(file);
  return info;
}

PlasticityProblem* plasticity_newFromFile(FILE* file) {
  PlasticityProblem* problem = plasticityProblem_new();
  if (!file) return NULL;
  DEBUG_PRINT(
      "Start -- int plasticity_newFromFile(PlasticityProblem* problem, FILE* "
      "file)\n");
  size_t nc = 0, d = 0;
  check_io(fscanf(file, "%zu\n", &d));
  problem->dimension = to_int(d);
  DEBUG_PRINTF("problem->dimension = %i \n", problem->dimension);
  check_io(fscanf(file, "%zun", &nc));
  problem->numberOfCones = to_int(nc);
  int model_type = 0;
  check_io(fscanf(file, "%d\n", &model_type));

  problem->model_type = (PlasticityModelType)model_type;

  /* /\* For now, default to Drucker-Prager model for file reading */
  /*  * TODO: Add file format version marker to support multiple model types in files *\/ */
  /* problem->model_type = PLASTICITY_MODEL_DRUCKER_PRAGER; */
  /* problem->model_type = PLASTICITY_MODEL_VON_MISES; */

  problem->M = NM_new_from_file(file);

  problem->q = (double*)malloc(to_size_t(problem->M->size1) * sizeof(double));
  for (int i = 0; i < problem->M->size1; i++) {
    check_io(fscanf(file, "%lf ", &(problem->q[i])));
  }

  if (plasticity_model_newFromFile(problem, file)) {
    plasticityProblem_free(problem);
    return NULL;
  }
  DEBUG_PRINT(
      "End --  int plasticity_newFromFile(PlasticityProblem* problem, FILE* "
      "file)\n");
  return problem;
}

int plasticity_model_newFromFile(PlasticityProblem* problem, FILE* file) {
  size_t nc = to_size_t(problem->numberOfCones);
  /* Read model-specific parameters based on model_type */
  switch (problem->model_type) {
    case PLASTICITY_MODEL_DRUCKER_PRAGER: {
      Plasticity_DruckerPrager_model* model =
          (Plasticity_DruckerPrager_model*)calloc(1, sizeof(Plasticity_DruckerPrager_model));
      model->eta = (double*)malloc(nc * sizeof(double));
      for (size_t i = 0; i < nc; i++) {
        check_io(fscanf(file, "%lf ", &(model->eta[i])));
      }
      model->theta = (double*)malloc(nc * sizeof(double));
      for (size_t i = 0; i < nc; i++) {
        check_io(fscanf(file, "%lf ", &(model->theta[i])));
      }
      problem->model.drucker_prager = model;
      break;
    }
    case PLASTICITY_MODEL_VON_MISES: {
      Plasticity_VonMises_model* model =
          (Plasticity_VonMises_model*)calloc(1, sizeof(Plasticity_VonMises_model));
      model->sigma_y = (double*)malloc(nc * sizeof(double));
      for (size_t i = 0; i < nc; i++) {
        check_io(fscanf(file, "%lf ", &(model->sigma_y[i])));
      }
      /* yield set: optional (older files end after sigma_y), default plane strain */
      int hypothesis = PLASTICITY_VONMISES_PLANE_STRAIN;
      if (fscanf(file, "%d", &hypothesis) == 1 &&
          hypothesis >= PLASTICITY_VONMISES_PLANE_STRAIN &&
          hypothesis <= PLASTICITY_VONMISES_BALL)
        model->hypothesis = (PlasticityVonMisesHypothesis)hypothesis;
      problem->model.von_mises = model;
      break;
    }
    default:
      problem->model.generic = NULL;
      break;
  }

  /* Optional keyword lines (see plasticity_printInFile) */
  char key[64];
  while (fscanf(file, " %63s", key) == 1) {
    if (strcmp(key, "stress_coordinates") == 0) {
      int value = 0;
      check_io(fscanf(file, "%d", &value));
      problem->stress_coordinates = (PlasticityStressCoordinates)value;
    } else if (strcmp(key, "vonmises_hypothesis") == 0) {
      int value = 0;
      check_io(fscanf(file, "%d", &value));
      if (problem->model_type != PLASTICITY_MODEL_VON_MISES || !problem->model.von_mises) {
        numerics_error_log("plasticity_newFromFile",
                           "vonmises_hypothesis given for a non Von Mises problem");
        continue;
      }
      problem->model.von_mises->hypothesis = (PlasticityVonMisesHypothesis)value;
    } else if (strcmp(key, "cohesion") == 0) {
      if (problem->model_type != PLASTICITY_MODEL_DRUCKER_PRAGER ||
          !problem->model.drucker_prager) {
        numerics_error_log("plasticity_newFromFile",
                           "cohesion given for a non Drucker-Prager problem");
        break;
      }
      double* cohesion = (double*)malloc(nc * sizeof(double));
      for (size_t i = 0; i < nc; i++) check_io(fscanf(file, "%lf", &cohesion[i]));
      free(problem->model.drucker_prager->cohesion);
      problem->model.drucker_prager->cohesion = cohesion;
    } else {
      numerics_error_log("plasticity_newFromFile", "unknown keyword %s, ignored", key);
      break;
    }
  }
  return 0;
}

PlasticityProblem* plasticity_new_from_filename(const char* filename) {
  PlasticityProblem* problem = NULL;
  int is_hdf5 = check_hdf5_file(filename);
  // if the input file is an hdf5 file, we try to read it with fclib interface function.
  if (is_hdf5) {
    /* #if defined(WITH_FCLIB) */
    /* #else */
    numerics_error_log(
        "PlasticityProblem",
        "Try to read an hdf5 file, while fclib interface is not active. Recompile "
        "Siconos with fclib.",
        filename);
    return NULL;
    // #endif
  } else {
    FILE* file = fopen(filename, "r");
    if (!file) {
      numerics_error_log("PlasticityProblem", "Can not open file ", filename);
      return NULL;
    }
    problem = plasticity_newFromFile(file);
    fclose(file);
  }
  return problem;
}

void plasticitySchurStructure_clear_workspace(PlasticitySchurStructure* schur) {
  if (!schur || !schur->workspace) return;
  if (schur->workspace_free) schur->workspace_free(schur->workspace);
  schur->workspace = NULL;
  schur->workspace_free = NULL;
}

void plasticityProblem_free(PlasticityProblem* problem) {
  assert(problem);
  problem->M = NM_free(problem->M);

  /* Free model-specific data based on model_type */
  switch (problem->model_type) {
    case PLASTICITY_MODEL_DRUCKER_PRAGER: {
      Plasticity_DruckerPrager_model* model = GET_DRUCKER_PRAGER(problem);
      if (model) {
        if (model->theta) {
          free(model->theta);
        }
        model->theta = NULL;
        if (model->eta) {
          free(model->eta);
        }
        model->eta = NULL;
        if (model->cohesion) free(model->cohesion);
        model->cohesion = NULL;
        free(model);
        problem->model.drucker_prager = NULL;
      }
      break;
    }
    case PLASTICITY_MODEL_VON_MISES: {
      Plasticity_VonMises_model* model = GET_VON_MISES(problem);
      if (model) {
        if (model->sigma_y) {
          free(model->sigma_y);
        }
        model->sigma_y = NULL;
        free(model);
        problem->model.von_mises = NULL;
      }
      break;
    }
    default:
      if (problem->model.generic) {
        free(problem->model.generic);
        problem->model.generic = NULL;
      }
      break;
  }

  if (problem->q) {
    free(problem->q);
    problem->q = NULL;
  }

  free(problem);
}

PlasticityProblem* plasticityProblem_new(void) {
  PlasticityProblem* problem = (PlasticityProblem*)malloc(sizeof(PlasticityProblem));
  problem->dimension = 0;
  problem->numberOfCones = 0;
  problem->M = NULL;
  problem->q = NULL;
  problem->model_type = PLASTICITY_MODEL_UNKNOWN;
  problem->model.generic = NULL;
  problem->stress_coordinates = PLASTICITY_STRESS_COORDINATES_CONE;
  problem->schur = NULL;

  return problem;
}

PlasticityProblem* plasticityProblem_new_with_data(int dim, int nc, NumericsMatrix* M,
                                                   double* q,
                                                   Plasticity_DruckerPrager_model* model) {
  PlasticityProblem* problem = (PlasticityProblem*)malloc(sizeof(PlasticityProblem));

  problem->dimension = dim;
  problem->numberOfCones = nc;
  problem->M = M;
  problem->q = q;
  problem->stress_coordinates = PLASTICITY_STRESS_COORDINATES_CONE;
  problem->schur = NULL;
  if (model) {
    problem->model_type = PLASTICITY_MODEL_DRUCKER_PRAGER;
    problem->model.drucker_prager = model;
  } else {
    problem->model_type = PLASTICITY_MODEL_UNKNOWN;
    problem->model.generic = NULL;
  }

  return problem;
}

PlasticityProblem* plasticity_copy(PlasticityProblem* problem) {
  if (!problem) return NULL;

  size_t nc = to_size_t(problem->numberOfCones);
  size_t n = to_size_t(problem->M->size0);
  PlasticityProblem* new_problem = (PlasticityProblem*)malloc(sizeof(PlasticityProblem));
  new_problem->dimension = problem->dimension;
  new_problem->numberOfCones = problem->numberOfCones;
  new_problem->model_type = problem->model_type;
  new_problem->stress_coordinates = problem->stress_coordinates;
  new_problem->schur = NULL; /* owned by the caller of the source problem */
  new_problem->M = NM_copy(problem->M);
  new_problem->q = (double*)malloc(n * sizeof(double));
  memcpy(new_problem->q, problem->q, n * sizeof(double));

  /* Copy model-specific data based on model_type */
  switch (problem->model_type) {
    case PLASTICITY_MODEL_DRUCKER_PRAGER: {
      Plasticity_DruckerPrager_model* model = GET_DRUCKER_PRAGER(problem);
      if (model) {
        new_problem->model.drucker_prager =
            (Plasticity_DruckerPrager_model*)calloc(1, sizeof(Plasticity_DruckerPrager_model));
        new_problem->model.drucker_prager->eta = (double*)malloc(nc * sizeof(double));
        memcpy(new_problem->model.drucker_prager->eta, model->eta, nc * sizeof(double));
        new_problem->model.drucker_prager->theta = (double*)malloc(nc * sizeof(double));
        memcpy(new_problem->model.drucker_prager->theta, model->theta, nc * sizeof(double));
        if (model->cohesion) {
          new_problem->model.drucker_prager->cohesion = (double*)malloc(nc * sizeof(double));
          memcpy(new_problem->model.drucker_prager->cohesion, model->cohesion,
                 nc * sizeof(double));
        }
      } else {
        new_problem->model.drucker_prager = NULL;
      }
      break;
    }
    case PLASTICITY_MODEL_VON_MISES: {
      Plasticity_VonMises_model* model = GET_VON_MISES(problem);
      if (model) {
        new_problem->model.von_mises =
            (Plasticity_VonMises_model*)calloc(1, sizeof(Plasticity_VonMises_model));
        new_problem->model.von_mises->sigma_y = (double*)malloc(nc * sizeof(double));
        memcpy(new_problem->model.von_mises->sigma_y, model->sigma_y, nc * sizeof(double));
        new_problem->model.von_mises->hypothesis = model->hypothesis;
      } else {
        new_problem->model.von_mises = NULL;
      }
      break;
    }
    default:
      new_problem->model.generic = NULL;
      break;
  }
  return new_problem;
}

void plasticity_rescaling(PlasticityProblem* problem, double alpha, double gamma) {
  int n = problem->M->size0;
  /* scaling of M */
  NM_scal(alpha * gamma * gamma, problem->M);
  /* scaling of q */
  cblas_dscal(n, alpha * gamma, problem->q, 1);
}

/* ============================================================================
 * Backward compatibility functions
 * ============================================================================ */

void plasticity2D_display(Plasticity2DProblem* problem) { plasticity_display(problem); }

int plasticity2D_printInFile(Plasticity2DProblem* problem, FILE* file) {
  return plasticity_printInFile(problem, file);
}

int plasticity2D_printInFilename(Plasticity2DProblem* problem, char* filename) {
  return plasticity_printInFilename(problem, filename);
}

Plasticity2DProblem* plasticity2D_newFromFile(FILE* file) {
  return plasticity_newFromFile(file);
}

Plasticity2DProblem* plasticity2D_new_from_filename(const char* filename) {
  return plasticity_new_from_filename(filename);
}

void plasticity2DProblem_free(Plasticity2DProblem* problem) {
  plasticityProblem_free(problem);
}

Plasticity2DProblem* plasticity2DProblem_new(void) { return plasticityProblem_new(); }

Plasticity2DProblem* plasticity2DProblem_new_with_data(int dim, int nc, NumericsMatrix* M,
                                                       double* q, double* eta, double* theta) {
  /* Create model from eta and theta for backward compatibility */
  Plasticity_DruckerPrager_model* model = NULL;
  if (eta || theta) {
    model = plasticity_DruckerPrager_model_new(eta, theta);
  }
  return plasticityProblem_new_with_data(dim, nc, M, q, model);
}

Plasticity2DProblem* plasticity2D_copy(Plasticity2DProblem* problem) {
  return plasticity_copy(problem);
}

void plasticity2D_rescaling(Plasticity2DProblem* problem, double alpha, double gamma) {
  plasticity_rescaling(problem, alpha, gamma);
}
