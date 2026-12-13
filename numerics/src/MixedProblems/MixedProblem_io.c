// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*!\file MixedProblem_io.c
 * \brief Text files of MixedProblem (format "MIXED_PROBLEM 1"):
 *
 *   MIXED_PROBLEM 1
 *   <num_blocks>
 *   <model_type> <start_index> <dimension> <num_elements> <stress_coordinates> <hypothesis>
 *     <has_cohesion>                                   (one line per block)
 *   <M>                                                (NM_write_in_file)
 *   <q>                                                (total_dimension values)
 *   per block, its parameter arrays (num_elements values each):
 *     friction 2D/3D: mu; rolling friction: mu, mur; Von Mises: sigma_y;
 *     Drucker-Prager: eta, theta (and cohesion if has_cohesion)
 *
 * hypothesis is the Von Mises hypothesis (0 for the other models). Values are written with
 * %.17g (exact round trip).
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "MixedProblem.h"
#include "NumericsMatrix.h"
#include "NumericsVector.h"  // for NV_alloc, NV_memcpy...
#include "numerics_errors.h"
#include "numerics_verbose.h"

static void write_array(FILE* file, int n, const double* x) {
  for (int i = 0; i < n; i++) fprintf(file, "%.17g ", x[i]);
  fprintf(file, "\n");
}

int mixedProblem_printInFile(MixedProblem* problem, FILE* file) {
  if (!problem || !file) return numerics_error("mixedProblem_printInFile", "NULL argument");
  fprintf(file, "MIXED_PROBLEM 1\n%d\n", problem->num_blocks);
  for (int b = 0; b < problem->num_blocks; b++) {
    MixedProblemBlock* block = &problem->blocks[b];
    int hypothesis = (block->model_type == MIXED_MODEL_VON_MISES && block->model.von_mises)
                         ? (int)block->model.von_mises->hypothesis
                         : 0;
    int has_cohesion = (block->model_type == MIXED_MODEL_DRUCKER_PRAGER &&
                        block->model.drucker_prager && block->model.drucker_prager->cohesion);
    fprintf(file, "%d %d %d %d %d %d %d\n", (int)block->model_type, block->start_index,
            block->dimension, block->num_elements, (int)block->stress_coordinates, hypothesis,
            has_cohesion);
  }
  int info = NM_write_in_file(problem->M, file);
  if (info) return info;
  write_array(file, problem->total_dimension, problem->q);
  for (int b = 0; b < problem->num_blocks; b++) {
    MixedProblemBlock* block = &problem->blocks[b];
    int ne = block->num_elements;
    if (!block->model.generic)
      return numerics_error("mixedProblem_printInFile", "block %d without parameters", b);
    switch (block->model_type) {
      case MIXED_MODEL_FRICTION_2D:
        write_array(file, ne, block->model.friction2d->mu);
        break;
      case MIXED_MODEL_FRICTION_3D:
        write_array(file, ne, block->model.friction3d->mu);
        break;
      case MIXED_MODEL_ROLLING_FRICTION_2D:
        write_array(file, ne, block->model.rolling_friction2d->mu);
        write_array(file, ne, block->model.rolling_friction2d->mur);
        break;
      case MIXED_MODEL_ROLLING_FRICTION_3D:
        write_array(file, ne, block->model.rolling_friction3d->mu);
        write_array(file, ne, block->model.rolling_friction3d->mur);
        break;
      case MIXED_MODEL_VON_MISES:
        write_array(file, ne, block->model.von_mises->sigma_y);
        break;
      case MIXED_MODEL_DRUCKER_PRAGER:
        write_array(file, ne, block->model.drucker_prager->eta);
        write_array(file, ne, block->model.drucker_prager->theta);
        if (block->model.drucker_prager->cohesion)
          write_array(file, ne, block->model.drucker_prager->cohesion);
        break;
      default:
        return numerics_error("mixedProblem_printInFile", "unknown model of block %d", b);
    }
  }
  return 0;
}

int mixedProblem_printInFilename(MixedProblem* problem, const char* filename) {
  FILE* file = fopen(filename, "w");
  if (!file) return numerics_error("mixedProblem_printInFilename", "cannot open %s", filename);
  int info = mixedProblem_printInFile(problem, file);
  fclose(file);
  return info;
}

static double* read_array(FILE* file, int n) {
  double* x = NV_alloc(n > 0 ? n : 1);
  for (int i = 0; i < n; i++)
    if (fscanf(file, "%lf", &x[i]) != 1) {
      free(x);
      return NULL;
    }
  return x;
}

MixedProblem* mixedProblem_newFromFile(FILE* file) {
  if (!file) return NULL;
  char tag[32];
  int version = 0, nb = 0;
  if (fscanf(file, "%31s %d", tag, &version) != 2 || strcmp(tag, "MIXED_PROBLEM") ||
      version != 1 || fscanf(file, "%d", &nb) != 1 || nb < 0) {
    int err = numerics_error("mixedProblem_newFromFile",
                             "not a MixedProblem file (MIXED_PROBLEM 1)");
    (void)err; /* the message; the caller returns its own failure */
    return NULL;
  }
  int* header = (int*)malloc((size_t)(7 * (nb > 0 ? nb : 1)) * sizeof(int));
  for (int b = 0; b < nb; b++)
    for (int k = 0; k < 7; k++)
      if (fscanf(file, "%d", &header[7 * b + k]) != 1) {
        free(header);
        int err = numerics_error("mixedProblem_newFromFile", "bad block header");
        (void)err; /* the message; the caller returns its own failure */
        return NULL;
      }
  NumericsMatrix* M = NM_new_from_file(file);
  if (!M) {
    free(header);
    return NULL;
  }
  MixedProblem* problem = mixedProblem_new_with_data(nb, M, NULL);
  problem->owns_data = 1;
  for (int b = 0; b < nb; b++) {
    int* h = &header[7 * b];
    mixedProblem_set_block(problem, b, h[1], h[2], h[3], (MixedModelType)h[0]);
  }
  int failed = !(problem->q = read_array(file, problem->total_dimension));
  for (int b = 0; b < nb && !failed; b++) {
    int* h = &header[7 * b];
    int ne = h[3];
    double *a = read_array(file, ne), *c = NULL;
    failed = !a;
    if (failed) break;
    switch ((MixedModelType)h[0]) {
      case MIXED_MODEL_FRICTION_2D:
        mixedProblem_set_friction2d_params(problem, b, a);
        a = NULL; /* owned by the problem */
        break;
      case MIXED_MODEL_FRICTION_3D:
        mixedProblem_set_friction3d_params(problem, b, a);
        a = NULL;
        break;
      case MIXED_MODEL_ROLLING_FRICTION_2D:
      case MIXED_MODEL_ROLLING_FRICTION_3D:
        c = read_array(file, ne);
        if (!(failed = !c)) {
          if (h[0] == MIXED_MODEL_ROLLING_FRICTION_2D)
            mixedProblem_set_rolling_friction2d_params(problem, b, a, c);
          else
            mixedProblem_set_rolling_friction3d_params(problem, b, a, c);
          a = c = NULL;
        }
        break;
      case MIXED_MODEL_VON_MISES:
        mixedProblem_set_vonmises_params(problem, b, a);
        a = NULL;
        mixedProblem_set_vonmises_hypothesis(problem, b, (PlasticityVonMisesHypothesis)h[5]);
        break;
      case MIXED_MODEL_DRUCKER_PRAGER:
        c = read_array(file, ne);
        if (!(failed = !c)) {
          mixedProblem_set_druckerprager_params(problem, b, a, c);
          a = c = NULL;
          if (h[6]) {
            double* coh = read_array(file, ne);
            if (!(failed = !coh)) mixedProblem_set_druckerprager_cohesion(problem, b, coh);
          }
        }
        break;
      default:
        failed = 1;
    }
    free(a); /* not NULL only if not given to the problem */
    free(c);
    if (failed) break;
    if (h[0] == MIXED_MODEL_VON_MISES || h[0] == MIXED_MODEL_DRUCKER_PRAGER)
      mixedProblem_set_stress_coordinates(problem, b, (PlasticityStressCoordinates)h[4]);
  }
  free(header);
  if (failed) {
    int err = numerics_error("mixedProblem_newFromFile", "bad parameters");
    (void)err; /* the message; the caller returns its own failure */
    mixedProblem_free(problem);
    return NULL;
  }
  return problem;
}

MixedProblem* mixedProblem_new_from_filename(const char* filename) {
  FILE* file = fopen(filename, "r");
  if (!file) {
    int err = numerics_error("mixedProblem_new_from_filename", "cannot open %s", filename);
    (void)err; /* the message; the caller returns its own failure */
    return NULL;
  }
  MixedProblem* problem = mixedProblem_newFromFile(file);
  fclose(file);
  return problem;
}
