// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*!\file MixedProblem_change_of_variables.c
 * \brief Change of variables of the plasticity blocks of a MixedProblem (Cartesian stress
 * coordinates, plane stress Von Mises), done once by mixedProblem_driver.
 *
 * On each element e of a block with T_e != I (mixedProblem_block_change_of_variables),
 * s_e = T_e y_e, y_e the variables of the solvers (cone coordinates; ball for the plane
 * stress Von Mises model). The problem w = M s + q becomes w_y = M_y y + q_y with
 *   M_y = T^T M T,  q_y = T^T q,  w_y = T^T w,
 * T = blockdiag(T_e) (identity on the other rows). The optional Schur structure
 * M = C - B_2 A^{-1} B_1 (MixedProblem::schur) becomes B_1 T, T^T B_2, T_e^T C_e T_e. The
 * variational inequality is invariant (see docs/devel/PLASTICITY.md, "Cartesian stress
 * coordinates").
 */

#include <stdlib.h>
#include <string.h>

#include "MixedProblem.h"
#include "NumericsMatrix.h"
#include "SparseBlockMatrix.h"
#include "plasticity_2d_stress_coordinates.h"

int mixedProblem_block_change_of_variables(const MixedProblemBlock* block, double T[9],
                                           double Tinv[9]) {
  if (block->dimension != 3) return 0;
  PlasticityProblem element = {0};
  Plasticity_VonMises_model von_mises = {0};
  switch (block->model_type) {
    case MIXED_MODEL_DRUCKER_PRAGER:
      element.model_type = PLASTICITY_MODEL_DRUCKER_PRAGER;
      break;
    case MIXED_MODEL_VON_MISES:
      element.model_type = PLASTICITY_MODEL_VON_MISES;
      if (block->model.von_mises) von_mises.hypothesis = block->model.von_mises->hypothesis;
      element.model.von_mises = &von_mises;
      break;
    default:
      return 0;
  }
  element.stress_coordinates = block->stress_coordinates;
  return plasticity_2d_change_of_variables(&element, T, Tinv);
}

/* T of each row: Te[r] = T of the element starting at row r (NULL: identity) */
typedef struct {
  int n;
  const double** Te; /* size n, non NULL at the first row of the transformed elements */
  double* storage;   /* 9 doubles per transformed block (T), shared by its elements */
} MixedTransform;

static void transform_free(MixedTransform* t) {
  free(t->Te);
  free(t->storage);
}

/* returns 1 if some element is transformed */
static int transform_build(MixedProblem* problem, MixedTransform* t, double* Tinv_blocks) {
  int n = problem->total_dimension, nb = problem->num_blocks, any = 0;
  t->n = n;
  t->Te = (const double**)calloc((size_t)n, sizeof(double*));
  t->storage = (double*)malloc((size_t)(9 * (nb > 0 ? nb : 1)) * sizeof(double));
  for (int b = 0; b < nb; b++) {
    MixedProblemBlock* block = &problem->blocks[b];
    double* T = t->storage + 9 * b;
    if (!mixedProblem_block_change_of_variables(block, T, Tinv_blocks + 9 * b)) continue;
    any = 1;
    for (int e = 0; e < block->num_elements; e++) t->Te[block->start_index + 3 * e] = T;
  }
  return any;
}

/* y_e = A x_e (transpose: A^T x_e) for the transformed elements, A taken in `maps`
 * (row-major, 9 per block, `which`: the block map), others copied */
static void map_vector(MixedProblem* problem, const double* maps, int transpose,
                       const double* x, double* y) {
  int n = problem->total_dimension;
  if (x != y) memcpy(y, x, (size_t)n * sizeof(double));
  for (int b = 0; b < problem->num_blocks; b++) {
    MixedProblemBlock* block = &problem->blocks[b];
    double T[9], Tinv[9];
    if (!mixedProblem_block_change_of_variables(block, T, Tinv)) continue;
    const double* A = maps + 9 * b;
    for (int e = 0; e < block->num_elements; e++) {
      double* ye = y + block->start_index + 3 * e;
      plasticity_2d_block_map(A, transpose, 1, ye, ye);
    }
  }
}

/* X <- A^T X (rows r..r+2 of a column-major dense m x ncol matrix, leading dimension ld) */
static void left_apply(const double* T, double* X, int ld, int ncol) {
  for (int j = 0; j < ncol; j++) {
    double* x = X + (size_t)j * (size_t)ld;
    double y0 = T[0] * x[0] + T[3] * x[1] + T[6] * x[2];
    double y1 = T[1] * x[0] + T[4] * x[1] + T[7] * x[2];
    double y2 = T[2] * x[0] + T[5] * x[1] + T[8] * x[2];
    x[0] = y0;
    x[1] = y1;
    x[2] = y2;
  }
}

/* X <- X T (columns c..c+2 of a column-major dense nrow x m matrix, leading dimension ld) */
static void right_apply(const double* T, double* X, int ld, int nrow) {
  for (int i = 0; i < nrow; i++) {
    double x0 = X[i], x1 = X[i + ld], x2 = X[i + 2 * ld];
    X[i] = x0 * T[0] + x1 * T[3] + x2 * T[6];
    X[i + ld] = x0 * T[1] + x1 * T[4] + x2 * T[7];
    X[i + 2 * ld] = x0 * T[2] + x1 * T[5] + x2 * T[8];
  }
}

/* block-diagonal sparse matrix, T_e (or T_e^T) on the transformed elements, 1 elsewhere */
static NumericsMatrix* block_diagonal(const MixedTransform* t, int transpose) {
  NumericsMatrix* D = NM_create(NM_SPARSE, t->n, t->n);
  NM_triplet_alloc(D, 9 * t->n);
  for (int r = 0; r < t->n;) {
    const double* T = t->Te[r];
    if (!T) {
      NM_entry(D, (size_t)r, (size_t)r, 1.0);
      r++;
      continue;
    }
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < 3; j++) {
        double v = transpose ? T[3 * j + i] : T[3 * i + j];
        if (v != 0.0) NM_entry(D, (size_t)(r + i), (size_t)(r + j), v);
      }
    r += 3;
  }
  return D;
}

/* T^T M T, storage of M kept (dense, sparse-block with blocks aligned with the elements);
 * NM_SPARSE (or a sparse-block M whose blocks are not aligned) through sparse products */
static NumericsMatrix* transform_matrix(const MixedTransform* t, NumericsMatrix* M) {
  int n = t->n;
  if (M->storageType == NM_DENSE) {
    NumericsMatrix* My = NM_copy(M);
    for (int r = 0; r < n; r++)
      if (t->Te[r]) {
        left_apply(t->Te[r], My->dense + r, n, n);
        right_apply(t->Te[r], My->dense + (size_t)r * (size_t)n, n, n);
      }
    return My;
  }
  if (M->storageType == NM_SPARSE_BLOCK) {
    SparseBlockStructuredMatrix* S = M->sparse_block;
    int aligned = 1; /* each transformed element is exactly one block row / column */
    for (int r = 0; r < n && aligned; r++) {
      if (!t->Te[r]) continue;
      int found_row = 0, found_col = 0;
      for (size_t bi = 0; bi < S->blocknumber0; bi++) {
        size_t start = bi ? S->blocksize0[bi - 1] : 0;
        if (start == (size_t)r && S->blocksize0[bi] - start == 3) found_row = 1;
      }
      for (size_t bj = 0; bj < S->blocknumber1; bj++) {
        size_t start = bj ? S->blocksize1[bj - 1] : 0;
        if (start == (size_t)r && S->blocksize1[bj] - start == 3) found_col = 1;
      }
      aligned = found_row && found_col;
    }
    if (aligned) {
      NumericsMatrix* My = NM_copy(M);
      SparseBlockStructuredMatrix* Sy = My->sparse_block;
      for (size_t bi = 0; bi < Sy->filled1 - 1; bi++) {
        size_t r0 = bi ? Sy->blocksize0[bi - 1] : 0;
        int rows = (int)(Sy->blocksize0[bi] - r0);
        for (size_t k = Sy->index1_data[bi]; k < Sy->index1_data[bi + 1]; k++) {
          size_t bj = Sy->index2_data[k];
          size_t c0 = bj ? Sy->blocksize1[bj - 1] : 0;
          int cols = (int)(Sy->blocksize1[bj] - c0);
          if (t->Te[r0]) left_apply(t->Te[r0], Sy->block[k], rows, cols);
          if (t->Te[c0]) right_apply(t->Te[c0], Sy->block[k], rows, rows);
        }
      }
      return My;
    }
  }
  NumericsMatrix* Tt = block_diagonal(t, 1);
  NumericsMatrix* T = block_diagonal(t, 0);
  NumericsMatrix* MT = NM_multiply(M, T);
  NumericsMatrix* My = NM_multiply(Tt, MT);
  NM_free(MT);
  NM_free(T);
  NM_free(Tt);
  return My;
}

/* Schur structure of the problem in the variables y (s = T y): M_y = T^T M T, i.e. B_1 T,
 * T^T B_2, T_e^T C_e T_e on the transformed elements (A unchanged), as
 * plasticity_2d_driver. New structure: free with schur_free. */
static PlasticitySchurStructure* schur_change_of_variables(const MixedProblem* problem,
                                                           const MixedTransform* t) {
  const PlasticitySchurStructure* s = problem->schur;
  PlasticitySchurStructure* y =
      (PlasticitySchurStructure*)calloc(1, sizeof(PlasticitySchurStructure));
  y->n_v = s->n_v;
  y->A = s->A;
  NumericsMatrix* T = block_diagonal(t, 0);
  NumericsMatrix* Tt = block_diagonal(t, 1);
  y->B1 = NM_multiply(s->B1, T);
  y->B2 = NM_multiply(Tt, s->B2);
  NM_free(T);
  NM_free(Tt);
  int ne = 0;
  for (int b = 0; b < problem->num_blocks; b++) ne += problem->blocks[b].num_elements;
  y->C = (double*)malloc((size_t)(9 * (ne > 0 ? ne : 1)) * sizeof(double));
  memcpy(y->C, s->C, (size_t)(9 * ne) * sizeof(double));
  int k = 0;
  for (int b = 0; b < problem->num_blocks; b++) {
    const MixedProblemBlock* block = &problem->blocks[b];
    for (int e = 0; e < block->num_elements; e++, k++) {
      const double* Te = t->Te[block->start_index + block->dimension * e]; /* row-major */
      if (!Te) continue;
      const double* C = &s->C[9 * k]; /* column-major */
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) {
          double sum = 0.0;
          for (int p = 0; p < 3; p++)
            for (int l = 0; l < 3; l++) sum += Te[3 * p + i] * C[p + 3 * l] * Te[3 * l + j];
          y->C[9 * k + i + 3 * j] = sum;
        }
    }
  }
  return y;
}

static void schur_free(PlasticitySchurStructure* y) {
  plasticitySchurStructure_clear_workspace(y);
  NM_free(y->B1);
  NM_free(y->B2);
  free(y->C);
  free(y);
}

int mixedProblem_has_change_of_variables(MixedProblem* problem) {
  double T[9], Tinv[9];
  for (int b = 0; b < problem->num_blocks; b++)
    if (mixedProblem_block_change_of_variables(&problem->blocks[b], T, Tinv)) return 1;
  return 0;
}

int mixedProblem_driver_change_of_variables(MixedProblem* problem, double* z, double* w,
                                            SolverOptions* options) {
  int nb = problem->num_blocks;
  MixedTransform t;
  double* Tinv_blocks = (double*)malloc((size_t)(9 * (nb > 0 ? nb : 1)) * sizeof(double));
  transform_build(problem, &t, Tinv_blocks);

  /* problem in the variables y: blocks in cone coordinates, plane stress -> ball */
  MixedProblem solved = *problem;
  solved.blocks = (MixedProblemBlock*)malloc((size_t)nb * sizeof(MixedProblemBlock));
  Mixed_VonMises_model* von_mises =
      (Mixed_VonMises_model*)malloc((size_t)(nb > 0 ? nb : 1) * sizeof(Mixed_VonMises_model));
  for (int b = 0; b < nb; b++) {
    solved.blocks[b] = problem->blocks[b];
    MixedProblemBlock* block = &solved.blocks[b];
    double T[9], Tinv[9];
    if (!mixedProblem_block_change_of_variables(block, T, Tinv)) continue;
    block->stress_coordinates = PLASTICITY_STRESS_COORDINATES_CONE;
    if (block->model_type == MIXED_MODEL_VON_MISES && block->model.von_mises &&
        block->model.von_mises->hypothesis == PLASTICITY_VONMISES_PLANE_STRESS) {
      von_mises[b] = *block->model.von_mises;
      von_mises[b].hypothesis = PLASTICITY_VONMISES_BALL;
      block->model.von_mises = &von_mises[b];
    }
  }
  solved.M = transform_matrix(&t, problem->M);
  if (problem->schur) solved.schur = schur_change_of_variables(problem, &t);
  solved.q = (double*)malloc((size_t)problem->total_dimension * sizeof(double));
  map_vector(problem, t.storage, 1, problem->q, solved.q); /* q_y = T^T q */
  map_vector(problem, Tinv_blocks, 0, z, z);               /* y = T^{-1} s (warm start) */

  int info = mixedProblem_driver(&solved, z, w, options);

  map_vector(problem, t.storage, 0, z, z);   /* s = T y */
  map_vector(problem, Tinv_blocks, 1, w, w); /* w = T^{-T} w_y */
  NM_free(solved.M);
  if (solved.schur) schur_free(solved.schur);
  free(solved.q);
  free(solved.blocks);
  free(von_mises);
  free(Tinv_blocks);
  transform_free(&t);
  return info;
}
