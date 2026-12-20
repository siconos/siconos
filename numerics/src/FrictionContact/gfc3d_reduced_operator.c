// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/* Reduced operator of a global friction-contact problem without W (gfc3d_reduced_operator.h).
 * Z and the diagonal blocks were built in gfc3d_nsgs.c before 2026-12-17 (same code). */

#include "gfc3d_reduced_operator.h"

#include <stdlib.h>  // for calloc, malloc, free
#include <string.h>  // for memset

#include "GlobalFrictionContactProblem.h"  // for GlobalFrictionContactProblem
#include "NumericsMatrix.h"  // for NM_gemv, NM_tgemv, NM_LU_solve, NM_multiply...
#include "NumericsSparseMatrix.h"
#include "NumericsVector.h"  // for NV_calloc
#include "SparseBlockMatrix.h"
#include "numerics_errors.h"   // for numerics_error
#include "numerics_verbose.h"  // for numerics_printf_verbose

/* Largest diagonal block of M inverted densely. Above it (FEM matrices are one connected
 * component, i.e. one block of size n), Z is computed by a sparse LU of M. */
#define GFC3D_REDUCED_MAX_DIAGONAL_BLOCK 64

static int reduced_build_Z(GlobalFrictionContactProblem* problem, GFC3D_ReducedOperator* d) {
  const int n = d->n;
  const int m = d->m;
  int info = 0;

  NumericsMatrix* Minv = NULL;
  NumericsMatrix* Ms = NULL;

  if (problem->M_inverse) {
    numerics_printf_verbose(
        1, "gfc3d_reduced_operator: Z = M^{-1} H with the given inverse of M");
    Minv = NM_copy_to_sparse(problem->M_inverse, 0.0);
  } else {
    Ms = NM_copy_to_sparse(problem->M, 0.0);
    size_t block_number = 0;
    size_t* blocksizes = NULL;
    if (NM_is_small_diagonal_block_matrix(Ms, GFC3D_REDUCED_MAX_DIAGONAL_BLOCK, &block_number,
                                          &blocksizes)) {
      numerics_printf_verbose(1, "gfc3d_reduced_operator: M is block diagonal (%zu blocks)",
                              block_number);
      Minv = NM_inverse_diagonal_block_matrix(Ms, (int)block_number, blocksizes);
    }
    free(blocksizes);
  }

  if (Minv) {
    NM_gemv(1.0, Minv, problem->q, 0.0, d->v_free);
    d->Z = NM_multiply(Minv, d->Hs);
    NM_free(Minv);
  } else {
    /* general M: one LU factorization, then 3 solves per contact (columns of H) */
    numerics_printf_verbose(
        1, "gfc3d_reduced_operator: M is not block diagonal, Z by %d solves", d->nc);
    info = NM_LU_factorize(Ms);
    if (info) {
      NM_free(Ms);
      return numerics_error("gfc3d_reduced_operator",
                            "LU factorization of M failed (info = %d)", info);
    }
    NV_copy(n, problem->q, d->v_free);
    info = NM_LU_solve(Ms, d->v_free, 1);

    d->Z = NM_create(NM_SPARSE, n, m);
    NM_triplet_alloc(d->Z, (CS_INT)(d->Hc->p[m] > 0 ? d->Hc->p[m] : 1));
    d->Z->sparse->origin = NSM_TRIPLET;
    double* cols = NV_calloc(3 * n);
    const CS_INT* Hp = d->Hc->p;
    const CS_INT* Hi = d->Hc->i;
    const double* Hx = d->Hc->x;
    for (int c = 0; c < d->nc && !info; c++) {
      NV_memzero(cols, 3 * n);
      for (int k = 0; k < 3; k++)
        for (CS_INT p = Hp[3 * c + k]; p < Hp[3 * c + k + 1]; p++) cols[k * n + Hi[p]] = Hx[p];
      info = NM_LU_solve(Ms, cols, 3);
      for (int k = 0; k < 3; k++)
        for (int i = 0; i < n; i++)
          if (cols[k * n + i] != 0.0) NM_entry(d->Z, i, 3 * c + k, cols[k * n + i]);
    }
    free(cols);
    if (info) {
      NM_free(Ms);
      return numerics_error("gfc3d_reduced_operator", "solve with M failed (info = %d)", info);
    }
  }
  if (Ms) NM_free(Ms);

  d->Zc = NM_csc(d->Z);
  return d->Zc ? 0
               : numerics_error("gfc3d_reduced_operator", "Z = M^{-1} H could not be built");
}

/* proxy M: the diagonal blocks W_cc = H_c^T Z_c in a block-diagonal NM_SPARSE_BLOCK */
static NumericsMatrix* reduced_diagonal_blocks(GFC3D_ReducedOperator* d) {
  const int nc = d->nc;
  NumericsMatrix* W = NM_create(NM_SPARSE_BLOCK, d->m, d->m);
  SparseBlockStructuredMatrix* sbm = W->sparse_block;
  sbm->nbblocks = nc;
  sbm->blocknumber0 = nc;
  sbm->blocknumber1 = nc;
  sbm->block = (double**)malloc((size_t)nc * sizeof(double*));
  sbm->blocksize0 = NA_alloc(nc);
  sbm->blocksize1 = NA_alloc(nc);
  sbm->filled1 = nc + 1;
  sbm->filled2 = nc;
  sbm->index1_data = NA_alloc(nc + 1);
  sbm->index2_data = NA_alloc(nc);

  const CS_INT* Hp = d->Hc->p;
  const CS_INT* Hi = d->Hc->i;
  const double* Hx = d->Hc->x;
  const CS_INT* Zp = d->Zc->p;
  const CS_INT* Zi = d->Zc->i;
  const double* Zx = d->Zc->x;
  double* zcol = d->work_n; /* scattered column of Z, zero outside the scatter */
  NV_memzero(zcol, d->n);

  for (int c = 0; c < nc; c++) {
    sbm->blocksize0[c] = 3 * (c + 1);
    sbm->blocksize1[c] = 3 * (c + 1);
    sbm->index1_data[c] = c;
    sbm->index2_data[c] = c;
    double* block = NV_alloc(9);
    for (int l = 0; l < 3; l++) {
      const int col = 3 * c + l;
      for (CS_INT p = Zp[col]; p < Zp[col + 1]; p++) zcol[Zi[p]] = Zx[p];
      for (int k = 0; k < 3; k++) {
        const int row = 3 * c + k;
        double s = 0.0;
        for (CS_INT p = Hp[row]; p < Hp[row + 1]; p++) s += Hx[p] * zcol[Hi[p]];
        block[k + 3 * l] = s;
      }
      for (CS_INT p = Zp[col]; p < Zp[col + 1]; p++) zcol[Zi[p]] = 0.0;
    }
    sbm->block[c] = block;
  }
  sbm->index1_data[nc] = nc;
  return W;
}

int gfc3d_reduced_operator_init(GFC3D_ReducedOperator* op,
                                GlobalFrictionContactProblem* problem) {
  memset(op, 0, sizeof(*op));
  op->nc = problem->numberOfContacts;
  op->n = problem->M->size0;
  op->m = 3 * op->nc;
  op->v_free = NV_calloc(op->n);
  op->work_n = NV_calloc(op->n);
  op->Hs = NM_copy_to_sparse(problem->H, 0.0);
  op->Hc = NM_csc(op->Hs);
  int info = reduced_build_Z(problem, op);
  if (info) return info;
  op->q_red = NV_calloc(op->m);
  NV_copy(op->m, problem->b, op->q_red);
  NM_tgemv(1.0, op->Hs, op->v_free, 1.0, op->q_red); /* q_red = H^T v_free + b */
  op->W_diag = reduced_diagonal_blocks(op);
  return 0;
}

void gfc3d_reduced_operator_free(GFC3D_ReducedOperator* op) {
  if (op->W_diag) NM_free(op->W_diag);
  if (op->Hs) NM_free(op->Hs);
  if (op->Z) NM_free(op->Z);
  free(op->v_free);
  free(op->q_red);
  free(op->work_n);
  memset(op, 0, sizeof(*op));
}

void gfc3d_reduced_operator_velocity(const GFC3D_ReducedOperator* op, const double* r,
                                     double* v) {
  NV_copy(op->n, op->v_free, v);
  if (op->m > 0) NM_gemv(1.0, op->Z, (double*)r, 1.0, v);
}

void gfc3d_reduced_operator_product(void* data, const double* x, double* y) {
  GFC3D_ReducedOperator* op = (GFC3D_ReducedOperator*)data;
  NM_gemv(1.0, op->Z, (double*)x, 0.0, op->work_n);
  NM_tgemv(1.0, op->Hs, op->work_n, 0.0, y);
}
