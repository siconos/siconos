// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/* Condensation of the global plasticity problem (GlobalPlasticityProblem.h) and call of the
 * target plasticity solver.
 *
 * Unknowns x = [x_v; x_s]: s (sigma), the rows of x touched by the columns of H (the stresses
 * constrained by the cones), v the others (the velocities, and the stresses without a cone
 * if any: none in the FEM problems). Blocks W_vv, W_vs, W_sv, W_ss of W, q_v, q_s of q,
 * H_s = H(s, :). With H_s square and invertible (a
 * permutation of 3x3 blocks for the FEM problems), x_s = H_s^-T (y - b) and
 *
 *   M_p = H_s^-1 (W_ss - W_sv W_vv^-1 W_vs) H_s^-T,   q_p = -M_p b - H_s^-1 q~,
 *   q~ = q_s - W_sv W_vv^-1 q_v,
 *   x_v = W_vv^-1 (q_v - W_vs x_s).
 *
 * The condensation (M_p, the Schur structure of M_p, W_vv^-1 W_vs, H_s^-1) is built once
 * (first call after globalPlasticity_reset_condensation), the right-hand sides at each call.
 * It is exported (global_plasticity_condensation.h) for globalMixedProblem_driver
 * (MixedProblems), which adds the frictional contacts. W_vv diagonal (lumped mass, all
 * stresses constrained) is
 * inverted entry-wise, otherwise it is factorized once with NM_LU_factorize (columns of
 * W_vv^-1 W_vs solved one by one: expensive, M_p is then dense in practice). Same formulas
 * as the former Eigen condensation of mechanics fem::nonsmooth_formulations::Plasticity
 * (docs/devel/FEM_PLASTICITY_SCHEME.md, sections 7 and 9). */

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "CSparseMatrix.h"
#include "GlobalPlasticityProblem.h"
#include "NonSmoothDrivers.h"
#include "NumericsMatrix.h"
#include "NumericsSparseMatrix.h"
#include "Plasticity_options.h"
#include "SolverOptions.h"
#include "global_plasticity_condensation.h"
#include "numerics_verbose.h"
#include "plasticity_2d_stress_coordinates.h"

double globalPlasticity_clock(void) {
  struct timespec t;
  clock_gettime(CLOCK_MONOTONIC, &t);
  return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec;
}

/* ---------------------------------------------------------------- sparse helpers */

/* NumericsMatrix (NM_SPARSE) owning the compressed-column matrix C */
static NumericsMatrix* nm_of_csc(CSparseMatrix* C) {
  NumericsMatrix* A = NM_create(NM_SPARSE, (int)C->m, (int)C->n);
  NumericsSparseMatrix* s = numericsSparseMatrix(A);
  s->csc = C;
  s->origin = NSM_CSC;
  return A;
}

/* rows sorted in each column, exact zeros dropped (transpose twice); frees A */
static CSparseMatrix* csc_clean(CSparseMatrix* A) {
  if (!A) return NULL;
  cs_dropzeros(A);
  CSparseMatrix* T = cs_transpose(A, 1);
  cs_spfree(A);
  CSparseMatrix* B = cs_transpose(T, 1);
  cs_spfree(T);
  return B;
}

/* A(rows, cols): row_map[i] = new row of row i (-1: dropped), m_out rows; the n_out
 * columns cols[0..n_out-1] (or col0 + k if cols is NULL). Exact zeros dropped. */
static CSparseMatrix* csc_select(const CSparseMatrix* A, const CS_INT* row_map, CS_INT m_out,
                                 const CS_INT* cols, CS_INT col0, CS_INT n_out) {
  CS_INT nz = 0;
  for (CS_INT k = 0; k < n_out; k++) {
    CS_INT j = cols ? cols[k] : col0 + k;
    for (CS_INT p = A->p[j]; p < A->p[j + 1]; p++)
      if (row_map[A->i[p]] >= 0 && A->x[p] != 0.0) nz++;
  }
  CSparseMatrix* C = cs_spalloc(m_out, n_out, nz > 0 ? nz : 1, 1, 0);
  nz = 0;
  for (CS_INT k = 0; k < n_out; k++) {
    CS_INT j = cols ? cols[k] : col0 + k;
    C->p[k] = nz;
    for (CS_INT p = A->p[j]; p < A->p[j + 1]; p++)
      if (row_map[A->i[p]] >= 0 && A->x[p] != 0.0) {
        C->i[nz] = row_map[A->i[p]];
        C->x[nz++] = A->x[p];
      }
  }
  C->p[n_out] = nz;
  return C;
}

/* y += alpha A x */
static void csc_gemv(const CSparseMatrix* A, const double* x, double alpha, double* y) {
  for (CS_INT j = 0; j < A->n; j++) {
    double xj = alpha * x[j];
    if (xj == 0.0) continue;
    for (CS_INT p = A->p[j]; p < A->p[j + 1]; p++) y[A->i[p]] += A->x[p] * xj;
  }
}

static CSparseMatrix* csc_copy(const CSparseMatrix* A) {
  CSparseMatrix* C = cs_spalloc(A->m, A->n, A->p[A->n] > 0 ? A->p[A->n] : 1, 1, 0);
  memcpy(C->p, A->p, (size_t)(A->n + 1) * sizeof(CS_INT));
  memcpy(C->i, A->i, (size_t)A->p[A->n] * sizeof(CS_INT));
  memcpy(C->x, A->x, (size_t)A->p[A->n] * sizeof(double));
  return C;
}

/* A^-1 B for B sparse, A a factorized NumericsMatrix (NM_LU_factorize), column by column */
static CSparseMatrix* lu_solve_columns(NumericsMatrix* A, const CSparseMatrix* B) {
  CS_INT n = B->m;
  double* w = (double*)malloc((size_t)(n > 0 ? n : 1) * sizeof(double));
  CSparseMatrix* T = cs_spalloc(n, B->n, B->p[B->n] > 0 ? B->p[B->n] : 1, 1, 1);
  for (CS_INT j = 0; j < B->n; j++) {
    if (B->p[j] == B->p[j + 1]) continue;
    memset(w, 0, (size_t)n * sizeof(double));
    for (CS_INT p = B->p[j]; p < B->p[j + 1]; p++) w[B->i[p]] = B->x[p];
    if (NM_LU_solve(A, w, 1)) {
      cs_spfree(T);
      free(w);
      return NULL;
    }
    for (CS_INT i = 0; i < n; i++)
      if (w[i] != 0.0) cs_entry(T, i, j, w[i]);
  }
  free(w);
  CSparseMatrix* C = cs_compress(T);
  cs_spfree(T);
  return C;
}

/* inverse of a 3x3 column-major matrix (Gauss-Jordan, partial pivoting); 1 if singular */
static int inverse3(const double* B, double* Binv) {
  double a[9], scale = 0.0;
  memcpy(a, B, sizeof(a));
  for (int k = 0; k < 9; k++) {
    Binv[k] = (k % 4 == 0) ? 1.0 : 0.0;
    if (fabs(a[k]) > scale) scale = fabs(a[k]);
  }
  if (scale == 0.0) return 1;
  for (int k = 0; k < 3; k++) {
    int piv = k;
    for (int i = k + 1; i < 3; i++)
      if (fabs(a[i + 3 * k]) > fabs(a[piv + 3 * k])) piv = i;
    if (fabs(a[piv + 3 * k]) <= 1e-14 * scale) return 1;
    for (int j = 0; j < 3; j++) {
      double t = a[k + 3 * j];
      a[k + 3 * j] = a[piv + 3 * j];
      a[piv + 3 * j] = t;
      t = Binv[k + 3 * j];
      Binv[k + 3 * j] = Binv[piv + 3 * j];
      Binv[piv + 3 * j] = t;
    }
    double d = a[k + 3 * k];
    for (int j = 0; j < 3; j++) {
      a[k + 3 * j] /= d;
      Binv[k + 3 * j] /= d;
    }
    for (int i = 0; i < 3; i++) {
      if (i == k) continue;
      double f = a[i + 3 * k];
      for (int j = 0; j < 3; j++) {
        a[i + 3 * j] -= f * a[k + 3 * j];
        Binv[i + 3 * j] -= f * Binv[k + 3 * j];
      }
    }
  }
  return 0;
}

/* H_s^-1: each group of 3 columns (one element) has its non-zeros in 3 rows: inverted block
 * by block; otherwise (general H_s) sparse LU and columns of the identity. NULL if singular */
static CSparseMatrix* block_inverse(const CSparseMatrix* Hs) {
  CS_INT m = Hs->n;
  if (m % 3 == 0) {
    CSparseMatrix* T = cs_spalloc(m, m, 9 * (m / 3) > 0 ? 9 * (m / 3) : 1, 1, 1);
    int blocks = 1;
    for (CS_INT k = 0; blocks && k < m / 3; k++) {
      CS_INT rows[3];
      int n_v = 0;
      for (CS_INT j = 3 * k; blocks && j < 3 * k + 3; j++)
        for (CS_INT p = Hs->p[j]; p < Hs->p[j + 1]; p++) {
          int found = 0;
          for (int a = 0; a < n_v; a++) found |= (rows[a] == Hs->i[p]);
          if (found) continue;
          if (n_v == 3) {
            blocks = 0;
            break;
          }
          rows[n_v++] = Hs->i[p];
        }
      if (!blocks || n_v != 3) {
        blocks = 0;
        break;
      }
      double B[9] = {0}, Binv[9];
      for (int j = 0; j < 3; j++)
        for (CS_INT p = Hs->p[3 * k + j]; p < Hs->p[3 * k + j + 1]; p++)
          for (int i = 0; i < 3; i++)
            if (Hs->i[p] == rows[i]) B[i + 3 * j] = Hs->x[p];
      if (inverse3(B, Binv)) {
        cs_spfree(T);
        return NULL;
      }
      /* Hs(rows, cols_k) = B  =>  Hs^-1(cols_k, rows) = B^-1 */
      for (int a = 0; a < 3; a++)
        for (int i = 0; i < 3; i++)
          if (Binv[a + 3 * i] != 0.0) cs_entry(T, 3 * k + a, rows[i], Binv[a + 3 * i]);
    }
    if (blocks) {
      CSparseMatrix* C = cs_compress(T);
      cs_spfree(T);
      return csc_clean(C);
    }
    cs_spfree(T);
  }
  numerics_printf_verbose(1,
                          "globalPlasticity_driver: H_s is not made of 3x3 blocks, sparse LU "
                          "of H_s (dense inverse)");
  NumericsMatrix* lu = nm_of_csc(csc_copy(Hs));
  CSparseMatrix* Id = cs_spalloc(m, m, m > 0 ? m : 1, 1, 0);
  for (CS_INT j = 0; j < m; j++) {
    Id->p[j] = j;
    Id->i[j] = j;
    Id->x[j] = 1.0;
  }
  Id->p[m] = m;
  CSparseMatrix* Hinv = NM_LU_factorize(lu) ? NULL : lu_solve_columns(lu, Id);
  cs_spfree(Id);
  NM_free(lu);
  return Hinv;
}

/* W_vv^-1 B (B with n_v rows) */
static CSparseMatrix* Wvv_solve_matrix(GlobalPlasticityCondensation* cond,
                                       const CSparseMatrix* B) {
  if (cond->dinv) {
    CSparseMatrix* X = csc_copy(B);
    for (CS_INT p = 0; p < X->p[X->n]; p++) X->x[p] *= cond->dinv[X->i[p]];
    return X;
  }
  if (cond->n_v == 0) return csc_copy(B);
  return lu_solve_columns(cond->Wvv_lu, B);
}

/* w = W_vv^-1 v (in place) */
static int Wvv_solve_vector(GlobalPlasticityCondensation* cond, double* v) {
  if (cond->dinv) {
    for (int i = 0; i < cond->n_v; i++) v[i] *= cond->dinv[i];
    return 0;
  }
  if (cond->n_v == 0) return 0;
  return NM_LU_solve(cond->Wvv_lu, v, 1);
}

/* ---------------------------------------------------------------- condensation */

static void free_condensation(GlobalPlasticityCondensation* cond) {
  if (!cond) return;
  free(cond->map_s);
  free(cond->map_v);
  CSparseMatrix* cs[] = {cond->Wsv, cond->X, cond->Hs_inv, cond->Hs_inv_t, cond->B2, cond->XH};
  for (size_t k = 0; k < sizeof(cs) / sizeof(cs[0]); k++)
    if (cs[k]) cs_spfree(cs[k]);
  NM_free(cond->Wvv);
  NM_free(cond->Wvv_lu);
  NM_free(cond->Mp);
  NM_free(cond->B1);
  plasticitySchurStructure_clear_workspace(&cond->schur);
  NM_free(cond->schur.B2);
  NM_free(cond->My);
  plasticity_2d_schur_free(cond->schur_y);
  free(cond->qy);
  free(cond->dinv);
  free(cond->C);
  free(cond->qp);
  free(cond->qs);
  free(cond->qv);
  free(cond->wqv);
  free(cond->work_s);
  free(cond->work_v);
  free(cond);
}

void globalPlasticity_reset_condensation(GlobalPlasticityProblem* problem) {
  if (!problem) return;
  free_condensation(problem->condensation);
  problem->condensation = NULL;
}

void globalPlasticity_condensation_times(const GlobalPlasticityProblem* problem,
                                         double* t_build, double* t_step, double* t_solve) {
  GlobalPlasticityCondensation* cond = problem->condensation;
  *t_build = cond ? cond->t_build : 0.0;
  *t_step = cond ? cond->t_step : 0.0;
  *t_solve = cond ? cond->t_solve : 0.0;
}

/* compressed-column form of A (a sparse copy if A is not NM_SPARSE, in *tmp) */
static CSparseMatrix* csc_of(NumericsMatrix* A, NumericsMatrix** tmp) {
  *tmp = NULL;
  if (A->storageType != NM_SPARSE) {
    *tmp = NM_copy_to_sparse(A, 0.0);
    return NM_csc(*tmp);
  }
  return NM_csc(A);
}

/* plasticity part of the condensation; NULL (with a message) on failure */
static GlobalPlasticityCondensation* build_condensation(GlobalPlasticityProblem* problem) {
  double t0 = globalPlasticity_clock();
  NumericsMatrix *tmpW, *tmpH;
  CSparseMatrix* W = csc_of(problem->W, &tmpW);
  CSparseMatrix* H = csc_of(problem->H, &tmpH);
  GlobalPlasticityCondensation* cond =
      (GlobalPlasticityCondensation*)calloc(1, sizeof(GlobalPlasticityCondensation));
  int n = (int)W->n;
  int nc = problem->numberOfCones;
  cond->n = n;
  cond->n_s = 3 * nc;
  const char* error = NULL;
  if (problem->dimension != 3 || cond->n_s != (int)H->n || H->m != n) {
    error = "inconsistent sizes (H must have 3 n_c columns and n rows)";
    goto fail;
  }

  /* rows s (stresses): touched by the plasticity columns */
  cond->map_s = (CS_INT*)malloc((size_t)n * sizeof(CS_INT));
  cond->map_v = (CS_INT*)malloc((size_t)n * sizeof(CS_INT));
  for (int i = 0; i < n; i++) cond->map_s[i] = -1;
  for (CS_INT j = 0; j < H->n; j++)
    for (CS_INT p = H->p[j]; p < H->p[j + 1]; p++)
      if (H->x[p] != 0.0) cond->map_s[H->i[p]] = 1;
  CS_INT *c_idx = (CS_INT*)malloc((size_t)n * sizeof(CS_INT)),
         *r_idx = (CS_INT*)malloc((size_t)n * sizeof(CS_INT));
  int n_s = 0, n_v = 0;
  for (int i = 0; i < n; i++) {
    if (cond->map_s[i] > 0) {
      cond->map_s[i] = n_s;
      cond->map_v[i] = -1;
      c_idx[n_s++] = i;
    } else {
      cond->map_v[i] = n_v;
      r_idx[n_v++] = i;
    }
  }
  cond->n_v = n_v;
  if (n_s != cond->n_s) {
    free(c_idx);
    free(r_idx);
    numerics_printf_verbose(0, "globalPlasticity_driver: %d constrained unknowns for %d", n_s,
                            cond->n_s);
    error =
        "the columns of H must constrain as many unknowns as their number (one "
        "interaction per stress block)";
    goto fail;
  }

  /* blocks of W and H_s */
  CSparseMatrix* Wss = csc_select(W, cond->map_s, n_s, c_idx, 0, n_s);
  CSparseMatrix* Wvs = csc_select(W, cond->map_v, n_v, c_idx, 0, n_s);
  cond->Wsv = csc_select(W, cond->map_s, n_s, r_idx, 0, n_v);
  CSparseMatrix* Wvv = csc_select(W, cond->map_v, n_v, r_idx, 0, n_v);
  CSparseMatrix* Hs = csc_select(H, cond->map_s, n_s, NULL, 0, n_s);
  free(c_idx);
  free(r_idx);

  /* W_vv: diagonal or factorized once */
  int diagonal = 1;
  double* d = (double*)calloc((size_t)(n_v > 0 ? n_v : 1), sizeof(double));
  for (CS_INT j = 0; diagonal && j < n_v; j++)
    for (CS_INT p = Wvv->p[j]; p < Wvv->p[j + 1]; p++) {
      if (Wvv->i[p] == j)
        d[j] = Wvv->x[p];
      else if (Wvv->x[p] != 0.0) {
        diagonal = 0;
        break;
      }
    }
  for (int j = 0; diagonal && j < n_v; j++)
    if (d[j] == 0.0) diagonal = 0;
  if (diagonal) {
    for (int j = 0; j < n_v; j++) d[j] = 1.0 / d[j];
    cond->dinv = d;
  } else {
    free(d);
    cond->Wvv_lu = nm_of_csc(csc_copy(Wvv));
    if (NM_LU_factorize(cond->Wvv_lu)) {
      cs_spfree(Wss);
      cs_spfree(Wvs);
      cs_spfree(Wvv);
      cs_spfree(Hs);
      error = "LU of W_vv failed";
      goto fail;
    }
  }
  cond->Wvv = nm_of_csc(Wvv);
  cond->X = Wvv_solve_matrix(cond, Wvs);

  /* H_s^-1 */
  cond->Hs_inv = block_inverse(Hs);
  cs_spfree(Hs);
  if (!cond->Hs_inv || !cond->X) {
    cs_spfree(Wss);
    cs_spfree(Wvs);
    error = "H_s is not invertible (or the solve with W_vv failed)";
    goto fail;
  }
  cond->Hs_inv_t = cs_transpose(cond->Hs_inv, 1);

  /* M_p = H_s^-1 (W_ss - W_sv X) H_s^-T */
  CSparseMatrix* WcrX = cs_multiply(cond->Wsv, cond->X);
  CSparseMatrix* Wred = cs_add(Wss, WcrX, 1.0, -1.0);
  cs_spfree(WcrX);
  CSparseMatrix* T = cs_multiply(cond->Hs_inv, Wred);
  cs_spfree(Wred);
  cond->Mp = nm_of_csc(csc_clean(cs_multiply(T, cond->Hs_inv_t)));
  cs_spfree(T);

  /* Schur structure: C = H_s^-1 W_ss H_s^-T block diagonal (3x3 per element) */
  T = cs_multiply(cond->Hs_inv, Wss);
  CSparseMatrix* Cs = csc_clean(cs_multiply(T, cond->Hs_inv_t));
  cs_spfree(T);
  cs_spfree(Wss);
  cond->B2 = csc_clean(cs_multiply(cond->Hs_inv, cond->Wsv));
  int block_diagonal = 1;
  double* C = (double*)calloc((size_t)(3 * n_s > 0 ? 3 * n_s : 1), sizeof(double));
  for (CS_INT j = 0; block_diagonal && j < Cs->n; j++)
    for (CS_INT p = Cs->p[j]; p < Cs->p[j + 1]; p++) {
      CS_INT i = Cs->i[p];
      if (i / 3 != j / 3) {
        block_diagonal = 0;
        break;
      }
      C[9 * (i / 3) + i % 3 + 3 * (j % 3)] = Cs->x[p];
    }
  cs_spfree(Cs);
  if (block_diagonal) {
    cond->C = C;
    cond->B1 = nm_of_csc(csc_clean(cs_multiply(Wvs, cond->Hs_inv_t)));
    cond->schur.n_v = n_v;
    cond->schur.A = cond->Wvv;
    cond->schur.B1 = cond->B1;
    cond->schur.B2 = nm_of_csc(csc_copy(cond->B2));
    cond->schur.C = C;
  } else
    free(C);
  cs_spfree(Wvs);

  /* the condensed plasticity problem (model of the global problem, not owned) */
  cond->qp = (double*)calloc((size_t)(n_s > 0 ? n_s : 1), sizeof(double));
  cond->qs = (double*)calloc((size_t)(n_s > 0 ? n_s : 1), sizeof(double));
  cond->work_s = (double*)calloc((size_t)(n_s > 0 ? n_s : 1), sizeof(double));
  cond->qv = (double*)calloc((size_t)(n_v > 0 ? n_v : 1), sizeof(double));
  cond->wqv = (double*)calloc((size_t)(n_v > 0 ? n_v : 1), sizeof(double));
  cond->work_v = (double*)calloc((size_t)(n_v > 0 ? n_v : 1), sizeof(double));
  PlasticityProblem* local = &cond->local;
  local->dimension = 3;
  local->numberOfCones = nc;
  local->M = cond->Mp;
  local->q = cond->qp;
  local->model_type = problem->model_type;
  local->model = problem->model;
  local->stress_coordinates = problem->stress_coordinates;
  local->schur = cond->C ? &cond->schur : NULL;

  NM_free(tmpW);
  NM_free(tmpH);
  cond->t_build = globalPlasticity_clock() - t0;
  numerics_printf_verbose(
      1,
      "globalPlasticity_driver: condensation n = %d (r %d, c %d), W_vv %s, "
      "nnz(M_p) = %ld, Schur structure %s, %.4f s",
      n, n_v, n_s, cond->dinv ? "diagonal" : "factorized", (long)NM_nnz(cond->Mp),
      cond->C ? "yes" : "no", cond->t_build);
  return cond;

fail:
  numerics_error_log("globalPlasticity_driver", "condensation: %s", error);
  NM_free(tmpW);
  NM_free(tmpH);
  free_condensation(cond);
  return NULL;
}

int globalPlasticity_condensed_rhs(GlobalPlasticityProblem* problem,
                                   GlobalPlasticityCondensation* cond) {
  int n = cond->n, n_s = cond->n_s, n_v = cond->n_v;
  for (int i = 0; i < n; i++) {
    if (cond->map_s[i] >= 0)
      cond->qs[cond->map_s[i]] = problem->q[i];
    else
      cond->qv[cond->map_v[i]] = problem->q[i];
  }
  memcpy(cond->wqv, cond->qv, (size_t)n_v * sizeof(double));
  if (Wvv_solve_vector(cond, cond->wqv)) return 1;
  /* q~ = q_s - W_sv W_vv^-1 q_v */
  memcpy(cond->work_s, cond->qs, (size_t)n_s * sizeof(double));
  csc_gemv(cond->Wsv, cond->wqv, -1.0, cond->work_s);
  /* q_p = -M_p b_p - H_s^-1 q~ */
  memset(cond->qp, 0, (size_t)n_s * sizeof(double));
  NM_gemv(-1.0, cond->Mp, problem->b, 0.0, cond->qp);
  csc_gemv(cond->Hs_inv, cond->work_s, -1.0, cond->qp);
  return 0;
}

void globalPlasticity_back_substitution(GlobalPlasticityProblem* problem,
                                        GlobalPlasticityCondensation* cond, const double* yp,
                                        const double* dxv, double* x) {
  int n = cond->n, n_s = cond->n_s, n_v = cond->n_v;
  /* x_s = H_s^-T (y_p - b_p) */
  for (int i = 0; i < n_s; i++) cond->work_s[i] = yp[i] - problem->b[i];
  double* xs = cond->qs; /* reused as work vector (q_s is rebuilt at each call) */
  memset(xs, 0, (size_t)n_s * sizeof(double));
  csc_gemv(cond->Hs_inv_t, cond->work_s, 1.0, xs);
  /* x_v = W_vv^-1 q_v - X x_s + dx_v */
  memcpy(cond->work_v, cond->wqv, (size_t)n_v * sizeof(double));
  csc_gemv(cond->X, xs, -1.0, cond->work_v);
  if (dxv)
    for (int i = 0; i < n_v; i++) cond->work_v[i] += dxv[i];
  for (int i = 0; i < n; i++)
    x[i] = (cond->map_s[i] >= 0) ? xs[cond->map_s[i]] : cond->work_v[cond->map_v[i]];
}

GlobalPlasticityCondensation* globalPlasticity_condensation(GlobalPlasticityProblem* problem) {
  if (!problem->condensation) problem->condensation = build_condensation(problem);
  return problem->condensation;
}

CSparseMatrix* globalPlasticity_Wvv_solve_matrix(GlobalPlasticityCondensation* cond,
                                                 const CSparseMatrix* B) {
  return Wvv_solve_matrix(cond, B);
}

CSparseMatrix* globalPlasticity_condensation_XH(GlobalPlasticityCondensation* cond) {
  if (!cond->XH) cond->XH = cs_multiply(cond->X, cond->Hs_inv_t);
  return cond->XH;
}

CSparseMatrix* globalPlasticity_select_rows(const GlobalPlasticityCondensation* cond,
                                            const CSparseMatrix* A, int rows_v) {
  return csc_select(A, rows_v ? cond->map_v : cond->map_s, rows_v ? cond->n_v : cond->n_s,
                    NULL, 0, A->n);
}

NumericsMatrix* globalPlasticity_nm_of_csc(CSparseMatrix* C) { return nm_of_csc(C); }

CSparseMatrix* globalPlasticity_csc_clean(CSparseMatrix* A) { return csc_clean(A); }

CSparseMatrix* globalPlasticity_csc_of(NumericsMatrix* A, NumericsMatrix** tmp) {
  return csc_of(A, tmp);
}

/* the condensed problem in the variables of the solver (see GlobalPlasticityCondensation),
 * built once: what plasticity_2d_driver did at each call */
static PlasticityProblem* solved_problem(GlobalPlasticityCondensation* cond) {
  if (cond->solved.M) return &cond->solved;
  PlasticityProblem* local = &cond->local;
  cond->solved = *local;
  cond->change = plasticity_2d_change_of_variables(local, cond->T, cond->Tinv);
  if (!cond->change) return &cond->solved;
  int nc = local->numberOfCones;
  cond->solved.stress_coordinates = PLASTICITY_STRESS_COORDINATES_CONE;
  if (local->model_type == PLASTICITY_MODEL_VON_MISES &&
      local->model.von_mises->hypothesis == PLASTICITY_VONMISES_PLANE_STRESS) {
    cond->von_mises = *local->model.von_mises;
    cond->von_mises.hypothesis = PLASTICITY_VONMISES_BALL;
    cond->solved.model.von_mises = &cond->von_mises;
  }
  cond->My = plasticity_2d_matrix_change_of_variables(cond->T, local->M);
  cond->solved.M = cond->My;
  cond->qy = (double*)calloc((size_t)(3 * nc > 0 ? 3 * nc : 1), sizeof(double));
  cond->solved.q = cond->qy;
  cond->schur_y =
      local->schur ? plasticity_2d_schur_change_of_variables(local->schur, cond->T, nc) : NULL;
  cond->solved.schur = cond->schur_y;
  return &cond->solved;
}

int globalPlasticity_driver(GlobalPlasticityProblem* problem, double* z, double* y, double* x,
                            SolverOptions* options) {
  GlobalPlasticityCondensation* cond = globalPlasticity_condensation(problem);
  if (!cond) return 1;
  if (problem->H->size1 != cond->n_s || problem->H->size0 != cond->n) {
    numerics_error_log("globalPlasticity_driver",
                       "sizes changed since the condensation: call "
                       "globalPlasticity_reset_condensation");
    return 1;
  }
  if (!plasticity_2d_is_solver(options->solverId)) {
    numerics_error_log("globalPlasticity_driver",
                       "%s is not a plasticity solver (problems with frictional contacts: "
                       "GlobalMixedProblem and globalMixedProblem_driver)",
                       solver_options_id_to_name(options->solverId));
    return 1;
  }

  double t0 = globalPlasticity_clock();
  if (globalPlasticity_condensed_rhs(problem, cond)) {
    numerics_error_log("globalPlasticity_driver", "solve with W_vv failed");
    return 1;
  }
  double t1 = globalPlasticity_clock();
  cond->t_step += t1 - t0;
  /* solved in the variables of the solver: q_y = T^T q_p, y_0 = T^-1 y; then y = T y_y,
     z = T^-T z_y */
  PlasticityProblem* solved = solved_problem(cond);
  int nc = cond->local.numberOfCones;
  if (cond->change) {
    plasticity_2d_block_map(cond->T, 1, nc, cond->qp, cond->qy);
    plasticity_2d_block_map(cond->Tinv, 0, nc, y, y);
  }
  int info = plasticity_2d_driver(solved, y, z, options);
  if (cond->change) {
    plasticity_2d_block_map(cond->T, 0, nc, y, y);
    plasticity_2d_block_map(cond->Tinv, 1, nc, z, z);
  }
  double t2 = globalPlasticity_clock();
  cond->t_solve += t2 - t1;
  globalPlasticity_back_substitution(problem, cond, y, NULL, x);
  cond->t_step += globalPlasticity_clock() - t2;
  return info;
}
