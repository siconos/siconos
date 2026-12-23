// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/* Newton matrix condensed on the velocities in a fixed pattern (see
 * plasticity_nsn_velocity_matrix.h). */

#include "plasticity_nsn_velocity_matrix.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "CSparseMatrix.h"         // for CSparseMatrix, cs_*, CSparseMatrix_factors
#include "NumericsMatrix.h"        // for NM_csc, NM_LU_refactorize, NM_LU_solve
#include "NumericsSparseMatrix.h"  // for NSM_linearSolverParams, NSM_CSPARSE
#include "NumericsVector.h"        // for NV_alloc, NV_memcpy...

struct PlasticityVelocityMatrix {
  const NumericsMatrix *A, *B1, *B2; /* the structure it was built for */
  int ne, n_v, size;
  int *row, *dim, *kpos; /* elements; kpos: position of the kept unknowns, -1 eliminated */
  NumericsMatrix* K;     /* pattern, values and factorization */
  CS_INT nnz_A;
  CS_INT* pos_A; /* position in the values of K of each entry of A (csc order) */
  int *ni, *nj;  /* |I_e|, |J_e| */
  /* offsets: B_1e (|I_e| x 3), B_2e (3 x |J_e|), row and column lists of the block of e
     (|I_e| + kept, |J_e| + kept), positions of the block (column-major) */
  size_t *off_b1, *off_b2, *off_r, *off_c, *off_p;
  double *B1e, *B2e;
  CS_INT* pos;
  double* T; /* work: B_1e Z_e */
  double pivot_tol;
  CSparseMatrix_factors* lu; /* CSparse LU with the pivot threshold */
  double* work;
  double *rs, *cs; /* row and column scaling of the bordered system (NULL: none) */
};

/* sweeps of the equilibration of the bordered system */
#define VELOCITY_MATRIX_EQUILIBRATION_SWEEPS 5

static int block_rows(const PlasticityVelocityMatrix* m, int e) {
  return m->ni[e] + (m->kpos[e] >= 0 ? m->dim[e] : 0);
}

static int block_cols(const PlasticityVelocityMatrix* m, int e) {
  return m->nj[e] + (m->kpos[e] >= 0 ? m->dim[e] : 0);
}

static void velocity_matrix_free(void* p) {
  PlasticityVelocityMatrix* m = (PlasticityVelocityMatrix*)p;
  if (!m) return;
  NM_free(m->K);
  if (m->lu) CSparseMatrix_free_lu_factors(m->lu);
  free(m->row);
  free(m->dim);
  free(m->kpos);
  free(m->pos_A);
  free(m->ni);
  free(m->nj);
  free(m->off_b1);
  free(m->off_b2);
  free(m->off_r);
  free(m->off_c);
  free(m->off_p);
  free(m->B1e);
  free(m->B2e);
  free(m->pos);
  free(m->T);
  free(m->work);
  free(m->rs);
  free(m->cs);
  free(m);
}

static PlasticityVelocityMatrix* velocity_matrix_new(const PlasticitySchurStructure* s, int ne,
                                                     const int* row, const int* dim,
                                                     const int* kept, double pivot_tol) {
  int n_v = s->n_v;
  CSparseMatrix* A = NM_csc(s->A);
  CSparseMatrix* B1 = NM_csc(s->B1);
  CSparseMatrix* B2t = NM_csc(s->B2) ? cs_transpose(NM_csc(s->B2), 1) : NULL;
  if (!A || !B1 || !B2t) {
    if (B2t) cs_spfree(B2t);
    return NULL;
  }
  PlasticityVelocityMatrix* m =
      (PlasticityVelocityMatrix*)calloc(1, sizeof(PlasticityVelocityMatrix));
  size_t ne1 = (size_t)ne + 1;
  m->A = s->A;
  m->B1 = s->B1;
  m->B2 = s->B2;
  m->ne = ne;
  m->n_v = n_v;
  m->pivot_tol = pivot_tol;
  m->row = (int*)malloc(ne1 * sizeof(int));
  m->dim = (int*)malloc(ne1 * sizeof(int));
  m->kpos = (int*)malloc(ne1 * sizeof(int));
  int size = n_v;
  for (int e = 0; e < ne; e++) {
    m->row[e] = row[e];
    m->dim[e] = dim[e];
    m->kpos[e] = (kept && kept[e]) ? size : -1;
    if (kept && kept[e]) size += dim[e];
  }
  m->size = size;
  m->ni = (int*)calloc(ne1, sizeof(int));
  m->nj = (int*)calloc(ne1, sizeof(int));
  m->off_b1 = (size_t*)calloc(ne1, sizeof(size_t));
  m->off_b2 = (size_t*)calloc(ne1, sizeof(size_t));
  m->off_r = (size_t*)calloc(ne1, sizeof(size_t));
  m->off_c = (size_t*)calloc(ne1, sizeof(size_t));
  m->off_p = (size_t*)calloc(ne1, sizeof(size_t));
  size_t nv1 = (size_t)(n_v > 0 ? n_v : 1);
  int* mark_i = (int*)malloc(nv1 * sizeof(int));
  int* mark_j = (int*)malloc(nv1 * sizeof(int));
  int* loc = (int*)malloc(nv1 * sizeof(int));
  for (int i = 0; i < n_v; i++) mark_i[i] = mark_j[i] = loc[i] = -1;
  /* |I_e| (rows of the columns of B_1 of e) and |J_e| (columns of the rows of B_2 of e) */
  for (int e = 0; e < ne; e++)
    for (int c = row[e]; c < row[e] + dim[e]; c++) {
      for (CS_INT p = B1->p[c]; p < B1->p[c + 1]; p++)
        if (mark_i[B1->i[p]] != e) {
          mark_i[B1->i[p]] = e;
          m->ni[e]++;
        }
      for (CS_INT p = B2t->p[c]; p < B2t->p[c + 1]; p++)
        if (mark_j[B2t->i[p]] != e) {
          mark_j[B2t->i[p]] = e;
          m->nj[e]++;
        }
    }
  size_t max_i = 1;
  for (int e = 0; e < ne; e++) {
    size_t r = (size_t)block_rows(m, e), c = (size_t)block_cols(m, e);
    m->off_b1[e + 1] = m->off_b1[e] + (size_t)m->ni[e];
    m->off_b2[e + 1] = m->off_b2[e] + (size_t)m->nj[e];
    m->off_r[e + 1] = m->off_r[e] + r;
    m->off_c[e + 1] = m->off_c[e] + c;
    m->off_p[e + 1] = m->off_p[e] + r * c;
    if ((size_t)m->ni[e] > max_i) max_i = (size_t)m->ni[e];
  }
  int* rows = (int*)malloc((m->off_r[ne] + 1) * sizeof(int));
  int* cols = (int*)malloc((m->off_c[ne] + 1) * sizeof(int));
  m->B1e = NV_calloc(3 * m->off_b1[ne] + 1);
  m->B2e = NV_calloc(3 * m->off_b2[ne] + 1);
  m->T = NV_alloc(3 * max_i);
  m->work = NV_alloc(size > 0 ? size : 1);
  if (size > n_v) {
    m->rs = NV_alloc(size);
    m->cs = NV_alloc(size);
  }
  /* row list of the block: I_e (with B_1e), then the kept rows; column list: J_e (with
     B_2e), then the kept columns */
  for (int e = 0; e < ne; e++) {
    int k = 0, ni = m->ni[e];
    int* re = rows + m->off_r[e];
    double* b1 = m->B1e + 3 * m->off_b1[e];
    for (int a = 0; a < dim[e]; a++)
      for (CS_INT p = B1->p[row[e] + a]; p < B1->p[row[e] + a + 1]; p++) {
        CS_INT i = B1->i[p];
        if (loc[i] < 0) {
          loc[i] = k;
          re[k++] = (int)i;
        }
        b1[loc[i] + ni * a] += B1->x[p];
      }
    for (int kk = 0; kk < ni; kk++) loc[re[kk]] = -1;
    k = 0;
    int* ce = cols + m->off_c[e];
    double* b2 = m->B2e + 3 * m->off_b2[e];
    for (int b = 0; b < dim[e]; b++)
      for (CS_INT p = B2t->p[row[e] + b]; p < B2t->p[row[e] + b + 1]; p++) {
        CS_INT j = B2t->i[p];
        if (loc[j] < 0) {
          loc[j] = k;
          ce[k++] = (int)j;
        }
        b2[b + 3 * loc[j]] += B2t->x[p];
      }
    for (int kk = 0; kk < m->nj[e]; kk++) loc[ce[kk]] = -1;
    if (m->kpos[e] >= 0)
      for (int i = 0; i < dim[e]; i++) {
        re[ni + i] = m->kpos[e] + i;
        ce[m->nj[e] + i] = m->kpos[e] + i;
      }
  }
  cs_spfree(B2t);
  /* pattern: A and the blocks (duplicates summed, rows sorted) */
  CS_INT nnz_A = A->p[A->n];
  CSparseMatrix* Tr = cs_spalloc(size, size, nnz_A + (CS_INT)m->off_p[ne] + 1, 1, 1);
  for (CS_INT j = 0; j < A->n; j++)
    for (CS_INT p = A->p[j]; p < A->p[j + 1]; p++) cs_entry(Tr, A->i[p], j, 0.0);
  for (int e = 0; e < ne; e++)
    for (int kk = 0; kk < block_cols(m, e); kk++)
      for (int ii = 0; ii < block_rows(m, e); ii++)
        cs_entry(Tr, rows[m->off_r[e] + (size_t)ii], cols[m->off_c[e] + (size_t)kk], 0.0);
  CSparseMatrix* C = cs_compress(Tr);
  cs_spfree(Tr);
  cs_dupl(C);
  CSparseMatrix* Ct = cs_transpose(C, 1);
  cs_spfree(C);
  C = cs_transpose(Ct, 1);
  cs_spfree(Ct);
  /* positions: column by column, row -> position in the column of K */
  CS_INT* colstart = (CS_INT*)calloc((size_t)size + 1, sizeof(CS_INT));
  for (int e = 0; e < ne; e++)
    for (int kk = 0; kk < block_cols(m, e); kk++)
      colstart[cols[m->off_c[e] + (size_t)kk] + 1]++;
  for (int j = 0; j < size; j++) colstart[j + 1] += colstart[j];
  CS_INT* fill = (CS_INT*)malloc(((size_t)size + 1) * sizeof(CS_INT));
  memcpy(fill, colstart, ((size_t)size + 1) * sizeof(CS_INT));
  int* bucket_e = (int*)malloc((m->off_c[ne] + 1) * sizeof(int));
  int* bucket_k = (int*)malloc((m->off_c[ne] + 1) * sizeof(int));
  for (int e = 0; e < ne; e++)
    for (int kk = 0; kk < block_cols(m, e); kk++) {
      CS_INT q = fill[cols[m->off_c[e] + (size_t)kk]]++;
      bucket_e[q] = e;
      bucket_k[q] = kk;
    }
  m->nnz_A = nnz_A;
  m->pos_A = (CS_INT*)malloc(((size_t)nnz_A + 1) * sizeof(CS_INT));
  m->pos = (CS_INT*)malloc((m->off_p[ne] + 1) * sizeof(CS_INT));
  CS_INT* where = (CS_INT*)malloc((size_t)(size > 0 ? size : 1) * sizeof(CS_INT));
  for (CS_INT j = 0; j < size; j++) {
    for (CS_INT p = C->p[j]; p < C->p[j + 1]; p++) where[C->i[p]] = p;
    if (j < A->n)
      for (CS_INT p = A->p[j]; p < A->p[j + 1]; p++) m->pos_A[p] = where[A->i[p]];
    for (CS_INT q = colstart[j]; q < colstart[j + 1]; q++) {
      int e = bucket_e[q], kk = bucket_k[q], nr = block_rows(m, e);
      for (int ii = 0; ii < nr; ii++)
        m->pos[m->off_p[e] + (size_t)ii + (size_t)nr * (size_t)kk] =
            where[rows[m->off_r[e] + (size_t)ii]];
    }
  }
  m->K = NM_create(NM_SPARSE, size, size);
  NumericsSparseMatrix* sp = numericsSparseMatrix(m->K);
  sp->csc = C;
  sp->origin = NSM_CSC;
  free(where);
  free(bucket_e);
  free(bucket_k);
  free(fill);
  free(colstart);
  free(rows);
  free(cols);
  free(mark_i);
  free(mark_j);
  free(loc);
  return m;
}

static int same_elements(const PlasticityVelocityMatrix* m, int ne, const int* row,
                         const int* dim, const int* kept) {
  if (m->ne != ne) return 0;
  for (int e = 0; e < ne; e++)
    if (m->row[e] != row[e] || m->dim[e] != dim[e] ||
        (m->kpos[e] >= 0) != (kept != NULL && kept[e] != 0))
      return 0;
  return 1;
}

PlasticityVelocityMatrix* plasticity_velocity_matrix(PlasticitySchurStructure* s, int ne,
                                                     const int* row, const int* dim,
                                                     const int* kept, double pivot_tol) {
  PlasticityVelocityMatrix* m = (PlasticityVelocityMatrix*)s->workspace;
  if (m &&
      (s->workspace_free != &velocity_matrix_free || m->A != s->A || m->B1 != s->B1 ||
       m->B2 != s->B2 || m->pivot_tol != pivot_tol || !same_elements(m, ne, row, dim, kept))) {
    plasticitySchurStructure_clear_workspace(s);
    m = NULL;
  }
  if (!m) {
    m = velocity_matrix_new(s, ne, row, dim, kept, pivot_tol);
    if (m) {
      s->workspace = m;
      s->workspace_free = &velocity_matrix_free;
    }
  }
  return m;
}

int plasticity_velocity_matrix_size(const PlasticityVelocityMatrix* m) { return m->size; }

int plasticity_velocity_matrix_kept_position(const PlasticityVelocityMatrix* m, int e) {
  return m->kpos[e];
}

/* power of two closest to 1/sqrt(a) (exact scaling: no round-off) */
static double inv_sqrt_pow2(double a) {
  if (!(a > 0.0) || !isfinite(a)) return 1.0;
  int e;
  frexp(a, &e); /* a = f 2^e, f in [0.5, 1) */
  return ldexp(1.0, -(e - 1) / 2);
}

/* row and column equilibration of the bordered system (Ruiz, max norms, powers of two),
 * applied to the values of K: K <- diag(rs) K diag(cs). The kept rows and columns (frictional
 * contacts) and the rows of very heavy bodies (a mass of 1e16 imposing the velocity of a
 * rigid footing) span 30 orders of magnitude: the ratio of the extreme pivots of U, the
 * condition estimate of KLU (rcond), was then below DBL_EPSILON with any pivots, and every
 * refactorization was rejected and followed by two factorizations (NM_KLU.c). */
static void equilibrate(PlasticityVelocityMatrix* m, CSparseMatrix* K) {
  int n = m->size;
  double* rmax = m->work;
  for (int i = 0; i < n; i++) m->rs[i] = m->cs[i] = 1.0;
  for (int sweep = 0; sweep < VELOCITY_MATRIX_EQUILIBRATION_SWEEPS; sweep++) {
    for (int i = 0; i < n; i++) rmax[i] = 0.0;
    for (CS_INT j = 0; j < n; j++) {
      double cmax = 0.0;
      for (CS_INT p = K->p[j]; p < K->p[j + 1]; p++) {
        double a = fabs(K->x[p]);
        if (a > cmax) cmax = a;
        if (a > rmax[K->i[p]]) rmax[K->i[p]] = a;
      }
      double c = inv_sqrt_pow2(cmax);
      if (c != 1.0) {
        m->cs[j] *= c;
        for (CS_INT p = K->p[j]; p < K->p[j + 1]; p++) K->x[p] *= c;
      }
    }
    int changed = 0;
    for (int i = 0; i < n; i++) {
      rmax[i] = inv_sqrt_pow2(rmax[i]);
      if (rmax[i] != 1.0) changed = 1;
      m->rs[i] *= rmax[i];
    }
    if (!changed) break;
    for (CS_INT j = 0; j < n; j++)
      for (CS_INT p = K->p[j]; p < K->p[j + 1]; p++) K->x[p] *= rmax[K->i[p]];
  }
}

void plasticity_velocity_matrix_fill(PlasticityVelocityMatrix* m, const double* Z,
                                     const double* J, const double* D) {
  CSparseMatrix* K = NM_csc(m->K);
  CSparseMatrix* A = NM_csc((NumericsMatrix*)m->A);
  double* x = K->x;
  NV_memzero(x, K->p[K->n]);
  for (CS_INT p = 0; p < m->nnz_A; p++) x[m->pos_A[p]] += A->x[p];
  for (int e = 0; e < m->ne; e++) {
    int ni = m->ni[e], nj = m->nj[e], d = m->dim[e], nr = block_rows(m, e);
    const double* b1 = m->B1e + 3 * m->off_b1[e];
    const double* b2 = m->B2e + 3 * m->off_b2[e];
    const CS_INT* pos = m->pos + m->off_p[e];
    if (m->kpos[e] < 0) {
      /* - B_1e Z_e B_2e */
      const double* Ze = &Z[9 * e];
      for (int a = 0; a < d; a++)
        for (int ii = 0; ii < ni; ii++) {
          double sum = 0.0;
          for (int k = 0; k < d; k++) sum += b1[ii + ni * k] * Ze[k + 3 * a];
          m->T[ii + ni * a] = sum;
        }
      for (int kk = 0; kk < nj; kk++)
        for (int ii = 0; ii < ni; ii++) {
          double sum = 0.0;
          for (int a = 0; a < d; a++) sum += m->T[ii + ni * a] * b2[a + 3 * kk];
          x[pos[ii + nr * kk]] -= sum;
        }
      continue;
    }
    /* kept: [0, B_1e; J_e B_2e, D_e] */
    const double* Je = &J[9 * e];
    const double* De = &D[9 * e];
    for (int a = 0; a < d; a++)
      for (int ii = 0; ii < ni; ii++) x[pos[ii + nr * (nj + a)]] += b1[ii + ni * a];
    for (int kk = 0; kk < nj; kk++)
      for (int i = 0; i < d; i++) {
        double sum = 0.0;
        for (int k = 0; k < d; k++) sum += Je[i + 3 * k] * b2[k + 3 * kk];
        x[pos[ni + i + nr * kk]] += sum;
      }
    for (int j = 0; j < d; j++)
      for (int i = 0; i < d; i++) x[pos[ni + i + nr * (nj + j)]] += De[i + 3 * j];
  }
  if (m->rs) equilibrate(m, K);
  /* new values in the compressed columns: their version is now the latest, so that the
     storages derived from them are built again (the triplet given to MUMPS kept the values of
     the first fill otherwise) */
  NSM_inc_version(numericsSparseMatrix(m->K), NSM_CSC);
  NM_set_LU_factorized(m->K, false); /* new values */
}

int plasticity_velocity_matrix_solve(PlasticityVelocityMatrix* m, double* b) {
  int n = m->size, info;
  if (n == 0) return 0;
  if (m->rs) /* scaled system: (diag(rs) K diag(cs)) y = diag(rs) b, x = diag(cs) y */
    for (int i = 0; i < n; i++) b[i] *= m->rs[i];
  if (m->pivot_tol > DBL_EPSILON && NSM_linearSolverParams(m->K)->solver == NSM_CSPARSE) {
    /* CSparse with a pivot threshold: the ordering (symbolic analysis) is kept, the numeric
       factorization with its partial pivoting redone */
    CSparseMatrix* K = NM_csc(m->K);
    if (m->lu && m->lu->S) {
      cs_nfree(m->lu->N);
      m->lu->N = cs_lu(K, m->lu->S, m->pivot_tol);
      info = m->lu->N == NULL;
    } else {
      if (m->lu) CSparseMatrix_free_lu_factors(m->lu);
      m->lu = (CSparseMatrix_factors*)calloc(1, sizeof(CSparseMatrix_factors));
      info = !CSparseMatrix_lu_factorization(1, K, m->pivot_tol, m->lu);
    }
    if (!info) info = !CSparseMatrix_solve(m->lu, m->work, b);
  } else {
    info = NM_LU_refactorize(m->K);
    if (!info) info = NM_LU_solve(m->K, b, 1);
  }
  if (m->rs && !info)
    for (int i = 0; i < n; i++) b[i] *= m->cs[i];
  for (int i = 0; i < n && !info; i++)
    if (!isfinite(b[i])) info = 1;
  return info;
}
