// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "gfc3d_ipm_kkt.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "CSparseMatrix.h"
#include "JordanAlgebra.h"
#include "NumericsMatrix.h"
#include "NumericsSparseMatrix.h"
#include "NumericsVector.h"

/* Spectral data of the scaling point of one contact, as computed by Qx50y (JordanAlgebra.c)
   for one cone of dimension 3: Qx50y(a, z) = Q_{a^{-1/2}} z. They are computed once per
   contact and iteration (Qx50y recomputes them for each 3x1 block of H). */
typedef struct {
  float_type xb[2];
  float_type l1, l2, dx;
} kkt_cone;

struct gfc3d_ipm_kkt {
  int m, nd, n;
  NumericsMatrix* QpH; /* B = Qp H, nd x m, CSC */
  NumericsMatrix* JR;  /* [-M, B^T; B, I], CSC */
  CS_INT* lower;       /* lower[j]: first entry of B(:, j) in the column j of JR, size m */
  CS_INT* upper;       /* upper[p]: entry of JR that holds the entry p of B (block B^T) */
  double* z;           /* a column of H, dense (size nd), zero between two uses */
  kkt_cone* cone;      /* size n */
  int factorized;      /* JR has been factorized once (its symbolic analysis is kept) */
};

/* spectral data of x (dimension 3), same operations as Qx50y */
static inline void kkt_cone_set(const double* x, kkt_cone* c) {
  c->xb[0] = c->xb[1] = 1 / ft_sqrt(2);
  const float_type nxb = dnrm2l(2, x + 1);
  if (nxb > 0) {
    c->xb[0] = x[1] / nxb;
    c->xb[1] = x[2] / nxb;
  }
  c->l1 = x[0] + nxb;
  c->l2 = x[0] - nxb;
  c->dx = 1 / ft_sqrt(c->l1 * c->l2);
}

/* out = Qx50y(x, y) for one cone of dimension 3, x given by its spectral data */
static inline void kkt_cone_apply(const kkt_cone* c, const double* y, double* out) {
  float_type c1y = y[0];
  c1y += c->xb[0] * y[1];
  c1y += c->xb[1] * y[2];
  const float_type c2y = 2 * y[0] - c1y;
  const float_type fx1 = (c1y / c->l1 + c->dx * c2y) / 2;
  const float_type fx2 = (c->dx * c1y + c2y / c->l2) / 2;
  out[0] = (double)(fx1 + fx2) - (double)c->dx * y[0];
  out[1] = (double)(fx1 * c->xb[0] - fx2 * c->xb[0]) + (double)c->dx * y[1];
  out[2] = (double)(fx1 * c->xb[1] - fx2 * c->xb[1]) + (double)c->dx * y[2];
}

/* NumericsMatrix (NM_SPARSE, origin CSC) that owns the compressed-column matrix C */
static NumericsMatrix* kkt_wrap_csc(CSparseMatrix* C) {
  NumericsMatrix* A = NM_create(NM_SPARSE, (int)C->m, (int)C->n);
  if (!A) return NULL;
  numericsSparseMatrix(A)->csc = C;
  numericsSparseMatrix(A)->origin = NSM_CSC;
  return A;
}

gfc3d_ipm_kkt* gfc3d_ipm_kkt_free(gfc3d_ipm_kkt* kkt) {
  if (!kkt) return NULL;
  if (kkt->QpH) NM_free(kkt->QpH);
  if (kkt->JR) NM_free(kkt->JR);
  free(kkt->lower);
  free(kkt->upper);
  free(kkt->z);
  free(kkt->cone);
  free(kkt);
  return NULL;
}

gfc3d_ipm_kkt* gfc3d_ipm_kkt_new(NumericsMatrix* minus_M, NumericsMatrix* H, int n) {
  if (!minus_M || !H || H->storageType != NM_SPARSE) return NULL;
  const int m = minus_M->size0;
  const int nd = H->size0;
  if (H->size1 != m || nd != 3 * n) return NULL;
  /* -M in dense or sparse block storage: sparse copy without the zero entries (NM_insert
     put every entry of such a matrix in JR, the zeros included: m^2 entries) */
  NumericsMatrix* M_sparse = NULL;
  if (minus_M->storageType != NM_SPARSE) {
    M_sparse = NM_copy_to_sparse(minus_M, DBL_MIN);
    if (!M_sparse) return NULL;
    minus_M = M_sparse;
  }
  CSparseMatrix* Mc = NM_csc(minus_M);
  CSparseMatrix* Hc = NM_csc(H);
  if (!Mc || !Hc) {
    if (M_sparse) NM_free(M_sparse);
    return NULL;
  }
  const CS_INT* Hp = Hc->p;
  const CS_INT* Hi = Hc->i;

  gfc3d_ipm_kkt* kkt = (gfc3d_ipm_kkt*)calloc(1, sizeof(gfc3d_ipm_kkt));
  if (!kkt) {
    if (M_sparse) NM_free(M_sparse);
    return NULL;
  }
  kkt->m = m;
  kkt->nd = nd;
  kkt->n = n;

  /* pattern of B = Qp H, as qnt_ph (gfc3d_ipm_fp.c): in the column k, one block of three
     rows for each run of entries of H in the same contact */
  CS_INT nblocks = 0;
  for (int k = 0; k < m; k++) {
    CS_INT last = -1;
    for (CS_INT p = Hp[k]; p < Hp[k + 1]; p++) {
      const CS_INT contact = Hi[p] / 3;
      if (contact != last) nblocks++;
      last = contact;
    }
  }
  CSparseMatrix* B = cs_spalloc(nd, m, 3 * nblocks > 0 ? 3 * nblocks : 1, 1, 0);
  /* row counts of B, then the first entry of each column of the block B^T in JR */
  CS_INT* row = (CS_INT*)calloc((size_t)nd + 1, sizeof(CS_INT));
  kkt->lower = (CS_INT*)malloc(((size_t)m + 1) * sizeof(CS_INT));
  kkt->upper = (CS_INT*)malloc(((size_t)(3 * nblocks) + 1) * sizeof(CS_INT));
  kkt->z = NV_calloc(nd);
  kkt->cone = (kkt_cone*)malloc(((size_t)n + 1) * sizeof(kkt_cone));
  const CS_INT nnzM = Mc->p[m];
  CSparseMatrix* J = cs_spalloc(m + nd, m + nd, nnzM + 6 * nblocks + nd, 1, 0);
  if (!B || !row || !kkt->lower || !kkt->upper || !kkt->z || !kkt->cone || !J) {
    if (B) cs_spfree(B);
    if (J) cs_spfree(J);
    free(row);
    if (M_sparse) NM_free(M_sparse);
    return gfc3d_ipm_kkt_free(kkt);
  }
  CS_INT nz = 0;
  for (int k = 0; k < m; k++) {
    B->p[k] = nz;
    CS_INT last = -1;
    for (CS_INT p = Hp[k]; p < Hp[k + 1]; p++) {
      const CS_INT contact = Hi[p] / 3;
      if (contact != last) {
        for (int c = 0; c < 3; c++) {
          B->i[nz++] = 3 * contact + c;
          row[3 * contact + c]++;
        }
      }
      last = contact;
    }
  }
  B->p[m] = nz;
  for (CS_INT p = 0; p < nz; p++) B->x[p] = 0.0;

  /* JR, with the order of the entries of the matrix assembled by
     NM_insert(-M), NM_insert(B), NM_insert(B^T), NM_insert(I) and compressed by cs_compress:
     column j < m: -M(:, j) then B(:, j); column m + i: B(i, :) by increasing column, then
     the diagonal */
  CS_INT q = 0;
  for (int j = 0; j < m; j++) {
    J->p[j] = q;
    for (CS_INT p = Mc->p[j]; p < Mc->p[j + 1]; p++) {
      J->i[q] = Mc->i[p];
      J->x[q++] = Mc->x[p];
    }
    kkt->lower[j] = q;
    for (CS_INT p = B->p[j]; p < B->p[j + 1]; p++) {
      J->i[q] = m + B->i[p];
      J->x[q++] = 0.0;
    }
  }
  for (int i = 0; i < nd; i++) {
    J->p[m + i] = q;
    const CS_INT count = row[i];
    row[i] = q; /* next free entry of the column m + i */
    q += count;
    J->i[q] = m + i;
    J->x[q++] = 1.0;
  }
  J->p[m + nd] = q;
  for (int j = 0; j < m; j++) {
    for (CS_INT p = B->p[j]; p < B->p[j + 1]; p++) {
      const CS_INT dest = row[B->i[p]]++;
      J->i[dest] = j;
      J->x[dest] = 0.0;
      kkt->upper[p] = dest;
    }
  }
  free(row);
  if (M_sparse) NM_free(M_sparse);

  kkt->QpH = kkt_wrap_csc(B);
  kkt->JR = kkt_wrap_csc(J);
  if (!kkt->QpH || !kkt->JR) {
    if (!kkt->QpH) cs_spfree(B);
    if (!kkt->JR) cs_spfree(J);
    return gfc3d_ipm_kkt_free(kkt);
  }
  return kkt;
}

void gfc3d_ipm_kkt_update(gfc3d_ipm_kkt* kkt, NumericsMatrix* H, const double* p2) {
  const int m = kkt->m;
  CSparseMatrix* Hc = NM_csc(H);
  CSparseMatrix* B = NM_csc(kkt->QpH);
  CSparseMatrix* J = NM_csc(kkt->JR);
  const CS_INT* Hp = Hc->p;
  const CS_INT* Hi = Hc->i;
  const double* Hx = Hc->x;
  double* z = kkt->z;

  for (int i = 0; i < kkt->n; i++) kkt_cone_set(p2 + 3 * i, &kkt->cone[i]);

  for (int k = 0; k < m; k++) {
    for (CS_INT p = Hp[k]; p < Hp[k + 1]; p++) z[Hi[p]] = Hx[p];
    for (CS_INT p = B->p[k]; p < B->p[k + 1]; p += 3) {
      const CS_INT r = B->i[p];
      kkt_cone_apply(&kkt->cone[r / 3], z + r, B->x + p);
      z[r] = 0.0;
      z[r + 1] = 0.0;
      z[r + 2] = 0.0;
    }
    /* block B of JR */
    memcpy(J->x + kkt->lower[k], B->x + B->p[k],
           (size_t)(B->p[k + 1] - B->p[k]) * sizeof(double));
  }
  /* block B^T of JR */
  const CS_INT nz = B->p[m];
  const CS_INT* upper = kkt->upper;
  for (CS_INT p = 0; p < nz; p++) J->x[upper[p]] = B->x[p];
  /* the compressed columns hold the new values: their version is now the latest, so that the
     storages derived from them are built again (the half triplet given to the LDL^T of MUMPS
     kept the values of the first iteration otherwise) */
  NSM_inc_version(numericsSparseMatrix(kkt->QpH), NSM_CSC);
  NSM_inc_version(numericsSparseMatrix(kkt->JR), NSM_CSC);
}

int gfc3d_ipm_kkt_factorize(gfc3d_ipm_kkt* kkt) {
  int info;
  if (kkt->factorized) {
    info = NM_LDLT_refactorize(kkt->JR);
  } else {
    NM_set_LDLT_factorized(kkt->JR, false);
    info = NM_LDLT_factorize(kkt->JR);
  }
  kkt->factorized = !info;
  return info;
}

NumericsMatrix* gfc3d_ipm_kkt_QpH(gfc3d_ipm_kkt* kkt) { return kkt->QpH; }

NumericsMatrix* gfc3d_ipm_kkt_JR(gfc3d_ipm_kkt* kkt) { return kkt->JR; }

int gfc3d_ipm_kkt_isnan(gfc3d_ipm_kkt* kkt) {
  CSparseMatrix* J = NM_csc(kkt->JR);
  return NV_isnan(J->x, (int)J->p[J->n]);
}
