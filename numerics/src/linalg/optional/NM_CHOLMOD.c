// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/* Sparse Cholesky with CHOLMOD (SuiteSparse), simplicial only: the modules used (Core,
 * Cholesky, Partition) are LGPL-2.1+, the supernodal factorization (Supernodal module) is GPL
 * and is not called. Used by GFC3D_IPM_FP for the Schur complement on the velocities
 * K = M + (Qp H)^T (Qp H) (docs/devel/GLOBAL_FRICTION_CONTACT.md#ipm-linear-systems): CHOLMOD
 * chooses the ordering of smallest fill among AMD and METIS, 1.4 to 2 times faster than the
 * CSparse / LDL factorizations with AMD on the 3D LMA block meshes. */

#ifdef SICONOS_HAS_CHOLMOD
#include <cholmod.h>
#include <stdlib.h>
#include <string.h>

#include "CSparseMatrix.h"
#include "NumericsMatrix_internal.h"
#include "numerics_verbose.h"

#ifdef CS_LONG
#define CHM(X) cholmod_l_##X
#define CHM_ITYPE CHOLMOD_LONG
#else
#define CHM(X) cholmod_##X
#define CHM_ITYPE CHOLMOD_INT
#endif

struct NM_CHOLMOD_WS {
  cholmod_common common;
  cholmod_factor* L; /* symbolic analysis and factors */
  CS_INT* pattern;   /* column pointers then row indices of the analyzed K */
  size_t pattern_size;
  int factorized;
  double flops; /* of one numerical factorization (cholmod_common.fl of the analysis) */
  double lnz;   /* nnz(L) (cholmod_common.lnz) */
};

NM_CHOLMOD_WS* NM_CHOLMOD_new(void) {
  NM_CHOLMOD_WS* ws = (NM_CHOLMOD_WS*)calloc(1, sizeof(NM_CHOLMOD_WS));
  if (!ws) return NULL;
  CHM(start)(&ws->common);
  ws->common.supernodal = CHOLMOD_SIMPLICIAL; /* LGPL modules only */
  ws->common.final_ll = 1;                    /* L L^T */
  /* AMD and METIS both tried, the ordering of smallest fill kept: the analysis is kept while
     the pattern does not change, so its cost is paid once (LMA block, 3D, ndof 31329: AMD
     7.2 M entries in L, METIS 5.8 M; CHOLMOD's default tries METIS only when AMD fills a lot)
   */
  ws->common.nmethods = 3; /* given (skipped: no permutation), AMD, METIS */
  ws->common.print = 0;
  return ws;
}

/* a cholmod_sparse view of K (no copy), lower triangle read */
static cholmod_sparse nm_cholmod_view(const CSparseMatrix* K) {
  cholmod_sparse S;
  memset(&S, 0, sizeof S);
  S.nrow = (size_t)K->m;
  S.ncol = (size_t)K->n;
  S.nzmax = (size_t)K->p[K->n];
  S.p = K->p;
  S.i = K->i;
  S.x = K->x;
  S.stype = -1;
  S.itype = CHM_ITYPE;
  S.xtype = CHOLMOD_REAL;
  S.dtype = CHOLMOD_DOUBLE;
  S.sorted = 0;
  S.packed = 1;
  return S;
}

int NM_CHOLMOD_factorize(NM_CHOLMOD_WS* ws, const CSparseMatrix* K) {
  if (!ws || !K || K->m != K->n || K->nz != -1) return 1;
  ws->factorized = 0;
  cholmod_sparse S = nm_cholmod_view(K);
  const size_t ncol = (size_t)K->n;
  const size_t nnz = (size_t)K->p[ncol];
  const size_t size = ncol + 1 + nnz;
  const int same = ws->L && ws->pattern && ws->pattern_size == size &&
                   !memcmp(ws->pattern, K->p, (ncol + 1) * sizeof(CS_INT)) &&
                   !memcmp(ws->pattern + ncol + 1, K->i, nnz * sizeof(CS_INT));
  if (!same) {
    if (ws->L) CHM(free_factor)(&ws->L, &ws->common);
    ws->L = CHM(analyze)(&S, &ws->common);
    if (!ws->L) return 1;
    ws->flops = ws->common.fl;
    ws->lnz = ws->common.lnz;
    if (ws->pattern_size != size) {
      free(ws->pattern);
      ws->pattern = (CS_INT*)malloc(size * sizeof(CS_INT));
      ws->pattern_size = ws->pattern ? size : 0;
    }
    if (ws->pattern) {
      memcpy(ws->pattern, K->p, (ncol + 1) * sizeof(CS_INT));
      memcpy(ws->pattern + ncol + 1, K->i, nnz * sizeof(CS_INT));
    }
    numerics_printf_verbose(
        2, "NM_CHOLMOD_factorize: analysis, ordering %d",
        ws->common.selected >= 0 ? ws->common.method[ws->common.selected].ordering : -1);
  }
  if (!CHM(factorize)(&S, ws->L, &ws->common) || ws->common.status != CHOLMOD_OK) {
    numerics_printf_verbose(1, "NM_CHOLMOD_factorize: status %d (not positive definite: %d)",
                            ws->common.status, ws->common.status == CHOLMOD_NOT_POSDEF);
    return 1;
  }
  ws->factorized = 1;
  return 0;
}

int NM_CHOLMOD_solve(NM_CHOLMOD_WS* ws, double* b) {
  if (!ws || !ws->factorized) return 1;
  const size_t n = ws->L->n;
  cholmod_dense B;
  memset(&B, 0, sizeof B);
  B.nrow = n;
  B.ncol = 1;
  B.nzmax = n;
  B.d = n;
  B.x = b;
  B.xtype = CHOLMOD_REAL;
  B.dtype = CHOLMOD_DOUBLE;
  cholmod_dense* X = CHM(solve)(CHOLMOD_A, ws->L, &B, &ws->common);
  if (!X) return 1;
  memcpy(b, X->x, n * sizeof(double));
  CHM(free_dense)(&X, &ws->common);
  return 0;
}

int NM_CHOLMOD_cost(const NM_CHOLMOD_WS* ws, double* flops, double* lnz) {
  if (!ws || !ws->L || !(ws->flops > 0.0) || !(ws->lnz > 0.0)) return 1;
  *flops = ws->flops;
  *lnz = ws->lnz;
  return 0;
}

void NM_CHOLMOD_free(NM_CHOLMOD_WS* ws) {
  if (!ws) return;
  if (ws->L) CHM(free_factor)(&ws->L, &ws->common);
  CHM(finish)(&ws->common);
  free(ws->pattern);
  free(ws);
}
#endif
