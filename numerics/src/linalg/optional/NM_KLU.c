// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/* Sparse LU with KLU (SuiteSparse, LGPL-2.1+), NSM_linearSolverParams(A)->solver =
 * NSM_KLU: the default sparse LU of numerics when KLU is found (NM_LU_factorize,
 * NM_LU_solve, NM_LU_solve_matrix_rhs, NM_gesv_expert); the Cholesky / posv / LDLT
 * functions use CSparse for it. 2 to 2.5 times faster than CSparse cs_lu on the FEM
 * plasticity Jacobians (docs/devel/PLASTICITY.md). */

#ifdef SICONOS_HAS_KLU
#include <stdlib.h>

#include "CSparseMatrix.h"
#include "NumericsMatrix.h"
#include "NumericsMatrix_internal.h"
#include "NumericsSparseMatrix.h"
#include "numerics_verbose.h"

#ifdef CS_LONG
#define KLU_FN(X) klu_l_##X
typedef SuiteSparse_long klu_int;
#else
#define KLU_FN(X) klu_##X
typedef int klu_int;
#endif

NM_KLU_WS* NM_KLU_factorize(NumericsMatrix* A) {
  NSM_linear_solver_params* params = NSM_linearSolverParams(A);
  if (params->linear_solver_data && params->solver_free_hook) {
    params->solver_free_hook(params); /* stale factors (of any solver) */
    params->linear_solver_data = NULL;
  }

  CSparseMatrix* C = NM_csc(A);
  if (!C || C->m != C->n) return NULL;

  NM_KLU_WS* ws = (NM_KLU_WS*)calloc(1, sizeof(NM_KLU_WS));
  KLU_FN(defaults)(&ws->common);
  ws->symbolic = KLU_FN(analyze)((klu_int)C->n, (klu_int*)C->p, (klu_int*)C->i, &ws->common);
  if (ws->symbolic)
    ws->numeric =
        KLU_FN(factor)((klu_int*)C->p, (klu_int*)C->i, C->x, ws->symbolic, &ws->common);
  if (!ws->symbolic || !ws->numeric) {
    numerics_printf_verbose(2, "NM_KLU_factorize: KLU failed, status %d",
                            (int)ws->common.status);
    if (ws->numeric) KLU_FN(free_numeric)(&ws->numeric, &ws->common);
    if (ws->symbolic) KLU_FN(free_symbolic)(&ws->symbolic, &ws->common);
    free(ws);
    return NULL;
  }
  params->linear_solver_data = ws;
  params->solver_free_hook = &NM_KLU_free;
  return ws;
}

int NM_KLU_solve(NumericsMatrix* A, double* b, size_t nrhs) {
  NM_KLU_WS* ws = (NM_KLU_WS*)NSM_linear_solver_data(NSM_linearSolverParams(A));
  if (!ws || !ws->numeric) return 1;
  int ok = (int)KLU_FN(solve)(ws->symbolic, ws->numeric, (klu_int)A->size0, (klu_int)nrhs, b,
                              &ws->common);
  return ok ? 0 : 1;
}

int NM_KLU_lusol(NumericsMatrix* A, double* b) {
  CSparseMatrix* C = NM_csc(A);
  if (!C || C->m != C->n) return 1;
  KLU_FN(common) common;
  KLU_FN(defaults)(&common);
  int info = 1;
  KLU_FN(symbolic)* symbolic =
      KLU_FN(analyze)((klu_int)C->n, (klu_int*)C->p, (klu_int*)C->i, &common);
  KLU_FN(numeric)* numeric = NULL;
  if (symbolic)
    numeric = KLU_FN(factor)((klu_int*)C->p, (klu_int*)C->i, C->x, symbolic, &common);
  if (numeric) info = KLU_FN(solve)(symbolic, numeric, (klu_int)C->n, 1, b, &common) ? 0 : 1;
  if (numeric) KLU_FN(free_numeric)(&numeric, &common);
  if (symbolic) KLU_FN(free_symbolic)(&symbolic, &common);
  return info;
}

void NM_KLU_free(void* p) {
  NSM_linear_solver_params* params = (NSM_linear_solver_params*)p;
  if (!params) return;
  NM_KLU_WS* ws = (NM_KLU_WS*)params->linear_solver_data;
  if (!ws) return;
  if (ws->numeric) KLU_FN(free_numeric)(&ws->numeric, &ws->common);
  if (ws->symbolic) KLU_FN(free_symbolic)(&ws->symbolic, &ws->common);
  free(ws);
  params->linear_solver_data = NULL;
}

#endif /* SICONOS_HAS_KLU */
