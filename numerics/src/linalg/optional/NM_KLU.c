// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/* Sparse LU with KLU (SuiteSparse, LGPL-2.1+), NSM_linearSolverParams(A)->solver =
 * NSM_KLU (NM_LU_factorize, NM_LU_refactorize, NM_LU_solve, NM_LU_solve_matrix_rhs,
 * NM_gesv_expert), chosen at run time (NSM_set_default_linear_solver,
 * SICONOS_SPARSE_LINEAR_SOLVER=klu; the compile-time default is CSparse); the Cholesky /
 * posv / LDLT functions use CSparse for it. 2 to 2.5 times faster than CSparse cs_lu on the
 * FEM plasticity Jacobians (docs/devel/PLASTICITY.md). */

#ifdef SICONOS_HAS_KLU
#include <float.h>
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

/* Pivoting. KLU's default partial-pivoting threshold (0.001: a diagonal pivot is kept unless
 * it is 1000 times smaller than the largest entry of its column) lets the growth factor blow
 * up on the saddle-point Jacobians of the global friction solvers ([-M H; H^T -I; A B], gfc2d
 * NSN AC: relative residual 1e2 to 4e5 with status OK). numerics keeps the default and
 * refactorizes with full partial pivoting (1.0) when the factorization looks unstable: the
 * reciprocal pivot growth klu_rgrowth (min over the columns of max|A_j| / max|U_j|) below
 * NM_KLU_RGROWTH_MIN, or the reciprocal condition estimate klu_rcond (min/max |U_ii|) below
 * DBL_EPSILON. Measured: unstable factorizations rgrowth 2e-22 (rcond 3e-16, just above
 * DBL_EPSILON: rcond alone missed it), stable ones (cable after refactorization, FEM
 * plasticity Jacobians) rgrowth >= 2e-6. A larger threshold everywhere (0.1) also fixes the
 * cable but makes the FEM plasticity Jacobians 3.6 times longer to factorize (footing
 * 2 900 T3: 38 s -> 160 s). */
#define NM_KLU_PIVOT_TOL 0.001
#define NM_KLU_PIVOT_TOL_SAFE 1.0
#define NM_KLU_RGROWTH_MIN 1e-10

/* 1 if the numeric factorization looks unstable (see the pivoting above). check_growth 0:
   the condition estimate only (O(n)), without the pivot growth (O(nnz), about 10 % of a
   refactorization), for callers that check the residual of their solves. */
static int nm_klu_unstable(CSparseMatrix* C, KLU_FN(symbolic) * symbolic,
                           KLU_FN(numeric) * numeric, KLU_FN(common) * common,
                           int check_growth) {
  if (!KLU_FN(rcond)(symbolic, numeric, common)) return 0;
  if (common->rcond < DBL_EPSILON) return 1;
  return check_growth &&
         KLU_FN(rgrowth)((klu_int*)C->p, (klu_int*)C->i, C->x, symbolic, numeric, common) &&
         common->rgrowth < NM_KLU_RGROWTH_MIN;
}

/* symbolic analysis + numeric factorization of C with KLU, with the pivoting above */
static int nm_klu_factor(CSparseMatrix* C, KLU_FN(common) * common,
                         KLU_FN(symbolic) * *symbolic, KLU_FN(numeric) * *numeric) {
  KLU_FN(defaults)(common);
  common->tol = NM_KLU_PIVOT_TOL;
  *numeric = NULL;
  *symbolic = KLU_FN(analyze)((klu_int)C->n, (klu_int*)C->p, (klu_int*)C->i, common);
  if (!*symbolic) return 1;
  *numeric = KLU_FN(factor)((klu_int*)C->p, (klu_int*)C->i, C->x, *symbolic, common);
  if (*numeric && nm_klu_unstable(C, *symbolic, *numeric, common, 1)) {
    numerics_printf_verbose(
        2,
        "NM_KLU: rgrowth %g, rcond %g with pivot tolerance %g, refactorize "
        "with %g",
        common->rgrowth, common->rcond, common->tol, NM_KLU_PIVOT_TOL_SAFE);
    KLU_FN(free_numeric)(numeric, common);
    common->tol = NM_KLU_PIVOT_TOL_SAFE;
    *numeric = KLU_FN(factor)((klu_int*)C->p, (klu_int*)C->i, C->x, *symbolic, common);
  }
  if (!*numeric) {
    KLU_FN(free_symbolic)(symbolic, common);
    return 1;
  }
  return 0;
}

NM_KLU_WS* NM_KLU_factorize(NumericsMatrix* A) {
  NSM_linear_solver_params* params = NSM_linearSolverParams(A);
  if (params->linear_solver_data && params->solver_free_hook) {
    params->solver_free_hook(params); /* stale factors (of any solver) */
    params->linear_solver_data = NULL;
  }

  CSparseMatrix* C = NM_csc(A);
  if (!C || C->m != C->n) return NULL;

  NM_KLU_WS* ws = (NM_KLU_WS*)calloc(1, sizeof(NM_KLU_WS));
  if (nm_klu_factor(C, &ws->common, &ws->symbolic, &ws->numeric)) {
    numerics_printf_verbose(2, "NM_KLU_factorize: KLU failed, status %d",
                            (int)ws->common.status);
    free(ws);
    return NULL;
  }
  params->linear_solver_data = ws;
  params->solver_free_hook = &NM_KLU_free;
  return ws;
}

/* Refactorization: klu_refactor keeps the pivot sequence of the last numeric factorization
 * (no pivot search, same pattern of L and U), 2 to 4 times faster than klu_factor. The old
 * pivots may be unstable for the new values: same test as above (pivot growth only with
 * check_growth), and then a numeric factorization with the default pivot tolerance
 * (nm_klu_factor's fallback included). The new pivots may fill L and U much more than the
 * old ones (gfc3d IPM_SNM, PrimitiveSoup: 7 times, each later refactorization 35 times
 * longer): callers that check their residuals skip the pivot growth test. */
int NM_KLU_refactorize_check(NumericsMatrix* A, int check_growth) {
  NSM_linear_solver_params* params = NSM_linearSolverParams(A);
  NM_KLU_WS* ws = (NM_KLU_WS*)params->linear_solver_data;
  CSparseMatrix* C = NM_csc(A);
  if (!ws || !ws->symbolic || !ws->numeric || params->solver_free_hook != &NM_KLU_free || !C)
    return 1;
  KLU_FN(common)* common = &ws->common;
  if (KLU_FN(refactor)((klu_int*)C->p, (klu_int*)C->i, C->x, ws->symbolic, ws->numeric,
                       common) &&
      !nm_klu_unstable(C, ws->symbolic, ws->numeric, common, check_growth))
    return 0;
  numerics_printf_verbose(2, "NM_KLU_refactorize: rgrowth %g, rcond %g, new pivots",
                          common->rgrowth, common->rcond);
  KLU_FN(free_numeric)(&ws->numeric, common);
  common->tol = NM_KLU_PIVOT_TOL;
  ws->numeric = KLU_FN(factor)((klu_int*)C->p, (klu_int*)C->i, C->x, ws->symbolic, common);
  if (ws->numeric && nm_klu_unstable(C, ws->symbolic, ws->numeric, common, 1)) {
    KLU_FN(free_numeric)(&ws->numeric, common);
    common->tol = NM_KLU_PIVOT_TOL_SAFE;
    ws->numeric = KLU_FN(factor)((klu_int*)C->p, (klu_int*)C->i, C->x, ws->symbolic, common);
  }
  if (!ws->numeric) {
    NM_KLU_free(params);
    params->solver_free_hook = NULL;
    return 1;
  }
  return 0;
}

int NM_KLU_refactorize(NumericsMatrix* A) { return NM_KLU_refactorize_check(A, 1); }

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
  KLU_FN(symbolic)* symbolic = NULL;
  KLU_FN(numeric)* numeric = NULL;
  if (nm_klu_factor(C, &common, &symbolic, &numeric)) return 1;
  int info = KLU_FN(solve)(symbolic, numeric, (klu_int)C->n, 1, b, &common) ? 0 : 1;
  KLU_FN(free_numeric)(&numeric, &common);
  KLU_FN(free_symbolic)(&symbolic, &common);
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
