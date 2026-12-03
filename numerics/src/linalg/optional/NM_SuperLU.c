// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifdef WITH_SUPERLU
#include <slu_ddefs.h>

#include "CSparseMatrix.h"
#include "NumericsMatrix_internal.h"
#include "NumericsSparseMatrix.h"
#include "numerics_errors.h"
#include "numerics_verbose.h"
#include "siconos_debug.h"

/** \struct NM_SuperLU_WS NumericsMatrix_internal.h
 * Structure for holding the data SuperLU needs
 */
struct NM_SuperLU_WS {
  SuperMatrix* L;
  SuperMatrix* U;
  int* perm_r;
  int* perm_c;
  superlu_options_t* options;
#ifdef SUPERLU_MAJOR_VERSION
  GlobalLU_t* Glu;
#endif
};

/* Column ordering of the LU (get_perm_c): 3 = COLAMD (SuperLU's default for general
 * matrices), 2 = MMD on A^T + A (better for a nearly symmetric pattern such as the FEM
 * Jacobians, docs/devel/PLASTICITY.md) */
#ifndef NM_SUPERLU_PERMC_SPEC
#define NM_SUPERLU_PERMC_SPEC 2
#endif

NM_SuperLU_WS* NM_SuperLU_factorize(NumericsMatrix* A) {
  NSM_linear_solver_params* params = NSM_linearSolverParams(A);

  /* factors kept (NM_gesv_expert with NM_KEEP_FACTORS): reuse them; NM_LU_factorize frees
   * them before calling this function */
  if (params->linear_solver_data) {
    return (NM_SuperLU_WS*)params->linear_solver_data;
  }

  CSparseMatrix* C = NM_csc(A);
  if (!C || C->m != C->n) return NULL;

  NM_SuperLU_WS* superlu_ws = (NM_SuperLU_WS*)calloc(1, sizeof(NM_SuperLU_WS));
  params->linear_solver_data = superlu_ws;

  superlu_ws->options = (superlu_options_t*)malloc(sizeof(superlu_options_t));
#ifdef SUPERLU_MAJOR_VERSION
  superlu_ws->Glu = (GlobalLU_t*)malloc(sizeof(GlobalLU_t));
#endif
  set_default_options(superlu_ws->options);
  if (verbose > 1) superlu_ws->options->PrintStat = YES;
  /* TODO SuperLU_PIVOT_TOLERANCE, SuperLU_SCALE, SuperLU_DROPTOL, SuperLU_IRSTEP */

  SuperLUStat_t stat;
  StatInit(&stat);

  superlu_ws->L = (SuperMatrix*)SUPERLU_MALLOC(sizeof(SuperMatrix));
  superlu_ws->U = (SuperMatrix*)SUPERLU_MALLOC(sizeof(SuperMatrix));
  superlu_ws->L->Store = NULL;
  superlu_ws->U->Store = NULL;
  superlu_ws->perm_r = int32Malloc((int)C->m);
  superlu_ws->perm_c = int32Malloc((int)C->n);
  int* etree = int32Malloc((int)C->n);

  /* indices of SuperLU (int_t) from the CSparse ones (CS_INT) */
  int_t* indices;
  int_t* pointers;
  size_t nnz = NSM_nnz(C);
  if (sizeof(*C->i) != sizeof(*indices)) {
    int_t* iWork = (int_t*)NM_iWork(A, (size_t)(nnz + C->n) + 1, sizeof(int_t));
    indices = iWork;
    pointers = &iWork[nnz];
    for (size_t i = 0; i < nnz; ++i) indices[i] = (int_t)C->i[i];
    for (size_t i = 0; i <= (size_t)C->n; ++i) pointers[i] = (int_t)C->p[i];
  } else {
    indices = (int_t*)C->i;
    pointers = (int_t*)C->p;
  }

  SuperMatrix SA, SAC;
  dCreate_CompCol_Matrix(&SA, (int)C->m, (int)C->n, (int_t)nnz, C->x, indices, pointers,
                         SLU_NC, SLU_D, SLU_GE);
  get_perm_c(NM_SUPERLU_PERMC_SPEC, &SA, superlu_ws->perm_c);
  sp_preorder(superlu_ws->options, &SA, superlu_ws->perm_c, etree, &SAC);

  int panel_size = sp_ienv(1);
  int relax = sp_ienv(2);
  int_t status = 0;
  /* Versions 4.x and earlier do not include a #define'd version numbers  */
#ifndef SUPERLU_MAJOR_VERSION
  double drop_tol = 0.0;
  dgstrf(superlu_ws->options, &SAC, drop_tol, relax, &panel_size, etree, NULL, 0,
         superlu_ws->perm_c, superlu_ws->perm_r, superlu_ws->L, superlu_ws->U, &stat, &status);
#else
  dgstrf(superlu_ws->options, &SAC, relax, panel_size, etree, NULL, 0, superlu_ws->perm_c,
         superlu_ws->perm_r, superlu_ws->L, superlu_ws->U, superlu_ws->Glu, &stat, &status);
#endif

  SUPERLU_FREE(etree);
  Destroy_SuperMatrix_Store(&SA);
  Destroy_CompCol_Permuted(&SAC);
  StatFree(&stat);

  if (status) {
    /* status <= n: exactly singular U(status, status); > n: memory allocation failure */
    numerics_printf_verbose(1, "NM_SuperLU_factorize: dgstrf returns INFO = %ld",
                            (long)status);
    NM_SuperLU_free(params); /* frees what dgstrf built (Store set) */
    return NULL;
  }
  return superlu_ws;
}

int NM_SuperLU_solve(NumericsMatrix* A, double* b, size_t nrhs, NM_SuperLU_WS* superlu_ws) {
  if (!superlu_ws || !superlu_ws->L || !superlu_ws->L->Store) return 1;
  SuperMatrix B;
  SuperLUStat_t stat;
  int status = 0;
  int n = A->size0;

  dCreate_Dense_Matrix(&B, n, (int)nrhs, b, n, SLU_DN, SLU_D, SLU_GE);
  StatInit(&stat);
  dgstrs(NOTRANS, superlu_ws->L, superlu_ws->U, superlu_ws->perm_c, superlu_ws->perm_r, &B,
         &stat, &status);
  Destroy_SuperMatrix_Store(&B);
  StatFree(&stat);
  return status;
}

void NM_SuperLU_free(void* p) {
  if (!p) return;
  NSM_linear_solver_params* params = (NSM_linear_solver_params*)p;
  if (!params) return;
  NM_SuperLU_WS* superlu_ws = (NM_SuperLU_WS*)params->linear_solver_data;
  if (!superlu_ws) return;

  if (superlu_ws->perm_r) SUPERLU_FREE(superlu_ws->perm_r);
  if (superlu_ws->perm_c) SUPERLU_FREE(superlu_ws->perm_c);
  if (superlu_ws->L) {
    if (superlu_ws->L->Store) Destroy_SuperNode_Matrix(superlu_ws->L);
    SUPERLU_FREE(superlu_ws->L);
  }
  if (superlu_ws->U) {
    if (superlu_ws->U->Store) Destroy_CompCol_Matrix(superlu_ws->U);
    SUPERLU_FREE(superlu_ws->U);
  }

  superlu_ws->perm_r = NULL;
  superlu_ws->perm_c = NULL;
  superlu_ws->L = NULL;
  superlu_ws->U = NULL;

  if (superlu_ws->options) {
    free(superlu_ws->options);
    superlu_ws->options = NULL;
  }

#ifdef SUPERLU_MAJOR_VERSION
  if (superlu_ws->Glu) {
    free(superlu_ws->Glu);
    superlu_ws->Glu = NULL;
  }
#endif
  /* Here we free superlu_ws ...  */
  free(superlu_ws);
  params->linear_solver_data = NULL;
}

void NM_SuperLU_extra_display(NM_SuperLU_WS* superlu_ws) {
#if 0
  if(verbose > 2)
  {
    SuperLU_FN(report_info)(superlu_ws->control, superlu_ws->info);

    if(verbose > 3)
    {
      SuperLU_FN(report_control)(superlu_ws->control);
    }
  }
  else if(verbose > 1)
  {
    if(superlu_ws->control[SuperLU_IRSTEP] > 0)
    {
      printf("SuperLU : backward error estimate omega1 %g\n", superlu_ws->info[SuperLU_OMEGA1]);
      printf("SuperLU : backward error estimate omega2 %g\n", superlu_ws->info[SuperLU_OMEGA2]);
    }
    printf("SuperLU : solve FLOPS %g\n", superlu_ws->info[SuperLU_SOLVE_FLOPS]);
    printf("SuperLU : solve time %g\n", superlu_ws->info[SuperLU_SOLVE_TIME]);
    printf("SuperLU : wall time %g\n", superlu_ws->info[SuperLU_SOLVE_WALLTIME]);

  }
#endif
}

#endif /* WITH_SuperLU */
