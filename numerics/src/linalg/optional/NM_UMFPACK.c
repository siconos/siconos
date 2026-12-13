// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifdef WITH_UMFPACK
#include "CSparseMatrix.h"
#include "NumericsMatrix.h"
#include "NumericsMatrix_internal.h"
#include "NumericsSparseMatrix.h"
#include "NumericsVector.h"  // for NV_alloc, NV_memcpy...
#include "numerics_errors.h"
#include "numerics_verbose.h"
#include "siconos_debug.h"

NM_UMFPACK_WS* NM_UMFPACK_factorize(NumericsMatrix* A) {
  NSM_linear_solver_params* params = NSM_linearSolverParams(A);

  if (params->linear_solver_data) {
    return (NM_UMFPACK_WS*)params->linear_solver_data;
  }

  params->linear_solver_data = calloc(1, sizeof(NM_UMFPACK_WS));
  NM_UMFPACK_WS* umfpack_ws = (NM_UMFPACK_WS*)params->linear_solver_data;

  UMFPACK_FN(defaults)(umfpack_ws->control);

  umfpack_ws->control[UMFPACK_PRL] = verbose;
  /* TODO UMFPACK_PIVOT_TOLERANCE, UMFPACK_ORDERING, UMFPACK_SCALE
   * UMFPACK_DROPTOL, UMFPACK_STRATEGY, UMFPACK_IRSTEP*/

  CSparseMatrix* C = NM_csc(A);

  CS_INT status;

  status = UMFPACK_FN(symbolic)(C->m, C->n, C->p, C->i, C->x, &(umfpack_ws->symbolic),
                                umfpack_ws->control, umfpack_ws->info);

  if (status) {
    umfpack_ws->control[UMFPACK_PRL] = 1;
    UMFPACK_FN(report_status)(umfpack_ws->control, status);
    return NULL;
  }

  status = UMFPACK_FN(numeric)(C->p, C->i, C->x, umfpack_ws->symbolic, &(umfpack_ws->numeric),
                               umfpack_ws->control, umfpack_ws->info);

  if (status) {
    umfpack_ws->control[UMFPACK_PRL] = 1;
    UMFPACK_FN(report_status)(umfpack_ws->control, status);
    return NULL;
  }

  umfpack_ws->wi = (CS_INT*)malloc(C->n * sizeof(CS_INT));

  CS_INT size_wd;
  if (umfpack_ws->control[UMFPACK_IRSTEP] > 0) {
    size_wd = 5 * C->n;
  } else {
    size_wd = C->n;
  }
  umfpack_ws->wd = NV_alloc(size_wd);

  umfpack_ws->x = NV_alloc(C->n);

  return umfpack_ws;
}

int NM_UMFPACK_refactorize(NumericsMatrix* A) {
  NSM_linear_solver_params* params = NSM_linearSolverParams(A);
  NM_UMFPACK_WS* ws = (NM_UMFPACK_WS*)params->linear_solver_data;
  CSparseMatrix* C = NM_csc(A);
  if (!ws || !ws->symbolic || params->solver_free_hook != &NM_UMFPACK_free || !C) return 1;
  if (ws->numeric) UMFPACK_FN(free_numeric)(&ws->numeric);
  CS_INT status =
      UMFPACK_FN(numeric)(C->p, C->i, C->x, ws->symbolic, &ws->numeric, ws->control, ws->info);
  if (status) {
    ws->control[UMFPACK_PRL] = 1;
    UMFPACK_FN(report_status)(ws->control, status);
    NM_UMFPACK_free(params);
    params->solver_free_hook = NULL;
    return 1;
  }
  return 0;
}

void NM_UMFPACK_free(void* p) {
  if (!p) return;
  NSM_linear_solver_params* params = (NSM_linear_solver_params*)p;
  if (!params) return;
  NM_UMFPACK_WS* umfpack_ws = (NM_UMFPACK_WS*)params->linear_solver_data;
  if (!umfpack_ws) return;

  UMFPACK_FN(free_symbolic)(&(umfpack_ws->symbolic));
  UMFPACK_FN(free_numeric)(&(umfpack_ws->numeric));

  if (umfpack_ws->wi) {
    free(umfpack_ws->wi);
    umfpack_ws->wi = NULL;
  }

  if (umfpack_ws->wd) {
    free(umfpack_ws->wd);
    umfpack_ws->wd = NULL;
  }

  if (umfpack_ws->x) {
    free(umfpack_ws->x);
    umfpack_ws->x = NULL;
  }

  /* Here we free umfpack_ws ...  */
  free(umfpack_ws);
  params->linear_solver_data = NULL;
}

void NM_UMFPACK_extra_display(NM_UMFPACK_WS* umfpack_ws) {
  if (verbose > 2) {
    UMFPACK_FN(report_info)(umfpack_ws->control, umfpack_ws->info);

    if (verbose > 3) {
      UMFPACK_FN(report_control)(umfpack_ws->control);
    }
  } else if (verbose > 1) {
    if (umfpack_ws->control[UMFPACK_IRSTEP] > 0) {
      printf("UMFPACK : backward error estimate omega1 %g\n",
             umfpack_ws->info[UMFPACK_OMEGA1]);
      printf("UMFPACK : backward error estimate omega2 %g\n",
             umfpack_ws->info[UMFPACK_OMEGA2]);
    }
    printf("UMFPACK : solve FLOPS %g\n", umfpack_ws->info[UMFPACK_SOLVE_FLOPS]);
    printf("UMFPACK : solve time %g\n", umfpack_ws->info[UMFPACK_SOLVE_TIME]);
    printf("UMFPACK : wall time %g\n", umfpack_ws->info[UMFPACK_SOLVE_WALLTIME]);
  }
}

#endif /* WITH_UMFPACK */
