// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "mlcp_to_lcp.h"  // for mlcp_to_lcp

#include <stdio.h>   // for printf
#include <stdlib.h>  // for malloc, exit, free
#include <string.h>

#include "MixedLinearComplementarityProblem.h"  // for MixedLinearComplement...
#include "NumericsMatrix.h"                     // for NM_...
#include "numerics_errors.h"
#include "numerics_verbose.h"  // for verbose */

/* #define DEBUG_NOCOLOR */
/* #define DEBUG_STDOUT */
/* #define DEBUG_MESSAGES */
#include "siconos_debug.h"

LinearComplementarityProblem* mlcp_to_lcp(MixedLinearComplementarityProblem* problem) {
  if (!problem->isStorageType2) {
    // mixedLinearComplementarity_display(problem);
    numerics_printf_verbose(0, "mlcp_pgs: Wrong Storage (!isStorageType2) for PGS solver\n");
    MixedLinearComplementarityProblem* mlcp_abcd =
        mixedLinearComplementarity_fromMtoABCD(problem);
    mixedLinearComplementarity_free(problem);
    // mixedLinearComplementarity_display(mlcp_abcd);
    problem = mlcp_abcd;
    // exit(EXIT_FAILURE);
  }

  int n = problem->n;
  int m = problem->m;

  /* solve A^{-1} C */

  double* A_copy = (double*)calloc((size_t)(n * n), sizeof(double));
  memcpy(A_copy, problem->A,
         (size_t)(n * n) * sizeof(double)); /* we preserve the original A */
  NumericsMatrix* A = NM_create_with_data(NM_DENSE, n, n, A_copy);
  double* AinvC = (double*)calloc((size_t)(n * m), sizeof(double));
  memcpy(AinvC, problem->C, (size_t)(n * m) * sizeof(double));
  int info = NM_gesv_expert_multiple_rhs(A, AinvC, (size_t)m, NM_KEEP_FACTORS);
  DEBUG_PRINTF("GESV info :  = %i \n", info);
  if (info) {
    numerics_printf_verbose(0, "mlcp_to_lcp: NM_gesv_expert_multiple_rhs failed");
    free(AinvC);
    NM_free(A);
    return NULL;
  }

  /* solve A^{-1} a */
  double* Ainva = (double*)calloc((size_t)n, sizeof(double));
  memcpy(Ainva, problem->a, (size_t)n * sizeof(double));
  NM_gesv_expert(A, Ainva, NM_KEEP_FACTORS);

  LinearComplementarityProblem* lcp = newLCP();

  lcp->size = m;
  double* Mdata = (double*)calloc((size_t)(m * m), sizeof(double));
  lcp->M = NM_create_with_data(NM_DENSE, m, m, Mdata);

  lcp->q = (double*)calloc((size_t)m, sizeof(double));

  /* compute B-DA^{-1}C */
  memcpy(lcp->M->dense, problem->B, (size_t)(m * m) * sizeof(double));
  DEBUG_EXPR(NM_display(lcp->M));

  NumericsMatrix* D = NM_create_with_data(NM_DENSE, m, n, problem->D);
  DEBUG_EXPR(NM_display(D));

  NumericsMatrix* nm_AinvC = NM_create_with_data(NM_DENSE, n, m, AinvC);
  CHECK_RETURN(NM_gemm(-1.0, D, nm_AinvC, 1.0, lcp->M) == NUMERICS_OK);

  DEBUG_EXPR(NM_display(lcp->M));

  /* compute b - DA^{-1}a */
  memcpy(lcp->q, problem->b, (size_t)m * sizeof(double));
  NM_gemv(-1.0, D, Ainva, 1.0, lcp->q);

  D->dense = NULL;
  NM_free(D);
  nm_AinvC->dense = NULL;
  NM_free(nm_AinvC);
  NM_free(A);
  free(AinvC);
  free(Ainva);

  return lcp;
}
