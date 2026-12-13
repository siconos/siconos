// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*
  Tests functions for NumericsMatrix structure

 */

#include "SBM_test.h"

#include <stdio.h>   // for printf, fclose, fopen, FILE
#include <stdlib.h>  // for free, malloc, calloc
#include <time.h>

#include "CSparseMatrix.h"               // for CSparseMatrix_spfree_on_stack
#include "NumericsFwd.h"                 // for NumericsMatrix, SparseBlockS...
#include "NumericsMatrix.h"              // for NumericsMatrix, NM_clear, NM_...
#include "SiconosBlas.h"                 // for cblas_daxpy, cblas_dgemm
#include "SparseBlockMatrix.h"           // for SBM_clear, SBM_new_from_file
#include "numericsMatrixTestFunction.h"  // for SBM_dense_equal, test_matrix_2
#include "numerics_errors.h"
#include "numerics_verbose.h"  // for CHECK_RETURN
#include "sanitizer.h"         // for MSAN_INIT_VAR
#include "siconos_debug.h"     // for DEBUG_EXPR, DEBUG_PRINTF

static int SBM_add_test1(double tol, double alpha, double beta) {
  int info = 0;
  FILE* file = fopen("data/SBM1.dat", "r");
  SparseBlockStructuredMatrix* M = SBM_new_from_file(file);
  fclose(file);
  /* SBM_print(M); */

  SparseBlockStructuredMatrix* C = SBM_add(M, M, alpha, beta);
  /* SBM_print(C); */

  int nm = M->blocksize0[M->blocknumber0 - 1] * M->blocksize1[M->blocknumber1 - 1];
  double* M_dense = (double*)malloc(nm * sizeof(double));

  SBM_to_dense(M, M_dense);
  SBM_free(M, SBM_FREE_ALL);

  double* C_dense = (double*)malloc(nm * sizeof(double));

  cblas_dscal(nm, 0.0, C_dense, 1);
  cblas_daxpy(nm, alpha, M_dense, 1, C_dense, 1);
  cblas_daxpy(nm, beta, M_dense, 1, C_dense, 1);

  info = SBM_dense_equal(C, C_dense, tol);
  SBM_free(C, SBM_FREE_ALL);

  free(M_dense);
  free(C_dense);

  return info;
}

static int SBM_add_test2(double tol, double alpha, double beta) {
  printf("========= Starts SBM tests SBM_add_test2 for alpha = %e and beta = %e ========= \n",
         alpha, beta);
  int info = 0;
  NumericsMatrix* M2 = test_matrix_2();
  SparseBlockStructuredMatrix* SBM2 = M2->sparse_block;
  DEBUG_EXPR(SBM_print(SBM2););

  NumericsMatrix* M10 = test_matrix_10();
  SparseBlockStructuredMatrix* SBM10 = M10->sparse_block;
  DEBUG_EXPR(SBM_print(SBM10););

  SparseBlockStructuredMatrix* C2 = SBM_add(SBM2, SBM10, alpha, beta);
  DEBUG_EXPR(SBM_print(C2););

  SparseBlockStructuredMatrix* C3 = SBM_add(SBM10, SBM2, alpha, beta);
  DEBUG_EXPR(SBM_print(C3););

  int n = M2->size0;
  int m = M2->size1;
  int nm = n * m;
  double* M2_dense = (double*)malloc(nm * sizeof(double));
  double* M10_dense = (double*)malloc(nm * sizeof(double));
  SBM_to_dense(SBM2, M2_dense);
  SBM_to_dense(SBM10, M10_dense);

  double* C2_dense = (double*)malloc(nm * sizeof(double));

  cblas_dscal(nm, 0.0, C2_dense, 1);

  cblas_daxpy(nm, alpha, M2_dense, 1, C2_dense, 1);

  cblas_daxpy(nm, beta, M10_dense, 1, C2_dense, 1);

  DEBUG_EXPR(NM_dense_display(C2_dense, n, m, n));
  info = SBM_dense_equal(C2, C2_dense, tol);
  if (info == 1) goto clean_mem;

  double* C3_dense = (double*)malloc(nm * sizeof(double));

  cblas_dscal(nm, 0.0, C3_dense, 1);
  cblas_daxpy(nm, alpha, M10_dense, 1, C3_dense, 1);
  cblas_daxpy(nm, beta, M2_dense, 1, C3_dense, 1);
  DEBUG_EXPR(NM_dense_display(C3_dense, n, m, n));

  info = SBM_dense_equal(C3, C3_dense, tol);
  if (info == 1) {
    SBM_free(C3, SBM_FREE_ALL);
    free(C3_dense);
    goto clean_mem;
  }
  SBM_add_without_allocation(SBM2, SBM10, alpha, beta, C2, 0.0);
  DEBUG_EXPR(SBM_print(C2););
  info = SBM_dense_equal(C2, C2_dense, tol);
  if (info == 1) {
    SBM_free(C3, SBM_FREE_ALL);
    free(C3_dense);
    goto clean_mem;
  }

  SBM_add_without_allocation(SBM10, SBM2, alpha, beta, C3, 0.0);
  DEBUG_EXPR(SBM_print(C3););
  info = SBM_dense_equal(C3, C3_dense, tol);

  if (info == 1) {
    SBM_free(C3, SBM_FREE_ALL);
    free(C3_dense);
    goto clean_mem;
  }

  free(C3_dense);
  SBM_free(C3, SBM_FREE_ALL);

clean_mem:
  NM_free(M2);
  NM_free(M10);
  SBM_free(C2, SBM_FREE_ALL);
  free(C2_dense);
  free(M2_dense);
  free(M10_dense);

  return info;
}

int SBM_add_test_all(void) {
  int info = 0;
  double tol = 1e-14;

  printf("========= Starts SBM tests SBM_add  ========= \n");

  info = SBM_add_test1(tol, 1.0, 1.0);
  if (info == 1) {
    printf("========= Ends SBM tests SBM_add  :  Unsuccessfull ========= \n");
    return info;
  }
  info = SBM_add_test1(tol, 0.0, 1.0);
  if (info == 1) {
    printf("========= Ends SBM tests SBM_add  :  Unsuccessfull ========= \n");
    return info;
  }
  info = SBM_add_test1(tol, 1.0, 0.0);
  if (info == 1) {
    printf("========= Ends SBM tests SBM_add  :  Unsuccessfull ========= \n");
    return info;
  }
  info = SBM_add_test1(tol, 0.5, 0.5);
  if (info == 1) {
    printf("========= Ends SBM tests SBM_add  :  Unsuccessfull ========= \n");
    return info;
  }

  info = SBM_add_test2(tol, 1.0, 1.0);
  if (info == 1) {
    printf("========= Ends SBM tests SBM_add  :  Unsuccessfull ========= \n");
    return info;
  }
  info = SBM_add_test2(tol, 0.0, 1.0);
  if (info == 1) {
    printf("========= Ends SBM tests SBM_add  :  Unsuccessfull ========= \n");
    return info;
  }
  info = SBM_add_test2(tol, 1.0, 0.0);
  if (info == 1) {
    printf("========= Ends SBM tests SBM_add  :  Unsuccessfull ========= \n");
    return info;
  }
  info = SBM_add_test2(tol, 0.5, 0.5);
  if (info == 1) {
    printf("========= Ends SBM tests SBM_add  :  Unsuccessfull ========= \n");
    return info;
  }
  printf("========= Ends SBM tests SBM_add  :  successfull ========= \n");

  return info;
}

int test_SBM_column_permutation_all(void) {
  printf("========= Starts SBM tests 3 for SBM ========= \n");

  FILE* file = fopen("data/SBM1.dat", "r");
  SparseBlockStructuredMatrix* M = SBM_new_from_file(file);
  fclose(file);
  /*alloc enough memory */
  int res = test_SBM_column_permutation(M);
  if (res) {
    printf("========= Failed SBM tests 3 for SBM  ========= \n");
    return 1;
  }
  SBM_free(M, SBM_FREE_ALL);
  file = fopen("data/SBM2.dat", "r");
  M = SBM_new_from_file(file);
  fclose(file);
  res = test_SBM_column_permutation(M);
  if (res) {
    printf("========= Failed SBM tests 3 for SBM  ========= \n");
    return 1;
  }
  SBM_free(M, SBM_FREE_ALL);
  printf("\n========= Succed SBM tests 3 for SBM  ========= \n");
  return 0;
}

int SBM_extract_component_3x3_all(void) {
  printf("========= Starts SBM tests 7 for SBM ========= \n");
  FILE* file = fopen("data/SBM1.dat", "r");
  SparseBlockStructuredMatrix* M = SBM_new_from_file(file);
  fclose(file);
  SBM_print(M);
  SparseBlockStructuredMatrix* N = SBM_new();
  int row_components[1] = {0};
  int row_components_size = 1;
  int col_components[1] = {0};
  int col_components_size = 1;
  SBM_extract_component_3x3(M, N, row_components, row_components_size, col_components,
                            col_components_size);
  SBM_print(N);

  SparseBlockStructuredMatrix* T = SBM_new();
  int row_components_T[2] = {1, 2};
  int row_components_size_T = 2;
  int col_components_T[2] = {1, 2};
  int col_components_size_T = 2;
  SBM_extract_component_3x3(M, T, row_components_T, row_components_size_T, col_components_T,
                            col_components_size_T);
  SBM_print(T);
  SBM_free(T, SBM_FREE_ALL);
  SparseBlockStructuredMatrix* NT = SBM_new();
  int row_components_NT[2] = {0};
  int row_components_size_NT = 1;

  int col_components_NT[2] = {1, 2};
  int col_components_size_NT = 2;
  SBM_extract_component_3x3(M, NT, row_components_NT, row_components_size_NT,
                            col_components_NT, col_components_size_NT);
  SBM_print(NT);
  SBM_free(NT, SBM_FREE_ALL);

  SparseBlockStructuredMatrix* TN = SBM_new();
  int row_components_TN[2] = {1, 2};
  int row_components_size_TN = 2;

  int col_components_TN[2] = {0};
  int col_components_size_TN = 1;
  SBM_extract_component_3x3(M, TN, row_components_TN, row_components_size_TN,
                            col_components_TN, col_components_size_TN);
  SBM_print(TN);
  SBM_free(TN, SBM_FREE_ALL);

  int res = test_SBM_row_to_dense(M);
  int info = 0;
  if (res) {
    printf("========= Failed SBM tests 7 for SBM  ========= \n");
    info = 1;
  }

  SBM_free(M, SBM_FREE_ALL);
  SBM_free(N, SBM_FREE_ALL);
  return info;
}

/* ==============================================================================================================================
 */

static void add_initial_value_square_1(NumericsMatrix* M) {
  int i = 0, j = 0;
  for (i = 0; i < 4; i++) {
    for (j = 0; j < 4; j++) NM_entry(M, i, j, 1.0 + i + j);
  }
  for (i = 0; i < 4; i++) {
    for (j = 4; j < 6; j++) NM_entry(M, i, j, 2.0 + i + j);
  }
  for (i = 4; i < 6; i++) {
    for (j = 4; j < 6; j++) NM_entry(M, i, j, 3.0 + i + j);
  }
  for (i = 4; i < 6; i++) {
    for (j = 6; j < 8; j++) NM_entry(M, i, j, 4.0 + i + j);
  }
  for (i = 6; i < 8; i++) {
    for (j = 0; j < 4; j++) NM_entry(M, i, j, 5.0 + i + j);
  }
  for (i = 6; i < 8; i++) {
    for (j = 6; j < 8; j++) NM_entry(M, i, j, 6.0 + i + j);
  }
}
static void add_initial_value_square_2(NumericsMatrix* M) {
  int i = 0, j = 0;
  for (i = 0; i < 4; i++) {
    for (j = 0; j < 4; j++) NM_entry(M, i, j, 1.0 + i + j);
  }
  for (i = 4; i < 6; i++) {
    for (j = 6; j < 8; j++) NM_entry(M, i, j, 4.0 + i + j);
  }
  for (i = 6; i < 8; i++) {
    for (j = 0; j < 4; j++) NM_entry(M, i, j, 5.0 + i + j);
  }
  for (i = 6; i < 8; i++) {
    for (j = 6; j < 8; j++) NM_entry(M, i, j, 6.0 + i + j);
  }
}

static void add_initial_value_rectangle_1(NumericsMatrix* M) {
  int i = 0, j = 0;
  for (i = 0; i < 4; i++) {
    for (j = 0; j < 4; j++) NM_entry(M, i, j, 1.0 + i + j);
  }
  for (i = 6; i < 8; i++) {
    for (j = 0; j < 4; j++) NM_entry(M, i, j, 5.0 + i + j);
  }
}

/* hand made gemm of nxp A matrix and pxm B matrix */
static void dense_gemm_by_hand(double alpha, double* A, double* B, int n, int m, int p,
                               double beta, double* C) {
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < m; j++) {
      double sum = beta * C[i + j * n];
      for (int k = 0; k < p; k++) {
        sum = sum + alpha * A[i + k * n] * B[k + j * p];
      }
      C[i + j * n] = sum;
    }
  }
}

static double dense_comparison(double* C, int n, int m, double* Cref) {
  double err = 0.0;
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < m; j++) {
      DEBUG_PRINTF("Cref[%i+%i*%i]= %lf\t\t", i, j, n, Cref[i + j * n]);
      DEBUG_PRINTF("C[%i+%i*%i]= %lf\t", i, j, n, C[i + j * n]);
      err += (Cref[i + j * n] - C[i + j * n]) * (Cref[i + j * n] - C[i + j * n]);
      DEBUG_PRINTF("err = %lf\n", err);
    }
  }
  return err;
}

static int SBM_gemm_without_allocation_test_1(NumericsMatrix** MM, double alpha, double beta) {
  printf("\n == Numerics tests: SBM_gemm_without_allocation_test 1 == \n");
  printf("Starts SBM_gemm_without_allocation_test for alpha = %e and beta=%e\n", alpha, beta);

  NumericsMatrix* M1 = MM[0];

  int info = -1;

  double tol = 1e-14;

  /***********************************************************/
  /* C = alpha*A*B + beta*C, double* storage, square matrix  */
  /***********************************************************/

  NumericsMatrix C;
  NM_null(&C);

  C.storageType = NM_DENSE;
  C.size0 = M1->size0;
  C.size1 = M1->size1;
  C.dense = (double*)calloc(C.size0 * C.size1, sizeof(double));
  MSAN_INIT_VAR(C.dense, C.size0 * C.size1);
  add_initial_value_square_1(&C);
  DEBUG_EXPR(NM_display(&C));

  CHECK_RETURN(NM_gemm(alpha, M1, M1, beta, &C) == NUMERICS_OK);

  NumericsMatrix* Cref = NM_create_with_data(
      NM_DENSE, C.size0, C.size1, calloc((size_t)(C.size0) * (C.size1), sizeof(double)));
  add_initial_value_square_1(Cref);
  /* gemm by hand */
  dense_gemm_by_hand(alpha, M1->dense, M1->dense, M1->size0, M1->size1, M1->size0, beta,
                     Cref->dense);
  double err = dense_comparison(C.dense, C.size0, C.size1, Cref->dense);

  if (err < tol) {
    info = 0;
  }
  NM_clear(&C);
  NM_free(Cref);
  M1 = NULL;
  if (info == 0)
    printf("Step 0 ( C = alpha*A*B + beta*C, double* storage, square matrix ) ok ...\n");
  else {
    printf("Step 0 ( C = alpha*A*B + beta*C, double* storage, square matrix) failed ...\n");
  }
  return info;
}

static int SBM_gemm_without_allocation_test_2(NumericsMatrix** MM, double alpha, double beta) {
  printf("\n == Numerics tests: SBM_gemm_without_allocation_test 2== \n");
  printf("Starts SBM_gemm_without_allocation_test for alpha = %e and beta=%e\n", alpha, beta);

  NumericsMatrix* M1 = MM[0];
  NumericsMatrix* M3 = MM[2];

  int info = -1;

  double tol = 1e-14;

  /***********************************************************/
  /* C = alpha*A*B + beta*C, double* storage, non square     */
  /***********************************************************/

  NumericsMatrix C2;
  NM_null(&C2);

  C2.storageType = NM_DENSE;
  C2.size0 = M1->size0;
  C2.size1 = M3->size1;
  C2.dense = (double*)calloc(C2.size0 * C2.size1, sizeof(double));
  MSAN_INIT_VAR(C2.dense, C2.size0 * C2.size1);
  add_initial_value_rectangle_1(&C2);

  CHECK_RETURN(NM_gemm(alpha, M1, M3, beta, &C2) == NUMERICS_OK);

  NumericsMatrix* C2ref = NM_create_with_data(
      NM_DENSE, C2.size0, C2.size1, calloc((size_t)(C2.size0) * (C2.size1), sizeof(double)));
  add_initial_value_rectangle_1(C2ref);

  dense_gemm_by_hand(alpha, M1->dense, M3->dense, M1->size0, M3->size1, M1->size1, beta,
                     C2ref->dense);
  double err = dense_comparison(C2.dense, C2.size0, C2.size1, C2ref->dense);

  if (err < tol) {
    info = 0;
  }
  NM_free(C2ref);
  NM_clear(&C2);
  M1 = NULL;
  M3 = NULL;
  if (info == 0)
    printf("Step 1 ( C = alpha*A*B + beta*C, double* storage, non square) ok ...\n");
  else {
    printf("Step 1 ( C = alpha*A*B + beta*C, double* storage, non square) failed ...\n");
  }
  return info;
}

static int SBM_gemm_without_allocation_test_3(NumericsMatrix** MM, double alpha, double beta) {
  printf("\n == Numerics tests: SBM_gemm_without_allocation_test 3 == \n");
  printf("Starts SBM_gemm_without_allocation_test for alpha = %e and beta=%e\n", alpha, beta);

  NumericsMatrix* M1 = MM[0];
  NumericsMatrix* M2 = MM[1];

  int info = -1;

  double tol = 1e-14;

  /***********************************************************/
  /* C = alpha*A*B + beta*C, SBM storage,  square            */
  /***********************************************************/
  NumericsMatrix C3;
  NM_null(&C3);
  C3.storageType = NM_SPARSE_BLOCK;
  C3.size0 = M2->size0;
  C3.size1 = M2->size1;
  /* This step is not necessary for NM_gemm but conveniently creates a zero matrix with the
   * right structure */
  C3.sparse_block = SBM_zero_matrix_for_multiply(M2->sparse_block, M2->sparse_block);
  add_initial_value_square_1(&C3);
  DEBUG_EXPR(SBM_print(C3.sparse_block););

  CHECK_RETURN(NM_gemm(alpha, M2, M2, beta, &C3) == NUMERICS_OK);

  DEBUG_EXPR(NM_display(&C3));
  DEBUG_EXPR(NM_dense_display(Cref->dense, M2->size0, M2->size1, M2->size0));

  NumericsMatrix* Cref =
      NM_create_with_data(NM_DENSE, M1->size0, M1->size1,
                          calloc((size_t)(M1->size0) * (M1->size1), sizeof(double)));
  add_initial_value_square_1(Cref);
  /* gemm by hand */
  dense_gemm_by_hand(alpha, M1->dense, M1->dense, M1->size0, M1->size1, M1->size0, beta,
                     Cref->dense);

  dense_gemm_by_hand(alpha, M1->dense, M1->dense, M1->size0, M1->size1, M1->size0, beta,
                     Cref->dense);

  SBM_gemm_without_allocation(alpha, M2->sparse_block, M2->sparse_block, beta,
                              C3.sparse_block);
  DEBUG_EXPR(NM_display(&C3));
  DEBUG_EXPR(NM_dense_display(Cref->dense, M2->size0, M2->size1, M2->size0));

  /*  Check if it is correct */
  /* C3 and CRef must have the same values.*/
  info = SBM_dense_equal(C3.sparse_block, Cref->dense, tol);

  NM_free(Cref);
  NM_clear(&C3);
  NM_null(&C3);
  M1 = NULL;
  M2 = NULL;

  if (info == 0)
    printf("Step 2 ( C = alpha*A*B + beta*C, SBM storage) ok ...\n");
  else {
    printf("Step 2 ( C = alpha*A*B + beta*C, SBM storage) failed ...\n");
  }
  return info;
}

static int SBM_gemm_without_allocation_test_4(NumericsMatrix** MM, double alpha, double beta) {
  printf("\n == Numerics tests: SBM_gemm_without_allocation_test 4== \n");
  printf("Starts SBM_gemm_without_allocation_test for alpha = %e and beta=%e\n", alpha, beta);

  NumericsMatrix* M1 = MM[0];
  NumericsMatrix* M2 = MM[1];
  NumericsMatrix* M3 = MM[2];
  NumericsMatrix* M4 = MM[3];

  int info = -1;

  double tol = 1e-14;
  /***********************************************************/
  /* C = alpha*A*B + beta*C, SBM storage,  non square        */
  /***********************************************************/
  NumericsMatrix C4;
  NM_null(&C4);
  C4.storageType = NM_SPARSE_BLOCK;
  C4.size0 = M2->size0;
  C4.size1 = M4->size1;
  /* This step is not necessary for NM_gemm but conveniently creates a zero matrix with the
   * right structure */
  C4.sparse_block = SBM_zero_matrix_for_multiply(M2->sparse_block, M4->sparse_block);
  add_initial_value_rectangle_1(&C4);

  CHECK_RETURN(NM_gemm(alpha, M2, M4, beta, &C4) == NUMERICS_OK);

  DEBUG_EXPR(NM_display(&C4));
  DEBUG_EXPR(NM_dense_display(C2ref->dense, M2->size0, M4->size1, M2->size0));
  /*     Check if it is correct */
  /* C4 and C2Ref must have the same values.*/
  NumericsMatrix* C2ref =
      NM_create_with_data(NM_DENSE, M1->size0, M3->size1,
                          calloc((size_t)(M1->size0) * (M3->size1), sizeof(double)));
  add_initial_value_rectangle_1(C2ref);

  dense_gemm_by_hand(alpha, M1->dense, M3->dense, M1->size0, M3->size1, M1->size1, beta,
                     C2ref->dense);

  info = SBM_dense_equal(C4.sparse_block, C2ref->dense, tol);
  if (info == 0) printf("Step 3 ( C = alpha*A*B + beta*C, SBM storage, non square) ok ...\n");

  SBM_gemm_without_allocation(alpha, M2->sparse_block, M4->sparse_block, beta,
                              C4.sparse_block);
  dense_gemm_by_hand(alpha, M1->dense, M3->dense, M1->size0, M3->size1, M1->size1, beta,
                     C2ref->dense);

  DEBUG_EXPR(NM_display(&C4));
  DEBUG_EXPR(NM_dense_display(C2ref->dense, M2->size0, M4->size1, M2->size0));

  info = SBM_dense_equal(C4.sparse_block, C2ref->dense, tol);

  NM_clear(&C4);
  NM_free(C2ref);
  M1 = NULL;
  M2 = NULL;
  M3 = NULL;
  M4 = NULL;
  if (info == 0)
    printf("Step 3 ( C = alpha*A*B + beta*C, SBM storage, non square) ok ...\n");
  else {
    printf("Step 3 ( C = alpha*A*B + beta*C, SBM storage, non square) failed ...\n");
  }
  return info;
}

static int SBM_gemm_without_allocation_test_5(NumericsMatrix** MM, double alpha, double beta) {
  printf("\n == Numerics tests: SBM_gemm_without_allocation_test 5 == \n");
  printf("Starts SBM_gemm_without_allocation_test for alpha = %e and beta=%e\n", alpha, beta);

  int info = -1;

  double tol = 1e-14;

  /***********************************************************/
  /* C = alpha*A*B + beta*C, double* storage, square matrix, empty column of blocks  */
  /***********************************************************/

  NumericsMatrix* M9 = test_matrix_9();

  NumericsMatrix* C7 =
      NM_create_with_data(NM_DENSE, M9->size0, M9->size1,
                          calloc((size_t)(M9->size0) * (M9->size1), sizeof(double)));
  MSAN_INIT_VAR(C7->dense, C7->size0 * C7->size1);

  add_initial_value_square_2(C7);

  CHECK_RETURN(NM_gemm(alpha, M9, M9, beta, C7) == NUMERICS_OK);

  NumericsMatrix* C3ref =
      NM_create_with_data(NM_DENSE, C7->size0, C7->size1,
                          calloc((size_t)(C7->size0) * (C7->size1), sizeof(double)));
  add_initial_value_square_2(C3ref);
  /* gemm by hand */
  dense_gemm_by_hand(alpha, M9->dense, M9->dense, M9->size0, M9->size1, M9->size0, beta,
                     C3ref->dense);
  DEBUG_EXPR(NM_display(C7));
  DEBUG_EXPR(NM_dense_display(C3ref->dense, M9->size0, M9->size1, M9->size0));
  double err = dense_comparison(C7->dense, C7->size0, C7->size1, C3ref->dense);

  NM_free(C7);
  NM_free(M9);
  NM_free(C3ref);
  if (err < tol) {
    info = 0;
  }

  if (info == 0)
    printf(
        "Step 6 ( C = alpha*A*B + beta*C, double* storage, square matrix, empty column of "
        "blocks ) ok ...\n");
  else {
    printf(
        "Step 6 ( C = alpha*A*B + beta*C, double* storage, square matrix, empty column of "
        "blocks) failed ...\n");
  }
  return info;
}

static int SBM_gemm_without_allocation_test_6(NumericsMatrix** MM, double alpha, double beta) {
  printf("\n == Numerics tests: SBM_gemm_without_allocation_test 6 == \n");
  printf("Starts SBM_gemm_without_allocation_test for alpha = %e and beta=%e\n", alpha, beta);

  NumericsMatrix* M1 = MM[0];
  NumericsMatrix* M2 = MM[1];
  NumericsMatrix* M3 = MM[2];
  NumericsMatrix* M4 = MM[3];

  int info = -1;

  double tol = 1e-14;

  /* /\**********************************************************************\/ */
  /* /\* C = alpha*A*B + beta*C, SBM storage, empty column of blocks        *\/ */
  /* /\**********************************************************************\/ */

  NumericsMatrix* M10 = test_matrix_10();
  NumericsMatrix* M9 = test_matrix_9();

  DEBUG_EXPR(NM_display(M10););

  NumericsMatrix* C8 = NM_create(NM_SPARSE_BLOCK, M10->size0, M10->size1);
  /* This step is not necessary for NM_gemm but conveniently creates a zero matrix with the
   * right structure */
  SBM_free(C8->sparse_block, SBM_FREE_ALL);
  C8->sparse_block = SBM_zero_matrix_for_multiply(M10->sparse_block, M10->sparse_block);

  add_initial_value_square_2(C8);

  CHECK_RETURN(NM_gemm(alpha, M10, M10, beta, C8) == NUMERICS_OK);

  NumericsMatrix* C3ref =
      NM_create_with_data(NM_DENSE, M9->size0, M9->size1,
                          calloc((size_t)(M9->size0) * (M9->size1), sizeof(double)));
  add_initial_value_square_2(C3ref);
  /* gemm by hand */
  dense_gemm_by_hand(alpha, M9->dense, M9->dense, M9->size0, M9->size1, M9->size0, beta,
                     C3ref->dense);
  dense_gemm_by_hand(alpha, M9->dense, M9->dense, M9->size0, M9->size1, M9->size0, beta,
                     C3ref->dense);

  SBM_gemm_without_allocation(alpha, M10->sparse_block, M10->sparse_block, beta,
                              C8->sparse_block);

  DEBUG_EXPR(NM_display(C8));
  DEBUG_EXPR(NM_dense_display(C3ref->dense, M10->size0, M10->size1, M10->size0));

  info = NM_dense_equal(C8, C3ref->dense, tol);

  NM_free(C8);
  NM_free(M9);
  NM_free(M10);
  NM_free(C3ref);
  if (info == 0)
    printf(
        "Step 7 ( C = alpha*A*B + beta*C, NM_SPARSE_BLOCK storage,  empty column of blocks) "
        "ok ...\n");
  else {
    printf(
        "Step 7 ( C = alpha*A*B + beta*C, NM_SPARSE_BLOCK storage,  empty column of blocks) "
        "failed ...\n");
  }
  return info;
}

static int SBM_gemm_without_allocation_test_7(NumericsMatrix** MM, double alpha, double beta) {
  printf("\n == Numerics tests: SBM_gemm_without_allocation_test 7 == \n");
  printf("Starts SBM_gemm_without_allocation_test for alpha = %e and beta=%e\n", alpha, beta);

  int info = -1;

  double tol = 1e-14;

  /* /\************************************************************************************\/
   */
  /* /\* C = alpha*A*B + beta*C, SBM storage, empty column of blocks, extra blocks       *\/
   */
  /* /\************************************************************************************\/
   */

  NumericsMatrix* C20 = test_matrix_20();
  NumericsMatrix* M10 = test_matrix_10();
  NumericsMatrix* M9 = test_matrix_9();

  DEBUG_EXPR(NM_display(C20););

  add_initial_value_square_2(C20);

  CHECK_RETURN(NM_gemm(alpha, M10, M10, beta, C20) == NUMERICS_OK);

  SBM_gemm_without_allocation(alpha, M10->sparse_block, M10->sparse_block, beta,
                              C20->sparse_block);

  DEBUG_EXPR(NM_display(C20));
  DEBUG_EXPR(NM_dense_display(C3ref->dense, M10->size0, M10->size1, M10->size0));
  NumericsMatrix* C3ref =
      NM_create_with_data(NM_DENSE, M9->size0, M9->size1,
                          calloc((size_t)(M9->size0) * (M9->size1), sizeof(double)));
  add_initial_value_square_2(C3ref);
  /* gemm by hand */
  dense_gemm_by_hand(alpha, M9->dense, M9->dense, M9->size0, M9->size1, M9->size0, beta,
                     C3ref->dense);
  dense_gemm_by_hand(alpha, M9->dense, M9->dense, M9->size0, M9->size1, M9->size0, beta,
                     C3ref->dense);

  info = NM_dense_equal(C20, C3ref->dense, tol);
  NM_free(C20);
  NM_free(M10);
  NM_free(C3ref);
  NM_free(M9);
  if (info == 0)
    printf(
        "Step 8 ( C = alpha*A*B + beta*C, NM_SPARSE_BLOCK storage,  empty column of blocks, "
        "extra blocks) ok ...\n");
  else {
    printf(
        "Step 8 ( C = alpha*A*B + beta*C, NM_SPARSE_BLOCK storage,  empty column of blocks, "
        "extra blocks) failed ...\n");
  }

  return info;
}

int SBM_gemm_without_allocation_all(void) {
  printf("========= Starts Numerics tests for SBM_gemm_without_allocation ========= \n");

  int i, nmm = 4;
  NumericsMatrix** NMM = (NumericsMatrix**)malloc(nmm * sizeof(NumericsMatrix*));

  int info = test_build_first_4_NM(NMM);
  if (info != 0) {
    printf("Construction failed ...\n");
    return info;
  }
  printf("Construction ok ...\n");

  typedef int (*func_t)(NumericsMatrix**, double, double);
  func_t funcs[] = {SBM_gemm_without_allocation_test_1, SBM_gemm_without_allocation_test_2,
                    SBM_gemm_without_allocation_test_3, SBM_gemm_without_allocation_test_4,
                    SBM_gemm_without_allocation_test_5, SBM_gemm_without_allocation_test_6,
                    SBM_gemm_without_allocation_test_7};

  // The pairs of parameters to be tested
  double params[][2] = {{1., 0.}, {1., 1.}, {0., 1.}, {0.5, 0.5}};
  int nb_params = sizeof(params) / sizeof(params[0]);
  int nb_funcs = sizeof(funcs) / sizeof(funcs[0]);

  for (int i = 0; i < nb_params; i++) {
    double x = params[i][0];
    double y = params[i][1];

    for (int j = 0; j < nb_funcs; j++) {
      info = funcs[j](NMM, x, y);
      if (info != 0) {
        printf("End of ProdNumericsMatrix : unsucessfull\n");
        goto clean_mem;
      }
    }
  }
  printf("End of Numerics tests for SBM_gemm_without_allocation : Sucessfull ...\n");

  /* free memory */
clean_mem:
  for (i = 0; i < nmm; i++) {
    NM_free(NMM[i]);
  }

  free(NMM);

  printf("========= End Numerics tests for NumericsMatrix ========= \n");
  return info;
}

static int SBM_multiply_test1(double tol) {
  int info = 0;

  FILE* file = fopen("data/SBM1.dat", "r");
  SparseBlockStructuredMatrix* M = SBM_new_from_file(file);
  fclose(file);
  DEBUG_EXPR(SBM_print(M););

  SparseBlockStructuredMatrix* C = SBM_multiply(M, M);
  DEBUG_EXPR(SBM_print(C););

  int n = M->blocksize0[M->blocknumber0 - 1];
  int m = M->blocksize1[M->blocknumber1 - 1];
  int nm = n * m;

  double* M_dense = (double*)malloc(nm * sizeof(double));
  SBM_to_dense(M, M_dense);

  double* C_dense = (double*)malloc(nm * sizeof(double));

  double beta = 0.0;
  double alpha = 1.0;
  cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, n, m, n, alpha, M_dense, n, M_dense,
              n, beta, C_dense, n);

  DEBUG_EXPR(NM_dense_display(C_dense, n, m, n););

  info = SBM_dense_equal(C, C_dense, tol);

  free(M_dense);
  free(C_dense);

  SBM_free(M, SBM_FREE_ALL);
  SBM_free(C, SBM_FREE_ALL);
  return info;
}

static int SBM_multiply_test2(double tol) {
  printf("========= Starts SBM tests SBM_multiply_test2 ========= \n");
  int info = 0;
  NumericsMatrix* M2 = test_matrix_2();
  SparseBlockStructuredMatrix* SBM2 = M2->sparse_block;
  DEBUG_EXPR(SBM_print(SBM2););

  NumericsMatrix* M10 = test_matrix_10();
  SparseBlockStructuredMatrix* SBM10 = M10->sparse_block;
  DEBUG_EXPR(SBM_print(SBM10););

  SparseBlockStructuredMatrix* C2 = SBM_multiply(SBM2, SBM10);
  DEBUG_EXPR(SBM_print(C2););

  SparseBlockStructuredMatrix* C3 = SBM_multiply(SBM10, SBM2);
  DEBUG_EXPR(SBM_print(C3););

  int n = M2->size0;
  int m = M2->size1;
  int nm = n * m;
  double* M2_dense = (double*)malloc(nm * sizeof(double));
  double* M10_dense = (double*)malloc(nm * sizeof(double));
  SBM_to_dense(SBM2, M2_dense);
  SBM_to_dense(SBM10, M10_dense);

  double* C2_dense = (double*)malloc(nm * sizeof(double));

  double beta = 0.0;
  double alpha = 1.0;
  cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, n, m, n, alpha, M2_dense, n,
              M10_dense, n, beta, C2_dense, n);

  DEBUG_EXPR(NM_dense_display(C2_dense, n, m, n););

  info = SBM_dense_equal(C2, C2_dense, tol);
  if (info == 1) return info;

  double* C3_dense = (double*)malloc(nm * sizeof(double));
  cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, n, m, n, alpha, M10_dense, n,
              M2_dense, n, beta, C3_dense, n);

  DEBUG_EXPR(NM_dense_display(C3_dense, n, m, n););

  DEBUG_EXPR(NM_dense_display(C3_dense, n, m, n));

  info = SBM_dense_equal(C3, C3_dense, tol);
  if (info == 1) return info;

  NM_free(M2);
  NM_free(M10);
  SBM_free(C2, SBM_FREE_ALL);
  SBM_free(C3, SBM_FREE_ALL);
  free(C2_dense);
  free(C3_dense);
  free(M2_dense);
  free(M10_dense);

  return info;
}
static int SBM_multiply_test3(double tol) {
  printf("========= Starts SBM tests SBM_multiply_test3  ========= \n");
  int info = 0;
  NumericsMatrix* M2 = test_matrix_2();
  SparseBlockStructuredMatrix* SBM2 = M2->sparse_block;
  DEBUG_EXPR(SBM_print(SBM2););

  NumericsMatrix* M4 = test_matrix_4();
  SparseBlockStructuredMatrix* SBM4 = M4->sparse_block;
  DEBUG_EXPR(SBM_print(SBM4););

  SparseBlockStructuredMatrix* C2 = SBM_multiply(SBM2, SBM4);
  DEBUG_EXPR(SBM_print(C2););

  int n = M2->size0;

  int m = M4->size1;

  double* M2_dense = (double*)malloc(n * n * sizeof(double));
  double* M4_dense = (double*)malloc(n * m * sizeof(double));
  SBM_to_dense(SBM2, M2_dense);
  SBM_to_dense(SBM4, M4_dense);

  double* C2_dense = (double*)malloc(n * m * sizeof(double));

  double beta = 0.0;
  double alpha = 1.0;
  cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, n, m, n, alpha, M2_dense, n, M4_dense,
              n, beta, C2_dense, n);

  DEBUG_EXPR(NM_dense_display(C2_dense, n, m, n););

  info = SBM_dense_equal(C2, C2_dense, tol);

  NM_free(M2);
  NM_free(M4);
  SBM_free(C2, SBM_FREE_ALL);
  free(C2_dense);
  free(M2_dense);
  free(M4_dense);

  return info;
}
int SBM_multiply_test_all(void) {
  int info = 0;
  double tol = 1e-14;

  printf("========= Starts SBM tests SBM_multiply ========= \n");

  info = SBM_multiply_test1(tol);
  if (info == 1) {
    printf("========= Ends SBM tests SBM_multiply  :  Unsuccessfull ========= \n");
    return info;
  }
  info = SBM_multiply_test2(tol);
  if (info == 1) {
    printf("========= Ends SBM tests SBM_multiply  :  Unsuccessfull ========= \n");
    return info;
  }
  info = SBM_multiply_test3(tol);
  if (info == 1) {
    printf("========= Ends SBM tests SBM_multiply  :  Unsuccessfull ========= \n");
    return info;
  }

  printf("========= Ends SBM tests SBM_multiply  :  successfull ========= \n");
  return info;
}

int test_SBM_row_permutation_all(void) {
  printf("========= Starts SBM tests 2 for SBM ========= \n");
  FILE* file = fopen("data/SBM1.dat", "r");
  SparseBlockStructuredMatrix* M = SBM_new_from_file(file);
  fclose(file);
  /*alloc enough memory */
  int res = test_SBM_row_permutation(M);
  SBM_free(M, SBM_FREE_ALL);

  if (res) {
    printf("========= Failed SBM tests 2 for SBM  ========= \n");
    return 1;
  }

  file = fopen("data/SBM2.dat", "r");
  SparseBlockStructuredMatrix* M2 = SBM_new_from_file(file);
  fclose(file);
  res = test_SBM_row_permutation(M2);
  SBM_free(M2, SBM_FREE_ALL);

  if (res) {
    printf("========= Failed SBM tests 2 for SBM  ========= \n");
    return 1;
  }
  printf("\n========= Succed SBM tests 2 for SBM  ========= \n");
  return 0;
}

int test_SBM_row_to_dense_all(void) {
  printf("========= Starts SBM tests 1 for SBM ========= \n");

  FILE* file = fopen("data/SBM1.dat", "r");
  SparseBlockStructuredMatrix* M = SBM_new_from_file(file);
  fclose(file);
  /*alloc enough memory */
  int res = test_SBM_row_to_dense(M);
  if (res) {
    printf("========= Failed SBM tests 1 for SBM  ========= \n");
    return 1;
  }

  SBM_free(M, SBM_FREE_ALL);

  file = fopen("data/SBM2.dat", "r");
  SparseBlockStructuredMatrix* M2 = SBM_new_from_file(file);
  fclose(file);
  res = test_SBM_row_to_dense(M2);
  if (res) {
    printf("========= Failed SBM tests 1 for SBM  ========= \n");
    return 1;
  }
  SBM_free(M2, SBM_FREE_ALL);
  printf("\n========= Succeeded SBM tests 1 for SBM  ========= \n");
  return 0;
}

int SBM_to_dense_all(void) {
  int res;
  printf("========= Starts SBM tests 4 for SBM ========= \n");

  FILE* file = fopen("data/SBM2.dat", "r");
  SparseBlockStructuredMatrix* M = SBM_new_from_file(file);
  SBM_print(M);
  fclose(file);
  /*alloc enough memory */
  CSparseMatrix sparseMat;
  res = SBM_to_sparse_init_memory(M, &sparseMat);
  if (res) {
    printf("========= Failed SBM tests 4 for SBM  ========= \n");
    return 1;
  }

  res = SBM_to_sparse(M, &sparseMat);
  if (res) {
    printf("========= Failed SBM tests 4 for SBM  ========= \n");
    return 1;
  }
  cs_print(&sparseMat, 1);
  CSparseMatrix_spfree_on_stack(&sparseMat);

  int n = M->blocksize0[M->blocknumber0 - 1];
  int m = M->blocksize1[M->blocknumber1 - 1];
  double* denseMat = (double*)malloc(n * m * sizeof(double));
  SBM_to_dense(M, denseMat);
  if (res) {
    printf("========= Failed SBM tests 4 for SBM  ========= \n");
    return 1;
  }
  printf("[");
  for (int i = 0; i < n * m; i++) {
    printf("%lf ", denseMat[i]);
    if ((i + 1) % m == 0) printf("\n");
  }
  printf("]");
  printf("\n (warning: column-major) \n");

  free(denseMat);
  SBM_free(M, SBM_FREE_ALL);
  printf("\n========= Succed SBM tests 4 for SBM  ========= \n");
  return 0;
}

int SBM_to_sparse_all(void) {
  int res;
  printf("========= Starts SBM tests 4 for SBM ========= \n");
  FILE* file = fopen("data/SBM2.dat", "r");
  SparseBlockStructuredMatrix* M = SBM_new_from_file(file);
  SBM_print(M);
  fclose(file);
  /*alloc enough memory */
  CSparseMatrix sparseMat;
  res = SBM_to_sparse_init_memory(M, &sparseMat);
  if (res) {
    printf("========= Failed SBM tests 4 for SBM  ========= \n");
    return 1;
  }

  res = SBM_to_sparse(M, &sparseMat);
  if (res) {
    printf("========= Failed SBM tests 4 for SBM  ========= \n");
    return 1;
  }
  cs_print(&sparseMat, 1);
  CSparseMatrix_spfree_on_stack(&sparseMat);

  int n = M->blocksize0[M->blocknumber0 - 1];
  int m = M->blocksize1[M->blocknumber1 - 1];
  double* denseMat = (double*)malloc(n * m * sizeof(double));
  SBM_to_dense(M, denseMat);

  printf("[");
  for (int i = 0; i < n * m; i++) {
    printf("%lf ", denseMat[i]);
    if ((i + 1) % m == 0) printf("\n");
  }
  printf("]");
  printf("\n (warning: column-major) \n");

  free(denseMat);
  SBM_free(M, SBM_FREE_ALL);
  printf("\n========= Succed SBM tests 4 for SBM  ========= \n");
  return 0;
}

static void add_initial_value_square_1a(NumericsMatrix* M) {
  int i = 0, j = 0;
  for (i = 0; i < 4; i++) {
    for (j = 0; j < 4; j++) NM_entry(M, i, j, 1.0);
  }
  for (i = 0; i < 4; i++) {
    for (j = 4; j < 6; j++) NM_entry(M, i, j, 2.0);
  }
  for (i = 4; i < 6; i++) {
    for (j = 4; j < 6; j++) NM_entry(M, i, j, 3.0);
  }
  for (i = 4; i < 6; i++) {
    for (j = 6; j < 8; j++) NM_entry(M, i, j, 4.0);
  }
  for (i = 6; i < 8; i++) {
    for (j = 0; j < 4; j++) NM_entry(M, i, j, 5.0);
  }
  for (i = 6; i < 8; i++) {
    for (j = 6; j < 8; j++) NM_entry(M, i, j, 6.0);
  }
}
static void add_initial_value_square_SBM_1(SparseBlockStructuredMatrix* M) {
  for (int i = 0; i < 4; i++) {
    for (int j = 0; j < 4; j++) CHECK_RETURN(SBM_entry(M, i, j, 1.0));
  }
  for (int i = 0; i < 4; i++) {
    for (int j = 4; j < 6; j++) CHECK_RETURN(SBM_entry(M, i, j, 2.0));
  }
  for (int i = 4; i < 6; i++) {
    for (int j = 4; j < 6; j++) SBM_entry(M, i, j, 3.0);
  }
  for (int i = 4; i < 6; i++) {
    for (int j = 6; j < 8; j++) SBM_entry(M, i, j, 4.0);
  }
  for (int i = 6; i < 8; i++) {
    for (int j = 0; j < 4; j++) SBM_entry(M, i, j, 5.0);
  }
  for (int i = 6; i < 8; i++) {
    for (int j = 6; j < 8; j++) SBM_entry(M, i, j, 6.0);
  }
}

static int SBM_entry_test1(double tol) {
  int info = 0;

  NumericsMatrix* M2 = test_matrix_2();

  NumericsMatrix* C =
      NM_create_with_data(NM_DENSE, M2->size0, M2->size1,
                          calloc((size_t)(M2->size0) * (M2->size1), sizeof(double)));
  add_initial_value_square_1a(C);

  NumericsMatrix* C2 = NM_create(NM_SPARSE_BLOCK, M2->size0, M2->size1);
  SBM_free(C2->sparse_block, SBM_FREE_ALL);
  C2->sparse_block = SBM_zero_matrix_for_multiply(M2->sparse_block, M2->sparse_block);
  add_initial_value_square_SBM_1(C2->sparse_block);

  DEBUG_EXPR(NM_display(C));
  DEBUG_EXPR(NM_display(C2));
  info = NM_dense_equal(C2, C->dense, tol);
  NM_free(M2);
  NM_free(C2);
  NM_free(C);
  return info;
}

static int SBM_entry_test2(double tol) {
  NumericsMatrix* M2 = test_matrix_2();

  /* CHECK_RETURN(SBM_entry(M2->sparse_block,0,8,1.0)); */
  /* CHECK_RETURN(SBM_entry(M2->sparse_block,8,0,1.0)); */
  /* CHECK_RETURN(SBM_entry(M2->sparse_block,0,7,1.0)); */
  bool res = SBM_entry(M2->sparse_block, 0, 8, 1.0);
  if (res) {  // res must be false, only 8 rows in the matrix.
    NM_free(M2);
    return 1;
  }
  res = SBM_entry(M2->sparse_block, 8, 0, 1.0);
  if (res) {  // res must be false, only 8 cols in the matrix.
    NM_free(M2);
    return 1;
  }
  res = SBM_entry(M2->sparse_block, 0, 7, 1.0);
  if (res) {  // res must be false, (0,7) corresponds to a null-block
    NM_free(M2);
    return 1;
  }

  res = SBM_entry(M2->sparse_block, 0, 2, 1.0);
  NM_free(M2);
  if (!res) return 1;

  return 0;
}

int SBM_entry_all(void) {
  double tol = 1e-14;

  printf("========= Starts SBM tests SBM_entry  ========= \n");

  int info = SBM_entry_test1(tol);
  if (info == 1) {
    printf("========= Ends SBM tests SBM_entry (1) :  Unsuccessfull ========= \n");
    return info;
  }
  info = SBM_entry_test2(tol);
  if (info == 1) {
    printf("========= Ends SBM tests SBM_entry (2) :  Unsuccessfull ========= \n");
    return info;
  }
  printf("========= Ends SBM tests SBM_entry  :  successfull ========= \n");

  return info;
}

/* SBM_nnz: the stored elements, i.e. the nzmax of the sparse conversion */
static int SBM_nnz_test(void) {
  int info = 0;
  const char* files[2] = {"data/SBM1.dat", "data/SBM2.dat"};
  for (int f = 0; f < 2; f++) {
    FILE* file = fopen(files[f], "r");
    SparseBlockStructuredMatrix* M = SBM_new_from_file(file);
    fclose(file);
    CSparseMatrix sparseMat;
    if (SBM_to_sparse_init_memory(M, &sparseMat)) return 1;
    const size_t nnz = SBM_nnz(M);
    printf("SBM_nnz_test %s: SBM_nnz = %zu, nzmax = %ld\n", files[f], nnz,
           (long)sparseMat.nzmax);
    if (nnz != (size_t)sparseMat.nzmax || nnz == 0) info = 1;
    CSparseMatrix_spfree_on_stack(&sparseMat);
    SBM_free(M, SBM_FREE_ALL);
  }
  return info;
}

int main() {
  int info = SBM_add_test_all();

  info += SBM_nnz_test();

  info += SBM_entry_all();

  // info += SBM_to_dense_all();

  // info += SBM_to_sparse_all();

  // info += SBM_multiply_test_all();

  // info += SBM_gemm_without_allocation_all();

  // info += test_SBM_row_to_dense_all();

  // info += test_SBM_column_permutation_all();

  // info += test_SBM_row_permutation_all();

  // info += SBM_extract_component_3x3_all();

  return info;
}
