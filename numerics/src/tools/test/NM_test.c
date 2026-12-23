// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*
  Tests functions for NumericsMatrix structure

 */

#include <assert.h>  // for assert
#include <float.h>   // for DBL_EPSILON
#include <math.h>    // for fabs
#include <stdint.h>  // for SIZE_MAX
#include <stdio.h>   // for printf, fclose, fopen, NULL
#include <stdlib.h>  // for free, malloc, calloc
#include <string.h>  // for strcmp

#include "NumericsFwd.h"           // for NumericsMatrix, SparseBlockS...
#include "NumericsMatrix.h"        // for NumericsMatrix, NM_clear, NM_...
#include "NumericsSparseMatrix.h"  // for NumericsSparseMatrix, NSM_TR...
#include "NumericsVector.h"        // for NV_equal
#include "NumericsVerbose.h"
#include "SiconosBlas.h"                 // for cblas_ddot, cblas_dgemv, cbl...
#include "SparseBlockMatrix.h"           // for SBM_zero_matrix_for_multiply
#include "graph.h"                       //
#include "numericsMatrixTestFunction.h"  // for test_build_first_4_NM, NM_de...
#include "numerics_errors.h"
#include "numerics_verbose.h"  // for numerics_error
#include "sanitizer.h"         // for MSAN_INIT_VAR
#include "siconos_debug.h"     // for DEBUG_EXPR, DEBUG_PRINTF
#ifdef WITH_MUMPS
#include "NM_MUMPS.h"
#endif

#ifndef SIZE_MAX
#ifdef __SIZE_MAX__
#define SIZE_MAX __SIZE_MAX__
#else
#define SIZE_MAX std::numeric_limits<size_t>::max()
#endif
#endif
static int NM_read_write_test(void) {
  printf("========= Starts Numerics tests for NumericsMatrix ========= \n");

  int i, nmm = 4;
  NumericsMatrix** NMM = (NumericsMatrix**)malloc(nmm * sizeof(NumericsMatrix*));
  NumericsMatrix** Mread = (NumericsMatrix**)malloc(nmm * sizeof(NumericsMatrix*));

  int info = test_build_first_4_NM(NMM);

  if (info != 0) {
    printf("Construction failed ...\n");
    goto free;
  }
  printf("Construction ok ...\n");

  /* Test of various I/O functions */

  for (i = 0; i < nmm; i++) {
    printf("test on NMM[%i]\n", i);

    NM_display(NMM[i]);
    {
      int nm_info = NM_display_row_by_row(NMM[i]);
      if (nm_info != NUMERICS_OK) return nm_info;
    }
    FILE* foutput = fopen("testprintInfile.dat", "w");
    {
      int nm_info = NM_write_in_file(NMM[i], foutput);
      if (nm_info != NUMERICS_OK) return nm_info;
    }
    fclose(foutput);
    FILE* finput = fopen("testprintInfile.dat", "r");
    {
      int nm_info = NM_read_in_file(NMM[i], finput);
      if (nm_info != NUMERICS_OK) return nm_info;
    }
    fclose(finput);

    FILE* finput2 = fopen("testprintInfile.dat", "r");
    Mread[i] = NM_new_from_file(finput2);
    fclose(finput2);

    char filename[50] = "testprintInfileName.dat";
    NM_write_in_filename(NMM[i], filename);
    NM_read_in_filename(NMM[i], filename);
    printf("end of test on NMM[%i]\n", i);
  }
  for (i = 0; i < nmm; i++, i++) {
    FILE* foutput2 = fopen("testprintInfileForScilab.dat", "w");
    NM_write_in_file_scilab(NMM[i], foutput2);
    fclose(foutput2);
  }

  /* free memory */
free:
  for (i = 0; i < nmm; i++) {
    NM_free(NMM[i]);
    NM_free(Mread[i]);
  }

  free(NMM);
  free(Mread);

  printf("========= End Numerics tests for NumericsMatrix ========= \n");
  return info;
}

static int NM_add_to_diag3_test(NumericsMatrix* M, double alpha) {
  printf("\n == Numerics tests: NM_add_to_diag3(...) == \n");
  printf("Starts NM_add_to_diag3_test for alpha = %e\n", alpha);

  int info = -1;

  /***********************************************************/
  /* C = C + alpha +I NM_SPARSE_BLOCK storage, square matrix  */
  /***********************************************************/
  int n = M->size0;
  int m = M->size1;
  NumericsMatrix* C1 = NM_copy(M);

  NumericsMatrix* Cref = NM_create_with_data(NM_DENSE, n, m, calloc(n * m, sizeof(double)));
  SBM_to_dense(M->sparse_block, Cref->dense);

  CHECK_RETURN(NM_add_to_diag3(C1, alpha) == NUMERICS_OK);
  DEBUG_EXPR(NM_display(C1););

  double* Id = (double*)calloc(n * m, sizeof(double));
  for (int i = 0; i < n; i++) {
    Id[i + i * n] = 1.0;
  }

  NV_axpy(n * m, alpha, Id, Cref->dense);
  DEBUG_EXPR(NM_display(Cref););
  info = NM_dense_equal(C1, Cref->dense, 1e-14);
  NM_free(C1);
  if (info == 0)
    printf("Step 0 ( C = C + alpha*I,  NM_SPARSE_BLOCK storage, square matrix) ok ...\n");
  else {
    printf("Step 0 (C = C + alpha*I, NM_SPARSE_BLOCK storage, square matrix) failed ...\n");
  }

  /***********************************************************/
  /* C = C + alpha +I NM_SPARSE storage, square matrix  */
  /***********************************************************/
  NumericsMatrix* C2 = NM_copy_to_sparse(M, 1e-16);
  CHECK_RETURN(NM_add_to_diag3(C2, alpha) == NUMERICS_OK);

  info = NM_dense_equal(C2, Cref->dense, 1e-14);

  if (info == 0)
    printf("Step 1 ( C = C + alpha*I,  NM_SPARSE storage, square matrix) ok ...\n");
  else {
    printf("Step 1 (C = C + alpha*I, NM_SPARSE storage, square matrix) failed ...\n");
  }

  NM_free(C2);
  free(Id);
  NM_free(Cref);

  return info;
}

static int NM_add_to_diag3_test_all(void) {
  printf("========= Starts Numerics tests for NM_add_to_diag3 ========= \n");

  FILE* file = fopen("data/SBM1.dat", "r");
  SparseBlockStructuredMatrix* SBM = SBM_new_from_file(file);
  fclose(file);

  NumericsMatrix* M =
      NM_create_with_data(NM_SPARSE_BLOCK, SBM->blocksize0[SBM->blocknumber0 - 1],
                          SBM->blocksize1[SBM->blocknumber1 - 1], SBM);

  int info = NM_add_to_diag3_test(M, 1.0);
  NM_free(M);
  if (info != 0) {
    printf("End of  : Numerics tests for NM_add_to_diag3unsucessfull\n");
  } else {
    printf("End of Numerics tests for NM_add_to_diag3 ...\n");
  }
  return info;
}

int triplet_to_dense(void);
int csc_to_dense(void);

int triplet_to_dense(void) {
  int info = 1;
  NumericsMatrix* A;
  const char* filename = "./data/NSM_triplet_162x162.dat";
  A = NM_create_from_filename(filename);
  /* NM_display(A); */

  NumericsMatrix* B = NM_create_with_data(
      NM_DENSE, A->size0, A->size1, calloc((size_t)(A->size0) * (A->size1), sizeof(double)));

  info = NM_to_dense(A, B);
  if (info != 0) {
    NM_free(A);
    NM_free(B);
    return numerics_error("triplet_to_dense", "conversion error.");
  }
  /* NM_display(B); */

  bool res = NM_equal(A, B);
  NM_free(A);
  NM_free(B);
  return !res;
}

int csc_to_dense(void) {
  int info = 1;
  NumericsMatrix* A;
  /* char * filename =  "./data/NSM_triplet_162x162.dat"; */
  /* A = NM_create_from_filename(filename);   */
  /* /\* NM_display(A); *\/ */
  /* CSparseMatrix* A_csc = NM_csc(A); */
  /* NumericsSparseMatrix * C_NSM =  numericsSparseMatrix_new(); */
  /* C_NSM->csc = A_csc ; */
  /* C_NSM->origin= NS_CSC; */
  /* NumericsMatrix*  A_CSC  = NM_create_with_data(NM_SPARSE, A->size0, A->size1,
   * (void*)C_NSM); */
  /* NM_display(A_CSC); */
  /* NM_write_in_filename(A_CSC, "./data/NSM_csc_162x162.dat"); */

  const char* filename = "./data/NSM_csc_162x162.dat";
  A = NM_new_from_filename(filename);
  /* NM_display(A); */

  NumericsMatrix* B = NM_create_with_data(
      NM_DENSE, A->size0, A->size1, calloc((size_t)(A->size0) * (A->size1), sizeof(double)));
  info = NM_to_dense(A, B);
  if (info != 0) {
    NM_free(A);
    NM_free(B);
    return numerics_error("csc_to_dense", "conversion error.\n");
  }
  /* NM_display(B);   */
  bool res = NM_equal(A, B);
  NM_free(A);
  NM_free(B);
  return !res;
}

static int to_dense_test(void) {
  int info = triplet_to_dense();
  printf("triplet_to_dense() :  info = %i\n", info);
  info += csc_to_dense();
  printf("csc_to_dense() :  info = %i\n", info);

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
  for (int i = 0; i < 4; i++) {
    for (int j = 0; j < 4; j++) NM_entry(M, i, j, 1.0 + i + j);
  }
  for (int i = 6; i < 8; i++) {
    for (int j = 0; j < 4; j++) NM_entry(M, i, j, 5.0 + i + j);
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

static int NM_gemm_test_1(NumericsMatrix** MM, double alpha, double beta) {
  printf("\n == Numerics tests: NM_gemm(NumericsMatrix,NumericsMatrix) == \n");
  printf("Starts NM_gemm_test for alpha = %e and beta=%e\n", alpha, beta);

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

  NumericsMatrix* Cref =
      NM_create_with_data(NM_DENSE, M1->size0, M1->size1,
                          calloc((size_t)(M1->size0) * (M1->size1), sizeof(double)));
  add_initial_value_square_1(Cref);
  /* gemm by hand */
  dense_gemm_by_hand(alpha, M1->dense, M1->dense, M1->size0, M1->size1, M1->size0, beta,
                     Cref->dense);
  double err = dense_comparison(C.dense, C.size0, C.size1, Cref->dense);
  NM_clear(&C);

  if (err < tol) {
    info = 0;
  }

  if (info == 0)
    printf("Step 0 ( C = alpha*A*B + beta*C, double* storage, square matrix ) ok ...\n");
  else {
    printf("Step 0 ( C = alpha*A*B + beta*C, double* storage, square matrix) failed ...\n");
  }
  NM_free(Cref);
  return info;
}

static int NM_gemm_test_2(NumericsMatrix** MM, double alpha, double beta) {
  printf("\n == Numerics tests: NM_gemm(NumericsMatrix,NumericsMatrix) == \n");
  printf("Starts NM_gemm_test for alpha = %e and beta=%e\n", alpha, beta);

  NumericsMatrix* M1 = MM[0];
  NumericsMatrix* M3 = MM[2];

  int info = -1;
  double tol = 1e-14;

  /***********************************************************/
  /* C = alpha*A*B + beta*C, double* storage, non square     */
  /***********************************************************/

  NumericsMatrix C2;
  NM_null(&C2);

  C2.storageType = 0;
  C2.size0 = M1->size0;
  C2.size1 = M3->size1;
  C2.dense = (double*)calloc(C2.size0 * C2.size1, sizeof(double));
  MSAN_INIT_VAR(C2.dense, C2.size0 * C2.size1);
  add_initial_value_rectangle_1(&C2);

  CHECK_RETURN(NM_gemm(alpha, M1, M3, beta, &C2) == NUMERICS_OK);

  NumericsMatrix* C2ref =
      NM_create_with_data(NM_DENSE, M1->size0, M3->size1,
                          calloc((size_t)(M1->size0) * (M3->size1), sizeof(double)));
  add_initial_value_rectangle_1(C2ref);

  dense_gemm_by_hand(alpha, M1->dense, M3->dense, M1->size0, M3->size1, M1->size1, beta,
                     C2ref->dense);
  double err = dense_comparison(C2.dense, C2.size0, C2.size1, C2ref->dense);

  NM_clear(&C2);
  if (err < tol) {
    info = 0;
  }

  if (info == 0)
    printf("Step 1 ( C = alpha*A*B + beta*C, double* storage, non square) ok ...\n");
  else {
    printf("Step 1 ( C = alpha*A*B + beta*C, double* storage, non square) failed ...\n");
  }

  NM_free(C2ref);
  return info;
}

static int NM_gemm_test_3(NumericsMatrix** MM, double alpha, double beta) {
  printf("\n == Numerics tests: NM_gemm(NumericsMatrix,NumericsMatrix) == \n");
  printf("Starts NM_gemm_test for alpha = %e and beta=%e\n", alpha, beta);

  NumericsMatrix* M1 = MM[0];
  NumericsMatrix* M2 = MM[1];
  NumericsMatrix* M3 = MM[2];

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

  NumericsMatrix* Cref =
      NM_create_with_data(NM_DENSE, M1->size0, M1->size1,
                          calloc((size_t)(M1->size0) * (M1->size1), sizeof(double)));
  add_initial_value_square_1(Cref);
  /* gemm by hand */
  dense_gemm_by_hand(alpha, M1->dense, M1->dense, M1->size0, M1->size1, M1->size0, beta,
                     Cref->dense);

  CHECK_RETURN(NM_gemm(alpha, M2, M2, beta, &C3) == NUMERICS_OK);

  DEBUG_EXPR(NM_display(&C3));
  DEBUG_EXPR(NM_dense_display(Cref->dense, M2->size0, M2->size1, M2->size0));
  /*     Check if it is correct */

  /* C3 and CRef must have the same values.*/

  info = SBM_dense_equal(C3.sparse_block, Cref->dense, tol);
  NM_clear(&C3);

  if (info == 0)
    printf("Step 2 ( C = alpha*A*B + beta*C, SBM storage) ok ...\n");
  else {
    printf("Step 2 ( C = alpha*A*B + beta*C, SBM storage) failed ...\n");
  }
  NM_free(Cref);
  return info;
}

static int NM_gemm_test_4(NumericsMatrix** MM, double alpha, double beta) {
  printf("\n == Numerics tests: NM_gemm(NumericsMatrix,NumericsMatrix) == \n");
  printf("Starts NM_gemm_test for alpha = %e and beta=%e\n", alpha, beta);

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

  NumericsMatrix* C2ref =
      NM_create_with_data(NM_DENSE, M1->size0, M3->size1,
                          calloc((size_t)(M1->size0) * (M3->size1), sizeof(double)));
  add_initial_value_rectangle_1(C2ref);

  dense_gemm_by_hand(alpha, M1->dense, M3->dense, M1->size0, M3->size1, M1->size1, beta,
                     C2ref->dense);

  DEBUG_EXPR(NM_display(&C4));
  DEBUG_EXPR(NM_dense_display(C2ref->dense, M2->size0, M4->size1, M2->size0));
  /*     Check if it is correct */
  /* C4 and C2Ref must have the same values.*/

  info = SBM_dense_equal(C4.sparse_block, C2ref->dense, tol);

  NM_clear(&C4);
  NM_free(C2ref);
  if (info == 0)
    printf("Step 3 ( C = alpha*A*B + beta*C, SBM storage, non square) ok ...\n");
  else {
    printf("Step 3 ( C = alpha*A*B + beta*C, SBM storage, non square) failed ...\n");
  }

  return info;
}

static int NM_gemm_test_5(NumericsMatrix** MM, double alpha, double beta) {
  printf("\n == Numerics tests: NM_gemm(NumericsMatrix,NumericsMatrix) == \n");
  printf("Starts NM_gemm_test for alpha = %e and beta=%e\n", alpha, beta);

  NumericsMatrix* M1 = MM[0];
  NumericsMatrix* M2 = MM[1];

  int info = -1;
  double tol = 1e-14;

  /***********************************************************/
  /* C = alpha*A*B + beta*C, NM_SPARSE storage,   square     */
  /***********************************************************/

  NumericsMatrix* M5 = test_matrix_5();
  DEBUG_EXPR(NM_display(M5););
  assert(NM_equal(M5, M2));

  NumericsMatrix* C5 = NM_create(NM_SPARSE, M5->size0, M5->size1);
  NM_triplet_alloc(C5, 0);
  C5->sparse->origin = NSM_TRIPLET;
  add_initial_value_square_1(C5);

  CHECK_RETURN(NM_gemm(alpha, M5, M5, beta, C5) == NUMERICS_OK);

  NumericsMatrix* Cref =
      NM_create_with_data(NM_DENSE, M1->size0, M1->size1,
                          calloc((size_t)(M1->size0) * (M1->size1), sizeof(double)));
  add_initial_value_square_1(Cref);
  /* gemm by hand */
  dense_gemm_by_hand(alpha, M1->dense, M1->dense, M1->size0, M1->size1, M1->size0, beta,
                     Cref->dense);

  info = NM_dense_equal(C5, Cref->dense, tol);
  NM_free(Cref);

  NM_free(M5);
  NM_free(C5);

  if (info == 0)
    printf("Step 4 ( C = alpha*A*B + beta*C, NM_SPARSE storage, square) ok ...\n");
  else {
    printf("Step 4 ( C = alpha*A*B + beta*C, NM_SPARSE storage, square) failed ...\n");
  }
  return info;
}

static int NM_gemm_test_6(NumericsMatrix** MM, double alpha, double beta) {
  printf("\n == Numerics tests: NM_gemm(NumericsMatrix,NumericsMatrix) == \n");
  printf("Starts NM_gemm_test for alpha = %e and beta=%e\n", alpha, beta);

  NumericsMatrix* M1 = MM[0];
  NumericsMatrix* M2 = MM[1];
  NumericsMatrix* M3 = MM[2];
  NumericsMatrix* M4 = MM[3];

  int info = -1;
  double tol = 1e-14;

  /***********************************************************/
  /* C = alpha*A*B + beta*C, NM_SPARSE storage, non square  */
  /***********************************************************/

  NumericsMatrix* M6 = test_matrix_6();
  DEBUG_EXPR(NM_display(M6););
  assert(NM_equal(M6, M4));

  NumericsMatrix* C6 = NM_create(NM_SPARSE, M2->size0, M4->size1);
  NM_triplet_alloc(C6, 0);
  C6->sparse->origin = NSM_TRIPLET;
  add_initial_value_rectangle_1(C6);

  NumericsMatrix* C2ref =
      NM_create_with_data(NM_DENSE, M1->size0, M3->size1,
                          calloc((size_t)(M1->size0) * (M3->size1), sizeof(double)));
  add_initial_value_rectangle_1(C2ref);

  dense_gemm_by_hand(alpha, M1->dense, M3->dense, M1->size0, M3->size1, M1->size1, beta,
                     C2ref->dense);

  CHECK_RETURN(NM_gemm(alpha, M2, M4, beta, C6) == NUMERICS_OK);

  info = NM_dense_equal(C6, C2ref->dense, tol);
  NM_free(C2ref);

  NM_free(M6);
  NM_free(C6);

  if (info == 0)
    printf("Step 5 ( C = alpha*A*B + beta*C, NM_SPARSE storage, non square) ok ...\n");
  else {
    printf("Step 5 ( C = alpha*A*B + beta*C, NM_SPARSE storage, non square) failed ...\n");
  }
  return info;
}

static int NM_gemm_test_7(NumericsMatrix** MM, double alpha, double beta) {
  printf("\n == Numerics tests: NM_gemm(NumericsMatrix,NumericsMatrix) == \n");
  printf("Starts NM_gemm_test for alpha = %e and beta=%e\n", alpha, beta);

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
  NM_free(M9);

  double err = dense_comparison(C7->dense, C7->size0, C7->size1, C3ref->dense);
  NM_free(C7);

  if (err < tol) {
    info = 0;
  }
  NM_free(C3ref);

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

static int NM_gemm_test_8(NumericsMatrix** MM, double alpha, double beta) {
  printf("\n == Numerics tests: NM_gemm(NumericsMatrix,NumericsMatrix) == \n");
  printf("Starts NM_gemm_test for alpha = %e and beta=%e\n", alpha, beta);

  int info = -1;
  double tol = 1e-14;

  /* /\**********************************************************************\/ */
  /* /\* C = alpha*A*B + beta*C, SBM storage, empty column of blocks        *\/ */
  /* /\**********************************************************************\/ */

  NumericsMatrix* M10 = test_matrix_10();
  DEBUG_EXPR(NM_display(M10););

  NumericsMatrix* C8 = NM_create(NM_SPARSE_BLOCK, M10->size0, M10->size1);
  /* This step is not necessary for NM_gemm but conveniently creates a zero matrix with the
   * right structure */
  SBM_free(C8->sparse_block, SBM_FREE_ALL);
  C8->sparse_block = SBM_zero_matrix_for_multiply(M10->sparse_block, M10->sparse_block);

  add_initial_value_square_2(C8);

  CHECK_RETURN(NM_gemm(alpha, M10, M10, beta, C8) == NUMERICS_OK);

  NumericsMatrix* M9 = test_matrix_9();
  NumericsMatrix* C3ref =
      NM_create_with_data(NM_DENSE, M9->size0, M9->size1,
                          calloc((size_t)(M9->size0) * (M9->size1), sizeof(double)));
  add_initial_value_square_2(C3ref);
  /* gemm by hand */
  dense_gemm_by_hand(alpha, M9->dense, M9->dense, M9->size0, M9->size1, M9->size0, beta,
                     C3ref->dense);

  // DEBUG_EXPR(NM_display(C8));
  // DEBUG_EXPR(NM_dense_display(C3ref->dense, M10->size0, M10->size1, M10->size0));

  info = NM_dense_equal(C8, C3ref->dense, tol);
  NM_free(C8);
  NM_free(C3ref);
  NM_free(M9);
  NM_free(M10);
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

static int NM_gemm_test_9(NumericsMatrix** MM, double alpha, double beta) {
  printf("\n == Numerics tests: NM_gemm(NumericsMatrix,NumericsMatrix) == \n");
  printf("Starts NM_gemm_test for alpha = %e and beta=%e\n", alpha, beta);

  int info = -1;
  double tol = 1e-14;

  /* /\************************************************************************************\/
   */
  /* /\* C = alpha*A*B + beta*C, SBM storage, empty column of blocks, extra blocks       *\/ */
  /* /\************************************************************************************\/
   */

  NumericsMatrix* C20 = test_matrix_20();
  DEBUG_EXPR(NM_display(C20););

  add_initial_value_square_2(C20);
  NumericsMatrix* M10 = test_matrix_10();

  CHECK_RETURN(NM_gemm(alpha, M10, M10, beta, C20) == NUMERICS_OK);

  NumericsMatrix* M9 = test_matrix_9();
  NumericsMatrix* C3ref =
      NM_create_with_data(NM_DENSE, M9->size0, M9->size1,
                          calloc((size_t)(M9->size0) * (M9->size1), sizeof(double)));
  add_initial_value_square_2(C3ref);
  /* gemm by hand */
  dense_gemm_by_hand(alpha, M9->dense, M9->dense, M9->size0, M9->size1, M9->size0, beta,
                     C3ref->dense);

  DEBUG_EXPR(NM_display(C20));
  DEBUG_EXPR(NM_dense_display(C3ref->dense, M10->size0, M10->size1, M10->size0));

  info = NM_dense_equal(C20, C3ref->dense, tol);
  NM_free(C20);
  NM_free(M10);
  NM_free(M9);
  NM_free(C3ref);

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

static int gemm_square_triplet() {
  int size0 = 3;
  int size1 = 3;

  // product of triplet matrices into triplet matrix
  NumericsMatrix* A = NM_create(NM_SPARSE, size0, size1);
  NM_triplet_alloc(A, 0);
  A->sparse->origin = NSM_TRIPLET;
  NM_entry(A, 0, 0, 1);
  NM_entry(A, 0, 1, 2);
  NM_entry(A, 0, 2, 3);
  NM_entry(A, 1, 1, 2);
  NM_entry(A, 1, 2, 3);
  NM_display(A);

  NumericsMatrix* B = NM_create(NM_SPARSE, size0, size1);
  NM_triplet_alloc(B, 0);
  B->sparse->origin = NSM_TRIPLET;
  NM_entry(B, 0, 0, 1);
  NM_entry(B, 1, 1, 2);
  NM_entry(B, 2, 2, 3);
  NM_display(B);

  NumericsMatrix* C = NM_create(NM_SPARSE, size0, size1);
  NM_triplet_alloc(C, 0);
  C->sparse->origin = NSM_TRIPLET;

  double alpha = 1.0;
  double beta = 0.0;
  CHECK_RETURN(NM_gemm(alpha, A, B, beta, C) == NUMERICS_OK);

  A = NM_free(A);
  B = NM_free(B);
  NM_display(C);

  NumericsMatrix* Cref = NM_create(NM_SPARSE, size0, size1);
  NM_triplet_alloc(Cref, 0);
  Cref->sparse->origin = NSM_TRIPLET;
  NM_entry(Cref, 0, 0, 1);
  NM_entry(Cref, 0, 1, 4);
  NM_entry(Cref, 0, 2, 9);
  NM_entry(Cref, 1, 1, 4);
  NM_entry(Cref, 1, 2, 9);
  NM_display(Cref);

  /* for(int i=0; i < C->size0; i++) */
  /* { */
  /*   for(int j=0; j < C->size1; j++) */
  /*   { */
  /*     printf("NM_get_value(C,%i,%i) =%e \n", i,j,NM_get_value(C,i,j) ); */
  /*   } */
  /* } */
  /* for(int i=0; i < C->size0; i++) */
  /* { */
  /*   for(int j=0; j < C->size1; j++) */
  /*   { */
  /*     printf("NM_get_value(Cref,%i,%i) =%e \n", i,j,NM_get_value(Cref,i,j) ); */
  /*   } */
  /* } */

  printf("NM_equal(C,Cref) =%i \n", NM_equal(C, Cref));
  int res = (int)!NM_equal(C, Cref);
  C = NM_free(C);
  Cref = NM_free(Cref);
  return res;
}

static int gemm_square_csc() {
  int size0 = 3;
  int size1 = 3;

  // product of csc matrices into csc matrix
  NumericsMatrix* A = NM_create(NM_SPARSE, size0, size1);
  NM_csc_empty_alloc(A, 0);
  A->sparse->origin = NSM_CSC;
  NM_entry(A, 0, 0, 1);
  NM_entry(A, 0, 1, 2);
  NM_entry(A, 0, 2, 3);
  NM_entry(A, 1, 1, 2);
  NM_entry(A, 1, 2, 3);
  /* NM_display(A); */

  NumericsMatrix* B = NM_create(NM_SPARSE, size0, size1);
  NM_csc_empty_alloc(B, 0);
  B->sparse->origin = NSM_CSC;
  NM_entry(B, 0, 0, 1);
  NM_entry(B, 1, 1, 2);
  NM_entry(B, 2, 2, 3);
  /* NM_display(B); */

  NumericsMatrix* C = NM_create(NM_SPARSE, size0, size1);
  int nzmax = 10;
  NM_csc_empty_alloc(C, nzmax);
  C->sparse->origin = NSM_CSC;

  NM_display(C);
  double alpha = 1.0;
  double beta = 0.0;
  CHECK_RETURN(NM_gemm(alpha, A, B, beta, C) == NUMERICS_OK);

  A = NM_free(A);
  B = NM_free(B);
  NM_display(C);

  NumericsMatrix* Cref = NM_create(NM_SPARSE, size0, size1);
  NM_csc_empty_alloc(Cref, 0);
  Cref->sparse->origin = NSM_CSC;
  NM_entry(Cref, 0, 0, 1);
  NM_entry(Cref, 0, 1, 4);
  NM_entry(Cref, 0, 2, 9);
  NM_entry(Cref, 1, 1, 4);
  NM_entry(Cref, 1, 2, 9);
  NM_display(Cref);

  /* for(int i=0; i < C->size0; i++) */
  /* { */
  /*   for(int j=0; j < C->size1; j++) */
  /*   { */
  /*     printf("NM_get_value(C,%i,%i) =%e \n", i,j,NM_get_value(C,i,j) ); */
  /*   } */
  /* } */
  /* for(int i=0; i < C->size0; i++) */
  /* { */
  /*   for(int j=0; j < C->size1; j++) */
  /*   { */
  /*     printf("NM_get_value(Cref,%i,%i) =%e \n", i,j,NM_get_value(Cref,i,j) ); */
  /*   } */
  /* } */
  int res = (int)!NM_equal(C, Cref);
  C = NM_free(C);
  Cref = NM_free(Cref);
  return res;
}

static int gemm_square_triplet_into_csc() {
  int size0 = 3;
  int size1 = 3;

  // product of triplet matrices into triplet matrix
  NumericsMatrix* A = NM_create(NM_SPARSE, size0, size1);
  NM_triplet_alloc(A, 0);
  A->sparse->origin = NSM_TRIPLET;
  NM_entry(A, 0, 0, 1);
  NM_entry(A, 0, 1, 2);
  NM_entry(A, 0, 2, 3);
  NM_entry(A, 1, 1, 2);
  NM_entry(A, 1, 2, 3);
  NM_display(A);

  NumericsMatrix* B = NM_create(NM_SPARSE, size0, size1);
  NM_triplet_alloc(B, 0);
  B->sparse->origin = NSM_TRIPLET;
  NM_entry(B, 0, 0, 1);
  NM_entry(B, 1, 1, 2);
  NM_entry(B, 2, 2, 3);
  NM_display(B);

  NumericsMatrix* C = NM_create(NM_SPARSE, size0, size1);
  int nzmax = 10;
  NM_csc_empty_alloc(C, nzmax);
  C->sparse->origin = NSM_CSC;

  double alpha = 1.0;
  double beta = 0.0;
  CHECK_RETURN(NM_gemm(alpha, A, B, beta, C) == NUMERICS_OK);

  NM_display(C);
  NumericsMatrix* Cref = NM_create(NM_SPARSE, size0, size1);
  NM_csc_empty_alloc(Cref, 0);
  Cref->sparse->origin = NSM_CSC;
  NM_entry(Cref, 0, 0, 1);
  NM_entry(Cref, 0, 1, 4);
  NM_entry(Cref, 0, 2, 9);
  NM_entry(Cref, 1, 1, 4);
  NM_entry(Cref, 1, 2, 9);
  NM_display(Cref);
  A = NM_free(A);
  B = NM_free(B);
  int res = (int)!NM_equal(C, Cref);
  C = NM_free(C);
  Cref = NM_free(Cref);

  /* for(int i=0; i < C->size0; i++) */
  /* { */
  /*   for(int j=0; j < C->size1; j++) */
  /*   { */
  /*     printf("NM_get_value(C,%i,%i) =%e \n", i,j,NM_get_value(C,i,j) ); */
  /*   } */
  /* } */
  /* for(int i=0; i < C->size0; i++) */
  /* { */
  /*   for(int j=0; j < C->size1; j++) */
  /*   { */
  /*     printf("NM_get_value(Cref,%i,%i) =%e \n", i,j,NM_get_value(Cref,i,j) ); */
  /*   } */
  /* } */
  return res;
}

static int gemm_rectangle_triplet() {
  int size0 = 3;
  int size1 = 9;

  // product of triplet matrices into triplet matrix
  NumericsMatrix* A = NM_create(NM_SPARSE, size0, size1);
  NM_triplet_alloc(A, 0);
  A->sparse->origin = NSM_TRIPLET;
  NM_entry(A, 0, 0, 1);
  NM_entry(A, 0, 1, 2);
  NM_entry(A, 0, 2, 3);
  NM_entry(A, 1, 1, 2);
  NM_entry(A, 1, 2, 3);
  NM_entry(A, 2, 6, 2);
  NM_entry(A, 2, 5, 22);
  NM_display(A);

  NumericsMatrix* B = NM_create(NM_SPARSE, size1, size0);
  NM_triplet_alloc(B, 0);
  B->sparse->origin = NSM_TRIPLET;
  NM_entry(B, 0, 0, 1);
  NM_entry(B, 1, 1, 2);
  NM_entry(B, 2, 2, 3);
  NM_entry(B, 3, 0, 1);
  NM_entry(B, 4, 1, 2);
  NM_entry(B, 5, 2, 3);
  NM_display(B);

  NumericsMatrix* C = NM_create(NM_SPARSE, size0, size0);
  NM_triplet_alloc(C, 0);
  C->sparse->origin = NSM_TRIPLET;

  double alpha = 1.0;
  double beta = 0.0;
  CHECK_RETURN(NM_gemm(alpha, A, B, beta, C) == NUMERICS_OK);

  NM_display(C);

  NumericsMatrix* Cref = NM_create(NM_SPARSE, size0, size0);
  NM_triplet_alloc(Cref, 0);
  Cref->sparse->origin = NSM_TRIPLET;
  NM_entry(Cref, 0, 0, 1);
  NM_entry(Cref, 0, 1, 4);
  NM_entry(Cref, 0, 2, 9);
  NM_entry(Cref, 1, 1, 4);
  NM_entry(Cref, 1, 2, 9);
  NM_entry(Cref, 2, 2, 66);
  NM_display(Cref);

  /* for(int i=0; i < C->size0; i++) */
  /* { */
  /*   for(int j=0; j < C->size1; j++) */
  /*   { */
  /*     printf("NM_get_value(C,%i,%i) =%e \n", i,j,NM_get_value(C,i,j) ); */
  /*   } */
  /* } */
  /* for(int i=0; i < C->size0; i++) */
  /* { */
  /*   for(int j=0; j < C->size1; j++) */
  /*   { */
  /*     printf("NM_get_value(Cref,%i,%i) =%e \n", i,j,NM_get_value(Cref,i,j) ); */
  /*   } */
  /* } */

  printf("NM_equal(C,Cref) =%i \n", NM_equal(C, Cref));

  A = NM_free(A);
  B = NM_free(B);
  int res = (int)!NM_equal(C, Cref);
  C = NM_free(C);
  Cref = NM_free(Cref);

  return res;
}

static int gemm_square_triplet_1() {
  int size0 = 3;
  int size1 = 3;

  // product of triplet matrices into triplet matrix
  NumericsMatrix* A = NM_create(NM_SPARSE, size0, size1);
  NM_triplet_alloc(A, 0);
  A->sparse->origin = NSM_TRIPLET;
  NM_entry(A, 0, 0, 1);
  NM_entry(A, 0, 1, 2);
  NM_entry(A, 0, 2, 3);
  NM_entry(A, 1, 1, 2);
  NM_entry(A, 1, 2, 3);
  NM_display(A);

  NumericsMatrix* B = NM_create(NM_SPARSE, size0, size1);
  NM_triplet_alloc(B, 0);
  B->sparse->origin = NSM_TRIPLET;
  NM_entry(B, 0, 0, 1);
  NM_entry(B, 1, 1, 2);
  NM_entry(B, 2, 2, 3);
  NM_display(B);

  NumericsMatrix* C = NM_create(NM_SPARSE, size0, size1);
  NM_triplet_alloc(C, 0);
  C->sparse->origin = NSM_TRIPLET;

  double alpha = 1.0;
  double beta = 0.0;
  CHECK_RETURN(NM_gemm(alpha, A, B, beta, C) == NUMERICS_OK);

  NM_display(C);

  NumericsMatrix* Cref = NM_create(NM_SPARSE, size0, size1);
  NM_triplet_alloc(Cref, 0);
  Cref->sparse->origin = NSM_TRIPLET;
  NM_entry(Cref, 0, 0, 1);
  NM_entry(Cref, 0, 1, 4);
  NM_entry(Cref, 0, 2, 9);
  NM_entry(Cref, 1, 1, 4);
  NM_entry(Cref, 1, 2, 9);
  NM_display(Cref);

  /* for(int i=0; i < C->size0; i++) */
  /* { */
  /*   for(int j=0; j < C->size1; j++) */
  /*   { */
  /*     printf("NM_get_value(C,%i,%i) =%e \n", i,j,NM_get_value(C,i,j) ); */
  /*   } */
  /* } */
  /* for(int i=0; i < C->size0; i++) */
  /* { */
  /*   for(int j=0; j < C->size1; j++) */
  /*   { */
  /*     printf("NM_get_value(Cref,%i,%i) =%e \n", i,j,NM_get_value(Cref,i,j) ); */
  /*   } */
  /* } */

  printf("NM_equal(C,Cref) =%i \n", NM_equal(C, Cref));

  A = NM_free(A);
  B = NM_free(B);
  int res = (int)!NM_equal(C, Cref);
  C = NM_free(C);
  Cref = NM_free(Cref);

  return res;
}

static int gemm_square_csc_1() {
  int size0 = 3;
  int size1 = 3;

  // product of csc matrices into csc matrix
  NumericsMatrix* A = NM_create(NM_SPARSE, size0, size1);
  NM_csc_empty_alloc(A, 0);
  A->sparse->origin = NSM_CSC;
  NM_entry(A, 0, 0, 1);
  NM_entry(A, 0, 1, 2);
  NM_entry(A, 0, 2, 3);
  NM_entry(A, 1, 1, 2);
  NM_entry(A, 1, 2, 3);
  /* NM_display(A); */

  NumericsMatrix* B = NM_create(NM_SPARSE, size0, size1);
  NM_csc_empty_alloc(B, 0);
  B->sparse->origin = NSM_CSC;
  NM_entry(B, 0, 0, 1);
  NM_entry(B, 1, 1, 2);
  NM_entry(B, 2, 2, 3);
  /* NM_display(B); */

  NumericsMatrix* C = NM_create(NM_SPARSE, size0, size1);
  int nzmax = 10;
  NM_csc_empty_alloc(C, nzmax);
  C->sparse->origin = NSM_CSC;

  NM_display(C);
  double alpha = 1.0;
  double beta = 0.0;
  CHECK_RETURN(NM_gemm(alpha, A, B, beta, C) == NUMERICS_OK);

  NM_display(C);

  NumericsMatrix* Cref = NM_create(NM_SPARSE, size0, size1);
  NM_csc_empty_alloc(Cref, 0);
  Cref->sparse->origin = NSM_CSC;
  NM_entry(Cref, 0, 0, 1);
  NM_entry(Cref, 0, 1, 4);
  NM_entry(Cref, 0, 2, 9);
  NM_entry(Cref, 1, 1, 4);
  NM_entry(Cref, 1, 2, 9);
  NM_display(Cref);

  /* for(int i=0; i < C->size0; i++) */
  /* { */
  /*   for(int j=0; j < C->size1; j++) */
  /*   { */
  /*     printf("NM_get_value(C,%i,%i) =%e \n", i,j,NM_get_value(C,i,j) ); */
  /*   } */
  /* } */
  /* for(int i=0; i < C->size0; i++) */
  /* { */
  /*   for(int j=0; j < C->size1; j++) */
  /*   { */
  /*     printf("NM_get_value(Cref,%i,%i) =%e \n", i,j,NM_get_value(Cref,i,j) ); */
  /*   } */
  /* } */

  A = NM_free(A);
  B = NM_free(B);
  int res = (int)!NM_equal(C, Cref);
  C = NM_free(C);
  Cref = NM_free(Cref);

  return res;
}
static int gemm_square_triplet_into_csc_1() {
  int size0 = 3;
  int size1 = 3;

  // product of triplet matrices into triplet matrix
  NumericsMatrix* A = NM_create(NM_SPARSE, size0, size1);
  NM_triplet_alloc(A, 0);
  A->sparse->origin = NSM_TRIPLET;
  NM_entry(A, 0, 0, 1);
  NM_entry(A, 0, 1, 2);
  NM_entry(A, 0, 2, 3);
  NM_entry(A, 1, 1, 2);
  NM_entry(A, 1, 2, 3);
  NM_display(A);

  NumericsMatrix* B = NM_create(NM_SPARSE, size0, size1);
  NM_triplet_alloc(B, 0);
  B->sparse->origin = NSM_TRIPLET;
  NM_entry(B, 0, 0, 1);
  NM_entry(B, 1, 1, 2);
  NM_entry(B, 2, 2, 3);
  NM_display(B);

  NumericsMatrix* C = NM_create(NM_SPARSE, size0, size1);
  int nzmax = 10;
  NM_csc_empty_alloc(C, nzmax);
  C->sparse->origin = NSM_CSC;

  double alpha = 1.0;
  double beta = 0.0;
  CHECK_RETURN(NM_gemm(alpha, A, B, beta, C) == NUMERICS_OK);

  NM_display(C);
  NumericsMatrix* Cref = NM_create(NM_SPARSE, size0, size1);
  NM_csc_empty_alloc(Cref, 0);
  Cref->sparse->origin = NSM_CSC;
  NM_entry(Cref, 0, 0, 1);
  NM_entry(Cref, 0, 1, 4);
  NM_entry(Cref, 0, 2, 9);
  NM_entry(Cref, 1, 1, 4);
  NM_entry(Cref, 1, 2, 9);
  NM_display(Cref);

  /* for(int i=0; i < C->size0; i++) */
  /* { */
  /*   for(int j=0; j < C->size1; j++) */
  /*   { */
  /*     printf("NM_get_value(C,%i,%i) =%e \n", i,j,NM_get_value(C,i,j) ); */
  /*   } */
  /* } */
  /* for(int i=0; i < C->size0; i++) */
  /* { */
  /*   for(int j=0; j < C->size1; j++) */
  /*   { */
  /*     printf("NM_get_value(Cref,%i,%i) =%e \n", i,j,NM_get_value(Cref,i,j) ); */
  /*   } */
  /* } */

  A = NM_free(A);
  B = NM_free(B);
  int res = (int)!NM_equal(C, Cref);
  C = NM_free(C);
  Cref = NM_free(Cref);

  return res;
}

static int gemm_rectangle_triplet_1() {
  int size0 = 3;
  int size1 = 9;

  // product of triplet matrices into triplet matrix
  NumericsMatrix* A = NM_create(NM_SPARSE, size0, size1);
  NM_triplet_alloc(A, 0);
  A->sparse->origin = NSM_TRIPLET;
  NM_entry(A, 0, 0, 1);
  NM_entry(A, 0, 1, 2);
  NM_entry(A, 0, 2, 3);
  NM_entry(A, 1, 1, 2);
  NM_entry(A, 1, 2, 3);
  NM_entry(A, 2, 6, 2);
  NM_entry(A, 2, 5, 22);
  NM_display(A);

  NumericsMatrix* B = NM_create(NM_SPARSE, size1, size0);
  NM_triplet_alloc(B, 0);
  B->sparse->origin = NSM_TRIPLET;
  NM_entry(B, 0, 0, 1);
  NM_entry(B, 1, 1, 2);
  NM_entry(B, 2, 2, 3);
  NM_entry(B, 3, 0, 1);
  NM_entry(B, 4, 1, 2);
  NM_entry(B, 5, 2, 3);
  NM_display(B);

  NumericsMatrix* C = NM_create(NM_SPARSE, size0, size0);
  NM_triplet_alloc(C, 0);
  C->sparse->origin = NSM_TRIPLET;

  double alpha = 1.0;
  double beta = 0.0;
  CHECK_RETURN(NM_gemm(alpha, A, B, beta, C) == NUMERICS_OK);

  NM_display(C);

  NumericsMatrix* Cref = NM_create(NM_SPARSE, size0, size0);
  NM_triplet_alloc(Cref, 0);
  Cref->sparse->origin = NSM_TRIPLET;
  NM_entry(Cref, 0, 0, 1);
  NM_entry(Cref, 0, 1, 4);
  NM_entry(Cref, 0, 2, 9);
  NM_entry(Cref, 1, 1, 4);
  NM_entry(Cref, 1, 2, 9);
  NM_entry(Cref, 2, 2, 66);
  NM_display(Cref);

  /* for(int i=0; i < C->size0; i++) */
  /* { */
  /*   for(int j=0; j < C->size1; j++) */
  /*   { */
  /*     printf("NM_get_value(C,%i,%i) =%e \n", i,j,NM_get_value(C,i,j) ); */
  /*   } */
  /* } */
  /* for(int i=0; i < C->size0; i++) */
  /* { */
  /*   for(int j=0; j < C->size1; j++) */
  /*   { */
  /*     printf("NM_get_value(Cref,%i,%i) =%e \n", i,j,NM_get_value(Cref,i,j) ); */
  /*   } */
  /* } */

  printf("NM_equal(C,Cref) =%i \n", NM_equal(C, Cref));

  A = NM_free(A);
  B = NM_free(B);
  int res = (int)!NM_equal(C, Cref);
  C = NM_free(C);
  Cref = NM_free(Cref);

  return res;
}

static int gemm_test_sparse(void) {
  int info = gemm_square_triplet();
  info += gemm_square_csc();
  info += gemm_square_triplet_into_csc();
  info += gemm_rectangle_triplet();
  info += gemm_square_triplet_1();
  info += gemm_square_csc_1();
  info += gemm_square_triplet_into_csc_1();
  info += gemm_rectangle_triplet_1();

  return info;
}

static int NM_gemm_test_all(void) {
  printf("========= Starts Numerics tests for NumericsMatrix ========= \n");

  int i, nmm = 4;
  NumericsMatrix** NMM = (NumericsMatrix**)malloc(nmm * sizeof(NumericsMatrix*));

  int info = test_build_first_4_NM(NMM);
  if (info != 0) {
    printf("Construction failed ...\n");
    goto clean_mem;
  }
  printf("Construction ok ...\n");

  typedef int (*func_t)(NumericsMatrix**, double, double);

  func_t funcs[] = {NM_gemm_test_1, NM_gemm_test_2,
                    // ...
                    NM_gemm_test_3, NM_gemm_test_4, NM_gemm_test_5, NM_gemm_test_6,
                    NM_gemm_test_7, NM_gemm_test_8, NM_gemm_test_9};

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

  info = gemm_test_sparse();
  if (info != 0) {
    printf("End of ProdNumericsMatrix : unsucessfull\n");
    goto clean_mem;
  }

  printf("End of ProdNumericsMatrix ...\n");
clean_mem:
  /* free memory */
  for (i = 0; i < nmm; i++) {
    NM_free(NMM[i]);
  }

  free(NMM);

  printf("========= End Numerics tests for NumericsMatrix ========= \n");
  return info;
}

static int NM_insert_dense_test() {
  int info = 0;
  int Asize0 = 5, Asize1 = 6;
  int Bsize0 = 3, Bsize1 = 3;
  int start_i = 1, start_j = 1;
  int end_i = start_i + Bsize0;
  int end_j = start_j + Bsize1;

  /* create and fill the dense matrix A */
  NumericsMatrix* A_dense =
      NM_create_with_data(NM_DENSE, Asize0, Asize1, NV_calloc(Asize0 * Asize1));
  for (int i = 0; i < Asize0; ++i)
    for (int j = 0; j < Asize1; ++j) NM_entry(A_dense, i, j, 10.0);

  /* create and fill the dense matrix B */
  NumericsMatrix* B_dense =
      NM_create_with_data(NM_DENSE, Bsize0, Bsize1, NV_calloc(Bsize0 * Bsize1));
  for (int i = 0; i < Bsize0; ++i)
    for (int j = 0; j < Bsize1; ++j) NM_entry(B_dense, i, j, 999.0);

  /* create an expected result */
  NumericsMatrix* AB_dense = NM_copy(A_dense);
  for (int i = start_i; i < end_i; ++i)
    for (int j = start_j; j < end_j; ++j) NM_entry(AB_dense, i, j, 999.0);

  NM_insert(A_dense, B_dense, 1, 1);

  // NM_display(A_dense);
  if (!NM_equal(A_dense, AB_dense)) info = 1;

  NM_free(A_dense);
  NM_free(B_dense);
  NM_free(AB_dense);
  printf("== End of test NM_insert_dense_test(result = %d)\n", info);
  return info;
}

static int NM_insert_sparse_test() {
  int info = 0;
  int Asize0 = 5, Asize1 = 6;
  int Bsize0 = 3, Bsize1 = 3;
  int start_i = 1, start_j = 1;
  int end_i = start_i + Bsize0;
  int end_j = start_j + Bsize1;

  /* create and fill the dense matrix A */
  NumericsMatrix* A_sparse = NM_create(NM_SPARSE, Asize0, Asize1);
  NM_triplet_alloc(A_sparse, 12);
  A_sparse->sparse->origin = NSM_TRIPLET;

  for (int i = 0; i < Asize0; i += 2)
    for (int j = 0; j < Asize1; j += 2) NM_entry(A_sparse, i, j, 10.0);

  /* create and fill the dense matrix B */
  NumericsMatrix* B_sparse = NM_create(NM_SPARSE, Bsize0, Bsize1);
  NM_triplet_alloc(B_sparse, 4);
  B_sparse->sparse->origin = NSM_TRIPLET;

  for (int i = 0; i < Bsize0; i += 2)
    for (int j = 0; j < Bsize1; j += 2) NM_entry(B_sparse, i, j, 999.0);

  /* create an expected result */
  NumericsMatrix* AB_sparse = NM_copy(A_sparse);
  for (int i = start_i; i < end_i; i += 2)
    for (int j = start_j; j < end_j; j += 2) NM_entry(AB_sparse, i, j, 999.0);

  NM_insert(A_sparse, B_sparse, 1, 1);

  // NM_display(A_sparse);
  if (!NM_equal(A_sparse, AB_sparse)) info = 1;

  /* B with distinct values, in CSC and in CSR origin: inserted at the right place, and B is
     not modified (origin kept, no triplet added) */
  NumericsMatrix* Bt = NM_create(NM_SPARSE, Bsize0, Bsize1);
  NM_triplet_alloc(Bt, 5);
  Bt->sparse->origin = NSM_TRIPLET;
  NM_entry(Bt, 0, 0, 1.0);
  NM_entry(Bt, 0, 2, 2.0);
  NM_entry(Bt, 1, 0, 3.0);
  NM_entry(Bt, 2, 1, 4.0);
  NM_entry(Bt, 2, 2, 5.0);
  CSparseMatrix* Bcsc = cs_compress(Bt->sparse->triplet);
  for (int origin = 0; origin < 2; origin++) {
    NumericsMatrix* B = NM_create(NM_SPARSE, Bsize0, Bsize1);
    NumericsSparseMatrix* Bs = numericsSparseMatrix(B);
    if (origin == 0) {
      Bs->csc = cs_compress(Bt->sparse->triplet);
      Bs->origin = NSM_CSC;
    } else {
      /* the CSR of B is the CSC of B^T */
      Bs->csr = cs_transpose(Bcsc, 1);
      Bs->csr->m = Bsize0;
      Bs->csr->n = Bsize1;
      Bs->csr->nz = -2;
      Bs->origin = NSM_CSR;
    }
    NumericsMatrix* A2 = NM_copy(A_sparse);
    NumericsMatrix* expected = NM_copy(A_sparse);
    for (int i = 0; i < Bsize0; i++)
      for (int j = 0; j < Bsize1; j++) {
        const double v = NM_get_value(Bt, i, j);
        if (v != 0.0) NM_entry(expected, i + start_i, j + start_j, v);
      }
    NM_insert(A2, B, start_i, start_j);
    if (!NM_equal(A2, expected)) info = 1;
    if (Bs->origin != (origin == 0 ? NSM_CSC : NSM_CSR) || Bs->triplet) info = 1;
    NM_free(A2);
    NM_free(expected);
    NM_free(B);
  }
  cs_spfree(Bcsc);
  NM_free(Bt);

  NM_free(A_sparse);
  NM_free(B_sparse);
  NM_free(AB_sparse);

  printf("== End of test NM_insert_sparse_test(result = %d)\n", info);
  return info;
}

CS_INT cs_print(const cs* A, CS_INT brief);

static int NM_gemv_test(NumericsMatrix** MM) {
  NumericsMatrix* M1 = MM[0];
  NumericsMatrix* M2 = MM[1];
  NumericsMatrix* M3 = MM[2];
  NumericsMatrix* M4 = MM[3];

  printf("== Numerics tests: NM_gemv(NumericsMatrix,vector) == \n");
  int i, n = M1->size1, m = 4;

  double* x = (double*)malloc(n * sizeof(double));
  double* x2 = (double*)malloc(m * sizeof(double));
  double alpha = 2.3, beta = 1.9;
  double* yref = (double*)malloc(n * sizeof(double));
  double* yref2 = (double*)malloc(n * sizeof(double));
  ;
  double* y = (double*)malloc(n * sizeof(double));
  double* y2 = (double*)malloc(n * sizeof(double));

  for (i = 0; i < n; i++) {
    x[i] = i + 1.0;
    yref[i] = 0.1 * i;
    yref2[i] = 0.1 * i;
    y[i] = yref[i];
    y2[i] = yref2[i];
  }
  x2[0] = 0.1;
  x2[1] = 0.2;
  x2[2] = 0.3;
  x2[3] = 0.4;
  int incx = 1, incy = 1;
  cblas_dgemv(CblasColMajor, CblasNoTrans, n, n, alpha, M1->dense, n, x, incx, beta, yref,
              incy);

  NM_gemv(alpha, M1, x, beta, y);

  double tol = 1e-12;
  int info = 0;

  if (NV_equal(y, yref, n, tol))
    printf("Step 0 ( y = alpha*A*x + beta*y, double* storage) ok ...\n");
  else {
    printf("Step 0 ( y = alpha*A*x + beta*y, double* storage) failed ...\n");
    info = 1;
    goto free_and_return;
  }

  /* sparse storage test for M1 */
  for (i = 0; i < n; i++) y[i] = 0.1 * i;
  NM_csc(M1);
  M1->storageType = NM_SPARSE;

  NM_gemv(alpha, M1, x, beta, y);

  if (NV_equal(y, yref, n, tol))
    printf("Step 0 ( y = alpha*A*x + beta*y, csc storage) ok ...\n");
  else {
    printf("Step 0 ( y = alpha*A*x + beta*y, csc storage) failed ...\n");
    info = 1;
    goto free_and_return;
  }
  /* end of sparse storage test for M1 */

  cblas_dgemv(CblasColMajor, CblasNoTrans, n, m, alpha, M3->dense, n, x2, incx, beta, yref2,
              incy);

  NM_gemv(alpha, M3, x2, beta, y2);

  if (NV_equal(y2, yref2, n, tol))
    printf("Step 1 ( y = alpha*A*x + beta*y, double* storage, non square) ok ...\n");
  else {
    printf("Step 1 ( y = alpha*A*x + beta*y, double* storage, non square) failed ...\n");
    info = 1;
    goto free_and_return;
  }

  /* sparse storage test for M3 */
  for (i = 0; i < n; i++) y2[i] = 0.1 * i;
  NM_csc(M3);
  M3->storageType = NM_SPARSE;

  cs_print(M3->sparse->csc, 0);

  NM_gemv(alpha, M3, x2, beta, y2);

  if (NV_equal(y2, yref2, n, tol))
    printf("Step 1 ( y = alpha*A*x + beta*y, csc storage, non square) ok ...\n");
  else {
    printf("Step 1 ( y = alpha*A*x + beta*y, csc storage, non square) failed ...\n");
    info = 1;
    goto free_and_return;
  }
  /* end of sparse storage test for M3 */

  /* Sparse Block... */
  for (i = 0; i < n; i++) {
    y[i] = 0.1 * i;
    y2[i] = 0.1 * i;
  }
  NM_gemv(alpha, M2, x, beta, y);

  if (NV_equal(y, yref, n, tol))
    printf("Step 2 ( y = alpha*A*x + beta*y, SBM storage) ok ...\n");
  else {
    printf("Step 2 ( y = alpha*A*x + beta*y,  SBM  storage) failed ...\n");
    info = 1;
    goto free_and_return;
  }

  /* sparse storage test for M2 */
  for (i = 0; i < n; i++) y[i] = 0.1 * i;
  NM_csc(M2);
  M2->storageType = NM_SPARSE;

  NM_gemv(alpha, M2, x, beta, y);

  if (NV_equal(y, yref, n, tol))
    printf("Step 2 ( y = alpha*A*x + beta*y, csc storage) ok ...\n");
  else {
    printf("Step 2 ( y = alpha*A*x + beta*y, csc storage) failed ...\n");
    info = 1;
    goto free_and_return;
  }
  /* end of sparse storage test for M2 */

  NM_gemv(alpha, M4, x2, beta, y2);

  if (NV_equal(y2, yref2, n, tol))
    printf("Step 3 ( y = alpha*A*x + beta*y, SBM storage, non square) ok ...\n");
  else {
    printf("Step 3 ( y = alpha*A*x + beta*y,  SBM storage, non square) failed ...\n");
    info = 1;
    goto free_and_return;
  }

  /* sparse storage test for M4 */
  for (i = 0; i < n; i++) y2[i] = 0.1 * i;
  NM_csc(M4);
  M4->storageType = NM_SPARSE;

  NM_gemv(alpha, M4, x2, beta, y2);

  if (NV_equal(y2, yref2, n, tol))
    printf("Step 3 ( y = alpha*A*x + beta*y, csc storage) ok ...\n");
  else {
    printf("Step 3 ( y = alpha*A*x + beta*y, csc storage) failed ...\n");
    info = 1;
    goto free_and_return;
  }
  /* end of sparse storage test for M4 */

free_and_return:

  free(x);
  free(x2);
  free(y);
  free(y2);
  free(yref);
  free(yref2);

  printf("== End of test NM_gemv(result = %d\n", info);

  return info;
}

static int NM_gemm_test_all2(void) {
  printf("========= Starts Numerics tests for NumericsMatrix ========= \n");

  int i, nmm = 4;
  NumericsMatrix** NMM = (NumericsMatrix**)malloc(nmm * sizeof(NumericsMatrix*));

  int info = test_build_first_4_NM(NMM);
  if (info != 0) {
    printf("Construction failed ...\n");
    goto clean_mem;
  }
  printf("Construction ok ...\n");
  info = NM_gemv_test(NMM);
  printf("End of NM_gemv_test ...\n");

  /* free memory */

clean_mem:
  for (i = 0; i < nmm; i++) {
    NM_free(NMM[i]);
  }

  free(NMM);

  printf("========= End Numerics tests for NumericsMatrix ========= \n");
  return info;
}

static int test_NM_row_prod(NumericsMatrix* M1, NumericsMatrix* M2) {
  printf("== Numerics tests: NM_row_prod(NumericsMatrix,vector) == \n");
  int i, n = M1->size1;
  double* x = (double*)malloc(n * sizeof(double));

  for (i = 0; i < n; i++) {
    x[i] = i + 1;
  }

  int min = 2;
  int max = 6;
  int sizeY = max - min;
  /* Computes yRef = subA*x, subA = A limited to row min to max*/
  double* y = (double*)malloc(sizeY * sizeof(double));
  double yref[4];
  int incx = n, incy = 1;
  for (i = 0; i < sizeY; i++) yref[i] = cblas_ddot(n, &(M1->dense[min + i]), incx, x, incy);

  CHECK_RETURN(NM_row_prod(n, sizeY, min, M1, x, y, 1) == NUMERICS_OK);
  double tol = 1e-12;
  int info = 0;
  for (i = 0; i < sizeY; i++) {
    if (fabs(y[i] - yref[i]) > tol) info = 1;
    /*        printf("%lf\n", fabs(y[i]-yref[i]));  */
    /*           printf("%lf\n", y[i]); */
    /*           printf("%lf\n", yref[i]); */
  }
  if (info == 0)
    printf("Step 0 ( y = subA*x, double* storage) ok ...\n");
  else
    printf("Step 0 ( y = subA*x, double* storage) failed ...\n");

  /* += */
  CHECK_RETURN(NM_row_prod(n, sizeY, min, M1, x, y, 0) == NUMERICS_OK);
  for (i = 0; i < sizeY; i++) {
    if (fabs(y[i] - 2 * yref[i]) > tol) info = 1;
    /*        printf("%lf\n", fabs(y[i]-2*yref[i]));  */
    /*           printf("%lf\n", y[i]); */
    /*           printf("%lf\n", 2*yref[i]); */
  }
  if (info == 0)
    printf("Step 1 ( y += subA*x, double* storage) ok ...\n");
  else
    printf("Step 1 ( y += subA*x, double* storage) failed ...\n");

  free(y);
  sizeY = 2;
  int pos = 1;  // pos of the required row of blocks
  y = (double*)malloc(sizeY * sizeof(double));

  for (i = 0; i < sizeY; i++) {
    y[i] = 0.0;
    yref[i] = cblas_ddot(n, &(M1->dense[4 + i]), incx, x, incy);
  }
  /* Sparse ... */
  CHECK_RETURN(NM_row_prod(n, sizeY, pos, M2, x, y, 1) == NUMERICS_OK);
  for (i = 0; i < sizeY; i++) {
    if (fabs(y[i] - yref[i]) > tol) info = 1;
    //  printf("%lf\n", fabs(y[i]-yref[i]));
  }
  for (i = 0; i < sizeY; i++) yref[i] = cblas_ddot(n, &(M1->dense[6 + i]), incx, x, incy);
  CHECK_RETURN(NM_row_prod(n, sizeY, pos + 1, M2, x, y, 1) == NUMERICS_OK);
  for (i = 0; i < sizeY; i++) {
    if (fabs(y[i] - yref[i]) > tol) info = 1;
    //  printf("%lf\n", fabs(y[i]-yref[i]));
  }

  if (info == 0)
    printf("Step 2 ( y = subA*x, sparse storage) ok ...\n");
  else
    printf("Step 2 ( y = subA*x,  sparse storage) failed ...\n");

  /* Sparse, += ... */
  CHECK_RETURN(NM_row_prod(n, sizeY, pos + 1, M2, x, y, 0) == NUMERICS_OK);
  for (i = 0; i < sizeY; i++) {
    if (fabs(y[i] - 2 * yref[i]) > tol) info = 1;
    /*       printf("%lf\n", fabs(y[i]-yref[i])); */
  }
  if (info == 0)
    printf("Step 3 ( y += subA*x, sparse storage) ok ...\n");
  else
    printf("Step 3 ( y += subA*x,  sparse storage) failed ...\n");

  free(x);
  free(y);
  printf("== End of test NM_row_prod(NumericsMatrix,vector), result = %d\n", info);

  return info;
}

static int NM_row_prod_test(void) {
  printf("========= Starts Numerics tests for NumericsMatrix ========= \n");

  int i, nmm = 4;
  NumericsMatrix** NMM = (NumericsMatrix**)malloc(nmm * sizeof(NumericsMatrix*));

  int info = test_build_first_4_NM(NMM);
  if (info != 0) {
    printf("Construction failed ...\n");
    goto clean_mem;
  }
  printf("Construction ok ...\n");
  info = test_NM_row_prod(NMM[0], NMM[1]);
  printf("End of Sub-Prod ...\n");

  /* free memory */
clean_mem:
  for (i = 0; i < nmm; i++) {
    NM_free(NMM[i]);
  }

  free(NMM);

  printf("========= End Numerics tests for NumericsMatrix ========= \n");
  return info;
}

static int test_NM_row_prod_no_diag(NumericsMatrix* M1, NumericsMatrix* M2) {
  printf("== Numerics tests: NM_row_prod_no_diag(NumericsMatrix,vector) == \n");
  int i, n = M1->size1;
  double* x = (double*)malloc(n * sizeof(double));

  for (i = 0; i < n; i++) {
    x[i] = i + 1;
  }

  int min = 2;
  int max = 6;
  int sizeY = max - min;
  /* Computes yRef = subA*x, subA = A limited to row min to max*/
  double* y = (double*)malloc(sizeY * sizeof(double));
  double yref[4];
  //  int incx = n, incy =1;
  double tol = 1e-12;
  int info = 0;
  /*   int incx=1,incy=1; */

  /*   for(i=0;i<sizeY;i++) */
  /*     yref[i]=cblas_ddot(n, &(M1->dense[min+i]), incx, x, incy); */

  /*   NM_row_prod_no_diag(n,sizeY,min,M1,x,y,1); */

  /*   for(i = 0; i< sizeY; i++) */
  /*     { */
  /*       if( fabs(y[i]-yref[i])>tol) info = 1; */
  /* /\*       printf("%lf\n", fabs(y[i]-yref[i])); *\/ */
  /*     } */
  /*   if(info ==0) */
  /*     printf("Step 0 ( y = subA*x, double* storage) ok ...\n"); */
  /*   else */
  /*     printf("Step 0 ( y = subA*x, double* storage) failed ...\n"); */

  /*   /\* += *\/ */
  /*   NM_row_prod_no_diag(n,sizeY,min,M1,x,y,0); */
  /*   for(i = 0; i< sizeY; i++) */
  /*     { */
  /*       if( fabs(y[i]-2*yref[i])>tol) info = 1; */
  /*       /\*       printf("%lf\n", fabs(y[i]-2*yref[i]));  *\/ */
  /*     } */
  /*   if(info ==0) */
  /*     printf("Step 1 ( y += subA*x, double* storage) ok ...\n"); */
  /*   else */
  /*     printf("Step 1 ( y += subA*x, double* storage) failed ...\n"); */

  free(y);
  sizeY = 2;
  int pos = 1;  // pos of the required row of blocks
  y = (double*)calloc(sizeY, sizeof(double));

  yref[0] = 40;
  yref[1] = 16;

  /* Sparse ... */
  CHECK_RETURN(NM_row_prod_no_diag(n, sizeY, pos, -1, M2, x, y, NULL, 1) == NUMERICS_OK);
  for (i = 0; i < sizeY; i++) {
    if (fabs(y[i] - yref[i]) > tol) info = 1;
    //  printf("%lf\n", fabs(y[i]-yref[i]));
  }
  CHECK_RETURN(NM_row_prod_no_diag(n, sizeY, pos + 1, -1, M2, x, y, NULL, 1) == NUMERICS_OK);
  yref[0] = 10;
  yref[1] = 14;
  for (i = 0; i < sizeY; i++) {
    if (fabs(y[i] - yref[i]) > tol) info = 1;
  }

  if (info == 0)
    printf("Step 2 ( y = subA*x, sparse storage) ok ...\n");
  else
    printf("Step 2 ( y = subA*x,  sparse storage) failed ...\n");

  /* Sparse, += ... */
  CHECK_RETURN(NM_row_prod_no_diag(n, sizeY, pos + 1, -1, M2, x, y, NULL, 0) == NUMERICS_OK);
  for (i = 0; i < sizeY; i++) {
    if (fabs(y[i] - 2 * yref[i]) > tol) info = 1;
    /*       printf("%lf\n", fabs(y[i]-yref[i])); */
  }
  if (info == 0)
    printf("Step 3 ( y += subA*x, sparse storage) ok ...\n");
  else
    printf("Step 3 ( y += subA*x,  sparse storage) failed ...\n");

  free(x);
  free(y);
  printf("== End of test NM_row_prod_no_diag(NumericsMatrix,vector), result = %d\n", info);

  return info;
}
static int NM_row_prod_no_diag_test_all(void) {
  printf("========= Starts Numerics tests for NumericsMatrix ========= \n");

  int i, nmm = 4;
  NumericsMatrix** NMM = (NumericsMatrix**)malloc(nmm * sizeof(NumericsMatrix*));

  int info = test_build_first_4_NM(NMM);
  if (info != 0) {
    printf("Construction failed ...\n");
    goto clean_mem;
  }
  printf("Construction ok ...\n");
  info = test_NM_row_prod_no_diag(NMM[0], NMM[1]);
  printf("End of Sub-Prod no diag ...\n");
clean_mem:
  /* free memory */

  for (i = 0; i < nmm; i++) {
    NM_free(NMM[i]);
  }

  free(NMM);

  printf("========= End Numerics tests for NumericsMatrix ========= \n");
  return info;
}

static int test_NM_row_prod_no_diag_non_square(NumericsMatrix* M3, NumericsMatrix* M4) {
  printf("== Numerics tests: NM_row_prod_no_diag_non_square(NumericsMatrix,vector) == \n");
  int i, m = M3->size1;
  double* x = (double*)malloc(m * sizeof(double));

  for (i = 0; i < m; i++) {
    x[i] = i + 1;
  }

  int min = 2;
  int max = 6;
  int sizeY = max - min;
  int sizeX = m;
  /* Computes yRef = subA*x, subA = A limited to row min to max*/
  double* y = (double*)malloc(sizeY * sizeof(double));
  double yref[4];
  //  int incx = n, incy =1;
  double tol = 1e-12;
  int info = 0;
  /*   for(i=0;i<sizeY;i++) */
  /*     yref[i]=cblas_ddot(n, &(M3->dense[min+i]), incx, x, incy); */

  /*   NM_row_prod_no_diag(n,sizeY,min,M3,x,y,1); */
  /*   for(i = 0; i< sizeY; i++) */
  /*     { */
  /*       if( fabs(y[i]-yref[i])>tol) info = 1;  */
  /* /\*       printf("%lf\n", fabs(y[i]-yref[i])); *\/ */
  /*     } */
  /*   if(info ==0) */
  /*     printf("Step 0 ( y = subA*x, double* storage) ok ...\n"); */
  /*   else */
  /*     printf("Step 0 ( y = subA*x, double* storage) failed ...\n"); */

  /*   /\* += *\/ */
  /*   NM_row_prod_no_diag(n,sizeY,min,M3,x,y,0); */
  /*   for(i = 0; i< sizeY; i++) */
  /*     { */
  /*       if( fabs(y[i]-2*yref[i])>tol) info = 1;  */
  /*       /\*       printf("%lf\n", fabs(y[i]-2*yref[i]));  *\/ */
  /*     } */
  /*   if(info ==0) */
  /*     printf("Step 1 ( y += subA*x, double* storage) ok ...\n"); */
  /*   else */
  /*     printf("Step 1 ( y += subA*x, double* storage) failed ...\n"); */

  free(y);
  sizeY = 2;
  int pos = 1;  // pos of the required row of blocks
  y = (double*)malloc(sizeY * sizeof(double));
  y[0] = 0;
  y[1] = 0;
  yref[0] = 0;
  yref[1] = 0;

  /* Sparse ... */
  CHECK_RETURN(NM_row_prod_no_diag(sizeX, sizeY, pos, -1, M4, x, y, NULL, 1) == NUMERICS_OK);
  for (i = 0; i < sizeY; i++) {
    if (fabs(y[i] - yref[i]) > tol) info = 1;
    /*       printf("%lf\n", fabs(y[i]-yref[i])); */
    /*       printf("%lf\n", y[i]); */
    /*       printf("%lf\n", yref[i]); */
  }

  printf("\n");
  yref[0] = 10;
  yref[1] = 14;

  CHECK_RETURN(NM_row_prod_no_diag(sizeX, sizeY, pos + 1, -1, M4, x, y, NULL, 1) ==
               NUMERICS_OK);

  for (i = 0; i < sizeY; i++) {
    if (fabs(y[i] - yref[i]) > tol) info = 1;
    /*      printf("%lf\n", fabs(y[i]-yref[i])); */
    /*             printf("%lf\n", y[i]); */
    /*             printf("%lf\n", yref[i]); */
  }

  if (info == 0)
    printf("Step 2 ( y = subA*x, sparse storage) ok ...\n");
  else
    printf("Step 2 ( y = subA*x,  sparse storage) failed ...\n");

  /* Sparse, += ... */
  CHECK_RETURN(NM_row_prod_no_diag(sizeX, sizeY, pos + 1, -1, M4, x, y, NULL, 0) ==
               NUMERICS_OK);
  for (i = 0; i < sizeY; i++) {
    if (fabs(y[i] - 2 * yref[i]) > tol) info = 1;
    /*           printf("%lf\n", fabs(y[i]-yref[i])); */
    /*             printf("%lf\n", y[i]); */
    /*             printf("%lf\n", yref[i]); */
  }
  if (info == 0)
    printf("Step 3 ( y += subA*x, sparse storage) ok ...\n");
  else
    printf("Step 3 ( y += subA*x,  sparse storage) failed ...\n");

  free(x);
  free(y);
  printf("== End of test NM_row_prod_no_diag_non_square(NumericsMatrix,vector), result = %d\n",
         info);

  return info;
}
static int NM_row_prod_no_diag_non_square_test(void) {
  printf("========= Starts Numerics tests for NumericsMatrix ========= \n");

  int i, nmm = 4;
  NumericsMatrix** NMM = (NumericsMatrix**)malloc(nmm * sizeof(NumericsMatrix*));
  int info = test_build_first_4_NM(NMM);
  if (info != 0) {
    printf("Construction failed ...\n");
    goto clean_mem;
  }
  printf("Construction ok ...\n");

  info = test_NM_row_prod_no_diag_non_square(NMM[2], NMM[3]);
  printf("End of Sub-Prod no diag Non Square...\n");
clean_mem:
  /* free memory */

  for (i = 0; i < nmm; i++) {
    NM_free(NMM[i]);
  }

  free(NMM);

  printf("========= End Numerics tests for NumericsMatrix ========= \n");
  return info;
}

static int test_NM_row_prod_non_square(NumericsMatrix* M3, NumericsMatrix* M4) {
  printf("== Numerics tests: subRowProd_non_square(NumericsMatrix,vector) == \n");
  int i, n = M3->size0, m = M3->size1;
  double* x = (double*)malloc(m * sizeof(double));

  for (i = 0; i < m; i++) {
    x[i] = i + 1;
  }

  int min = 1;
  int max = 3;
  int sizeY = max - min;
  int sizeX = m;
  /* Computes yRef = subA*x, subA = A limited to row min to max*/
  double* y = (double*)malloc(sizeY * sizeof(double));
  double yref[2];
  int incx = n, incy = 1;
  for (i = 0; i < sizeY; i++) yref[i] = cblas_ddot(m, &(M3->dense[min + i]), incx, x, incy);

  CHECK_RETURN(NM_row_prod(sizeX, sizeY, min, M3, x, y, 1) == NUMERICS_OK);
  double tol = 1e-12;
  int info = 0;
  for (i = 0; i < sizeY; i++) {
    if (fabs(y[i] - yref[i]) > tol) info = 1;
    /*       printf("%lf\n", fabs(y[i]-yref[i]));  */
    /*           printf("%lf\n", y[i]); */
    /*           printf("%lf\n", yref[i]); */
  }
  if (info == 0)
    printf("Step 0 ( y = subA*x, double* storage _non_square) ok ...\n");
  else
    printf("Step 0 ( y = subA*x, double* storage _non_square) failed ...\n");

  /* += */
  CHECK_RETURN(NM_row_prod(sizeX, sizeY, min, M3, x, y, 0) == NUMERICS_OK);
  for (i = 0; i < sizeY; i++) {
    if (fabs(y[i] - 2 * yref[i]) > tol) info = 1;
    /*         printf("%lf\n", fabs(y[i]-2*yref[i]));  */
    /*           printf("%lf\n", y[i]); */
    /*           printf("%lf\n", 2*yref[i]); */
  }
  if (info == 0)
    printf("Step 1 ( y += subA*x, double* storage _non_square) ok ...\n");
  else
    printf("Step 1 ( y += subA*x, double* storage _non_square) failed ...\n");

  free(y);

  sizeY = 2;
  int pos = 1;  // pos of the required row of blocks
  y = (double*)malloc(sizeY * sizeof(double));

  for (i = 0; i < sizeY; i++) {
    y[i] = 0.0;
    yref[i] = cblas_ddot(m, &(M3->dense[4 + i]), incx, x, incy);
  }
  /* Sparse ... */
  CHECK_RETURN(NM_row_prod(sizeX, sizeY, pos, M4, x, y, 1) == NUMERICS_OK);
  for (i = 0; i < sizeY; i++) {
    if (fabs(y[i] - yref[i]) > tol) info = 1;
    //  printf("%lf\n", fabs(y[i]-yref[i]));
  }
  for (i = 0; i < sizeY; i++) yref[i] = cblas_ddot(m, &(M3->dense[6 + i]), incx, x, incy);
  CHECK_RETURN(NM_row_prod(sizeX, sizeY, pos + 1, M4, x, y, 1) == NUMERICS_OK);
  for (i = 0; i < sizeY; i++) {
    if (fabs(y[i] - yref[i]) > tol) info = 1;
    //  printf("%lf\n", fabs(y[i]-yref[i]));
  }

  if (info == 0)
    printf("Step 2 ( y = subA*x, sparse storage _non_square) ok ...\n");
  else
    printf("Step 2 ( y = subA*x,  sparse storage _non_square) failed ...\n");

  /* Sparse, += ... */
  CHECK_RETURN(NM_row_prod(sizeX, sizeY, pos + 1, M4, x, y, 0) == NUMERICS_OK);
  for (i = 0; i < sizeY; i++) {
    if (fabs(y[i] - 2 * yref[i]) > tol) info = 1;
    /*       printf("%lf\n", fabs(y[i]-yref[i])); */
  }
  if (info == 0)
    printf("Step 3 ( y += subA*x, sparse storage) ok ...\n");
  else
    printf("Step 3 ( y += subA*x,  sparse storage) failed ...\n");

  free(x);
  free(y);
  printf("== End of test NM_row_prod(NumericsMatrix,vector), result = %d\n", info);

  return info;
}

static int test_NM_row_prod_non_square_test(void) {
  printf("========= Starts Numerics tests for NumericsMatrix ========= \n");

  int i, nmm = 4;
  NumericsMatrix** NMM = (NumericsMatrix**)malloc(nmm * sizeof(NumericsMatrix*));
  int info = test_build_first_4_NM(NMM);

  if (info != 0) {
    printf("Construction failed ...\n");
    goto clean_mem;
  }
  printf("Construction ok ...\n");
  info = test_NM_row_prod_non_square(NMM[2], NMM[3]);
  printf("End of Sub-Prod Non Square...\n");
clean_mem:
  /* free memory */

  for (i = 0; i < nmm; i++) {
    NM_free(NMM[i]);
  }
  free(NMM);

  printf("========= End Numerics tests for NumericsMatrix ========= \n");
  return info;
}

static int test_NM_iterated_power_method(void) {
  printf("========= Starts Numerics tests for NumericsMatrix ========= \n");

  int i, nmm = 4;
  NumericsMatrix** NMM = (NumericsMatrix**)malloc(nmm * sizeof(NumericsMatrix*));
  int info = test_build_first_4_NM(NMM);

  if (info != 0) {
    printf("Construction failed ...\n");
    goto clean_mem;
  }
  printf("Construction ok ...\n");

  NumericsMatrix* Id = NM_eye(50);
  double eig = NM_iterated_power_method(Id, 1e-14, 100);
  printf("eigenvalue = %e\n", eig);
  printf("End of iterated power method...\n");

  if (fabs(eig - 1.0) > 1e-10) info = 1;
  NM_free(Id);
  if (info != 0) {
    goto clean_mem;
  }

  NumericsMatrix* A = NMM[0];
  NumericsMatrix* Atrans = NM_transpose(A);
  NumericsMatrix* AAT = NM_add(1 / 2., A, 1 / 2., Atrans);
  eig = NM_iterated_power_method(AAT, 1e-14, 100);
  printf("largest eigenvalue = %e\n", eig);
  printf("End of iterated power method...\n");

  if (fabs(eig - 9.983560005532535086558710) > 1e-10) info = 1;
  NM_free(Atrans);
  NM_free(AAT);
  if (info != 0) {
    goto clean_mem;
  }

  NumericsMatrix* B = NMM[1];
  NumericsMatrix* Btrans = NM_transpose(A);
  NumericsMatrix* BBT = NM_add(1 / 2., B, 1 / 2., Btrans);
  eig = NM_iterated_power_method(BBT, 1e-14, 100);
  NM_free(Btrans);
  NM_free(BBT);

  printf("largest eigenvalue = %e\n", eig);
  printf("End of iterated power method...\n");
  if (fabs(eig - 9.983560005532535086558710) > 1e-10) info = 1;
  if (info != 0) {
    goto clean_mem;
  }

  /* free memory */
clean_mem:
  for (i = 0; i < nmm; i++) {
    NM_free(NMM[i]);
  }
  free(NMM);

  printf("========= End Numerics tests for NumericsMatrix ========= \n");
  return info;
}
static int test_NM_scal(void) {
  printf("========= Starts Numerics tests for NumericsMatrix NM_scal========= \n");

  int i, nmm = 4;
  NumericsMatrix** NMM = (NumericsMatrix**)malloc(nmm * sizeof(NumericsMatrix*));
  int info = test_build_first_4_NM(NMM);

  if (info != 0) {
    printf("Construction failed ...\n");
    goto clean_mem;
  }
  printf("Construction ok ...\n");

  NumericsMatrix* Id = NM_eye(50);
  NM_scal(1e-03, Id);

  printf("NM_get_value(Id,0,0) =%e \n", NM_get_value(Id, 0, 0));
  printf("End of NM_scal...\n");

  if (fabs(NM_get_value(Id, 0, 0) - 1e-03) > 1e-10) info = 1;
  NM_free(Id);
  if (info != 0) {
    goto clean_mem;
  }

  NumericsMatrix* A = NMM[0];
  NM_scal(1e-03, A);
  printf("End of NM_scal...\n");

  if (fabs(NM_get_value(A, 3, 0) - 5e-03) > 1e-10) info = 1;

  if (info != 0) {
    goto clean_mem;
  }

  NumericsMatrix* A_SBM = NMM[1];
  NM_scal(1e-03, A_SBM);
  printf("End of NM_scal...\n");

  if (fabs(NM_get_value(A_SBM, 3, 0) - 5e-03) > 1e-10) info = 1;
  if (info != 0) {
    goto clean_mem;
  }

  NumericsMatrix* B = test_matrix_5();
  /* NM_display(B); */
  NM_scal(1e-03, B);
  /* NM_display(B); */
  NM_free(B);

  /* free memory */
clean_mem:
  for (i = 0; i < nmm; i++) {
    NM_free(NMM[i]);
  }
  free(NMM);

  printf("========= End Numerics tests for NumericsMatrix NM_scal========= \n");
  return info;
}

static int NM_inv_test_sparse(void) {
  int size0 = 10;
  int size1 = 10;
  NumericsMatrix* A = NM_create(NM_SPARSE, size0, size1);
  NM_triplet_alloc(A, 0);
  A->sparse->origin = NSM_TRIPLET;
  for (int i = 0; i < size0; i++) {
    for (int j = i; j < size1; j++) {
      NM_entry(A, i, j, i + j + 1);
    }
  }

  // NM_entry(A, size0-1, size0-1, 10);

  NM_display(A);
  FILE* fileout = fopen("dataA.py", "w");
  NM_write_in_file_python(A, fileout);
  fclose(fileout);

  NumericsMatrix* Ainv = NM_LU_inv(A);

  NumericsMatrix* AAinv = NM_multiply(A, Ainv);
  NM_free(A);
  NM_free(Ainv);

  // NM_display(AAinv);

  NumericsMatrix* Id = NM_eye(size0);

  // NM_display(Id);
  bool res = NM_equal(AAinv, Id);
  NM_free(AAinv);
  NM_free(Id);
  return !res;
}

static int NM_inverse_diagonal_block_matrix_test_unit(NumericsMatrix* A, int block_number,
                                                      size_t* blocksize) {
  int size0 = A->size0;
  // NM_display(A);
  NumericsMatrix* Ainv = NM_inverse_diagonal_block_matrix(A, block_number, blocksize);

  // NM_display(Ainv);
  NumericsMatrix* AAinv = NM_multiply(A, Ainv);
  // NM_display(AAinv);

  NumericsMatrix* Id = NM_eye(size0);

  // NM_display(Id);

  // getchar();

  int info = NM_equal(AAinv, Id);

  Id = NM_free(Id);
  Ainv = NM_free(Ainv);
  AAinv = NM_free(AAinv);

  return info;
}

static int NM_inverse_diagonal_block_matrix_test(void) {
  printf(
      "========= Starts Numerics tests for NumericsMatrix  "
      "NM_inverse_diagonal_block_matrix_test ========= \n");
  int size0 = 12;
  int size1 = 12;
  NumericsMatrix* A = NM_create(NM_SPARSE, size0, size1);
  NM_triplet_alloc(A, 0);
  A->sparse->origin = NSM_TRIPLET;

  for (int i = 0; i < 3; i++) {
    NM_entry(A, i, i, 1.0);
  }
  for (int i = 3; i < 6; i++) {
    NM_entry(A, i, i, 2.0);
  }
  for (int i = 6; i < 12; i++) {
    NM_entry(A, i, i, 3.0);
  }

  // NM_entry(A, size0-1, size0-1, 10);

  NM_display(A);
  FILE* fileout = fopen("dataA.py", "w");
  NM_write_in_file_python(A, fileout);
  fclose(fileout);

  size_t blocksize[3] = {3, 3, 6};
  int info = NM_inverse_diagonal_block_matrix_test_unit(A, 3, blocksize);
  if (!info) return !info;

  size_t blocksize2[12] = {1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1};
  info = NM_inverse_diagonal_block_matrix_test_unit(A, 12, blocksize2);
  if (!info) return !info;

  size_t blocksize3[4] = {3, 3, 3, 3};
  info = NM_inverse_diagonal_block_matrix_test_unit(A, 4, blocksize3);
  if (!info) return !info;

  NM_entry(A, size0 - 1, size0 - 2, 10);
  NM_entry(A, size0 - 2, size0 - 1, 10);
  NM_entry(A, size0 - 1, size0 - 3, 3);
  NM_entry(A, size0 - 3, size0 - 1, 3);

  info = NM_inverse_diagonal_block_matrix_test_unit(A, 4, blocksize3);
  A = NM_free(A);
  if (!info) return !info;

  printf(
      "========= End Numerics tests for NumericsMatrix  NM_inverse_diagonal_block_matrix_test "
      "========= \n\n\n");

  return !info;
}

static int test_NM_inv(void) {
  printf("========= Starts Numerics tests for NumericsMatrix NM_inv ========= \n");

  int i, nmm = 4;
  NumericsMatrix** NMM = (NumericsMatrix**)malloc(nmm * sizeof(NumericsMatrix*));
  int info = test_build_first_4_NM(NMM);

  if (info != 0) {
    printf("Construction failed ...\n");
    goto clean_mem;
  }
  printf("Construction ok ...\n");

  NumericsMatrix* Id = NM_eye(50);
  NM_csc(Id);
  NumericsMatrix* Iinv = NM_LU_inv(Id);
  NM_csc(Iinv);
  NumericsMatrix* IIinv = NM_multiply(Id, Iinv);
  info = !NM_equal(IIinv, Id);
  NM_free(Id);
  NM_free(Iinv);
  NM_free(IIinv);
  printf("info : %i\n", info);
  if (info != 0) {
    goto clean_mem;
  }
  printf("end if test I  ...\n");

  NumericsMatrix* A = NMM[0];
  NumericsMatrix* Ainv = NM_LU_inv(A);
  NumericsMatrix* AAinv = NM_multiply(A, Ainv);
  NumericsMatrix* IA = NM_eye(A->size0);
  info = !NM_compare(AAinv, IA, 1e-14);
  NM_free(AAinv);
  NM_free(Ainv);
  NM_free(IA);
  if (info != 0) {
    goto clean_mem;
  }
  printf("end if test A dense  ...\n");

  NumericsMatrix* B = NMM[1];
  NumericsMatrix* Binv = NM_LU_inv(B);
  NumericsMatrix* BBinv = NM_multiply(B, Binv);
  NumericsMatrix* IB = NM_eye(B->size0);
  info = !NM_compare(BBinv, IB, 1e-14);
  NM_free(BBinv);
  NM_free(Binv);
  NM_free(IB);
  if (info != 0) {
    goto clean_mem;
  }
  printf("end if test B  SBM ...\n");

  NumericsMatrix* C = test_matrix_5();
  NumericsMatrix* Cinv = NM_LU_inv(C);
  NumericsMatrix* CCinv = NM_multiply(C, Cinv);
  NumericsMatrix* IC = NM_eye(C->size0);
  info = !NM_compare(CCinv, IC, 1e-14);
  CCinv = NM_free(CCinv);
  Cinv = NM_free(Cinv);
  IC = NM_free(IC);
  C = NM_free(C);
  if (info != 0) {
    goto clean_mem;
  }

  info = NM_inv_test_sparse();
  if (info) goto clean_mem;

clean_mem:
  for (i = 0; i < nmm; i++) {
    NM_free(NMM[i]);
  }
  free(NMM);

  printf("========= End Numerics tests for NumericsMatrix NM_inv ========= \n");
  return info;
}

static int test_NM_gesv_expert_unit(NumericsMatrix* M1, double* b) {
  printf("========= start NM_gesv_expert_unit========= \n");
  int n = M1->size0;
  int info = -1;
  double* y = (double*)malloc(n * sizeof(double));
  for (int j = 0; j < n; j++) y[j] = b[j];
  NM_gesv_expert(M1, b, NM_PRESERVE);
  NV_display(b, n);
  NM_gemv(-1.0, M1, b, 1.0, y);
  double res = NV_nrm2(n, y);
  free(y);
  printf("residual = %e\n", res);
  if (fabs(res) >= sqrt(DBL_EPSILON))
    info = 1;
  else
    info = 0;
  printf("========= end NM_gesv_expert_unit========= \n");
  return info;
}

static int test_NM_gesv_expert(void) {
  printf("========= Starts Numerics tests for NumericsMatrix NM_gesv_expert========= \n");

  int i, nmm = 4;
  NumericsMatrix** NMM = (NumericsMatrix**)malloc(nmm * sizeof(NumericsMatrix*));
  int info = test_build_first_4_NM(NMM);

  if (info != 0) {
    printf("Construction failed ...\n");
    goto free_memory;
  }
  printf("Construction ok ...\n");

  NumericsMatrix* M1 = NULL;
  double* b = NULL;

  int n = 0;

  M1 = NMM[0];
  n = M1->size0;
  b = (double*)malloc(n * sizeof(double));
  for (int j = 0; j < n; j++) b[j] = 1.0;
  info = test_NM_gesv_expert_unit(M1, b);
  free(b);
  if (info != 0) goto free_memory;

  M1 = NMM[1];
  n = M1->size0;
  b = (double*)malloc(n * sizeof(double));
  for (int j = 0; j < n; j++) b[j] = 1.0;
  info = test_NM_gesv_expert_unit(M1, b);
  free(b);
  if (info != 0) goto free_memory;

  M1 = test_matrix_5();
  n = M1->size0;
  b = (double*)malloc(n * sizeof(double));
  for (int j = 0; j < n; j++) b[j] = 1.0;
  info = test_NM_gesv_expert_unit(M1, b);
  NM_free(M1);
  free(b);
  if (info != 0) goto free_memory;

free_memory:

  /* free memory */
  for (i = 0; i < nmm; i++) {
    NM_free(NMM[i]);
  }
  free(NMM);
  printf("========= End Numerics tests for NumericsMatrix NM_gesv_expert ========= \n");
  return info;
}

static int test_NM_posv_expert_unit(NumericsMatrix* M, double* b) {
  int n = M->size0;
  int info = -1;
  double* y_save = (double*)malloc(n * sizeof(double));
  for (int j = 0; j < n; j++) y_save[j] = b[j];

  printf("Cholesky solve preserving matrix\n");
  double* y = (double*)malloc(n * sizeof(double));
  for (int j = 0; j < n; j++) y[j] = b[j];
  NSM_linear_solver_params* p = NSM_linearSolverParams(M);
#ifdef WITH_MUMPS
  p->solver = NSM_MUMPS;
  NM_MUMPS_set_verbosity(M, 1);
#else
  p->solver = NSM_CSPARSE;
#endif

  double res;
#ifndef WITH_MUMPS
  NM_posv_expert(M, b, NM_PRESERVE);
  NV_display(b, n);
  NM_gemv(-1.0, M, b, 1.0, y);
  res = NV_nrm2(n, y);

  printf("residual = %e\n", res);
  if (fabs(res) >= sqrt(DBL_EPSILON)) {
    info = 1;
    goto clean_mem;
  } else
    info = 0;
#endif

  printf("Cholesky solve keeping factors\n");
  for (int j = 0; j < n; j++) {
    b[j] = y_save[j];
    y[j] = b[j];
  }
  NumericsMatrix* M_copy = NM_copy(M);
  NM_posv_expert(M, b, NM_KEEP_FACTORS);
  NV_display(b, n);
  NM_gemv(-1.0, M_copy, b, 1.0, y);
  res = NV_nrm2(n, y);
  printf("residual = %e\n", res);
  if (fabs(res) >= sqrt(DBL_EPSILON)) {
    info = 1;
    NM_free(M_copy);
    goto clean_mem;
  } else
    info = 0;

  printf("Cholesky solve with given factors\n");

  for (int j = 0; j < n; j++) {
    y[j] = 3.0 * y_save[j];
    b[j] = y[j];
  }
  NM_posv_expert(M, b, NM_KEEP_FACTORS);
  NV_display(b, n);
  NM_gemv(-1.0, M_copy, b, 1.0, y);
  NM_free(M_copy);
  res = NV_nrm2(n, y);
  printf("residual = %e\n", res);
  if (fabs(res) >= sqrt(DBL_EPSILON)) {
    info = 1;
    goto clean_mem;
  } else
    info = 0;

clean_mem:
  free(y);
  free(y_save);

  return info;
}

static int test_NM_posv_expert(void) {
  printf("========= Starts Numerics tests for NumericsMatrix ========= \n");

  int i, nmm = 4;
  NumericsMatrix** NMM = (NumericsMatrix**)malloc(nmm * sizeof(NumericsMatrix*));
  int info = test_build_first_4_NM(NMM);

  if (info != 0) {
    printf("Construction failed ...\n");
    goto free_mem;
  }
  printf("Construction ok ...\n");

  int n = 0;

  NumericsMatrix* Id = NM_eye(10);
  // NM_scal(Id, 5.0);
  n = Id->size0;
  double* b = (double*)malloc(n * sizeof(double));
  for (int j = 0; j < n; j++) {
    b[j] = 2.0 * j;
    // NM_set_value(Id, j,j, 2.0*j);
  }
  info = test_NM_posv_expert_unit(Id, b);
  NM_free(Id);
  if (info != 0) {
    free(b);
    goto free_mem;
  }

  NumericsMatrix* Z = NM_create(NM_SPARSE, 2, 2);
  NM_triplet_alloc(Z, 0);
  Z->sparse->origin = NSM_TRIPLET;
  NM_entry(Z, 0, 0, 2.0);
  NM_entry(Z, 1, 1, 2.0);
  NM_entry(Z, 0, 1, 1.0);
  NM_entry(Z, 1, 0, 1.0);
  info = test_NM_posv_expert_unit(Z, b);
  NM_free(Z);
  if (info != 0) {
    free(b);
    goto free_mem;
  }

  NumericsMatrix* M1 = NMM[0];
  NumericsMatrix* M1T = NM_transpose(M1);
  NumericsMatrix* C =
      NM_create_with_data(NM_DENSE, M1->size0, M1->size1,
                          calloc((size_t)(M1->size0) * (M1->size1), sizeof(double)));
  CHECK_RETURN(NM_gemm(1.0, M1, M1T, 0.0, C) == NUMERICS_OK);

  NM_free(M1T);
  n = M1->size0;
  // b = (double *)malloc(n * sizeof(double));
  for (int j = 0; j < n; j++) b[j] = 1.0;
  info = test_NM_posv_expert_unit(C, b);
  NM_free(C);
  if (info != 0) {
    free(b);
    goto free_mem;
  }

  /* M1=NMM[1]; */
  /* M1T = NM_transpose(M1); */
  /* C = NM_create(NM_SPARSE_BLOCK,M1->size0,M1->size1); */
  /* NM_gemm(1.0, M1, M1T, 0.0, C); */
  /* n = M1->size0; */
  /* b = (double*)malloc(n* sizeof(double)); */
  /* for (int j=0; j < n; j++) */
  /*   b[j] =1.0; */
  /* info = test_NM_posv_expert_unit(C, b); */
  /* if (info != 0) return info; */

  M1 = test_matrix_5();
  M1T = NM_transpose(M1);
  C = NM_create(NM_SPARSE, M1->size0, M1->size1);
  NM_triplet_alloc(C, 0);
  C->sparse->origin = NSM_TRIPLET;
  CHECK_RETURN(NM_gemm(1.0, M1, M1T, 0.0, C) == NUMERICS_OK);

  NM_free(M1T);
  n = M1->size0;
  NM_free(M1);
  // b = (double *)malloc(n * sizeof(double));
  for (int j = 0; j < n; j++) b[j] = 1.0;
  info = test_NM_posv_expert_unit(C, b);
  NM_free(C);
  free(b);
  if (info != 0) {
    goto free_mem;
  }

  printf("End of NM_posv...\n");

/* free memory */
free_mem:
  for (i = 0; i < nmm; i++) {
    NM_free(NMM[i]);
  }
  free(NMM);
  printf("========= End Numerics tests for NumericsMatrix ========= \n");
  return info;
}

static int test_NM_LU_solve_unit(NumericsMatrix* M1, double* b) {
  int n = M1->size0;
  int info = -1;
  double* y = (double*)malloc(n * sizeof(double));
  for (int j = 0; j < n; j++) y[j] = b[j];
  /* We can also write:
     NM_preserve(M1);
     NM_LU_solve(M1, b, 1); */
  NM_LU_solve(NM_preserve(M1), b, 1);
  NV_display(b, n);
  NM_gemv(-1.0, M1, b, 1.0, y);
  double res = NV_nrm2(n, y);
  free(y);
  printf("residual = %e\n", res);
  if (fabs(res) >= sqrt(DBL_EPSILON))
    info = 1;
  else
    info = 0;
  return info;
}

static int test_NM_LU_solve(void) {
  printf("========= Starts Numerics tests for NumericsMatrix (test_NM_LU_solve) ========= \n");
  /* numerics_set_verbose(2); */
  int i, nmm = 4;
  NumericsMatrix** NMM = (NumericsMatrix**)malloc(nmm * sizeof(NumericsMatrix*));
  int info = test_build_first_4_NM(NMM);

  if (info != 0) {
    printf("Construction failed ...\n");
    goto clean_mem;
  }
  printf("Construction ok ...\n");

  NumericsMatrix* M1 = NULL;
  double* b = NULL;

  int n = 0;

  M1 = NMM[0];
  n = M1->size0;
  b = (double*)malloc(n * sizeof(double));
  for (int j = 0; j < n; j++) b[j] = 1.0;
  info = test_NM_LU_solve_unit(M1, b);
  free(b);
  if (info != 0) goto clean_mem;

  M1 = NMM[1];
  n = M1->size0;
  b = (double*)malloc(n * sizeof(double));
  for (int j = 0; j < n; j++) b[j] = 1.0;
  info = test_NM_LU_solve_unit(M1, b);
  free(b);
  if (info != 0) goto clean_mem;

  M1 = test_matrix_5();
  n = M1->size0;
  b = (double*)malloc(n * sizeof(double));
  for (int j = 0; j < n; j++) b[j] = 1.0;
  info = test_NM_LU_solve_unit(M1, b);
  free(b);
  M1 = NM_free(M1);
  if (info != 0) {
    goto clean_mem;
  }

  /* sparse storage with UMFPACK, SuperLU and KLU (NM_LU_factorize / NM_LU_solve), two
   * solves with the same factors; the solver is chosen as the default of the new matrices
   * (NSM_set_default_linear_solver) */
  {
    NSM_linear_solver initial = NSM_default_linear_solver();
    NSM_linear_solver by_name;
    if (NSM_linear_solver_from_name("CSparse", &by_name) || by_name != NSM_CSPARSE ||
        !NSM_linear_solver_from_name("unknown", &by_name) ||
        strcmp(NSM_linear_solver_name(NSM_KLU), "klu") != 0 ||
        !NSM_linear_solver_is_available(NSM_CSPARSE) ||
        NSM_set_default_linear_solver(NSM_HSL) == 0 /* not a default */ ||
        NSM_default_linear_solver() != initial) {
      printf("default linear solver: names / availability FAILED\n");
      info = 1;
      goto clean_mem;
    }
    NSM_linear_solver solvers[3];
    int n_solvers = 0;
#ifdef WITH_UMFPACK
    solvers[n_solvers++] = NSM_UMFPACK;
#endif
#ifdef WITH_SUPERLU
    solvers[n_solvers++] = NSM_SUPERLU;
#endif
#ifdef SICONOS_HAS_KLU
    solvers[n_solvers++] = NSM_KLU;
#endif
    for (int s = 0; s < n_solvers && info == 0; s++) {
      if (NSM_set_default_linear_solver(solvers[s]) ||
          NSM_default_linear_solver() != solvers[s]) {
        info = 1;
        break;
      }
      M1 = NM_copy_to_sparse(NMM[0], DBL_EPSILON);
      if (NSM_linearSolverParams(M1)->solver != solvers[s]) info = 1;
      n = M1->size0;
      b = (double*)malloc(n * sizeof(double));
      for (int k = 0; k < 2 && info == 0; k++) {
        for (int j = 0; j < n; j++) b[j] = 1.0 + k * j;
        info = test_NM_LU_solve_unit(M1, b);
      }
      free(b);
      M1 = NM_free(M1);
    }
    NSM_set_default_linear_solver(initial);
    if (info != 0) {
      goto clean_mem;
    }
  }

clean_mem:
  /* free memory */

  for (i = 0; i < nmm; i++) {
    NM_free(NMM[i]);
  }
  free(NMM);
  printf("========= End Numerics tests for NumericsMatrix  (test_NM_LU_solve) ========= \n");
  return info;
}

static int test_NM_LU_solve_matrix_rhs_unit(NumericsMatrix* M1, NumericsMatrix* B) {
  int n = M1->size0;
  int info = -1;

  NumericsMatrix* B_backup = NM_copy(B);

  /* We can also write:
     NM_preserve(M1);
     NM_LU_solve(M1, b, 1); */

  NM_LU_solve_matrix_rhs(NM_preserve(M1), B);
  NM_display(B);
  NumericsMatrix* MB = NM_copy(B); /* in order to get to same allocation */
  CHECK_RETURN(NM_gemm(1.0, M1, B, 0.0, MB) == NUMERICS_OK);

  NumericsMatrix* RES = NM_add(1.0, MB, -1.0, B_backup);
  double res = NM_norm_1(RES);

  NM_free(B_backup);
  NM_free(MB);
  NM_free(RES);

  printf("test_NM_LU_solve_matrix_rhs_unit :residual = %e\n", res);
  if (fabs(res) >= sqrt(DBL_EPSILON))
    info = 1;
  else
    info = 0;
  return info;
}
static int test_NM_LU_solve_matrix_rhs(void) {
  numerics_set_verbose(3);

  printf("========= Starts Numerics tests for NumericsMatrix (test_NM_LU_solve) ========= \n");
  /* numerics_set_verbose(2); */
  int i, nmm = 4;
  NumericsMatrix** NMM = (NumericsMatrix**)malloc(nmm * sizeof(NumericsMatrix*));
  int info = test_build_first_4_NM(NMM);

  if (info != 0) {
    printf("Construction failed ...\n");
    goto free_mem;
  }
  printf("Construction ok ...\n");

  /* DENSE matrix, DENSE RHS */

  NumericsMatrix* M1 = NULL;
  NumericsMatrix* B;

  int n = 0;

  M1 = NMM[0];
  n = M1->size0;
  B = NM_create_with_data(NM_DENSE, n, n, calloc((size_t)(n) * (n), sizeof(double)));
  for (int j = 0; j < n; j++) B->dense[j + j * n] = 1.0;
  info = test_NM_LU_solve_matrix_rhs_unit(M1, B);
  NM_free(B);
  M1 = NULL;
  if (info != 0) goto free_mem;

  /* SBM RHS */
  /* M1=NMM[1]; */
  /* n = M1->size0; */
  /* B = NM_create(NM_SPARSE_BLOCK, n, n); */
  /* for(int 2j=0; j < n; j++) */
  /*   B->dense[j+j*n] = 1.0; */
  /* info = test_NM_LU_solve_matrix_rhs_unit(M1, B); */
  /* NM_free(B); */

  /* SPARSE matrix, DENSE RHS */
  M1 = test_matrix_5();
  n = M1->size0;
  B = NM_create_with_data(NM_DENSE, n, n, calloc((size_t)(n) * (n), sizeof(double)));
  for (int j = 0; j < n; j++) B->dense[j + j * n] = 1.0;
  info = test_NM_LU_solve_matrix_rhs_unit(M1, B);
  NM_free(B);
  NM_free(M1);
  if (info != 0) goto free_mem;

  /* SPARSE matrix, SPARSE RHS */
  M1 = test_matrix_5();
  FILE* foutput = fopen("M1.py", "w");
  NM_write_in_file_python(M1, foutput);
  fclose(foutput);
  n = M1->size0;
  B = NM_eye(n);
  info = test_NM_LU_solve_matrix_rhs_unit(M1, B);

  NM_free(B);
  NM_free(M1);
  // if (info != 0) goto free_mem;

  /* free memory */
free_mem:
  for (i = 0; i < nmm; i++) {
    NM_free(NMM[i]);
  }
  free(NMM);
  printf("========= End Numerics tests for NumericsMatrix  (test_NM_LU_solve) ========= \n");
  return info;
}

static int test_NM_Cholesky_solve_unit(NumericsMatrix* M, double* b) {
  int n = M->size0;
  int info = -1;
  double* y_save = (double*)malloc(n * sizeof(double));
  for (int j = 0; j < n; j++) y_save[j] = b[j];

  printf("Cholesky solve preserving matrix\n");

  double* y = (double*)malloc(n * sizeof(double));
  for (int j = 0; j < n; j++) y[j] = b[j];
  NSM_linear_solver_params* p = NSM_linearSolverParams(M);
#ifdef WITH_MUMPS
  p->solver = NSM_MUMPS;
  NM_MUMPS_set_verbosity(M, 1);
#else
  p->solver = NSM_CSPARSE;
#endif

  double res;
#ifndef WITH_MUMPS
  NM_preserve(M);
  NM_Cholesky_solve(M, b, 1);
  NV_display(b, n);
  NM_gemv(-1.0, M, b, 1.0, y);
  res = NV_nrm2(n, y);

  printf("residual = %e\n", res);
  if (fabs(res) >= sqrt(DBL_EPSILON)) {
    info = 1;
    goto free_mem;
  } else
    info = 0;
#endif

  printf("Cholesky solve without preserving matrix\n");
  NM_unpreserve(M);
#ifdef WITH_OPENSSL
  NM_clear_values_sha1(M);
#endif
  for (int j = 0; j < n; j++) {
    b[j] = y_save[j];
    y[j] = b[j];
  }
  NumericsMatrix* M_copy = NM_copy(M);
  NM_Cholesky_solve(M, b, 1);
  NM_gemv(-1.0, M_copy, b, 1.0, y);
  res = NV_nrm2(n, y);
  printf("residual = %e\n", res);
  if (fabs(res) >= sqrt(DBL_EPSILON)) {
    info = 1;
    goto free_mem;
  } else
    info = 0;

  printf("Cholesky solve with given factors\n");

  for (int j = 0; j < n; j++) {
    y[j] = 3.0 * y_save[j];
    b[j] = y[j];
  }
  NM_Cholesky_solve(M, b, 1);
  NV_display(b, n);
  NM_gemv(-1.0, M_copy, b, 1.0, y);
  NM_free(M_copy);
  res = NV_nrm2(n, y);
  printf("residual = %e\n", res);
  if (fabs(res) >= sqrt(DBL_EPSILON)) {
    info = 1;
    goto free_mem;
  } else
    info = 0;
free_mem:
  free(y);
  free(y_save);

  return info;
}

static int test_NM_Cholesky_solve(void) {
  printf(
      "========= Starts Numerics tests for NumericsMatrix (test_NM_Cholesky_solve)  "
      "========= "
      "\n");

  int i, nmm = 4;
  NumericsMatrix** NMM = (NumericsMatrix**)malloc(nmm * sizeof(NumericsMatrix*));
  int info = test_build_first_4_NM(NMM);

  if (info != 0) {
    printf("Construction failed ...\n");
    goto free_mem;
  }
  printf("Construction ok ...\n");

  NumericsMatrix* M1 = NULL;
  double* b = NULL;

  int n = 0;
  printf("test 1 ...\n");
  NumericsMatrix* Id = NM_eye(10);
  // NM_scal(Id, 5.0);
  n = Id->size0;
  b = (double*)malloc(n * sizeof(double));
  for (int j = 0; j < n; j++) {
    b[j] = 2.0 * j;
    // NM_set_value(Id, j,j, 2.0*j);
  }
  info = test_NM_Cholesky_solve_unit(Id, b);
  NM_free(Id);
  if (info != 0) {
    free(b);
    goto free_mem;
  }
  printf("test 1 ...ok \n");

  printf("test 2 ...\n");
  NumericsMatrix* Z = NM_create(NM_SPARSE, 2, 2);
  NM_triplet_alloc(Z, 0);
  Z->sparse->origin = NSM_TRIPLET;
  NM_entry(Z, 0, 0, 2.0);
  NM_entry(Z, 1, 1, 2.0);
  NM_entry(Z, 0, 1, 1.0);
  NM_entry(Z, 1, 0, 1.0);
  info = test_NM_Cholesky_solve_unit(Z, b);
  NM_free(Z);
  if (info != 0) {
    free(b);
    goto free_mem;
  }

  printf("test 2 ... ok\n");

  printf("test 3 ...\n");
  M1 = NMM[0];
  NumericsMatrix* M1T = NM_transpose(M1);
  NumericsMatrix* C =
      NM_create_with_data(NM_DENSE, M1->size0, M1->size1,
                          calloc((size_t)(M1->size0) * (M1->size1), sizeof(double)));
  CHECK_RETURN(NM_gemm(1.0, M1, M1T, 0.0, C) == NUMERICS_OK);

  // NM_display(C);
  n = M1->size0;
  for (int j = 0; j < n; j++) b[j] = 1.0;
  info = test_NM_Cholesky_solve_unit(C, b);
  NM_free(M1T);
  NM_free(C);
  if (info != 0) {
    free(b);
    goto free_mem;
  }

  printf("test 3 ...ok \n");

  /* M1=NMM[1]; */
  /* M1T = NM_transpose(M1); */
  /* C = NM_create(NM_SPARSE_BLOCK,M1->size0,M1->size1); */
  /* NM_gemm(1.0, M1, M1T, 0.0, C); */
  /* n = M1->size0; */
  /* b = (double*)malloc(n* sizeof(double)); */
  /* for (int j=0; j < n; j++) */
  /*   b[j] =1.0; */
  /* info = test_Cholesky_solve_unit_unit(C, b); */
  /* if (info != 0) return info; */

  printf("test 5 ...\n");
  M1 = test_matrix_5();
  M1T = NM_transpose(M1);
  C = NM_create(NM_SPARSE, M1->size0, M1->size1);
  NM_triplet_alloc(C, 0);
  C->sparse->origin = NSM_TRIPLET;
  CHECK_RETURN(NM_gemm(1.0, M1, M1T, 0.0, C) == NUMERICS_OK);

  NM_free(M1T);
  n = M1->size0;
  NM_free(M1);
  for (int j = 0; j < n; j++) b[j] = 1.0;
  info = test_NM_Cholesky_solve_unit(C, b);
  NM_free(C);
  free(b);
  if (info != 0) {
    goto free_mem;
  }
  printf("test 5 ... ok\n");

  printf("End of NM_Cholesky...\n");

  /* free memory */
free_mem:
  for (i = 0; i < nmm; i++) {
    NM_free(NMM[i]);
  }
  free(NMM);
  printf(
      "========= End Numerics tests for NumericsMatrix (test_NM_Cholesky_solve) ========= "
      "\n");
  return info;
}

static int test_NM_Cholesky_solve_matrix_rhs_unit(NumericsMatrix* M1, NumericsMatrix* B) {
  int n = M1->size0;
  int info = -1;

  NumericsMatrix* B_backup = NM_copy(B);

  /* We can also write:
     NM_preserve(M1);
     NM_LU_solve(M1, b, 1); */

  NM_Cholesky_solve_matrix_rhs(NM_preserve(M1), B);
  // NM_display(B);
  NumericsMatrix* MB = NM_copy(B); /* in order to get to same allocation */
  CHECK_RETURN(NM_gemm(1.0, M1, B, 0.0, MB) == NUMERICS_OK);

  NumericsMatrix* RES = NM_add(1.0, MB, -1.0, B_backup);
  double res = NM_norm_1(RES);

  NM_free(B_backup);
  NM_free(MB);
  NM_free(RES);
  printf("test_NM_Cholesky_solve_matrix_rhs_unit : residual = %e\n", res);
  if (fabs(res) >= sqrt(DBL_EPSILON))
    info = 1;
  else
    info = 0;
  return info;
}
static int test_NM_Cholesky_solve_matrix_rhs(void) {
  printf(
      "========= Starts Numerics tests for NumericsMatrix "
      "(test_NM_Cholesky_solve_matrix_rhs) "
      "========= \n");
  /* numerics_set_verbose(2); */
  int i, nmm = 4;
  NumericsMatrix** NMM = (NumericsMatrix**)malloc(nmm * sizeof(NumericsMatrix*));
  int info = test_build_first_4_NM(NMM);

  if (info != 0) {
    printf("Construction failed ...\n");
    goto free_mem;
  }
  printf("Construction ok ...\n");

  /* DENSE matrix, DENSE RHS */

  NumericsMatrix* M1 = NULL;
  NumericsMatrix* B;

  int n = 0;

  M1 = NMM[0];
  n = M1->size0;

  NumericsMatrix* M1T = NM_transpose(M1);
  NumericsMatrix* C =
      NM_create_with_data(NM_DENSE, M1->size0, M1->size1,
                          calloc((size_t)(M1->size0) * (M1->size1), sizeof(double)));
  CHECK_RETURN(NM_gemm(1.0, M1, M1T, 0.0, C) == NUMERICS_OK);

  B = NM_create_with_data(NM_DENSE, n, n, calloc((size_t)(n) * (n), sizeof(double)));
  for (int j = 0; j < n; j++) B->dense[j + j * n] = 1.0;
  info = test_NM_Cholesky_solve_matrix_rhs_unit(C, B);
  NM_free(B);
  NM_free(C);
  NM_free(M1T);
  if (info != 0) goto free_mem;

  /* SBM RHS */
  /* M1=NMM[1]; */
  /* n = M1->size0; */
  /* B = NM_create(NM_SPARSE_BLOCK, n, n); */
  /* for(int 2j=0; j < n; j++) */
  /*   B->dense[j+j*n] = 1.0; */
  /* info = test_NM_Cholesky_solve_matrix_rhs_unit(M1, B); */
  /* NM_free(B); */

  /* SPARSE matrix, DENSE RHS */
  M1 = test_matrix_5();
  n = M1->size0;
  M1T = NM_transpose(M1);
  C = NM_create(NM_SPARSE, M1->size0, M1->size1);
  NM_triplet_alloc(C, 0);
  C->sparse->origin = NSM_TRIPLET;
  CHECK_RETURN(NM_gemm(1.0, M1, M1T, 0.0, C) == NUMERICS_OK);

  B = NM_create_with_data(NM_DENSE, n, n, calloc((size_t)(n) * (n), sizeof(double)));
  for (int j = 0; j < n; j++) B->dense[j + j * n] = 1.0;
  info = test_NM_Cholesky_solve_matrix_rhs_unit(C, B);
  NM_free(B);
  NM_free(C);
  NM_free(M1T);
  NM_free(M1);

  /* SPARSE matrix, SPARSE RHS */
  M1 = test_matrix_5();
  M1T = NM_transpose(M1);
  C = NM_create(NM_SPARSE, M1->size0, M1->size1);
  NM_triplet_alloc(C, 0);
  C->sparse->origin = NSM_TRIPLET;
  CHECK_RETURN(NM_gemm(1.0, M1, M1T, 0.0, C) == NUMERICS_OK);

  n = M1->size0;
  B = NM_eye(n);
  info = test_NM_Cholesky_solve_matrix_rhs_unit(C, B);

  NM_free(B);
  NM_free(C);
  NM_free(M1T);
  NM_free(M1);
  if (info != 0) {
    goto free_mem;
  }
  /* SPARSE matrix, SPARSE RHS */
  M1 = test_matrix_5();
  M1T = NM_transpose(M1);
  C = NM_create(NM_SPARSE, M1->size0, M1->size1);
  NM_triplet_alloc(C, 0);
  C->sparse->origin = NSM_TRIPLET;
  CHECK_RETURN(NM_gemm(1.0, M1, M1T, 0.0, C) == NUMERICS_OK);

  n = M1->size0;
  B = NM_eye(n);
  info = test_NM_Cholesky_solve_matrix_rhs_unit(C, B);
  NM_free(M1);
  NM_free(B);
  NM_free(C);
  NM_free(M1T);
  if (info != 0) goto free_mem;

  /* free memory */
free_mem:
  for (i = 0; i < nmm; i++) {
    NM_free(NMM[i]);
  }
  free(NMM);
  printf(
      "========= End Numerics tests for NumericsMatrix  (test_NM_Cholesky_solve_matrix_rhs) "
      "========= \n");
  return info;
}

static int test_NM_Cholesky_solve_vs_posv_expert(void) {
  printf(
      "========= start Numerics tests for NumericsMatrix  "
      "(test_NM_Cholesky_solve_vs_posv_expert) ========= \n");
  int info = 1;
  FILE* finput = fopen("./data/W_102x102.dat", "r");
  NumericsMatrix* W = NM_new_from_file(finput);
  NM_preserve(W);
  NM_is_symmetric(W);
  // NM_display(W);
  fclose(finput);

  int n = W->size0;
  double* x = (double*)malloc(n * sizeof(double));
  for (int j = 0; j < n; j++) x[j] = 1.0;

  NumericsMatrix* W_copy = NM_copy(W);
  double* x_copy = (double*)malloc(n * sizeof(double));
  for (int j = 0; j < n; j++) x_copy[j] = x[j];

  NM_Cholesky_solve(W_copy, x_copy, 1);
  NM_free(W_copy);
  NM_posv_expert(W, x, NM_KEEP_FACTORS);
  NM_free(W);
  for (int j = 0; j < n; j++) x_copy[j] = x_copy[j] - x[j];

  double diff = NV_nrm2(n, x_copy);
  free(x_copy);
  free(x);
  printf("diff = %e\n", diff);

  if (fabs(diff) >= sqrt(DBL_EPSILON))
    info = 1;
  else
    info = 0;
  printf(
      "========= end Numerics tests for NumericsMatrix  "
      "(test_NM_Cholesky_solve_vs_posv_expert) ========= \n");
  return info;
}

/* Sparse M: LU solve with M (factors kept in M), then a Cholesky solve with NM_preserve(M)
   (factors in the preserved copy), then an LU solve with M again. The copy made by
   NM_preserve used to carry the LU flag of M without its factors: after the Cholesky
   factorization of the copy, the LU solve used the Cholesky factors as LU factors (wrong
   solution without any error; GFC3D_NSGS_WR, then GFC3D_IPM_SNM, then GFC3D_APGD_WR on one
   problem). */
static int test_NM_LU_solve_after_preserved_Cholesky(void) {
  printf(
      "========= start Numerics tests for NumericsMatrix  "
      "(test_NM_LU_solve_after_preserved_Cholesky) ========= \n");
  FILE* finput = fopen("./data/W_102x102.dat", "r");
  NumericsMatrix* W = NM_new_from_file(finput);
  fclose(finput);
  const int n = W->size0;
  NumericsMatrix* M = NM_copy_to_sparse(W, 0.0);
  NumericsMatrix* Mref = NM_copy_to_sparse(W, 0.0);
  NM_free(W);

  double* b = NV_alloc(n);
  double* x = NV_alloc(n);
  double* xref = NV_alloc(n);
  for (int j = 0; j < n; j++) b[j] = 1.0 + 0.01 * j;
  NV_copy(n, b, xref);
  int info = NM_LU_solve(Mref, xref, 1);

  NV_copy(n, b, x);
  info += NM_LU_solve(M, x, 1);
  NV_copy(n, b, x);
  info += NM_Cholesky_solve(NM_preserve(M), x, 1);
  double diff_chol = 0.0;
  for (int j = 0; j < n; j++) diff_chol = fmax(diff_chol, fabs(x[j] - xref[j]));
  NV_copy(n, b, x);
  info += NM_LU_solve(M, x, 1);
  double diff = 0.0;
  for (int j = 0; j < n; j++) diff = fmax(diff, fabs(x[j] - xref[j]));
  const double scale = NV_norm_inf(xref, n);
  printf("Cholesky: max diff %e, LU after: max diff %e (|x| %e)\n", diff_chol, diff, scale);
  if (diff_chol > 1e-10 * scale || diff > 1e-10 * scale) info = 1;

  NM_free(M);
  NM_free(Mref);
  free(b);
  free(x);
  free(xref);
  printf(
      "========= end Numerics tests for NumericsMatrix  "
      "(test_NM_LU_solve_after_preserved_Cholesky) ========= \n");
  return info != 0;
}

static int test_NM_LDLT_solve_unit(NumericsMatrix* M, double* b) {
  assert(M);
  int n = M->size0;
  int info = -1;
  double* y_save = (double*)malloc(n * sizeof(double));
  for (int j = 0; j < n; j++) y_save[j] = b[j];

  printf("LDLT solve preserving matrix\n");

  double* y = (double*)malloc(n * sizeof(double));
  for (int j = 0; j < n; j++) y[j] = b[j];
  NSM_linear_solver_params* p = NSM_linearSolverParams(M);
#if defined(WITH_MUMPS)
  p->solver = NSM_MUMPS;
  NM_MUMPS_set_verbosity(M, 1);
#elif defined(WITH_MA57)
  p->solver = NSM_HSL;
#else
  p->solver = NSM_CSPARSE;
#endif

  double res;
#ifndef WITH_MUMPS
  NM_preserve(M);
  NM_LDLT_solve(M, b, 1);
  NV_display(b, n);
  NM_gemv(-1.0, M, b, 1.0, y);
  res = NV_nrm2(n, y);

  printf("residual = %e\n", res);
  if (fabs(res) >= sqrt(DBL_EPSILON)) {
    info = 1;
    goto free_mem;
  } else
    info = 0;
#endif

  printf("LDLT solve without preserving matrix\n");
  NM_unpreserve(M);
#ifdef WITH_OPENSSL
  NM_clear_values_sha1(M);
#endif
  for (int j = 0; j < n; j++) {
    b[j] = y_save[j];
    y[j] = b[j];
  }
  NumericsMatrix* M_copy = NM_copy(M);
  NM_LDLT_solve(M, b, 1);
  NM_gemv(-1.0, M_copy, b, 1.0, y);
  res = NV_nrm2(n, y);
  printf("residual = %e\n", res);
  if (fabs(res) >= sqrt(DBL_EPSILON)) {
    info = 1;
    goto free_mem;
  } else
    info = 0;

  printf("LDLT solve with given factors\n");

  for (int j = 0; j < n; j++) {
    y[j] = 3.0 * y_save[j];
    b[j] = y[j];
  }
  NM_LDLT_solve(M, b, 1);
  NV_display(b, n);
  NM_gemv(-1.0, M_copy, b, 1.0, y);
  NM_free(M_copy);
  res = NV_nrm2(n, y);
  printf("residual = %e\n", res);
  if (fabs(res) >= sqrt(DBL_EPSILON)) {
    info = 1;
    goto free_mem;
  } else
    info = 0;

free_mem:
  free(y);
  free(y_save);

  return info;
}

static int test_NM_LDLT_solve(void) {
  printf(
      "========= Starts Numerics tests for NumericsMatrix (test_NM_LDLT_solve)  ========= "
      "\n");

  int i, nmm = 4;
  NumericsMatrix** NMM = (NumericsMatrix**)malloc(nmm * sizeof(NumericsMatrix*));
  int info = test_build_first_4_NM(NMM);

  if (info != 0) {
    printf("Construction failed ...\n");
    goto free_mem;
  }
  printf("Construction ok ...\n");

  NumericsMatrix* M1 = NULL;
  double* b = NULL;

  int n = 10;
  b = (double*)malloc(n * sizeof(double));

  printf("test 1 ...\n");
  NumericsMatrix* Id = NM_eye(10);
  // NM_scal(Id, 5.0);
  n = Id->size0;
  for (int j = 0; j < n; j++) {
    b[j] = 2.0 * j;
    // NM_set_value(Id, j,j, 2.0*j);
  }
  info = test_NM_LDLT_solve_unit(Id, b);
  NM_free(Id);

  if (info != 0) {
    goto free_mem;
  }

  printf("test 1 ...ok \n");

  printf("test 2 ...\n");
  NumericsMatrix* Z = NM_create(NM_SPARSE, 2, 2);
  NM_triplet_alloc(Z, 0);
  Z->sparse->origin = NSM_TRIPLET;
  NM_entry(Z, 0, 0, 2.0);
  NM_entry(Z, 1, 1, 2.0);
  NM_entry(Z, 0, 1, 1.0);
  NM_entry(Z, 1, 0, 1.0);
  info = test_NM_LDLT_solve_unit(Z, b);
  NM_free(Z);
  if (info != 0) {
    free(b);
    goto free_mem;
  }
  printf("test 2 ... ok\n");

  printf("test 3 ...\n");
  M1 = NMM[0];
  NumericsMatrix* M1T = NM_transpose(M1);
  NumericsMatrix* C =
      NM_create_with_data(NM_DENSE, M1->size0, M1->size1,
                          calloc((size_t)(M1->size0) * (M1->size1), sizeof(double)));
  CHECK_RETURN(NM_gemm(1.0, M1, M1T, 0.0, C) == NUMERICS_OK);

  // NM_display(C);
  n = M1->size0;
  for (int j = 0; j < n; j++) b[j] = 1.0;
  info = test_NM_LDLT_solve_unit(C, b);
  NM_free(M1T);
  NM_free(C);
  if (info != 0) {
    free(b);
    goto free_mem;
  }

  printf("test 3 ...ok \n");

  /* M1=NMM[1]; */
  /* M1T = NM_transpose(M1); */
  /* C = NM_create(NM_SPARSE_BLOCK,M1->size0,M1->size1); */
  /* NM_gemm(1.0, M1, M1T, 0.0, C); */
  /* n = M1->size0; */
  /* b = (double*)malloc(n* sizeof(double)); */
  /* for (int j=0; j < n; j++) */
  /*   b[j] =1.0; */
  /* info = test_LDLT_solve_unit_unit(C, b); */
  /* if (info != 0) return info; */

  printf("test 5 ...\n");
  M1 = test_matrix_5();
  M1T = NM_transpose(M1);
  C = NM_create(NM_SPARSE, M1->size0, M1->size1);
  NM_triplet_alloc(C, 0);
  C->sparse->origin = NSM_TRIPLET;
  CHECK_RETURN(NM_gemm(1.0, M1, M1T, 0.0, C) == NUMERICS_OK);

  n = M1->size0;
  NM_free(M1);
  NM_free(M1T);
  for (int j = 0; j < n; j++) b[j] = 1.0;
  info = test_NM_LDLT_solve_unit(C, b);
  free(b);
  NM_free(C);
  if (info != 0) {
    goto free_mem;
  }
  printf("test 5 ... ok\n");
  printf("End of NM_LDLT...\n");

  /* free memory */
free_mem:
  for (i = 0; i < nmm; i++) {
    NM_free(NMM[i]);
  }
  free(NMM);
  printf("========= End Numerics tests for NumericsMatrix (test_NM_LDLT_solve) ========= \n");
  return info;
}

#ifdef WITH_OPENSSL
#include <openssl/sha.h>
#include <string.h>
int test_NM_compute_values_sha1() {
  int info = 0;

  NumericsMatrix* M1;
  M1 = NM_create_with_data(NM_DENSE, 2, 2, calloc((size_t)(2) * (2), sizeof(double)));

  NM_entry(M1, 0, 0, 2.);
  NM_entry(M1, 0, 1, -1.);
  NM_entry(M1, 1, 0, 1.);
  NM_entry(M1, 1, 1, 1.);

  NM_set_values_sha1(M1);

  char sha1_str[SHA_DIGEST_LENGTH * 2];
  for (int i = 0; i < SHA_DIGEST_LENGTH; ++i) {
    sprintf(&sha1_str[i * 2], "%02x", (unsigned char)NM_values_sha1(M1)[i]);
  }

  /* zz.c:
     #include <stdio.h>

     int main()
     {
     FILE *file=fopen("t.bin","wb");
     double buffer[4]= {2,-1,1,1};
     fwrite(buffer,sizeof(double),4,file);
     fclose(file);
     }
  */
  /* cc zz.c -o zz && ./zz && cat t.bin | openssl sha1 */
  char ref_str[SHA_DIGEST_LENGTH * 2] = "264ac112664a06a83ce53a7b35003c152e4cb8ed";

  info = strncmp(sha1_str, ref_str, SHA_DIGEST_LENGTH * 2);

  NM_free(M1);
  return info;
}

int test_NM_check_values_sha1() {
  int info = 0;
  NumericsMatrix* M1;
  M1 = NM_create_with_data(NM_DENSE, 2, 2, calloc((size_t)(2) * (2), sizeof(double)));

  NM_entry(M1, 0, 0, 2.);
  NM_entry(M1, 0, 1, -1.);
  NM_entry(M1, 1, 0, 1.);
  NM_entry(M1, 1, 1, 1.);

  NM_set_values_sha1(M1);

  if (!NM_check_values_sha1(M1)) info += 1;

  NM_entry(M1, 0, 0, 3.);

  NM_clearSparse(M1);

  if (NM_check_values_sha1(M1)) info += 1;

  return info;
}
#endif

static int test_NM_compute_balancing_matrices(void) {
  int size0 = 50;
  int size1 = 50;
  NumericsMatrix* A = NM_create(NM_SPARSE, size0, size1);
  NM_triplet_alloc(A, 0);
  A->sparse->origin = NSM_TRIPLET;
  for (int i = 0; i < size0; i++) {
    for (int j = i; j < size1; j++) {
      NM_entry(A, i, j, i + j + 1);
    }
  }

  NM_display(A);

  BalancingMatrices* B = NM_BalancingMatrices_new(A);
  NM_compute_balancing_matrices(A, 1e-03, 10, B);

  printf("D1\n:");
  NM_display(B->D1);
  printf("D2\n:");
  NM_display(B->D2);
  printf("A\n:");
  NM_display(B->A);
  B = NM_BalancingMatrices_free(B);
  NM_free(A);
  int info = 0;
  return info;
}

static int test_NM_compute_balancing_matrices_sym(void) {
  int size0 = 10;
  int size1 = 10;
  NumericsMatrix* A = NM_create(NM_SPARSE, size0, size1);
  NM_triplet_alloc(A, 0);
  A->sparse->origin = NSM_TRIPLET;
  for (int i = 0; i < size0; i++) {
    NM_entry(A, i, i, i + i + 1);
    for (int j = i; j < size1; j++) {
      if (i != j) {
        NM_entry(A, i, j, i + j + 1);
        NM_entry(A, j, i, i + j + 1);
      }
    }
  }

  NM_display(A);

  BalancingMatrices* B = NM_BalancingMatrices_new(A);
  NM_compute_balancing_matrices(A, 1e-03, 10, B);
  printf("D1\n:");
  NM_display(B->D1);
  printf("D2\n:");
  NM_display(B->D2);
  printf("A\n:");
  NM_display(B->A);
  B = NM_BalancingMatrices_free(B);
  NM_free(A);
  int info = 0;
  return info;
}

static int test_NM_compute_balancing_matrices_rectangle(void) {
  int size0 = 3;
  int size1 = 1;
  NumericsMatrix* A = NM_create(NM_SPARSE, size0, size1);
  NM_triplet_alloc(A, 0);
  A->sparse->origin = NSM_TRIPLET;

  for (int i = 0; i < size0; i++) {
    for (int j = 0; j < size1; j++) {
      NM_entry(A, i, j, i + j + 1);
    }
  }

  NM_display(A);
  BalancingMatrices* B = NM_BalancingMatrices_new(A);
  NM_compute_balancing_matrices(A, 1e-03, 100, B);
  printf("D1\n:");
  NM_display(B->D1);
  printf("D2\n:");
  NM_display(B->D2);
  printf("A\n:");
  NM_display(B->A);
  NM_BalancingMatrices_free(B);
  NM_free(A);
  int info = 0;
  return info;
}

static int test_NM_max_by_columns_and_rows(void) {
  int size0 = 5;
  int size1 = 5;
  NumericsMatrix* A = NM_create(NM_SPARSE, size0, size1);
  NM_triplet_alloc(A, 0);
  A->sparse->origin = NSM_TRIPLET;
  for (int i = 0; i < size0; i++) {
    for (int j = i; j < size1; j++) {
      NM_entry(A, i, j, i + j + 1);
    }
  }

  NM_display(A);

  double* max = (double*)malloc(size0 * sizeof(double));

  int info = NM_max_by_columns(A, max);
  printf("Max by columns:\n");
  NV_display(max, size0);
  printf("Max by rows:\n");
  info += NM_max_by_rows(A, max);
  NM_free(A);
  NV_display(max, size0);
  free(max);

  return info;
}

#if defined(WITH_MA57) || defined(WITH_MUMPS)

#if defined(WITH_MA57)
#include "NM_MA57.h"
#include "lbl.h"
#endif

static int test_NM_LDLT_refine_unit(NumericsMatrix* M, double* b) {
  int n = M->size0;
  int info = -1;
  double* y_save = (double*)malloc(n * sizeof(double));
  for (int j = 0; j < n; j++) y_save[j] = b[j];

  printf("LDLT refine preserving matrix\n");

  double* y = (double*)malloc(n * sizeof(double));
  for (int j = 0; j < n; j++) y[j] = b[j];

  NSM_linear_solver_params* p = NSM_linearSolverParams(M);
#if defined(WITH_MUMPS)
  p->solver = NSM_MUMPS;
  NM_MUMPS_set_verbosity(M, 1);
#elif defined(WITH_MA57)
  p->solver = NSM_HSL;
#else
  p->solver = NSM_CSPARSE;
#endif

  double res;

  NM_preserve(M);
  NM_display(M);
  NM_LDLT_refine(M, b, y_save, 1, 1e-12, 10, 0);
  NV_display(b, n);
  NV_display(y_save, n);
  NM_gemv(-1.0, M, b, 1.0, y);
  res = NV_nrm2(n, y);

  printf("residual = %e\n", res);
  if (fabs(res) >= sqrt(DBL_EPSILON)) {
    info = 1;
    goto free_mem;
  } else
    info = 0;

#if defined(WITH_MA57)
  p = NSM_linearSolverParams(M->destructible);
  LBL_Data* lbl = (LBL_Data*)p->linear_solver_data;
  printf("Norm of scaled residuals lbl->ma57->rinfo[10-1] = %e \n", lbl->ma57->rinfo[10 - 1]);
  printf("Number of refinement iteration lbl->ma57->info[30-1] = %i \n",
         lbl->ma57->info[30 - 1]);
#endif

  printf("LDLT refine without preserving matrix\n");
  NM_unpreserve(M);

#ifdef WITH_OPENSSL
  NM_clear_values_sha1(M);
#endif

  for (int j = 0; j < n; j++) {
    b[j] = y_save[j];
    y[j] = b[j];
  }
  NumericsMatrix* M_copy = NM_copy(M);
  NM_LDLT_refine(M, b, y_save, 1, 1e-12, 10, 0);
  NV_display(b, n);
  NM_gemv(-1.0, M_copy, b, 1.0, y);
  res = NV_nrm2(n, y);
  printf("residual = %e\n", res);
  if (fabs(res) >= sqrt(DBL_EPSILON)) {
    info = 1;
    NM_free(M_copy);
    goto free_mem;
  } else
    info = 0;

  printf("LDLT refine with given factors\n");

  for (int j = 0; j < n; j++) {
    y[j] = 3.0 * y_save[j];
    b[j] = y[j];
  }
  NM_LDLT_refine(M, b, y, 1, 1e-12, 10, 0);
  NV_display(b, n);
  NM_gemv(-1.0, M_copy, b, 1.0, y);
  NM_free(M_copy);

  res = NV_nrm2(n, y);
  printf("residual = %e\n", res);
  if (fabs(res) >= sqrt(DBL_EPSILON)) {
    info = 1;
    goto free_mem;
  } else
    info = 0;

free_mem:
  free(y);
  free(y_save);

  return info;
}

static int test_NM_LDLT_refine(void) {
  printf(
      "========= Starts Numerics tests for NumericsMatrix (test_NM_LDLT_refine)  ========= "
      "\n");

  int i, nmm = 4;
  NumericsMatrix** NMM = (NumericsMatrix**)malloc(nmm * sizeof(NumericsMatrix*));
  int info = test_build_first_4_NM(NMM);
  int n = 10;
  double* b = (double*)malloc(n * sizeof(double));

  if (info != 0) {
    printf("Construction failed ...\n");
    goto free_mem;
  }
  printf("Construction ok ...\n");

  NumericsMatrix* M1 = NULL;

  printf("test 1 ...\n");
  NumericsMatrix* Id = NM_eye(10);
  // NM_scal(Id, 5.0);
  n = Id->size0;
  for (int j = 0; j < n; j++) {
    b[j] = 2.0 * j;
    // NM_set_value(Id, j,j, 2.0*j);
  }
  info = test_NM_LDLT_refine_unit(Id, b);
  NM_free(Id);
  if (info != 0) {
    goto free_mem;
  }

  printf("test 1 ...ok \n");

  printf("test 2 ...\n");
  NumericsMatrix* Z = NM_create(NM_SPARSE, 2, 2);
  NM_triplet_alloc(Z, 0);
  Z->sparse->origin = NSM_TRIPLET;
  NM_entry(Z, 0, 0, 2.0);
  NM_entry(Z, 1, 1, 2.0);
  NM_entry(Z, 0, 1, 1.0);
  NM_entry(Z, 1, 0, 1.0);
  info = test_NM_LDLT_refine_unit(Z, b);
  NM_free(Z);
  if (info != 0) {
    goto free_mem;
  }
  printf("test 2 ... ok\n");

  /* printf("test 3 ...\n"); */
  /* M1 = NMM[0]; */
  /* NumericsMatrix * M1T = NM_transpose(M1); */
  /* NumericsMatrix * C = NM_create_with_data(NM_DENSE, M1->size0, M1->size1,
   * calloc((size_t)(M1->size0) * (M1->size1), sizeof(double))); */
  /* NM_gemm(1.0, M1, M1T, 0.0, C); */
  /* //NM_display(C); */
  /* n = M1->size0; */
  /* for(int j=0; j < n; j++) */
  /*   b[j] =1.0; */
  /* info = test_NM_LDLT_refine_unit(C, b); */
  /* if(info != 0) return info; */
  /* NM_free(M1T); */
  /* NM_free(C); */
  /* printf("test 3 ...ok \n"); */

  /* M1=NMM[1]; */
  /* M1T = NM_transpose(M1); */
  /* C = NM_create(NM_SPARSE_BLOCK,M1->size0,M1->size1); */
  /* NM_gemm(1.0, M1, M1T, 0.0, C); */
  /* n = M1->size0; */
  /* b = (double*)malloc(n* sizeof(double)); */
  /* for (int j=0; j < n; j++) */
  /*   b[j] =1.0; */
  /* info = test_LDLT_refine_unit_unit(C, b); */
  /* if (info != 0) return info; */

  /* printf("test 5 ...\n"); */
  /* M1 = test_matrix_5(); */
  /* M1T = NM_transpose(M1); */
  /* C = NM_create(NM_SPARSE,M1->size0,M1->size1); */
  /* NM_triplet_alloc(C,0); */
  /* C->sparse->origin= NSM_TRIPLET; */
  /* NM_gemm(1.0, M1, M1T, 0.0, C); */
  /* n = M1->size0; */
  /* for(int j=0; j < n; j++) */
  /*   b[j] =1.0; */
  /* info = test_NM_LDLT_refine_unit(C, b); */
  /* if(info != 0) return info; */
  /* printf("test 5 ... ok\n"); */

free_mem:
  free(b);

  printf("End of NM_LDLT...\n");

  /* free memory */

  for (i = 0; i < nmm; i++) {
    NM_free(NMM[i]);
  }
  free(NMM);
  printf("========= End Numerics tests for NumericsMatrix (test_NM_LDLT_refine) ========= \n");
  return info;
}

#endif

static int test_NM_LU_refine_unit(NumericsMatrix* M, double* b) {
  int n = M->size0;
  int info = -1;
  double* y_save = (double*)malloc(n * sizeof(double));
  for (int j = 0; j < n; j++) y_save[j] = b[j];

  printf("LU refine preserving matrix\n");

  double* y = (double*)malloc(n * sizeof(double));
  for (int j = 0; j < n; j++) y[j] = b[j];

  NSM_linear_solver_params* p = NSM_linearSolverParams(M);
#if defined(WITH_MUMPS)
  p->solver = NSM_MUMPS;
  NM_MUMPS_set_verbosity(M, 1);
#elif defined(WITH_MA57)
  p->solver = NSM_HSL;
#else
  p->solver = NSM_CSPARSE;
#endif

  double res;

  NM_preserve(M);
  // NM_display(M);

  NM_LU_refine(M, b, 1e-12, 10, &res);
  // NV_display(b,n);
  // NV_display(y_save,n);
  NM_gemv(-1.0, M, b, 1.0, y);
  res = NV_nrm2(n, y);

  printf("residual = %e\n", res);
  if (fabs(res) >= sqrt(DBL_EPSILON)) {
    info = 1;
    goto free_mem;
  } else
    info = 0;

#if defined(WITH_MA57)
  p = NSM_linearSolverParams(M->destructible);
  LBL_Data* lbl = (LBL_Data*)p->linear_solver_data;
  printf("Norm of scaled residuals lbl->ma57->rinfo[10-1] = %e \n", lbl->ma57->rinfo[10 - 1]);
  printf("Number of refinement iteration lbl->ma57->info[30-1] = %i \n",
         lbl->ma57->info[30 - 1]);
#endif

  printf("LU refine without preserving matrix\n");
  NM_unpreserve(M);

#ifdef WITH_OPENSSL
  NM_clear_values_sha1(M);
#endif

  for (int j = 0; j < n; j++) {
    b[j] = y_save[j];
    y[j] = b[j];
  }
  NumericsMatrix* M_copy = NM_copy(M);
  NM_LU_refine(M, b, 1e-12, 10, &res);
  // NV_display(b,n);
  NM_gemv(-1.0, M_copy, b, 1.0, y);
  res = NV_nrm2(n, y);
  printf("residual = %e\n", res);
  if (fabs(res) >= sqrt(DBL_EPSILON)) {
    info = 1;
    NM_free(M_copy);

    goto free_mem;
  } else
    info = 0;

  printf("LU refine with given factors\n");

  for (int j = 0; j < n; j++) {
    y[j] = 3.0 * y_save[j];
    b[j] = y[j];
  }
  NM_LU_refine(M, b, 1e-16, 10, &res);
  // NV_display(b,n);
  NM_gemv(-1.0, M_copy, b, 1.0, y);
  res = NV_nrm2(n, y);
  printf("residual = %e\n", res);
  NM_free(M_copy);

  if (fabs(res) >= sqrt(DBL_EPSILON)) {
    info = 1;

    goto free_mem;
  } else
    info = 0;

free_mem:

  free(y);
  free(y_save);

  return info;
}

static int test_NM_LU_refine(void) {
  printf(
      "========= Starts Numerics tests for NumericsMatrix (test_NM_LU_refine)  ========= "
      "\n");

  int i, nmm = 4;
  NumericsMatrix** NMM = (NumericsMatrix**)malloc(nmm * sizeof(NumericsMatrix*));
  int info = test_build_first_4_NM(NMM);

  if (info != 0) {
    printf("Construction failed ...\n");
    goto free_mem;
  }
  printf("Construction ok ...\n");

  NumericsMatrix* M1 = NULL;
  double* b = NULL;

  int n = 10;
  b = (double*)malloc(n * sizeof(double));

  printf("test 1 ...\n");
  NumericsMatrix* Id = NM_eye(10);
  // NM_scal(Id, 5.0);
  n = Id->size0;
  for (int j = 0; j < n; j++) {
    b[j] = 2.0 * j;
    // NM_set_value(Id, j,j, 2.0*j);
  }
  info = test_NM_LU_refine_unit(Id, b);
  if (info != 0) {
    free(b);
    goto free_mem;
  }

  NM_free(Id);
  printf("test 1 ...ok \n");

  printf("test 2 ...\n");
  NumericsMatrix* Z = NM_create(NM_SPARSE, 2, 2);
  NM_triplet_alloc(Z, 0);
  Z->sparse->origin = NSM_TRIPLET;
  NM_entry(Z, 0, 0, 2.0);
  NM_entry(Z, 1, 1, 2.0);
  NM_entry(Z, 0, 1, 1.0);
  NM_entry(Z, 1, 0, 1.0);
  info = test_NM_LU_refine_unit(Z, b);
  NM_free(Z);
  if (info != 0) {
    free(b);
    goto free_mem;
  }

  printf("test 2 ... ok\n");

  /* printf("test 3 ...\n"); */
  /* M1 = NMM[0]; */
  /* NumericsMatrix * M1T = NM_transpose(M1); */
  /* NumericsMatrix * C = NM_create_with_data(NM_DENSE, M1->size0, M1->size1,
   * calloc((size_t)(M1->size0) * (M1->size1), sizeof(double))); */
  /* NM_gemm(1.0, M1, M1T, 0.0, C); */
  /* //NM_display(C); */
  /* n = M1->size0; */
  /* for(int j=0; j < n; j++) */
  /*   b[j] =1.0; */
  /* info = test_NM_LU_refine_unit(C, b); */
  /* if(info != 0) return info; */
  /* NM_free(M1T); */
  /* NM_free(C); */
  /* printf("test 3 ...ok \n"); */

  /* M1=NMM[1]; */
  /* M1T = NM_transpose(M1); */
  /* C = NM_create(NM_SPARSE_BLOCK,M1->size0,M1->size1); */
  /* NM_gemm(1.0, M1, M1T, 0.0, C); */
  /* n = M1->size0; */
  /* b = (double*)malloc(n* sizeof(double)); */
  /* for (int j=0; j < n; j++) */
  /*   b[j] =1.0; */
  /* info = test_LU_refine_unit_unit(C, b); */
  /* if (info != 0) return info; */

  /* printf("test 5 ...\n"); */
  /* M1 = test_matrix_5(); */
  /* M1T = NM_transpose(M1); */
  /* C = NM_create(NM_SPARSE,M1->size0,M1->size1); */
  /* NM_triplet_alloc(C,0); */
  /* C->sparse->origin= NSM_TRIPLET; */
  /* NM_gemm(1.0, M1, M1T, 0.0, C); */
  /* n = M1->size0; */
  /* for(int j=0; j < n; j++) */
  /*   b[j] =1.0; */
  /* info = test_NM_LU_refine_unit(C, b); */
  /* if(info != 0) return info; */
  /* printf("test 5 ... ok\n"); */

  printf("test 6 ...\n");

  NumericsMatrix* C = NM_new_from_filename("./data/J_IPM_LU.dat");
  n = C->size0;
  free(b);
  b = NULL;
  b = (double*)malloc(n * sizeof(double));
  for (int j = 0; j < n; j++) b[j] = 1.0;
  info = test_NM_LU_refine_unit(C, b);
  NM_free(C);
  if (info != 0) {
    free(b);
    goto free_mem;
  }
  printf("test 6 ... ok\n");

  free(b);

  printf("End of NM_LU...\n");

  /* free memory */
free_mem:
  for (i = 0; i < nmm; i++) {
    NM_free(NMM[i]);
  }
  free(NMM);
  printf("========= End Numerics tests for NumericsMatrix (test_NM_LU_refine) ========= \n");
  return info;
}

static int test_NM_create_adjacency_graph(void) {
  printf(
      "========= Starts Numerics tests for NumericsMatrix (test_NM_create_adjacency_graph)  "
      "========= \n");

  int info = 0;
  printf("test 1 ...\n");
  NumericsMatrix* Id = NM_eye(10);
  struct Graph* graph = NM_create_adjacency_graph(Id);
  struct connectedcomponent_node* list = NM_compute_connectedcomponents(Id);
  info = 0;
  NM_free(Id);
  list = free_connectedcomponents(list);
  graph = free_graph(graph);
  if (info != 0) return info;

  printf("test 1 ...ok \n");

  printf("test 2 ...\n");
  NumericsMatrix* Z = NM_create(NM_SPARSE, 2, 2);
  NM_triplet_alloc(Z, 0);
  Z->sparse->origin = NSM_TRIPLET;
  NM_entry(Z, 0, 0, 2.0);
  NM_entry(Z, 1, 1, 2.0);
  NM_entry(Z, 0, 1, 1.0);
  NM_entry(Z, 1, 0, 1.0);
  graph = NM_create_adjacency_graph(Z);
  list = NM_compute_connectedcomponents(Z);
  info = 0;
  NM_free(Z);
  list = free_connectedcomponents(list);
  graph = free_graph(graph);
  printf("test 2 ...ok \n");

  printf("test 3 ...\n");
  NumericsMatrix* M1 = test_matrix_5();
  graph = NM_create_adjacency_graph(M1);
  list = NM_compute_connectedcomponents(M1);

  size_t block_number;
  size_t* blocksizes = NULL;
  int is_diagonal_block_matrix = NM_is_diagonal_block_matrix(M1, &block_number, &blocksizes);

  if (is_diagonal_block_matrix) {
    printf("the matrix is block diagonal\n");
    printf("block_number = %zu\n", block_number);
    /* for (size_t k = 0; k < block_number; k++) */
    /*   printf("blocksize[%i] = %i\n", k , (blocksizes)[k]); */
  } else
    printf("the matrix is not block diagonal\n");

  NM_free(M1);
  list = free_connectedcomponents(list);
  graph = free_graph(graph);
  if (info != 0) return info;

  free(blocksizes);
  blocksizes = NULL;
  printf("test 3 ... ok\n");

  printf("test 4 ...\n");

  FILE* finput = fopen("./data/M_3Drigidbodies.dat", "r");
  NumericsMatrix* Mass = NM_new_from_file(finput);
  fclose(finput);
  // NM_display(Mass);
  graph = NM_create_adjacency_graph(Mass);
  list = NM_compute_connectedcomponents(Mass);

  is_diagonal_block_matrix = NM_is_diagonal_block_matrix(Mass, &block_number, &blocksizes);
  free(blocksizes);
  blocksizes = NULL;

  if (is_diagonal_block_matrix) {
    printf("the matrix is block diagonal\n");
    printf("block_number = %zu\n", block_number);
    /* for (size_t k = 0; k < block_number; k++) */
    /*   printf("blocksize[%i] = %i\n", k , (blocksizes)[k]); */
  } else
    printf("the matrix is not block diagonal\n");

  NM_free(Mass);
  list = free_connectedcomponents(list);
  graph = free_graph(graph);
  if (info != 0) return info;
  printf("test 4 ... ok\n");

  printf("test 5 ...\n");
  Z = NM_create(NM_SPARSE, 5, 5);
  NM_triplet_alloc(Z, 0);
  Z->sparse->origin = NSM_TRIPLET;
  NM_entry(Z, 0, 0, 2.0);
  NM_entry(Z, 1, 1, 2.0);
  NM_entry(Z, 0, 1, 1.0);
  NM_entry(Z, 1, 0, 1.0);

  NM_entry(Z, 2, 2, 2.0);
  NM_entry(Z, 3, 3, 2.0);
  NM_entry(Z, 2, 3, 1.0);
  NM_entry(Z, 3, 3, 1.0);

  NM_entry(Z, 0, 4, 1.0);
  NM_entry(Z, 4, 0, 1.0);

  graph = NM_create_adjacency_graph(Z);
  list = NM_compute_connectedcomponents(Z);

  is_diagonal_block_matrix = NM_is_diagonal_block_matrix(Z, &block_number, &blocksizes);

  if (is_diagonal_block_matrix) {
    printf("the matrix is block diagonal\n");
    printf("block_number = %zu\n", block_number);
    /* for (size_t k = 0; k < block_number; k++) */
    /*   printf("blocksize[%i] = %i\n", k , (blocksizes)[k]); */
  } else
    printf("the matrix is not block diagonal\n");

  NM_free(Z);
  list = free_connectedcomponents(list);
  graph = free_graph(graph);

  printf("test 5 ...ok \n");

  return info;
}

int main(int argc, char* argv[]) {
#ifdef SICONOS_HAS_MPI
  MPI_Init(&argc, &argv);
#endif

  int info = NM_read_write_test();

  info += NM_add_to_diag3_test_all();

  info += to_dense_test();

  info += NM_gemm_test_all();

  info += NM_gemm_test_all2();

  info += NM_row_prod_test();

  info += NM_row_prod_no_diag_test_all();

  info += NM_row_prod_no_diag_non_square_test();

  info += test_NM_row_prod_non_square_test();

  info += NM_insert_dense_test();

  info += NM_insert_sparse_test();

  info += test_NM_row_prod_non_square_test();

  info += test_NM_iterated_power_method();

  info += test_NM_scal();

  info += test_NM_compute_balancing_matrices();
  info += test_NM_compute_balancing_matrices_sym();
  info += test_NM_compute_balancing_matrices_rectangle();
  info += test_NM_max_by_columns_and_rows();

  info += test_NM_inv();
  info += NM_inverse_diagonal_block_matrix_test();

  info += test_NM_gesv_expert();
  info += test_NM_posv_expert();

  info += test_NM_LU_solve();
  info += test_NM_LU_solve_matrix_rhs();
  info += test_NM_Cholesky_solve_matrix_rhs();
  info += test_NM_Cholesky_solve();
  info += test_NM_Cholesky_solve_vs_posv_expert();
  info += test_NM_LU_solve_after_preserved_Cholesky();
  info += test_NM_LDLT_solve();

#ifdef WITH_MA57
  info += test_NM_LDLT_refine();
#endif
#ifdef WITH_MUMPS
  info += test_NM_LDLT_refine();
#endif

  info += test_NM_LU_refine();

#ifdef WITH_OPENSSL
  info += test_NM_compute_values_sha1();
  info += test_NM_check_values_sha1();
#endif

  info += test_NM_create_adjacency_graph();

#ifdef SICONOS_HAS_MPI
  MPI_Finalize();
#endif

  printf("info = %i\n", info);
  return info;
}
