// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "pinv.h"

#include <stdlib.h>  // for free, malloc

#include "NSSTools.h"       // for min
#include "SiconosBlas.h"    // for cblas_dgemm, CblasColMajor, CblasNoTrans
#include "SiconosLapack.h"  // for DGESVD, lapack_int
#include "numerics_errors.h"

/**
 * n : row number
 * m : col number
 * Warning n correspond to M in the LAPACK routine, and m to N.

 This routine computes the pseudo inverse of A and returns its conditionning.

 */
double pinv(double* A, int n, int m, double tolerance) {
  int dimS = min(n, m);
  double* S = (double*)malloc((size_t)dimS * sizeof(double));
  int LDU = n;
  double* U = (double*)malloc((size_t)(LDU * n) * sizeof(double));
  int LDVT = m;
  double* VT = (double*)malloc((size_t)(LDVT * m) * sizeof(double));
  lapack_int InfoDGSVD = -1;
  double* superb = (double*)malloc((size_t)(min(m, n) - 1) * sizeof(double));
  char JOBU = 'A', JOBVT = 'A';
  DGESVD(JOBU, JOBVT, n, m, A, n, S, U, LDU, VT, LDVT, superb, &InfoDGSVD);

  double conditioning = S[0] / S[dimS - 1];
  //   int rank = 0;
  for (int i = 0; i < dimS; i++) {
    if (S[i] > tolerance) {
      // rank++;
      S[i] = 1.0 / S[i];
    }
  }

  /*Compute the pseudo inverse */
  /* Costly version with full DGEMM*/
  double* Utranstmp = (double*)malloc((size_t)(n * m) * sizeof(double));
  for (int i = 0; i < dimS; i++) {
    for (int j = 0; j < n; j++) {
      Utranstmp[i + j * m] = S[i] * U[j + i * n];
    }
  }
  for (int i = dimS; i < m; i++) {
    for (int j = 0; j < n; j++) {
      Utranstmp[i + j * m] = 0.0;
    }
  }

  cblas_dgemm(CblasColMajor, CblasTrans, CblasNoTrans, m, n, m, 1.0, VT, m, Utranstmp, m, 0.0,
              A, m);
  /*     for (int i = 0;  i < n; i++){ */
  /*  for (int j = 0;  j < n; j++) */
  /*      { */
  /*   U[j+i*n] = S[i]*U[j+i*n]; */
  /*      } */
  /*     } */

  /*   for (int i = 0;  i < rank; i++){ */
  /*  for (int j = 0;  j < m; j++) */
  /*      { */

  /*   A[i+j*n] =0.0; */
  /*   for (int k = 0;  k < rank; k++){ */
  /*       A[i+j*n] += VT[k+i*n]*U[j+k*n]; */
  /*   } */
  /*      } */
  /*     } */

  free(U);
  free(VT);
  free(Utranstmp);
  free(S);
  free(superb);
  return conditioning;
}
