// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/* NM_pcg_jacobi (Jacobi preconditioned conjugate gradient) against the direct solve, and
   CSparseMatrix_chol_symbolic_cost (predicted size of the Cholesky factor). */

#include <math.h>    // for fabs
#include <stdio.h>   // for printf
#include <stdlib.h>  // for free

#include "CSparseMatrix.h"   // for CSparseMatrix_chol_symbolic_cost
#include "NumericsMatrix.h"  // for NM_pcg_jacobi, NM_create...
#include "NumericsSparseMatrix.h"
#include "NumericsVector.h"  // for NV_alloc

/* 2D Laplacian on a k x k grid with a variable diagonal (SPD), sparse (triplet origin) */
static NumericsMatrix* laplacian(int k) {
  const int n = k * k;
  NumericsMatrix* A = NM_create(NM_SPARSE, n, n);
  NM_triplet_alloc(A, 5 * n);
  A->sparse->origin = NSM_TRIPLET;
  for (int i = 0; i < k; i++)
    for (int j = 0; j < k; j++) {
      const int p = i * k + j;
      NM_entry(A, p, p, 4.0 + 10.0 * (double)(p % 7));
      if (i > 0) NM_entry(A, p, p - k, -1.0);
      if (i < k - 1) NM_entry(A, p, p + k, -1.0);
      if (j > 0) NM_entry(A, p, p - 1, -1.0);
      if (j < k - 1) NM_entry(A, p, p + 1, -1.0);
    }
  return A;
}

int main(void) {
  int failed = 0;
  const int k = 30, n = k * k;
  NumericsMatrix* A = laplacian(k);
  double* b = NV_alloc(n);
  double* x = NV_alloc(n);
  double* xd = NV_alloc(n);
  for (int i = 0; i < n; i++) b[i] = 1.0 + (double)(i % 5);

  /* direct solve of a copy */
  NumericsMatrix* Ad = NM_copy(A);
  for (int i = 0; i < n; i++) xd[i] = b[i];
  if (NM_LU_solve(Ad, xd, 1)) {
    printf("direct solve failed\n");
    failed = 1;
  }

  /* converged CG: close to the direct solution */
  int iter = 0;
  int info = NM_pcg_jacobi(A, b, x, 1e-12, 1000, &iter);
  double err = 0.0, nx = 0.0;
  for (int i = 0; i < n; i++) {
    err = fmax(err, fabs(x[i] - xd[i]));
    nx = fmax(nx, fabs(xd[i]));
  }
  printf("sparse: info %d, %d iterations, max |x - x_direct| / max |x_direct| = %.2e\n", info,
         iter, err / nx);
  if (info != 0 || err > 1e-9 * nx) failed = 1;

  /* dense storage: same solution */
  NumericsMatrix* Ad2 = NM_create(NM_DENSE, n, n);
  NM_to_dense(A, Ad2);
  info = NM_pcg_jacobi(Ad2, b, x, 1e-12, 1000, &iter);
  err = 0.0;
  for (int i = 0; i < n; i++) err = fmax(err, fabs(x[i] - xd[i]));
  printf("dense: info %d, %d iterations, relative error %.2e\n", info, iter, err / nx);
  if (info != 0 || err > 1e-9 * nx) failed = 1;

  /* not converged in max_iter: 1 */
  info = NM_pcg_jacobi(A, b, x, 1e-12, 2, &iter);
  printf("max_iter 2: info %d, %d iterations\n", info, iter);
  if (info != 1 || iter != 2) failed = 1;

  /* nonpositive diagonal entry: -1 */
  NM_entry(Ad2, 3, 3, -1.0);
  info = NM_pcg_jacobi(Ad2, b, x, 1e-12, 1000, &iter);
  printf("negative diagonal: info %d\n", info);
  if (info != -1) failed = 1;

  /* zero right-hand side: x = 0 at once */
  for (int i = 0; i < n; i++) b[i] = 0.0;
  info = NM_pcg_jacobi(A, b, x, 1e-12, 1000, &iter);
  if (info != 0 || iter != 0 || NV_max(x, n) != 0.0) failed = 1;

  /* symbolic cost: a tridiagonal matrix has no fill-in, nnz(L) = 2 n - 1 */
  const int m = 50;
  NumericsMatrix* T = NM_create(NM_SPARSE, m, m);
  NM_triplet_alloc(T, 3 * m);
  T->sparse->origin = NSM_TRIPLET;
  for (int i = 0; i < m; i++) {
    NM_entry(T, i, i, 2.0);
    if (i > 0) NM_entry(T, i, i - 1, -1.0);
    if (i < m - 1) NM_entry(T, i, i + 1, -1.0);
  }
  double lnz = 0.0, flops = 0.0;
  info = CSparseMatrix_chol_symbolic_cost(NM_csc(T), &lnz, &flops);
  printf("tridiagonal: info %d, nnz(L) %g (expected %d), flops %g\n", info, lnz, 2 * m - 1,
         flops);
  if (info || lnz != 2 * m - 1) failed = 1;
  /* the 2D Laplacian fills in */
  info = CSparseMatrix_chol_symbolic_cost(NM_csc(A), &lnz, &flops);
  const double nnz_tril = 0.5 * ((double)NM_csc(A)->p[n] + n);
  printf("laplacian: info %d, nnz(L) %g, nnz(tril(A)) %g\n", info, lnz, nnz_tril);
  if (info || !(lnz > nnz_tril)) failed = 1;
  /* a triplet matrix is refused */
  if (!CSparseMatrix_chol_symbolic_cost(T->sparse->triplet, &lnz, &flops)) failed = 1;

  NM_free(A);
  NM_free(Ad);
  NM_free(Ad2);
  NM_free(T);
  free(b);
  free(x);
  free(xd);
  printf("test_NM_pcg_jacobi: %s\n", failed ? "FAILED" : "passed");
  return failed;
}
