// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "NumericsVector.h"

#include <assert.h>
#include <math.h>    // for fabs
#include <stdio.h>   // for fprintf, printf, FILE, stderr
#include <stdlib.h>  // for exit, EXIT_FAILURE
/* #define DEBUG_NOCOLOR */
/* #define DEBUG_STDOUT */
/* #define DEBUG_MESSAGES */
#include "NumericsMatrix.h"
#include "SiconosBlas.h"
#include "float.h"
#include "siconos_debug.h"  // for DEBUG_PRINTF

/* BLAS level 1 on contiguous arrays */

void NV_copy(int n, const double* x, double* y) {
  if (n > 0) cblas_dcopy((blasint)n, x, 1, y, 1);
}

void NV_axpy(int n, double a, const double* x, double* y) {
  if (n > 0) cblas_daxpy((blasint)n, a, x, 1, y, 1);
}

void NV_scal(int n, double a, double* x) {
  if (n > 0) cblas_dscal((blasint)n, a, x, 1);
}

void NV_axpby(int n, double a, const double* x, double b, double* y) {
  if (n <= 0) return;
  if (b == 0.0) { /* y not read (vendor daxpby may compute 0 * y) */
    NV_copy(n, x, y);
    NV_scal(n, a, y);
    return;
  }
#if defined(HAS_MKL_CBLAS) || defined(OPENBLAS_CONFIG_H)
  cblas_daxpby((blasint)n, a, x, 1, b, y, 1);
#elif defined(HAS_ACCELERATE)
  catlas_daxpby((blasint)n, a, x, 1, b, y, 1);
#else /* not in reference CBLAS */
  for (int k = 0; k < n; k++) y[k] = a * x[k] + b * y[k];
#endif
}

double NV_dot(int n, const double* x, const double* y) {
  return n > 0 ? cblas_ddot((blasint)n, x, 1, y, 1) : 0.0;
}

double NV_nrm2(int n, const double* x) { return n > 0 ? cblas_dnrm2((blasint)n, x, 1) : 0.0; }

int NV_iamax(int n, const double* x) {
  return n > 0 ? (int)cblas_idamax((blasint)n, x, 1) : 0;
}

/* Operations built on BLAS */

void NV_insert(double* x, const int xSize, const double* const y, const int ySize, int i) {
  assert(xSize >= ySize);
  assert(i + ySize <= xSize);
  (void)xSize;
  NV_copy(ySize, y, x + i);
}

double NV_norm_2(const double* const vec, const int vecSize) { return NV_nrm2(vecSize, vec); }

double NV_norm_inf(const double* const vec, const int vecSize) {
  return vecSize > 0 ? fabs(vec[NV_iamax(vecSize, vec)]) : 0.0;
}

void NV_block_norm_2(const double* const vec, int block_size, int n_blocks, double* out) {
  assert(block_size > 0);
  assert(n_blocks >= 0);
  for (int i = 0; i < n_blocks; ++i) out[i] = NV_nrm2(block_size, &vec[i * block_size]);
}

void NV_cone_norms_3d(const double* const vec, int nc, double* out) {
  NV_block_norm_2(vec, 3, nc, out);
}

void NV_cone_tangential_norms_3d(const double* const vec, int nc, double* out) {
  for (int i = 0; i < nc; ++i) out[i] = NV_nrm2(2, &vec[3 * i + 1]);
}

void NV_dott(const double* const vec1, const double* const vec2, const int vecSize,
             NumericsMatrix* out) {
  if (out->storageType == NM_DENSE && out->dense) {
    NV_memzero(out->dense, vecSize * out->size0);
    if (vecSize > 0)
      cblas_dger(CblasColMajor, (blasint)vecSize, (blasint)vecSize, 1.0, vec1, 1, vec2, 1,
                 out->dense, (blasint)out->size0);
    return;
  }
  for (int i = 0; i < vecSize; ++i)
    for (int j = 0; j < vecSize; ++j) NM_entry(out, i, j, vec1[i] * vec2[j]);
}

/* Element-wise operations */

void NV_add(const double* const vec1, const double* const vec2, const int vecSize,
            double* out) {
  for (int i = 0; i < vecSize; ++i) out[i] = vec1[i] + vec2[i];
}

void NV_sub(const double* const vec1, const double* const vec2, const int vecSize,
            double* out) {
  for (int i = 0; i < vecSize; ++i) out[i] = vec1[i] - vec2[i];
}

/* Reductions */

double NV_max(const double* const vec, const int vecSize) {
  double max_elem = -DBL_MAX;
  for (int i = 0; i < vecSize; ++i)
    if (vec[i] > max_elem) max_elem = vec[i];
  return max_elem;
}

/* Tests */

bool NV_equal(double* x, double* y, int n, double tol) {
  for (int i = 0; i < n; i++) {
    if (fabs(x[i] - y[i]) >= tol || (isnan(x[i]) && !isnan(y[i])) ||
        (!isnan(x[i]) && isnan(y[i]))) {
      DEBUG_PRINTF("error %i = %e\n", i, fabs(x[i]) - y[i]);
      return false;
    }
  }
  return true;
}

int NV_isnan(const double* const vec, const int vecSize) {
  for (int i = 0; i < vecSize; ++i)
    if (isnan(vec[i])) return 1;
  return 0;
}

/* Output */

void NV_display(const double* const m, int nRow) {
  int lin;
  printf("[");
  if (nRow == 0) {
    printf("]\n");
  }
  for (lin = 0; lin < nRow; lin++) {
    printf(" %.15e", m[lin]);
    if (lin != nRow - 1)
      printf(", ");
    else
      printf("]\n");
  }
}

void NV_write_in_file_python(double* m, int nRow, FILE* file) {
  assert(m);
  fprintf(file, "size = %d; \n", nRow);
  fprintf(file, "data= [");
  for (int i = 0; i < nRow; i++) {
    fprintf(file, "%32.24e,\t ", m[i]);
  }
  fprintf(file, "]");
}
