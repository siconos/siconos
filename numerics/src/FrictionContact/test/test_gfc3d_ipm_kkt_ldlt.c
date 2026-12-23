// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/* LDL^T solves with the fixed-pattern Newton matrix of GFC3D_IPM_FP (gfc3d_ipm_kkt), after
 * updates of its values in place (gfc3d_ipm_kkt_update), for each LDL^T solver of the build
 * (CSparse, and MUMPS when numerics is built with it).
 *
 * Regression test: gfc3d_ipm_kkt_update writes the values of JR in its compressed columns.
 * The LDL^T of MUMPS is given the half triplet of the matrix, a storage derived from the
 * compressed columns and rebuilt only when their version is newer: without the version
 * increment, MUMPS factorized the JR of the first update at every iteration of IPM_FP
 * (relative residual about 1 after the second update; CSparse reads the compressed columns and
 * was not affected).
 *
 * Small problem: m = 12 dofs, n = 4 contacts, -M tridiagonal (M symmetric positive definite),
 * H (nd x m) with three columns per contact. Reference matrix built independently, dense:
 * B = Qp H column by column (Qp z = Qx50y(p2, z)), JR = [-M, B^T; B, I]. Checks, after each of
 * three updates with different scaling points p2: the values of JR (to 1e-14 relative) and the
 * residual |JR_ref x - b| / |b| of NM_LDLT_solve (to 1e-12).
 */

#include <math.h>    // for fabs, sqrt
#include <stdio.h>   // for printf
#include <stdlib.h>  // for calloc, free

#include "CSparseMatrix.h"
#include "JordanAlgebra.h"
#include "NumericsMatrix.h"
#include "NumericsSparseMatrix.h"
#include "NumericsVector.h"
#include "gfc3d_ipm_kkt.h"

#define NDOF 12
#define NC 4
#define ND (3 * NC)
#define NJ (NDOF + ND)

/* -M (sparse, triplet origin): M tridiagonal, diagonal 4 + i / m, off-diagonal -1 */
static NumericsMatrix* minus_M_new(void) {
  NumericsMatrix* A = NM_create(NM_SPARSE, NDOF, NDOF);
  NM_triplet_alloc(A, 3 * NDOF);
  A->sparse->origin = NSM_TRIPLET;
  for (int i = 0; i < NDOF; i++) {
    NM_entry(A, i, i, -(4.0 + (double)i / NDOF));
    if (i + 1 < NDOF) {
      NM_entry(A, i, i + 1, 1.0);
      NM_entry(A, i + 1, i, 1.0);
    }
  }
  return A;
}

/* H (nd x m): contact c touches the dofs 3c, 3c + 1, 3c + 2 (mod m) and 3c + 5 (mod m) */
static double H_value(int row, int col) {
  const int c = row / 3, k = row % 3;
  const int cols[3] = {(3 * c) % NDOF, (3 * c + 1) % NDOF, (3 * c + 5) % NDOF};
  for (int j = 0; j < 3; j++)
    if (cols[j] == col) return (k == 0 ? 1.0 : 0.5) * (1.0 + 0.1 * (j + 1) + 0.03 * row);
  return 0.0;
}

static NumericsMatrix* H_new(void) {
  NumericsMatrix* H = NM_create(NM_SPARSE, ND, NDOF);
  NM_triplet_alloc(H, 3 * ND);
  H->sparse->origin = NSM_TRIPLET;
  for (int i = 0; i < ND; i++)
    for (int j = 0; j < NDOF; j++)
      if (H_value(i, j) != 0.0) NM_entry(H, i, j, H_value(i, j));
  return H;
}

/* scaling point of update s: interior of the second-order cone, |p_T| < p_N */
static void scaling_point(int s, double* p2) {
  for (int c = 0; c < NC; c++) {
    p2[3 * c] = 1.0 + 0.5 * s + 0.2 * c;
    p2[3 * c + 1] = 0.3 * cos(1.0 + s + c);
    p2[3 * c + 2] = 0.4 * sin(2.0 + s + 2 * c);
  }
}

/* dense reference JR = [-M, B^T; B, I], B = Qp H (column-major, NJ x NJ) */
static void reference_JR(const double* p2, double* J) {
  for (int k = 0; k < NJ * NJ; k++) J[k] = 0.0;
  for (int i = 0; i < NDOF; i++) {
    J[i + i * NJ] = -(4.0 + (double)i / NDOF);
    if (i + 1 < NDOF) {
      J[i + (i + 1) * NJ] = 1.0;
      J[(i + 1) + i * NJ] = 1.0;
    }
  }
  double h[ND], b[ND];
  for (int col = 0; col < NDOF; col++) {
    for (int i = 0; i < ND; i++) h[i] = H_value(i, col);
    Qx50y(p2, h, ND, NC, b); /* column col of B */
    for (int i = 0; i < ND; i++) {
      J[(NDOF + i) + col * NJ] = b[i];
      J[col + (NDOF + i) * NJ] = b[i];
    }
  }
  for (int i = 0; i < ND; i++) J[(NDOF + i) + (NDOF + i) * NJ] = 1.0;
}

/* max |JR - J_ref| / max |J_ref| over the entries of the compressed columns of JR (the other
   entries of J_ref are checked to be zero) */
static double values_error(NumericsMatrix* JR, const double* J_ref) {
  CSparseMatrix* C = NM_csc(JR);
  double* J = (double*)calloc(NJ * NJ, sizeof(double));
  for (CS_INT j = 0; j < C->n; j++)
    for (CS_INT p = C->p[j]; p < C->p[j + 1]; p++) J[C->i[p] + j * NJ] += C->x[p];
  double err = 0.0, nrm = 0.0;
  for (int k = 0; k < NJ * NJ; k++) {
    err = fmax(err, fabs(J[k] - J_ref[k]));
    nrm = fmax(nrm, fabs(J_ref[k]));
  }
  free(J);
  return err / nrm;
}

/* |J_ref x - b| / |b| */
static double residual(const double* J_ref, const double* x, const double* b) {
  double r2 = 0.0, b2 = 0.0;
  for (int i = 0; i < NJ; i++) {
    double r = -b[i];
    for (int j = 0; j < NJ; j++) r += J_ref[i + j * NJ] * x[j];
    r2 += r * r;
    b2 += b[i] * b[i];
  }
  return sqrt(r2 / b2);
}

static int run(NSM_linear_solver solver, const char* name) {
  NumericsMatrix* minus_M = minus_M_new();
  NumericsMatrix* H = H_new();
  gfc3d_ipm_kkt* kkt = gfc3d_ipm_kkt_new(minus_M, H, NC);
  if (!kkt) {
    printf("%s: gfc3d_ipm_kkt_new failed\n", name);
    NM_free(minus_M);
    NM_free(H);
    return 1;
  }
  NumericsMatrix* JR = gfc3d_ipm_kkt_JR(kkt);
  NSM_linearSolverParams(JR)->LDLT_solver = solver;

  int fail = 0;
  double p2[ND], x[NJ], b[NJ];
  double* J_ref = (double*)calloc(NJ * NJ, sizeof(double));
  for (int i = 0; i < NJ; i++) b[i] = cos(1.0 + i);
  for (int s = 0; s < 3; s++) {
    scaling_point(s, p2);
    gfc3d_ipm_kkt_update(kkt, H, p2);
    reference_JR(p2, J_ref);
    const double verr = values_error(JR, J_ref);
    const int info_f = gfc3d_ipm_kkt_factorize(kkt);
    NV_copy(NJ, b, x);
    const int info_s = info_f ? 1 : NM_LDLT_solve(JR, x, 1);
    const double res = info_s ? INFINITY : residual(J_ref, x, b);
    const int ok = verr <= 1e-14 && !info_f && !info_s && res <= 1e-12;
    printf("%s, update %d: values error %.1e, factorize %d, solve %d, residual %.1e %s\n",
           name, s, verr, info_f, info_s, res, ok ? "ok" : "FAILED");
    fail |= !ok;
  }
  free(J_ref);
  gfc3d_ipm_kkt_free(kkt);
  NM_free(minus_M);
  NM_free(H);
  return fail;
}

int main(void) {
  int fail = run(NSM_CSPARSE, "CSparse LDL^T");
  if (NSM_linear_solver_is_available(NSM_MUMPS))
    fail |= run(NSM_MUMPS, "MUMPS LDL^T");
  else
    printf("MUMPS LDL^T: numerics is not built with MUMPS, not tested\n");
  return fail;
}
