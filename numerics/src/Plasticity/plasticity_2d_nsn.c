// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*!\file plasticity_2d_nsn.c
 * \brief Global semi-smooth Newton method for plasticity problems (PLASTICITY_2D_NSN).
 *
 * Problem (cone coordinates, as given by plasticity_2d_driver after its change of
 * variables): find sigma with, for each element e,
 *
 *   Phi_e(sigma) = sigma_e - P_{K_e}(sigma_e - rho_e v_e(w)) = 0,   w = M sigma + q,
 *
 * v_e = w_e (Von Mises), v_e = w_e + theta_e ||w_eT|| e_N (Drucker-Prager, dilatancy),
 * rho_e = c ||M_ee^{-1}||_2 (default; c = 10 for the full Newton steps, 1 for the merit
 * phase) or c/||M_ee||_2. An element of the generalized
 * Jacobian of Phi is
 *
 *   H = I - J_P (I - R G M) = (I - J_P) + J_P R G M,
 *
 * J_P = blockdiag(J_P_e) (Jacobian of the projection at y_e = sigma_e - rho_e v_e),
 * R = blockdiag(rho_e I), G = blockdiag(dv_e/dw_e). H has the sparsity of M. The Newton
 * direction solves H d = -Phi (sparse LU).
 *
 * Newton system condensed on the velocities (PLASTICITY_NSN_NEWTON_SYSTEM, default when the
 * problem has a Schur structure M = C - B_2 A^{-1} B_1, see PlasticitySchurStructure and
 * docs/devel/PLASTICITY_NEWTON_LINEAR_SYSTEMS.tex): H d = -Phi is the Schur complement on
 * d of
 *
 *   [ A          B_1 ] [ u ]   [  0   ]
 *   [ J_P R G B_2  D ] [ d ] = [ -Phi ],   D = (I - J_P) + J_P R G C (3x3 blocks).
 *
 * Eliminating d element by element instead:
 *
 *   K_v u = B_1 D^{-1} Phi,  K_v = A - B_1 D^{-1} J_P R G B_2,  d = -D^{-1}(Phi + J_P R G B_2
 * u).
 *
 * K_v has the size and the nodal sparsity of A (a dynamic stiffness with the algorithmic
 * tangent of the elements): its LU is 17 to 20 times faster than the LU of H on the FEM
 * footing (2 900 to 30 600 T3). Its pattern does not change from one iteration (or call) to
 * the next: it is assembled element by element in a fixed pattern kept with its
 * factorization in the Schur structure (PlasticitySchurStructure::workspace), and
 * refactorized with NM_LU_refactorize (symbolic analysis kept; with KLU, the pivot sequence
 * too), PLASTICITY_NSN_NEWTON_FACTORIZATION (see NSNVelocityMatrix below). D_e is nonsingular
 * when C_e is symmetric positive definite and G_e = I (Von Mises, associated Drucker-Prager);
 * a singular D_e falls back to the reduced system.
 *
 * Globalization (PLASTICITY_NSN_GLOBALIZATION): full Newton steps (the plastic elements are
 * corrected all at once, like a primal-dual active set method; the residual is not
 * monotone), with a watchdog alternating phases of full steps and of merit steps: a full-step
 * phase ends after PLASTICITY_NSN_WATCHDOG_NO_PROGRESS steps without a new best error among
 * its iterates (or PLASTICITY_NSN_WATCHDOG_ITERATIONS steps), the merit phase restarts from
 * the best iterate and returns to full steps once the error has decreased by
 * PLASTICITY_NSN_WATCHDOG_DECREASE. The merit function is the QP objective
 * f = 1/2 s^T M s + q^T s (feasible iterates, projected arc search, projected gradient
 * fallback) for convex QP problems, 1/2 ||Phi||^2 otherwise (Armijo, Levenberg-Marquardt
 * direction (H^T H + lambda I) d = -H^T Phi, lambda = c ||Phi||, when the iteration stalls
 * or H is singular, nonsmooth_newton_levenberg_marquardt.h). The stopping test is
 * plasticity_2d_compute_error
 * (the error of the NSGS solvers).
 *
 * Continuation on q (PLASTICITY_NSN_CONTINUATION, default on,
 * nonsmooth_newton_continuation.h): when a first solve (at most
 * PLASTICITY_NSN_CONTINUATION_FIRST_MAX_ITER iterations) fails, the solutions of q(t) = q_0 +
 * t (q - q_0), q_0 = -M P_K(sigma_warm), are followed from t = 0 to 1 (large load steps of the
 * FEM problems: many elements turning plastic at once). See docs/devel/PLASTICITY.md.
 */

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "CSparseMatrix.h"
#include "NumericsMatrix.h"
#include "NumericsSparseMatrix.h"
#include "PlasticityProblem.h"
#include "Plasticity_options.h"
#include "SiconosBlas.h"
#include "SolverOptions.h"
#include "naming_conventions.h"
#include "nonsmooth_newton_continuation.h"
#include "nonsmooth_newton_levenberg_marquardt.h"
#include "numerics_errors.h"
#include "numerics_verbose.h"
#include "plasticity_2d_compute_error.h"
#include "plasticity_2d_druckerprager.h"
#include "plasticity_2d_local_newton.h"
#include "plasticity_2d_solvers.h"
#include "plasticity_2d_vonmises.h"
#include "projection_soc.h"
#include "solver_registry.h"

static double nsn_clock(void) {
  struct timespec t;
  clock_gettime(CLOCK_MONOTONIC, &t);
  return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec;
}

/* data of the global natural map */
typedef struct {
  PlasticityProblem* problem;
  NumericsMatrix* M; /* sparse copy (or problem->M if already sparse) */
  int n, nc;
  double* rho; /* per element */
  int ball;    /* Von Mises: 1 ball, 0 cylinder */
  double* w;   /* work: M sigma + q */
  double* y;   /* work: sigma - rho v */
  int reuse;   /* PLASTICITY_NSN_NEWTON_FACTORIZATION_REUSE */
} NSNData;

/* Phi(sigma); if JP, RG are not NULL, the blocks J_P_e and J_P_e rho_e G_e (column-major,
 * 9 values per element) and returns ||Phi|| */
static double nsn_natural_map(NSNData* d, const double* sigma, double* Phi, double* JP,
                              double* JPRG) {
  PlasticityProblem* problem = d->problem;
  cblas_dcopy(d->n, problem->q, 1, d->w, 1);
  NM_gemv(1.0, d->M, (double*)sigma, 1.0, d->w);
  double norm2 = 0.0;
  for (int e = 0; e < d->nc; e++) {
    const double* s = &sigma[3 * e];
    const double* w = &d->w[3 * e];
    double* y = &d->y[3 * e];
    double rho = d->rho[e];
    double G[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1}; /* dv/dw, column-major */
    double P[3], J[9];
    if (problem->model_type == PLASTICITY_MODEL_DRUCKER_PRAGER) {
      double eta = problem->model.drucker_prager->eta[e];
      double theta = problem->model.drucker_prager->theta[e];
      double nwT = sqrt(w[1] * w[1] + w[2] * w[2]);
      y[0] = s[0] - rho * (w[0] + theta * nwT);
      y[1] = s[1] - rho * w[1];
      y[2] = s[2] - rho * w[2];
      if (nwT > 0.0) {
        G[3] = theta * w[1] / nwT; /* row 0, column 1 */
        G[6] = theta * w[2] / nwT; /* row 0, column 2 */
      }
      P[0] = y[0];
      P[1] = y[1];
      P[2] = y[2];
      soc_projection_3d(P, eta);
      if (JP) plasticity_2d_DruckerPrager_projection_jacobian(y, eta, J);
    } else {
      double sigma_y = problem->model.von_mises->sigma_y[e];
      for (int i = 0; i < 3; i++) P[i] = y[i] = s[i] - rho * w[i];
      if (d->ball)
        plasticity_2d_projectionOnVonMisesBall(P, sigma_y);
      else
        plasticity_2d_projectionOnVonMises(P, sigma_y);
      if (JP) plasticity_2d_vonMises_projection_jacobian(d->ball, y, sigma_y, J);
    }
    for (int i = 0; i < 3; i++) {
      Phi[3 * e + i] = s[i] - P[i];
      norm2 += Phi[3 * e + i] * Phi[3 * e + i];
    }
    if (JP) {
      memcpy(&JP[9 * e], J, 9 * sizeof(double));
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) {
          double sum = 0.0;
          for (int k = 0; k < 3; k++) sum += J[i + 3 * k] * G[k + 3 * j];
          JPRG[9 * e + i + 3 * j] = rho * sum;
        }
    }
  }
  return sqrt(norm2);
}

/* inverse of a 3x3 matrix (column-major) by Gauss-Jordan elimination with partial pivoting;
 * returns 1 if a pivot is below DBL_EPSILON times the largest entry */
static int nsn_inverse3(const double* A, double* Ainv) {
  double a[3][6];
  double amax = 0.0;
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++) {
      a[i][j] = A[i + 3 * j];
      a[i][3 + j] = (i == j) ? 1.0 : 0.0;
      if (fabs(a[i][j]) > amax) amax = fabs(a[i][j]);
    }
  if (!(amax > 0.0)) return 1;
  for (int k = 0; k < 3; k++) {
    int p = k;
    for (int i = k + 1; i < 3; i++)
      if (fabs(a[i][k]) > fabs(a[p][k])) p = i;
    if (!(fabs(a[p][k]) > DBL_EPSILON * amax)) return 1;
    if (p != k)
      for (int j = 0; j < 6; j++) {
        double t = a[k][j];
        a[k][j] = a[p][j];
        a[p][j] = t;
      }
    double inv = 1.0 / a[k][k];
    for (int j = 0; j < 6; j++) a[k][j] *= inv;
    for (int i = 0; i < 3; i++)
      if (i != k) {
        double f = a[i][k];
        for (int j = 0; j < 6; j++) a[i][j] -= f * a[k][j];
      }
  }
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++) Ainv[i + 3 * j] = a[i][3 + j];
  return 0;
}

/* C = A B, 3x3 column-major */
static void nsn_mult3(const double* A, const double* B, double* C) {
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++) {
      double sum = 0.0;
      for (int k = 0; k < 3; k++) sum += A[i + 3 * k] * B[k + 3 * j];
      C[i + 3 * j] = sum;
    }
}

/* Newton matrix on the velocities in a fixed pattern, kept in PlasticitySchurStructure::
 * workspace between the iterations and the calls (PLASTICITY_NSN_NEWTON_FACTORIZATION_REUSE):
 *
 *   K_v = A - sum_e B_1(:, e) Z_e B_2(e, :),   Z_e = D_e^{-1} J_P R G (3x3),
 *
 * B_1(:, e) the 3 columns of element e (rows I_e), B_2(e, :) its 3 rows (columns J_e). The
 * pattern of K_v, that of A and of the blocks I_e x J_e (every entry of Z_e taken as nonzero),
 * is the same at every iteration: the values are written in place (A, then the dense block
 * B_1e Z_e B_2e of each element, at positions computed once) and the factorization reuses the
 * symbolic analysis, and with KLU the pivot sequence (NM_LU_refactorize). Before, K_v was
 * built at each iteration by two sparse products and a sum, with a new pattern (entries of
 * Z_e equal to zero dropped), and factorized from scratch. */
typedef struct {
  const NumericsMatrix *A, *B1, *B2; /* the structure it was built for */
  NumericsMatrix* K;                 /* pattern of K_v, its values and its factorization */
  CS_INT nnz_A;
  CS_INT* pos_A;    /* position in the values of K of each entry of A (csc order) */
  int nc, *ni, *nj; /* |I_e|, |J_e| */
  size_t *off_i, *off_j, *off_p;
  double *B1e, *B2e; /* |I_e| x 3 and 3 x |J_e| blocks (column-major) */
  CS_INT* pos;       /* |I_e| x |J_e| positions in the values of K (column-major) */
  double* T;         /* work: B_1e Z_e (max |I_e| x 3) */
} NSNVelocityMatrix;

static void nsn_velocity_matrix_free(void* p) {
  NSNVelocityMatrix* m = (NSNVelocityMatrix*)p;
  if (!m) return;
  NM_free(m->K);
  free(m->pos_A);
  free(m->ni);
  free(m->nj);
  free(m->off_i);
  free(m->off_j);
  free(m->off_p);
  free(m->B1e);
  free(m->B2e);
  free(m->pos);
  free(m->T);
  free(m);
}

/* NM_SPARSE matrix owning the compressed-column matrix C */
static NumericsMatrix* nsn_nm_of_csc(CSparseMatrix* C) {
  NumericsMatrix* A = NM_create(NM_SPARSE, (int)C->m, (int)C->n);
  NumericsSparseMatrix* sp = numericsSparseMatrix(A);
  sp->csc = C;
  sp->origin = NSM_CSC;
  return A;
}

static NSNVelocityMatrix* nsn_velocity_matrix_new(const PlasticitySchurStructure* s, int nc) {
  int n_v = s->n_v;
  CSparseMatrix* A = NM_csc(s->A);
  CSparseMatrix* B1 = NM_csc(s->B1);
  CSparseMatrix* B2t = cs_transpose(NM_csc(s->B2), 1); /* columns: rows of B_2 */
  if (!A || !B1 || !B2t) {
    if (B2t) cs_spfree(B2t);
    return NULL;
  }
  NSNVelocityMatrix* m = (NSNVelocityMatrix*)calloc(1, sizeof(NSNVelocityMatrix));
  m->A = s->A;
  m->B1 = s->B1;
  m->B2 = s->B2;
  m->nc = nc;
  m->ni = (int*)calloc((size_t)nc + 1, sizeof(int));
  m->nj = (int*)calloc((size_t)nc + 1, sizeof(int));
  m->off_i = (size_t*)calloc((size_t)nc + 1, sizeof(size_t));
  m->off_j = (size_t*)calloc((size_t)nc + 1, sizeof(size_t));
  m->off_p = (size_t*)calloc((size_t)nc + 1, sizeof(size_t));
  size_t nr1 = (size_t)(n_v > 0 ? n_v : 1);
  int* mark_i = (int*)malloc(nr1 * sizeof(int));
  int* mark_j = (int*)malloc(nr1 * sizeof(int));
  int* loc = (int*)malloc(nr1 * sizeof(int));
  for (int i = 0; i < n_v; i++) mark_i[i] = mark_j[i] = -1;
  /* |I_e| and |J_e| */
  for (int e = 0; e < nc; e++)
    for (int c = 3 * e; c < 3 * e + 3; c++) {
      for (CS_INT p = B1->p[c]; p < B1->p[c + 1]; p++)
        if (mark_i[B1->i[p]] != e) {
          mark_i[B1->i[p]] = e;
          m->ni[e]++;
        }
      for (CS_INT p = B2t->p[c]; p < B2t->p[c + 1]; p++)
        if (mark_j[B2t->i[p]] != e) {
          mark_j[B2t->i[p]] = e;
          m->nj[e]++;
        }
    }
  size_t max_i = 1;
  for (int e = 0; e < nc; e++) {
    m->off_i[e + 1] = m->off_i[e] + (size_t)m->ni[e];
    m->off_j[e + 1] = m->off_j[e] + (size_t)m->nj[e];
    m->off_p[e + 1] = m->off_p[e] + (size_t)m->ni[e] * (size_t)m->nj[e];
    if ((size_t)m->ni[e] > max_i) max_i = (size_t)m->ni[e];
  }
  int* rows = (int*)malloc((m->off_i[nc] + 1) * sizeof(int));
  int* cols = (int*)malloc((m->off_j[nc] + 1) * sizeof(int));
  m->B1e = (double*)calloc(3 * m->off_i[nc] + 1, sizeof(double));
  m->B2e = (double*)calloc(3 * m->off_j[nc] + 1, sizeof(double));
  m->T = (double*)malloc(3 * max_i * sizeof(double));
  /* rows I_e and the block B_1e, columns J_e and the block B_2e */
  for (int i = 0; i < n_v; i++) loc[i] = -1;
  for (int e = 0; e < nc; e++) {
    int k = 0, ne = m->ni[e];
    int* re = rows + m->off_i[e];
    double* b1 = m->B1e + 3 * m->off_i[e];
    for (int a = 0; a < 3; a++)
      for (CS_INT p = B1->p[3 * e + a]; p < B1->p[3 * e + a + 1]; p++) {
        CS_INT i = B1->i[p];
        if (loc[i] < 0) {
          loc[i] = k;
          re[k++] = (int)i;
        }
        b1[loc[i] + ne * a] += B1->x[p];
      }
    for (int kk = 0; kk < ne; kk++) loc[re[kk]] = -1;
    k = 0;
    int* ce = cols + m->off_j[e];
    double* b2 = m->B2e + 3 * m->off_j[e];
    for (int b = 0; b < 3; b++)
      for (CS_INT p = B2t->p[3 * e + b]; p < B2t->p[3 * e + b + 1]; p++) {
        CS_INT j = B2t->i[p];
        if (loc[j] < 0) {
          loc[j] = k;
          ce[k++] = (int)j;
        }
        b2[b + 3 * loc[j]] += B2t->x[p];
      }
    for (int kk = 0; kk < m->nj[e]; kk++) loc[ce[kk]] = -1;
  }
  cs_spfree(B2t);
  /* pattern: A and the blocks I_e x J_e (duplicates summed, rows sorted) */
  CS_INT nnz_A = A->p[A->n];
  CSparseMatrix* Tr = cs_spalloc(n_v, n_v, nnz_A + (CS_INT)m->off_p[nc] + 1, 1, 1);
  for (CS_INT j = 0; j < A->n; j++)
    for (CS_INT p = A->p[j]; p < A->p[j + 1]; p++) cs_entry(Tr, A->i[p], j, 0.0);
  for (int e = 0; e < nc; e++)
    for (int kk = 0; kk < m->nj[e]; kk++)
      for (int ii = 0; ii < m->ni[e]; ii++)
        cs_entry(Tr, rows[m->off_i[e] + ii], cols[m->off_j[e] + kk], 0.0);
  CSparseMatrix* C = cs_compress(Tr);
  cs_spfree(Tr);
  cs_dupl(C);
  CSparseMatrix* Ct = cs_transpose(C, 1);
  cs_spfree(C);
  C = cs_transpose(Ct, 1);
  cs_spfree(Ct);
  /* positions: column by column, row -> position in the column of K */
  CS_INT* colstart = (CS_INT*)calloc((size_t)n_v + 1, sizeof(CS_INT));
  for (int e = 0; e < nc; e++)
    for (int kk = 0; kk < m->nj[e]; kk++) colstart[cols[m->off_j[e] + kk] + 1]++;
  for (int j = 0; j < n_v; j++) colstart[j + 1] += colstart[j];
  CS_INT* fill = (CS_INT*)malloc(((size_t)n_v + 1) * sizeof(CS_INT));
  memcpy(fill, colstart, ((size_t)n_v + 1) * sizeof(CS_INT));
  int* bucket_e = (int*)malloc((m->off_j[nc] + 1) * sizeof(int));
  int* bucket_k = (int*)malloc((m->off_j[nc] + 1) * sizeof(int));
  for (int e = 0; e < nc; e++)
    for (int kk = 0; kk < m->nj[e]; kk++) {
      CS_INT q = fill[cols[m->off_j[e] + kk]]++;
      bucket_e[q] = e;
      bucket_k[q] = kk;
    }
  m->nnz_A = nnz_A;
  m->pos_A = (CS_INT*)malloc(((size_t)nnz_A + 1) * sizeof(CS_INT));
  m->pos = (CS_INT*)malloc((m->off_p[nc] + 1) * sizeof(CS_INT));
  CS_INT* where = (CS_INT*)malloc((size_t)(n_v > 0 ? n_v : 1) * sizeof(CS_INT));
  for (CS_INT j = 0; j < n_v; j++) {
    for (CS_INT p = C->p[j]; p < C->p[j + 1]; p++) where[C->i[p]] = p;
    for (CS_INT p = A->p[j]; p < A->p[j + 1]; p++) m->pos_A[p] = where[A->i[p]];
    for (CS_INT q = colstart[j]; q < colstart[j + 1]; q++) {
      int e = bucket_e[q], kk = bucket_k[q], ne = m->ni[e];
      for (int ii = 0; ii < ne; ii++)
        m->pos[m->off_p[e] + (size_t)ii + (size_t)ne * (size_t)kk] =
            where[rows[m->off_i[e] + ii]];
    }
  }
  m->K = nsn_nm_of_csc(C);
  free(where);
  free(bucket_e);
  free(bucket_k);
  free(fill);
  free(colstart);
  free(rows);
  free(cols);
  free(mark_i);
  free(mark_j);
  free(loc);
  return m;
}

/* the matrix kept in the Schur structure (built at the first call) */
static NSNVelocityMatrix* nsn_velocity_matrix(PlasticitySchurStructure* s, int nc) {
  NSNVelocityMatrix* m = (NSNVelocityMatrix*)s->workspace;
  if (m && (s->workspace_free != &nsn_velocity_matrix_free || m->A != s->A || m->B1 != s->B1 ||
            m->B2 != s->B2 || m->nc != nc)) {
    plasticitySchurStructure_clear_workspace(s);
    m = NULL;
  }
  if (!m) {
    m = nsn_velocity_matrix_new(s, nc);
    if (m) {
      s->workspace = m;
      s->workspace_free = &nsn_velocity_matrix_free;
    }
  }
  return m;
}

/* values of K_v = A - sum_e B_1e Z_e B_2e (Z: 9 values per element, column-major) */
static void nsn_velocity_matrix_fill(NSNVelocityMatrix* m, const double* Z) {
  CSparseMatrix* K = NM_csc(m->K);
  CSparseMatrix* A = NM_csc((NumericsMatrix*)m->A);
  double* x = K->x;
  memset(x, 0, (size_t)K->p[K->n] * sizeof(double));
  for (CS_INT p = 0; p < m->nnz_A; p++) x[m->pos_A[p]] += A->x[p];
  for (int e = 0; e < m->nc; e++) {
    int ne = m->ni[e], me = m->nj[e];
    const double* b1 = m->B1e + 3 * m->off_i[e];
    const double* b2 = m->B2e + 3 * m->off_j[e];
    const double* Ze = &Z[9 * e];
    const CS_INT* pos = m->pos + m->off_p[e];
    for (int a = 0; a < 3; a++)
      for (int ii = 0; ii < ne; ii++)
        m->T[ii + ne * a] =
            b1[ii] * Ze[3 * a] + b1[ii + ne] * Ze[1 + 3 * a] + b1[ii + 2 * ne] * Ze[2 + 3 * a];
    for (int kk = 0; kk < me; kk++) {
      double c0 = b2[3 * kk], c1 = b2[1 + 3 * kk], c2 = b2[2 + 3 * kk];
      for (int ii = 0; ii < ne; ii++)
        x[pos[ii + ne * kk]] -= m->T[ii] * c0 + m->T[ii + ne] * c1 + m->T[ii + 2 * ne] * c2;
    }
  }
  NM_set_LU_factorized(m->K, false); /* new values */
}

/* Newton direction condensed on the velocities (see the header of this file): dir solves
 * H dir = -Phi. Returns 0 on success, 1 if a block D_e or K_v is singular. */
static int nsn_velocity_direction(NSNData* d, const double* JP, const double* JPRG,
                                  const double* Phi, double* dir) {
  PlasticitySchurStructure* s = d->problem->schur;
  int nc = d->nc, n = d->n, n_v = s->n_v;
  double* Dinv = (double*)malloc((size_t)(9 * nc) * sizeof(double));
  double* u = (double*)malloc((size_t)n * sizeof(double));
  double* r = (double*)malloc((size_t)(n_v > 0 ? n_v : 1) * sizeof(double));
  /* D^{-1} J_P R G: dense blocks (fixed pattern) or sparse matrix (new factorization) */
  double* Zd = d->reuse ? (double*)malloc((size_t)(9 * nc) * sizeof(double)) : NULL;
  NumericsMatrix* Z = NULL;
  if (!d->reuse) {
    Z = NM_create(NM_SPARSE, n, n);
    NM_triplet_alloc(Z, 9 * nc);
  }
  int info = 0;
  for (int e = 0; e < nc && !info; e++) {
    double D[9], JC[9], Ze[9];
    nsn_mult3(&JPRG[9 * e], &s->C[9 * e], JC);
    for (int k = 0; k < 9; k++) D[k] = ((k % 4 == 0) ? 1.0 : 0.0) - JP[9 * e + k] + JC[k];
    if (nsn_inverse3(D, &Dinv[9 * e])) {
      info = 1;
      break;
    }
    nsn_mult3(&Dinv[9 * e], &JPRG[9 * e], Ze);
    if (Zd) memcpy(&Zd[9 * e], Ze, 9 * sizeof(double));
    for (int i = 0; i < 3; i++) {
      double sum = 0.0;
      for (int j = 0; j < 3; j++) {
        if (Z && Ze[i + 3 * j] != 0.0) NM_zentry(Z, 3 * e + i, 3 * e + j, Ze[i + 3 * j], 0.0);
        sum += Dinv[9 * e + i + 3 * j] * Phi[3 * e + j];
      }
      u[3 * e + i] = sum; /* D^{-1} Phi */
    }
  }
  NSNVelocityMatrix* m = (!info && n_v > 0 && Zd) ? nsn_velocity_matrix(s, nc) : NULL;
  if (!info && n_v > 0 && m) {
    nsn_velocity_matrix_fill(m, Zd);
    NM_gemv(1.0, s->B1, u, 0.0, r); /* B_1 D^{-1} Phi */
    info = NM_LU_refactorize(m->K);
    if (!info) info = NM_LU_solve(m->K, r, 1);
    for (int i = 0; i < n_v && !info; i++)
      if (!isfinite(r[i])) info = 1;
  } else if (!info && n_v > 0) {
    if (!Z) { /* pattern not built: sparse products */
      Z = NM_create(NM_SPARSE, n, n);
      NM_triplet_alloc(Z, 9 * nc);
      for (int e = 0; e < nc; e++)
        for (int k = 0; k < 9; k++)
          if (Zd[9 * e + k] != 0.0)
            NM_zentry(Z, 3 * e + k % 3, 3 * e + k / 3, Zd[9 * e + k], 0.0);
    }
    NumericsMatrix* ZB2 = NM_multiply(Z, s->B2);
    NumericsMatrix* B1ZB2 = NM_multiply(s->B1, ZB2);
    NumericsMatrix* K = NM_add(1.0, s->A, -1.0, B1ZB2);
    NM_free(ZB2);
    NM_free(B1ZB2);
    NM_gemv(1.0, s->B1, u, 0.0, r); /* B_1 D^{-1} Phi */
    info = NM_LU_solve(K, r, 1);
    for (int i = 0; i < n_v && !info; i++)
      if (!isfinite(r[i])) info = 1;
    NM_free(K);
  }
  if (!info) {
    /* dir = -D^{-1} (Phi + J_P R G B_2 u_v), u_v solution of K_v u_v = B_1 D^{-1} Phi */
    if (n_v > 0)
      NM_gemv(1.0, s->B2, r, 0.0, u);
    else
      for (int i = 0; i < n; i++) u[i] = 0.0;
    for (int e = 0; e < nc; e++) {
      double t[3];
      for (int i = 0; i < 3; i++) {
        double sum = Phi[3 * e + i];
        for (int j = 0; j < 3; j++) sum += JPRG[9 * e + i + 3 * j] * u[3 * e + j];
        t[i] = sum;
      }
      for (int i = 0; i < 3; i++) {
        double sum = 0.0;
        for (int j = 0; j < 3; j++) sum += Dinv[9 * e + i + 3 * j] * t[j];
        dir[3 * e + i] = -sum;
      }
    }
  }
  NM_free(Z);
  free(Zd);
  free(Dinv);
  free(u);
  free(r);
  return info;
}

/* H = (I - J_P) + blockdiag(J_P R G) M (new NM_SPARSE matrix) */
static NumericsMatrix* nsn_jacobian(NSNData* d, const double* JP, const double* JPRG) {
  int n = d->n;
  NumericsMatrix* A = NM_create(NM_SPARSE, n, n); /* I - J_P */
  NumericsMatrix* B = NM_create(NM_SPARSE, n, n); /* J_P R G */
  NM_triplet_alloc(A, 9 * d->nc);
  NM_triplet_alloc(B, 9 * d->nc);
  for (int e = 0; e < d->nc; e++)
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < 3; j++) {
        double a = (i == j ? 1.0 : 0.0) - JP[9 * e + i + 3 * j];
        double b = JPRG[9 * e + i + 3 * j];
        if (a != 0.0) NM_zentry(A, 3 * e + i, 3 * e + j, a, 0.0);
        if (b != 0.0) NM_zentry(B, 3 * e + i, 3 * e + j, b, 0.0);
      }
  NumericsMatrix* BM = NM_multiply(B, d->M);
  NumericsMatrix* H = NM_add(1.0, A, 1.0, BM);
  NM_free(A);
  NM_free(B);
  NM_free(BM);
  return H;
}

/* projection of each element of x on its yield set */
/* projection on K (cone coordinates, without cohesion) */
static void nsn_project_problem(PlasticityProblem* problem, double* x) {
  int ball = (problem->model_type == PLASTICITY_MODEL_VON_MISES &&
              problem->model.von_mises->hypothesis == PLASTICITY_VONMISES_BALL);
  for (int e = 0; e < problem->numberOfCones; e++) {
    double* s = &x[3 * e];
    if (problem->model_type == PLASTICITY_MODEL_DRUCKER_PRAGER)
      soc_projection_3d(s, problem->model.drucker_prager->eta[e]);
    else if (ball)
      plasticity_2d_projectionOnVonMisesBall(s, problem->model.von_mises->sigma_y[e]);
    else
      plasticity_2d_projectionOnVonMises(s, problem->model.von_mises->sigma_y[e]);
  }
}

static void nsn_project(NSNData* d, double* x) { nsn_project_problem(d->problem, x); }

/* f = 1/2 s^T M s + q^T s = 1/2 s^T (w + q), w = M s + q (left in d->w) */
static double nsn_qp_objective(NSNData* d, const double* s) {
  cblas_dcopy(d->n, d->problem->q, 1, d->w, 1);
  NM_gemv(1.0, d->M, (double*)s, 1.0, d->w);
  double f = 0.0;
  for (int i = 0; i < d->n; i++) f += 0.5 * s[i] * (d->w[i] + d->problem->q[i]);
  return f;
}

/* Armijo search along the projected arc s(t) = P_K(s + t dir), t = 1, 1/2, ...:
   f(s(t)) <= f0 + armijo w^T (s(t) - s) + 16 eps |f0|, w the gradient at s (the last term
   accepts the steps whose decrease is below the round-off of f, close to the solution).
   Returns 1 and s(t) in s_t if accepted. */
static int nsn_arc_search(NSNData* d, const double* s, const double* dir, const double* w,
                          double f0, double armijo, int max_iter, double* s_t) {
  double t = 1.0;
  for (int k = 0; k < max_iter; k++, t *= 0.5) {
    for (int i = 0; i < d->n; i++) s_t[i] = s[i] + t * dir[i];
    nsn_project(d, s_t);
    double slope = 0.0;
    for (int i = 0; i < d->n; i++) slope += w[i] * (s_t[i] - s[i]);
    if (slope >= 0.0) continue; /* not a descent point of the arc */
    if (nsn_qp_objective(d, s_t) <= f0 + armijo * slope + 16.0 * DBL_EPSILON * fabs(f0)) {
      numerics_printf_verbose(2, "---- PLASTICITY_2D_NSN -   arc step t = %.3e", t);
      return 1;
    }
  }
  return 0;
}

/* the problem is a convex QP: associated flow (Von Mises, Drucker-Prager with theta = 0)
   and M symmetric */
static int nsn_is_qp(NSNData* d, SolverOptions* options) {
  (void)options;
  PlasticityProblem* problem = d->problem;
  if (problem->model_type == PLASTICITY_MODEL_DRUCKER_PRAGER)
    for (int e = 0; e < d->nc; e++)
      if (problem->model.drucker_prager->theta[e] != 0.0) return 0;
  NumericsMatrix* Mt = NM_transpose(d->M);
  NumericsMatrix* D = NM_add(1.0, d->M, -1.0, Mt);
  double asym = NM_norm_inf(D), norm = NM_norm_inf(d->M);
  NM_free(Mt);
  NM_free(D);
  return asym <= 1e-12 * norm;
}

/* rho_e of the natural map of an element (column-major 3x3 diagonal block M_ee), before the
   factor dparam[PLASTICITY_NSN_RHO_FACTOR] of the full Newton steps: INVERSE_SPECTRAL_NORM:
   ||M_ee^{-1}||_2 = 1/lambda_min (default; 1/||M_ee||_2 if M_ee is singular), SPECTRAL_NORM:
   1/||M_ee||_2. rho decides which elements a full Newton step treats as plastic (y = sigma -
   rho v); on the FEM problems (strip with a hole) the number of full steps decreases when rho
   increases up to ~30 ||M_ee^{-1}|| and the iteration diverges beyond ~100 (footing), see
   docs/devel/PLASTICITY.md. */
static double nsn_element_rho(const double M[9], int strategy) {
  double n2 = plasticity_2d_local_spectral_norm(M);
  double rho_max = (n2 > 0.0) ? 1.0 / n2 : 1.0;
  if (strategy == PLASTICITY_NSN_FORMULATION_RHO_STRATEGY_SPECTRAL_NORM) return rho_max;
  double det = M[0] * (M[4] * M[8] - M[7] * M[5]) - M[3] * (M[1] * M[8] - M[7] * M[2]) +
               M[6] * (M[1] * M[5] - M[4] * M[2]);
  if (!(fabs(det) > DBL_EPSILON * n2 * n2 * n2)) return rho_max;
  double inv[9];
  inv[0] = (M[4] * M[8] - M[7] * M[5]) / det;
  inv[3] = -(M[3] * M[8] - M[6] * M[5]) / det;
  inv[6] = (M[3] * M[7] - M[6] * M[4]) / det;
  inv[1] = -(M[1] * M[8] - M[7] * M[2]) / det;
  inv[4] = (M[0] * M[8] - M[6] * M[2]) / det;
  inv[7] = -(M[0] * M[7] - M[6] * M[1]) / det;
  inv[2] = (M[1] * M[5] - M[4] * M[2]) / det;
  inv[5] = -(M[0] * M[5] - M[3] * M[2]) / det;
  inv[8] = (M[0] * M[4] - M[3] * M[1]) / det;
  return plasticity_2d_local_spectral_norm(inv);
}

/* problems accepted by the solver (cone coordinates, no cohesion, Drucker-Prager or plane
 * strain / ball Von Mises): 0, or 1 after a numerics_error */
static int nsn_check(const PlasticityProblem* problem) {
  if (problem->dimension != 3) {
    return numerics_error("plasticity_2d_nsn", "dimension must be 3");
  }
  if (problem->model_type != PLASTICITY_MODEL_VON_MISES &&
      problem->model_type != PLASTICITY_MODEL_DRUCKER_PRAGER) {
    return numerics_error("plasticity_2d_nsn", "unknown plasticity model");
  }
  if (problem->stress_coordinates != PLASTICITY_STRESS_COORDINATES_CONE ||
      (problem->model_type == PLASTICITY_MODEL_VON_MISES &&
       problem->model.von_mises->hypothesis == PLASTICITY_VONMISES_PLANE_STRESS) ||
      (problem->model_type == PLASTICITY_MODEL_DRUCKER_PRAGER &&
       problem->model.drucker_prager->cohesion)) {
    return numerics_error("plasticity_2d_nsn",
                          "Cartesian, plane stress or cohesive problem: call "
                          "plasticity_2d_driver (change of variables)");
  }
  return 0;
}

/* the Newton method itself (plasticity_2d_nsn adds the continuation on q) */
static void nsn_solve(PlasticityProblem* problem, double* stress, double* strainrate,
                      int* info, SolverOptions* options) {
  *info = 1;
  int nc = problem->numberOfCones;
  int n = 3 * nc;
  *info = nsn_check(problem);
  if (*info) return;
  *info = 1;

  NSNData d;
  d.problem = problem;
  d.n = n;
  d.nc = nc;
  d.ball = (problem->model_type == PLASTICITY_MODEL_VON_MISES &&
            problem->model.von_mises->hypothesis == PLASTICITY_VONMISES_BALL);
  d.M =
      (problem->M->storageType == NM_SPARSE) ? problem->M : NM_copy_to_sparse(problem->M, 0.0);
  d.rho = (double*)malloc((size_t)nc * sizeof(double));
  d.w = (double*)malloc((size_t)n * sizeof(double));
  d.y = (double*)malloc((size_t)n * sizeof(double));
  double block[9];
  double* pblock = block;
  int rho_strategy = options->iparam[PLASTICITY_NSN_RHO_STRATEGY];
  double rho_factor = options->dparam[PLASTICITY_NSN_RHO_FACTOR] > 0.0
                          ? options->dparam[PLASTICITY_NSN_RHO_FACTOR]
                          : 1.0;
  for (int e = 0; e < nc; e++) {
    NM_copy_diag_block3(problem->M, e, &pblock);
    d.rho[e] = nsn_element_rho(block, rho_strategy);
  }

  double* Phi = (double*)malloc((size_t)n * sizeof(double));
  double* Phi_t = (double*)malloc((size_t)n * sizeof(double));
  double* dir = (double*)malloc((size_t)n * sizeof(double));
  double* dir_newton = (double*)malloc((size_t)n * sizeof(double));
  double* sigma_t = (double*)malloc((size_t)n * sizeof(double));
  double* JP = (double*)malloc((size_t)(9 * nc) * sizeof(double));
  double* JPRG = (double*)malloc((size_t)(9 * nc) * sizeof(double));

  int max_iter = SOLVER_MAX_ITER(options);
  double tolerance = SOLVER_TOL(options);
  int ls_max_iter = options->iparam[PLASTICITY_NSN_LINESEARCH_MAX_ITER] > 0
                        ? options->iparam[PLASTICITY_NSN_LINESEARCH_MAX_ITER]
                        : 30;
  int use_lm = options->iparam[PLASTICITY_NSN_LM_FALLBACK];
  double lm_coef = options->dparam[PLASTICITY_NSN_LM_COEF] > 0.0
                       ? options->dparam[PLASTICITY_NSN_LM_COEF]
                       : 1.0;
  double norm_q = cblas_dnrm2(n, problem->q, 1);
  const double armijo = 1e-4;

  /* Globalization (iparam[PLASTICITY_NSN_GLOBALIZATION]):
     - full Newton steps (WATCHDOG, NONE): the active set is corrected for all the elements at
       once (primal-dual active set behaviour), the residual is not monotone;
     - merit function (MERIT, and WATCHDOG after a full-step phase without convergence,
       from the best iterate; if the factor of rho is > 1, a second full-step phase with
       factor 1 comes first): the QP objective
       f = 1/2 s^T M s + q^T s (feasible iterates, projected arc search, projected gradient
       fallback) when the problem is a convex QP (associated flow: Von Mises, or
       Drucker-Prager without dilatancy, and M symmetric); 1/2 ||Phi||^2 otherwise (Armijo,
       Levenberg-Marquardt fallback). */
  int globalization = options->iparam[PLASTICITY_NSN_GLOBALIZATION];
  int full_step = (globalization != PLASTICITY_NSN_GLOBALIZATION_MERIT);
  int qp_problem = nsn_is_qp(&d, options);
  int qp = 0; /* QP merit in use */
  double* best_stress = (double*)malloc((size_t)n * sizeof(double));
  double best_error = INFINITY;
  memcpy(best_stress, stress, (size_t)n * sizeof(double));

  /* linear system of the Newton steps */
  int newton_system = options->iparam[PLASTICITY_NSN_NEWTON_SYSTEM];
  if (newton_system == PLASTICITY_NSN_NEWTON_SYSTEM_VELOCITY && !problem->schur) {
    numerics_warning("plasticity_2d_nsn",
                     "Newton system condensed on the velocities asked without a Schur "
                     "structure (PlasticityProblem::schur): reduced system used");
  }
  int velocity_system =
      problem->schur && newton_system != PLASTICITY_NSN_NEWTON_SYSTEM_REDUCED;
  d.reuse = options->iparam[PLASTICITY_NSN_NEWTON_FACTORIZATION] ==
            PLASTICITY_NSN_NEWTON_FACTORIZATION_REUSE;
  int n_velocity_failures = 0;
  double time_linear = 0.0;

  double error = INFINITY, previous_norm = INFINITY;
  int stalled = 0, iter = 0, n_lm = 0, n_gradient = 0, n_full = 0, n_error_steps = 0;
  /* watchdog (PLASTICITY_NSN_GLOBALIZATION_WATCHDOG, docs/devel/PLASTICITY.md): phases of
     full steps and of merit steps. phase_best: best error among the iterates of the current
     full-step phase, its starting point excluded (a warm or cold start may have a small
     error far from the solution, the full steps first identify the active set);
     best_error / best_stress: best iterate of all the phases, from which a merit phase
     starts. */
  int phase_start = 1, n_phase_full = 0, n_cycles = 0, no_progress = 0;
  double phase_best = INFINITY, merit_start_error = INFINITY;
  /* no-progress window of the phases, doubled at each return to the full steps (a restart of
     the deterministic full steps from the same iterate with the same window would repeat
     them) */
  int np_window = PLASTICITY_NSN_WATCHDOG_NO_PROGRESS;
  /* the factor c of rho applies to the full Newton steps only (the merit phase converges
     faster with c = 1); full_factor: c of the current full-step phase,
     dparam[PLASTICITY_NSN_RHO_FACTOR], then 1 after a full-step phase without convergence
     (watchdog) */
  double full_factor = rho_factor;
  if (full_step)
    for (int e = 0; e < nc; e++) d.rho[e] *= full_factor;
  if (!full_step && qp_problem) {
    qp = 1;
    nsn_project(&d, stress);
  }
  double normPhi = nsn_natural_map(&d, stress, Phi, JP, JPRG);
  numerics_printf_verbose(1, "---- PLASTICITY_2D_NSN - start, %d elements, %s", nc,
                          full_step ? "full Newton steps"
                          : qp      ? "merit: QP objective"
                                    : "merit: natural map");
  while (iter < max_iter) {
    plasticity_2d_compute_error(problem, stress, strainrate, tolerance, options, norm_q,
                                &error);
    numerics_printf_verbose(
        1, "---- PLASTICITY_2D_NSN - iteration %d, |Phi| = %.3e, error = %.3e", iter, normPhi,
        error);
    if (verbose >= 2) {
      int n_active = 0; /* elements whose projection is not the identity */
      for (int e = 0; e < nc; e++)
        if (fabs(JP[9 * e] - 1.0) + fabs(JP[9 * e + 4] - 1.0) + fabs(JP[9 * e + 8] - 1.0) >
            1e-14)
          n_active++;
      numerics_printf_verbose(2, "---- PLASTICITY_2D_NSN -   active elements %d", n_active);
    }
    if (error <= tolerance) {
      *info = 0;
      break;
    }
    if (isfinite(error) && error < best_error) {
      best_error = error;
      memcpy(best_stress, stress, (size_t)n * sizeof(double));
    }
    if (!phase_start) {
      if (isfinite(error) && error < PLASTICITY_NSN_WATCHDOG_PROGRESS * phase_best) {
        phase_best = error;
        no_progress = 0;
      } else
        no_progress++;
    }
    phase_start = 0;
    const int watchdog = (globalization == PLASTICITY_NSN_GLOBALIZATION_WATCHDOG);
    /* full steps -> merit, from the best iterate */
    if (full_step && watchdog &&
        (n_phase_full >= PLASTICITY_NSN_WATCHDOG_ITERATIONS || no_progress >= np_window ||
         !isfinite(error))) {
      memcpy(stress, best_stress, (size_t)n * sizeof(double));
      if (full_factor > 1.0) {
        /* a large rho may make the full steps cycle near a collapse load: full steps again
           with c = 1 from the best iterate before the merit phase */
        for (int e = 0; e < nc; e++) d.rho[e] /= full_factor;
        full_factor = 1.0;
        normPhi = nsn_natural_map(&d, stress, Phi, JP, JPRG);
        phase_start = 1;
        phase_best = INFINITY;
        no_progress = 0;
        n_phase_full = 0;
        numerics_printf_verbose(1,
                                "---- PLASTICITY_2D_NSN - watchdog: full steps with rho "
                                "factor 1");
        continue;
      }
      full_step = 0;
      for (int e = 0; e < nc; e++) d.rho[e] /= full_factor;
      if (qp_problem) {
        qp = 1;
        nsn_project(&d, stress);
      }
      normPhi = nsn_natural_map(&d, stress, Phi, JP, JPRG);
      previous_norm = INFINITY;
      stalled = 0;
      merit_start_error = best_error;
      phase_best = INFINITY;
      no_progress = 0;
      numerics_printf_verbose(1,
                              "---- PLASTICITY_2D_NSN - watchdog: %s merit from the best "
                              "iterate",
                              qp ? "QP objective" : "natural map");
      phase_start = 1;
      continue;
    }
    /* merit -> full steps: the merit phase has decreased the error enough, or it stalls (no
     * new best error for np_window steps: a stationary point of the merit function that does
     * not solve the problem); in that case the full steps restart from the best iterate */
    const int merit_decrease =
        isfinite(error) && error <= PLASTICITY_NSN_WATCHDOG_DECREASE * merit_start_error;
    if (!full_step && watchdog && n_cycles < PLASTICITY_NSN_WATCHDOG_MAX_CYCLES &&
        (merit_decrease || no_progress >= np_window)) {
      n_cycles++;
      full_step = 1;
      qp = 0;
      if (!merit_decrease) memcpy(stress, best_stress, (size_t)n * sizeof(double));
      np_window = 2 * np_window < PLASTICITY_NSN_WATCHDOG_ITERATIONS
                      ? 2 * np_window
                      : PLASTICITY_NSN_WATCHDOG_ITERATIONS;
      for (int e = 0; e < nc; e++) d.rho[e] *= full_factor;
      normPhi = nsn_natural_map(&d, stress, Phi, JP, JPRG);
      phase_start = 1;
      phase_best = INFINITY;
      no_progress = 0;
      n_phase_full = 0;
      numerics_printf_verbose(
          1, "---- PLASTICITY_2D_NSN - watchdog: back to full steps (%s, error %.3e)",
          merit_decrease ? "decrease" : "merit stalled", error);
      continue;
    }
    iter++;

    /* Newton direction H d = -Phi, condensed on the velocities or on the stresses
       (Levenberg-Marquardt when stalled / singular, with H) */
    int lm_now = !qp && !full_step && use_lm &&
                 nonsmooth_newton_lm_is_stalled(normPhi, previous_norm, &stalled);
    int lu_info = 1;
    NumericsMatrix* H = NULL;
    double t_lin = nsn_clock();
    if (!lm_now) {
      if (velocity_system) {
        lu_info = nsn_velocity_direction(&d, JP, JPRG, Phi, dir);
        if (lu_info) n_velocity_failures++;
      }
      if (!velocity_system || lu_info) {
        H = nsn_jacobian(&d, JP, JPRG);
        for (int i = 0; i < n; i++) dir[i] = -Phi[i];
        lu_info = NM_LU_solve(NM_preserve(H), dir, 1);
      }
      for (int i = 0; i < n && !lu_info; i++)
        if (!isfinite(dir[i])) lu_info = 1;
    }
    if (lm_now || (lu_info && use_lm)) {
      n_lm++;
      if (!H) H = nsn_jacobian(&d, JP, JPRG);
      for (int i = 0; i < n; i++) dir[i] = 0.0;
      lu_info = nonsmooth_newton_lm_direction(NM_unpreserve(H), Phi, lm_coef * normPhi, dir);
    }
    if (H) NM_free(H);
    time_linear += nsn_clock() - t_lin;

    int accepted = 0;
    if (full_step) {
      n_full++;
      n_phase_full++;
      if (lu_info) {
        /* singular system: let the watchdog switch to the merit function */
        if (globalization == PLASTICITY_NSN_GLOBALIZATION_NONE) break;
        n_phase_full = PLASTICITY_NSN_WATCHDOG_ITERATIONS;
        continue;
      }
      for (int i = 0; i < n; i++) sigma_t[i] = stress[i] + dir[i];
    } else if (qp) {
      /* projected arc s(t) = P_K(s + t d), Armijo on f: f(s(t)) <= f(s) + a w^T (s(t) - s) */
      double f0 = nsn_qp_objective(&d, stress);       /* also w = M s + q in d.w */
      memcpy(Phi_t, d.w, (size_t)n * sizeof(double)); /* gradient w at s */
      if (!lu_info)
        accepted = nsn_arc_search(&d, stress, dir, Phi_t, f0, armijo, ls_max_iter, sigma_t);
      if (!accepted && !lu_info) memcpy(dir_newton, dir, (size_t)n * sizeof(double));
      if (!accepted) {
        /* projected gradient: d = -R w (descent for any t small enough) */
        n_gradient++;
        for (int e = 0; e < nc; e++)
          for (int i = 0; i < 3; i++) dir[3 * e + i] = -d.rho[e] * Phi_t[3 * e + i];
        accepted =
            nsn_arc_search(&d, stress, dir, Phi_t, f0, armijo, 2 * ls_max_iter, sigma_t);
      }
      if (!accepted && !lu_info) {
        /* Near the solution the decrease of f along the arc is below the round-off of f
           (|f| >> |f(s) - f(s*)|): the Armijo tests fail although the Newton step is good.
           Last resort: the full projected Newton step P_K(s + d), kept if it decreases the
           error of plasticity_2d_compute_error (the stopping test). w is a work vector. */
        for (int i = 0; i < n; i++) sigma_t[i] = stress[i] + dir_newton[i];
        nsn_project(&d, sigma_t);
        double error_t = INFINITY;
        plasticity_2d_compute_error(problem, sigma_t, Phi_t, tolerance, options, norm_q,
                                    &error_t);
        accepted = isfinite(error_t) && error_t < error;
        if (accepted) {
          n_error_steps++;
          numerics_printf_verbose(
              1, "---- PLASTICITY_2D_NSN - no descent of f: full Newton step, error %.3e",
              error_t);
        }
      }
      if (!accepted) {
        numerics_printf_verbose(1, "---- PLASTICITY_2D_NSN - no descent step");
        break;
      }
    } else {
      if (lu_info) {
        numerics_printf_verbose(1, "---- PLASTICITY_2D_NSN - singular Newton system");
        break;
      }
      /* Armijo line search on psi = 1/2 |Phi|^2 */
      double psi = 0.5 * normPhi * normPhi, t = 1.0;
      for (int ls = 0; ls < ls_max_iter; ls++) {
        for (int i = 0; i < n; i++) sigma_t[i] = stress[i] + t * dir[i];
        double normPhi_t = nsn_natural_map(&d, sigma_t, Phi_t, NULL, NULL);
        if (0.5 * normPhi_t * normPhi_t <= (1.0 - 2.0 * armijo * t) * psi) {
          accepted = 1;
          break;
        }
        t *= 0.5;
      }
      if (!accepted)
        /* take the smallest step anyway (the stall test switches to Levenberg-Marquardt) */
        numerics_printf_verbose(1, "---- PLASTICITY_2D_NSN - line search failed (t = %.1e)",
                                t);
    }
    memcpy(stress, sigma_t, (size_t)n * sizeof(double));
    previous_norm = normPhi;
    normPhi = nsn_natural_map(&d, stress, Phi, JP, JPRG);
  }
  /* no convergence: return the best iterate (all the phases) */
  if (*info && best_error < error) memcpy(stress, best_stress, (size_t)n * sizeof(double));
  free(best_stress);
  if (*info) {
    plasticity_2d_compute_error(problem, stress, strainrate, tolerance, options, norm_q,
                                &error);
    *info = (error <= tolerance) ? 0 : 1;
  }
  numerics_printf_verbose(
      1,
      "---- PLASTICITY_2D_NSN - end: info %d, %d iterations (%d full "
      "steps, %d Levenberg-Marquardt, %d projected gradient, %d accepted on the error), "
      "error = %.3e, Newton systems %s %.3f s%s",
      *info, iter, n_full, n_lm, n_gradient, n_error_steps, error,
      velocity_system ? "on the velocities" : "on the stresses", time_linear,
      n_velocity_failures ? " (singular local blocks: reduced system used)" : "");
  SET_SOLVER_ITER_DONE(options, iter);
  SET_SOLVER_RESIDUAL(options, error);

  if (d.M != problem->M) NM_free(d.M);
  free(d.rho);
  free(d.w);
  free(d.y);
  free(Phi);
  free(Phi_t);
  free(dir);
  free(dir_newton);
  free(sigma_t);
  free(JP);
  free(JPRG);
}

/* nonsmooth_newton_continuation callbacks */
typedef struct {
  PlasticityProblem* problem;
  SolverOptions* options;
} NSNContinuation;

static int nsn_continuation_solve(void* data, double* q, double* z, double* w, int max_iter,
                                  int* iterations, double* error) {
  NSNContinuation* c = (NSNContinuation*)data;
  double* q_problem = c->problem->q;
  int max_iter_options = c->options->iparam[SICONOS_IPARAM_MAX_ITER];
  c->problem->q = q;
  c->options->iparam[SICONOS_IPARAM_MAX_ITER] = max_iter;
  int info = 1;
  nsn_solve(c->problem, z, w, &info, c->options);
  c->problem->q = q_problem;
  c->options->iparam[SICONOS_IPARAM_MAX_ITER] = max_iter_options;
  *iterations = c->options->iparam[SICONOS_IPARAM_ITER_DONE];
  *error = c->options->dparam[SICONOS_DPARAM_RESIDU];
  return info;
}

static void nsn_continuation_project(void* data, double* z) {
  nsn_project_problem(((NSNContinuation*)data)->problem, z);
}

void plasticity_2d_nsn(PlasticityProblem* problem, double* stress, double* strainrate,
                       int* info, SolverOptions* options) {
  if (!options->iparam[PLASTICITY_NSN_CONTINUATION]) {
    nsn_solve(problem, stress, strainrate, info, options);
    return;
  }
  *info = nsn_check(problem);
  if (*info) { /* not solvable here: no continuation */
    SET_SOLVER_ITER_DONE(options, 0);
    return;
  }
  NSNContinuation c = {problem, options};
  NonsmoothNewtonContinuationStats stats;
  double error = INFINITY;
  int first_max_iter = options->iparam[PLASTICITY_NSN_CONTINUATION_FIRST_MAX_ITER];
  *info = nonsmooth_newton_continuation(
      3 * problem->numberOfCones, problem->M, problem->q, stress, strainrate,
      nsn_continuation_solve, nsn_continuation_project, &c, first_max_iter,
      SOLVER_MAX_ITER(options), options->dparam[PLASTICITY_NSN_CONTINUATION_MIN_INCREMENT],
      &error, &stats);
  SET_SOLVER_ITER_DONE(options, stats.iterations);
  SET_SOLVER_RESIDUAL(options, error);
}

void plasticity_2d_nsn_set_default(SolverOptions* options) {
  options->iparam[PLASTICITY_NSN_LINESEARCH_MAX_ITER] = 30;
  options->iparam[PLASTICITY_NSN_LM_FALLBACK] = 1;
  options->iparam[PLASTICITY_NSN_GLOBALIZATION] = PLASTICITY_NSN_GLOBALIZATION_WATCHDOG;
  options->iparam[PLASTICITY_NSN_RHO_STRATEGY] =
      PLASTICITY_NSN_FORMULATION_RHO_STRATEGY_INVERSE_SPECTRAL_NORM;
  options->dparam[PLASTICITY_NSN_RHO_FACTOR] = 10.0;
  options->dparam[PLASTICITY_NSN_LM_COEF] = 1.0;
  options->iparam[PLASTICITY_NSN_CONTINUATION] = 1;
  options->iparam[PLASTICITY_NSN_CONTINUATION_FIRST_MAX_ITER] =
      NONSMOOTH_NEWTON_CONTINUATION_FIRST_MAX_ITER;
  options->dparam[PLASTICITY_NSN_CONTINUATION_MIN_INCREMENT] =
      NONSMOOTH_NEWTON_CONTINUATION_MIN_INCREMENT;
  /* error of plasticity_2d_compute_error (stopping test): the defaults of the NSGS, rho_e =
   * 1/||M_ee|| balancing the strain rate and the stress. Left at 0 they meant rho = 1 and
   * alpha = 0: with a cohesion shift c/eta e_N much larger than the scaled strain rate, the
   * error at sigma = 0 fell below the tolerance and the Newton method stopped at iteration 0
   * (elastic check of the BlockOnRoughFloor tutorial). */
  options->iparam[PLASTICITY_SCALING_NORM] = PLASTICITY_SCALING_EUCLIDEAN;
  options->iparam[PLASTICITY_SCALING_SCOPE] = PLASTICITY_SCALING_SCOPE_PER_CONE;
  options->iparam[PLASTICITY_SCALING_REDUCTION] = PLASTICITY_SCALING_REDUCTION_MIXED;
  options->iparam[PLASTICITY_SCALING_RHO] = PLASTICITY_SCALING_RHO_ELEMENT;
  options->dparam[PLASTICITY_SCALING_ALPHA] = 1.0;
}

static int plasticity_2d_nsn_init_wrap(void* problem, SolverOptions* options) {
  (void)problem;
  (void)options;
  return NUMERICS_OK;
}

static int plasticity_2d_nsn_solve_wrap(void* problem, double* reaction, double* velocity,
                                        SolverOptions* options) {
  int info = 1;
  plasticity_2d_nsn((PlasticityProblem*)problem, reaction, velocity, &info, options);
  return info;
}

REGISTER_SOLVER(PLASTICITY_2D_NSN, "PLASTICITY_2D_NSN",
                "Global semi-smooth Newton on the natural map (plasticity)",
                plasticity_2d_nsn_init_wrap, plasticity_2d_nsn_solve_wrap, NULL, NULL,
                plasticity_2d_nsn_set_default, 100, /* default_max_iter */
                1e-10,                              /* default_tol */
                0 /* is_local_solver */);
