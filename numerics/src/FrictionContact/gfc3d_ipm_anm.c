// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/* GFC3D_IPM_ANM: continuation of the central path of the interior point method by the
 * asymptotic numerical method (power series in a path parameter a instead of the barrier
 * parameter mu). Scheme and choices: docs/devel/GLOBAL_FRICTION_CONTACT.md#ipm-anm. Port of
 * the Python reference ipm_anm_socp.py / global_friction_model.py (V. Acary). */

/* GFC3D_IPM_ANM: continuation of the central path of the interior point method by the
 *  asymptotic numerical method, for the global friction-contact problem.
 *
 *  Reference:
 *  V. Acary, P. Armand, H. M. Nguyen. Solving contact problems with Coulomb friction using an
 *  interior point algorithm and path following techniques. Computer Methods in Applied
 *  Mechanics and Engineering 461:119227, 2026. doi:10.1016/j.cma.2026.119227,
 *  https://hal.science/hal-05551912
 */

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "CSparseMatrix.h"
#include "FrictionContact_options.h"
#include "NumericsMatrix.h"
#include "NumericsSparseMatrix.h"
#include "NumericsVector.h"
#include "SiconosBlas.h"
#include "gfc3d_Solvers.h"
#include "gfc3d_compute_error.h"
#include "gfc3d_ipm_tools.h"
#include "numerics_errors.h"
#include "numerics_verbose.h"
#include "solver_registry.h"

/* number of continuation steps kept for the roll-backs */
#define ANM_HISTORY 10
/* maximum number of steps undone by one roll-back */
#define ANM_ROLL_BACK_MAX 5
/* iterations of the fixed-mu IPM that brings a point back to the central path */
#define ANM_REFINEMENT_MAX_ITER 10
/* Pade step: largest t / t_polynomial scanned, ratio of the scan, halvings of t - 1 when the
 * Pade point is rejected by the safeguard */
#define ANM_PADE_T_MAX 20.0
#define ANM_PADE_T_RATIO 1.02
#define ANM_PADE_SHORTEN 8
/* periodic roll-back: every 10 steps while the error is above 1e-5, then every 50 */
#define ANM_ROLL_BACK_PERIOD_FAR 10
#define ANM_ROLL_BACK_PERIOD_NEAR 50
#define ANM_ROLL_BACK_ERROR_NEAR 1e-5
/* mu(a) is flat below this derivative */
#define ANM_FLATNESS 1e-20
/* progress test: a step makes no progress when it starts from a point already started from
 * in the last ANM_STUCK_WINDOW steps (same mu exactly: a roll-back followed by an exact
 * replay, e.g. a cycle of period 4 at mu ~ 1e-20 on Chute with KLU), or when it moves x and mu
 * by less than ANM_STUCK_REL relative (series no longer accurate, arc length collapsed). The
 * solver stops after ANM_STUCK_STEPS consecutive steps without progress: the continuation is
 * stuck */
#define ANM_STUCK_STEPS 10
#define ANM_STUCK_WINDOW 16
#define ANM_STUCK_REL 1e-10
/* samples of mu(a) on [0, a_max] to find its first root */
#define ANM_ROOT_SAMPLES 100
/* NSN iterations of the polishing: the end of the path leaves the degenerate contacts
 * (r_i and u_i both ~ sqrt(mu)) undecided, NSN needs more than the 10 iterations of the
 * other IPMs to settle them (Chute-3278-1: 5.5e-7 after 10, 3.3e-9 after 100) */
#define ANM_POLISH_MAX_ITER 100

/* The problem in the variables of the IPM (friction-coefficient scaling P = diag(1, mu, mu)
 * per contact, self-dual cones): unknowns x = (u, r, s, v) of sizes nd, nd, n, m,
 *   u - P H^T v - P b - E s = 0,  u o r = 2 mu e,  s^2 - |u_T|^2 = 0,  M v - H P r - q = 0,
 * with H, M, q, b of the problem (M v = H r + q, u = H^T v + b), E s = (s_i, 0, 0) per
 * contact, e = (1, 0, 0) per contact. */
typedef struct {
  int m, nd, n, size;
  NumericsMatrix* M;    /* sparse copy of problem->M (or problem->M) */
  NumericsMatrix* H;    /* sparse copy of problem->H (or problem->H), m x nd */
  NumericsMatrix* M_lu; /* copy of M factorized for the solves with M */
  double* p;            /* diagonal of P */
  double* w;            /* P b */
  double* q;            /* problem->q */
  double* R0;           /* homotopy term: R(x) - mu (F + R0) = 0 */
  /* Jacobian (anm_jacobian), kept from one step to the next: its entries are always the
     same, in the same order, so only the values change */
  NumericsMatrix* J;
  CS_INT* J_map; /* triplet -> compressed columns of J (CSparseMatrix_compress_map) */
  int J_map_tried;
  int solve_refinement; /* refinement steps of each solve with J (iparam SOLVE_REFINEMENT) */
  /* smoothing of the s rows by the predictor-corrector of the hybrid path following:
     s^2 = |u_T|^2 + smooth_c mu^2 (0: none, ANM series); smooth_mu: the mu of the fixed-mu
     IPM (anm_refinement) and of anm_build_point */
  double smooth_c;
  double smooth_mu;
  double* work_nd;
  double* work_m;
  /* Newton systems reduced to v (iparam NEWTON_SYSTEM = SCHUR_V, anm_schur_*): K = M +
     H P G P H^T, G = blkdiag(G_c); K_map: contribution -> entry of K (fixed pattern) */
  int schur;
  NumericsMatrix* K;
  CS_INT* K_map;
  int K_info; /* 0, or failure of the last reduction (u not interior, s row zero) */
  int* R_ptr; /* rows of H of contact c: R_idx[R_ptr[c] .. R_ptr[c + 1]] */
  int* R_idx;
  double* R_B;    /* (H P)(R_c, 3c..3c+2), |R_c| x 3 row-major, at R_ptr[c] * 3 */
  double* R_work; /* |R_c| x 3 */
  double* cdata;  /* per contact: u (3), r (3), a_T (2), beta of the point of the Jacobian */
  double* schur_dr;
  double* schur_g;
  /* sparse solver of J, K and M_lu (anm_set_solver), when lu_solver_set */
  NSM_linear_solver lu_solver;
  int lu_solver_set;
} anm_model;

/* Sparse solver of the LU factorizations of ANM (J, K, M_lu), the AUTO rule of GFC3D_IPM_SNM
   and GFC3D_IPM_FP: in a build where MUMPS is the default sparse solver, MUMPS on the
   mesh-like problems (gfc3d_ipm_mesh_like, decided once per solve) and CSparse otherwise
   (MUMPS 3 to 10 times slower on rigid bodies, FCLIB Spheres and Capsules; 2 times faster on
   LMA_block and FEA_Tire); in the other builds, the default sparse solver */
static void anm_set_solver(const anm_model* md, NumericsMatrix* A) {
  if (md->lu_solver_set && A && A->storageType == NM_SPARSE)
    NSM_linearSolverParams(A)->solver = md->lu_solver;
}

/* offsets of the blocks of x and of the rows */
#define ANM_U(md) 0
#define ANM_R(md) ((md)->nd)
#define ANM_S(md) (2 * (md)->nd)
#define ANM_V(md) (2 * (md)->nd + (md)->n)

static double anm_norm_inf(int size, const double* x) {
  double out = 0.0;
  for (int k = 0; k < size; k++) out = fmax(out, fabs(x[k]));
  return out;
}

/* y = P H^T v */
static void anm_H_v(anm_model* md, const double* v, double* y) {
  NM_tgemv(1.0, md->H, (double*)v, 0.0, y);
  for (int k = 0; k < md->nd; k++) y[k] *= md->p[k];
}

/* y = beta y + alpha H P r */
static void anm_Ht_r(anm_model* md, double alpha, const double* r, double beta, double* y) {
  for (int k = 0; k < md->nd; k++) md->work_nd[k] = md->p[k] * r[k];
  NM_gemv(alpha, md->H, md->work_nd, beta, y);
}

/* primal residual u - P H^T v - P b - E s (nd) */
static void anm_primal(anm_model* md, const double* x, double* out) {
  const double* u = x + ANM_U(md);
  const double* s = x + ANM_S(md);
  const double* v = x + ANM_V(md);
  anm_H_v(md, v, out);
  for (int k = 0; k < md->nd; k++) out[k] = u[k] - out[k] - md->w[k];
  for (int c = 0; c < md->n; c++) out[3 * c] -= s[c];
}

/* dual residual M v - H P r - q (m) */
static void anm_dual(anm_model* md, const double* x, double* out) {
  const double* r = x + ANM_R(md);
  const double* v = x + ANM_V(md);
  NV_copy(md->m, md->q, out);
  NM_gemv(1.0, md->M, (double*)v, -1.0, out);
  anm_Ht_r(md, -1.0, r, 1.0, out);
}

/* Jordan product of the second-order cone, per contact */
static void anm_jprod(int n, const double* x, const double* y, double* out) {
  for (int c = 0; c < n; c++) {
    const double* a = x + 3 * c;
    const double* b = y + 3 * c;
    double* o = out + 3 * c;
    double o0 = a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    double o1 = a[0] * b[1] + b[0] * a[1];
    double o2 = a[0] * b[2] + b[0] * a[2];
    o[0] = o0;
    o[1] = o1;
    o[2] = o2;
  }
}

/* out += alpha Q(x, y): the quadratic part of the homotopy, Q(x, y) = (0, x_u o y_r,
 * x_s y_s - x_uT . y_uT, 0) */
static void anm_add_Q(anm_model* md, double alpha, const double* x, const double* y,
                      double* out) {
  const double* xu = x + ANM_U(md);
  const double* yr = y + ANM_R(md);
  const double* xs = x + ANM_S(md);
  const double* ys = y + ANM_S(md);
  const double* yu = y + ANM_U(md);
  double* oc = out + ANM_R(md);
  double* os = out + ANM_S(md);
  for (int c = 0; c < md->n; c++) {
    const double* a = xu + 3 * c;
    const double* b = yr + 3 * c;
    oc[3 * c] += alpha * (a[0] * b[0] + a[1] * b[1] + a[2] * b[2]);
    oc[3 * c + 1] += alpha * (a[0] * b[1] + b[0] * a[1]);
    oc[3 * c + 2] += alpha * (a[0] * b[2] + b[0] * a[2]);
    os[c] += alpha * (xs[c] * ys[c] - a[1] * yu[3 * c + 1] - a[2] * yu[3 * c + 2]);
  }
}

/* |u_T| of contact c, smoothed by md->smooth_c mu^2 (hybrid predictor-corrector) */
static double anm_tangent_norm(const anm_model* md, const double* u, int c, double mu) {
  const double nt = hypot(u[3 * c + 1], u[3 * c + 2]);
  if (md->smooth_c <= 0.0) return nt;
  return sqrt(nt * nt + md->smooth_c * (mu * mu));
}

/* residual of the homotopy R(x) - mu (F + R0), F = (0, 2 e, 0, 0) */
static void anm_residual(anm_model* md, const double* x, double mu, double* out) {
  const double* u = x + ANM_U(md);
  const double* r = x + ANM_R(md);
  const double* s = x + ANM_S(md);
  anm_primal(md, x, out);
  anm_jprod(md->n, u, r, out + ANM_R(md));
  for (int c = 0; c < md->n; c++) {
    out[ANM_R(md) + 3 * c] -= 2.0 * mu;
    /* one expression (the contraction into FMAs is part of the reference results) */
    out[ANM_S(md) + c] = s[c] * s[c] - u[3 * c + 1] * u[3 * c + 1] -
                         u[3 * c + 2] * u[3 * c + 2] -
                         (md->smooth_c > 0.0 ? md->smooth_c * mu * mu : 0.0);
  }
  anm_dual(md, x, out + ANM_V(md));
  NV_axpy(md->size, -mu, md->R0, out);
}

/* residual of the IPM at fixed mu (sigma = 1): (primal, u o r - 2 mu e, s - |u_T|, dual) */
static void anm_ipm_residual(anm_model* md, const double* x, double mu, double* out) {
  const double* u = x + ANM_U(md);
  const double* r = x + ANM_R(md);
  const double* s = x + ANM_S(md);
  anm_primal(md, x, out);
  anm_jprod(md->n, u, r, out + ANM_R(md));
  for (int c = 0; c < md->n; c++) {
    out[ANM_R(md) + 3 * c] -= 2.0 * mu;
    out[ANM_S(md) + c] = s[c] - anm_tangent_norm(md, u, c, mu);
  }
  anm_dual(md, x, out + ANM_V(md));
}

/* errors of the reference implementation (infinity norms): max of the primal and dual
 * residuals, |u o r|, |s - |u_T||, max of the norms of (u o r)_i */
static double anm_global_error(anm_model* md, const double* x, double* work) {
  const double* u = x + ANM_U(md);
  const double* r = x + ANM_R(md);
  const double* s = x + ANM_S(md);
  double error = 0.0;
  anm_primal(md, x, work);
  error = fmax(error, anm_norm_inf(md->nd, work));
  anm_dual(md, x, work);
  error = fmax(error, anm_norm_inf(md->m, work));
  anm_jprod(md->n, u, r, work);
  error = fmax(error, anm_norm_inf(md->nd, work));
  for (int c = 0; c < md->n; c++) {
    error = fmax(error, NV_nrm2(3, work + 3 * c));
    error = fmax(error, fabs(s[c] - hypot(u[3 * c + 1], u[3 * c + 2])));
  }
  return error;
}

/* max over the cones of |x_T| - x_N (> 0: some cone is violated) */
static double anm_cone_violation(int n, const double* x) {
  double out = -INFINITY;
  for (int c = 0; c < n; c++) out = fmax(out, hypot(x[3 * c + 1], x[3 * c + 2]) - x[3 * c]);
  return out;
}

/* s = |u_T| (smoothed at md->smooth_mu) and v = M^-1 (q + H P r) from (u, r) */
static int anm_build_point(anm_model* md, double* x) {
  const double* u = x + ANM_U(md);
  const double* r = x + ANM_R(md);
  double* s = x + ANM_S(md);
  double* v = x + ANM_V(md);
  for (int c = 0; c < md->n; c++) s[c] = anm_tangent_norm(md, u, c, md->smooth_mu);
  NV_copy(md->m, md->q, v);
  anm_Ht_r(md, 1.0, r, 1.0, v);
  return NM_LU_solve(NM_preserve(md->M_lu), v, 1);
}

/* ---- Newton systems reduced to v (iparam NEWTON_SYSTEM = SCHUR_V) ----
 *
 * The Jacobian (anm_jacobian) per contact c, with t = b_P + g, g = P_c H_c^T dv:
 *   primal:          du - e0 ds = t                     (e0 = (1, 0, 0))
 *   s row:           a_T . du_T + beta ds = b_S         (anm: a_T = -2 u_T, beta = 2 s;
 *                                                         IPM: a_T = -u_T / |u_T|, beta = 1)
 *   complementarity: Arw(r) du + Arw(u) dr = b_C
 * gives ds = (b_S - a_T . t_T) / beta, du = t + e0 ds = L t + e0 b_S / beta with
 * L = I - e0 (0, a_T)^T / beta, and dr = Arw(u)^-1 (b_C - Arw(r) du) = dr0 - G_c g with
 * G_c = Arw(u)^-1 Arw(r) L and dr0 the value at g = 0. The equilibrium rows
 * M dv - H P dr = b_D become
 *   K dv = b_D + H P dr0,   K = M + H P G P H^T,   G = blkdiag(G_c),
 * a system of size m with the pattern of M + H H^T (nonsymmetric: LU), against 2 nd + n + m
 * for the full Jacobian. It needs Arw(u) invertible (u inside its cone) and beta != 0.
 * docs/devel/GLOBAL_FRICTION_CONTACT.md#ipm-anm-schur */

/* element count of an allocation (at least 1) */
#define ANM_COUNT(k) ((size_t)((k) > 0 ? (k) : 1))

/* z = Arw(u)^-1 y; returns 1 when u is not inside its cone */
static int anm_arw_solve(const double* u, const double* y, double* z) {
  const double nu = hypot(u[1], u[2]);
  const double det = (u[0] - nu) * (u[0] + nu);
  if (!(u[0] > 0.0) || !(det > 0.0)) return 1;
  const double z0 = (u[0] * y[0] - u[1] * y[1] - u[2] * y[2]) / det;
  z[1] = (y[1] - z0 * u[1]) / u[0];
  z[2] = (y[2] - z0 * u[2]) / u[0];
  z[0] = z0;
  return 0;
}

/* y = Arw(r) x */
static void anm_arw_prod(const double* r, const double* x, double* y) {
  y[0] = r[0] * x[0] + r[1] * x[1] + r[2] * x[2];
  y[1] = r[1] * x[0] + r[0] * x[1];
  y[2] = r[2] * x[0] + r[0] * x[2];
}

static int anm_cmp_int(const void* a, const void* b) {
  const int x = *(const int*)a, y = *(const int*)b;
  return (x > y) - (x < y);
}

/* Pattern of K, built once: rows R_c of each contact, (H P)(R_c, c), and the compressed
 * columns of K without duplicates (rows sorted) with the map of the contributions, in the
 * order of anm_schur_jacobian: the entries of M (compressed columns), then per contact the
 * |R_c| x |R_c| block (row-major). */
static void anm_schur_setup(anm_model* md) {
  const int n = md->n, m = md->m;
  CSparseMatrix* Hc = NM_csc(md->H);
  CSparseMatrix* Mc = NM_csc(md->M);
  int* mark = (int*)malloc((size_t)m * sizeof(int));
  for (int k = 0; k < m; k++) mark[k] = -1;
  md->R_ptr = (int*)malloc((size_t)(n + 1) * sizeof(int));
  md->R_ptr[0] = 0;
  for (int c = 0; c < n; c++) {
    int count = 0;
    for (int i = 0; i < 3; i++)
      for (CS_INT l = Hc->p[3 * c + i]; l < Hc->p[3 * c + i + 1]; l++) {
        const int k = (int)Hc->i[l];
        if (mark[k] != c) {
          mark[k] = c;
          count++;
        }
      }
    md->R_ptr[c + 1] = md->R_ptr[c] + count;
  }
  const int nR = md->R_ptr[n];
  int max_R = 0;
  for (int c = 0; c < n; c++)
    if (md->R_ptr[c + 1] - md->R_ptr[c] > max_R) max_R = md->R_ptr[c + 1] - md->R_ptr[c];
  md->R_idx = (int*)malloc(ANM_COUNT(nR) * sizeof(int));
  md->R_B = (double*)calloc(ANM_COUNT(3 * nR), sizeof(double));
  md->R_work = (double*)malloc(ANM_COUNT(3 * max_R) * sizeof(double));
  int* loc = (int*)malloc((size_t)m * sizeof(int));
  for (int k = 0; k < m; k++) mark[k] = -1;
  for (int c = 0; c < n; c++) {
    int* R = md->R_idx + md->R_ptr[c];
    int count = 0;
    for (int i = 0; i < 3; i++)
      for (CS_INT l = Hc->p[3 * c + i]; l < Hc->p[3 * c + i + 1]; l++) {
        const int k = (int)Hc->i[l];
        if (mark[k] != c) {
          mark[k] = c;
          R[count++] = k;
        }
      }
    qsort(R, (size_t)count, sizeof(int), anm_cmp_int);
    for (int a = 0; a < count; a++) loc[R[a]] = a;
    double* B = md->R_B + 3 * md->R_ptr[c];
    for (int i = 0; i < 3; i++)
      for (CS_INT l = Hc->p[3 * c + i]; l < Hc->p[3 * c + i + 1]; l++)
        B[3 * loc[Hc->i[l]] + i] += Hc->x[l] * md->p[3 * c + i];
  }

  /* contributions (row, column), in the order of anm_schur_jacobian */
  CS_INT nnzM = Mc->p[Mc->n];
  CS_INT ncontrib = nnzM;
  for (int c = 0; c < n; c++) {
    const CS_INT r = md->R_ptr[c + 1] - md->R_ptr[c];
    ncontrib += r * r;
  }
  CS_INT* ti = (CS_INT*)malloc(ANM_COUNT(ncontrib) * sizeof(CS_INT));
  CS_INT* tj = (CS_INT*)malloc(ANM_COUNT(ncontrib) * sizeof(CS_INT));
  CS_INT e = 0;
  for (CS_INT j = 0; j < Mc->n; j++)
    for (CS_INT l = Mc->p[j]; l < Mc->p[j + 1]; l++) {
      ti[e] = Mc->i[l];
      tj[e++] = j;
    }
  for (int c = 0; c < n; c++) {
    const int* R = md->R_idx + md->R_ptr[c];
    const int r = md->R_ptr[c + 1] - md->R_ptr[c];
    for (int a = 0; a < r; a++)
      for (int b = 0; b < r; b++) {
        ti[e] = R[a];
        tj[e++] = R[b];
      }
  }
  /* bucket by column, then unique sorted rows per column */
  CS_INT* cp = (CS_INT*)calloc((size_t)m + 1, sizeof(CS_INT));
  for (CS_INT k = 0; k < ncontrib; k++) cp[tj[k] + 1]++;
  for (int j = 0; j < m; j++) cp[j + 1] += cp[j];
  CS_INT* next = (CS_INT*)malloc((size_t)m * sizeof(CS_INT));
  for (int j = 0; j < m; j++) next[j] = cp[j];
  CS_INT* order = (CS_INT*)malloc(ANM_COUNT(ncontrib) * sizeof(CS_INT));
  for (CS_INT k = 0; k < ncontrib; k++) order[next[tj[k]]++] = k;
  CS_INT* Kp = (CS_INT*)malloc((size_t)(m + 1) * sizeof(CS_INT));
  CS_INT* Ki = (CS_INT*)malloc(ANM_COUNT(ncontrib) * sizeof(CS_INT));
  int* rows = (int*)malloc((size_t)m * sizeof(int));
  md->K_map = (CS_INT*)malloc(ANM_COUNT(ncontrib) * sizeof(CS_INT));
  for (int k = 0; k < m; k++) mark[k] = -1;
  CS_INT nz = 0;
  for (int j = 0; j < m; j++) {
    Kp[j] = nz;
    int count = 0;
    for (CS_INT q = cp[j]; q < cp[j + 1]; q++) {
      const int row = (int)ti[order[q]];
      if (mark[row] != j) {
        mark[row] = j;
        rows[count++] = row;
      }
    }
    qsort(rows, (size_t)count, sizeof(int), anm_cmp_int);
    for (int a = 0; a < count; a++) {
      loc[rows[a]] = (int)(nz + a);
      Ki[nz + a] = rows[a];
    }
    for (CS_INT q = cp[j]; q < cp[j + 1]; q++) md->K_map[order[q]] = loc[ti[order[q]]];
    nz += count;
  }
  Kp[m] = nz;
  md->K = NM_create(NM_SPARSE, m, m);
  anm_set_solver(md, md->K);
  NM_csc_alloc(md->K, nz);
  CSparseMatrix* K = numericsSparseMatrix(md->K)->csc;
  for (int j = 0; j <= m; j++) K->p[j] = Kp[j];
  for (CS_INT k = 0; k < nz; k++) {
    K->i[k] = Ki[k];
    K->x[k] = 0.0;
  }
  numericsSparseMatrix(md->K)->origin = NSM_CSC;
  numerics_printf_verbose(1,
                          "---- GFC3D - IPM ANM - Newton systems reduced to v: K %d x %d, "
                          "%ld nonzeros (full Jacobian %d x %d)",
                          m, m, (long)nz, md->size, md->size);
  free(rows);
  free(Ki);
  free(Kp);
  free(order);
  free(next);
  free(cp);
  free(tj);
  free(ti);
  free(loc);
  free(mark);
  md->cdata = (double*)malloc(ANM_COUNT(9 * n) * sizeof(double));
  md->schur_dr = NV_alloc(md->nd);
  md->schur_g = NV_alloc(md->nd);
}

static void anm_schur_free(anm_model* md) {
  if (md->K) NM_free(md->K);
  free(md->K_map);
  free(md->R_ptr);
  free(md->R_idx);
  free(md->R_B);
  free(md->R_work);
  free(md->cdata);
  free(md->schur_dr);
  free(md->schur_g);
}

/* K at the point x (anm = 1: s rows of the homotopy, 0: of the IPM at fixed mu), refactorized
 * with its fixed pattern; md->K_info = 1 when the reduction is not possible at x */
static NumericsMatrix* anm_schur_jacobian(anm_model* md, const double* x, int anm) {
  const int n = md->n;
  const double* u = x + ANM_U(md);
  const double* r = x + ANM_R(md);
  const double* s = x + ANM_S(md);
  if (!md->K) anm_schur_setup(md);
  md->K_info = 0;
  CSparseMatrix* Mc = NM_csc(md->M);
  CSparseMatrix* K = numericsSparseMatrix(md->K)->csc;
  double* Kx = K->x;
  const CS_INT nzK = K->p[K->n];
  for (CS_INT k = 0; k < nzK; k++) Kx[k] = 0.0;
  CS_INT e = 0;
  const CS_INT nnzM = Mc->p[Mc->n];
  for (CS_INT l = 0; l < nnzM; l++) Kx[md->K_map[e++]] += Mc->x[l];
  for (int c = 0; c < n; c++) {
    const double* uc = u + 3 * c;
    const double* rc = r + 3 * c;
    double* cd = md->cdata + 9 * c;
    double a1, a2, beta;
    if (anm) {
      a1 = -2.0 * uc[1];
      a2 = -2.0 * uc[2];
      beta = 2.0 * s[c];
    } else {
      const double nt = md->smooth_c > 0.0
                            ? sqrt(uc[1] * uc[1] + uc[2] * uc[2] +
                                   md->smooth_c * (md->smooth_mu * md->smooth_mu))
                            : hypot(uc[1], uc[2]);
      a1 = nt > 0.0 ? -uc[1] / nt : 0.0;
      a2 = nt > 0.0 ? -uc[2] / nt : 0.0;
      beta = 1.0;
    }
    for (int i = 0; i < 3; i++) {
      cd[i] = uc[i];
      cd[3 + i] = rc[i];
    }
    cd[6] = a1;
    cd[7] = a2;
    cd[8] = beta;
    /* G_c = Arw(u)^-1 Arw(r) L, column by column: L e_j = e_j - e0 a_j / beta */
    double G[9]; /* row-major */
    int bad = (beta == 0.0);
    for (int j = 0; j < 3 && !bad; j++) {
      double Le[3] = {0.0, 0.0, 0.0}, y[3], z[3];
      Le[j] = 1.0;
      if (j > 0) Le[0] = -(j == 1 ? a1 : a2) / beta;
      anm_arw_prod(rc, Le, y);
      bad = anm_arw_solve(uc, y, z);
      for (int i = 0; i < 3; i++) G[3 * i + j] = z[i];
    }
    if (bad) {
      md->K_info = 1;
      return md->K;
    }
    /* block (H P)(R_c, c) G_c (H P)(R_c, c)^T */
    const int nr = md->R_ptr[c + 1] - md->R_ptr[c];
    const double* B = md->R_B + 3 * md->R_ptr[c];
    double* T = md->R_work;
    for (int a = 0; a < nr; a++)
      for (int j = 0; j < 3; j++)
        T[3 * a + j] = B[3 * a] * G[j] + B[3 * a + 1] * G[3 + j] + B[3 * a + 2] * G[6 + j];
    for (int a = 0; a < nr; a++)
      for (int b = 0; b < nr; b++)
        Kx[md->K_map[e++]] +=
            T[3 * a] * B[3 * b] + T[3 * a + 1] * B[3 * b + 1] + T[3 * a + 2] * B[3 * b + 2];
  }
  /* the compressed columns of K hold the new values: their version is now the latest, so that
     the storages derived from them are built again (the triplet given to MUMPS kept the
     values of the first iteration otherwise) */
  NSM_inc_version(numericsSparseMatrix(md->K), NSM_CSC);
  /* same pattern: refactorization (a first factorization the first time) */
  if (NM_LU_factorized(md->K)) {
    if (NM_LU_refactorize(md->K)) md->K_info = 2;
  }
  return md->K;
}

/* b := J^-1 b by the reduction to v (J the Jacobian of the last anm_schur_jacobian) */
static int anm_schur_solve(const anm_model* md, double* b) {
  if (md->K_info) return md->K_info;
  const int n = md->n, nd = md->nd;
  double* bP = b + ANM_U(md);
  double* bC = b + ANM_R(md);
  double* bS = b + ANM_S(md);
  double* bD = b + ANM_V(md);
  double* dr0 = md->schur_dr;
  for (int c = 0; c < n; c++) {
    const double* cd = md->cdata + 9 * c;
    const double* t = bP + 3 * c;
    double du[3], y[3];
    du[0] = t[0] + (bS[c] - cd[6] * t[1] - cd[7] * t[2]) / cd[8];
    du[1] = t[1];
    du[2] = t[2];
    anm_arw_prod(cd + 3, du, y);
    for (int i = 0; i < 3; i++) y[i] = bC[3 * c + i] - y[i];
    anm_arw_solve(cd, y, dr0 + 3 * c);
  }
  /* K dv = b_D + H P dr0 */
  for (int k = 0; k < nd; k++) md->work_nd[k] = md->p[k] * dr0[k];
  NM_gemv(1.0, md->H, md->work_nd, 1.0, bD);
  int info;
  if (md->solve_refinement <= 0)
    info = NM_LU_solve(md->K, bD, 1);
  else {
    double residual = 0.0;
    int solves = 0;
    info = NM_LU_solve_refined(md->K, md->K, bD, md->solve_refinement, &residual, &solves);
  }
  if (info) return info;
  /* g = P H^T dv, then ds, du, dr per contact */
  double* g = md->schur_g;
  NM_tgemv(1.0, md->H, bD, 0.0, g);
  for (int k = 0; k < nd; k++) g[k] *= md->p[k];
  for (int c = 0; c < n; c++) {
    const double* cd = md->cdata + 9 * c;
    double t[3], y[3], dr[3];
    for (int i = 0; i < 3; i++) t[i] = bP[3 * c + i] + g[3 * c + i];
    const double ds = (bS[c] - cd[6] * t[1] - cd[7] * t[2]) / cd[8];
    t[0] += ds; /* du */
    anm_arw_prod(cd + 3, t, y);
    for (int i = 0; i < 3; i++) y[i] = bC[3 * c + i] - y[i];
    anm_arw_solve(cd, y, dr);
    for (int i = 0; i < 3; i++) {
      bP[3 * c + i] = t[i];
      bC[3 * c + i] = dr[i];
    }
    bS[c] = ds;
  }
  return 0;
}

/* Jacobian of the homotopy (anm = 1: s row 2 s ds - 2 u_T du_T) or of the IPM at fixed mu
 * (anm = 0: s row ds - u_T/|u_T| du_T). Rows: primal, complementarity, s, equilibrium; the
 * diagonal blocks for the unknowns (u, r, s, v) are I, Arrow(u), 2s (or I), M. */
static NumericsMatrix* anm_jacobian(anm_model* md, const double* x, int anm) {
  if (md->schur) return anm_schur_jacobian(md, x, anm);
  const int nd = md->nd, n = md->n, m = md->m;
  const double* u = x + ANM_U(md);
  const double* r = x + ANM_R(md);
  const double* s = x + ANM_S(md);
  CSparseMatrix* Hc = NM_csc(md->H);
  CSparseMatrix* Mc = NM_csc(md->M);
  CS_INT nnzH = Hc->p[Hc->n];
  CS_INT nnzM = Mc->p[Mc->n];
  /* The Jacobian is created at the first call and then kept in md: the entries below are
     the same at each call (same rows, columns and order), so the next calls rewrite the
     values of the triplet and copy them to the compressed columns (J_map), whose pattern is
     unchanged. With CSparse the symbolic analysis of the LU is then kept (NM_LU_refactorize:
     same ordering, new numeric factorization with its pivoting, i.e. the factors of a new
     factorization); the other solvers factorize again. */
  NumericsMatrix* J = md->J;
  const int first = (J == NULL);
  if (first) {
    J = NM_create(NM_SPARSE, md->size, md->size);
    anm_set_solver(md, J);
    NM_triplet_alloc(J, nd + n + 2 * nnzH + 14 * n + 3 * n + nnzM);
    md->J = J;
  }
  CSparseMatrix* T = first ? NM_triplet(J) : J->sparse->triplet;
  if (!first && !md->J_map_tried) {
    md->J_map_tried = 1;
    if (J->sparse->csc) md->J_map = CSparseMatrix_compress_map(T, J->sparse->csc);
  }
  T->nz = 0;
  const CS_INT P0 = 0, C0 = nd, S0 = 2 * nd, D0 = 2 * nd + n;
  const CS_INT cu = 0, cr = nd, cs = 2 * nd, cv = 2 * nd + n;

  /* primal rows: [I, 0, -E, -P H^T] */
  for (int k = 0; k < nd; k++) CSparseMatrix_entry(T, P0 + k, cu + k, 1.0);
  for (int c = 0; c < n; c++) CSparseMatrix_entry(T, P0 + 3 * c, cs + c, -1.0);
  /* H is m x nd: H(k, j) enters (P H^T)(j, k) and (H P)(k, j) */
  for (CS_INT j = 0; j < Hc->n; j++)
    for (CS_INT l = Hc->p[j]; l < Hc->p[j + 1]; l++) {
      CS_INT k = Hc->i[l];
      double value = md->p[j] * Hc->x[l];
      CSparseMatrix_entry(T, P0 + j, cv + k, -value);
      CSparseMatrix_entry(T, D0 + k, cr + j, -value);
    }
  /* complementarity rows: [Arrow(r), Arrow(u), 0, 0] */
  for (int c = 0; c < n; c++) {
    const CS_INT row = C0 + 3 * c;
    const double* blocks[2] = {r + 3 * c, u + 3 * c};
    const CS_INT cols[2] = {cu + 3 * c, cr + 3 * c};
    for (int b = 0; b < 2; b++) {
      const double* a = blocks[b];
      const CS_INT col = cols[b];
      CSparseMatrix_entry(T, row, col, a[0]);
      CSparseMatrix_entry(T, row, col + 1, a[1]);
      CSparseMatrix_entry(T, row, col + 2, a[2]);
      CSparseMatrix_entry(T, row + 1, col, a[1]);
      CSparseMatrix_entry(T, row + 1, col + 1, a[0]);
      CSparseMatrix_entry(T, row + 2, col, a[2]);
      CSparseMatrix_entry(T, row + 2, col + 2, a[0]);
    }
  }
  /* s rows */
  for (int c = 0; c < n; c++) {
    const CS_INT row = S0 + c;
    const double u1 = u[3 * c + 1], u2 = u[3 * c + 2];
    if (anm) {
      CSparseMatrix_entry(T, row, cu + 3 * c + 1, -2.0 * u1);
      CSparseMatrix_entry(T, row, cu + 3 * c + 2, -2.0 * u2);
      CSparseMatrix_entry(T, row, cs + c, 2.0 * s[c]);
    } else {
      const double nt =
          md->smooth_c > 0.0
              ? sqrt(u1 * u1 + u2 * u2 + md->smooth_c * (md->smooth_mu * md->smooth_mu))
              : hypot(u1, u2);
      CSparseMatrix_entry(T, row, cu + 3 * c + 1, nt > 0.0 ? -u1 / nt : 0.0);
      CSparseMatrix_entry(T, row, cu + 3 * c + 2, nt > 0.0 ? -u2 / nt : 0.0);
      CSparseMatrix_entry(T, row, cs + c, 1.0);
    }
  }
  /* equilibrium rows: [0, -H P, 0, M] (the -H P part is above) */
  for (CS_INT j = 0; j < Mc->n; j++)
    for (CS_INT l = Mc->p[j]; l < Mc->p[j + 1]; l++)
      CSparseMatrix_entry(T, D0 + Mc->i[l], cv + j, Mc->x[l]);
  (void)m;
  if (first) return J; /* factorized by the first solve */
  NSM_linear_solver_params* params = NSM_linearSolverParams(J);
  if (md->J_map && J->sparse->csc) {
    double* Cx = J->sparse->csc->x;
    for (CS_INT k = 0; k < T->nz; k++) Cx[md->J_map[k]] = T->x[k];
    if (params->solver == NSM_CSPARSE && params->linear_solver_data && NM_LU_factorized(J) &&
        !NM_LU_refactorize(J))
      return J;
  } else {
    NM_clearCSC(J); /* compressed again from the triplet */
  }
  /* new factorization at the next solve */
  if (params->linear_solver_data && params->solver_free_hook) params->solver_free_hook(params);
  params->linear_solver_data = NULL;
  params->solver_free_hook = NULL;
  NM_set_LU_factorized(J, false);
  return J;
}

/* b := J^-1 b (LU of J at the first call), with at most md->solve_refinement steps of
 * iterative refinement on J (none by default: the steps and the end point did not change on
 * Chute, and the refinement took 2/3 of the solve time) */
static int anm_solve(const anm_model* md, NumericsMatrix* J, double* b) {
  if (md->schur) return anm_schur_solve(md, b);
  if (md->solve_refinement <= 0) return NM_LU_solve(J, b, 1);
  double residual = 0.0;
  int solves = 0;
  return NM_LU_solve_refined(J, J, b, md->solve_refinement, &residual, &solves);
}

/* Step length to the boundary of the cones of (u, r) along dx, times gamma, at most 1;
 * returns -1 when the discriminant is negative in the branch that needs it (the reference
 * raises an exception there). */
static double anm_step_length(int n, const double* x, const double* dx, double gamma) {
  double step = INFINITY;
  for (int k = 0; k < 2 * n; k++) {
    const int i = 3 * k;
    double a = hypot(dx[i + 1], dx[i + 2]);
    a = (dx[i] - a) * (dx[i] + a);
    double b = x[i] * dx[i] - x[i + 1] * dx[i + 1] - x[i + 2] * dx[i + 2];
    double c = hypot(x[i + 1], x[i + 2]);
    c = (x[i] - c) * (x[i] + c);
    double d = b * b - a * c;
    double alpha;
    if (a < 0 || (b < 0 && d > 0)) {
      if (d < 0) return -1.0;
      alpha = (b > 0) ? -(b + sqrt(d)) / a : c / (-b + sqrt(d));
    } else if (a == 0.0 && b < 0) {
      alpha = -c / b / 2;
    } else {
      alpha = INFINITY;
    }
    step = fmin(step, alpha);
  }
  return fmin(gamma * step, 1.0);
}

/* IPM at fixed mu from (u, r) of x (s and v rebuilt): brings the point back to the central
 * path. Returns 0, 1 (step < 1e-20), 2 (r does not move), 10 (cone step undefined), 11
 * (linear solver). */
static int anm_refinement(anm_model* md, double* x, double mu, double tol, double* rhs,
                          double* work) {
  const int size = md->size, nd = md->nd;
  int flag = 0;
  md->smooth_mu = mu;
  anm_build_point(md, x);
  for (int it = 0; it < ANM_REFINEMENT_MAX_ITER; it++) {
    anm_ipm_residual(md, x, mu, rhs);
    double error = fmax(anm_norm_inf(nd, rhs), anm_norm_inf(md->m, rhs + ANM_V(md)));
    error = fmax(error, NV_nrm2(nd, rhs + ANM_R(md)));
    error = fmax(error, anm_norm_inf(md->n, rhs + ANM_S(md)));
    if (error < tol) break;
    NumericsMatrix* J = anm_jacobian(md, x, 0); /* owned by md */
    NV_scal(size, -1.0, rhs);
    int info = anm_solve(md, J, rhs);
    if (info) {
      flag = 11;
      break;
    }
    double alpha = anm_step_length(md->n, x, rhs, 0.99);
    if (alpha < 0) {
      flag = 10;
      break;
    }
    if (alpha < 1e-20) {
      flag = 1;
      break;
    }
    NV_axpy(size, alpha, rhs, x);
    double* r = x + ANM_R(md);
    double nr = anm_norm_inf(nd, r);
    for (int k = 0; k < nd; k++) work[k] = alpha * rhs[ANM_R(md) + k];
    if (anm_norm_inf(nd, work) <= 1e-20 * nr) {
      flag = 2;
      break;
    }
  }
  return flag;
}

/* Taylor series of the branch through (x0, mu0): x(a) = sum X_k a^k, mu(a) = sum MU_k a^k,
 * k = 0..degree, with the arc length condition <x_1, x_k> = 0 (k >= 2) and |x_1| = scaling.
 * One LU of the Jacobian at x0, one solve per order. a_max: radius where the last term is
 * tol_anm times the first one. The series is rescaled when a term leaves [1e-100, 1e100]
 * and the scaling of the next step adapted when the last term leaves [1e-10, 1e10].
 * Returns 0, or the info of the linear solver. */
static int anm_series(anm_model* md, const double* x0, double mu0, int degree, double tol_anm,
                      double* scaling, double* X, double* MU, double* a_max, double* rhs) {
  const int size = md->size;
  NV_copy(size, x0, X);
  MU[0] = mu0;
  NumericsMatrix* J = anm_jacobian(md, x0, 1); /* owned by md */
  int info = 0;

  /* order 1: J x1 = mu1 (F + R0) */
  double* x1 = X + size;
  NV_copy(size, md->R0, x1);
  for (int c = 0; c < md->n; c++) x1[ANM_R(md) + 3 * c] += 2.0;
  info = anm_solve(md, J, x1);
  if (info) goto out;
  double s = *scaling;
  double mu1 = s / NV_nrm2(size, x1);
  NV_scal(size, mu1, x1);
  MU[1] = mu1;

  for (int d = 2; d <= degree; d++) {
    double* xd = X + d * size;
    for (int k = 0; k < size; k++) rhs[k] = 0.0;
    for (int i = 1; i < d; i++) anm_add_Q(md, -1.0, X + i * size, X + (d - i) * size, rhs);
    info = anm_solve(md, J, rhs);
    if (info) goto out;
    /* x_d = (mu_d / mu_1) x_1 + x_nl, <x_1, x_d> = 0 */
    MU[d] = -NV_dot(size, x1, rhs) * mu1 / (s * s);
    NV_copy(size, rhs, xd);
    NV_axpy(size, MU[d] / mu1, x1, xd);
    double norm_d = NV_nrm2(size, xd);
    if (norm_d >= 1e100 || norm_d <= 1e-100) {
      /* change of parameter a -> a / ratio: term k scaled by ratio^k */
      double ratio = pow(1.0 / norm_d, 1.0 / d);
      double factor = 1.0;
      for (int e = 1; e <= d; e++) {
        factor *= ratio;
        NV_scal(size, factor, X + e * size);
        MU[e] *= factor;
      }
      s *= ratio;
      mu1 *= ratio;
      *scaling = s;
      numerics_printf_verbose(2, "gfc3d_ipm_anm: series rescaled at order %d, ratio %.2e", d,
                              ratio);
    }
  }
  {
    const double norm_1 = NV_nrm2(size, x1);
    const double norm_N = NV_nrm2(size, X + degree * size);
    *a_max = pow(tol_anm * norm_1 / norm_N, 1.0 / (degree - 1));
    if (norm_N >= 1e10 || norm_N <= 1e-10) *scaling *= pow(1.0 / norm_N, 1.0 / degree);
  }
out:
  return info;
}

/* y = sum_k X_k a^k (Horner) */
static void anm_eval(int size, int degree, const double* X, double a, double* y) {
  NV_copy(size, X + degree * size, y);
  for (int k = degree - 1; k >= 0; k--) {
    NV_scal(size, a, y);
    NV_axpy(size, 1.0, X + k * size, y);
  }
}

static double anm_poly(int degree, const double* c, double a) {
  double y = c[degree];
  for (int k = degree - 1; k >= 0; k--) y = y * a + c[k];
  return y;
}

static double anm_poly_der(int degree, const double* c, double a) {
  double y = degree * c[degree];
  for (int k = degree - 1; k >= 1; k--) y = y * a + k * c[k];
  return y;
}

/* first root of mu(a) on direction * (0, a_max): sign change on a grid, bisection, Newton.
 * Returns 1 and *a_root if found. */
/* ---- Pade step (docs/devel/GLOBAL_FRICTION_CONTACT.md#ipm-chute) ----
 * Cochelin (1994), Elhage-Hussein, Cochelin, Damil, Potier-Ferry (2000). The terms of the
 * series of a step are scaled to the radius of the polynomial step, y_k = X_k h^k with
 * h = direction a_max, t = a / h. The approximant of order N is of type [N-1/N-1], with a
 * denominator common to all the unknowns and to mu:
 *   P_N(t) = y_0 + sum_{i=1}^{N-1} t^i D_{N-1-i}(t) / D_{N-1}(t) y_i,
 *   D_k(t) = sum_{j=0}^{k} d_j t^j, d_0 = 1,
 * d chosen so that the coefficient of t^N of D_{N-1}(t) (x(t) - x_0) is orthogonal to
 * y_1 ... y_{N-1}: d_{N-i} = beta_i, beta the least-squares projection of -y_N on them (QR of
 * y_1 ... y_{N-1} by modified Gram-Schmidt with reorthogonalization, back substitution).
 * P_{N-1} is the approximant of the series truncated at N-1 (leading block of the same R).
 * The step is the largest t in [1, ANM_PADE_T_MAX] (scanned by ANM_PADE_T_RATIO) with
 * |P_N(t) - P_{N-1}(t)| <= tol |P_N(t) - y_0| and D_{N-1}, D_{N-2} > 0 on [0, t]. */
typedef struct {
  int N, ld, size;
  double h;
  double* y;  /* scaled terms y_0 ... y_N, (N+1) x size */
  double* nu; /* scaled terms of mu */
  double* Q;  /* orthonormal basis of y_1 ... y_{N-1}, ld x size */
  double* R;  /* ld x ld, column major */
  double* dN; /* denominator of P_N, degree ld */
  double* dM; /* denominator of P_{N-1}, degree ld - 1 */
  double* w;  /* weights, workspace (N + 1 each) */
  double* wp;
  double* c;
  double* beta;
  int tried, accepted, shortened;
  double t_sum;
} anm_pade;

static void anm_pade_init(anm_pade* pd, int N, int size) {
  pd->N = N;
  pd->ld = N - 1;
  pd->size = size;
  pd->y = NV_alloc((N + 1) * size);
  pd->Q = NV_alloc((N - 1) * size);
  pd->R = NV_alloc((N - 1) * (N - 1));
  pd->nu = NV_alloc(7 * (N + 1));
  pd->dN = pd->nu + (N + 1);
  pd->dM = pd->dN + (N + 1);
  pd->w = pd->dM + (N + 1);
  pd->wp = pd->w + (N + 1);
  pd->c = pd->wp + (N + 1);
  pd->beta = pd->c + (N + 1);
}

static void anm_pade_free(anm_pade* pd) {
  free(pd->y);
  free(pd->Q);
  free(pd->R);
  free(pd->nu);
}

/* D_L(t) */
static double anm_pade_den(const double* d, int L, double t) {
  double v = d[L];
  for (int j = L - 1; j >= 0; j--) v = v * t + d[j];
  return v;
}

/* w_i = t^i D_{L-i}(t) / D_L(t), i = 1..L */
static void anm_pade_weights(const double* d, int L, double t, double* w) {
  const double den = anm_pade_den(d, L, t);
  double ti = 1.0;
  for (int i = 1; i <= L; i++) {
    ti *= t;
    w[i] = ti * anm_pade_den(d, L - i, t) / den;
  }
}

/* denominator d (degree L) from R[0:L, 0:L] beta = -c; returns 0 if R is singular */
static int anm_pade_denominator(anm_pade* pd, int L, const double* c, double* d) {
  const int ld = pd->ld;
  for (int i = L - 1; i >= 0; i--) {
    double v = -c[i];
    for (int j = i + 1; j < L; j++) v -= pd->R[i + j * ld] * pd->beta[j];
    if (pd->R[i + i * ld] == 0.0) return 0;
    pd->beta[i] = v / pd->R[i + i * ld];
    if (!isfinite(pd->beta[i])) return 0;
  }
  d[0] = 1.0;
  for (int i = 0; i < L; i++) d[L - i] = pd->beta[i]; /* beta_i multiplies y_{i+1} */
  return 1;
}

/* |sum_{i=1}^{L} c_i y_i| = |R c| */
static double anm_pade_norm(const anm_pade* pd, int L, const double* c) {
  const int ld = pd->ld;
  double n2 = 0.0;
  for (int i = 0; i < L; i++) {
    double v = 0.0;
    for (int j = i; j < L; j++) v += pd->R[i + j * ld] * c[j + 1];
    n2 += v * v;
  }
  return sqrt(n2);
}

/* approximants of the series (X, MU) of a step of radius h = direction a_max; *t_max: the
 * Pade step length in units of h. Returns 1 if it is longer than the polynomial step. */
static int anm_pade_build(anm_pade* pd, const double* X, const double* MU, double h,
                          double tol, double* t_max) {
  const int N = pd->N, ld = pd->ld, size = pd->size;
  pd->h = h;
  pd->tried++;
  double f = 1.0;
  for (int k = 0; k <= N; k++) {
    NV_copy(size, X + k * size, pd->y + k * size);
    if (k) NV_scal(size, f, pd->y + k * size);
    pd->nu[k] = MU[k] * f;
    f *= h;
  }
  for (int i = 0; i < ld * ld; i++) pd->R[i] = 0.0;
  for (int j = 0; j < ld; j++) {
    double* q = pd->Q + j * size;
    NV_copy(size, pd->y + (j + 1) * size, q);
    for (int pass = 0; pass < 2; pass++)
      for (int i = 0; i < j; i++) {
        const double r = NV_dot(size, pd->Q + i * size, q);
        pd->R[i + j * ld] += r;
        NV_axpy(size, -r, pd->Q + i * size, q);
      }
    const double nq = NV_nrm2(size, q);
    if (!(nq > 0.0)) return 0;
    pd->R[j + j * ld] = nq;
    NV_scal(size, 1.0 / nq, q);
  }
  /* P_N: projection of y_N; P_{N-1}: projection of y_{N-1} (column ld - 1 of R) */
  for (int i = 0; i < ld; i++) pd->c[i] = NV_dot(size, pd->Q + i * size, pd->y + N * size);
  if (!anm_pade_denominator(pd, ld, pd->c, pd->dN)) return 0;
  for (int i = 0; i < ld - 1; i++) pd->c[i] = pd->R[i + (ld - 1) * ld];
  if (!anm_pade_denominator(pd, ld - 1, pd->c, pd->dM)) return 0;

  double t_ok = 0.0;
  for (double t = 1.0; t <= ANM_PADE_T_MAX; t *= ANM_PADE_T_RATIO) {
    /* denominators positive on [0, 1] at the first t, then on [t / ratio, t] */
    const double t0 = (t == 1.0) ? 0.0 : t / ANM_PADE_T_RATIO;
    const int samples = (t == 1.0) ? 50 : 8;
    int positive = 1;
    for (int k = 0; k <= samples && positive; k++) {
      const double tau = t0 + (t - t0) * k / samples;
      if (anm_pade_den(pd->dN, ld, tau) <= 0.0 || anm_pade_den(pd->dM, ld - 1, tau) <= 0.0)
        positive = 0;
    }
    if (!positive) break;
    anm_pade_weights(pd->dN, ld, t, pd->w);
    anm_pade_weights(pd->dM, ld - 1, t, pd->wp);
    pd->wp[ld] = 0.0;
    for (int i = 1; i <= ld; i++) pd->c[i] = pd->w[i] - pd->wp[i];
    const double difference = anm_pade_norm(pd, ld, pd->c);
    if (!(difference <= tol * anm_pade_norm(pd, ld, pd->w))) break;
    t_ok = t;
  }
  *t_max = t_ok;
  return t_ok > 1.0;
}

/* x = P_N(t), mu = P_N^mu(t) and d mu / d a at t (central difference) */
static void anm_pade_eval(anm_pade* pd, double t, double* x, double* mu, double* mu_der) {
  const int ld = pd->ld, size = pd->size;
  anm_pade_weights(pd->dN, ld, t, pd->w);
  NV_copy(size, pd->y, x);
  for (int i = 1; i <= ld; i++) NV_axpy(size, pd->w[i], pd->y + i * size, x);
  double m = pd->nu[0];
  for (int i = 1; i <= ld; i++) m += pd->w[i] * pd->nu[i];
  *mu = m;
  const double e = 1e-6;
  double m_plus = pd->nu[0], m_minus = pd->nu[0];
  anm_pade_weights(pd->dN, ld, t * (1.0 + e), pd->wp);
  for (int i = 1; i <= ld; i++) m_plus += pd->wp[i] * pd->nu[i];
  anm_pade_weights(pd->dN, ld, t * (1.0 - e), pd->wp);
  for (int i = 1; i <= ld; i++) m_minus += pd->wp[i] * pd->nu[i];
  *mu_der = (m_plus - m_minus) / (2.0 * e * t * pd->h);
}

static int anm_find_root(int degree, const double* MU, double direction, double a_max,
                         double* a_root) {
  double a_prev = 0.0, f_prev = MU[0];
  for (int k = 1; k <= ANM_ROOT_SAMPLES; k++) {
    double a = direction * a_max * k / ANM_ROOT_SAMPLES;
    double f = anm_poly(degree, MU, a);
    if ((f_prev > 0) != (f > 0)) {
      double lo = a_prev, hi = a, flo = f_prev;
      for (int i = 0; i < 60; i++) {
        double mid = 0.5 * (lo + hi);
        double fm = anm_poly(degree, MU, mid);
        if ((fm > 0) == (flo > 0)) {
          lo = mid;
          flo = fm;
        } else
          hi = mid;
      }
      double root = 0.5 * (lo + hi);
      for (int i = 0; i < 5; i++) {
        double der = anm_poly_der(degree, MU, root);
        if (der == 0.0) break;
        root -= anm_poly(degree, MU, root) / der;
      }
      if (fabs(root) >= a_max) return 0;
      *a_root = root;
      return 1;
    }
    a_prev = a;
    f_prev = f;
  }
  return 0;
}

/* history of the ends of the last continuation steps, for the roll-backs */
typedef struct {
  double* x[ANM_HISTORY];
  double mu[ANM_HISTORY], direction[ANM_HISTORY], scaling[ANM_HISTORY];
  int first, count;
} anm_history;

static void anm_history_push(anm_history* h, int size, const double* x, double mu,
                             double direction, double scaling) {
  int slot;
  if (h->count == ANM_HISTORY) {
    slot = h->first;
    h->first = (h->first + 1) % ANM_HISTORY;
  } else {
    slot = (h->first + h->count) % ANM_HISTORY;
    h->count++;
  }
  NV_copy(size, x, h->x[slot]);
  h->mu[slot] = mu;
  h->direction[slot] = direction;
  h->scaling[slot] = scaling;
}

static int anm_history_top(const anm_history* h) {
  return (h->first + h->count - 1) % ANM_HISTORY;
}

/* error of the original problem at x: reaction P r, velocity H^T v + b */
static double anm_original_error(GlobalFrictionContactProblem* problem, anm_model* md,
                                 const double* x, double tol, SolverOptions* error_options,
                                 double norm_q, double norm_b, double* r_work,
                                 double* u_work) {
  if (!error_options) return INFINITY;
  const double* r = x + ANM_R(md);
  for (int k = 0; k < md->nd; k++) r_work[k] = md->p[k] * r[k];
  double error = INFINITY;
  gfc3d_compute_error(problem, r_work, u_work, (double*)(x + ANM_V(md)), tol, error_options,
                      norm_q, norm_b, &error);
  return isfinite(error) ? error : INFINITY;
}

/* ---- Hybrid path following (docs/devel/GLOBAL_FRICTION_CONTACT.md#ipm-chute) ----
 * SICONOS_FRICTION_3D_IPM_ANM_PATH_FOLLOWING_HYBRID: a pseudo-arclength predictor-corrector
 * follows the homotopy path G(x, mu) = R(x) - mu (F + R0) = 0 from the starting point, with
 * the s rows smoothed (s^2 = |u_T|^2 + c mu^2); the ANM series take over when it reaches
 * mu_end mu0 or the error switch_error, stalls, or goes back up the path, from its end point
 * or from a checkpoint (points spaced in mu kept on the way), without smoothing.
 * Port of the prototype anm_pade3/anm_pc.c (environment variables ANM_PC, ANM_HYBRID,
 * ANM_SMOOTH_C, ANM_SMOOTH_P = 2, ANM_PC_SWITCH, ANM_PC_MU_END -> iparam PATH_FOLLOWING,
 * dparam PC_SMOOTHING, PC_SWITCH_ERROR, PC_MU_END). Same iterates as the prototype, bit for
 * bit, except: |u_T| by hypot when there is no smoothing (the ANM series then give the
 * iterates of PATH_FOLLOWING_ANM), and the Pade step of this file (the prototype also
 * accepted Pade steps shorter than 1.05 times the polynomial step); the frozen-s check of the
 * prototype is not ported. */

/* corrector: chord Newton iterations, convergence when |G| <= ANM_PC_ETA mu */
#define ANM_PC_KMAX 4
#define ANM_PC_ETA 0.1
/* predictor: mu changes by at most a factor ANM_PC_THETA (or 1 / ANM_PC_THETA) per step */
#define ANM_PC_THETA 0.1
/* step growth after a corrector converged in one iteration */
#define ANM_PC_GROW 1.5
/* attempts of a step (step halved after each rejection, recovery every third) */
#define ANM_PC_ATTEMPTS 40
/* stagnation: hand over after this many recoveries or steps */
#define ANM_PC_MAX_RESTARTS 10
#define ANM_PC_MAX_STEPS 600
/* checkpoints: at most ANM_PC_CK_MAX, a new one when mu decreased by ANM_PC_CK_RATIO */
#define ANM_PC_CK_MAX 8
#define ANM_PC_CK_RATIO 3.0

typedef struct {
  int restarts, steps, rejected, factorizations, solves, folds;
} anm_pc_stats;

typedef struct {
  double* x; /* ANM_PC_CK_MAX points */
  double mu[ANM_PC_CK_MAX];
  int count;
} anm_checkpoints;

/* stop flags of the predictor-corrector (hybrid hand-over to the ANM series) */
enum {
  ANM_PC_STEP_REJECTED = 1, /* no step accepted after ANM_PC_ATTEMPTS attempts */
  ANM_PC_MU_UP = 2,         /* mu went back up the path (> 1e3 its minimum) */
  ANM_PC_MU_ZERO = 6,       /* mu < 1e-30 */
  ANM_PC_SOLVE = 11,        /* linear solver */
  ANM_PC_MU_END = 12,       /* end of the path, mu < mu_end mu0 */
  ANM_PC_SWITCH = 13,       /* error below switch_error */
  ANM_PC_STAGNATION = 14    /* too many recoveries or steps */
};

static double anm_pc_residual(anm_model* md, const double* x, double mu, double* out) {
  anm_residual(md, x, mu, out);
  return anm_norm_inf(md->size, out);
}

/* (u, r) strictly inside the cones and s >= 0 */
static int anm_pc_inside(const anm_model* md, const double* x) {
  for (int c = 0; c < 2 * md->n; c++) {
    const double* y = x + 3 * c;
    if (!(y[0] > hypot(y[1], y[2]))) return 0;
  }
  for (int c = 0; c < md->n; c++)
    if (x[ANM_S(md) + c] < 0.0) return 0;
  return 1;
}

/* F + R0 - dR/dmu: the derivative of G with respect to mu is -FR */
static void anm_pc_fill_FR(const anm_model* md, double mu, double* FR) {
  NV_copy(md->size, md->R0, FR);
  for (int c = 0; c < md->n; c++) {
    FR[ANM_R(md) + 3 * c] += 2.0;
    FR[ANM_S(md) + c] += 2.0 * md->smooth_c * mu;
  }
}

/* unit tangent (tx, tmu) of the path from y2 = J^-1 (F + R0), oriented by sign */
static void anm_pc_tangent(int size, const double* y2, double sign, double* tx, double* tmu) {
  const double nrm = sqrt(NV_dot(size, y2, y2) + 1.0);
  for (int k = 0; k < size; k++) tx[k] = sign * y2[k] / nrm;
  *tmu = sign / nrm;
}

/* Predictor-corrector from (x, *mu_io). On return: x, *mu_io the last accepted point, *fail
 * the stop flag (0 if *success), *it_out the number of steps, the checkpoints ck. */
static void anm_pc_loop(GlobalFrictionContactProblem* problem, anm_model* md, double* x,
                        double* mu_io, double tol, int max_iter, double switch_error,
                        double mu_end, double tol_refinement, SolverOptions* error_options,
                        double norm_q, double norm_b, double* r_work, double* u_work,
                        double* x_best, double* best_error, double* error_out, int* success,
                        int* fail, int* it_out, double* buf, anm_checkpoints* ck) {
  const int size = md->size, n = md->n;
  double* FR = buf;       /* F + R0 (+ smoothing) */
  double* tx = FR + size; /* tangent, x part */
  double* y2 = tx + size; /* J^-1 FR */
  double* xp = y2 + size; /* predicted point */
  double* xc = xp + size; /* corrector iterate */
  double* res = xc + size;
  double* dx = res + size;
  const double mu0 = *mu_io;
  double mu = mu0, mu_min = mu0, tmu = 0.0;
  anm_pc_stats st = {0};
  *fail = 0;
  *it_out = 0;
  anm_pc_fill_FR(md, mu, FR);
  {
    NumericsMatrix* J = anm_jacobian(md, x, 1);
    st.factorizations++;
    NV_copy(size, FR, y2);
    if (anm_solve(md, J, y2)) {
      *fail = ANM_PC_SOLVE;
      return;
    }
    st.solves++;
    anm_pc_tangent(size, y2, -1.0, tx, &tmu); /* mu decreasing */
  }
  double h = 0.2 * mu / fabs(tmu);
  int it = 0;
  double error = INFINITY;
  while (it < max_iter) {
    int accepted = 0, k_used = 0;
    double mu_new = mu;
    for (int attempt = 0; attempt < ANM_PC_ATTEMPTS && !accepted; attempt++) {
      if (attempt > 0 && attempt % 3 == 0) {
        /* recovery, as the roll-back of the ANM: IPM at fixed mu, homotopy term through the
           refined point, new tangent */
        anm_refinement(md, x, mu, tol_refinement, res, dx);
        anm_build_point(md, x);
        anm_residual(md, x, mu, res);
        NV_axpy(size, 1.0 / mu, res, md->R0);
        anm_pc_fill_FR(md, mu, FR);
        NumericsMatrix* J0 = anm_jacobian(md, x, 1);
        st.factorizations++;
        NV_copy(size, FR, y2);
        if (anm_solve(md, J0, y2)) break;
        st.solves++;
        anm_pc_tangent(size, y2, (NV_dot(size, y2, tx) + tmu) >= 0.0 ? 1.0 : -1.0, tx, &tmu);
        st.restarts++;
        numerics_printf_verbose(
            2, "---- GFC3D - IPM_ANM - predictor-corrector recovery, mu %.3e", mu);
      }
      /* predictor, limited by the cones and by a factor ANM_PC_THETA on mu */
      double hh = h;
      if (tmu < 0.0)
        hh = fmin(hh, (1.0 - ANM_PC_THETA) * mu / (-tmu));
      else if (tmu > 0.0)
        hh = fmin(hh, (1.0 / ANM_PC_THETA - 1.0) * mu / tmu);
      for (int k = 0; k < size; k++) dx[k] = hh * tx[k];
      double ab = anm_step_length(n, x, dx, 0.9);
      if (ab < 0) ab = 0.5;
      hh *= ab;
      for (int k = 0; k < size; k++) xp[k] = x[k] + hh * tx[k];
      const double mup = mu + hh * tmu;
      /* corrector: chord Newton on [G(x, mu) = 0; <t, (x, mu) - (xp, mup)> = 0] */
      NumericsMatrix* J = anm_jacobian(md, xp, 1);
      st.factorizations++;
      anm_pc_fill_FR(md, mup, FR);
      NV_copy(size, FR, y2);
      int bad = anm_solve(md, J, y2);
      st.solves++;
      NV_copy(size, xp, xc);
      double muc = mup;
      int conv = 0;
      for (int k = 0; k < ANM_PC_KMAX && !bad; k++) {
        double g = anm_pc_residual(md, xc, muc, res);
        if (g <= ANM_PC_ETA * muc && k > 0) {
          conv = 1;
          k_used = k;
          break;
        }
        NV_scal(size, -1.0, res);
        if (anm_solve(md, J, res)) {
          bad = 1;
          break;
        }
        st.solves++;
        double c1 = 0.0;
        for (int l = 0; l < size; l++) c1 += tx[l] * (xc[l] - xp[l]);
        c1 += tmu * (muc - mup);
        const double dmu = -(c1 + NV_dot(size, tx, res)) / (NV_dot(size, tx, y2) + tmu);
        for (int l = 0; l < size; l++) dx[l] = res[l] + dmu * y2[l];
        double a = anm_step_length(n, xc, dx, 0.95);
        if (a < 0.0) a = 0.0;
        if (a < 1e-8) { /* the corrector cannot move inside the cones */
          bad = 2;
          break;
        }
        NV_axpy(size, a, dx, xc);
        muc += a * dmu;
        if (!(muc > 0.0)) {
          bad = 3;
          break;
        }
        if (k == ANM_PC_KMAX - 1) {
          g = anm_pc_residual(md, xc, muc, res);
          if (g <= ANM_PC_ETA * muc) {
            conv = 1;
            k_used = ANM_PC_KMAX;
          }
        }
      }
      if (conv && !bad && anm_pc_inside(md, xc)) {
        accepted = 1;
        /* new tangent from y2 = J(xp)^-1 FR, oriented by continuity */
        const double old_tmu = tmu;
        anm_pc_tangent(size, y2, (NV_dot(size, y2, tx) + tmu) >= 0.0 ? 1.0 : -1.0, tx, &tmu);
        if ((old_tmu < 0.0) != (tmu < 0.0)) st.folds++;
        NV_copy(size, xc, x);
        mu_new = muc;
        h = hh * (attempt > 0   ? 1.0
                  : k_used <= 1 ? ANM_PC_GROW
                  : k_used == 2 ? 1.2
                  : k_used == 3 ? 1.0
                                : 0.7);
        if (h < 1e-30) h = 1e-30;
      } else {
        st.rejected++;
        h = 0.5 * hh;
        if (h < 1e-300) break;
      }
    }
    if (!accepted) {
      *fail = ANM_PC_STEP_REJECTED;
      break;
    }
    mu = mu_new;
    st.steps++;
    if (ck->count == 0 || mu <= ck->mu[ck->count - 1] / ANM_PC_CK_RATIO) {
      if (ck->count == ANM_PC_CK_MAX) { /* the oldest one is dropped */
        memmove(ck->x, ck->x + size, sizeof(double) * (size_t)((ANM_PC_CK_MAX - 1) * size));
        memmove(ck->mu, ck->mu + 1, sizeof(double) * (ANM_PC_CK_MAX - 1));
        ck->count--;
      }
      NV_copy(size, x, ck->x + ck->count * size);
      ck->mu[ck->count++] = mu;
    }
    it++;
    error =
        anm_original_error(problem, md, x, tol, error_options, norm_q, norm_b, r_work, u_work);
    if (error < *best_error) {
      *best_error = error;
      NV_copy(size, x, x_best);
    }
    numerics_printf_verbose(2,
                            "---- GFC3D - IPM_ANM - predictor-corrector step %d, mu %.3e, h "
                            "%.2e, corrector %d, error %.2e",
                            it, mu, h, k_used, error);
    if (error <= tol) {
      *success = 1;
      break;
    }
    if (error <= switch_error) {
      *fail = ANM_PC_SWITCH;
      break;
    }
    if (mu < 1e-30) {
      *fail = ANM_PC_MU_ZERO;
      break;
    }
    if (mu < mu_min) mu_min = mu;
    if (mu > 1e3 * mu_min) {
      *fail = ANM_PC_MU_UP;
      break;
    }
    if (mu < mu_end * mu0) {
      *fail = ANM_PC_MU_END;
      break;
    }
    if (st.restarts > ANM_PC_MAX_RESTARTS || st.steps > ANM_PC_MAX_STEPS) {
      *fail = ANM_PC_STAGNATION;
      break;
    }
  }
  numerics_printf_verbose(1,
                          "---- GFC3D - IPM_ANM - predictor-corrector: %d steps, %d rejected, "
                          "%d recoveries, %d factorizations, %d solves, %d folds, error %.2e, "
                          "mu %.2e, flag %d",
                          st.steps, st.rejected, st.restarts, st.factorizations, st.solves,
                          st.folds, error, mu, *fail);
  *mu_io = mu;
  *error_out = error;
  *it_out = it;
}

void gfc3d_IPM_ANM(GlobalFrictionContactProblem* restrict problem, double* restrict reaction,
                   double* restrict velocity, double* restrict globalVelocity,
                   int* restrict info, SolverOptions* restrict options) {
  if (gfc3d_ipm_refuse_frictionless(problem->mu, problem->numberOfContacts, "gfc3d_IPM_ANM",
                                    info, options))
    return;
  const int m = problem->M->size0;
  const int nd = problem->H->size1;
  const int n = problem->numberOfContacts;
  const double tol = options->dparam[SICONOS_DPARAM_TOL];
  const int max_iter = options->iparam[SICONOS_IPARAM_MAX_ITER];
  int degree = options->iparam[SICONOS_FRICTION_3D_IPM_ANM_IPARAM_DEGREE];
  const double tol_anm = options->dparam[SICONOS_FRICTION_3D_IPM_ANM_DPARAM_TOL_SERIES];
  double scaling = options->dparam[SICONOS_FRICTION_3D_IPM_ANM_DPARAM_ARC_LENGTH];
  const double start = options->dparam[SICONOS_FRICTION_3D_IPM_ANM_DPARAM_STARTING_POINT];
  const double tol_refinement =
      options->dparam[SICONOS_FRICTION_3D_IPM_ANM_DPARAM_TOL_REFINEMENT];
  if (degree < 2) degree = 2;
  /* Pade step (needs the terms up to degree >= 4); 0: polynomial step */
  const double pade_tol =
      (degree >= 4) ? options->dparam[SICONOS_FRICTION_3D_IPM_ANM_DPARAM_PADE_TOL] : 0.0;
  const int hybrid = options->iparam[SICONOS_FRICTION_3D_IPM_ANM_IPARAM_PATH_FOLLOWING] ==
                     SICONOS_FRICTION_3D_IPM_ANM_PATH_FOLLOWING_HYBRID;

  if (problem->dimension != 3 || nd != 3 * n) {
    numerics_printf_verbose(0, "gfc3d_ipm_anm: only 3D problems");
    *info = 1;
    return;
  }

  anm_model md = {0};
  md.m = m;
  md.nd = nd;
  md.n = n;
  md.size = 2 * nd + n + m;
  md.M = (problem->M->storageType == NM_SPARSE) ? problem->M
                                                : NM_copy_to_sparse(problem->M, DBL_EPSILON);
  md.H = (problem->H->storageType == NM_SPARSE) ? problem->H
                                                : NM_copy_to_sparse(problem->H, DBL_EPSILON);
  if (NSM_default_linear_solver() == NSM_MUMPS) {
    /* H^T (nd x m) for the mesh-like test, as the B of GFC3D_IPM_SNM */
    NumericsMatrix* Ht = NM_transpose(md.H);
    md.lu_solver = gfc3d_ipm_mesh_like(md.M, Ht) ? NSM_MUMPS : NSM_CSPARSE;
    md.lu_solver_set = 1;
    NM_free(Ht);
  }
  md.M_lu = NM_copy(md.M);
  anm_set_solver(&md, md.M_lu);
  md.p = NV_alloc(nd);
  md.w = NV_alloc(nd);
  md.q = problem->q;
  md.R0 = NV_calloc(md.size);
  md.work_nd = NV_alloc(nd);
  md.work_m = NV_alloc(m);
  md.solve_refinement = options->iparam[SICONOS_FRICTION_3D_IPM_ANM_IPARAM_SOLVE_REFINEMENT];
  md.schur = (options->iparam[SICONOS_FRICTION_3D_IPM_ANM_IPARAM_NEWTON_SYSTEM] ==
              SICONOS_FRICTION_3D_IPM_ANM_NEWTON_SYSTEM_SCHUR_V);
  md.smooth_c =
      hybrid ? options->dparam[SICONOS_FRICTION_3D_IPM_ANM_DPARAM_PC_SMOOTHING] : 0.0;
  for (int c = 0; c < n; c++) {
    md.p[3 * c] = 1.0;
    md.p[3 * c + 1] = problem->mu[c];
    md.p[3 * c + 2] = problem->mu[c];
  }
  for (int k = 0; k < nd; k++) md.w[k] = md.p[k] * problem->b[k];

  const int size = md.size;
  double* x = NV_calloc(size);
  double* x_prev = NV_alloc(size);
  double* x_best = NV_alloc(size);
  double* rhs = NV_alloc(size);
  double* work = NV_alloc(size);
  double* X = NV_alloc((degree + 1) * size);
  double* MU = NV_alloc((degree + 1));
  anm_pade pade = {0};
  if (pade_tol > 0.0) anm_pade_init(&pade, degree, md.size);
  anm_history hist = {0};
  for (int k = 0; k < ANM_HISTORY; k++) hist.x[k] = NV_alloc(size);

  SolverOptions* error_options = gfc3d_ipm_error_options_new(options);
  const double norm_q = NV_nrm2(m, problem->q);
  const double norm_b = NV_nrm2(nd, problem->b);
  double* r_work = NV_alloc(2 * nd);
  double* u_work = r_work + nd;

  /* starting point: u = start (1, 0.1, -0.1), r = start (1, -0.1, 0.1) in each cone, on the
     central path of the homotopy through R0 = R(x0) / mu0 - F */
  for (int c = 0; c < n; c++) {
    x[ANM_U(&md) + 3 * c] = start;
    x[ANM_U(&md) + 3 * c + 1] = 0.1 * start;
    x[ANM_U(&md) + 3 * c + 2] = -0.1 * start;
    x[ANM_R(&md) + 3 * c] = start;
    x[ANM_R(&md) + 3 * c + 1] = -0.1 * start;
    x[ANM_R(&md) + 3 * c + 2] = 0.1 * start;
  }
  double mu = NV_dot(nd, x + ANM_U(&md), x + ANM_R(&md)) / (double)nd;
  md.smooth_mu = mu;
  const double mu_max = mu;
  double mu_min = mu;
  int status = anm_build_point(&md, x);
  anm_residual(&md, x, mu, rhs);
  NV_axpy(size, 1.0 / mu, rhs, md.R0);

  double direction = -1.0;
  int it = 0, since_roll_back = 0, last_monotony_change = -10, roll_backs = 0;
  int fail = status ? 8 : 0, success = 0;
  int stuck = 0;
  double mu_starts[ANM_STUCK_WINDOW];
  int n_starts = 0;
  double error = INFINITY, best_error = INFINITY;
  NV_copy(size, x, x_best);
  anm_history_push(&hist, size, x, mu, direction, scaling);

  numerics_printf_verbose(1,
                          "---- GFC3D - IPM_ANM - degree %d, tol_anm %.1e, Pade tol %.1e, mu0 "
                          "%.3e",
                          degree, tol_anm, pade_tol, mu);

  /* hybrid path following: predictor-corrector first, then the ANM series from its end point
     or from a checkpoint (from older ones, at last from the starting point, when the series
     fail) */
  anm_checkpoints ck = {0};
  int attempt_ck = -2, pc_steps = 0, pc_fail = 0;
  double* x_init = NULL;
  const double mu_init = mu;
  if (hybrid && !fail) {
    double* pc_buf = NV_alloc(7 * size);
    ck.x = NV_alloc(ANM_PC_CK_MAX * size);
    x_init = NV_alloc(size);
    NV_copy(size, x, x_init);
    anm_pc_loop(problem, &md, x, &mu, tol, max_iter,
                options->dparam[SICONOS_FRICTION_3D_IPM_ANM_DPARAM_PC_SWITCH_ERROR],
                options->dparam[SICONOS_FRICTION_3D_IPM_ANM_DPARAM_PC_MU_END], tol_refinement,
                error_options, norm_q, norm_b, r_work, u_work, x_best, &best_error, &error,
                &success, &fail, &it, pc_buf, &ck);
    free(pc_buf);
    pc_steps = it;
    pc_fail = fail;
    md.smooth_c = 0.0; /* the ANM series follow the path without smoothing */
    if (!success) {
      if (pc_fail == ANM_PC_MU_END || pc_fail == ANM_PC_SWITCH)
        attempt_ck = ck.count; /* from the end point of the predictor-corrector */
      else {                   /* newest checkpoint with mu >= 10 mu */
        attempt_ck = ck.count - 1;
        while (attempt_ck >= 0 && ck.mu[attempt_ck] < 10.0 * mu) attempt_ck--;
      }
    }
  }

  numerics_printf_verbose(
      1, "| step |  a_max   |    mu    | |x_1|    | |x_N|    | dir |  error_K |  error   |");

  for (int handover = 0; !success; handover++) {
    if (x_init) { /* hybrid */
      if (it >= max_iter) break;
      /* hand-over from the end of the predictor-corrector (attempt_ck = ck.count), from a
         checkpoint (0 <= attempt_ck < ck.count; the older ones refined as the roll-back
         history) or from the starting point (-1); back to the central path at mu (no
         smoothing), homotopy term through this point */
      hist.count = 0;
      if (attempt_ck < ck.count) {
        for (int j = 0; j < attempt_ck; j++) {
          NV_copy(size, ck.x + j * size, work);
          anm_refinement(&md, work, ck.mu[j], tol_refinement, rhs, x_prev);
          anm_build_point(&md, work);
          anm_history_push(&hist, size, work, ck.mu[j], -1.0, scaling);
        }
        if (attempt_ck >= 0) {
          NV_copy(size, ck.x + attempt_ck * size, x);
          mu = ck.mu[attempt_ck];
        } else {
          NV_copy(size, x_init, x);
          mu = mu_init;
        }
      }
      const int flag = anm_refinement(&md, x, mu, tol_refinement, rhs, work);
      anm_build_point(&md, x);
      anm_residual(&md, x, mu, rhs);
      NV_axpy(size, 1.0 / mu, rhs, md.R0);
      fail = 0;
      direction = -1.0;
      mu_min = mu;
      last_monotony_change = it - 10;
      since_roll_back = 0;
      stuck = 0;
      n_starts = 0;
      anm_history_push(&hist, size, x, mu, direction, scaling);
      numerics_printf_verbose(
          1,
          "---- GFC3D - IPM_ANM - hand-over %d: predictor-corrector flag %d "
          "after %d steps, %d checkpoints, ANM from %s %d (mu %.3e), best "
          "error %.2e, refinement flag %d",
          handover, pc_fail, pc_steps, ck.count,
          attempt_ck == ck.count ? "end point" : "checkpoint", attempt_ck, mu, best_error,
          flag);
    }
    while (!fail && it < max_iter) {
      const double scaling_step = scaling;
      /* progress test, first part: the step starts from a point already started from */
      int no_progress = 0;
      for (int k = 0; k < n_starts && k < ANM_STUCK_WINDOW; k++)
        if (mu_starts[k] == mu) no_progress = 1;
      mu_starts[n_starts++ % ANM_STUCK_WINDOW] = mu;
      const double mu_start = mu;
      double a_max = 0.0;
      NV_copy(size, x, x_prev);
      if (anm_series(&md, x, mu, degree, tol_anm, &scaling, X, MU, &a_max, rhs)) {
        fail = 8;
        break;
      }
      const double a = direction * a_max;
      anm_eval(size, degree, X, a, x);
      mu = anm_poly(degree, MU, a);
      double mu_der_end = anm_poly_der(degree, MU, a);
      double t_step = 1.0; /* step length in units of a_max */
      double t_pade = 1.0;
      if (pade_tol > 0.0 && anm_pade_build(&pade, X, MU, a, pade_tol, &t_pade)) {
        /* safeguard: the Pade point must be inside the cones, with mu > 0 and s >= 0, and its
           homotopy residual at most 10 times that of the polynomial point; otherwise t is
           brought back towards 1 */
        anm_residual(&md, x, mu, rhs);
        const double res_tol =
            10.0 * anm_norm_inf(size, rhs) + 1e-13 * (1.0 + anm_norm_inf(size, x));
        double mu_pade = 0.0, mu_der_pade = 0.0, t = t_pade;
        int ok = 0;
        for (int k = 0; k < ANM_PADE_SHORTEN && !ok; k++) {
          if (k) t = 1.0 + 0.5 * (t - 1.0);
          if (t < 1.05) break;
          anm_pade_eval(&pade, t, work, &mu_pade, &mu_der_pade);
          double s_min = INFINITY;
          for (int c = 0; c < n; c++) s_min = fmin(s_min, work[ANM_S(&md) + c]);
          if (!(mu_pade > 0.0 && s_min >= 0.0 &&
                fmax(anm_cone_violation(n, work + ANM_R(&md)),
                     anm_cone_violation(n, work + ANM_U(&md))) <= 0.0))
            continue;
          anm_residual(&md, work, mu_pade, rhs);
          ok = anm_norm_inf(size, rhs) <= res_tol;
        }
        if (ok) {
          NV_copy(size, work, x);
          mu = mu_pade;
          mu_der_end = mu_der_pade;
          t_step = t;
          pade.accepted++;
          pade.t_sum += t;
          if (t < t_pade) pade.shortened++;
        }
      }
      anm_history_push(&hist, size, x, mu, direction, scaling_step);
      /* progress test, second part: the step moves x and mu by round-off only */
      {
        double dx = 0.0, nx = 0.0;
        for (int k = 0; k < size; k++) {
          dx = fmax(dx, fabs(x[k] - x_prev[k]));
          nx = fmax(nx, fabs(x_prev[k]));
        }
        if (dx <= ANM_STUCK_REL * nx && fabs(mu - mu_start) <= ANM_STUCK_REL * fabs(mu_start))
          no_progress = 1;
      }
      if (no_progress) {
        if (++stuck >= ANM_STUCK_STEPS) {
          fail = 9;
          break;
        }
      } else
        stuck = 0;

      const double global_error = anm_global_error(&md, x, work);
      error = anm_original_error(problem, &md, x, tol, error_options, norm_q, norm_b, r_work,
                                 u_work);
      if (error < best_error) {
        best_error = error;
        NV_copy(size, x, x_best);
      }
      double var_rel_r = 0.0;
      {
        const double nr = anm_norm_inf(nd, x + ANM_R(&md));
        for (int k = 0; k < nd; k++)
          var_rel_r = fmax(var_rel_r, fabs(x[ANM_R(&md) + k] - x_prev[ANM_R(&md) + k]));
        var_rel_r = (nr > 0) ? var_rel_r / nr : 0.0;
      }
      numerics_printf_verbose(1, "| %4d | %.2e | %.2e | %.2e | %.2e | %+2.0f | %.2e | %.2e |",
                              it, a_max * t_step, mu, NV_nrm2(size, X + size),
                              NV_nrm2(size, X + degree * size), direction, global_error,
                              error);
      if (mu > 0.0 && mu < mu_min) mu_min = mu;

      /* change of monotony of mu(a): roll back, then turn if the next step sees it again */
      int roll_back = 0;
      {
        const double mu_der = mu_der_end;
        const double mu_der_0 = MU[1];
        if (!(fabs(mu_der_0) < ANM_FLATNESS && fabs(mu_der) < ANM_FLATNESS)) {
          if ((mu_der < -ANM_FLATNESS && mu_der_0 > 0) ||
              (mu_der > 0 && mu_der_0 < -ANM_FLATNESS)) {
            const int previous = last_monotony_change;
            last_monotony_change = it;
            if (it == previous + 1) {
              direction = -direction;
              numerics_printf_verbose(2,
                                      "gfc3d_ipm_anm: change of monotony of mu(a) confirmed");
            } else
              roll_back = 1;
          }
        }
      }

      if (error <= tol) {
        success = 1;
        break;
      }
      if (a_max < 1e-10) {
        fail = 1;
        break;
      }
      if (mu > 1e3 * mu_min) {
        fail = 2;
        break;
      }
      if (mu > mu_max) {
        fail = 3;
        break;
      }
      if (var_rel_r < 1e-20) {
        fail = 7;
        break;
      }

      if ((since_roll_back >= ANM_ROLL_BACK_PERIOD_FAR &&
           global_error > ANM_ROLL_BACK_ERROR_NEAR) ||
          (since_roll_back >= ANM_ROLL_BACK_PERIOD_NEAR &&
           global_error < ANM_ROLL_BACK_ERROR_NEAR)) {
        roll_back = 1;
        since_roll_back = 0;
      }

      if (mu < 0.0 || fmin(anm_cone_violation(n, x + ANM_R(&md)),
                           anm_cone_violation(n, x + ANM_U(&md))) > 0.0) {
        /* mu = 0 is crossed in the step: end at the root of mu(a) if it solves the problem */
        double a_root = 0.0;
        if (anm_find_root(degree, MU, direction, a_max, &a_root)) {
          anm_eval(size, degree, X, a_root, x);
          mu = anm_poly(degree, MU, a_root);
          error = anm_original_error(problem, &md, x, tol, error_options, norm_q, norm_b,
                                     r_work, u_work);
          if (error < best_error) {
            best_error = error;
            NV_copy(size, x, x_best);
          }
          if (error <= tol) {
            success = 1;
            break;
          }
        }
        roll_back = 1;
      }
      {
        double s_min = INFINITY;
        for (int c = 0; c < n; c++) s_min = fmin(s_min, x[ANM_S(&md) + c]);
        if (s_min < 0.0) roll_back = 1;
      }

      if (roll_back) {
        /* back to the end of the previous step, IPM at fixed mu to come back to the central
           path, new homotopy term so that this point is on the path */
        int ok = 0;
        since_roll_back = 0;
        roll_backs++;
        for (int k = 0; k < ANM_ROLL_BACK_MAX && !ok; k++) {
          if (hist.count > 1) hist.count--;
          const int top = anm_history_top(&hist);
          NV_copy(size, hist.x[top], x);
          mu = hist.mu[top];
          direction = hist.direction[top];
          scaling = hist.scaling[top];
          const int flag = anm_refinement(&md, x, mu, tol_refinement, rhs, work);
          anm_build_point(&md, x);
          anm_residual(&md, x, mu, rhs);
          NV_axpy(size, 1.0 / mu, rhs, md.R0);
          double s_min = INFINITY;
          for (int c = 0; c < n; c++) s_min = fmin(s_min, x[ANM_S(&md) + c]);
          const int inside = fmin(anm_cone_violation(n, x + ANM_R(&md)),
                                  anm_cone_violation(n, x + ANM_U(&md))) < 0.0;
          ok = s_min >= 0.0 && inside && mu > 0.0 && flag != 1 && flag != 10 && flag != 11;
          numerics_printf_verbose(
              2, "gfc3d_ipm_anm: roll-back %d, mu %.2e, refinement flag %d", k, mu, flag);
        }
        if (!ok) {
          fail = 4;
          break;
        }
      }
      since_roll_back++;
      it++;
    }
    /* hybrid: the series failed after the hand-over, again from an older checkpoint, at last
       from the starting point */
    if (!x_init || success || attempt_ck < 0 || it >= max_iter) break;
    numerics_printf_verbose(1, "---- GFC3D - IPM_ANM - ANM failed (flag %d) from %d, retry",
                            fail, attempt_ck);
    attempt_ck = (attempt_ck > ck.count - 1) ? ck.count - 1 : attempt_ck - 1;
    while (attempt_ck >= 0 && ck.mu[attempt_ck] < 3.0 * mu) attempt_ck--;
  }
  free(ck.x);
  free(x_init);
  options->iparam[SICONOS_FRICTION_3D_IPM_ANM_IPARAM_PC_STEPS] = pc_steps;
  if (!success && !fail) fail = 5;

  if (!success) {
    NV_copy(size, x_best, x);
    error = best_error;
  }
  numerics_printf_verbose(1,
                          "---- GFC3D - IPM_ANM - %s after %d steps (%d roll-backs), error "
                          "%.2e, mu %.2e, flag %d",
                          success ? "converged" : "not converged", it, roll_backs, error, mu,
                          fail);
  if (pade_tol > 0.0)
    numerics_printf_verbose(1,
                            "---- GFC3D - IPM_ANM - Pade steps %d of %d (%d shortened), mean "
                            "length %.2f times the polynomial step",
                            pade.accepted, pade.tried, pade.shortened,
                            pade.accepted ? pade.t_sum / pade.accepted : 0.0);

  /* original variables: reaction P r, velocity H^T v + b */
  for (int k = 0; k < nd; k++) reaction[k] = md.p[k] * x[ANM_R(&md) + k];
  NV_copy(m, x + ANM_V(&md), globalVelocity);
  NV_copy(nd, problem->b, velocity);
  NM_tgemv(1.0, problem->H, globalVelocity, 1.0, velocity);
  options->dparam[SICONOS_DPARAM_RESIDU] = error;
  options->iparam[SICONOS_IPARAM_ITER_DONE] = it;
  *info = (isfinite(error) && error <= tol) ? 0 : 1;

  gfc3d_ipm_error_options_free(error_options, options);
  free(r_work);
  for (int k = 0; k < ANM_HISTORY; k++) free(hist.x[k]);
  free(X);
  free(MU);
  if (pade_tol > 0.0) anm_pade_free(&pade);
  free(work);
  free(rhs);
  free(x_best);
  free(x_prev);
  free(x);
  free(md.work_m);
  free(md.work_nd);
  free(md.R0);
  free(md.w);
  free(md.p);
  NM_free(md.M_lu);
  if (md.J) NM_free(md.J);
  anm_schur_free(&md);
  free(md.J_map);
  if (md.M != problem->M) NM_free(md.M);
  if (md.H != problem->H) NM_free(md.H);

  gfc3d_ipm_polish(problem, reaction, velocity, globalVelocity, info, options);
}

void gfc3d_IPM_ANM_set_default(SolverOptions* options) {
  options->iparam[SICONOS_IPARAM_MAX_ITER] = 5000;
  options->dparam[SICONOS_DPARAM_TOL] = 1e-12;
  options->iparam[SICONOS_FRICTION_3D_IPM_ANM_IPARAM_DEGREE] = 25;
  options->dparam[SICONOS_FRICTION_3D_IPM_ANM_DPARAM_TOL_SERIES] = 1e-16;
  options->dparam[SICONOS_FRICTION_3D_IPM_ANM_DPARAM_ARC_LENGTH] = 1.0;
  options->dparam[SICONOS_FRICTION_3D_IPM_ANM_DPARAM_STARTING_POINT] = 10.0;
  options->dparam[SICONOS_FRICTION_3D_IPM_ANM_DPARAM_TOL_REFINEMENT] = 1e-16;
  options->dparam[SICONOS_FRICTION_3D_IPM_ANM_DPARAM_PADE_TOL] = 1e-6;
  options->iparam[SICONOS_FRICTION_3D_IPM_ANM_IPARAM_SOLVE_REFINEMENT] = 0;
  options->iparam[SICONOS_FRICTION_3D_IPM_ANM_IPARAM_NEWTON_SYSTEM] =
      SICONOS_FRICTION_3D_IPM_ANM_NEWTON_SYSTEM_FULL;
  options->iparam[SICONOS_FRICTION_3D_IPM_ANM_IPARAM_PATH_FOLLOWING] =
      SICONOS_FRICTION_3D_IPM_ANM_PATH_FOLLOWING_ANM;
  options->dparam[SICONOS_FRICTION_3D_IPM_ANM_DPARAM_PC_SWITCH_ERROR] = 1e-6;
  options->dparam[SICONOS_FRICTION_3D_IPM_ANM_DPARAM_PC_MU_END] = 3.06e-11;
  options->dparam[SICONOS_FRICTION_3D_IPM_ANM_DPARAM_PC_SMOOTHING] = 1.0;
  gfc3d_ipm_polish_set_default(options);
  if (options->internalSolvers[0])
    options->internalSolvers[0]->iparam[SICONOS_IPARAM_MAX_ITER] = ANM_POLISH_MAX_ITER;
}

static int gfc3d_ipm_anm_init_wrap(void* problem, SolverOptions* options) {
  (void)problem;
  (void)options;
  return NUMERICS_OK;
}

static int gfc3d_ipm_anm_solve_wrap(void* problem, double* reaction, double* velocity,
                                    double* globalVelocity, SolverOptions* options) {
  int info = NUMERICS_OK;
  gfc3d_IPM_ANM((GlobalFrictionContactProblem*)problem, reaction, velocity, globalVelocity,
                &info, options);
  return info;
}

static void gfc3d_ipm_anm_free_wrap(void* problem, SolverOptions* options) {
  (void)problem;
  (void)options;
}

REGISTER_SOLVER_3VAR(SICONOS_GLOBAL_FRICTION_3D_IPM_ANM, "GFC3D_IPM_ANM",
                     "Interior point method, continuation of the central path by the "
                     "asymptotic numerical method, for Global 3D Friction Contact",
                     gfc3d_ipm_anm_init_wrap, gfc3d_ipm_anm_solve_wrap,
                     gfc3d_ipm_anm_free_wrap, NULL, gfc3d_IPM_ANM_set_default, 5000, 1e-12,
                     0 /* is_local_solver */);
