// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/* Existence check of a global friction-contact problem by a primal-dual interior point
 * method on the homogenized margin problem (gfc3d_existence.h,
 * docs/devel/GLOBAL_FRICTION_CONTACT.md#existence).
 *
 * Friction-scaled data: G = P H^T (m x n, m = 3 nc), g = P b, e = (1, 0, 0) per contact.
 * Unknowns x = (v, tau, t), slack u in L, multipliers r in L (cone), kappa >= 0 (tau):
 *   min 1/2 v^T M v + 1/2 beta tau^2 - t   s.t.  u = G v + tau g - t e in L,  tau >= 0.
 * KKT:  M v - G^T r = 0,  beta tau - g^T r - kappa = 0,  e^T r - 1 = 0,
 *       u - G v - tau g + t e = 0,  u o r = 0 (Jordan product),  tau kappa = 0.
 * Nesterov-Todd scaling per cone (CVXOPT convention, W symmetric): W r = W^-1 u = lambda.
 * The linearized complementarity lambda o (W^-1 du + W dr) = rc gives
 *   dr = W^-1 z - W^-2 du,  z = Arw(lambda)^-1 rc,
 * and, with du = Gh dx - rp (Gh = [G, g, -e]), the reduced system on dx = (dv, dtau, dt):
 *   (diag(M, beta + kappa / tau, 0) + Gh^T W^-2 Gh) dx = -rd + Gh^T (W^-1 z + W^-2 rp)
 *                                                       + (0, rc_tau / tau, 0).
 * Its v block is N = M + B B^T, B = H P W^-1 (N: K is the friction cone) (the Schur complement
 * of GFC3D_IPM_FP), factorized by a sparse Cholesky; the (tau, t) border is eliminated with
 * two more solves. Mehrotra predictor-corrector, step to 0.99 of the boundary. */

#include "gfc3d_existence.h"

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "CSparseMatrix.h"
#include "NumericsMatrix.h"
#include "NumericsSparseMatrix.h"
#include "gfc3d_ipm_tools.h"  // getStepLength
#include "numerics_verbose.h"
#ifdef SICONOS_HAS_CHOLMOD
#include "NumericsMatrix_internal.h"  // NM_CHOLMOD_*
#endif

/* ---- sparse Cholesky: CHOLMOD when available, CSparse otherwise ---- */

typedef struct {
#ifdef SICONOS_HAS_CHOLMOD
  NM_CHOLMOD_WS* chol;
#endif
  css* S;
  csn* N;
  CS_INT n;
  double* work;
} ex_cholesky;

static void ex_cholesky_clear(ex_cholesky* c) {
#ifdef SICONOS_HAS_CHOLMOD
  NM_CHOLMOD_free(c->chol);
  c->chol = NULL;
#endif
  if (c->N) c->N = cs_nfree(c->N);
  if (c->S) c->S = cs_sfree(c->S);
  free(c->work);
  c->work = NULL;
}

/* factorize the symmetric positive definite K (both triangles stored); 0 on success */
static int ex_cholesky_factorize(ex_cholesky* c, const CSparseMatrix* K) {
  c->n = K->n;
#ifdef SICONOS_HAS_CHOLMOD
  if (!c->chol) c->chol = NM_CHOLMOD_new();
  if (c->chol) return NM_CHOLMOD_factorize(c->chol, K);
#endif
  if (c->N) c->N = cs_nfree(c->N);
  if (!c->S) c->S = cs_schol(1, K); /* AMD order, kept: the pattern of K does not change */
  if (!c->S) return 1;
  c->N = cs_chol(K, c->S);
  if (!c->work) c->work = (double*)malloc((size_t)K->n * sizeof(double));
  return !c->N || !c->work;
}

/* b := K^-1 b */
static int ex_cholesky_solve(ex_cholesky* c, double* b) {
#ifdef SICONOS_HAS_CHOLMOD
  if (c->chol) return NM_CHOLMOD_solve(c->chol, b);
#endif
  if (!c->N) return 1;
  cs_ipvec(c->S->pinv, b, c->work, c->n);
  cs_lsolve(c->N->L, c->work);
  cs_ltsolve(c->N->L, c->work);
  cs_pvec(c->S->pinv, c->work, b, c->n);
  return 0;
}

/* ---- 3D Lorentz cone helpers (x = (x0, x1, x2), x0 >= |(x1, x2)|) ---- */

/* x0^2 - |x1|^2 computed as (x0 - |x1|)(x0 + |x1|): accurate near the boundary */
static double ex_det(const double* x) {
  const double nt = hypot(x[1], x[2]);
  return (x[0] - nt) * (x[0] + nt);
}

/* x o y (Jordan product) */
static void ex_jprod(const double* x, const double* y, double* out) {
  const double o0 = x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
  out[1] = x[0] * y[1] + y[0] * x[1];
  out[2] = x[0] * y[2] + y[0] * x[2];
  out[0] = o0;
}

/* out = Arw(x)^-1 y: x0 o0 + x1.o1 = y0, o0 x1 + x0 o1 = y1 */
static void ex_arw_solve(const double* x, const double* y, double* out) {
  const double d = ex_det(x);
  const double o0 = (x[0] * y[0] - x[1] * y[1] - x[2] * y[2]) / d;
  out[1] = (y[1] - o0 * x[1]) / x[0];
  out[2] = (y[2] - o0 * x[2]) / x[0];
  out[0] = o0;
}

/* Nesterov-Todd scaling of the pair (u primal, r dual), both in int L: the symmetric W with
   W r = W^-1 u = lambda, W = eta (2 w w^T - J), W^-1 = (2 J w w^T J - J) / eta, J =
   diag(1, -1, -1), w as in L. Vandenberghe, The CVXOPT linear and quadratic cone program
   solvers (2010), section 4.3. Returns W^-1 (3x3, column major) and lambda; 1 if a determinant
   is not positive. */
static int ex_nt_scaling(const double* u, const double* r, double* Winv, double* W,
                         double* lambda) {
  const double du = ex_det(u), dr = ex_det(r);
  if (!(du > 0.0) || !(dr > 0.0)) return 1;
  const double su = sqrt(du), sr = sqrt(dr);
  double ub[3], rb[3], w[3];
  for (int i = 0; i < 3; i++) {
    ub[i] = u[i] / su;
    rb[i] = r[i] / sr;
  }
  const double gamma = sqrt(0.5 * (1.0 + ub[0] * rb[0] + ub[1] * rb[1] + ub[2] * rb[2]));
  /* wb = (ub + J rb) / (2 gamma) in the hyperboloid, w = (wb + e) / sqrt(2 (wb0 + 1)) */
  const double wb0 = (ub[0] + rb[0]) / (2.0 * gamma);
  const double sc = 1.0 / sqrt(2.0 * (wb0 + 1.0));
  w[0] = (wb0 + 1.0) * sc;
  w[1] = (ub[1] - rb[1]) / (2.0 * gamma) * sc;
  w[2] = (ub[2] - rb[2]) / (2.0 * gamma) * sc;
  const double eta = sqrt(su / sr);
  const double Jw[3] = {w[0], -w[1], -w[2]};
  const double J[3] = {1.0, -1.0, -1.0};
  for (int j = 0; j < 3; j++)
    for (int i = 0; i < 3; i++) {
      W[i + 3 * j] = eta * (2.0 * w[i] * w[j] - (i == j ? J[i] : 0.0));
      Winv[i + 3 * j] = (2.0 * Jw[i] * Jw[j] - (i == j ? J[i] : 0.0)) / eta;
    }
  for (int i = 0; i < 3; i++) lambda[i] = W[i] * r[0] + W[i + 3] * r[1] + W[i + 6] * r[2];
  return 0;
}

static void ex_mv3(const double* A, const double* x, double* y) {
  for (int i = 0; i < 3; i++) y[i] = A[i] * x[0] + A[i + 3] * x[1] + A[i + 6] * x[2];
}

/* ---- data ---- */

typedef struct {
  int n, nc, m, use_tau;
  CSparseMatrix* M;  /* symmetric part of M (csc) */
  CSparseMatrix* H;  /* n x m */
  CSparseMatrix* Ht; /* m x n */
  double* pd;        /* P diagonal, size m */
  double* g;         /* P b */
  double beta;
} ex_data;

/* y = G v = P H^T v */
static void ex_G(const ex_data* d, const double* v, double* y) {
  memset(y, 0, (size_t)d->m * sizeof(double));
  cs_gaxpy(d->Ht, v, y);
  for (int i = 0; i < d->m; i++) y[i] *= d->pd[i];
}

/* x = G^T y = H P y (work of size m) */
static void ex_Gt(const ex_data* d, const double* y, double* x, double* work) {
  for (int i = 0; i < d->m; i++) work[i] = d->pd[i] * y[i];
  memset(x, 0, (size_t)d->n * sizeof(double));
  cs_gaxpy(d->H, work, x);
}

static double ex_nrm_inf(int n, const double* x) {
  double s = 0.0;
  for (int i = 0; i < n; i++) s = fmax(s, fabs(x[i]));
  return s;
}

static double ex_dot(int n, const double* x, const double* y) {
  double s = 0.0;
  for (int i = 0; i < n; i++) s += x[i] * y[i];
  return s;
}

/* a sorted copy of A (columns sorted, as CHOLMOD needs for a stable analysis) */
static CSparseMatrix* ex_sorted(CSparseMatrix* A) {
  CSparseMatrix* At = cs_transpose(A, 1);
  CSparseMatrix* S = At ? cs_transpose(At, 1) : NULL;
  if (At) cs_spfree(At);
  return S;
}

/* K = M + B B^T with B = H Dw, Dw = blockdiag(P_c W_c^-1) (Winv: 9 per contact) */
static CSparseMatrix* ex_assemble_K(const ex_data* d, const double* Winv) {
  CSparseMatrix* Dw = cs_spalloc(d->m, d->m, 9 * d->nc, 1, 0);
  if (!Dw) return NULL;
  CS_INT nz = 0;
  for (int c = 0; c < d->nc; c++)
    for (int j = 0; j < 3; j++) {
      Dw->p[3 * c + j] = nz;
      for (int i = 0; i < 3; i++) {
        Dw->i[nz] = 3 * c + i;
        Dw->x[nz] = d->pd[3 * c + i] * Winv[9 * c + i + 3 * j];
        nz++;
      }
    }
  Dw->p[d->m] = nz;
  CSparseMatrix* B = cs_multiply(d->H, Dw);
  cs_spfree(Dw);
  CSparseMatrix* Bt = B ? cs_transpose(B, 1) : NULL;
  CSparseMatrix* BBt = Bt ? cs_multiply(B, Bt) : NULL;
  CSparseMatrix* K0 = BBt ? cs_add(d->M, BBt, 1.0, 1.0) : NULL;
  CSparseMatrix* K = K0 ? ex_sorted(K0) : NULL;
  if (B) cs_spfree(B);
  if (Bt) cs_spfree(Bt);
  if (BBt) cs_spfree(BBt);
  if (K0) cs_spfree(K0);
  return K;
}

/* ---- the interior point method ---- */

void gfc3d_existence_options_default(gfc3d_existence_options* options) {
  options->tol = 1e-8;
  options->max_iter = 100;
  options->eta_tol = 1e-8;
  options->bracket_tol = 1e-6;
  options->homogeneous = 0;
  options->verbose = 0;
}

void gfc3d_existence_result_free(gfc3d_existence_result* result) {
  if (!result) return;
  free(result->v);
  free(result->r);
  result->v = NULL;
  result->r = NULL;
}

static CSparseMatrix* ex_csc_copy(NumericsMatrix* A) {
  NumericsMatrix* S = A->storageType == NM_SPARSE ? A : NM_copy_to_sparse(A, DBL_EPSILON);
  CSparseMatrix* c = NM_csc(S);
  CSparseMatrix* copy = c ? cs_add(c, c, 1.0, 0.0) : NULL; /* a private compressed copy */
  if (S != A) NM_free(S);
  return copy;
}

/* largest singular value of M^-1/2 H P by power iteration on P H^T M^-1 H P */
static double ex_sigma(const ex_data* d, ex_cholesky* cM, double* x, double* y, double* z,
                       double* work) {
  for (int i = 0; i < d->m; i++) x[i] = 1.0 + 0.01 * (double)(i % 7);
  double lam = 0.0, lam_old = 0.0;
  for (int k = 0; k < 200; k++) {
    ex_Gt(d, x, y, work);
    if (ex_cholesky_solve(cM, y)) return NAN;
    ex_G(d, y, z);
    const double nz = sqrt(ex_dot(d->m, z, z));
    lam = nz / sqrt(ex_dot(d->m, x, x));
    if (!(nz > 0.0)) return 0.0;
    for (int i = 0; i < d->m; i++) x[i] = z[i] / nz;
    if (k > 5 && fabs(lam - lam_old) <= 1e-8 * lam) break;
    lam_old = lam;
  }
  return sqrt(lam);
}

int gfc3d_check_existence(GlobalFrictionContactProblem* problem,
                          const gfc3d_existence_options* options_in,
                          gfc3d_existence_result* res) {
  gfc3d_existence_options options;
  if (options_in)
    options = *options_in;
  else
    gfc3d_existence_options_default(&options);
  memset(res, 0, sizeof(*res));
  res->status = GFC3D_EXISTENCE_UNDECIDED;
  if (problem->dimension != 3) {
    numerics_warning("gfc3d_check_existence", "dimension 3 only");
    return 1;
  }

  ex_data d = {0};
  d.n = problem->M->size0;
  d.nc = problem->numberOfContacts;
  d.m = 3 * d.nc;
  const int n = d.n, m = d.m, nc = d.nc;
  res->v = (double*)calloc((size_t)n, sizeof(double));
  res->r = (double*)calloc((size_t)(m > 0 ? m : 1), sizeof(double));
  if (!res->v || !res->r) return 1;
  if (nc == 0) {
    res->status = GFC3D_EXISTENCE_STRICTLY_FEASIBLE;
    res->eta = res->eta_rel = res->eta_lower = res->eta_upper = INFINITY;
    return 0;
  }

  /* data: symmetric part of M, H, P, g = P b */
  CSparseMatrix* M0 = ex_csc_copy(problem->M);
  d.H = ex_csc_copy(problem->H);
  if (!M0 || !d.H) {
    if (M0) cs_spfree(M0);
    if (d.H) cs_spfree(d.H);
    return 1;
  }
  {
    CSparseMatrix* Mt = cs_transpose(M0, 1);
    CSparseMatrix* Ms = cs_add(M0, Mt, 0.5, 0.5);
    CSparseMatrix* Ma = cs_add(M0, Mt, 1.0, -1.0);
    double na = 0.0, nm = 0.0;
    for (CS_INT k = 0; k < Ma->p[Ma->n]; k++) na += Ma->x[k] * Ma->x[k];
    for (CS_INT k = 0; k < M0->p[M0->n]; k++) nm += M0->x[k] * M0->x[k];
    res->M_asymmetry = nm > 0.0 ? sqrt(na / nm) : 0.0;
    d.M = ex_sorted(Ms);
    cs_spfree(Mt);
    cs_spfree(Ms);
    cs_spfree(Ma);
    cs_spfree(M0);
  }
  d.Ht = cs_transpose(d.H, 1);
  d.pd = (double*)malloc((size_t)m * sizeof(double));
  d.g = (double*)calloc((size_t)m, sizeof(double));
  for (int c = 0; c < nc; c++) {
    d.pd[3 * c] = 1.0;
    d.pd[3 * c + 1] = d.pd[3 * c + 2] = problem->mu[c];
  }
  if (problem->b)
    for (int i = 0; i < m; i++) d.g[i] = d.pd[i] * problem->b[i];

  /* workspace */
  const size_t nm_ = (size_t)(n > m ? n : m);
  double* mem = (double*)calloc(30 * nm_ + 64 * (size_t)nc + 64, sizeof(double));
  double* v = mem;
  double* u = v + nm_;
  double* r = u + nm_;
  double* rp = r + nm_;
  double* rdv = rp + nm_;
  double* Gv = rdv + nm_;
  double* Gtr = Gv + nm_;
  double* work = Gtr + nm_;
  double* y1 = work + nm_;
  double* rhs_v = y1 + nm_;
  double* Ytau = rhs_v + nm_; /* K^-1 k_tau */
  double* Yt = Ytau + nm_;    /* K^-1 k_t */
  double* dv = Yt + nm_;
  double* du = dv + nm_;
  double* dr = du + nm_;
  double* dua = dr + nm_;
  double* dra = dua + nm_;
  double* zc = dra + nm_;
  double* rc = zc + nm_;
  double* lam = rc + nm_;
  double* tmp = lam + nm_;
  double* tmp2 = tmp + nm_;
  double* Winv = tmp2 + nm_;     /* 9 per contact, up to 2 nm_ */
  double* Wmat = Winv + 3 * nm_; /* 9 per contact */
  ex_cholesky cM = {0}, cK = {0};
  int ret = 1;
  CSparseMatrix* K = NULL;
  if (!mem || !d.M || !d.Ht) goto done;

  /* sigma (and the check that M is positive definite) */
  if (ex_cholesky_factorize(&cM, d.M)) {
    numerics_warning("gfc3d_check_existence", "M (symmetric part) is not positive definite");
    goto done;
  }
  res->sigma = ex_sigma(&d, &cM, tmp, tmp2, zc, work);
  if (!(res->sigma > 0.0)) {
    numerics_warning("gfc3d_check_existence", "H P = 0 or sigma not computable");
    goto done;
  }
  const double sigma = res->sigma;
  const double norm_g = sqrt(ex_dot(m, d.g, d.g));
  d.use_tau = !options.homogeneous && norm_g > 0.0;
  d.beta = d.use_tau ? norm_g * norm_g / (sigma * sigma) : 0.0;
  res->beta = d.beta;

  /* scales of the tests: velocities ~ sigma, forces ~ |H P|, r with sum r_N = 1 */
  double scale_f = 0.0;
  {
    for (int i = 0; i < m; i++) tmp[i] = (i % 3 == 0) ? 1.0 / nc : 0.0;
    ex_Gt(&d, tmp, tmp2, work);
    scale_f = fmax(ex_nrm_inf(n, tmp2), DBL_MIN);
  }

  /* starting point: v = 0, t = 0, tau = 1, u = u0 e, r = e / nc, kappa = 1 */
  double tau = d.use_tau ? 1.0 : 0.0, t = 0.0, kappa = d.use_tau ? 1.0 : 0.0;
  const double u0 = fmax(sigma, d.use_tau ? 2.0 * ex_nrm_inf(m, d.g) : 0.0);
  for (int i = 0; i < m; i++) {
    u[i] = (i % 3 == 0) ? u0 : 0.0;
    r[i] = (i % 3 == 0) ? 1.0 / nc : 0.0;
  }
  memset(v, 0, (size_t)n * sizeof(double));
  const int ncones = nc + (d.use_tau ? 1 : 0);

  int iter = 0;
  double eta_lo = 0.0, eta_up = INFINITY, tau_lo = 0.0, gap_old = INFINITY;
  int iter_gap = 0;
  double pres = INFINITY, dres = INFINITY, comp = INFINITY;
  for (iter = 0; iter < options.max_iter; iter++) {
    /* residuals */
    ex_G(&d, v, Gv);
    ex_Gt(&d, r, Gtr, work);
    for (int i = 0; i < m; i++) rp[i] = u[i] - Gv[i] - tau * d.g[i] + ((i % 3 == 0) ? t : 0.0);
    memset(rdv, 0, (size_t)n * sizeof(double));
    cs_gaxpy(d.M, v, rdv);
    for (int i = 0; i < n; i++) rdv[i] -= Gtr[i];
    const double gr = ex_dot(m, d.g, r);
    double er = 0.0;
    for (int c = 0; c < nc; c++) er += r[3 * c];
    const double rd_tau = d.use_tau ? d.beta * tau - gr - kappa : 0.0;
    const double rd_t = er - 1.0;
    const double mu = (ex_dot(m, u, r) + tau * kappa) / ncones;
    pres = ex_nrm_inf(m, rp) / sigma;
    dres = fmax(ex_nrm_inf(n, rdv) / fmax(scale_f, ex_nrm_inf(n, Gtr)), fabs(rd_t));
    if (d.use_tau) dres = fmax(dres, fabs(rd_tau) / fmax(1.0, d.beta * tau + fabs(gr)));
    comp = nc * mu / sigma;

    /* rigorous bounds on eta, whatever the accuracy of the iterate:
     * - lower: v, tau give the margin min_c (u_N - |u_T|), u = G v + tau g, per unit energy;
     * - upper: for r in L with e^T r = 1, r^T (G v + tau g - t e) >= 0 gives
     *   t <= r^T G v + tau g^T r <= sqrt(|G^T r|^2_{M^-1} + max(g^T r, 0)^2 / beta) at unit
     *   energy (Cauchy-Schwarz on (v, sqrt(beta) tau)). */
    {
      double tm = INFINITY;
      for (int c = 0; c < nc; c++) {
        const double* uc = &Gv[3 * c];
        const double un = uc[0] + tau * d.g[3 * c];
        const double ut = hypot(uc[1] + tau * d.g[3 * c + 1], uc[2] + tau * d.g[3 * c + 2]);
        tm = fmin(tm, un - ut);
      }
      const double energy = ex_dot(n, v, rdv) + ex_dot(n, v, Gtr) + d.beta * tau * tau;
      const double lo = (tm > 0.0 && energy > 0.0) ? tm / sqrt(energy) : 0.0;
      if (lo > eta_lo) {
        eta_lo = lo;
        tau_lo = tau;
        memcpy(res->v, v, (size_t)n * sizeof(double));
        const double s = 1.0 / sqrt(energy);
        for (int i = 0; i < n; i++) res->v[i] *= s;
        tau_lo *= s;
      }
      int in_cone = er > 0.0;
      for (int c = 0; c < nc && in_cone; c++)
        in_cone = r[3 * c] >= hypot(r[3 * c + 1], r[3 * c + 2]);
      if (in_cone) {
        memcpy(tmp, Gtr, (size_t)n * sizeof(double));
        ex_cholesky_solve(&cM, tmp);
        double q2 = fmax(ex_dot(n, Gtr, tmp), 0.0);
        if (d.use_tau && gr > 0.0) q2 += gr * gr / d.beta;
        const double up = sqrt(q2) / er;
        if (up < eta_up) {
          eta_up = up;
          for (int i = 0; i < m; i++) res->r[i] = r[i] / er;
        }
      }
    }
    if (options.verbose >= 2)
      printf(
          "gfc3d_existence %3d  t %+.6e  tau %.2e  pres %.1e  dres %.1e  comp %.1e  "
          "eta/sigma in [%.6e, %.6e]\n",
          iter, t, tau, pres, dres, comp, eta_lo / sigma, eta_up / sigma);
    /* stop when the bracket decides with the requested accuracy */
    if (eta_up <= options.eta_tol * sigma) break; /* jammed */
    if (eta_lo > options.eta_tol * sigma && eta_up - eta_lo <= options.bracket_tol * eta_up)
      break;
    /* stagnation at round-off: the bracket has not shrunk by 10 % in 10 iterations */
    if (eta_up - eta_lo < 0.9 * gap_old) {
      gap_old = eta_up - eta_lo;
      iter_gap = iter;
    } else if (iter - iter_gap >= 10) {
      if (options.verbose >= 1) printf("gfc3d_existence: the bracket stagnates\n");
      break;
    }
    /* converged to round-off without deciding */
    if (pres <= options.tol && dres <= options.tol && comp <= DBL_EPSILON) break;

    /* NT scaling */
    int bad = 0;
    for (int c = 0; c < nc && !bad; c++)
      bad = ex_nt_scaling(&u[3 * c], &r[3 * c], &Winv[9 * c], &Wmat[9 * c], &lam[3 * c]);
    if (bad) {
      if (options.verbose >= 1) printf("gfc3d_existence: iterate left the cones\n");
      break;
    }

    /* K = M + B B^T, the border columns k_tau = G^T W^-2 g, k_t = -G^T W^-2 e */
    if (K) cs_spfree(K);
    K = ex_assemble_K(&d, Winv);
    int failed = !K || ex_cholesky_factorize(&cK, K);
    /* K is ill-conditioned near the boundary of the cones: on failure, shift its diagonal
     * (any direction is admissible: the bounds on eta hold for every iterate) */
    for (double shift = 1e-14; K && failed && shift <= 1e-6; shift *= 100.0) {
      double dmax = 0.0;
      for (CS_INT j = 0; j < K->n; j++)
        for (CS_INT k = K->p[j]; k < K->p[j + 1]; k++)
          if (K->i[k] == j) dmax = fmax(dmax, K->x[k]);
      for (CS_INT j = 0; j < K->n; j++)
        for (CS_INT k = K->p[j]; k < K->p[j + 1]; k++)
          if (K->i[k] == j) K->x[k] += shift * dmax;
      failed = ex_cholesky_factorize(&cK, K);
      if (options.verbose >= 2)
        printf("    Newton matrix regularized by %.0e max diag: %s\n", shift,
               failed ? "failed" : "factorized");
    }
    if (failed) {
      if (options.verbose >= 1)
        printf("gfc3d_existence: factorization of the Newton matrix failed\n");
      break;
    }
    /* W^-2 applied per contact: Winv Winv */
    double C_tt = 0.0, C_taut = 0.0, C_tautau = 0.0;
    /* tmp = W^-2 e, tmp2 = W^-2 g */
    for (int c = 0; c < nc; c++) {
      const double ec[3] = {1.0, 0.0, 0.0};
      double a[3];
      ex_mv3(&Winv[9 * c], ec, a);
      ex_mv3(&Winv[9 * c], a, &tmp[3 * c]);
      ex_mv3(&Winv[9 * c], &d.g[3 * c], a);
      ex_mv3(&Winv[9 * c], a, &tmp2[3 * c]);
    }
    for (int c = 0; c < nc; c++) C_tt += tmp[3 * c];
    C_taut = -ex_dot(m, d.g, tmp); /* -g^T W^-2 e */
    C_tautau = ex_dot(m, d.g, tmp2);
    ex_Gt(&d, tmp, Yt, work);
    for (int i = 0; i < n; i++) Yt[i] = -Yt[i]; /* k_t */
    double kt_dot_Yt = 0.0, ktau_dot_Ytau = 0.0, ktau_dot_Yt = 0.0;
    double* ktau = Ytau;
    double* kt_copy = Gv; /* Gv and Gtr are free until the next iteration */
    memcpy(kt_copy, Yt, (size_t)n * sizeof(double));
    if (d.use_tau) ex_Gt(&d, tmp2, ktau, work);
    /* solves: Yt = K^-1 k_t, Ytau = K^-1 k_tau */
    double* ktau_copy = Gtr;
    if (d.use_tau) memcpy(ktau_copy, ktau, (size_t)n * sizeof(double));
    ex_cholesky_solve(&cK, Yt);
    if (d.use_tau) ex_cholesky_solve(&cK, Ytau);
    kt_dot_Yt = ex_dot(n, kt_copy, Yt);
    if (d.use_tau) {
      ktau_dot_Ytau = ex_dot(n, ktau_copy, Ytau);
      ktau_dot_Yt = ex_dot(n, ktau_copy, Yt);
    }
    /* 2x2 Schur complement S = C - k^T K^-1 k on (tau, t) */
    const double S_tt = C_tt - kt_dot_Yt;
    const double S_taut = C_taut - ktau_dot_Yt;
    const double S_tautau =
        d.beta + (d.use_tau ? kappa / tau : 0.0) + C_tautau - ktau_dot_Ytau;

    double dtau = 0.0, dt = 0.0, dkappa = 0.0;
    double dtau_a = 0.0, dkappa_a = 0.0;
    double sigma_c = 0.0;
    for (int pass = 0; pass < 2; pass++) {
      /* complementarity right-hand sides */
      double rc_tau = 0.0;
      if (pass == 0) {
        for (int c = 0; c < nc; c++) {
          ex_jprod(&lam[3 * c], &lam[3 * c], &rc[3 * c]);
          for (int i = 0; i < 3; i++) rc[3 * c + i] = -rc[3 * c + i];
        }
        rc_tau = -tau * kappa;
      } else {
        for (int c = 0; c < nc; c++) {
          double a[3], b[3], ab[3], ll[3];
          ex_mv3(&Winv[9 * c], &dua[3 * c], a);
          ex_mv3(&Wmat[9 * c], &dra[3 * c], b);
          ex_jprod(a, b, ab);
          ex_jprod(&lam[3 * c], &lam[3 * c], ll);
          rc[3 * c] = sigma_c * mu - ll[0] - ab[0];
          rc[3 * c + 1] = -ll[1] - ab[1];
          rc[3 * c + 2] = -ll[2] - ab[2];
        }
        rc_tau = sigma_c * mu - tau * kappa - dtau_a * dkappa_a;
      }
      /* zc = Arw(lambda)^-1 rc; y1 = W^-1 zc + W^-2 rp */
      for (int c = 0; c < nc; c++) {
        double a[3], b[3];
        ex_arw_solve(&lam[3 * c], &rc[3 * c], &zc[3 * c]);
        ex_mv3(&Winv[9 * c], &zc[3 * c], a);
        ex_mv3(&Winv[9 * c], &rp[3 * c], b);
        ex_mv3(&Winv[9 * c], b, &y1[3 * c]);
        for (int i = 0; i < 3; i++) y1[3 * c + i] += a[i];
      }
      /* rhs = -rd + Gh^T y1 + (0, rc_tau / tau, 0); Gh^T y = (G^T y, g^T y, -e^T y) */
      ex_Gt(&d, y1, rhs_v, work);
      for (int i = 0; i < n; i++) rhs_v[i] -= rdv[i];
      double ey1 = 0.0;
      for (int c = 0; c < nc; c++) ey1 += y1[3 * c];
      const double rhs_tau = d.use_tau ? -rd_tau + ex_dot(m, d.g, y1) + rc_tau / tau : 0.0;
      const double rhs_t = -rd_t - ey1;
      /* bordered solve, then one step of iterative refinement on the linearized KKT
       * system (K is ill-conditioned near the boundary of the cones) */
      for (int refine = 0; refine < 2; refine++) {
        double h_tau = rhs_tau, h_t = rhs_t;
        double* h_v = rhs_v;
        if (refine == 1) {
          /* residuals e_v = M dv - G^T dr + rdv, e_tau = beta dtau - g^T dr - dkappa +
           * rd_tau, e_t = e^T dr + rd_t; correction right-hand side (-e_v, -e_tau, e_t) */
          h_v = tmp;
          memset(h_v, 0, (size_t)n * sizeof(double));
          cs_gaxpy(d.M, dv, h_v);
          ex_Gt(&d, dr, tmp2, work);
          double edr = 0.0;
          for (int c = 0; c < nc; c++) edr += dr[3 * c];
          for (int i = 0; i < n; i++) h_v[i] = -(h_v[i] - tmp2[i] + rdv[i]);
          h_tau = d.use_tau ? -(d.beta * dtau - ex_dot(m, d.g, dr) - dkappa + rd_tau) : 0.0;
          h_t = edr + rd_t;
        }
        /* x_v = K^-1 h_v; S (dtau, dt) = (h_tau - ktau.x_v, h_t - kt.x_v) */
        ex_cholesky_solve(&cK, h_v);
        const double b_t = h_t - ex_dot(n, kt_copy, h_v);
        double ddtau = 0.0, ddt;
        if (d.use_tau) {
          const double b_tau = h_tau - ex_dot(n, ktau_copy, h_v);
          const double det = S_tautau * S_tt - S_taut * S_taut;
          ddtau = (b_tau * S_tt - S_taut * b_t) / det;
          ddt = (S_tautau * b_t - S_taut * b_tau) / det;
        } else {
          ddt = b_t / S_tt;
        }
        if (refine == 0) {
          for (int i = 0; i < n; i++) dv[i] = 0.0;
          dtau = dt = 0.0;
        }
        for (int i = 0; i < n; i++)
          dv[i] += h_v[i] - Yt[i] * ddt - (d.use_tau ? Ytau[i] * ddtau : 0.0);
        dtau += ddtau;
        dt += ddt;
        /* du = Gh dx - rp, dr = W^-1 zc - W^-2 du, dkappa */
        ex_G(&d, dv, du);
        for (int i = 0; i < m; i++) du[i] += dtau * d.g[i] - ((i % 3 == 0) ? dt : 0.0) - rp[i];
        for (int c = 0; c < nc; c++) {
          double a[3], b[3], bb[3];
          ex_mv3(&Winv[9 * c], &zc[3 * c], a);
          ex_mv3(&Winv[9 * c], &du[3 * c], b);
          ex_mv3(&Winv[9 * c], b, bb);
          for (int i = 0; i < 3; i++) dr[3 * c + i] = a[i] - bb[i];
        }
        dkappa = d.use_tau ? (rc_tau - kappa * dtau) / tau : 0.0;
      }

      /* step to the boundary */
      double alpha = fmin(getStepLength(u, du, m, nc, 1.0), getStepLength(r, dr, m, nc, 1.0));
      if (d.use_tau) {
        if (dtau < 0.0) alpha = fmin(alpha, -tau / dtau);
        if (dkappa < 0.0) alpha = fmin(alpha, -kappa / dkappa);
      }
      alpha = fmin(alpha, 1.0);
      if (pass == 0) {
        /* Mehrotra's centering */
        double mu_a = 0.0;
        for (int i = 0; i < m; i++) mu_a += (u[i] + alpha * du[i]) * (r[i] + alpha * dr[i]);
        if (d.use_tau) mu_a += (tau + alpha * dtau) * (kappa + alpha * dkappa);
        mu_a /= ncones;
        sigma_c = pow(fmax(mu_a, 0.0) / mu, 3.0);
        memcpy(dua, du, (size_t)m * sizeof(double));
        memcpy(dra, dr, (size_t)m * sizeof(double));
        dtau_a = dtau;
        dkappa_a = dkappa;
      } else {
        alpha = fmin(1.0, 0.99 * alpha);
        for (int i = 0; i < n; i++) v[i] += alpha * dv[i];
        for (int i = 0; i < m; i++) {
          u[i] += alpha * du[i];
          r[i] += alpha * dr[i];
        }
        t += alpha * dt;
        if (d.use_tau) {
          tau += alpha * dtau;
          kappa += alpha * dkappa;
        }
      }
    }
  }

  /* result: the best bounds; v is the direction of the lower bound (unit energy), r the
   * dual iterate of the upper bound (sum of r_N = 1) */
  res->iterations = iter;
  res->primal_residual = pres;
  res->dual_residual = dres;
  res->complementarity = comp;
  res->eta_lower = eta_lo;
  res->eta_upper = eta_up;
  res->tau = tau_lo;
  res->eta = isfinite(eta_up) ? 0.5 * (eta_lo + eta_up) : eta_lo;
  res->eta_rel = res->eta / sigma;
  if (isfinite(eta_up)) {
    for (int i = 0; i < m; i++) res->r[i] *= d.pd[i]; /* original variables */
    memset(tmp2, 0, (size_t)n * sizeof(double));
    cs_gaxpy(d.H, res->r, tmp2);
    memcpy(work, tmp2, (size_t)n * sizeof(double));
    ex_cholesky_solve(&cM, work);
    res->certificate_residual = sqrt(fmax(ex_dot(n, tmp2, work), 0.0)) / sigma;
    res->b_dot_r = problem->b ? ex_dot(m, problem->b, res->r) : 0.0;
    double rmax = 0.0;
    for (int c = 0; c < nc; c++) rmax = fmax(rmax, res->r[3 * c]);
    for (int c = 0; c < nc; c++) res->support += res->r[3 * c] > 1e-6 * rmax;
  } else {
    res->certificate_residual = INFINITY;
  }
  if (eta_lo > options.eta_tol * sigma)
    res->status = GFC3D_EXISTENCE_STRICTLY_FEASIBLE;
  else if (eta_up <= options.eta_tol * sigma)
    res->status = GFC3D_EXISTENCE_JAMMED;
  if (options.verbose >= 1)
    printf(
        "gfc3d_existence: %s, eta / sigma in [%.6e, %.6e] (sigma %.3e), tau %.2e, %d "
        "iterations, b.r %.1e, support %d / %d\n",
        res->status == GFC3D_EXISTENCE_STRICTLY_FEASIBLE
            ? "strictly feasible"
            : (res->status == GFC3D_EXISTENCE_JAMMED ? "jammed" : "undecided"),
        eta_lo / sigma, eta_up / sigma, sigma, tau_lo, iter, res->b_dot_r, res->support, nc);
  ret = 0;

done:
  if (K) cs_spfree(K);
  ex_cholesky_clear(&cM);
  ex_cholesky_clear(&cK);
  if (d.M) cs_spfree(d.M);
  if (d.H) cs_spfree(d.H);
  if (d.Ht) cs_spfree(d.Ht);
  free(d.pd);
  free(d.g);
  free(mem);
  return ret;
}
