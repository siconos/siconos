// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/* Accelerated projected gradient descent (APGD) for the local FC3D problem,
 * docs/devel/FRICTION_CONTACT.md#apgd. First version by N. Parent (2019, branch sub_nicolas);
 * rewritten with the three variants of the method and the error of fc3d_compute_error(). */

#include <float.h>   // for DBL_MAX
#include <math.h>    // for sqrt, fabs
#include <stdio.h>   // for printf
#include <stdlib.h>  // for free

#include "FrictionContactProblem.h"   // for FrictionContactProblem
#include "FrictionContact_options.h"  // for SICONOS_FRICTION_3D_APGD_*
#include "NumericsFwd.h"              // for SolverOptions, FrictionContactProblem
#include "NumericsMatrix.h"           // for NM_gemv
#include "NumericsVector.h"           // for NV_alloc, NV_copy, NV_dot...
#include "SolverOptions.h"            // for SolverOptions
#include "convex_set.h"               // for convex_set, CONVEX_SET_SOC
#include "fc3d_Solvers.h"             // for fc3d_apgd
#include "fc3d_compute_error.h"       // for fc3d_compute_error_given_Mz
#include "natural_map_error.h"        // for natural_map_error, natural_map_error_rho_cached
#include "nesterov_momentum.h"        // for NesterovMomentum
#include "numerics_errors.h"          // for NUMERICS_OK
#include "numerics_verbose.h"         // for numerics_printf_verbose, verbose
#include "projection_soc.h"           // for soc_projection_3d
#include "solver_registry.h"          // for REGISTER_SOLVER

/* y = W x: the product given to fc3d_apgd_with_product(), or with problem->M */
typedef struct {
  FrictionContactProblem* problem;
  FC3D_APGD_Product product;
  void* data;
} ApgdOperator;

static void apgd_product(const ApgdOperator* op, const double* x, double* y) {
  if (op->product)
    op->product(op->data, x, y);
  else
    NM_gemv(1.0, op->problem->M, (double*)x, 0.0, y);
}

/* Work vectors of one APGD run (size n = 3 nc unless stated). */
typedef struct {
  double* gamma;  /* current iterate gamma_k */
  double* y;      /* extrapolated point y_k */
  double* Wy;     /* W y */
  double* g;      /* gradient at y: W y + c */
  double* c;      /* linear term of the quadratic: q (+ s e_N) */
  double* gn;     /* trial point gamma_{k+1} = P_K(y - t g) */
  double* Wg;     /* W gn */
  double* Wgamma; /* W gamma (for the warm start of the next run) */
  double* best;   /* best iterate (smallest error) */
  double* Wbest;  /* W best */
  double* v;      /* velocity / work */
  double* vref;   /* reference of the velocity (inner error) */
  double* s;      /* De Saxce term mu ||u_T||, size nc */
} ApgdWork;

static void apgd_free_work(ApgdWork* w) {
  free(w->gamma);
  free(w->y);
  free(w->Wy);
  free(w->g);
  free(w->c);
  free(w->gn);
  free(w->Wg);
  free(w->Wgamma);
  free(w->best);
  free(w->Wbest);
  free(w->v);
  free(w->vref);
  free(w->s);
}

static int apgd_alloc_work(ApgdWork* w, int n, int nc) {
  w->gamma = NV_calloc(n);
  w->y = NV_calloc(n);
  w->Wy = NV_calloc(n);
  w->g = NV_calloc(n);
  w->c = NV_calloc(n);
  w->gn = NV_calloc(n);
  w->Wg = NV_calloc(n);
  w->Wgamma = NV_calloc(n);
  w->best = NV_calloc(n);
  w->Wbest = NV_calloc(n);
  w->v = NV_calloc(n);
  w->vref = NV_calloc(n);
  w->s = NV_calloc(nc);
  return w->gamma && w->y && w->Wy && w->g && w->c && w->gn && w->Wg && w->Wgamma && w->best &&
         w->Wbest && w->v && w->vref && w->s;
}

/* s_i = mu_i ||(Wr + q)_{T,i}|| from Wr */
static void apgd_compute_s(int nc, const double* Wr, const double* q, const double* mu,
                           double* s) {
  for (int i = 0; i < nc; ++i) {
    double ut1 = Wr[3 * i + 1] + q[3 * i + 1];
    double ut2 = Wr[3 * i + 2] + q[3 * i + 2];
    s[i] = mu[i] * sqrt(ut1 * ut1 + ut2 * ut2);
  }
}

/* x <- P_K(x) on the stack of friction cones */
static void apgd_project(int nc, double* x, const double* mu) {
  for (int i = 0; i < nc; ++i) soc_projection_3d(&x[3 * i], mu[i]);
}

/* Error of the iterate r with Wr = W r:
 * - Coulomb problem (inner == 0): fc3d_compute_error_given_Mz(), De Saxce velocity;
 * - convex QP with the linear term c = q + s e_N (inner == 1, ds-outer variant): the same
 *   scaled natural map, with the velocity W r + c (no De Saxce term) and its reference
 *   |W r| + |c|. */
static double apgd_error(FrictionContactProblem* problem, SolverOptions* options, ApgdWork* w,
                         const double* r, const double* Wr, int inner, double tolerance) {
  int nc = problem->numberOfContacts;
  int n = 3 * nc;
  double error = DBL_MAX;
  if (!inner) {
    fc3d_compute_error_given_Mz(problem, (double*)r, Wr, w->v, tolerance, options, &error);
    return error;
  }
  for (int i = 0; i < n; ++i) {
    w->v[i] = Wr[i] + w->c[i];
    w->vref[i] = fabs(Wr[i]) + fabs(w->c[i]);
  }
  const NaturalMapErrorScaling defaults = {SICONOS_FRICTION_3D_SCALING_EUCLIDEAN,
                                           SICONOS_FRICTION_3D_SCALING_SCOPE_PER_CONE,
                                           SICONOS_FRICTION_3D_SCALING_REDUCTION_MIXED,
                                           1.0,
                                           NATURAL_MAP_ERROR_RHO_BLOCK,
                                           0.0};
  NaturalMapErrorScaling sc = natural_map_error_scaling(options, defaults);
  /* w->s is not used by the inner runs: work array of size nc for rho without a cache */
  double* rho_work = NV_calloc(nc);
  const double* rho =
      natural_map_error_rho_cached(options, problem->M, nc, 3, NULL, sc.rho_mode, rho_work);
  ConvexSet K = convex_set(CONVEX_SET_SOC, 3, nc, problem->mu, NULL);
  error = natural_map_error(&sc, &K, r, w->v, w->vref, rho);
  free(rho_work);
  return error;
}

/* Result of one APGD run */
typedef struct {
  int iter;     /* iterations */
  int nprod;    /* products with W */
  double error; /* error of the best iterate */
  double L;     /* last Lipschitz estimate */
} ApgdRun;

/* One APGD run (Mazhar et al. 2015, Alg. 1) from w->gamma, with W w->gamma in w->Wgamma.
 * De Saxce term: desaxce = 1 recomputes s from y at each iteration (variant ds), otherwise
 * the linear term w->c is fixed (cvx: c = q; ds-outer inner run: c = q + s e_N).
 * On exit: best iterate in w->gamma and W w->gamma in w->Wgamma. L0 <= 0: estimated. */
static ApgdRun apgd_run(FrictionContactProblem* problem, const ApgdOperator* op,
                        SolverOptions* options, ApgdWork* w, int desaxce, int inner,
                        double tolerance, int max_iter, double L0, double L_shrink,
                        int restart) {
  int nc = problem->numberOfContacts;
  int n = 3 * nc;
  double* q = problem->q;
  double* mu = problem->mu;
  ApgdRun run = {0, 0, DBL_MAX, L0};

  double L = L0;
  if (L <= 0.0) {
    /* L = ||W (gamma - 1)|| / ||gamma - 1||: cheap estimate of the largest eigenvalue */
    for (int i = 0; i < n; ++i) w->v[i] = w->gamma[i] - 1.0;
    double nd = NV_nrm2(n, w->v);
    apgd_product(op, w->v, w->g);
    run.nprod++;
    L = (nd > 0.0) ? NV_nrm2(n, w->g) / nd : 0.0;
    if (!(L > 0.0)) L = 1.0;
  }
  NesterovMomentum momentum;
  nesterov_momentum_init(&momentum);
  NV_copy(n, w->gamma, w->y);
  NV_copy(n, w->Wgamma, w->Wy);
  NV_copy(n, w->gamma, w->best);
  NV_copy(n, w->Wgamma, w->Wbest);
  int have_Wy = 1; /* W y known (first iteration: y = gamma) */

  int k = 0;
  for (k = 0; k < max_iter; ++k) {
    if (!have_Wy) {
      apgd_product(op, w->y, w->Wy);
      run.nprod++;
    }
    have_Wy = 0;
    if (desaxce) {
      /* De Saxce: s frozen at y for the backtracking and the step */
      apgd_compute_s(nc, w->Wy, q, mu, w->s);
      NV_copy(n, q, w->c);
      for (int i = 0; i < nc; ++i) w->c[3 * i] += w->s[i];
    }
    /* g = W y + c, gradient of f(r) = 1/2 r'Wr + c'r at y */
    for (int i = 0; i < n; ++i) w->g[i] = w->Wy[i] + w->c[i];

    /* projected step with backtracking on L: f(gn) <= f(y) + g'dx + L/2 ||dx||^2 with
       dx = gn - y, i.e. for the quadratic (c frozen) dx'W dx <= L ||dx||^2, evaluated with
       W dx = W gn - W y (the difference of the values of f cancels: round-off made the test
       fail for ever and L overflow) */
    for (;;) {
      double t = 1.0 / L;
      for (int i = 0; i < n; ++i) w->gn[i] = w->y[i] - t * w->g[i];
      apgd_project(nc, w->gn, mu);
      apgd_product(op, w->gn, w->Wg);
      run.nprod++;
      double dWd = 0.0, dx2 = 0.0;
      for (int i = 0; i < n; ++i) {
        double dx = w->gn[i] - w->y[i];
        dWd += dx * (w->Wg[i] - w->Wy[i]);
        dx2 += dx * dx;
      }
      if (dx2 == 0.0 || dWd <= L * dx2 || !(L < DBL_MAX / 4.0)) break;
      L *= 2.0;
    }

    /* Nesterov momentum */
    double beta = nesterov_momentum_advance(&momentum);

    double error = apgd_error(problem, options, w, w->gn, w->Wg, inner, tolerance);
    if (error < run.error) {
      run.error = error;
      NV_copy(n, w->gn, w->best);
      NV_copy(n, w->Wg, w->Wbest);
    }
    numerics_printf_verbose(2, "---- FC3D - APGD - iteration %i L = %10.4e error = %14.7e", k,
                            L, error);
    if (error < tolerance) {
      k++;
      break;
    }

    /* adaptive restart when the step goes uphill: g'(gamma_{k+1} - gamma_k) > 0 */
    double gdir = 0.0;
    for (int i = 0; i < n; ++i) gdir += w->g[i] * (w->gn[i] - w->gamma[i]);
    if (restart && gdir > 0.0) {
      NV_copy(n, w->gn, w->y);
      NV_copy(n, w->Wg, w->Wy);
      have_Wy = 1;
      nesterov_momentum_restart(&momentum);
    } else {
      /* y = gn + beta (gn - gamma), and W y from the two products already known */
      for (int i = 0; i < n; ++i) {
        w->y[i] = w->gn[i] + beta * (w->gn[i] - w->gamma[i]);
        w->Wy[i] = w->Wg[i] + beta * (w->Wg[i] - w->Wgamma[i]);
      }
      have_Wy = 1;
    }
    NV_copy(n, w->gn, w->gamma);
    NV_copy(n, w->Wg, w->Wgamma);
    L *= L_shrink;
  }
  NV_copy(n, w->best, w->gamma);
  NV_copy(n, w->Wbest, w->Wgamma);
  run.iter = k;
  run.L = L;
  return run;
}

void fc3d_apgd_with_product(FrictionContactProblem* problem, double* reaction,
                            double* velocity, int* info, SolverOptions* options,
                            FC3D_APGD_Product product, void* data) {
  const ApgdOperator op = {problem, product, data};
  int* iparam = options->iparam;
  double* dparam = options->dparam;
  int nc = problem->numberOfContacts;
  int n = 3 * nc;
  double* q = problem->q;
  double* mu = problem->mu;
  double tolerance = dparam[SICONOS_DPARAM_TOL];
  int max_iter = iparam[SICONOS_IPARAM_MAX_ITER];
  int variant = iparam[SICONOS_FRICTION_3D_APGD_IPARAM_VARIANT];
  int restart = iparam[SICONOS_FRICTION_3D_APGD_IPARAM_RESTART];
  int max_outer = iparam[SICONOS_FRICTION_3D_APGD_IPARAM_MAX_OUTER];
  double L_shrink = dparam[SICONOS_FRICTION_3D_APGD_DPARAM_L_SHRINK];
  double L0 = dparam[SICONOS_FRICTION_3D_APGD_DPARAM_L0];
  if (!(L_shrink > 0.0 && L_shrink <= 1.0)) L_shrink = 0.9;
  if (max_outer <= 0) max_outer = 200;

  ApgdWork w;
  if (!apgd_alloc_work(&w, n, nc)) {
    apgd_free_work(&w);
    *info = 1;
    numerics_printf_verbose(0, "fc3d_apgd: bad alloc");
    return;
  }

  /* starting point: the reaction given on input, projected on K */
  NV_copy(n, reaction, w.gamma);
  apgd_project(nc, w.gamma, mu);
  apgd_product(&op, w.gamma, w.Wgamma);
  int nprod = 1;
  int iter = 0;
  double error = DBL_MAX;

  if (variant == SICONOS_FRICTION_3D_APGD_DE_SAXCE_OUTER) {
    /* outer fixed point on s: APGD on the convex QP with c = q + s e_N, s updated from the
       solution, warm start of r and L, inner tolerance decreasing with the outer error */
    double inner_tol = 1e-2;
    double L = L0;
    int outer = 0;
    for (outer = 0; outer < max_outer && iter < max_iter; ++outer) {
      apgd_compute_s(nc, w.Wgamma, q, mu, w.s);
      NV_copy(n, q, w.c);
      for (int i = 0; i < nc; ++i) w.c[3 * i] += w.s[i];
      double tol_k = fmax(inner_tol, 0.1 * tolerance);
      ApgdRun run = apgd_run(problem, &op, options, &w, 0, 1, tol_k, max_iter - iter, L,
                             L_shrink, restart);
      iter += run.iter;
      nprod += run.nprod;
      L = run.L;
      error = apgd_error(problem, options, &w, w.gamma, w.Wgamma, 0, tolerance);
      numerics_printf_verbose(1,
                              "---- FC3D - APGD (De Saxce, outer) - outer %i inner iterations "
                              "%i error = %14.7e",
                              outer, run.iter, error);
      if (error < tolerance) {
        outer++;
        break;
      }
      inner_tol = fmax(fmin(inner_tol, 0.1 * error), 0.1 * tolerance);
    }
    iparam[SICONOS_FRICTION_3D_APGD_IPARAM_OUTER_DONE] = outer;
  } else {
    int desaxce = (variant != SICONOS_FRICTION_3D_APGD_CONVEX);
    if (!desaxce) NV_copy(n, q, w.c);
    ApgdRun run = apgd_run(problem, &op, options, &w, desaxce, 0, tolerance, max_iter, L0,
                           L_shrink, restart);
    iter = run.iter;
    nprod += run.nprod;
    error = run.error;
    if (error == DBL_MAX) /* no iteration */
      error = apgd_error(problem, options, &w, w.gamma, w.Wgamma, 0, tolerance);
    iparam[SICONOS_FRICTION_3D_APGD_IPARAM_OUTER_DONE] = 0;
  }

  /* solution: the best iterate and its velocity */
  NV_copy(n, w.gamma, reaction);
  for (int i = 0; i < n; ++i) velocity[i] = w.Wgamma[i] + q[i];
  *info = (error < tolerance) ? 0 : 1;
  dparam[SICONOS_DPARAM_RESIDU] = error;
  iparam[SICONOS_IPARAM_ITER_DONE] = iter;
  iparam[SICONOS_FRICTION_3D_APGD_IPARAM_PRODUCTS_DONE] = nprod;
  numerics_printf_verbose(1,
                          "---- FC3D - APGD - variant %i: %i iterations, %i products with W, "
                          "error = %14.7e",
                          variant, iter, nprod, error);
  apgd_free_work(&w);
}

void fc3d_apgd(FrictionContactProblem* problem, double* reaction, double* velocity, int* info,
               SolverOptions* options) {
  fc3d_apgd_with_product(problem, reaction, velocity, info, options, NULL, NULL);
}

void fc3d_apgd_set_default(SolverOptions* options) {
  options->iparam[SICONOS_FRICTION_3D_APGD_IPARAM_VARIANT] = SICONOS_FRICTION_3D_APGD_DE_SAXCE;
  options->iparam[SICONOS_FRICTION_3D_APGD_IPARAM_RESTART] = 1;
  options->iparam[SICONOS_FRICTION_3D_APGD_IPARAM_MAX_OUTER] = 200;
  options->dparam[SICONOS_FRICTION_3D_APGD_DPARAM_L_SHRINK] = 0.9;
  options->dparam[SICONOS_FRICTION_3D_APGD_DPARAM_L0] = 0.0;
}

/* ===========================================================================
 * Solver Registration
 * ===========================================================================
 */

static int fc3d_apgd_init_wrap(void* problem, SolverOptions* options) {
  (void)problem;
  (void)options;
  return NUMERICS_OK;
}

static int fc3d_apgd_solve_wrap(void* problem, double* reaction, double* velocity,
                                SolverOptions* options) {
  int info = NUMERICS_OK;
  fc3d_apgd((FrictionContactProblem*)problem, reaction, velocity, &info, options);
  return info;
}

static void fc3d_apgd_free_wrap(void* problem, SolverOptions* options) {
  (void)problem;
  (void)options;
}

REGISTER_SOLVER(SICONOS_FRICTION_3D_APGD, "FC3D_APGD",
                "Accelerated projected gradient descent (APGD) for 3D Friction Contact",
                fc3d_apgd_init_wrap, fc3d_apgd_solve_wrap, fc3d_apgd_free_wrap, NULL,
                fc3d_apgd_set_default, /* set_default */
                20000,                 /* default_max_iter */
                1e-6,                  /* default_tol */
                0 /* is_local_solver */);
