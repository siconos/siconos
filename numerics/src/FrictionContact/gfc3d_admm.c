// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include <assert.h>  // for assert
#include <math.h>    // for fabs, sqrt, fmax, INFINITY
#include <stdio.h>   // for NULL, printf
#include <stdlib.h>  // for calloc, free, malloc
#include <time.h>

#include "FrictionContact_options.h"       // for SICONOS_FRICTION_3D_ADMM_I...
#include "GlobalFrictionContactProblem.h"  // for globalFrictionContact_compute_error_rho
#include "NumericsFwd.h"                   // for SolverOptions, GlobalFrict...
#include "NumericsMatrix.h"                // for NM_gemv, NumericsMatrix
#include "NumericsSparseMatrix.h"          // for NSM_TRIPLET ...
#include "SiconosBlas.h"                   // for cblas_dcopy, cblas_dscal
#include "SolverOptions.h"                 // for SolverOptions, solver_opti...
#include "float.h"                         // for DBL_EPSILON
#include "gfc3d_Solvers.h"                 // for gfc3d_checkTrivialCaseGlobal
#include "gfc3d_balancing.h"
#include "gfc3d_compute_error.h"  // for gfc3d_compute_error
#include "gfc3d_ipm_tools.h"
#include "natural_map_error.h"  // for NATURAL_MAP_ERROR_RHO_BLOCK
#include "numerics_errors.h"
#include "numerics_verbose.h"
#include "projection_soc.h"  // for soc_dual_projection_3d
#include "solver_registry.h"

/* #define DEBUG_NOCOLOR */
/* #define DEBUG_STDOUT */
/* #define DEBUG_MESSAGES */
#include "NumericsVector.h"
#ifdef SICONOS_HAS_CHOLMOD
#include "CSparseMatrix.h"
#include "NumericsMatrix_internal.h"  // NM_CHOLMOD_*
#endif
#include "siconos_debug.h"

typedef struct {
  double* reaction_hat;
  double* reaction_k;
  double* u_hat;
  double* u_k;
  double* u;
  double* b_full;
  double* u_old;
  double* sliding_direction;
  double* sliding_direction_old;
} Gfc3d_ADDM_data;

/** pointer to function used to call local solver */
typedef int (*LinearSolverPtr)(NumericsMatrix* M, double* b, size_t nrhs);

void gfc3d_ADMM_init(GlobalFrictionContactProblem* problem, SolverOptions* options) {
  if (options->solverData) gfc3d_ADMM_free(problem, options);
  int nc = problem->numberOfContacts;
  int n = problem->M->size0;
  int m = 3 * nc;
  if (!options->dWork || options->dWorkSize < (size_t)(m + n)) {
    if (options->dWork) free(options->dWork);
    options->dWork = NV_calloc(m + n);
    options->dWorkSize = (size_t)(m + n);
  }
  if (options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_ACCELERATION] ==
          SICONOS_FRICTION_3D_ADMM_ACCELERATION ||
      options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_ACCELERATION] ==
          SICONOS_FRICTION_3D_ADMM_ACCELERATION_AND_RESTART ||
      options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_ACCELERATION] ==
          SICONOS_FRICTION_3D_ADMM_NO_ACCELERATION ||
      options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_ACCELERATION] ==
          SICONOS_FRICTION_3D_ADMM_ANDERSON ||
      options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_ACCELERATION] ==
          SICONOS_FRICTION_3D_ADMM_ACCELERATION_AUTO) /* Could be optimized */
  {
    options->solverData = (Gfc3d_ADDM_data*)malloc(sizeof(Gfc3d_ADDM_data));
    Gfc3d_ADDM_data* data = (Gfc3d_ADDM_data*)options->solverData;
    *data = (Gfc3d_ADDM_data){0};  // everybody to null

    data->reaction_hat = NV_calloc(m);
    data->reaction_k = NV_calloc(m);
    data->u_hat = NV_calloc(m);
    data->u_k = NV_calloc(m);
    data->u = NV_calloc(m);
    data->b_full = NV_calloc(m);
    if (options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_FULL_H] ==
        SICONOS_FRICTION_3D_ADMM_FULL_H_YES) {
      data->u_old = NV_calloc(m);
      data->sliding_direction = NV_calloc(2 * nc);
      data->sliding_direction_old = NV_calloc(2 * nc);
    }
  }
}
void gfc3d_ADMM_free(GlobalFrictionContactProblem* problem, SolverOptions* options) {
  if (options->solverData) {
    Gfc3d_ADDM_data* data = (Gfc3d_ADDM_data*)options->solverData;
    free(data->reaction_hat);
    data->reaction_hat = NULL;
    free(data->u_hat);
    data->u_hat = NULL;
    free(data->reaction_k);
    data->reaction_k = NULL;
    free(data->u_k);
    data->u_k = NULL;
    free(data->b_full);
    data->b_full = NULL;
    free(data->u);
    data->u = NULL;
    if (data->u_old) free(data->u_old);
    data->u_old = NULL;
    if (data->sliding_direction) free(data->sliding_direction);
    data->sliding_direction = NULL;
    if (data->sliding_direction_old) free(data->sliding_direction_old);
    data->sliding_direction_old = NULL;
    free(options->solverData);
  }
  options->solverData = NULL;
}

/* Scale of rho from the Delassus matrix W = H^T M^{-1} H: geometric mean over the contacts of
   1/||W_cc||_F, W approximated by H^T diag(M)^{-1} H
   (globalFrictionContact_compute_error_rho()). rho multiplies H H^T in M + rho H H^T, and is
   in units of 1/W. Returns 0 if it cannot be computed. */
static double gfc3d_admm_delassus_rho(GlobalFrictionContactProblem* problem) {
  const int nc = problem->numberOfContacts;
  if (nc <= 0) return 0.0;
  double* w = (double*)malloc(sizeof(double) * (size_t)nc);
  const double* rw =
      w ? globalFrictionContact_compute_error_rho(problem, NATURAL_MAP_ERROR_RHO_BLOCK, w)
        : NULL;
  double sum_log = 0.0;
  if (rw)
    for (int c = 0; c < nc; c++) sum_log += log(rw[c]);
  free(w);
  const double g = rw ? exp(sum_log / nc) : 0.0;
  return isfinite(g) ? g : 0.0;
}

static double gfc3d_admm_select_rho(GlobalFrictionContactProblem* problem,
                                    int* is_rho_variable, SolverOptions* restrict options) {
  NumericsMatrix* M = problem->M;
  NumericsMatrix* H = problem->H;
  double rho = 0.0;

  /* initial rho */
  if (options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_INITIAL_RHO] ==
          SICONOS_FRICTION_3D_ADMM_INITIAL_RHO_GIVEN ||
      options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_INITIAL_RHO] ==
          SICONOS_FRICTION_3D_ADMM_INITIAL_RHO_AUTO) {
    /* AUTO: replaced by the DELASSUS value in gfc3d_ADMM on mesh-like problems */
    rho = options->dparam[SICONOS_FRICTION_3D_ADMM_RHO];
  } else if (options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_INITIAL_RHO] ==
             SICONOS_FRICTION_3D_ADMM_INITIAL_RHO_DELASSUS) {
    const double g = gfc3d_admm_delassus_rho(problem);
    rho = g > 0.0 ? options->dparam[SICONOS_FRICTION_3D_ADMM_RHO_DELASSUS_FACTOR] * g
                  : options->dparam[SICONOS_FRICTION_3D_ADMM_RHO];
  } else if (options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_INITIAL_RHO] ==
             SICONOS_FRICTION_3D_ADMM_INITIAL_RHO_NORM_INF) {
    double norm_1_M = NM_norm_1(M);
    double norm_1_H = NM_norm_1(H);
    if ((fabs(norm_1_H) > DBL_EPSILON) && (fabs(norm_1_M) > DBL_EPSILON))
      rho = norm_1_M / norm_1_H;
    else
      rho = options->dparam[SICONOS_FRICTION_3D_ADMM_RHO];
  } else if (options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_INITIAL_RHO] ==
             SICONOS_FRICTION_3D_ADMM_INITIAL_RHO_EIGENVALUES) {
    double lambda_max = NM_iterated_power_method(M, 1e-08, 100);
    double lambda_min = 1.0 / NM_iterated_power_method(NM_LU_inv(M), 1e-08, 100);

    numerics_printf_verbose(1, "---- GFC3D - ADMM - largest eigenvalue of M = %g ",
                            lambda_max);
    numerics_printf_verbose(1, "---- GFC3D - ADMM - smallest eigenvalue of M = %g ",
                            lambda_min);

    rho = sqrt(lambda_max * lambda_min);
  } else {
    numerics_error_log(
        "gfc3d_admm_select_rho",
        "options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_INITIAL_RHO] unknow value");
    return INFINITY;
  }

  /* rho adaptive from initial rho */
  if (options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_RHO_STRATEGY] ==
          SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY_RESIDUAL_BALANCING ||
      options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_RHO_STRATEGY] ==
          SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY_SCALED_RESIDUAL_BALANCING ||
      options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_RHO_STRATEGY] ==
          SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY_AUTO ||
      options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_RHO_STRATEGY] ==
          SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY_SPECTRAL) {
    *is_rho_variable = 1;
  } else
    *is_rho_variable = 0;
  return rho;
}

static inline void compute_sliding_direction(int nc, double* u, double* sliding_direction,
                                             double* normUT_work) {
  NV_cone_tangential_norms_3d(u, nc, normUT_work);
  for (int contact = 0; contact < nc; contact++) {
    int pos = contact * 3;
    double normUT = normUT_work[contact];
    if (normUT > DBL_EPSILON) {
      sliding_direction[contact * 2] = u[pos + 1] / normUT;
      sliding_direction[contact * 2 + 1] = u[pos + 2] / normUT;
    } else {
      sliding_direction[contact * 2] = 0.0;
      sliding_direction[contact * 2 + 1] = 0.0;
    }
  }
}

static inline void gfc3d_admm_compute_full_b(int nc, double* u, double* mu, double* b,
                                             double* b_s, SolverOptions* options, int update_b,
                                             double* normUT_work)

{
  if (update_b) {
    NV_copy(3 * nc, b, b_s);
    if (options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_UPDATE_S] ==
        SICONOS_FRICTION_3D_ADMM_UPDATE_S_YES) {
      NV_cone_tangential_norms_3d(u, nc, normUT_work);
      for (int contact = 0; contact < nc; ++contact) {
        int pos = contact * 3;
        b_s[pos] += mu[contact] * normUT_work[contact];
      }
    }
  }
}

static inline void gfc3d_admm_compute_full_h(int nc, double* u, double* mu, NumericsMatrix* H,
                                             NumericsMatrix* H_full, double* normUT_work) {
  NumericsMatrix* H_correction = NM_create(NM_SPARSE, 3 * nc, 3 * nc);
  NM_triplet_alloc(H_correction, 3 * nc);
  H_correction->sparse->origin = NSM_TRIPLET;

  NV_cone_tangential_norms_3d(u, nc, normUT_work);
  for (int contact = 0; contact < nc; contact++) {
    int pos = contact * 3;
    double normUT = normUT_work[contact];

    if (normUT > DBL_EPSILON) {
      NM_entry(H_correction, pos, pos + 1, mu[contact] * u[pos + 1] / normUT);
      NM_entry(H_correction, pos, pos + 2, mu[contact] * u[pos + 2] / normUT);
    } else {
      /* This really set entry to 0: note that with old NM_zentry
       there were a bug here as 0.0 was not added. NM_entry may be
       improved to remove entry from sparse matrices, but would it be
       more efficient? */
      NM_entry(H_correction, pos, pos + 1, 0.0);
      NM_entry(H_correction, pos, pos + 2, 0.0);
    }
    NM_entry(H_correction, pos, pos, 1.0);
    NM_entry(H_correction, pos + 1, pos + 1, 1.0);
    NM_entry(H_correction, pos + 2, pos + 2, 1.0);
  }
  DEBUG_EXPR(NM_display(H_correction););

  // DEBUG_EXPR(NM_display(H));
  CHECK_RETURN(NM_gemm(1.0, H, H_correction, 0.0, H_full) == NUMERICS_OK);
  NM_clear(H_correction);

  DEBUG_EXPR(NM_display(H_full));
  DEBUG_END("gfc3d_ADMM_compute_H_correction(...)\n");
  /* getchar();  */
}

static void gfc3d_print_problem_info(GlobalFrictionContactProblem* restrict problem,
                                     SolverOptions* restrict options) {
  NumericsMatrix* M = problem->M;
  NumericsMatrix* H = problem->H;
  int nc = problem->numberOfContacts;
  int n = problem->M->size0;
  int m = 3 * nc;
  double* q = problem->q;
  double* b = problem->b;
  double norm_q = NV_nrm2(n, q);
  double norm_b = NV_nrm2(m, b);

  if (options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_GET_PROBLEM_INFO] ==
      SICONOS_FRICTION_3D_ADMM_GET_PROBLEM_INFO_YES) {
    numerics_printf_verbose(1, "---- GFC3D - ADMM - Problem information");
    numerics_printf_verbose(1, "---- GFC3D - ADMM - 1-norm of M = %g norm of q = %g ",
                            NM_norm_1(M), norm_q);
    numerics_printf_verbose(1, "---- GFC3D - ADMM - inf-norm of M = %g ", NM_norm_inf(M));
    double eig_max = NM_iterated_power_method(M, 1e-08, 100);
    double eig_min = 1. / NM_iterated_power_method(NM_LU_inv(M), 1e-08, 100);
    numerics_printf_verbose(1, "---- GFC3D - ADMM - largest eigenvalue of M = %g ", eig_max);
    numerics_printf_verbose(1, "---- GFC3D - ADMM - smallest eigenvalue of M = %g ", eig_min);
    numerics_printf_verbose(1, "---- GFC3D - ADMM - conditioning of M = %g ",
                            eig_max / eig_min);

    numerics_printf_verbose(1, "---- GFC3D - ADMM - 1-norm of H = %g norm of b = %g ",
                            NM_norm_1(H), norm_b);
    numerics_printf_verbose(1, "---- GFC3D - ADMM - inf-norm of H = %g ", NM_norm_inf(H));
    numerics_printf_verbose(
        1, "---- GFC3D - ADMM - nnz M = %8zu density = %9.4f, size = (%zu, %zu)", NM_nnz(M),
        (double)NM_nnz(M) / 1.0 / n / n, n, n);
    numerics_printf_verbose(1, "---- GFC3D - ADMM - nnz H = %8zu density = %9.4f, mu = %.2e",
                            NM_nnz(H), (double)NM_nnz(H) / 1.0 / n / m, problem->mu[0]);
    /* W = NM_create(NM_SPARSE,n,n); */
    /* NM_triplet_alloc(W, n); */
    /* W->sparse->origin = NSM_TRIPLET; */
    /* NM_gemm(1.0, H, Htrans, 0.0, W); */
    /* numerics_printf_verbose(1,"---- GFC3D - ADMM - 1-norm of HH^T = %g  ", NM_norm_1(W)); */
    /* numerics_printf_verbose(1,"---- GFC3D - ADMM - largest eigenvalue of HH^T = %g ",
     * NM_iterated_power_method(W, 1e-08, 100)); */
    /* numerics_printf_verbose(1,"---- GFC3D - ADMM - smallest eigenvalue of HH^T = %g ",
     * NM_iterated_power_method(NM_inv(W), 1e-08, 100)); */
    if (NM_is_symmetric(M)) {
      numerics_printf_verbose(1, "---- GFC3D - ADMM -  M is symmetric");
    } else {
      numerics_printf_verbose(1, "---- GFC3D - ADMM -  M is not symmetric");
    }
    // NM_clear(W);
  }
}

#ifdef SICONOS_HAS_CHOLMOD
/* W = M + rho H H^T, symmetric positive definite when M is, factorized by CHOLMOD (simplicial
   Cholesky, docs/devel/GLOBAL_FRICTION_CONTACT.md#admm): H H^T is formed once, and the pattern
   of W does not depend on rho, so the symbolic analysis (AMD or METIS ordering) is done once
   and a change of rho only costs a numeric factorization. Returns 0 on success; on failure the
   workspace is freed (*ws = NULL) and ADMM goes back to W and its LU for the rest of the
   solve. */
static int gfc3d_admm_cholmod_factorize(NM_CHOLMOD_WS** ws, NumericsMatrix* M,
                                        const CSparseMatrix* HHt, double rho) {
  if (!*ws) return 1;
  CSparseMatrix* K0 = cs_add(NM_csc(M), HHt, 1.0, rho);
  /* sorted columns: the same pattern gives the same arrays (analysis kept) */
  CSparseMatrix* Kt = K0 ? cs_transpose(K0, 1) : NULL;
  CSparseMatrix* K = Kt ? cs_transpose(Kt, 1) : NULL;
  const int fail = !K || NM_CHOLMOD_factorize(*ws, K);
  if (K0) cs_spfree(K0);
  if (Kt) cs_spfree(Kt);
  if (K) cs_spfree(K);
  if (fail) {
    numerics_warning("gfc3d_admm", "Cholesky of M + rho H H^T failed: LU of W");
    NM_CHOLMOD_free(*ws);
    *ws = NULL;
  }
  return fail;
}

/* Factorizations of M + rho H H^T kept for the last values of rho
   (SICONOS_FRICTION_3D_ADMM_IPARAM_FACTORIZATION_CACHE): the residual balancing often comes
   back to a previous value of rho (x/÷ 2 rule, or the sqrt rule alternating between two values
   on the meshes), whose factorization is then reused. With a capacity > 1, rho is rounded to
   rho_0 2^(k/2) (gfc3d_ADMM) so that the values repeat exactly. Each entry has its own CHOLMOD
   workspace (symbolic analysis and factor). */
#define GFC3D_ADMM_FACTORIZATION_CACHE_MAX 8
typedef struct {
  double rho[GFC3D_ADMM_FACTORIZATION_CACHE_MAX];
  NM_CHOLMOD_WS* ws[GFC3D_ADMM_FACTORIZATION_CACHE_MAX];
  int last_use[GFC3D_ADMM_FACTORIZATION_CACHE_MAX];
  int size, capacity, clock, factorizations, reuses;
} gfc3d_admm_factorization_cache;

static void gfc3d_admm_factorization_cache_clear(gfc3d_admm_factorization_cache* cache) {
  for (int i = 0; i < cache->size; i++) NM_CHOLMOD_free(cache->ws[i]);
  cache->size = 0;
}

/* the workspace holding the factors of M + rho H H^T: reused if rho is in the cache,
   otherwise factorized in a new entry or in the least recently used one. NULL on failure
   (cache emptied and disabled: ADMM goes on with the LU of W). */
static NM_CHOLMOD_WS* gfc3d_admm_factorization_cache_get(gfc3d_admm_factorization_cache* cache,
                                                         NumericsMatrix* M,
                                                         const CSparseMatrix* HHt,
                                                         double rho) {
  int i = 0;
  while (i < cache->size && cache->rho[i] != rho) i++;
  if (i < cache->size) {
    cache->reuses++;
  } else {
    if (cache->size < cache->capacity) {
      i = cache->size++;
      cache->ws[i] = NM_CHOLMOD_new();
    } else {
      i = 0;
      for (int j = 1; j < cache->size; j++)
        if (cache->last_use[j] < cache->last_use[i]) i = j;
    }
    cache->rho[i] = rho;
    if (gfc3d_admm_cholmod_factorize(&cache->ws[i], M, HHt, rho)) {
      /* the workspace of entry i is freed */
      cache->ws[i] = cache->ws[--cache->size];
      gfc3d_admm_factorization_cache_clear(cache);
      cache->capacity = 0; /* no more Cholesky in this call */
      return NULL;
    }
    cache->factorizations++;
  }
  cache->last_use[i] = ++cache->clock;
  return cache->ws[i];
}
#endif

/* Spectral adaptive rho (RHO_STRATEGY_SPECTRAL; Xu, Figueiredo and Goldstein, AISTATS 2017,
   docs/devel/GLOBAL_FRICTION_CONTACT.md#admm). The splitting is A x + B z = c with x = v, A =
   H^T, z = u, B = -I; lambda = rho reaction is the physical multiplier (reaction is scaled by
   1/rho in the loop), lambda_hat = lambda + rho (u_hat - u) the multiplier after the v-step.
   Every `period` iterations, with the differences from the previous sample of A x = H^T v + b,
   lambda_hat, -u and lambda, the curvatures of the two sub-steps are estimated by the hybrid
   of the steepest-descent and minimum-gradient spectral step sizes (alpha for the v-step, beta
   for the u-step), and rho = sqrt(alpha beta) when both correlations exceed `correlation`
   (only alpha, or only beta, when one does, unchanged otherwise). A change of rho is bounded
   by `max_factor`, and kept only when larger than 20 % (each change costs a factorization). */
typedef struct {
  int m;
  int period;
  int last;                    /* iteration of the previous sample, -1: none */
  double correlation;          /* threshold of the correlations (0.2) */
  double max_factor;           /* bound of rho_new / rho (100) */
  double *ax0, *lh0, *l0, *u0; /* previous sample */
  double *ax, *lh, *l;         /* current values */
  int estimates, changes;
} gfc3d_admm_spectral;

static void gfc3d_admm_spectral_free(gfc3d_admm_spectral* sp) {
  if (!sp) return;
  free(sp->ax0);
  free(sp);
}

static gfc3d_admm_spectral* gfc3d_admm_spectral_new(int m, int period, double correlation,
                                                    double max_factor) {
  gfc3d_admm_spectral* sp = (gfc3d_admm_spectral*)calloc(1, sizeof(gfc3d_admm_spectral));
  if (!sp) return NULL;
  sp->ax0 = (double*)calloc(7 * (size_t)m, sizeof(double));
  if (!sp->ax0) {
    free(sp);
    return NULL;
  }
  sp->lh0 = sp->ax0 + m;
  sp->l0 = sp->lh0 + m;
  sp->u0 = sp->l0 + m;
  sp->ax = sp->u0 + m;
  sp->lh = sp->ax + m;
  sp->l = sp->lh + m;
  sp->m = m;
  sp->period = period < 1 ? 1 : period;
  sp->correlation = correlation;
  sp->max_factor = max_factor > 1.0 ? max_factor : 1.0;
  sp->last = -1;
  return sp;
}

/* current values, after the update of the (scaled) reaction:
   A x = H^T v + b = reaction_hat + u - reaction, lambda = rho reaction,
   lambda_hat = rho (reaction + u_hat - u) */
static void gfc3d_admm_spectral_record(gfc3d_admm_spectral* sp, double rho,
                                       const double* reaction, const double* reaction_hat,
                                       const double* u, const double* u_hat) {
  for (int i = 0; i < sp->m; i++) {
    sp->ax[i] = reaction_hat[i] + u[i] - reaction[i];
    sp->l[i] = rho * reaction[i];
    sp->lh[i] = rho * (reaction[i] + u_hat[i] - u[i]);
  }
}

/* hybrid spectral step size of the pair (dx, dl): <dl,dl>/<dx,dl> (steepest descent) and
   <dx,dl>/<dx,dx> (minimum gradient); -1 when <dx,dl> <= 0 */
static double gfc3d_admm_spectral_step(double xx, double xl, double ll) {
  if (!(xl > 0.0)) return -1.0;
  const double sd = ll / xl, mg = xl / xx;
  return 2.0 * mg > sd ? mg : sd - 0.5 * mg;
}

/* new rho at iteration iter (rho itself when it is not time, or when the estimates are not
   reliable); u is the current u */
static double gfc3d_admm_spectral_rho(gfc3d_admm_spectral* sp, int iter, int min_period,
                                      double rho, const double* u) {
  const int period = sp->period > min_period ? sp->period : min_period;
  double new_rho = rho;
  int sample = 0;
  if (sp->last < 0) {
    sample = 1;
  } else if (iter - sp->last >= period) {
    double hh = 0.0, hl = 0.0, ll = 0.0, gg = 0.0, gl = 0.0, mm = 0.0;
    for (int i = 0; i < sp->m; i++) {
      const double dh = sp->ax[i] - sp->ax0[i], dlh = sp->lh[i] - sp->lh0[i];
      const double dg = sp->u0[i] - u[i], dl = sp->l[i] - sp->l0[i];
      hh += dh * dh;
      hl += dh * dlh;
      ll += dlh * dlh;
      gg += dg * dg;
      gl += dg * dl;
      mm += dl * dl;
    }
    const double alpha = gfc3d_admm_spectral_step(hh, hl, ll);
    const double beta = gfc3d_admm_spectral_step(gg, gl, mm);
    const int alpha_ok = alpha > 0.0 && hl > sp->correlation * sqrt(hh * ll);
    const int beta_ok = beta > 0.0 && gl > sp->correlation * sqrt(gg * mm);
    double r = rho;
    if (alpha_ok && beta_ok)
      r = sqrt(alpha * beta);
    else if (alpha_ok)
      r = alpha;
    else if (beta_ok)
      r = beta;
    if (isfinite(r) && r > 0.0) {
      r = fmin(fmax(r, rho / sp->max_factor), rho * sp->max_factor);
      if (fabs(r / rho - 1.0) > 0.2) new_rho = r;
    }
    sp->estimates++;
    if (new_rho != rho) sp->changes++;
    numerics_printf_verbose(2,
                            "gfc3d_admm. spectral rho: alpha %.2e (%d), beta %.2e (%d): "
                            "rho %.2e -> %.2e",
                            alpha, alpha_ok, beta, beta_ok, rho, new_rho);
    sample = 1;
  }
  if (sample) {
    sp->last = iter;
    NV_copy(sp->m, sp->ax, sp->ax0);
    NV_copy(sp->m, sp->lh, sp->lh0);
    NV_copy(sp->m, sp->l, sp->l0);
    NV_copy(sp->m, u, sp->u0);
  }
  return new_rho;
}

/* Anderson acceleration (type II, safeguarded; Walker and Ni 2011, Zhang, O'Donoghue and Boyd
   2020) of the ADMM fixed-point map x = (û, r̂/rho) -> T(x) = (u, r/rho),
   docs/devel/GLOBAL_FRICTION_CONTACT.md#admm. With the differences ΔF, ΔG of the last values
   of f = T(x) and g = f - x (memory k), the next point is f - ΔF γ, γ the least-squares
   solution of ΔG γ = g (Gram matrix ΔG^T ΔG, updated by one row per iteration, regularized by
   1e-10 its trace). An Anderson point whose residual |g| exceeds the residual of the point it
   was computed from is rejected: the plain point f of that iteration is taken, the memory
   emptied, and `cooldown` plain iterations follow. */
typedef struct {
  int dim;      /* 2 m */
  int memory;   /* k */
  int count;    /* stored differences */
  int head;     /* next slot of the ring buffer */
  int has_prev; /* f_prev, g_prev hold the previous point */
  int pending;  /* the current point is an Anderson point */
  int cooldown, cooldown_left;
  double* dF;      /* memory columns of size dim */
  double* dG;      /* memory columns of size dim */
  double* gram;    /* memory x memory, gram[i * memory + j] = dG_i . dG_j */
  double* f_prev;  /* dim */
  double* g_prev;  /* dim */
  double* f_plain; /* plain point of the iteration that produced the Anderson point */
  double* f;       /* dim */
  double* x;       /* dim */
  double* g;       /* dim */
  double* A;       /* memory x memory */
  double* rhs;     /* memory */
  double* gamma;   /* memory */
  double norm_g_ref;
  int steps, rejected;
} gfc3d_admm_anderson;

static void gfc3d_admm_anderson_free(gfc3d_admm_anderson* aa) {
  if (!aa) return;
  free(aa->dF);
  free(aa->dG);
  free(aa->gram);
  free(aa->f_prev);
  free(aa->g_prev);
  free(aa->f_plain);
  free(aa->f);
  free(aa->x);
  free(aa->g);
  free(aa->A);
  free(aa->rhs);
  free(aa->gamma);
  free(aa);
}

static gfc3d_admm_anderson* gfc3d_admm_anderson_new(int dim, int memory, int cooldown) {
  gfc3d_admm_anderson* aa = (gfc3d_admm_anderson*)calloc(1, sizeof(gfc3d_admm_anderson));
  if (!aa) return NULL;
  aa->dim = dim;
  aa->memory = memory < 1 ? 1 : memory;
  aa->cooldown = cooldown < 0 ? 0 : cooldown;
  const size_t sd = (size_t)dim, sk = (size_t)aa->memory;
  aa->dF = (double*)malloc(sizeof(double) * sd * sk);
  aa->dG = (double*)malloc(sizeof(double) * sd * sk);
  aa->gram = (double*)malloc(sizeof(double) * sk * sk);
  aa->f_prev = (double*)malloc(sizeof(double) * sd);
  aa->g_prev = (double*)malloc(sizeof(double) * sd);
  aa->f_plain = (double*)malloc(sizeof(double) * sd);
  aa->f = (double*)malloc(sizeof(double) * sd);
  aa->x = (double*)malloc(sizeof(double) * sd);
  aa->g = (double*)malloc(sizeof(double) * sd);
  aa->A = (double*)malloc(sizeof(double) * sk * sk);
  aa->rhs = (double*)malloc(sizeof(double) * sk);
  aa->gamma = (double*)malloc(sizeof(double) * sk);
  if (!aa->dF || !aa->dG || !aa->gram || !aa->f_prev || !aa->g_prev || !aa->f_plain ||
      !aa->f || !aa->x || !aa->g || !aa->A || !aa->rhs || !aa->gamma) {
    gfc3d_admm_anderson_free(aa);
    return NULL;
  }
  return aa;
}

/* empty the memory (change of rho: the map changes, and r/rho is rescaled) */
static void gfc3d_admm_anderson_reset(gfc3d_admm_anderson* aa) {
  aa->count = 0;
  aa->head = 0;
  aa->has_prev = 0;
  aa->pending = 0;
}

/* (A + 1e-10 tr(A) I) y = b, k x k, Gaussian elimination with partial pivoting (A, b
   overwritten); 0 on success */
static int gfc3d_admm_anderson_solve(int k, double* A, double* b, double* y) {
  double trace = 0.0;
  for (int i = 0; i < k; i++) trace += A[i * k + i];
  for (int i = 0; i < k; i++) A[i * k + i] += 1e-10 * (trace > 0.0 ? trace : 1.0);
  for (int c = 0; c < k; c++) {
    int p = c;
    for (int r = c + 1; r < k; r++)
      if (fabs(A[r * k + c]) > fabs(A[p * k + c])) p = r;
    if (!(fabs(A[p * k + c]) > 0.0)) return 1;
    if (p != c) {
      for (int j = 0; j < k; j++) {
        const double tmp = A[c * k + j];
        A[c * k + j] = A[p * k + j];
        A[p * k + j] = tmp;
      }
      const double tmp = b[c];
      b[c] = b[p];
      b[p] = tmp;
    }
    for (int r = c + 1; r < k; r++) {
      const double l = A[r * k + c] / A[c * k + c];
      for (int j = c; j < k; j++) A[r * k + j] -= l * A[c * k + j];
      b[r] -= l * b[c];
    }
  }
  for (int r = k - 1; r >= 0; r--) {
    double v = b[r];
    for (int j = r + 1; j < k; j++) v -= A[r * k + j] * y[j];
    y[r] = v / A[r * k + r];
    if (!isfinite(y[r])) return 1;
  }
  return 0;
}

/* aa->x: the point of this iteration, aa->f = T(aa->x); returns the next point in aa->x */
static void gfc3d_admm_anderson_step(gfc3d_admm_anderson* aa) {
  const int n = aa->dim;
  double* f = aa->f;
  double* x = aa->x;
  double* g = aa->g;
  for (int i = 0; i < n; i++) g[i] = f[i] - x[i];
  const double norm_g = cblas_dnrm2(n, g, 1);
  if (aa->pending && norm_g > aa->norm_g_ref) {
    /* rejected: the plain point of the previous iteration */
    aa->rejected++;
    cblas_dcopy(n, aa->f_plain, 1, x, 1);
    gfc3d_admm_anderson_reset(aa);
    aa->cooldown_left = aa->cooldown;
    return;
  }
  if (aa->has_prev) {
    const int h = aa->head;
    double* dg = aa->dG + (size_t)h * (size_t)n;
    double* df = aa->dF + (size_t)h * (size_t)n;
    for (int i = 0; i < n; i++) {
      dg[i] = g[i] - aa->g_prev[i];
      df[i] = f[i] - aa->f_prev[i];
    }
    if (aa->count < aa->memory) aa->count++;
    for (int j = 0; j < aa->count; j++) {
      const double d = cblas_ddot(n, dg, 1, aa->dG + (size_t)j * (size_t)n, 1);
      aa->gram[h * aa->memory + j] = d;
      aa->gram[j * aa->memory + h] = d;
    }
    aa->head = (h + 1) % aa->memory;
  }
  cblas_dcopy(n, g, 1, aa->g_prev, 1);
  cblas_dcopy(n, f, 1, aa->f_prev, 1);
  aa->has_prev = 1;
  aa->norm_g_ref = norm_g;
  const int k = aa->count;
  int plain = k == 0 || aa->cooldown_left > 0;
  if (aa->cooldown_left > 0) aa->cooldown_left--;
  if (!plain) {
    for (int i = 0; i < k; i++) {
      for (int j = 0; j < k; j++) aa->A[i * k + j] = aa->gram[i * aa->memory + j];
      aa->rhs[i] = cblas_ddot(n, aa->dG + (size_t)i * (size_t)n, 1, g, 1);
    }
    plain = gfc3d_admm_anderson_solve(k, aa->A, aa->rhs, aa->gamma);
  }
  cblas_dcopy(n, f, 1, x, 1);
  if (plain) {
    aa->pending = 0;
    return;
  }
  for (int j = 0; j < k; j++)
    cblas_daxpy(n, -aa->gamma[j], aa->dF + (size_t)j * (size_t)n, 1, x, 1);
  cblas_dcopy(n, f, 1, aa->f_plain, 1);
  aa->pending = 1;
  aa->steps++;
}

void gfc3d_ADMM(GlobalFrictionContactProblem* restrict problem_original,
                double* restrict reaction, double* restrict velocity,
                double* restrict globalVelocity, int* restrict info,
                SolverOptions* restrict options) {
  /* verbose=1; */

  int* iparam = options->iparam;
  double* dparam = options->dparam;
  int nc = problem_original->numberOfContacts;
  int n = problem_original->M->size0;
  int m = 3 * nc;

  /**************************************************************************/
  /* Balancing                        ***************************************/
  /**************************************************************************/

  GlobalFrictionContactProblem* problem = gfc3d_balancing_problem(problem_original, options);
  gfc3d_balancing_go_to_balanced_variables(problem, options, reaction, velocity,
                                           globalVelocity);
  GlobalFrictionContactProblem* original_problem = NULL;
  if (iparam[SICONOS_FRICTION_3D_IPARAM_RESCALING] > 0) {
    GlobalFrictionContactProblem_balancing_data* data =
        (GlobalFrictionContactProblem_balancing_data*)problem->env;
    original_problem = data->original_problem;
    assert(original_problem);
    original_problem->norm_b = NV_nrm2(m, original_problem->b);
    original_problem->norm_q = NV_nrm2(n, original_problem->q);
  }

  double* q = problem->q;
  double* b = problem->b;
  double* mu = problem->mu;

  NumericsMatrix* M_original = problem->M;
  NumericsMatrix* H_original = problem->H;

  /**************************************************************************/
  /* Change storage                        **********************************/
  /**************************************************************************/

  if (iparam[SICONOS_FRICTION_3D_IPARAM_SPARSE_STORAGE] ==
      SICONOS_FRICTION_3D_FORCED_SPARSE_STORAGE) {
    if (problem->M->storageType == NM_SPARSE_BLOCK) {
      DEBUG_PRINT("Force a copy to sparse storage type\n");
      problem->M = NM_copy_to_sparse(M_original, DBL_EPSILON);
    }

    if (problem->H->storageType == NM_SPARSE_BLOCK) {
      DEBUG_PRINT("Force a copy to sparse storage type\n");
      problem->H = NM_copy_to_sparse(H_original, DBL_EPSILON);
    }
  }

  /**************************************************************************/
  /***************** Strategies for dealing with symmetry *******************/
  /**************************************************************************/

  DEBUG_PRINT("Strategies for dealing with symmetry \n");

  LinearSolverPtr linear_solver;
  NumericsMatrix* Msym = NULL;

  if (options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_SYMMETRY] ==
          SICONOS_FRICTION_3D_ADMM_CHECK_SYMMETRY ||
      options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_SYMMETRY] ==
          SICONOS_FRICTION_3D_ADMM_FORCED_ASYMMETRY) {
    *info = numerics_error("gfc3d_admm",
                           "iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_SYMMETRY] = %i is not "
                           "implemented\n only the forced symmetry is implemented",
                           options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_SYMMETRY]);
  } else if (options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_SYMMETRY] ==
             SICONOS_FRICTION_3D_ADMM_FORCED_SYMMETRY) {
    /* The symmetric version of the algorithm is used even if
     *  the system is not symmetric using the LU solver */
    if (verbose >= 1 && problem->M->size0 < 100) {
      if (!(NM_is_symmetric(problem->M))) {
        double d = NM_symmetry_discrepancy(problem->M);
        numerics_printf_verbose(1,
                                "gfc3d_admm ---- GFC3D - ADMM - M is not symmetric (%e) but "
                                "gfc3d_admm_symmetric  \nis called with LU solver",
                                d);
      }
    }
    linear_solver = &NM_LU_solve;
  } else if (options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_SYMMETRY] ==
             SICONOS_FRICTION_3D_ADMM_SYMMETRIZE) {
    /* The symmetric version of the algorithm is used and the matrix
     *is systematically symmetrized*/
    NumericsMatrix* MT = NM_transpose(problem->M);
    Msym = NM_add(1 / 2., problem->M, 1 / 2., MT);
    // NM_display(Msym);
    // getchar();
    problem->M = Msym;
    MT = NM_free(MT);
    linear_solver = &NM_Cholesky_solve;
  } else if (options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_SYMMETRY] ==
             SICONOS_FRICTION_3D_ADMM_ASSUME_SYMMETRY) {
    /* The symmetric version of the algorithm is used and we assume
     *  that the data are symmetric */
    linear_solver = &NM_Cholesky_solve;
  } else
    *info = numerics_error(
        "gfc3d_admm",
        "iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_SYMMETRY] = %i is not implemented",
        options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_SYMMETRY]);

  assert((int)problem->H->size1 == problem->numberOfContacts * problem->dimension);
  /* matrices of the iterations (sparse copies, symmetrized M); the error uses the user's */
  NumericsMatrix* M_loop = problem->M;
  NumericsMatrix* H_loop = problem->H;

  /**************************************************************************/
  /***************** Rescling cone    ******************* *******************/
  /**************************************************************************/

  /* Rescaling of the cones (SICONOS_FRICTION_3D_RESCALING_CONE_YES) is not available: the
     former implementation freed the scaling matrix before using it and discarded the rescaled
     H. The option is ignored. */
  if (options->iparam[SICONOS_FRICTION_3D_IPARAM_RESCALING_CONE] ==
      SICONOS_FRICTION_3D_RESCALING_CONE_YES) {
    numerics_warning("gfc3d_admm", "the rescaling of the cones is not implemented: ignored");
  }

  /* storage for W = M + rho H H^T */

  NumericsMatrix* W = NM_create(NM_SPARSE, n, n);
  NM_triplet_alloc(W, n);
  W->sparse->origin = NSM_TRIPLET;

  /* Maximum number of iterations */
  int itermax = iparam[SICONOS_IPARAM_MAX_ITER];
  /* Tolerance */
  double tolerance = dparam[SICONOS_DPARAM_TOL];

  /* Check for trivial case */
  *info = gfc3d_checkTrivialCaseGlobal(n, q, velocity, reaction, globalVelocity, options);

  /* Solver initialization continues below */

  double norm_q = NV_nrm2(n, q);
  problem->norm_q = norm_q;
  double norm_b = NV_nrm2(m, b);
  problem->norm_b = norm_b;

  int internal_allocation = 0;
  if (!(Gfc3d_ADDM_data*)options->solverData || !options->dWork ||
      options->dWorkSize < (size_t)(m + n)) {
    gfc3d_ADMM_init(problem, options);
    internal_allocation = 1;
  }

  NumericsMatrix* H_full = NM_create(NM_SPARSE, n, m);
  NM_triplet_alloc(H_full, n);
  H_full->sparse->origin = NSM_TRIPLET;

  // getchar();
  int is_rho_variable = 0;
  double rho = gfc3d_admm_select_rho(problem, &is_rho_variable, options);
  if (rho <= DBL_EPSILON)
    *info =
        numerics_error("gfc3d_ADMM", "dparam[SICONOS_FRICTION_3D_ADMM_RHO] must be nonzero");

  double eta = dparam[SICONOS_FRICTION_3D_ADMM_RESTART_ETA];
  double br_tau = dparam[SICONOS_FRICTION_3D_ADMM_BALANCING_RESIDUAL_TAU];
  double br_phi = dparam[SICONOS_FRICTION_3D_ADMM_BALANCING_RESIDUAL_PHI];

  Gfc3d_ADDM_data* data = (Gfc3d_ADDM_data*)options->solverData;
  if (!data) *info = numerics_error("gfc3d_ADMM", "null options->solverData");

  double* normUT_work = NV_alloc(nc);

  double* v = globalVelocity;

  double* u = data->u;
  for (int k = 0; k < m; k++) u[k] = 0.0; /* start from u = 0, whatever a previous call left */
  double* u_k = data->u_k;
  double* u_hat = data->u_hat;

  double* reaction_k = data->reaction_k;
  double* reaction_hat = data->reaction_hat;

  double* tmp_m = options->dWork;
  double* tmp_n = &options->dWork[m];

  int acceleration = options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_ACCELERATION];

  double rho_k = 0.0, rho_ratio = 0.0;
  double e_k = INFINITY, e, alpha, r, s, residual, r_scaled, s_scaled;
  double norm_b_full = 0.0;
  double tau, tau_k = 1.0;

  int has_rho_changed = 1;

  int with_full_Jacobian = options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_FULL_H];
  int has_full_H_changed = 1;

  double* b_full = data->b_full;

  double* sliding_direction = data->sliding_direction;
  double* sliding_direction_old = data->sliding_direction_old;
  double* u_old = data->u_old;
  if (with_full_Jacobian) NV_copy(m, u, u_old);

  NumericsMatrix* M = problem->M;
  NumericsMatrix* H = problem->H;
  NumericsMatrix* Htrans = NM_transpose(problem->H);
  CSparseMatrix* HHt = NULL; /* H H^T: mesh-like test and Cholesky of M + rho H H^T */
#ifdef SICONOS_HAS_CHOLMOD
  /* Cholesky of W = M + rho H H^T by CHOLMOD when M is symmetric
   * (gfc3d_admm_cholmod_factorize)
   */
  NM_CHOLMOD_WS* w_chol = NULL; /* the factors of M + rho H H^T, in the cache */
  gfc3d_admm_factorization_cache factor_cache = {0}; /* capacity 0: no Cholesky */
#endif
  /* rho update (SICONOS_FRICTION_3D_ADMM_RHO_UPDATE): changes allowed every rho_interval
     iterations, sqrt rule on mesh-like problems */
  const int rho_update_cost = options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_RHO_UPDATE] ==
                              SICONOS_FRICTION_3D_ADMM_RHO_UPDATE_FACTORIZATION_COST;
  /* mesh_like: nnz(M + H H^T) <= 2 nnz(M) and M not block diagonal with small blocks (FEM,
     the test of the IPM AUTO factorization, gfc3d_ipm_mesh_like);
     sqrt_rule: the sqrt rule of the rho update, on mesh-like problems factorized by CHOLMOD */
  int rho_interval = 1, rho_last_change = 0, mesh_like = 0, sqrt_rule = 0;
  if (!with_full_Jacobian && M->storageType == NM_SPARSE && H->storageType == NM_SPARSE) {
    CSparseMatrix* Hc = NM_csc(H);
    CSparseMatrix* Ht = Hc ? cs_transpose(Hc, 1) : NULL;
    HHt = Ht ? cs_multiply(Hc, Ht) : NULL;
    if (Ht) cs_spfree(Ht);
    if (HHt) {
      CSparseMatrix* K = cs_add(NM_csc(M), HHt, 1.0, 1.0);
      mesh_like =
          K && K->p[K->n] <= 2 * NM_csc(M)->p[NM_csc(M)->n] && !gfc3d_rigid_bodies_mass(M);
      if (K) cs_spfree(K);
    }
#ifdef SICONOS_HAS_CHOLMOD
    if (HHt && CSparseMatrix_is_symmetric(NM_csc(M), 1e-12)) {
      sqrt_rule = mesh_like;
      const int capacity = iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_FACTORIZATION_CACHE];
      factor_cache.capacity = capacity < 1 ? 1
                                           : (capacity > GFC3D_ADMM_FACTORIZATION_CACHE_MAX
                                                  ? GFC3D_ADMM_FACTORIZATION_CACHE_MAX
                                                  : capacity);
    }
#endif
  }

  /* initial rho AUTO: from the Delassus matrix on mesh-like problems (where the given 0.1 is
     far from the values reached by the residual balancing: 3 times faster on the LMA block),
     given otherwise (rigid bodies: the Delassus value was slower,
     docs/devel/GLOBAL_FRICTION_CONTACT.md#admm) */
  if (mesh_like && options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_INITIAL_RHO] ==
                       SICONOS_FRICTION_3D_ADMM_INITIAL_RHO_AUTO) {
    const double g = gfc3d_admm_delassus_rho(problem);
    if (g > 0.0) rho = dparam[SICONOS_FRICTION_3D_ADMM_RHO_DELASSUS_FACTOR] * g;
  }
  numerics_printf_verbose(1, "---- GFC3D - ADMM - initial rho = %e (mesh-like %d)", rho,
                          mesh_like);

  /* Anderson acceleration: no cooldown on mesh-like problems (a linear tail, where Anderson
     gains most), 20 plain iterations after a rejection otherwise (rigid bodies: the contact
     status keeps changing, and without cooldown Anderson stagnated) */
  /* AUTO: Anderson on mesh-like problems, Nesterov with restart otherwise (rigid bodies:
     Anderson was slower on Spheres and lost a problem of Spheres1mmScaled) */
  if (acceleration == SICONOS_FRICTION_3D_ADMM_ACCELERATION_AUTO)
    acceleration = mesh_like ? SICONOS_FRICTION_3D_ADMM_ANDERSON
                             : SICONOS_FRICTION_3D_ADMM_ACCELERATION_AND_RESTART;
  /* residuals compared by the residual balancing: scaled (r / max(|u|, |H^T v|, |b|) against
     s / |rho H r|) or not; AUTO: scaled on rigid bodies, where the unscaled residuals carry
     the units of v and r and balanced 1 to 2 decades away from the fast rho (Spheres1mm),
     unscaled on mesh-like problems (sqrt(r/s) rule, tuned with them) */
  const int scaled_balancing =
      options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_RHO_STRATEGY] ==
          SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY_SCALED_RESIDUAL_BALANCING ||
      (options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_RHO_STRATEGY] ==
           SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY_AUTO &&
       !mesh_like);
  gfc3d_admm_spectral* spectral = NULL;
  if (options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_RHO_STRATEGY] ==
      SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY_SPECTRAL) {
    spectral = gfc3d_admm_spectral_new(
        m, options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_SPECTRAL_PERIOD],
        dparam[SICONOS_FRICTION_3D_ADMM_SPECTRAL_CORRELATION],
        dparam[SICONOS_FRICTION_3D_ADMM_SPECTRAL_MAX_FACTOR]);
    if (!spectral)
      numerics_warning("gfc3d_ADMM", "spectral rho: no memory, rho kept constant");
  }
  gfc3d_admm_anderson* anderson = NULL;
  if (acceleration == SICONOS_FRICTION_3D_ADMM_ANDERSON) {
    int cooldown = iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_ANDERSON_COOLDOWN];
    if (cooldown < 0) cooldown = mesh_like ? 0 : 20;
    anderson = gfc3d_admm_anderson_new(
        2 * m, iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_ANDERSON_MEMORY], cooldown);
    if (!anderson) *info = numerics_error("gfc3d_ADMM", "Anderson workspace: bad alloc");
  }
  rho_k = rho;
  const double rho_0 = rho; /* origin of the grid of rho of the factorization cache */
  (void)rho_0;

  NV_scal(m, 1.0 / rho, reaction);

  NV_copy(m, reaction, reaction_k);
  NV_copy(m, u, u_k);

  NV_copy(m, reaction, reaction_hat);
  NV_copy(m, u, u_hat);

  int update_b = 1;  // this flag should be removed.

  ComputeErrorGlobalPtr computeError = NULL;

  if (options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_UPDATE_S] ==
      SICONOS_FRICTION_3D_ADMM_UPDATE_S_YES) {
    computeError = &gfc3d_compute_error;
  } else {
    computeError = &gfc3d_compute_error_convex;
  }

  /* double * normUT_old  = NV_alloc(nc); */
  /* double * normUT_current  = NV_alloc(nc); */
  /* double delta_normUT =0.0; */
  /* projection. loop through the contact points */
  /* for (int contact = 0 ; contact < nc ; ++contact) */
  /* { */
  /*   problem->mu[contact]=0.6; */
  /* } */

  gfc3d_print_problem_info(problem, options);

  int iter = 0;      /* Current iteration number */
  double error = 1.; /* Current error */
  int hasNotConverged = 1;
  assert(rho > 0);
  /**************************************************************************/
  /***********************************************  ADMM iterations *********/
  /**************************************************************************/
  numerics_printf_verbose(1,
                          "| iter | rho       | full (e)  | primal r. | eps_primal|  dual r.  "
                          "| eps_dual  |   error   | tolerance |");
  numerics_printf_verbose(1,
                          "-------------------------------------------------------------------"
                          "-------------------------------------");

  while ((iter < itermax) && (hasNotConverged > 0)) {
    ++iter;
    /********************/
    /*  0 - Compute b   */
    /********************/
    gfc3d_admm_compute_full_b(nc, u, mu, b, b_full, options, update_b, normUT_work);

    /********************/
    /*  1 - Compute v */
    /********************/
    if (with_full_Jacobian || has_rho_changed) {
      if (with_full_Jacobian) {
        /* for (int contact = 0 ; contact < nc ; ++contact) */
        /* { */
        /*   int pos = contact * 3; */
        /*   normUT_old[contact] = sqrt(u_old[pos + 1] * u_old[pos + 1] + u_old[pos + 2] *
         * u_old[pos + 2]); */
        /*   normUT_current[contact] = sqrt(u[pos + 1] * u[pos + 1] + u[pos + 2] * u[pos + 2]);
         */
        /* } */
        /* NV_axpy(nc, -1.0, normUT_current, normUT_old); */
        /* delta_normUT = NV_nrm2(nc, normUT_old); */
        /* printf("delta_normUT = %8.4e\n", delta_normUT); */
        /* printf("normUT = %8.4e\n", NV_nrm2(nc, normUT_current)); */

        /* test if we need to update H_full */
        compute_sliding_direction(nc, u, sliding_direction, normUT_work);
        compute_sliding_direction(nc, u_old, sliding_direction_old, normUT_work);
        NV_axpy(2 * nc, -1.0, sliding_direction, sliding_direction_old);
        double delta_sliding_direction = NV_nrm2(2 * nc, sliding_direction_old);
        /* printf("delta_sliding_direction = %8.4e\n", delta_sliding_direction); */
        /* printf("norm_sliding_direction = %8.4e\n", NV_nrm2(2*nc, sliding_direction));
         */

        double criteria = 0.0;
        if (NV_nrm2(2 * nc, sliding_direction) > DBL_EPSILON)
          criteria = fabs(delta_sliding_direction) / NV_nrm2(2 * nc, sliding_direction);

        if (criteria > 1e-01) {
          /* printf("Recompute H_full\n"); */
          gfc3d_admm_compute_full_h(nc, u, mu, H, H_full, normUT_work);
          NV_copy(3 * nc, u, u_old);
          has_full_H_changed = 1;
        } else {
          has_full_H_changed = 0;
        }
        if (has_full_H_changed || has_rho_changed) {
          NM_free(W);
          W = NM_copy(M);
          NM_unpreserve(W);
          CHECK_RETURN(NM_gemm(rho, H_full, Htrans, 1.0, W) == NUMERICS_OK);
        }
      }
#ifdef SICONOS_HAS_CHOLMOD
      else if (factor_cache.capacity > 0 &&
               (w_chol = gfc3d_admm_factorization_cache_get(&factor_cache, M, HHt, rho))) {
        /* W = M + rho H H^T factorized by CHOLMOD, W itself not formed. Interval between two
           changes of rho: a fraction of the factorization cost, in iterations (an iteration:
           a solve 4 nnz(L), two products by H, the projections) */
        double fl, lnz;
        if (rho_update_cost && !NM_CHOLMOD_cost(w_chol, &fl, &lnz)) {
          const double per_iteration = 4.0 * lnz + 4.0 * (double)NM_nnz(H) + 20.0 * (double)m;
          const double k = ceil(dparam[SICONOS_FRICTION_3D_ADMM_RHO_UPDATE_COST_FRACTION] *
                                fl / per_iteration);
          rho_interval = k >= 1.0 ? (k < 1e6 ? (int)k : 1000000) : 1;
          numerics_printf_verbose(2, "gfc3d_admm. rho may change every %d iterations",
                                  rho_interval);
        }
      }
#endif
      else {
        NM_free(W);
        W = NM_copy(M);
        NM_unpreserve(W); /* if not unpreserve, the follwing operations are
                             not made on the destructible pointer */
        CHECK_RETURN(NM_gemm(rho, H, Htrans, 1.0, W) == NUMERICS_OK);
      }
      DEBUG_PRINT("M + rho H H^T: ");
      DEBUG_EXPR(NM_display(W));
    }

    /* compute the rhs */
    /* q --> v */
    NV_copy(n, q, v);

    /* q +  rho H*( u -b + reaction_k) --> v */
    NV_copy(m, u_hat, tmp_m);
    gfc3d_admm_compute_full_b(nc, u_hat, mu, b, b_full, options, update_b, normUT_work);
    NV_axpy(m, -1.0, b_full, tmp_m);
    if (with_full_Jacobian) {
      NM_gemv(rho, H_full, tmp_m, 1.0, v);
      NM_gemv(rho, H, reaction_hat, 1.0, v);
    } else {
      NV_axpy(m, 1.0, reaction_hat, tmp_m);
      NM_gemv(rho, H, tmp_m, 1.0, v);
    }

    /* Linear system solver */
    /* NV_copy(n, w_k, v); */
    if (with_full_Jacobian) {
      /* W destroyed */
      // NM_gesv_expert(W,v,NM_KEEP_FACTORS);
      NM_LU_solve(W, v, 1);
    }
#ifdef SICONOS_HAS_CHOLMOD
    else if (w_chol) {
      NM_CHOLMOD_solve(w_chol, v);
    }
#endif
    else {
      linear_solver(W, v, 1);
    }

    /********************/
    /*  2 - Compute u */
    /********************/

    /* H^T v_k - reaction_k + b */
    gfc3d_admm_compute_full_b(nc, u, mu, b, b_full, options, 0, normUT_work);

    /* H^T v is computed once, in reaction, and used again below for the residual */
    NM_gemv(1.0, Htrans, v, 0.0, reaction);
    NV_copy(m, b_full, u);
    NV_axpy(m, -1.0, reaction_hat, u);
    NV_axpy(m, 1.0, reaction, u);

    DEBUG_PRINT("before projection");
    DEBUG_EXPR(NV_display(u, m));

    /* projection. loop through the contact points */
    for (int contact = 0; contact < nc; ++contact) {
      int pos = contact * 3;
      soc_dual_projection_3d(&u[pos], mu[contact]);
    }

    double norm_u = NV_nrm2(m, u);
    DEBUG_EXPR(NV_display(u, m));

    /*************************/
    /*  3 - Compute reaction */
    /*************************/

    /* - H^T v_k + u_k -b_full ->  reaction (We use reaction for storing the residual for a
     * while) */
    NV_scal(m, -1.0, reaction); /* - H^T v, computed above */
    double norm_HTv = NV_nrm2(m, reaction);

    gfc3d_admm_compute_full_b(nc, u, mu, b, b_full, options, 0, normUT_work);
    norm_b_full = NV_nrm2(m, b_full);

    NV_axpy(m, -1.0, b_full, reaction);
    NV_axpy(m, 1.0, u, reaction);

    /* compute primal residual */
    r = NV_nrm2(m, reaction); /* norm of the residual */

    /* compute the actual reaction */
    /* reaction_hat -  A v_k + u_k -b_full ->  reaction */
    NV_axpy(m, 1.0, reaction_hat, reaction);
    if (spectral) gfc3d_admm_spectral_record(spectral, rho, reaction, reaction_hat, u, u_hat);

    /* norm_rhoHr = |rho H reaction| only scales the dual tolerance: when the primal test
       fails, the stopping test fails whatever its value, and the product is skipped
       (needed also by the scaled residual balancing and the verbose output) */
    const double scaling_error_primal = fmax(norm_u, (fmax(norm_HTv, norm_b_full))) + sqrt(m);
    double norm_rhoHr = 0.0;
    if (r <= tolerance * scaling_error_primal || verbose >= 2 || scaled_balancing) {
      NM_gemv(1.0 * rho, H, reaction, 0.0, tmp_n);
      norm_rhoHr = NV_nrm2(n, tmp_n);
    }

    /*********************************/
    /*  3 - Acceleration and restart */
    /*********************************/

    DEBUG_EXPR(NV_display(u_hat, m));
    DEBUG_EXPR(NV_display(u, m));

    /* Compute dual residual */
    NV_copy(m, u_hat, tmp_m);
    NV_axpy(m, -1.0, u, tmp_m);

    /* NV_scal(n, 0.0, tmp_n); */
    double s_restart = rho * NV_nrm2(m, tmp_m);

    NM_gemv(1.0 * rho, H, tmp_m, 0.0, tmp_n);
    s = NV_nrm2(n, tmp_n);

    /* NV_copy(m, u_k, tmp_m); */
    /* NV_axpy(m, -1.0, u, tmp_m); */
    /* NV_scal(n, 0.0, tmp_n); */
    /* NM_gemv(1.0*rho, H, tmp_m, 1.0, tmp_n); */
    /* double s_k = NV_nrm2(n, tmp_n); */

    /*  Compute full residual for restart */
    e = r * r + s * s;
    e = r * r + s_restart * s_restart;

    DEBUG_PRINTF("residual e = %e \n", e);
    DEBUG_PRINTF("residual r = %e \n", r);
    DEBUG_PRINTF("residual s = %e \n", s);
    DEBUG_PRINTF("residual e_k = %e \n", e_k);
    /* DEBUG_PRINTF("residual s_k = %e \n", s_k); */
    DEBUG_PRINTF("eta  = %e \n", eta);
    if (acceleration == SICONOS_FRICTION_3D_ADMM_ANDERSON && anderson) {
      cblas_dcopy(m, u, 1, anderson->f, 1);
      cblas_dcopy(m, reaction, 1, anderson->f + m, 1);
      cblas_dcopy(m, u_hat, 1, anderson->x, 1);
      cblas_dcopy(m, reaction_hat, 1, anderson->x + m, 1);
      gfc3d_admm_anderson_step(anderson);
      cblas_dcopy(m, anderson->x, 1, u_hat, 1);
      cblas_dcopy(m, anderson->x + m, 1, reaction_hat, 1);
    } else if (acceleration == SICONOS_FRICTION_3D_ADMM_ACCELERATION ||
               acceleration == SICONOS_FRICTION_3D_ADMM_ACCELERATION_AND_RESTART) {
      if (e < eta * e_k) {
        tau = 0.5 * (1 + sqrt(1.0 + 4.0 * tau_k * tau_k));
        alpha = (tau_k - 1.0) / tau;

        NV_copy(m, u, u_hat);
        NV_scal(m, 1 + alpha, u_hat);
        NV_axpy(m, -alpha, u_k, u_hat);
        DEBUG_EXPR(NV_display(u_hat, m));

        NV_copy(m, reaction, reaction_hat);
        NV_scal(m, 1 + alpha, reaction_hat);
        NV_axpy(m, -alpha, reaction_k, reaction_hat);
        DEBUG_EXPR(NV_display(reaction_hat, m));
        DEBUG_PRINTF("Accelerate tau  = %e, \t tau_k  = %e \t alpha  = %e   \n", tau, tau_k,
                     alpha);
        numerics_printf_verbose(2, "Accelerate :tau  = %e, \t tau_k  = %e, \t alpha  = %e ",
                                tau, tau_k, alpha);
        tau_k = tau;
        e_k = e;
      } else {
        tau_k = 1.0;
        e_k = e_k / eta;
        /* e_k=e; */
        DEBUG_PRINTF("Restart tau_k  = %e \n", tau_k);
        numerics_printf_verbose(2, "Restart tau_k  = %e, e = %e\t, e_k = %e, e/e_k = %e\t",
                                tau_k, e, e_k, e / e_k);
        NV_copy(m, reaction_k, reaction_hat);
        NV_copy(m, u_k, u_hat);
      }
    } else if (acceleration == SICONOS_FRICTION_3D_ADMM_NO_ACCELERATION) {
      /* plain ADMM: the next point is the new iterate (it was the previous one, (u_k, r_k),
         as in a restart, before 2026-12-14: two interleaved sequences, half the speed) */
      NV_copy(m, reaction, reaction_hat);
      NV_copy(m, u, u_hat);
    } else {
      *info = numerics_error(
          "gfc3d_admm",
          " options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_ACCELERATION] value is "
          "not recognized");
    }

    rho_k = rho;
    /* numerics_printf_verbose(2, "gfc3d_admm. residuals : r  = %e, \t  s = %e \t s_k = %e", r,
     * s, s_k); */
    numerics_printf_verbose(2, "gfc3d_admm. residuals : r  = %e, \t  s = %e ", r, s);
    numerics_printf_verbose(2,
                            "gfc3d_admm. scaling   : norm_u  = %e, \t norm_HTv  = %e, \t "
                            "norm_b = %e, norm_b_full = %e, norm_rhoHr = %e\t",
                            norm_u, norm_HTv, norm_b, norm_b_full, norm_rhoHr);
    if (scaled_balancing) {
      r_scaled = r / fmax(norm_u, (fmax(norm_HTv, norm_b_full)));
      s_scaled = s / (norm_rhoHr);
    } else {
      r_scaled = r;
      s_scaled = s;
    }
    numerics_printf_verbose(2,
                            "gfc3d_admm. scaled residuals : r_scaled  = %e, \t  s_scaled = %e",
                            r_scaled, s_scaled);

    if (spectral) {
      rho = gfc3d_admm_spectral_rho(spectral, iter, rho_update_cost ? rho_interval : 1, rho_k,
                                    u);
      has_rho_changed = rho != rho_k;
    } else if (!is_rho_variable) {
      has_rho_changed = 0;
    } else if (is_rho_variable && rho_update_cost && iter - rho_last_change < rho_interval) {
      has_rho_changed = 0;
    } else if (is_rho_variable && rho_update_cost && sqrt_rule) {
      /* rho <- rho sqrt(r/s), the value balancing r and s for a residual linear in rho; no
         update when r = 0 (every contact open with r = 0 from the start: the factor 0 made
         rho = 0, then NaN; the jump when s = 0 is kept, see GLOBAL_FRICTION_CONTACT.md#admm)
       */
      const double factor = sqrt(r_scaled / fmax(s_scaled, DBL_MIN));
      if (isfinite(factor) && factor > 0.0 && (factor > 5.0 || factor < 0.2)) {
        rho = rho_k * factor;
        has_rho_changed = 1;
      } else {
        has_rho_changed = 0;
      }
    } else if (is_rho_variable) {
      if (r_scaled > br_phi * s_scaled) {
        rho = br_tau * rho_k;
        has_rho_changed = 1;
      } else if (s_scaled > br_phi * r_scaled) {
        rho = rho_k / br_tau;
        has_rho_changed = 1;
      } else {
        /* keep the value of rho */
        has_rho_changed = 0;
      }
    } else {
      has_rho_changed = 0;
    }
#ifdef SICONOS_HAS_CHOLMOD
    /* factorization cache: rho on the grid rho_0 2^(k/2) (unchanged by the x/÷ 2 rule) */
    if (has_rho_changed && factor_cache.capacity > 1) {
      rho = rho_0 * pow(2.0, 0.5 * (double)lround(2.0 * log2(rho / rho_0)));
      if (rho == rho_k) has_rho_changed = 0;
    }
#endif
    if (has_rho_changed) rho_last_change = iter;
    if (has_rho_changed && anderson) gfc3d_admm_anderson_reset(anderson);
    numerics_printf_verbose(2, "gfc3d_admm. rho = %5.2e\t, rho_k = %5.2e\t ", rho, rho_k);
    rho_ratio = rho_k / rho;

    DEBUG_PRINTF("rho =%e\t,rho_k =%e \n", rho, rho_k);

    NV_scal(m, rho_ratio, reaction);
    NV_scal(m, rho_ratio, reaction_hat);

    /* Next step */
    NV_copy(m, reaction, reaction_k);
    NV_copy(m, u, u_k);

    /*********************************/
    /*  4 - Stopping criterium       */
    /*********************************/

    int stopping_criterion = 0;

    /* old version */
    residual = sqrt(e);
    /* if (fabs(norm_q) > DBL_EPSILON) */
    /*   residual /= norm_q; */
    /* if (residual < tolerance) */
    /*   stopping_criterion =1; */
    /* printf("norm_b_full =%e, fmax(norm_u,(fmax(norm_HTv, norm_b_full)))=%e\n", norm_b_full,
     * fmax(norm_u,(fmax(norm_HTv, norm_b_full)))); */
    /* printf(" =%e, fmax(norm_u,(fmax(norm_HTv, norm_b_full)))=%e\n", norm_b_full,
     * fmax(norm_u,(fmax(norm_HTv, norm_b_full)))); */

    double epsilon_primal = tolerance * scaling_error_primal;
    double scaling_error_dual = norm_rhoHr + sqrt(n);
    double epsilon_dual = tolerance * scaling_error_dual;

    if (r <= epsilon_primal && s <= epsilon_dual) stopping_criterion = 1;

    /* numerics_printf_verbose(1,"---- GFC3D - ADMM  - Iteration %i rho = %14.7e, full residual
     * (e) = %14.7e, tol = %14.7e", iter, rho, residual, tolerance); */
    /* numerics_printf_verbose(1,"---- GFC3D - ADMM  -                            primal
     * residual = %14.7e, epsilon_primal = %14.7e", r,  epsilon_primal); */
    /* numerics_printf_verbose(1,"---- GFC3D - ADMM  -                            dual residual
     * = %14.7e, epsilon_dual = %14.7e", s,  epsilon_dual); */
    numerics_printf_verbose(
        1, "|  %3i | %9.2e | %.3e | %.3e | %.3e | %.3e | %.3e | %.3e | %.3e |", iter, rho,
        residual, r, epsilon_primal, s, epsilon_primal, error, dparam[SICONOS_DPARAM_TOL]);

    int adapt_tolerance = 1;
    /* We check the full criterion at a given frequency */
    /* by forcing the stopping criterion at 1 but keeping the tolerance */
    if ((options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION_FREQUENCY] > 0) &&
        (iter % options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION_FREQUENCY] == 0)) {
      stopping_criterion = 1;
      adapt_tolerance = 0;
    }

    if (stopping_criterion) {
      /* check the full criterion */
      NV_scal(m, rho, reaction);

      /* the error is computed on a copy of u in velocity: the convex error reads u, the
         other one overwrites it with H^T v + b; the ADMM variable u is kept */
      NV_copy(m, u, velocity);
      if (iparam[SICONOS_FRICTION_3D_IPARAM_RESCALING] > 0) {
        gfc3d_balancing_back_to_original_variables(problem, options, reaction, velocity, v);
        (*computeError)(original_problem, reaction, velocity, v, tolerance, options,
                        original_problem->norm_q, original_problem->norm_b, &error);
      } else {
        problem->M = M_original; /* error on the user's matrices */
        problem->H = H_original;
        (*computeError)(problem, reaction, velocity, v, tolerance, options, norm_q, norm_b,
                        &error);
        problem->M = M_loop;
        problem->H = H_loop;
      }

      tmp_m = options->dWork; /* options->dWork may be reallocated by computeError */
      tmp_n = &options->dWork[m];

      numerics_printf_verbose(
          1, "---- GFC3D - ADMM  - Iteration %i rho = %14.7e \t full error = %14.7e", iter,
          rho, error);

      if (error < dparam[SICONOS_DPARAM_TOL]) {
        hasNotConverged = 0;
        numerics_printf_verbose(
            1, "---- GFC3D - ADMM  - Iteration %i rho = %14.7e \t full error = %14.7e", iter,
            rho, error);
      } else {
        numerics_printf_verbose(1,
                                "---- GFC3D - ADMM  - The tolerance on the  residual is not "
                                "sufficient to reach accuracy (error =  %14.7e)",
                                error);
        if (adapt_tolerance) {
          /* the relative residuals reached gave this error: aim at residuals smaller by
             tol / error (the former tolerance * tolerance / error collapsed to 1e-20 in two
             steps, and the residual test was then never met) */
          tolerance = fmax(r / scaling_error_primal, s / scaling_error_dual) *
                      dparam[SICONOS_DPARAM_TOL] / error;
          numerics_printf_verbose(
              1, "---- GFC3D - ADMM  - We reduce the tolerance on the residual to %14.7e",
              tolerance);
        } else {
          numerics_printf_verbose(
              1, "---- GFC3D - ADMM  - We keep the tolerance on the residual to %14.7e",
              tolerance);
        }

        NV_scal(m, 1.0 / rho, reaction);

        if (iparam[SICONOS_FRICTION_3D_IPARAM_RESCALING] > 0) {
          gfc3d_balancing_go_to_balanced_variables(problem, options, reaction, velocity, v);
        }
      }
      // getchar();
    }

    *info = hasNotConverged;
  }

  H_full = NM_free(H_full);

  if (iter == itermax && hasNotConverged) {
    /* not converged in the loop: reaction is still divided by rho (it is already scaled back
       when the last iteration converged) */
    NV_scal(m, rho, reaction);
    NV_copy(m, u, velocity);
    if (iparam[SICONOS_FRICTION_3D_IPARAM_RESCALING] > 0) {
      gfc3d_balancing_back_to_original_variables(problem, options, reaction, velocity, v);
      (*computeError)(original_problem, reaction, velocity, v, tolerance, options,
                      original_problem->norm_q, original_problem->norm_b, &error);
    } else {
      problem->M = M_original; /* error on the user's matrices */
      problem->H = H_original;
      (*computeError)(problem, reaction, velocity, v, tolerance, options, norm_q, norm_b,
                      &error);
      problem->M = M_loop;
      problem->H = H_loop;
    }
    if (error < dparam[SICONOS_DPARAM_TOL]) {
      *info = 0;
    }
    numerics_printf_verbose(
        1, "---- GFC3D - ADMM  - Iteration %i rho = %14.7e \t full error = %14.7e", iter, rho,
        error);
  }

  dparam[SICONOS_DPARAM_RESIDU] = error;
  iparam[SICONOS_IPARAM_ITER_DONE] = iter;

  /***** Free memory *****/
  /* restore the matrices of problem (the user's problem without balancing) before freeing the
     sparse copies and the symmetrized M */
  if (problem->M != M_original && problem->M != Msym) NM_free(problem->M);
  if (problem->H != H_original) NM_free(problem->H);
  problem->M = M_original;
  problem->H = H_original;
  if (Msym) Msym = NM_free(Msym);
  problem = gfc3d_balancing_free(problem, options);
  W = NM_free(W);
  Htrans = NM_free(Htrans);
#ifdef SICONOS_HAS_CHOLMOD
  numerics_printf_verbose(1, "---- GFC3D - ADMM - %d factorizations, %d reused",
                          factor_cache.factorizations, factor_cache.reuses);
  gfc3d_admm_factorization_cache_clear(&factor_cache);
#endif
  if (HHt) cs_spfree(HHt);
  if (anderson)
    numerics_printf_verbose(1, "---- GFC3D - ADMM - Anderson: %d steps, %d rejected",
                            anderson->steps, anderson->rejected);
  gfc3d_admm_anderson_free(anderson);
  if (spectral)
    numerics_printf_verbose(1, "---- GFC3D - ADMM - spectral rho: %d estimates, %d changes",
                            spectral->estimates, spectral->changes);
  gfc3d_admm_spectral_free(spectral);
  free(normUT_work);

  if (internal_allocation) {
    gfc3d_ADMM_free(problem, options);
  }
}

void gfc3d_alternating_direction_method_of_multipliers_set_default(SolverOptions* options) {
  options->iparam[SICONOS_IPARAM_MAX_ITER] = 20000;

  options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION_FREQUENCY] = 50;

  /* Anderson on mesh-like problems, Nesterov with restart otherwise (since 2026-12-14;
     ACCELERATION_AND_RESTART before) */
  options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_ACCELERATION] =
      SICONOS_FRICTION_3D_ADMM_ACCELERATION_AUTO;
  options->iparam[SICONOS_FRICTION_3D_IPARAM_SPARSE_STORAGE] =
      SICONOS_FRICTION_3D_KEEP_STORAGE;

  /* the Delassus value on mesh-like problems, dparam[SICONOS_FRICTION_3D_ADMM_RHO] otherwise
     (since 2026-12-14; GIVEN before) */
  options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_INITIAL_RHO] =
      SICONOS_FRICTION_3D_ADMM_INITIAL_RHO_AUTO;
  /* SICONOS_FRICTION_3D_ADMM_INITIAL_RHO_NORM_INF; */
  /* SICONOS_FRICTION_3D_ADMM_INITIAL_RHO_EIGENVALUES; */

  /* residual balancing (Boyd et al. 2011, sec. 3.4.1): rho *= tau (dparam
     BALANCING_RESIDUAL_TAU = 2) when the primal residual exceeds phi (BALANCING_RESIDUAL_PHI =
     10) times the dual one, rho /= tau in the opposite case; the constant rho = 0.1 failed on
     badly scaled problems. AUTO (since 2026-12-14; RESIDUAL_BALANCING before): residuals
     scaled on rigid bodies, unscaled on mesh-like problems. */
  options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_RHO_STRATEGY] =
      SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY_AUTO;
  /* RHO_STRATEGY_SPECTRAL: estimates every 2 iterations (or the factorization-cost interval),
     correlation threshold 0.2 (Xu et al. 2017), rho changed by at most a factor 100 */
  options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_SPECTRAL_PERIOD] = 2;
  options->dparam[SICONOS_FRICTION_3D_ADMM_SPECTRAL_CORRELATION] = 0.2;
  options->dparam[SICONOS_FRICTION_3D_ADMM_SPECTRAL_MAX_FACTOR] = 100.0;

  options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_GET_PROBLEM_INFO] =
      SICONOS_FRICTION_3D_ADMM_GET_PROBLEM_INFO_NO;

  options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_FULL_H] = SICONOS_FRICTION_3D_ADMM_FULL_H_NO;

  options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_UPDATE_S] =
      SICONOS_FRICTION_3D_ADMM_UPDATE_S_YES;

  options->dparam[SICONOS_DPARAM_TOL] = 1e-6;
  options->dparam[SICONOS_FRICTION_3D_ADMM_RHO] = 0.1;
  options->dparam[SICONOS_FRICTION_3D_ADMM_RESTART_ETA] = 0.999;
  options->dparam[SICONOS_FRICTION_3D_ADMM_BALANCING_RESIDUAL_TAU] = 2.0;
  options->dparam[SICONOS_FRICTION_3D_ADMM_BALANCING_RESIDUAL_PHI] = 10.0;
  options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_RHO_UPDATE] =
      SICONOS_FRICTION_3D_ADMM_RHO_UPDATE_FACTORIZATION_COST;
  options->dparam[SICONOS_FRICTION_3D_ADMM_RHO_UPDATE_COST_FRACTION] = 0.5;
  options->dparam[SICONOS_FRICTION_3D_ADMM_RHO_DELASSUS_FACTOR] = 0.1;
  options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_FACTORIZATION_CACHE] = 3;
  options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_ANDERSON_MEMORY] = 10;
  options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_ANDERSON_COOLDOWN] = -1;

  options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_SYMMETRY] =
      SICONOS_FRICTION_3D_ADMM_FORCED_SYMMETRY;

  options->iparam[SICONOS_FRICTION_3D_IPARAM_RESCALING] = SICONOS_FRICTION_3D_RESCALING_NO;
  options->iparam[SICONOS_FRICTION_3D_IPARAM_RESCALING_CONE] =
      SICONOS_FRICTION_3D_RESCALING_CONE_NO;
  options->iparam[SICONOS_FRICTION_3D_ADMM_PRINTING_LIKE_IPM] =
      SICONOS_FRICTION_3D_ADMM_PRINTING_LIKE_IPM_TRUE;
}

/* ===========================================================================
 * Solver Registration
 * ===========================================================================
 * This registers SICONOS_GLOBAL_FRICTION_3D_ADMM in the global solver registry, enabling:
 * - Dynamic solver lookup by ID
 * - Runtime solver introspection
 * - Elimination of giant switch statements in drivers
 */

static int gfc3d_admm_init_wrap(void* problem, SolverOptions* options) {
  //  gfc3d_alternating_direction_method_of_multipliers_set_default(options);
  (void)problem;
  (void)options;

  return NUMERICS_OK;
}

static int gfc3d_admm_solve_wrap(void* problem, double* reaction, double* velocity,
                                 double* globalVelocity, SolverOptions* options) {
  int info = NUMERICS_OK;
  gfc3d_ADMM((GlobalFrictionContactProblem*)problem, reaction, velocity, globalVelocity, &info,
             options);
  return info;
}

static void gfc3d_admm_free_wrap(void* problem, SolverOptions* options) {
  /* Cleanup if needed */
  (void)problem;
  (void)options;
  gfc3d_ADMM_free((GlobalFrictionContactProblem*)problem, options);
}

REGISTER_SOLVER_3VAR(
    SICONOS_GLOBAL_FRICTION_3D_ADMM, "GFC3D_ADMM",
    "Alternating Direction Method of Multipliers for 3D Global Friction Contact",
    gfc3d_admm_init_wrap, gfc3d_admm_solve_wrap, gfc3d_admm_free_wrap,
    NULL, /* error function */
    gfc3d_alternating_direction_method_of_multipliers_set_default,
    20000, /* default_max_iter */
    1e-6,  /* default_tol */
    0 /* is_local_solver */);
