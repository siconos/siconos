// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/* Properties of the default natural-map error (docs/devel/Error_SOC_natural_map.tex,
 * "Goals of a Stopping Error", "Recommended Error"): per block, MIXED, rho_i = 1/||M_ii||_F,
 * reference |Mz| + |q|, safeguard relative to the problem.
 *  - (G2) invariance to the scale of the data: (M, lambda q) with lambda z, also for data
 *    smaller than 1 (the safeguard is relative);
 *  - (G3) invariance to the units: (kappa M, kappa q) with the same z;
 *  - the MAX reduction (option) is not smaller than MIXED.
 * Checked on fc3d_compute_error and lcp_compute_error, with default (zero) options. */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "FrictionContactProblem.h"
#include "FrictionContact_options.h"
#include "LCP_Solvers.h"
#include "LinearComplementarityProblem.h"
#include "NumericsMatrix.h"
#include "SolverOptions.h"
#include "fc3d_compute_error.h"
#include "natural_map_error.h"

#define NC 6
#define N (3 * NC)

static double uniform(void) { return 2.0 * rand() / RAND_MAX - 1.0; }

/* block tridiagonal matrix with a dominant diagonal, scaled by kappa */
static NumericsMatrix* random_matrix(int n, double kappa) {
  srand(11);
  double* M = (double*)calloc((size_t)n * n, sizeof(double));
  for (int j = 0; j < n; j++)
    for (int i = 0; i < n; i++)
      if (abs(i / 3 - j / 3) <= 1)
        M[i + j * n] = kappa * (i / 3 == j / 3 ? 0.3 : 0.1) * uniform();
  for (int i = 0; i < n; i++) M[i + i * n] += kappa * 2.0;
  return NM_create_with_data(NM_DENSE, n, n, M);
}

static double fc3d_error(double kappa, double lambda, int reduction) {
  srand(5);
  double* q = (double*)malloc(N * sizeof(double));
  double* mu = (double*)malloc(NC * sizeof(double));
  double z[N], w[N];
  for (int i = 0; i < N; i++) q[i] = kappa * lambda * uniform();
  for (int i = 0; i < N; i++) z[i] = lambda * (i % 3 == 0 ? 1.0 + uniform() : 0.5 * uniform());
  for (int e = 0; e < NC; e++) mu[e] = 0.3 + 0.1 * e;
  FrictionContactProblem* p =
      frictionContactProblem_new_with_data(3, NC, random_matrix(N, kappa), q, mu);
  SolverOptions* options = solver_options_create(SICONOS_FRICTION_3D_NSGS);
  options->iparam[SICONOS_FRICTION_3D_SCALING_REDUCTION] = reduction;
  double error = 0.0;
  fc3d_compute_error(p, z, w, 0.0, options, &error);
  solver_options_delete(options);
  frictionContactProblem_free(p);
  return error;
}

static double lcp_error(double kappa, double lambda) {
  srand(9);
  LinearComplementarityProblem* p = newLCP();
  p->size = N;
  p->M = random_matrix(N, kappa);
  p->q = (double*)malloc(N * sizeof(double));
  double z[N], w[N];
  for (int i = 0; i < N; i++) p->q[i] = kappa * lambda * uniform();
  for (int i = 0; i < N; i++) z[i] = lambda * (i % 2 ? uniform() : 0.0);
  double error = 0.0;
  lcp_compute_error(p, z, w, 0.0, &error);
  freeLinearComplementarityProblem(p);
  return error;
}

static int check(int ok, const char* what, double value) {
  printf("  %-60s %12.4e  %s\n", what, value, ok ? "ok" : "FAILURE");
  return ok ? 0 : 1;
}

/* cache of rho in the options (natural_map_error_cache_begin): reused inside a driver call,
 * recomputed after it, nested calls keep it */
static int test_cache(void) {
  int failures = 0;
  srand(5);
  double* q = (double*)malloc(N * sizeof(double));
  double* mu = (double*)malloc(NC * sizeof(double));
  double z[N], w[N];
  for (int i = 0; i < N; i++) q[i] = uniform();
  for (int i = 0; i < N; i++) z[i] = (i % 3 == 0 ? 1.0 + uniform() : 0.5 * uniform());
  for (int e = 0; e < NC; e++) mu[e] = 0.3 + 0.1 * e;
  FrictionContactProblem* p =
      frictionContactProblem_new_with_data(3, NC, random_matrix(N, 1.0), q, mu);
  SolverOptions* options = solver_options_create(SICONOS_FRICTION_3D_NSGS);
  double e_fresh, e1, e2, e3;
  fc3d_compute_error(p, z, w, 0.0, options, &e_fresh);
  natural_map_error_cache_begin(options);
  natural_map_error_cache_begin(options); /* nested driver call */
  fc3d_compute_error(p, z, w, 0.0, options, &e1);
  natural_map_error_cache_end(options);
  failures += check(options->errorData != NULL, "cache kept by the outer call", 0.0);
  /* change the diagonal blocks: inside the call, the cached rho is used */
  for (int i = 0; i < N; i++) p->M->dense[i + i * N] *= 4.0;
  fc3d_compute_error(p, z, w, 0.0, options, &e2);
  natural_map_error_cache_end(options);
  failures += check(options->errorData == NULL, "cache freed by the outermost end", 0.0);
  natural_map_error_cache_begin(options);
  fc3d_compute_error(p, z, w, 0.0, options, &e3);
  natural_map_error_cache_end(options);
  double e_new;
  fc3d_compute_error(p, z, w, 0.0, NULL, &e_new);
  failures += check(fabs(e1 / e_fresh - 1.0) < 1e-14, "cached error = error without cache",
                    e1 / e_fresh - 1.0);
  /* reference: error of the modified problem with the rho of the original one */
  failures += check(fabs(e2 / e_new - 1.0) > 1e-3, "inside the call: rho not recomputed",
                    e2 / e_new - 1.0);
  failures +=
      check(fabs(e3 / e_new - 1.0) < 1e-14, "next call: rho recomputed", e3 / e_new - 1.0);
  solver_options_delete(options);
  frictionContactProblem_free(p);
  return failures;
}

/* local error of a contact (fc3d_local_error, docs/devel/NATURAL_MAP_ERROR.md section 7):
 * invariances, and equal to the global per-contact error when the contacts are uncoupled */
static int test_local_error(void) {
  int failures = 0;
  srand(21);
  double W[9], q[3], r[3], Wk[9], qk[3], ql[3], rl[3];
  for (int k = 0; k < 9; k++) W[k] = 0.3 * uniform();
  W[0] += 2.0;
  W[4] += 2.0;
  W[8] += 2.0;
  for (int i = 0; i < 3; i++) {
    q[i] = uniform();
    r[i] = (i == 0) ? 1.0 + uniform() : 0.4 * uniform();
  }
  const double mu = 0.4, kappa = 1e-4, lambda = 1e-6;
  for (int k = 0; k < 9; k++) Wk[k] = kappa * W[k];
  for (int i = 0; i < 3; i++) {
    qk[i] = kappa * q[i];
    ql[i] = lambda * q[i];
    rl[i] = lambda * r[i];
  }
  const double e = fc3d_local_error(W, q, mu, r, 0.0);
  failures += check(e > 0.0, "local: nonzero error on a non-solution", e);
  failures +=
      check(fabs(fc3d_local_error(Wk, qk, mu, r, 0.0) / e - 1.0) < 1e-12,
            "local (kappa W, kappa q)", fc3d_local_error(Wk, qk, mu, r, 0.0) / e - 1.0);
  failures += check(fabs(fc3d_local_error(W, ql, mu, rl, 0.0) / e - 1.0) < 1e-12,
                    "local (W, lambda q), lambda r, lambda = 1e-6",
                    fc3d_local_error(W, ql, mu, rl, 0.0) / e - 1.0);

  /* block-diagonal W: the local problems are the contacts of the global one */
  double* Wg = (double*)calloc(N * N, sizeof(double));
  double* qg = (double*)malloc(N * sizeof(double));
  double* mug = (double*)malloc(NC * sizeof(double));
  double z[N], w[N], sum2 = 0.0;
  for (int c = 0; c < NC; c++) {
    double Wc[9], qc[3];
    mug[c] = 0.2 + 0.1 * c;
    for (int k = 0; k < 9; k++) Wc[k] = 0.3 * uniform() + ((k % 4 == 0) ? 2.0 : 0.0);
    for (int i = 0; i < 3; i++) {
      qc[i] = uniform();
      z[3 * c + i] = (i == 0) ? 1.0 + uniform() : 0.4 * uniform();
      qg[3 * c + i] = qc[i];
      for (int j = 0; j < 3; j++) Wg[(3 * c + i) + (3 * c + j) * N] = Wc[i + 3 * j];
    }
    const double ec = fc3d_local_error(Wc, qc, mug[c], z + 3 * c, 0.0);
    sum2 += ec * ec;
  }
  FrictionContactProblem* p = frictionContactProblem_new_with_data(
      3, NC, NM_create_with_data(NM_DENSE, N, N, Wg), qg, mug);
  double eg;
  fc3d_compute_error(p, z, w, 0.0, NULL, &eg);
  failures += check(fabs(sqrt(sum2) / eg - 1.0) < 1e-12,
                    "uncoupled contacts: sqrt(sum local^2) = global", sqrt(sum2) / eg - 1.0);
  frictionContactProblem_free(p);
  return failures;
}

int main(void) {
  int failures = 0;
  const double mixed = NATURAL_MAP_ERROR_REDUCTION_MIXED;
  double e = fc3d_error(1.0, 1.0, (int)mixed);
  printf("fc3d default error %.6e\n", e);
  failures += check(e > 0.0, "fc3d: nonzero error on a non-solution", e);
  const double lambdas[] = {1e-6, 1e-2, 1e4};
  for (int k = 0; k < 3; k++) {
    double el = fc3d_error(1.0, lambdas[k], (int)mixed);
    char what[96];
    snprintf(what, sizeof(what), "fc3d (M, lambda q), lambda z, lambda = %g", lambdas[k]);
    failures += check(fabs(el / e - 1.0) < 1e-10, what, el / e - 1.0);
  }
  const double kappas[] = {1e-5, 1e3};
  for (int k = 0; k < 2; k++) {
    double ek = fc3d_error(kappas[k], 1.0, (int)mixed);
    char what[96];
    snprintf(what, sizeof(what), "fc3d (kappa M, kappa q), kappa = %g", kappas[k]);
    failures += check(fabs(ek / e - 1.0) < 1e-10, what, ek / e - 1.0);
  }
  double emax = fc3d_error(1.0, 1.0, NATURAL_MAP_ERROR_REDUCTION_MAX);
  failures += check(emax >= e * (1.0 - 1e-14), "fc3d: MAX >= MIXED", emax / e);

  double l = lcp_error(1.0, 1.0);
  printf("lcp default error %.6e\n", l);
  failures += check(l > 0.0, "lcp: nonzero error on a non-solution", l);
  for (int k = 0; k < 3; k++) {
    double ll = lcp_error(1.0, lambdas[k]);
    char what[96];
    snprintf(what, sizeof(what), "lcp (M, lambda q), lambda z, lambda = %g", lambdas[k]);
    failures += check(fabs(ll / l - 1.0) < 1e-10, what, ll / l - 1.0);
  }
  for (int k = 0; k < 2; k++) {
    double lk = lcp_error(kappas[k], 1.0);
    char what[96];
    snprintf(what, sizeof(what), "lcp (kappa M, kappa q), kappa = %g", kappas[k]);
    failures += check(fabs(lk / l - 1.0) < 1e-10, what, lk / l - 1.0);
  }
  failures += test_cache();
  failures += test_local_error();
  printf("failures: %d\n", failures);
  return failures;
}
