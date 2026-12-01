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

#include "CohesiveFrictionContact_options.h"
#include "FrictionContactProblem.h"
#include "FrictionContact_options.h"
#include "LCP_Solvers.h"
#include "LinearComplementarityProblem.h"
#include "NumericsMatrix.h"
#include "RollingFrictionContactProblem.h"
#include "RollingFrictionContact_options.h"
#include "SOCLCP_cst.h"
#include "SecondOrderConeLinearComplementarityProblem.h"
#include "SolverOptions.h"
#include "cohesive_friction_3d_compute_error.h"
#include "fc3d_compute_error.h"
#include "natural_map_error.h"
#include "plasticity_2d_compute_error.h"
#include "rolling_friction_2d_compute_error.h"
#include "rolling_friction_3d_compute_error.h"
#include "soclcp_compute_error.h"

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

/* random one-block data: W (d x d, dominant diagonal), q, r */
static void random_block(int d, double* W, double* q, double* r) {
  for (int k = 0; k < d * d; k++) W[k] = 0.3 * uniform();
  for (int i = 0; i < d; i++) {
    W[i + d * i] += 2.0;
    q[i] = uniform();
    r[i] = (i == 0) ? 1.0 + uniform() : 0.4 * uniform();
  }
}

/* uncoupled blocks of size d: sqrt(sum of the local errors^2) and the block-diagonal global
   matrix, right-hand side and point */
typedef double (*LocalError)(int d, const double* W, const double* q, const double* r,
                             int block);
static double uncoupled_local(int d, int nb, LocalError local, double* Wg, double* qg,
                              double* z) {
  int n = d * nb;
  double sum2 = 0.0, W[25], q[5];
  for (int k = 0; k < n * n; k++) Wg[k] = 0.0;
  for (int c = 0; c < nb; c++) {
    random_block(d, W, q, z + d * c);
    for (int i = 0; i < d; i++) {
      qg[d * c + i] = q[i];
      for (int j = 0; j < d; j++) Wg[(d * c + i) + (d * c + j) * n] = W[i + d * j];
    }
    const double e = local(d, W, q, z + d * c, c);
    sum2 += e * e;
  }
  return sqrt(sum2);
}

static double mu_of(int c) { return 0.2 + 0.1 * c; }
static double mur_of(int c) { return 0.05 + 0.02 * c; }

static double rfc3d_local(int d, const double* W, const double* q, const double* r, int c) {
  (void)d;
  return rolling_friction_3d_local_error(W, q, mu_of(c), mur_of(c), r, 0.0);
}
static double rfc2d_local(int d, const double* W, const double* q, const double* r, int c) {
  (void)d;
  return rolling_friction_2d_local_error(W, q, mu_of(c), mur_of(c), r, 0.0);
}
static double soclcp_local(int d, const double* W, const double* q, const double* r, int c) {
  return soclcp_local_error(d, W, q, mu_of(c), r, 0.0);
}

/* local errors of the other problems (docs/devel/NATURAL_MAP_ERROR.md section 7): uncoupled
   blocks give the global error (rolling 3D/2D, SOCLCP); invariance to the scale of the data
   and to the units (cohesive point, Drucker-Prager, Von Mises) */
static int test_local_error_others(void) {
  int failures = 0;
  const int nb = 4;
  srand(31);
  double *Wg = calloc(25 * nb * nb, sizeof(double)), qg[5 * 4], z[5 * 4], w[5 * 4];
  double mu[4], mur[4], eg;
  for (int c = 0; c < nb; c++) {
    mu[c] = mu_of(c);
    mur[c] = mur_of(c);
  }
  {
    double el = uncoupled_local(5, nb, rfc3d_local, Wg, qg, z);
    double* Wc = malloc(25 * nb * nb * sizeof(double));
    double *qc = malloc(5 * nb * sizeof(double)), *muc = malloc(nb * sizeof(double)),
           *murc = malloc(nb * sizeof(double));
    memcpy(Wc, Wg, 25 * nb * nb * sizeof(double));
    memcpy(qc, qg, 5 * nb * sizeof(double));
    memcpy(muc, mu, nb * sizeof(double));
    memcpy(murc, mur, nb * sizeof(double));
    RollingFrictionContactProblem* p = rollingFrictionContactProblem_new_with_data(
        5, nb, NM_create_with_data(NM_DENSE, 5 * nb, 5 * nb, Wc), qc, muc, murc);
    SolverOptions* o = solver_options_create(SICONOS_ROLLING_FRICTION_3D_NSGS);
    rolling_friction_3d_compute_error(p, z, w, 0.0, o, 1.0, &eg);
    failures += check(fabs(el / eg - 1.0) < 1e-12, "rolling 3D: uncoupled local = global",
                      el / eg - 1.0);
    solver_options_delete(o);
    rollingFrictionContactProblem_free(p);
  }
  {
    double el = uncoupled_local(3, nb, rfc2d_local, Wg, qg, z);
    double* Wc = malloc(9 * nb * nb * sizeof(double));
    double *qc = malloc(3 * nb * sizeof(double)), *muc = malloc(nb * sizeof(double)),
           *murc = malloc(nb * sizeof(double));
    memcpy(Wc, Wg, 9 * nb * nb * sizeof(double));
    memcpy(qc, qg, 3 * nb * sizeof(double));
    memcpy(muc, mu, nb * sizeof(double));
    memcpy(murc, mur, nb * sizeof(double));
    RollingFrictionContactProblem* p = rollingFrictionContactProblem_new_with_data(
        3, nb, NM_create_with_data(NM_DENSE, 3 * nb, 3 * nb, Wc), qc, muc, murc);
    SolverOptions* o = solver_options_create(SICONOS_ROLLING_FRICTION_2D_NSGS);
    rolling_friction_2d_compute_error(p, z, w, 0.0, o, 1.0, &eg);
    failures += check(fabs(el / eg - 1.0) < 1e-12, "rolling 2D: uncoupled local = global",
                      el / eg - 1.0);
    solver_options_delete(o);
    rollingFrictionContactProblem_free(p);
  }
  {
    double el = uncoupled_local(4, nb, soclcp_local, Wg, qg, z);
    double* Wc = malloc(16 * nb * nb * sizeof(double));
    double *qc = malloc(4 * nb * sizeof(double)), *muc = malloc(nb * sizeof(double));
    unsigned int* coneIndex = malloc((nb + 1) * sizeof(unsigned int));
    memcpy(Wc, Wg, 16 * nb * nb * sizeof(double));
    memcpy(qc, qg, 4 * nb * sizeof(double));
    memcpy(muc, mu, nb * sizeof(double));
    for (int c = 0; c <= nb; c++) coneIndex[c] = 4 * c;
    SecondOrderConeLinearComplementarityProblem* p =
        secondOrderConeLinearComplementarityProblem_new(
            4 * nb, nb, NM_create_with_data(NM_DENSE, 4 * nb, 4 * nb, Wc), qc, coneIndex, muc);
    SolverOptions* o = solver_options_create(SICONOS_SOCLCP_NSGS);
    soclcp_compute_error(p, z, w, 0.0, o, &eg);
    failures += check(fabs(el / eg - 1.0) < 1e-12,
                      "SOCLCP (cones of dim 4): uncoupled local = global", el / eg - 1.0);
    solver_options_delete(o);
    freeSecondOrderConeLinearComplementarityProblem(p);
  }
  free(Wg);

  /* invariances of the one-block errors: (kappa W, kappa q) and (W, lambda q), lambda r */
  double W[9], q[3], r[3], Wk[9], qk[3], ql[3], rl[3];
  random_block(3, W, q, r);
  const double kappa = 1e-4, lambda = 1e-6;
  for (int k = 0; k < 9; k++) Wk[k] = kappa * W[k];
  for (int i = 0; i < 3; i++) {
    qk[i] = kappa * q[i];
    ql[i] = lambda * q[i];
    rl[i] = lambda * r[i];
  }
  struct {
    const char* name;
    double e, ek, el;
  } cases[4] = {
      {"cohesive point", cohesive_friction_3d_cohesive_point_local_error(W, q, 0.3, r, 0.0),
       cohesive_friction_3d_cohesive_point_local_error(Wk, qk, 0.3, r, 0.0),
       cohesive_friction_3d_cohesive_point_local_error(W, ql, 0.3 * lambda, rl, 0.0)},
      {"Drucker-Prager", plasticity_2d_DruckerPrager_local_error(W, q, 0.4, 0.1, r, 0.0),
       plasticity_2d_DruckerPrager_local_error(Wk, qk, 0.4, 0.1, r, 0.0),
       plasticity_2d_DruckerPrager_local_error(W, ql, 0.4, 0.1, rl, 0.0)},
      {"Von Mises (cylinder)", plasticity_2d_vonMises_local_error(W, q, 0.5, 0, r, 0.0),
       plasticity_2d_vonMises_local_error(Wk, qk, 0.5, 0, r, 0.0),
       plasticity_2d_vonMises_local_error(W, ql, 0.5 * lambda, 0, rl, 0.0)},
      {"Von Mises (ball)", plasticity_2d_vonMises_local_error(W, q, 0.5, 1, r, 0.0),
       plasticity_2d_vonMises_local_error(Wk, qk, 0.5, 1, r, 0.0),
       plasticity_2d_vonMises_local_error(W, ql, 0.5 * lambda, 1, rl, 0.0)}};
  for (int k = 0; k < 4; k++) {
    char what[96];
    snprintf(what, sizeof(what), "%s: nonzero local error", cases[k].name);
    failures += check(cases[k].e > 0.0, what, cases[k].e);
    snprintf(what, sizeof(what), "%s: (kappa W, kappa q)", cases[k].name);
    failures += check(fabs(cases[k].ek / cases[k].e - 1.0) < 1e-12, what,
                      cases[k].ek / cases[k].e - 1.0);
    snprintf(what, sizeof(what), "%s: (W, lambda q), lambda r, lambda set", cases[k].name);
    failures += check(fabs(cases[k].el / cases[k].e - 1.0) < 1e-10, what,
                      cases[k].el / cases[k].e - 1.0);
  }
  /* Drucker-Prager: the former scaled error is the local error with smin = 0 */
  failures +=
      check(plasticity_2d_DruckerPrager_local_scaled_error(W, q, 0.4, 0.1, r) == cases[1].e,
            "Drucker-Prager: local_scaled_error = local_error(smin = 0)", 0.0);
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
  failures += test_local_error_others();
  printf("failures: %d\n", failures);
  return failures;
}
