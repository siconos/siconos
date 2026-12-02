// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*
 * Plasticity blocks of MixedProblem in Cartesian stress coordinates (Mandel, Voigt) and
 * plane stress Von Mises (change of variables done once by mixedProblem_driver):
 *  A. one plasticity block: same solution as plasticity_2d_driver (which handles the same
 *     coordinates and hypotheses), dense, sparse-block and sparse M; same error as
 *     plasticity_2d_compute_error;
 *  B. friction 2D + Von Mises plane stress (Voigt) + Drucker-Prager with dilatancy and
 *     cohesion (Mandel), non-symmetric M: natural-map residual written again here from the
 *     definitions of the coordinates (independently of the library), plane stress yield
 *     condition on the plastic Von Mises elements, dense vs sparse M, warm start.
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "MixedProblem.h"
#include "MixedProblem_compute_error.h"
#include "MixedProblem_nsgs.h"
#include "MixedProblems_options.h"
#include "NonSmoothDrivers.h"
#include "NumericsMatrix.h"
#include "PlasticityProblem.h"
#include "Plasticity_options.h"
#include "SiconosBlas.h"
#include "SolverOptions.h"
#include "SparseBlockMatrix.h"
#include "fc2d_compute_error.h"
#include "plasticity_2d_compute_error.h"
#include "projection_soc.h"

static int failures = 0;

static void check(int ok, const char* what, double value) {
  printf("  %-66s %12.4e  %s\n", what, value, ok ? "ok" : "FAILURE");
  if (!ok) failures++;
}

static double uniform(void) { return 2. * rand() / RAND_MAX - 1.; }

static double dist(int n, const double* x, const double* y) {
  double s = 0.;
  for (int i = 0; i < n; i++) s += (x[i] - y[i]) * (x[i] - y[i]);
  return sqrt(s);
}

/* non-symmetric matrix with a positive definite symmetric part, coupling neighbouring
 * elements of size 3 (dense, column-major) */
static double* random_matrix(int n) {
  double* M = (double*)calloc((size_t)n * n, sizeof(double));
  for (int j = 0; j < n; j++)
    for (int i = 0; i < n; i++)
      if (abs(i / 3 - j / 3) <= 1) M[i + j * n] = (i / 3 == j / 3 ? 0.3 : 0.1) * uniform();
  for (int i = 0; i < n; i++) M[i + i * n] += 2.;
  return M;
}

static NumericsMatrix* with_storage(int storage, int n, const double* dense) {
  double* copy = (double*)malloc((size_t)n * n * sizeof(double));
  memcpy(copy, dense, (size_t)n * n * sizeof(double));
  NumericsMatrix* D = NM_create_with_data(NM_DENSE, n, n, copy);
  if (storage == NM_DENSE) return D;
  NumericsMatrix* M;
  if (storage == NM_SPARSE)
    M = NM_copy_to_sparse(D, 0.);
  else {
    M = NM_create(NM_SPARSE_BLOCK, n, n);
    SBM_from_dense(3, (size_t)n, (size_t)n, copy, M->sparse_block);
  }
  NM_free(D);
  return M;
}

static const char* storage_name(int s) {
  return s == NM_DENSE ? "dense" : (s == NM_SPARSE ? "sparse" : "sparse block");
}
static const char* coords_name(PlasticityStressCoordinates c) {
  return c == PLASTICITY_STRESS_COORDINATES_CARTESIAN_VOIGT
             ? "Voigt"
             : (c == PLASTICITY_STRESS_COORDINATES_CARTESIAN_MANDEL ? "Mandel" : "cone");
}

static int mixed_solve(MixedProblem* problem, double* z, double* w, double tol,
                       int* iterations) {
  SolverOptions* options = (SolverOptions*)malloc(sizeof(SolverOptions));
  mixedProblem_NSGS_set_default_solver_options(problem, options);
  options->iparam[SICONOS_MIXED_IPARAM_MAX_ITER] = 20000;
  options->dparam[SICONOS_MIXED_DPARAM_TOL] = tol;
  int info = mixedProblem_driver(problem, z, w, options);
  printf("  mixed NSGS: info = %d, iterations = %d, error = %.3e\n", info,
         options->iparam[SICONOS_MIXED_IPARAM_ITER_DONE],
         options->dparam[SICONOS_MIXED_DPARAM_RESIDU]);
  if (iterations) *iterations = options->iparam[SICONOS_MIXED_IPARAM_ITER_DONE];
  solver_options_delete(options);
  return info;
}

/* ------------------------------------------------------------------------------------------
 * A. one plasticity block vs plasticity_2d_driver
 */
typedef struct {
  const char* name;
  int von_mises;
  PlasticityStressCoordinates coords;
  PlasticityVonMisesHypothesis hypothesis;
  int cohesion;
} BlockCase;

static void test_single_block(const BlockCase* c, int storage) {
  printf("=== one block, %s, %s M ===\n", c->name, storage_name(storage));
  int nc = 6, n = 3 * nc;
  srand(5);
  double* M = random_matrix(n);
  double q[18], p1[6], p2[6], p3[6];
  for (int i = 0; i < n; i++) q[i] = 3. * uniform();
  for (int e = 0; e < nc; e++) {
    p1[e] = c->von_mises ? 0.5 + 0.2 * e : 0.3 + 0.05 * e; /* sigma_y or eta */
    p2[e] = 0.1 * (e % 2);                                 /* theta */
    p3[e] = 0.05 * e;                                      /* cohesion */
  }

  /* reference: plasticity_2d_driver */
  double* p1c = (double*)malloc(nc * sizeof(double));
  double* p2c = (double*)malloc(nc * sizeof(double));
  double* qc = (double*)malloc(n * sizeof(double));
  memcpy(p1c, p1, sizeof p1);
  memcpy(p2c, p2, sizeof p2);
  memcpy(qc, q, sizeof q);
  PlasticityProblem* P;
  if (c->von_mises) {
    P = plasticityProblem_new_with_data(3, nc, with_storage(NM_DENSE, n, M), qc, NULL);
    P->model_type = PLASTICITY_MODEL_VON_MISES;
    P->model.von_mises = plasticity_VonMises_model_new(p1c);
    P->model.von_mises->hypothesis = c->hypothesis;
    free(p2c);
  } else {
    Plasticity_DruckerPrager_model* model = plasticity_DruckerPrager_model_new(p1c, p2c);
    if (c->cohesion) {
      model->cohesion = (double*)malloc(nc * sizeof(double));
      memcpy(model->cohesion, p3, sizeof p3);
    }
    P = plasticityProblem_new_with_data(3, nc, with_storage(NM_DENSE, n, M), qc, model);
  }
  P->stress_coordinates = c->coords;
  double s_ref[18] = {0.}, w_ref[18] = {0.};
  SolverOptions* options = solver_options_create(PLASTICITY_2D_NSGS);
  options->dparam[SICONOS_DPARAM_TOL] = 1e-13;
  options->iparam[SICONOS_IPARAM_MAX_ITER] = 20000;
  int info_ref = plasticity_2d_driver(P, s_ref, w_ref, options);
  solver_options_delete(options);

  /* mixed problem with the same block */
  NumericsMatrix* NM = with_storage(storage, n, M);
  MixedProblem* problem = mixedProblem_new_with_data(1, NM, q);
  if (c->von_mises) {
    mixedProblem_set_block(problem, 0, 0, 3, nc, MIXED_MODEL_VON_MISES);
    mixedProblem_set_vonmises_params(problem, 0, p1);
    mixedProblem_set_vonmises_hypothesis(problem, 0, c->hypothesis);
  } else {
    mixedProblem_set_block(problem, 0, 0, 3, nc, MIXED_MODEL_DRUCKER_PRAGER);
    mixedProblem_set_druckerprager_params(problem, 0, p1, p2);
    if (c->cohesion) mixedProblem_set_druckerprager_cohesion(problem, 0, p3);
  }
  mixedProblem_set_stress_coordinates(problem, 0, c->coords);
  double s[18] = {0.}, w[18] = {0.};
  int info = mixed_solve(problem, s, w, 1e-12, NULL);

  check(info_ref == 0 && info == 0, "both converged", 0.);
  double d = dist(n, s, s_ref) / (1. + cblas_dnrm2(n, s_ref, 1));
  check(d < 1e-9, "same stress as plasticity_2d_driver (relative)", d);
  double dw = dist(n, w, w_ref) / (1. + cblas_dnrm2(n, w_ref, 1));
  check(dw < 1e-9, "same strain rate (in the coordinates of the problem)", dw);
  double error;
  double z_copy[18], w_copy[18];
  memcpy(z_copy, s, sizeof s);
  mixedProblem_compute_error(problem, z_copy, w_copy, 0., NULL, &error);
  check(error < 1e-11, "mixedProblem_compute_error in the coordinates of the problem", error);

  /* the default error of the mixed problems is the default error of the Plasticity problems
   * (MIXED reduction, rho_e = 1/||M_ee||_F, in the variables of the solvers) */
  double zr[18], wr[18], wp[18], e_mixed, e_plast;
  for (int i = 0; i < n; i++) zr[i] = 2. * uniform();
  memcpy(z_copy, zr, sizeof zr);
  mixedProblem_compute_error(problem, z_copy, wr, 0., NULL, &e_mixed);
  memcpy(z_copy, zr, sizeof zr);
  plasticity_2d_compute_error(P, z_copy, wp, 0., NULL, 0., &e_plast);
  check(fabs(e_mixed - e_plast) <= 1e-12 * e_plast,
        "same error as plasticity_2d_compute_error at a random stress",
        fabs(e_mixed - e_plast) / e_plast);

  mixedProblem_free(problem);
  NM_free(NM);
  plasticityProblem_free(P);
  free(M);
  printf("\n");
}

/* ------------------------------------------------------------------------------------------
 * B. friction 2D + Von Mises plane stress (Voigt) + Drucker-Prager (Mandel)
 */
#define NF 2 /* friction 2D contacts */
#define NV 3 /* Von Mises plane stress elements (Voigt) */
#define ND 2 /* Drucker-Prager elements (Mandel) */
#define NB (2 * NF + 3 * NV + 3 * ND)

static const double H = M_SQRT1_2;

/* sigma_c = P s; Mandel s = (sxx, syy, sqrt2 sxy), Voigt s = (sxx, syy, sxy) */
static void cone_from(int voigt, const double s[3], double c[3]) {
  double s2 = voigt ? M_SQRT2 * s[2] : s[2];
  c[0] = -H * (s[0] + s[1]);
  c[1] = H * (s[0] - s[1]);
  c[2] = s2;
}
/* w_c = P^{-T} w (strain rate, dual) */
static void cone_from_dual(int voigt, const double w[3], double c[3]) {
  double w2 = voigt ? H * w[2] : w[2];
  c[0] = -H * (w[0] + w[1]);
  c[1] = H * (w[0] - w[1]);
  c[2] = w2;
}

static double sxx_syy_sxy_f(int voigt, const double s[3]) { /* plane stress sigma_eq */
  double sxy = voigt ? s[2] : s[2] / M_SQRT2;
  return sqrt(s[0] * s[0] + s[1] * s[1] - s[0] * s[1] + 3. * sxy * sxy);
}

/* natural-map residual of the whole coupled problem, from the definitions */
static double coupled_residual(const double* Md, const double* q, const double* z, double* mu,
                               double* sigma_y, double* eta, double* theta, double* coh) {
  double w[NB];
  for (int i = 0; i < NB; i++) {
    w[i] = q[i];
    for (int j = 0; j < NB; j++) w[i] += Md[i + j * NB] * z[j];
  }
  double err = 0., tmp[3];
  for (int e = 0; e < NF; e++)
    fc2d_unitary_compute_and_add_error((double*)z + 2 * e, w + 2 * e, mu[e], &err, tmp);
  for (int e = 0; e < NV; e++) { /* ball after sigma_c = D y, w_y = D w_c */
    int r = 2 * NF + 3 * e;
    double c[3], v[3];
    cone_from(1, z + r, c);
    cone_from_dual(1, w + r, v);
    const double d[3] = {M_SQRT2, sqrt(2. / 3.), sqrt(2. / 3.)};
    double y[3], wy[3], p[3];
    for (int i = 0; i < 3; i++) {
      y[i] = c[i] / d[i];
      wy[i] = v[i] * d[i];
      p[i] = y[i] - wy[i];
    }
    double np = sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
    if (np > sigma_y[e])
      for (int i = 0; i < 3; i++) p[i] *= sigma_y[e] / np;
    for (int i = 0; i < 3; i++) err += (y[i] - p[i]) * (y[i] - p[i]);
  }
  for (int e = 0; e < ND; e++) { /* cone with cohesion and dilatancy */
    int r = 2 * NF + 3 * NV + 3 * e;
    double c[3], v[3], p[3];
    cone_from(0, z + r, c);
    cone_from_dual(0, w + r, v);
    c[0] += coh[e] / eta[e];
    v[0] += theta[e] * hypot(v[1], v[2]);
    for (int i = 0; i < 3; i++) p[i] = c[i] - v[i];
    soc_projection_3d(p, eta[e]);
    for (int i = 0; i < 3; i++) err += (c[i] - p[i]) * (c[i] - p[i]);
  }
  return sqrt(err);
}

static MixedProblem* coupled_problem(NumericsMatrix* NM, double* q, double* mu,
                                     double* sigma_y, double* eta, double* theta,
                                     double* coh) {
  MixedProblem* problem = mixedProblem_new_with_data(3, NM, q);
  mixedProblem_set_block(problem, 0, 0, 2, NF, MIXED_MODEL_FRICTION_2D);
  mixedProblem_set_friction2d_params(problem, 0, mu);
  mixedProblem_set_block(problem, 1, 2 * NF, 3, NV, MIXED_MODEL_VON_MISES);
  mixedProblem_set_vonmises_params(problem, 1, sigma_y);
  mixedProblem_set_vonmises_hypothesis(problem, 1, PLASTICITY_VONMISES_PLANE_STRESS);
  mixedProblem_set_stress_coordinates(problem, 1,
                                      PLASTICITY_STRESS_COORDINATES_CARTESIAN_VOIGT);
  mixedProblem_set_block(problem, 2, 2 * NF + 3 * NV, 3, ND, MIXED_MODEL_DRUCKER_PRAGER);
  mixedProblem_set_druckerprager_params(problem, 2, eta, theta);
  mixedProblem_set_druckerprager_cohesion(problem, 2, coh);
  mixedProblem_set_stress_coordinates(problem, 2,
                                      PLASTICITY_STRESS_COORDINATES_CARTESIAN_MANDEL);
  return problem;
}

static void test_coupled(void) {
  printf("=== friction 2D + Von Mises plane stress (Voigt) + Drucker-Prager (Mandel) ===\n");
  srand(9);
  double Md[NB * NB];
  for (int j = 0; j < NB; j++)
    for (int i = 0; i < NB; i++) Md[i + j * NB] = 0.08 * uniform();
  for (int i = 0; i < NB; i++) Md[i + i * NB] += 1.5;
  double q[NB];
  for (int i = 0; i < NB; i++) q[i] = 2. * uniform();
  q[0] = -1.; /* contacts closed */
  q[2] = -0.8;
  double mu[NF] = {0.3, 0.5}, sigma_y[NV] = {0.4, 0.6, 0.5};
  double eta[ND] = {0.4, 0.5}, theta[ND] = {0.1, 0.}, coh[ND] = {0.05, 0.1};

  double z_dense[NB] = {0.}, z[NB] = {0.}, w[NB] = {0.};
  int storages[2] = {NM_DENSE, NM_SPARSE};
  for (int k = 0; k < 2; k++) {
    NumericsMatrix* NM = with_storage(storages[k], NB, Md);
    MixedProblem* problem = coupled_problem(NM, q, mu, sigma_y, eta, theta, coh);
    double* zk = k ? z : z_dense;
    int info = mixed_solve(problem, zk, w, 1e-13, NULL);
    printf("  (%s M)\n", storage_name(storages[k]));
    check(info == 0, "converged", 0.);
    double r = coupled_residual(Md, q, zk, mu, sigma_y, eta, theta, coh);
    check(r < 1e-11, "natural-map residual (definitions of the coordinates)", r);
    mixedProblem_free(problem);
    NM_free(NM);
  }
  double d = dist(NB, z, z_dense);
  check(d < 1e-10, "dense and sparse M: same solution", d);

  int plastic = 0;
  double max_f = 0.;
  for (int e = 0; e < NV; e++) {
    double f = sxx_syy_sxy_f(1, z + 2 * NF + 3 * e) / sigma_y[e];
    max_f = fmax(max_f, f);
    if (fabs(f - 1.) < 1e-10) plastic++;
  }
  printf("  %d/%d Von Mises elements on the plane stress yield surface\n", plastic, NV);
  check(plastic > 0 && max_f < 1. + 1e-10,
        "plane stress yield condition (sigma_eq <= sigma_y)", max_f);

  /* warm start from the solution, in Cartesian coordinates */
  NumericsMatrix* NM = with_storage(NM_DENSE, NB, Md);
  MixedProblem* problem = coupled_problem(NM, q, mu, sigma_y, eta, theta, coh);
  int iterations;
  int info = mixed_solve(problem, z, w, 1e-13, &iterations);
  check(info == 0 && iterations <= 2 && dist(NB, z, z_dense) < 1e-10,
        "warm start from the solution: <= 2 iterations, same solution", (double)iterations);
  mixedProblem_free(problem);
  NM_free(NM);
  printf("\n");
}

int main(void) {
  const BlockCase cases[5] = {
      {"Von Mises plane stress, Voigt", 1, PLASTICITY_STRESS_COORDINATES_CARTESIAN_VOIGT,
       PLASTICITY_VONMISES_PLANE_STRESS, 0},
      {"Von Mises plane stress, Mandel", 1, PLASTICITY_STRESS_COORDINATES_CARTESIAN_MANDEL,
       PLASTICITY_VONMISES_PLANE_STRESS, 0},
      {"Von Mises plane strain, Mandel", 1, PLASTICITY_STRESS_COORDINATES_CARTESIAN_MANDEL,
       PLASTICITY_VONMISES_PLANE_STRAIN, 0},
      {"Drucker-Prager, cohesion, Mandel", 0, PLASTICITY_STRESS_COORDINATES_CARTESIAN_MANDEL,
       PLASTICITY_VONMISES_PLANE_STRAIN, 1},
      {"Drucker-Prager, Voigt", 0, PLASTICITY_STRESS_COORDINATES_CARTESIAN_VOIGT,
       PLASTICITY_VONMISES_PLANE_STRAIN, 0}};
  int storages[3] = {NM_DENSE, NM_SPARSE_BLOCK, NM_SPARSE};
  for (int k = 0; k < 5; k++) test_single_block(&cases[k], storages[k % 3]);
  test_single_block(&cases[0], NM_SPARSE_BLOCK);
  test_single_block(&cases[3], NM_SPARSE);
  test_coupled();
  printf("%d check(s) FAILED\n", failures);
  (void)coords_name;
  return failures ? 1 : 0;
}
