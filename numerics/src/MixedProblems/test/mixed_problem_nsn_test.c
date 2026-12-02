// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*
 * Global semi-smooth Newton of the mixed problems (SICONOS_MIXED_NSN):
 *  A. friction 3D + friction 2D + Drucker-Prager (dilatancy) + Von Mises, non-symmetric M,
 *     dense and sparse: same solution as the mixed NSGS;
 *  B. friction 2D + Von Mises plane stress (Voigt) + Drucker-Prager with cohesion (Mandel):
 *     same solution as the mixed NSGS (change of variables of mixedProblem_driver);
 *  C. FEM problems of the Plasticity tests (strip with a hole, Von Mises plane stress;
 *     footing, Drucker-Prager with cohesion), one plasticity block: same solution as
 *     PLASTICITY_2D_NSN.
 */

#include <time.h>

#include "MixedProblems_nsn.h"
#include "NonSmoothDrivers.h"
#include "PlasticityProblem.h"
#include "Plasticity_options.h"
#include "mixed_test_tools.h"

#ifndef PLASTICITY_DATA_DIR
#define PLASTICITY_DATA_DIR "../../Plasticity/test/data"
#endif

static int failures = 0;

static void check(int ok, const char* what, double value) {
  printf("  %-66s %12.4e  %s\n", what, value, ok ? "ok" : "FAILURE");
  if (!ok) failures++;
}

/* solve with the mixed Newton (nsn = 1) or the mixed NSGS (nsn = 0) */
static int solve_with(MixedProblem* problem, int nsn, double* z, double* w, double tol,
                      int* iterations) {
  SolverOptions* options = (SolverOptions*)malloc(sizeof(SolverOptions));
  if (nsn)
    mixedProblem_NSN_set_default_solver_options(problem, options);
  else {
    mixedProblem_NSGS_set_default_solver_options(problem, options);
    options->iparam[SICONOS_MIXED_IPARAM_MAX_ITER] = 100000;
  }
  options->dparam[SICONOS_MIXED_DPARAM_TOL] = tol;
  clock_t t0 = clock();
  int info = mixedProblem_driver(problem, z, w, options);
  printf("  mixed %s: info = %d, iterations = %d, error = %.3e, %.3f s\n",
         nsn ? "NSN " : "NSGS", info, options->iparam[SICONOS_MIXED_IPARAM_ITER_DONE],
         options->dparam[SICONOS_MIXED_DPARAM_RESIDU],
         (double)(clock() - t0) / CLOCKS_PER_SEC);
  if (iterations) *iterations = options->iparam[SICONOS_MIXED_IPARAM_ITER_DONE];
  solver_options_delete(options);
  return info;
}

static MixedProblem* problem_from(int n, double* M, double* q, int nb, const BlockSpec* blocks,
                                  NM_types storage, NumericsMatrix** NM_out) {
  NumericsMatrix* Md = NM_create_with_data(NM_DENSE, n, n, M);
  NumericsMatrix* NM = (storage == NM_SPARSE) ? NM_copy_to_sparse(Md, 0.) : NM_copy(Md);
  Md->dense = NULL;
  NM_free(Md);
  MixedProblem* problem = mixedProblem_new_with_data(nb, NM, q);
  for (int b = 0; b < nb; b++) {
    const BlockSpec* B = &blocks[b];
    mixedProblem_set_block(problem, b, B->start, B->dim, B->ne, B->model);
    if (B->model == MIXED_MODEL_FRICTION_2D)
      mixedProblem_set_friction2d_params(problem, b, B->p1);
    if (B->model == MIXED_MODEL_FRICTION_3D)
      mixedProblem_set_friction3d_params(problem, b, B->p1);
    if (B->model == MIXED_MODEL_DRUCKER_PRAGER) {
      mixedProblem_set_druckerprager_params(problem, b, B->p1, B->p2);
      if (B->p3) mixedProblem_set_druckerprager_cohesion(problem, b, B->p3);
    }
    if (B->model == MIXED_MODEL_VON_MISES) mixedProblem_set_vonmises_params(problem, b, B->p1);
  }
  *NM_out = NM;
  return problem;
}

/* ------------------------------------------------------------------------------------------
 */
static void test_heterogeneous(NM_types storage) {
  printf("=== Friction 3D + Friction 2D + Drucker-Prager + Von Mises, %s M ===\n",
         storage == NM_SPARSE ? "sparse" : "dense");
  int n = 13;
  double M[169];
  for (int j = 0; j < n; j++)
    for (int i = 0; i < n; i++)
      M[i + j * n] = (i == j) ? 2.0 + 0.1 * i : 0.15 * sin(7.0 * i + 3.0 * j + 1.0);
  double q[13] = {-1., 0.6, -0.2, -0.9, 0.5, -1.1, -0.3, -1., -0.8, 0.3, 0.9, -1.2, 0.4};
  double mu3[1] = {0.4}, mu2[2] = {0.3, 0.5}, eta[1] = {0.5}, theta[1] = {0.2},
         sigma_y[1] = {0.3};
  BlockSpec blocks[4] = {{MIXED_MODEL_FRICTION_3D, 0, 3, 1, mu3, NULL, NULL},
                         {MIXED_MODEL_FRICTION_2D, 3, 2, 2, mu2, NULL, NULL},
                         {MIXED_MODEL_DRUCKER_PRAGER, 7, 3, 1, eta, theta, NULL},
                         {MIXED_MODEL_VON_MISES, 10, 3, 1, sigma_y, NULL, NULL}};
  double z_gs[13] = {0.}, z[13] = {0.}, w[13];
  NumericsMatrix* NM;
  MixedProblem* problem = problem_from(n, M, q, 4, blocks, storage, &NM);
  int info_gs = solve_with(problem, 0, z_gs, w, 1e-13, NULL);
  int info = solve_with(problem, 1, z, w, 1e-13, NULL);
  check(info == 0 && info_gs == 0, "both converged", 0.);
  double d = dist2(n, z, z_gs) / (1. + norm2(n, z_gs));
  check(d < 1e-10, "Newton = NSGS (relative)", d);
  check(mixed_residual(n, M, q, 4, blocks, z) < 1e-12, "natural-map residual",
        mixed_residual(n, M, q, 4, blocks, z));
  mixedProblem_free(problem);
  NM_free(NM);
  printf("\n");
}

/* ------------------------------------------------------------------------------------------
 */
static void test_coordinates(void) {
  printf(
      "=== Friction 2D + Von Mises plane stress (Voigt) + Drucker-Prager cohesion (Mandel) "
      "===\n");
  enum { N = 19 };
  srand(9);
  double M[N * N], q[N];
  for (int j = 0; j < N; j++)
    for (int i = 0; i < N; i++) M[i + j * N] = 0.08 * (2. * rand() / RAND_MAX - 1.);
  for (int i = 0; i < N; i++) M[i + i * N] += 1.5;
  for (int i = 0; i < N; i++) q[i] = 2. * (2. * rand() / RAND_MAX - 1.);
  q[0] = -1.;
  q[2] = -0.8;
  double mu[2] = {0.3, 0.5}, sigma_y[3] = {0.4, 0.6, 0.5};
  double eta[2] = {0.4, 0.5}, theta[2] = {0.1, 0.}, coh[2] = {0.05, 0.1};
  BlockSpec blocks[3] = {{MIXED_MODEL_FRICTION_2D, 0, 2, 2, mu, NULL, NULL},
                         {MIXED_MODEL_VON_MISES, 4, 3, 3, sigma_y, NULL, NULL},
                         {MIXED_MODEL_DRUCKER_PRAGER, 13, 3, 2, eta, theta, coh}};
  NumericsMatrix* NM;
  MixedProblem* problem = problem_from(N, M, q, 3, blocks, NM_DENSE, &NM);
  mixedProblem_set_vonmises_hypothesis(problem, 1, PLASTICITY_VONMISES_PLANE_STRESS);
  mixedProblem_set_stress_coordinates(problem, 1,
                                      PLASTICITY_STRESS_COORDINATES_CARTESIAN_VOIGT);
  mixedProblem_set_stress_coordinates(problem, 2,
                                      PLASTICITY_STRESS_COORDINATES_CARTESIAN_MANDEL);
  double z_gs[N] = {0.}, z[N] = {0.}, w[N];
  int info_gs = solve_with(problem, 0, z_gs, w, 1e-13, NULL);
  int info = solve_with(problem, 1, z, w, 1e-13, NULL);
  check(info == 0 && info_gs == 0, "both converged", 0.);
  double d = dist2(N, z, z_gs) / (1. + norm2(N, z_gs));
  check(d < 1e-10, "Newton = NSGS (relative)", d);
  mixedProblem_free(problem);
  NM_free(NM);
  printf("\n");
}

/* ------------------------------------------------------------------------------------------
 */
static void test_fem(const char* file) {
  printf("=== FEM problem %s: mixed Newton vs PLASTICITY_2D_NSN ===\n", file);
  char path[512];
  snprintf(path, sizeof path, "%s/%s", PLASTICITY_DATA_DIR, file);
  PlasticityProblem* P = plasticity_new_from_filename(path);
  if (!P) {
    check(0, "cannot read the data file", 0.);
    return;
  }
  int nc = P->numberOfCones, n = 3 * nc;
  double* s_ref = (double*)calloc(n, sizeof(double));
  double* w_ref = (double*)calloc(n, sizeof(double));
  SolverOptions* options = solver_options_create(PLASTICITY_2D_NSN);
  options->dparam[SICONOS_DPARAM_TOL] = 1e-10;
  clock_t t0 = clock();
  int info_ref = plasticity_2d_driver(P, s_ref, w_ref, options);
  printf("  PLASTICITY_2D_NSN: info = %d, iterations = %d, error = %.3e, %.3f s\n", info_ref,
         options->iparam[SICONOS_IPARAM_ITER_DONE], options->dparam[SICONOS_DPARAM_RESIDU],
         (double)(clock() - t0) / CLOCKS_PER_SEC);
  solver_options_delete(options);

  MixedProblem* problem = mixedProblem_new_with_data(1, P->M, P->q);
  if (P->model_type == PLASTICITY_MODEL_VON_MISES) {
    mixedProblem_set_block(problem, 0, 0, 3, nc, MIXED_MODEL_VON_MISES);
    mixedProblem_set_vonmises_params(problem, 0, P->model.von_mises->sigma_y);
    mixedProblem_set_vonmises_hypothesis(problem, 0, P->model.von_mises->hypothesis);
  } else {
    mixedProblem_set_block(problem, 0, 0, 3, nc, MIXED_MODEL_DRUCKER_PRAGER);
    mixedProblem_set_druckerprager_params(problem, 0, P->model.drucker_prager->eta,
                                          P->model.drucker_prager->theta);
    if (P->model.drucker_prager->cohesion)
      mixedProblem_set_druckerprager_cohesion(problem, 0, P->model.drucker_prager->cohesion);
  }
  mixedProblem_set_stress_coordinates(problem, 0, P->stress_coordinates);
  double* s = (double*)calloc(n, sizeof(double));
  double* w = (double*)calloc(n, sizeof(double));
  int info = solve_with(problem, 1, s, w, 1e-10, NULL);
  check(info_ref == 0 && info == 0, "both converged", 0.);
  double d = dist2(n, s, s_ref) / (1. + norm2(n, s_ref));
  check(d < 1e-7, "mixed Newton = PLASTICITY_2D_NSN (relative)", d);
  mixedProblem_free(problem);
  plasticityProblem_free(P);
  free(s);
  free(w);
  free(s_ref);
  free(w_ref);
  printf("\n");
}

int main(void) {
  test_heterogeneous(NM_DENSE);
  test_heterogeneous(NM_SPARSE);
  test_coordinates();
  test_fem("plasticity_2d_vonmises_strip_10.dat");
  test_fem("plasticity_2d_druckerprager_footing_fem_40.dat");
  printf("%d check(s) FAILED\n", failures);
  return failures ? 1 : 0;
}
