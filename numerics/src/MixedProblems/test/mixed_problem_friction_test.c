// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*
 * Tests of the friction blocks of MixedProblem and of the storage of M:
 *  - friction 2D and 3D blocks with several contacts (one block vs one block per contact);
 *  - rolling friction 2D and 3D blocks;
 *  - blocks of different dimensions (generic extraction of the diagonal blocks);
 *  - dense and sparse (NM_SPARSE) storage of M;
 *  - warm start: the input z is the initial guess;
 *  - local solvers chosen per block (options->internalSolvers[b]);
 *  - scaling of the error: independent of the units of w ((kappa M, kappa q)) and of the
 *    scale of z ((M, lambda q), lambda z); NO scaling = sqrt(sum of the unitary errors).
 * The matrices are non-symmetric, diagonally dominant. Solutions are checked with the
 * natural-map residual of each element (unitary error functions of the single-model solvers),
 * w against M z + q, and against each other.
 */

#include "FrictionContact_options.h"
#include "Plasticity_options.h"
#include "mixed_test_tools.h"

/* Non-symmetric diagonally dominant n x n matrix (dense, column-major). */
static double* test_matrix(int n) {
  double* M = (double*)calloc((size_t)n * n, sizeof(double));
  for (int j = 0; j < n; j++)
    for (int i = 0; i < n; i++)
      M[i + j * n] = (i == j) ? 2.0 + 0.1 * i : 0.15 * sin(7.0 * i + 3.0 * j + 1.0);
  return M;
}

/* Solve the same problem with two block decompositions (and/or storages), check both and
   compare the solutions. */
static int solve_and_compare(const char* name, int n, double* M, double* q, int nb1,
                             const BlockSpec* blocks1, NM_types storage1, int nb2,
                             const BlockSpec* blocks2, NM_types storage2) {
  char name1[256], name2[256];
  snprintf(name1, sizeof name1, "%s (1)", name);
  snprintf(name2, sizeof name2, "%s (2), compared with (1)", name);
  double* z1 = (double*)calloc(n, sizeof(double));
  double* z2 = (double*)calloc(n, sizeof(double));
  double* w = (double*)calloc(n, sizeof(double));
  int info = solve_mixed(n, M, q, nb1, blocks1, z1, w, storage1);
  int failures = check_solution(name1, info, n, M, q, nb1, blocks1, z1, w, NULL, 0.);
  info = solve_mixed(n, M, q, nb2, blocks2, z2, w, storage2);
  failures += check_solution(name2, info, n, M, q, nb2, blocks2, z2, w, z1, 1e-8);
  free(z1);
  free(z2);
  free(w);
  return failures;
}

/* Friction 2D, 3 contacts: one block with 3 contacts vs 3 blocks. */
static int test_friction2d_contacts(void) {
  printf("=== Friction 2D, 3 contacts: one block vs one block per contact ===\n");
  int n = 6;
  double* M = test_matrix(n);
  double q[6] = {-1., 0.5, -0.8, -1.2, 0.4, 0.1};
  double mu[3] = {0.3, 0.5, 0.2};
  BlockSpec one[1] = {{MIXED_MODEL_FRICTION_2D, 0, 2, 3, mu, NULL}};
  BlockSpec per_contact[3];
  for (int c = 0; c < 3; c++)
    per_contact[c] = (BlockSpec){MIXED_MODEL_FRICTION_2D, 2 * c, 2, 1, &mu[c], NULL};
  int failures = solve_and_compare("friction2d_contacts", n, M, q, 3, per_contact, NM_DENSE, 1,
                                   one, NM_DENSE);
  free(M);
  return failures;
}

/* Friction 3D, 3 contacts: one block vs 3 blocks, then dense vs sparse M. */
static int test_friction3d_contacts(void) {
  printf("=== Friction 3D, 3 contacts: one block vs one block per contact ===\n");
  int n = 9;
  double* M = test_matrix(n);
  double q[9] = {-1., 0.8, -0.3, -0.5, -0.6, 0.4, 0.7, 0.2, -0.1};
  double mu[3] = {0.4, 0.6, 0.3};
  BlockSpec one[1] = {{MIXED_MODEL_FRICTION_3D, 0, 3, 3, mu, NULL}};
  BlockSpec per_contact[3];
  for (int c = 0; c < 3; c++)
    per_contact[c] = (BlockSpec){MIXED_MODEL_FRICTION_3D, 3 * c, 3, 1, &mu[c], NULL};
  int failures = solve_and_compare("friction3d_contacts", n, M, q, 3, per_contact, NM_DENSE, 1,
                                   one, NM_DENSE);
  printf("=== Friction 3D, 3 contacts: dense vs sparse M ===\n");
  failures +=
      solve_and_compare("friction3d_sparse", n, M, q, 1, one, NM_DENSE, 1, one, NM_SPARSE);
  free(M);
  return failures;
}

/* Blocks of different dimensions: Friction 3D (1 contact), Friction 2D (2 contacts),
   Mohr-Coulomb (1 cone). The element rows are not multiples of the element dimension, so the
   generic NM_extract_diag_block is used. Dense vs sparse M. */
static int test_heterogeneous_blocks(void) {
  printf("=== Friction 3D + Friction 2D (2 contacts) + Mohr-Coulomb: dense vs sparse M ===\n");
  int n = 10;
  double* M = test_matrix(n);
  double q[10] = {-1., 0.6, -0.2, -0.9, 0.5, -1.1, -0.3, -1., -0.8, 0.3};
  double mu3[1] = {0.4}, mu2[2] = {0.3, 0.5}, eta[1] = {0.5}, theta[1] = {0.2};
  BlockSpec blocks[3] = {{MIXED_MODEL_FRICTION_3D, 0, 3, 1, mu3, NULL},
                         {MIXED_MODEL_FRICTION_2D, 3, 2, 2, mu2, NULL},
                         {MIXED_MODEL_DRUCKER_PRAGER, 7, 3, 1, eta, theta}};
  int failures = solve_and_compare("heterogeneous_blocks", n, M, q, 3, blocks, NM_DENSE, 3,
                                   blocks, NM_SPARSE);
  free(M);
  return failures;
}

/* Warm start: solving again from the solution stops at once (same solution); from a perturbed
   solution, fewer iterations than from z = 0. */
static int test_warm_start(void) {
  printf("=== Warm start (Friction 3D + Friction 2D + Mohr-Coulomb) ===\n");
  int n = 10;
  double* M = test_matrix(n);
  double q[10] = {-1., 0.6, -0.2, -0.9, 0.5, -1.1, -0.3, -1., -0.8, 0.3};
  double mu3[1] = {0.4}, mu2[2] = {0.3, 0.5}, eta[1] = {0.5}, theta[1] = {0.2};
  BlockSpec blocks[3] = {{MIXED_MODEL_FRICTION_3D, 0, 3, 1, mu3, NULL},
                         {MIXED_MODEL_FRICTION_2D, 3, 2, 2, mu2, NULL},
                         {MIXED_MODEL_DRUCKER_PRAGER, 7, 3, 1, eta, theta}};
  double z[10] = {0.}, z_cold[10], w[10] = {0.};
  int info = solve_mixed(n, M, q, 3, blocks, z, w, NM_DENSE);
  int failures = check_solution("warm_start (cold)", info, n, M, q, 3, blocks, z, w, NULL, 0.);
  int it_cold = mixed_last_iterations;
  memcpy(z_cold, z, sizeof z);

  info = solve_mixed(n, M, q, 3, blocks, z, w, NM_DENSE);
  failures += check_solution("warm_start (from the solution)", info, n, M, q, 3, blocks, z, w,
                             z_cold, 1e-10);
  if (mixed_last_iterations > 2) {
    printf("  FAILURE: %d iterations from the solution (expected <= 2)\n",
           mixed_last_iterations);
    failures++;
  }

  for (int i = 0; i < n; i++) z[i] = z_cold[i] * (1.0 + 1e-3 * sin(3.0 * i));
  info = solve_mixed(n, M, q, 3, blocks, z, w, NM_DENSE);
  failures += check_solution("warm_start (from a perturbed solution)", info, n, M, q, 3,
                             blocks, z, w, z_cold, 1e-8);
  if (mixed_last_iterations >= it_cold) {
    printf("  FAILURE: %d iterations from a perturbed solution, %d from z = 0\n",
           mixed_last_iterations, it_cold);
    failures++;
  }
  free(M);
  return failures;
}

/* Local solvers chosen per block: friction 3D and Drucker-Prager (Newton, return mapping,
   one projection step), Von Mises (return mapping, fixed point, Newton, one projection
   step); same solution as with the default local solvers. */
static int test_local_solvers(void) {
  printf(
      "=== Local solvers per block (Friction 3D + Friction 2D + Mohr-Coulomb + Von Mises) "
      "===\n");
  int n = 13;
  double* M = test_matrix(n);
  double q[13] = {-1., 0.6, -0.2, -0.9, 0.5, -1.1, -0.3, -1., -0.8, 0.3, 0.9, -1.2, 0.4};
  double mu3[1] = {0.4}, mu2[2] = {0.3, 0.5}, eta[1] = {0.5}, theta[1] = {0.2},
         sigma_y[1] = {0.3};
  BlockSpec blocks[4] = {{MIXED_MODEL_FRICTION_3D, 0, 3, 1, mu3, NULL},
                         {MIXED_MODEL_FRICTION_2D, 3, 2, 2, mu2, NULL},
                         {MIXED_MODEL_DRUCKER_PRAGER, 7, 3, 1, eta, theta},
                         {MIXED_MODEL_VON_MISES, 10, 3, 1, sigma_y, NULL}};
  const int choices[5][4] = {
      {0, 0, 0, 0}, /* defaults */
      {PLASTICITY_2D_ONECONE_DRUCKERPRAGER_RETURN_MAPPING, 0,
       PLASTICITY_2D_ONECONE_DRUCKERPRAGER_RETURN_MAPPING,
       PLASTICITY_2D_ONECONE_VONMISES_RETURN_MAPPING},
      {SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnCone, 0,
       PLASTICITY_2D_ONECONE_ProjectionOnCone, PLASTICITY_2D_ONECONE_ProjectionOnCone},
      {PLASTICITY_2D_ONECONE_DRUCKERPRAGER_NSN, 0, PLASTICITY_2D_ONECONE_DRUCKERPRAGER_NSN,
       PLASTICITY_2D_ONECONE_VONMISES_NSN},
      {0, 0, 0, PLASTICITY_2D_ONECONE_VONMISES_FP}};
  const char* names[5] = {"defaults", "return mappings", "projection steps", "Newton",
                          "Von Mises fixed point"};
  double z_ref[13], z[13], w[13];
  int failures = 0;
  for (int k = 0; k < 5; k++) {
    char name[128];
    snprintf(name, sizeof name, "local_solvers (%s)", names[k]);
    memset(z, 0, sizeof z);
    mixed_local_solver_ids = choices[k];
    int info = solve_mixed(n, M, q, 4, blocks, z, w, NM_DENSE);
    failures += check_solution(name, info, n, M, q, 4, blocks, z, w, k ? z_ref : NULL, 1e-8);
    if (!k) memcpy(z_ref, z, sizeof z);
  }
  mixed_local_solver_ids = NULL;
  free(M);
  return failures;
}

static double error_of(int n, double* M, double* q, int nb, const BlockSpec* blocks,
                       const double* z, int norm_id, int rho_mode) {
  NumericsMatrix* Md = NM_create_with_data(NM_DENSE, n, n, M);
  MixedProblem* problem = mixedProblem_new_with_data(nb, Md, q);
  for (int b = 0; b < nb; b++) {
    const BlockSpec* B = &blocks[b];
    mixedProblem_set_block(problem, b, B->start, B->dim, B->ne, B->model);
    if (B->model == MIXED_MODEL_FRICTION_2D)
      mixedProblem_set_friction2d_params(problem, b, B->p1);
    if (B->model == MIXED_MODEL_FRICTION_3D)
      mixedProblem_set_friction3d_params(problem, b, B->p1);
    if (B->model == MIXED_MODEL_DRUCKER_PRAGER)
      mixedProblem_set_druckerprager_params(problem, b, B->p1, B->p2);
    if (B->model == MIXED_MODEL_VON_MISES) mixedProblem_set_vonmises_params(problem, b, B->p1);
  }
  SolverOptions* options = (SolverOptions*)malloc(sizeof(SolverOptions));
  mixedProblem_NSGS_set_default_solver_options(problem, options);
  options->iparam[SICONOS_MIXED_IPARAM_SCALING_NORM] = norm_id;
  options->iparam[SICONOS_MIXED_IPARAM_SCALING_RHO] = rho_mode;
  double zc[16], w[16], error;
  memcpy(zc, z, (size_t)n * sizeof(double));
  mixedProblem_compute_error(problem, zc, w, 0., options, &error);
  solver_options_delete(options);
  mixedProblem_free(problem);
  Md->dense = NULL;
  NM_free(Md);
  return error;
}

static int test_error_scaling(void) {
  printf(
      "=== Scaling of the error (Friction 3D + Friction 2D + Mohr-Coulomb + Von Mises) ===\n");
  int n = 13, failures = 0;
  double* M = test_matrix(n);
  double* Mk = test_matrix(n);
  double q[13] = {-1., 0.6, -0.2, -0.9, 0.5, -1.1, -0.3, -1., -0.8, 0.3, 0.9, -1.2, 0.4};
  double qk[13], ql[13], z[13], zl[13];
  const double kappa = 1e-6, lambda = 1e4;
  double mu3[1] = {0.4}, mu2[2] = {0.3, 0.5}, eta[1] = {0.5}, theta[1] = {0.2},
         sigma_y[1] = {0.3}, sigma_yl[1] = {0.3 * lambda};
  BlockSpec blocks[4] = {{MIXED_MODEL_FRICTION_3D, 0, 3, 1, mu3, NULL},
                         {MIXED_MODEL_FRICTION_2D, 3, 2, 2, mu2, NULL},
                         {MIXED_MODEL_DRUCKER_PRAGER, 7, 3, 1, eta, theta},
                         {MIXED_MODEL_VON_MISES, 10, 3, 1, sigma_y, NULL}};
  BlockSpec blocks_l[4] = {
      blocks[0], blocks[1], blocks[2], {MIXED_MODEL_VON_MISES, 10, 3, 1, sigma_yl, NULL}};
  for (int i = 0; i < n * n; i++) Mk[i] *= kappa;
  for (int i = 0; i < n; i++) {
    z[i] = 3. + 2. * sin(5.0 * i); /* norms > 1 */
    zl[i] = lambda * z[i];
    qk[i] = kappa * q[i];
    ql[i] = lambda * q[i];
  }
  double e = error_of(n, M, q, 4, blocks, z, NATURAL_MAP_ERROR_NORM_EUCLIDEAN,
                      NATURAL_MAP_ERROR_RHO_BLOCK);
  double ek = error_of(n, Mk, qk, 4, blocks, z, NATURAL_MAP_ERROR_NORM_EUCLIDEAN,
                       NATURAL_MAP_ERROR_RHO_BLOCK);
  double el = error_of(n, M, ql, 4, blocks_l, zl, NATURAL_MAP_ERROR_NORM_EUCLIDEAN,
                       NATURAL_MAP_ERROR_RHO_BLOCK);
  double ek1 = error_of(n, Mk, qk, 4, blocks, z, NATURAL_MAP_ERROR_NORM_EUCLIDEAN,
                        NATURAL_MAP_ERROR_RHO_ONE);
  double e1 = error_of(n, M, q, 4, blocks, z, NATURAL_MAP_ERROR_NORM_EUCLIDEAN,
                       NATURAL_MAP_ERROR_RHO_ONE);
  double a =
      error_of(n, M, q, 4, blocks, z, NATURAL_MAP_ERROR_NORM_NO, NATURAL_MAP_ERROR_RHO_ONE);
  double al = error_of(n, M, ql, 4, blocks_l, zl, NATURAL_MAP_ERROR_NORM_NO,
                       NATURAL_MAP_ERROR_RHO_ONE);
  printf("  error %.6e, (kappa M, kappa q) %.6e, (M, lambda q) %.6e\n", e, ek, el);
  if (!(fabs(ek / e - 1.) < 1e-10 && fabs(el / e - 1.) < 1e-10)) {
    printf("  FAILURE: the default error depends on the units of w or on the scale of z\n");
    failures++;
  }
  if (!(fabs(ek1 / e1 - 1.) > 0.1)) {
    printf("  FAILURE: with rho = 1 the error should depend on the units of w\n");
    failures++;
  }
  if (!(fabs(al / a - lambda) < 1e-8 * lambda)) {
    printf("  FAILURE: the absolute error should be multiplied by lambda (%e)\n", al / a);
    failures++;
  }
  printf("Test error_scaling: %s\n\n", failures ? "FAILED" : "PASSED");
  free(M);
  free(Mk);
  return failures;
}

/* Rolling friction 2D contact (dimension 3) coupled with a friction 2D contact. */
static int test_rolling_friction2d(void) {
  printf("=== Rolling friction 2D + Friction 2D ===\n");
  int n = 5;
  double* M = test_matrix(n);
  double q[5] = {-1., 0.5, 0.3, -0.7, 0.4};
  double mu[1] = {0.4}, mur[1] = {0.1}, mu2[1] = {0.3};
  BlockSpec blocks[2] = {{MIXED_MODEL_ROLLING_FRICTION_2D, 0, 3, 1, mu, mur},
                         {MIXED_MODEL_FRICTION_2D, 3, 2, 1, mu2, NULL}};
  double z[5] = {0.}, w[5] = {0.};
  int info = solve_mixed(n, M, q, 2, blocks, z, w, NM_DENSE);
  int failures =
      check_solution("rolling_friction2d", info, n, M, q, 2, blocks, z, w, NULL, 0.);
  free(M);
  return failures;
}

/* Rolling friction 3D contact (dimension 5) coupled with a friction 3D contact. */
static int test_rolling_friction3d(void) {
  printf("=== Rolling friction 3D + Friction 3D ===\n");
  int n = 8;
  double* M = test_matrix(n);
  double q[8] = {-1., 0.5, -0.2, 0.3, -0.1, -0.8, 0.4, 0.2};
  double mu[1] = {0.4}, mur[1] = {0.1}, mu3[1] = {0.3};
  BlockSpec blocks[2] = {{MIXED_MODEL_ROLLING_FRICTION_3D, 0, 5, 1, mu, mur},
                         {MIXED_MODEL_FRICTION_3D, 5, 3, 1, mu3, NULL}};
  double z[8] = {0.}, w[8] = {0.};
  int info = solve_mixed(n, M, q, 2, blocks, z, w, NM_DENSE);
  int failures =
      check_solution("rolling_friction3d", info, n, M, q, 2, blocks, z, w, NULL, 0.);
  free(M);
  return failures;
}

int main(void) {
  int failures = 0;
  failures += test_friction2d_contacts();
  failures += test_friction3d_contacts();
  failures += test_heterogeneous_blocks();
  failures += test_warm_start();
  failures += test_local_solvers();
  failures += test_error_scaling();
  failures += test_rolling_friction2d();
  failures += test_rolling_friction3d();
  printf("%d test(s) FAILED\n", failures);
  return failures ? 1 : 0;
}
