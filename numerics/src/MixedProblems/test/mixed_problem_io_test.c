// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*
 * Text files of MixedProblem (mixedProblem_printInFile / mixedProblem_newFromFile): a
 * problem with all the models (friction 2D/3D, rolling friction 2D/3D, Von Mises plane
 * stress in Voigt coordinates, Drucker-Prager with cohesion in Mandel coordinates), dense
 * and sparse M, is written, read back (the read problem owns its data), compared and solved:
 * same solution.
 */

#include "mixed_test_tools.h"

static int failures = 0;

static void check(int ok, const char* what, double value) {
  printf("  %-66s %12.4e  %s\n", what, value, ok ? "ok" : "FAILURE");
  if (!ok) failures++;
}

static int same_array(int n, const double* x, const double* y) {
  if (!x || !y) return x == y;
  for (int i = 0; i < n; i++)
    if (x[i] != y[i]) return 0;
  return 1;
}

static void test_round_trip(NM_types storage) {
  printf("=== write / read, all the models, %s M ===\n",
         storage == NM_SPARSE ? "sparse" : "dense");
  enum { N = 2 + 3 + 3 + 5 + 3 + 3 };
  double Md[N * N], q[N];
  for (int j = 0; j < N; j++)
    for (int i = 0; i < N; i++)
      Md[i + j * N] = (i == j) ? 2.0 + 0.1 * i : 0.1 * sin(7.0 * i + 3.0 * j + 1.0);
  for (int i = 0; i < N; i++) q[i] = cos(3.0 * i + 0.5) - 0.3;
  double mu2[1] = {0.3}, mu3[1] = {0.4}, mur2_mu[1] = {0.5}, mur2[1] = {0.1},
         mur3_mu[1] = {0.6}, mur3[1] = {0.05}, sigma_y[1] = {0.7}, eta[1] = {0.5},
         theta[1] = {0.2}, coh[1] = {0.1};
  NumericsMatrix* D = NM_create_with_data(NM_DENSE, N, N, Md);
  NumericsMatrix* M = (storage == NM_SPARSE) ? NM_copy_to_sparse(D, 0.) : NM_copy(D);
  D->dense = NULL;
  NM_free(D);
  MixedProblem* problem = mixedProblem_new_with_data(6, M, q);
  int r = 0;
  mixedProblem_set_block(problem, 0, r, 2, 1, MIXED_MODEL_FRICTION_2D);
  mixedProblem_set_friction2d_params(problem, 0, mu2);
  r += 2;
  mixedProblem_set_block(problem, 1, r, 3, 1, MIXED_MODEL_FRICTION_3D);
  mixedProblem_set_friction3d_params(problem, 1, mu3);
  r += 3;
  mixedProblem_set_block(problem, 2, r, 3, 1, MIXED_MODEL_ROLLING_FRICTION_2D);
  mixedProblem_set_rolling_friction2d_params(problem, 2, mur2_mu, mur2);
  r += 3;
  mixedProblem_set_block(problem, 3, r, 5, 1, MIXED_MODEL_ROLLING_FRICTION_3D);
  mixedProblem_set_rolling_friction3d_params(problem, 3, mur3_mu, mur3);
  r += 5;
  mixedProblem_set_block(problem, 4, r, 3, 1, MIXED_MODEL_VON_MISES);
  mixedProblem_set_vonmises_params(problem, 4, sigma_y);
  mixedProblem_set_vonmises_hypothesis(problem, 4, PLASTICITY_VONMISES_PLANE_STRESS);
  mixedProblem_set_stress_coordinates(problem, 4,
                                      PLASTICITY_STRESS_COORDINATES_CARTESIAN_VOIGT);
  r += 3;
  mixedProblem_set_block(problem, 5, r, 3, 1, MIXED_MODEL_DRUCKER_PRAGER);
  mixedProblem_set_druckerprager_params(problem, 5, eta, theta);
  mixedProblem_set_druckerprager_cohesion(problem, 5, coh);
  mixedProblem_set_stress_coordinates(problem, 5,
                                      PLASTICITY_STRESS_COORDINATES_CARTESIAN_MANDEL);

  const char* file = "mixed_problem_io_test.dat";
  check(mixedProblem_printInFilename(problem, file) == 0, "written", 0.);
  MixedProblem* read = mixedProblem_new_from_filename(file);
  check(read != NULL, "read", 0.);
  if (!read) {
    mixedProblem_free(problem);
    NM_free(M);
    return;
  }
  int same = read->num_blocks == problem->num_blocks &&
             read->total_dimension == problem->total_dimension && read->owns_data == 1;
  for (int b = 0; b < problem->num_blocks && same; b++) {
    MixedProblemBlock *x = &problem->blocks[b], *y = &read->blocks[b];
    same = x->model_type == y->model_type && x->start_index == y->start_index &&
           x->dimension == y->dimension && x->num_elements == y->num_elements &&
           x->stress_coordinates == y->stress_coordinates;
  }
  check(same, "blocks (model, rows, coordinates)", 0.);
  check(read->blocks[4].model.von_mises->hypothesis == PLASTICITY_VONMISES_PLANE_STRESS &&
            same_array(1, read->blocks[4].model.von_mises->sigma_y, sigma_y),
        "Von Mises: hypothesis, sigma_y", 0.);
  check(same_array(1, read->blocks[5].model.drucker_prager->eta, eta) &&
            same_array(1, read->blocks[5].model.drucker_prager->theta, theta) &&
            same_array(1, read->blocks[5].model.drucker_prager->cohesion, coh),
        "Drucker-Prager: eta, theta, cohesion", 0.);
  check(same_array(1, read->blocks[3].model.rolling_friction3d->mur, mur3) &&
            same_array(1, read->blocks[0].model.friction2d->mu, mu2),
        "friction and rolling friction coefficients", 0.);
  check(same_array(N, read->q, q) && read->M->storageType == M->storageType &&
            NM_equal(read->M, M),
        "q and M (storage, values)", 0.);

  double z1[N] = {0.}, z2[N] = {0.}, w[N];
  SolverOptions* options = (SolverOptions*)malloc(sizeof(SolverOptions));
  mixedProblem_NSGS_set_default_solver_options(problem, options);
  options->dparam[SICONOS_MIXED_DPARAM_TOL] = 1e-12;
  int info1 = mixedProblem_driver(problem, z1, w, options);
  int info2 = mixedProblem_driver(read, z2, w, options);
  solver_options_delete(options);
  check(info1 == 0 && info2 == 0 && dist2(N, z1, z2) == 0., "same solution", dist2(N, z1, z2));
  mixedProblem_free(read); /* frees M, q and the parameters (owns_data) */
  mixedProblem_free(problem);
  NM_free(M);
  remove(file);
  printf("\n");
}

int main(void) {
  test_round_trip(NM_DENSE);
  test_round_trip(NM_SPARSE);
  printf("%d check(s) FAILED\n", failures);
  return failures ? 1 : 0;
}
