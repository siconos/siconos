// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*
 * Solutions of the mixed problems dumped from the FEM
 * example siconos-tutorials mechanics/FEM/Plasticity/BlockOnRoughFloor
 * (fem::nonsmooth_formulations::Plasticity::setProblemDump): an elasto-plastic block (T3,
 * plane strain Mohr-Coulomb c = 1e4, phi = psi = 25 degrees, 256 elements) compressed
 * between a rigid platen and a rough floor (h = 0.05).
 *
 * Each problem is condensed on the contact reactions and the stresses (non-symmetric M,
 * 836 unknowns): block 0, FRICTION_2D, 34 contacts (z = impulses (r_N, r_T); the 17 floor
 * contacts, then the 17 platen contacts); block 1, DRUCKER_PRAGER with cohesion, Mandel
 * coordinates, 256 elements (z = physical stresses (sxx, syy, sqrt2 sxy)).
 *
 * - mixed_block_on_rough_floor_mu0.3_10.dat: mu = mu_top = 0.3, step 10 (stick and slip
 *   on both faces, plastic zone spreading);
 * - mixed_block_on_rough_floor_mu0_30.dat: mu = mu_top = 0, step 30, at the collapse load
 *   (every element plastic, a free mechanism: the plastic flow is undetermined);
 * - mixed_block_on_rough_floor_mutop10_20.dat: mu = 0.3, mu_top = 10 (the platen contacts
 *   stick), step 20 (the hardest from a cold start).
 *
 * The same files are solved by the collection mixed_TEST_NSN_COLLECTION_1
 * (data_collection_1.c, test_nsn_1.c: convergence of SICONOS_MIXED_NSN variants). Here, from a
 * cold start (z = 0; the FEM example warm-starts with the previous step), with the default
 * options of SICONOS_MIXED_NSN: number of iterations, quasi-static equilibrium (floor impulse
 * = platen impulse) and, at the collapse load, uniform uniaxial stress sxx = sxy = 0, syy = -2
 * c cos(phi) / (1 - sin(phi)), with c and phi taken from the Drucker-Prager parameters of the
 * file (eta = sin(phi), cohesion = sqrt2 c cos(phi)).
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "MixedProblem.h"
#include "MixedProblems_options.h"
#include "NumericsVerbose.h"
#include "SolverOptions.h"

#define TOLERANCE 1e-10

static int failures = 0;

static void check(int ok, const char* what, double value) {
  printf("  %-60s %12.4e  %s\n", what, value, ok ? "ok" : "FAILURE");
  if (!ok) failures++;
}

/* MIXED_NSN (default options) from z = 0; returns the iterations, -1 on failure */
static int solve(MixedProblem* problem, double* z) {
  int n = problem->total_dimension;
  double* w = (double*)calloc((size_t)n, sizeof(double));
  for (int i = 0; i < n; i++) z[i] = 0.;
  SolverOptions* options = solver_options_create(SICONOS_MIXED_NSN);
  options->iparam[SICONOS_IPARAM_MAX_ITER] = 200;
  options->dparam[SICONOS_DPARAM_TOL] = TOLERANCE;
  int info = mixedProblem_driver(problem, z, w, options);
  int iterations = options->iparam[SICONOS_IPARAM_ITER_DONE];
  printf("  MIXED_NSN: info = %d, iterations = %3d, error = %.2e\n", info, iterations,
         options->dparam[SICONOS_DPARAM_RESIDU]);
  solver_options_delete(options);
  free(w);
  return info == 0 ? iterations : -1;
}

/* max_iterations: bound on the Newton iterations with the default factor (measured + margin)
 */
static void test_file(const char* file, int max_iterations, int collapse) {
  printf("=== %s ===\n", file);
  MixedProblem* problem = mixedProblem_new_from_filename(file);
  check(problem != NULL, "read", 0.);
  if (!problem) return;
  int ok = problem->num_blocks == 2 &&
           problem->blocks[0].model_type == MIXED_MODEL_FRICTION_2D &&
           problem->blocks[1].model_type == MIXED_MODEL_DRUCKER_PRAGER &&
           problem->blocks[1].model.drucker_prager->cohesion != NULL;
  check(ok, "blocks: FRICTION_2D, DRUCKER_PRAGER with cohesion", problem->num_blocks);
  if (!ok) {
    mixedProblem_free(problem);
    return;
  }
  int n = problem->total_dimension;
  double* z = (double*)malloc((size_t)n * sizeof(double));

  int iterations = solve(problem, z);
  check(iterations >= 0 && iterations <= max_iterations, "converged (iterations)", iterations);

  /* quasi-static equilibrium: the floor carries the platen force */
  const MixedProblemBlock* contacts = &problem->blocks[0];
  int nc = contacts->num_elements;
  double floor = 0., platen = 0.;
  for (int c = 0; c < nc; c++) {
    double rN = z[contacts->start_index + 2 * c];
    if (c < nc / 2)
      floor += rN;
    else
      platen += rN;
  }
  check(fabs(floor - platen) <= 1e-3 * platen, "floor impulse - platen impulse (relative)",
        fabs(floor - platen) / platen);

  if (collapse) {
    const MixedProblemBlock* stresses = &problem->blocks[1];
    double sin_phi = stresses->model.drucker_prager->eta[0];
    double c_cos_phi = stresses->model.drucker_prager->cohesion[0] / sqrt(2.);
    double limit = 2. * c_cos_phi / (1. - sin_phi);
    int ne = stresses->num_elements;
    double mean[3] = {0., 0., 0.};
    for (int e = 0; e < ne; e++)
      for (int k = 0; k < 3; k++) mean[k] += z[stresses->start_index + 3 * e + k] / ne;
    double spread = 0.;
    for (int e = 0; e < ne; e++)
      for (int k = 0; k < 3; k++)
        spread = fmax(spread, fabs(z[stresses->start_index + 3 * e + k] - mean[k]));
    printf("  limit stress 2 c cos(phi) / (1 - sin(phi)) = %.10g\n", limit);
    check(fabs(-mean[1] / limit - 1.) <= 1e-8, "mean syy / limit stress + 1",
          fabs(-mean[1] / limit - 1.));
    check(fabs(mean[0]) + fabs(mean[2]) <= 1e-8 * limit, "mean |sxx| + |sqrt2 sxy| / limit",
          (fabs(mean[0]) + fabs(mean[2])) / limit);
    check(spread <= 1e-4 * limit, "max |stress - mean| / limit (uniform)", spread / limit);
  }
  free(z);
  mixedProblem_free(problem);
}

int main(void) {
  numerics_set_verbose(0);
  test_file("./data/mixed_block_on_rough_floor_mu0.3_10.dat", 30, 0);
  test_file("./data/mixed_block_on_rough_floor_mu0_30.dat", 30, 1);
  test_file("./data/mixed_block_on_rough_floor_mutop10_20.dat", 120, 0);
  printf("failures: %d\n", failures);
  return failures ? 1 : 0;
}
