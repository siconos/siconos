// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/* Global semi-smooth Newton (PLASTICITY_2D_NSN) on the data files of the Plasticity tests:
   Drucker-Prager footing problems (dilatancy theta > 0: natural-map merit; theta = 0: QP
   merit), Von Mises footing, small examples, FEM strip and footing problems. Both
   globalizations (default only for the FEM footing):
   full Newton steps with watchdog (default; the one-cone footing_1 problem cycles and
   needs the watchdog) and merit function only. Checks the convergence at 1e-10 from a zero
   initial guess, and the error recomputed by plasticity_2d_compute_error.
   Newton systems condensed on the velocities (PLASTICITY_NSN_NEWTON_SYSTEM_VELOCITY) with the
   Schur structure A = I, B_1 = I, C = blockdiag(M), B_2 = C - M (C - B_2 A^{-1} B_1 = M):
   watchdog on every file (the files in Cartesian coordinates, with a cohesion or the plane
   stress Von Mises model check the change of variables of the driver). */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "NonSmoothDrivers.h"
#include "NumericsMatrix.h"
#include "NumericsVerbose.h"
#include "PlasticityProblem.h"
#include "Plasticity_options.h"
#include "SolverOptions.h"
#include "plasticity_2d_compute_error.h"

#define TOLERANCE 1e-10
#define MAX_ITER 300
/* The error is recomputed on the given problem, whereas the solver measures it on the problem
   it solves (after the change of variables and the cohesion shift of plasticity_2d_driver).
   The round-off of these transformations, of order eps |a|, is divided by the scale of the
   nearly unloaded elements, at least delta max_e s_e (delta = 1e-8,
   NATURAL_MAP_ERROR_DEFAULT_DELTA): the floor of the recomputed error is ~eps / delta. */
#define RECHECK_TOLERANCE 1e-8

/* Schur structure of M with A = I, B_1 = I, C = blockdiag(M), B_2 = C - M */
static PlasticitySchurStructure* schur_of(PlasticityProblem* problem) {
  int nc = problem->numberOfCones, n = 3 * nc;
  PlasticitySchurStructure* s =
      (PlasticitySchurStructure*)calloc(1, sizeof(PlasticitySchurStructure));
  s->n_v = n;
  s->C = (double*)malloc((size_t)(9 * nc) * sizeof(double));
  NumericsMatrix* Cm = NM_create(NM_SPARSE, n, n);
  NumericsMatrix* Id = NM_create(NM_SPARSE, n, n);
  NM_triplet_alloc(Cm, 9 * nc);
  NM_triplet_alloc(Id, n);
  for (int e = 0; e < nc; e++) {
    double* block = &s->C[9 * e];
    NM_copy_diag_block3(problem->M, e, &block);
    for (int i = 0; i < 3; i++) {
      NM_zentry(Id, 3 * e + i, 3 * e + i, 1.0, 0.0);
      for (int j = 0; j < 3; j++) NM_zentry(Cm, 3 * e + i, 3 * e + j, block[i + 3 * j], 0.0);
    }
  }
  NumericsMatrix* M =
      (problem->M->storageType == NM_SPARSE) ? problem->M : NM_copy_to_sparse(problem->M, 0.0);
  s->B2 = NM_add(1.0, Cm, -1.0, M);
  if (M != problem->M) NM_free(M);
  NM_free(Cm);
  s->A = Id;
  s->B1 = NM_copy(Id);
  return s;
}

static void schur_free(PlasticitySchurStructure* s) {
  plasticitySchurStructure_clear_workspace(s);
  NM_free(s->A);
  NM_free(s->B1);
  NM_free(s->B2);
  free(s->C);
  free(s);
}

static int test_file_system(const char* filename, int globalization, int velocity) {
  PlasticityProblem* problem = plasticity_new_from_filename(filename);
  if (!problem) return 1;
  if (velocity) problem->schur = schur_of(problem);
  int n = 3 * problem->numberOfCones;
  double* stress = (double*)calloc((size_t)n, sizeof(double));
  double* w = (double*)calloc((size_t)n, sizeof(double));
  SolverOptions* options = solver_options_create(PLASTICITY_2D_NSN);
  options->dparam[SICONOS_DPARAM_TOL] = TOLERANCE;
  options->iparam[SICONOS_IPARAM_MAX_ITER] = MAX_ITER;
  options->iparam[PLASTICITY_NSN_GLOBALIZATION] = globalization;
  options->iparam[PLASTICITY_NSN_NEWTON_SYSTEM] =
      velocity ? PLASTICITY_NSN_NEWTON_SYSTEM_VELOCITY : PLASTICITY_NSN_NEWTON_SYSTEM_AUTO;
  int info = plasticity_2d_driver(problem, stress, w, options);
  double error = 0.;
  plasticity_2d_compute_error(problem, stress, w, RECHECK_TOLERANCE, options, 0., &error);
  printf("%-50s %-8s %-8s %4d cones: info %d, %3d iterations, error %.2e\n", filename,
         globalization == PLASTICITY_NSN_GLOBALIZATION_MERIT ? "merit" : "watchdog",
         velocity ? "velocity" : "reduced", problem->numberOfCones, info,
         options->iparam[SICONOS_IPARAM_ITER_DONE], error);
  int failed = info != 0 || error > RECHECK_TOLERANCE;
  if (velocity) {
    /* the same problem solved again from zero: with the pattern and the factorization kept in
       the Schur structure by the first solve (PLASTICITY_NSN_NEWTON_FACTORIZATION_REUSE),
       then with a new factorization at each iteration; same stresses */
    double* stress2 = (double*)calloc((size_t)n, sizeof(double));
    double scale = 0., diff = 0.;
    for (int i = 0; i < n; i++) scale = fmax(scale, fabs(stress[i]));
    for (int k = 0; k < 2; k++) {
      for (int i = 0; i < n; i++) stress2[i] = w[i] = 0.;
      options->iparam[PLASTICITY_NSN_NEWTON_FACTORIZATION] =
          k ? PLASTICITY_NSN_NEWTON_FACTORIZATION_NEW
            : PLASTICITY_NSN_NEWTON_FACTORIZATION_REUSE;
      int info2 = plasticity_2d_driver(problem, stress2, w, options);
      for (int i = 0; i < n; i++) diff = fmax(diff, fabs(stress2[i] - stress[i]));
      failed += info2 != 0;
    }
    printf(
        "%-50s %-8s %-8s same stresses after a second solve (kept factorization) and a new "
        "factorization: max difference %.2e (scale %.2e)\n",
        filename, "", "", diff, scale);
    failed += diff > 1e-6 * (scale > 0. ? scale : 1.);
    free(stress2);
  }
  solver_options_delete(options);
  if (problem->schur) schur_free(problem->schur);
  free(stress);
  free(w);
  plasticityProblem_free(problem);
  return failed;
}

static int test_file(const char* filename, int globalization) {
  return test_file_system(filename, globalization, 0);
}

int main(void) {
  numerics_set_verbose(0);
  int failed = 0;
  const char* files[] = {"./data/plasticity_2d_example1.dat",
                         "./data/plasticity_2d_example1_theta0.dat",
                         "./data/plasticity_2d_footing_1.dat",
                         "./data/plasticity_2d_footing_100.dat",
                         "./data/plasticity_2d_footing_100_theta0.dat",
                         "./data/plasticity_2d_footing_100_theta0.05.dat",
                         "./data/plasticity_2d_vonmises_example1.dat",
                         "./data/plasticity_2d_vonmises_footing_100.dat",
                         "./data/plasticity_2d_vonmises_strip_4.dat",
                         "./data/plasticity_2d_vonmises_strip_10.dat",
                         "./data/plasticity_2d_vonmises_strip_100.dat"};
  for (size_t i = 0; i < sizeof(files) / sizeof(files[0]); i++) {
    failed += test_file(files[i], PLASTICITY_NSN_GLOBALIZATION_WATCHDOG);
    failed += test_file(files[i], PLASTICITY_NSN_GLOBALIZATION_MERIT);
    failed += test_file_system(files[i], PLASTICITY_NSN_GLOBALIZATION_WATCHDOG, 1);
  }
  /* FEM footing (siconos-tutorials mechanics/FEM/Plasticity/Footing, 639 T3, plane strain
     Mohr-Coulomb, step 40; associated and dilatancy angle 10 degrees): default
     globalization only (the merit function alone does not converge in 300 iterations,
     NSGS reaches 3e-4 in 20000 sweeps) */
  const char* fem_files[] = {"./data/plasticity_2d_druckerprager_footing_fem_40.dat",
                             "./data/plasticity_2d_druckerprager_footing_fem_psi10_40.dat"};
  for (size_t i = 0; i < sizeof(fem_files) / sizeof(fem_files[0]); i++) {
    failed += test_file(fem_files[i], PLASTICITY_NSN_GLOBALIZATION_WATCHDOG);
    failed += test_file_system(fem_files[i], PLASTICITY_NSN_GLOBALIZATION_WATCHDOG, 1);
  }
  printf("failures: %d\n", failed);
  return failed ? 1 : 0;
}
