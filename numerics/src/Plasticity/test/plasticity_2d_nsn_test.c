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
   initial guess, and the error recomputed by plasticity_2d_compute_error. */

#include <stdio.h>
#include <stdlib.h>

#include "NonSmoothDrivers.h"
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

static int test_file(const char* filename, int globalization) {
  PlasticityProblem* problem = plasticity_new_from_filename(filename);
  if (!problem) return 1;
  int n = 3 * problem->numberOfCones;
  double* stress = (double*)calloc((size_t)n, sizeof(double));
  double* w = (double*)calloc((size_t)n, sizeof(double));
  SolverOptions* options = solver_options_create(PLASTICITY_2D_NSN);
  options->dparam[SICONOS_DPARAM_TOL] = TOLERANCE;
  options->iparam[SICONOS_IPARAM_MAX_ITER] = MAX_ITER;
  options->iparam[PLASTICITY_NSN_GLOBALIZATION] = globalization;
  int info = plasticity_2d_driver(problem, stress, w, options);
  double error = 0.;
  plasticity_2d_compute_error(problem, stress, w, RECHECK_TOLERANCE, options, 0., &error);
  printf("%-50s %-8s %4d cones: info %d, %3d iterations, error %.2e\n", filename,
         globalization == PLASTICITY_NSN_GLOBALIZATION_MERIT ? "merit" : "watchdog",
         problem->numberOfCones, info, options->iparam[SICONOS_IPARAM_ITER_DONE], error);
  int failed = info != 0 || error > RECHECK_TOLERANCE;
  solver_options_delete(options);
  free(stress);
  free(w);
  plasticityProblem_free(problem);
  return failed;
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
  }
  /* FEM footing (siconos-tutorials mechanics/FEM/Plasticity/Footing, 639 T3, plane strain
     Mohr-Coulomb, step 40; associated and dilatancy angle 10 degrees): default
     globalization only (the merit function alone does not converge in 300 iterations,
     NSGS reaches 3e-4 in 20000 sweeps) */
  const char* fem_files[] = {"./data/plasticity_2d_druckerprager_footing_fem_40.dat",
                             "./data/plasticity_2d_druckerprager_footing_fem_psi10_40.dat"};
  for (size_t i = 0; i < sizeof(fem_files) / sizeof(fem_files[0]); i++)
    failed += test_file(fem_files[i], PLASTICITY_NSN_GLOBALIZATION_WATCHDOG);
  printf("failures: %d\n", failed);
  return failed ? 1 : 0;
}
