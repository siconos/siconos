// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/* GFC3D_NSGS (velocity update, no W) against GFC3D_NSGS_WR (fc3d_nsgs on the assembled
 * W = H^T M^{-1} H): same iterates up to rounding. For each problem, local solver, NSGS
 * variant and number of sweeps (no early stop: the two solvers stop on different errors),
 * both solvers start from r = 0 and must give the same number of iterations and the same
 * reaction and global velocity (relative 1e-8); the
 * final errors agree up to round-off (relative 1e-6 + absolute 1e-12; QUARTIC: reactions
 * relative 1e-4, errors within a factor 10). A NaN is a difference. Each problem is
 * also solved with M + c 1 1^T (not block diagonal: general path of GFC3D_NSGS), see
 * couple_mass_matrix(): dense; sparse with extra dofs (Cholesky reduction of GFC3D_NSGS_WR);
 * the same made non-symmetric (LU reduction); sparse without extra dofs (NM_SPARSE W). */

#include <math.h>    // for fabs, fmax
#include <stdio.h>   // for printf
#include <stdlib.h>  // for calloc, free
#include <string.h>  // for strstr

#include "FrictionContact_options.h"
#include "GlobalFrictionContactProblem.h"  // for globalFrictionContact_new_from_filename
#include "NumericsMatrix.h"                // for NumericsMatrix
#include "NumericsVector.h"                // for NV_calloc
#include "SolverOptions.h"                 // for solver_options_create
#include "gfc3d_Solvers.h"                 // for gfc3d_nsgs, gfc3d_nsgs_wr

typedef struct {
  int iter;
  int info;
  double error;
  double* r;
  double* v;
} Run;

static double max_abs(int n, const double* x) {
  double s = 0.0;
  for (int i = 0; i < n; i++) s = fmax(s, fabs(x[i]));
  return s;
}

/* a NaN is a difference (the QUARTIC local solver gave NaN on blocks with M01 = M02 = 0
 * until 2026-12-12) */
static double max_abs_diff(int n, const double* x, const double* y) {
  double s = 0.0;
  for (int i = 0; i < n; i++) {
    if (isnan(x[i]) || isnan(y[i])) return INFINITY;
    s = fmax(s, fabs(x[i] - y[i]));
  }
  return s;
}

static int same_error(double a, double b, double rtol) {
  if (isnan(a) || isnan(b)) return 0;
  return fabs(a - b) <= rtol * a + 1e-12;
}

/* errors within a factor of each other (QUARTIC: unconverged runs on the badly scaled
 * problem end with errors ~5e-8 whose ratio depends on the platform, 1.4 on macOS arm64,
 * 2.7 on Linux x86_64) */
static int same_error_within_factor(double a, double b, double factor) {
  if (isnan(a) || isnan(b)) return 0;
  return (a <= factor * b + 1e-12) && (b <= factor * a + 1e-12);
}

/* Extra dofs of the sparse variants: n + GFC_TEST_EXTRA > 64, so that the coupled M is not
 * a small diagonal block and the reduction of GFC3D_NSGS_WR takes its sparse Cholesky / LU
 * path. */
#define GFC_TEST_EXTRA 64

/* M + c 1 1^T (c = 1e-2 max_i M_ii): SPD and not block diagonal, for the general path of
 * GFC3D_NSGS (one LU factorization of M, 3 solves per contact for Z).
 * - mode 1: dense storage (dense reduction of GFC3D_NSGS_WR);
 * - mode 2: sparse storage, with GFC_TEST_EXTRA dofs appended: a chain (diagonal 2d,
 *   off-diagonal -d/2, d = max_i M_ii) attached to the last dof by -c, with zero rows of H
 *   and zero q (the reduction uses a sparse Cholesky);
 * - mode 3: as mode 2, strict upper triangle multiplied by 1.01 (not symmetric: sparse LU
 *   reduction);
 * - mode 4: sparse storage without extra dofs (n <= 64: one small diagonal block, inverted;
 *   W is NM_SPARSE, which the local solvers must handle). */
static void couple_mass_matrix(GlobalFrictionContactProblem* problem, int mode) {
  const int n0 = problem->M->size0;
  const int m = problem->H->size1;
  const int n = (mode == 2 || mode == 3) ? n0 + GFC_TEST_EXTRA : n0;
  double* Mx = NV_calloc(n * n);
  {
    NumericsMatrix* M0 = NM_create(NM_DENSE, n0, n0);
    NM_to_dense(problem->M, M0);
    for (int j = 0; j < n0; j++)
      for (int i = 0; i < n0; i++) Mx[i + n * j] = M0->dense[i + n0 * j];
    NM_free(M0);
  }
  double d = 0.0;
  for (int i = 0; i < n0; i++) d = fmax(d, Mx[i + n * i]);
  const double c = 1e-2 * d;
  for (int j = 0; j < n0; j++)
    for (int i = 0; i < n0; i++) Mx[i + n * j] += c;
  for (int k = n0; k < n; k++) {
    Mx[k + n * k] = 2.0 * d;
    const double off = (k == n0) ? -c : -0.5 * d;
    Mx[k + n * (k - 1)] = Mx[(k - 1) + n * k] = off;
  }
  if (mode == 3)
    for (int j = 0; j < n; j++)
      for (int i = 0; i < j; i++) Mx[i + n * j] *= 1.01;

  NumericsMatrix* Hd =
      NM_create_with_data(NM_DENSE, n, m, calloc((size_t)n * (size_t)m, sizeof(double)));
  {
    NumericsMatrix* H0 = NM_create(NM_DENSE, n0, m);
    NM_to_dense(problem->H, H0);
    for (int j = 0; j < m; j++)
      for (int i = 0; i < n; i++) Hd->dense[i + n * j] = i < n0 ? H0->dense[i + n0 * j] : 0.0;
    NM_free(H0);
  }
  NumericsMatrix* Md = NM_create_with_data(NM_DENSE, n, n, Mx);
  NM_free(problem->M);
  NM_free(problem->H);
  if (mode > 1) {
    problem->M = NM_copy_to_sparse(Md, 0.0);
    problem->H = NM_copy_to_sparse(Hd, 0.0);
    NM_free(Md);
    NM_free(Hd);
    double* q = (double*)calloc((size_t)n, sizeof(double));
    for (int i = 0; i < n0; i++) q[i] = problem->q[i];
    free(problem->q);
    problem->q = q;
  } else {
    problem->M = Md;
    problem->H = Hd;
  }
}

static int run(const char* filename, int coupled, int solver, int local_solver, int variant,
               int itermax, Run* out) {
  /* a fresh problem per run (the solvers must leave it unchanged, but do not rely on it) */
  GlobalFrictionContactProblem* problem = globalFrictionContact_new_from_filename(filename);
  if (!problem) return 1;
  if (coupled) couple_mass_matrix(problem, coupled);
  const int n = problem->M->size0;
  const int m = 3 * problem->numberOfContacts;
  SolverOptions* options = solver_options_create(solver);
  options->iparam[SICONOS_IPARAM_MAX_ITER] = itermax;
  /* no early stop: the solvers stop on different errors (GFC3D_NSGS on the error of the
     global problem, GFC3D_NSGS_WR on the error of the reduced problem, since 2026-12-19),
     the sweeps are compared at a fixed number (a negative tolerance: an error can be 0) */
  options->dparam[SICONOS_DPARAM_TOL] = -1.0;
  /* plain sweeps: with the default AUTO (Nesterov on rigid bodies) the restarts are decided
     on the errors, which differ (global for GFC3D_NSGS, reduced for GFC3D_NSGS_WR) */
  options->iparam[SICONOS_FRICTION_3D_NSGS_IPARAM_ACCELERATION] =
      SICONOS_FRICTION_3D_NSGS_ACCELERATION_NONE;
  if (local_solver >= 0) solver_options_update_internal(options, 0, local_solver);
  if (variant == 1) {
    options->iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE] = SICONOS_FRICTION_3D_NSGS_SHUFFLE_TRUE;
    options->iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE_SEED] = 5;
  } else if (variant == 2) {
    options->iparam[SICONOS_FRICTION_3D_NSGS_RELAXATION] =
        SICONOS_FRICTION_3D_NSGS_RELAXATION_TRUE;
    options->dparam[SICONOS_FRICTION_3D_NSGS_RELAXATION_VALUE] = 0.8;
  } else if (variant == 3) {
    options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] =
        SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_FULL;
  }
  out->r = (double*)calloc((size_t)m, sizeof(double));
  out->v = (double*)calloc((size_t)n, sizeof(double));
  double* u = (double*)calloc((size_t)m, sizeof(double));
  if (solver == SICONOS_GLOBAL_FRICTION_3D_NSGS_WR)
    gfc3d_nsgs_wr(problem, out->r, u, out->v, &out->info, options);
  else
    gfc3d_nsgs(problem, out->r, u, out->v, &out->info, options);
  out->iter = options->iparam[SICONOS_IPARAM_ITER_DONE];
  out->error = options->dparam[SICONOS_DPARAM_RESIDU];
  free(u);
  solver_options_delete(options);
  globalFrictionContactProblem_free(problem);
  return 0;
}

int main(void) {
  setvbuf(stdout, NULL, _IONBF, 0);
  const char* filenames[] = {"./data/GFC3D_Example0.dat",
                             "./data/GFC3D_Example00.dat",
                             "./data/GFC3D_Example00_badly_scaled.dat",
                             "./data/GFC3D_Example1.dat",
                             "./data/GFC3D_OneContact.dat",
                             "./data/GFC3D_TwoRods1.dat",
                             "./data/GFC3D_Example0_SBM.dat"};
  const int n_files = (int)(sizeof(filenames) / sizeof(filenames[0]));
  const int local_solvers[] = {
      -1, /* default of fc3d_nsgs (NSN_GP) */
      SICONOS_FRICTION_3D_ONECONTACT_NSN_GP_HYBRID,
      SICONOS_FRICTION_3D_ONECONTACT_NSN,
      SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnCone,
      SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnConeWithLocalIteration,
      SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnConeWithDiagonalization,
      SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnConeWithRegularization,
      SICONOS_FRICTION_3D_ONECONTACT_QUARTIC};
  const int n_local = (int)(sizeof(local_solvers) / sizeof(local_solvers[0]));
  const char* variants[] = {"plain", "shuffle", "relax", "full_error"};
  const int itermaxs[] = {1, 5, 50};
  const double rtol = 1e-8;

  int failures = 0, cases = 0;
  const char* couplings[] = {"M      ", "M+c11^T", "sparse ", "nonsym ", "smallsp"};
  for (int coupled = 0; coupled < 5; coupled++)
    for (int f = 0; f < n_files; f++)
      /* made non-symmetric, the one-contact problem is not solved by NSGS (error 2e-2 for
       * every local solver): after 50 sweeps the two iterations drift apart */
      if (!(coupled == 3 && strstr(filenames[f], "OneContact")))
        for (int l = 0; l < n_local; l++)
          for (int variant = 0; variant < 4; variant++)
            for (int k = 0; k < 3; k++) {
              Run wr = {0}, vu = {0};
              if (run(filenames[f], coupled, SICONOS_GLOBAL_FRICTION_3D_NSGS_WR,
                      local_solvers[l], variant, itermaxs[k], &wr) ||
                  run(filenames[f], coupled, SICONOS_GLOBAL_FRICTION_3D_NSGS, local_solvers[l],
                      variant, itermaxs[k], &vu)) {
                printf("cannot read %s\n", filenames[f]);
                return 1;
              }
              GlobalFrictionContactProblem* p =
                  globalFrictionContact_new_from_filename(filenames[f]);
              const int n = p->M->size0, m = 3 * p->numberOfContacts;
              globalFrictionContactProblem_free(p);

              const double dr = max_abs_diff(m, wr.r, vu.r);
              const double dv = max_abs_diff(n, wr.v, vu.v);
              const double sr = fmax(max_abs(m, wr.r), 1e-300);
              const double sv = fmax(max_abs(n, wr.v), 1e-300);
              /* the quartic enumeration amplifies the rounding of W_ii (computed by a dense LU
               * for WR, by a sparse LU here): 3e-6 after one sweep on the badly scaled problem
               * with a coupled M, where the other local solvers agree to 1e-11 */
              const int quartic = local_solvers[l] == SICONOS_FRICTION_3D_ONECONTACT_QUARTIC;
              const double rtol_r = quartic ? 1e-4 : rtol;
              /* both converged to round-off: the reaction may be non-unique (badly scaled
               * problem, nonsym M: r drifts by 2e-2 after 50 sweeps, v agrees to 2e-16) */
              const int r_unique = !(wr.error <= 1e-14 && vu.error <= 1e-14);
              const int ok = wr.iter == vu.iter && wr.info == vu.info &&
                             (!r_unique || dr <= rtol_r * sr) && dv <= rtol_r * sv &&
                             (quartic ? same_error_within_factor(wr.error, vu.error, 10.0)
                                      : same_error(wr.error, vu.error, 1e-6));
              cases++;
              if (!ok) failures++;
              printf(
                  "%-42s %s local %5d %-10s itermax %3d | iter %3d/%3d info %d/%d | |dr|/|r| "
                  "%.2e "
                  "|dv|/|v| %.2e | err %.6e/%.6e %s\n",
                  filenames[f], couplings[coupled], local_solvers[l], variants[variant],
                  itermaxs[k], wr.iter, vu.iter, wr.info, vu.info, dr / sr, dv / sv, wr.error,
                  vu.error, ok ? "" : "<-- DIFFERENT");
              free(wr.r);
              free(wr.v);
              free(vu.r);
              free(vu.v);
            }
  printf("%d / %d cases differ\n", failures, cases);
  return failures ? 1 : 0;
}
