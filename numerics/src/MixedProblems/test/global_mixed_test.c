// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/* Global mixed problem (frictional contacts + plasticity elements) condensed by
 * globalMixedProblem_driver, on problems dumped from the siconos-tutorials FEM plasticity
 * examples (fem::nonsmooth_formulations::Plasticity::setProblemDump):
 * - StripWithHole (Von Mises plane stress, 60 T3, no contact; data of the Plasticity tests):
 *   SICONOS_MIXED_NSN with the Newton systems on the velocities and on z, against
 *   PLASTICITY_2D_NSN (globalPlasticity_driver);
 * - BlockOnRoughFloor (Drucker-Prager + 34 frictional contacts, 256 T3): SICONOS_MIXED_NSN
 *   with the Newton systems on the velocities (bordered by the closed contacts) and on z
 *   (same y), write / read, and the refusal of a plasticity solver;
 * - Footing (Mohr-Coulomb, 360 T3, no contact; data of the Plasticity tests), large load
 *   step warm-started from the previous step: SICONOS_MIXED_NSN fails without the
 *   continuation on q, converges with it to the solution of a cold start.
 * Checked: the global equations W x = q + H [r; z_p] and [u; y_p] = H^T x + [b_k; b_p]
 * (H = [contact columns Hk, plasticity columns]). */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "GlobalMixedProblem.h"
#include "GlobalPlasticityProblem.h"
#include "MixedProblems_options.h"
#include "NonSmoothDrivers.h"
#include "NumericsMatrix.h"
#include "NumericsVerbose.h"
#include "Plasticity_options.h"
#include "SiconosBlas.h"
#include "SolverOptions.h"

#ifndef PLASTICITY_DATA_DIR
#define PLASTICITY_DATA_DIR "../Plasticity/test/data"
#endif

static const char* STRIP = PLASTICITY_DATA_DIR "/global_plasticity_strip_vonmises.dat";
static const char* FOOTING = PLASTICITY_DATA_DIR "/global_plasticity_footing_large_step.dat";
static const char* FOOTING_Q =
    PLASTICITY_DATA_DIR "/global_plasticity_footing_large_step_q_previous.dat";
static const char* BLOCK = "./data/global_mixed_block_contacts.dat";

typedef struct {
  int n, m, mk;
  double *x, *y, *z;
} Solution;

static Solution solution_new(GlobalMixedProblem* p) {
  Solution s;
  s.n = p->plasticity->W->size0;
  s.mk = p->numberOfContacts * p->contactDimension;
  s.m = s.mk + p->plasticity->H->size1;
  s.x = (double*)calloc((size_t)s.n, sizeof(double));
  s.y = (double*)calloc((size_t)s.m, sizeof(double));
  s.z = (double*)calloc((size_t)s.m, sizeof(double));
  return s;
}

static void solution_free(Solution* s) {
  free(s->x);
  free(s->y);
  free(s->z);
}

static void solution_copy(const Solution* from, Solution* to) {
  memcpy(to->x, from->x, (size_t)from->n * sizeof(double));
  memcpy(to->y, from->y, (size_t)from->m * sizeof(double));
  memcpy(to->z, from->z, (size_t)from->m * sizeof(double));
}

/* problem without contacts on a plasticity problem (not owned) */
static GlobalMixedProblem* view_of(GlobalPlasticityProblem* plasticity) {
  GlobalMixedProblem* p = globalMixedProblem_new();
  p->plasticity = plasticity;
  return p;
}

/* relative residuals of W x = q + H [r; z_p] and [u; y_p] = H^T x + [b_k; b_p] */
static int check_global(GlobalMixedProblem* p, Solution* s, const char* label) {
  GlobalPlasticityProblem* pp = p->plasticity;
  int n = s->n, m = s->m, mk = s->mk;
  double* r = (double*)calloc((size_t)n, sizeof(double));
  double* Hz = (double*)calloc((size_t)n, sizeof(double));
  NM_gemv(1.0, pp->H, s->z + mk, 0.0, Hz);
  if (mk > 0) NM_gemv(1.0, p->Hk, s->z, 1.0, Hz);
  NM_gemv(1.0, pp->W, s->x, 0.0, r);
  double scale1 = cblas_dnrm2(n, r, 1) + cblas_dnrm2(n, pp->q, 1) + cblas_dnrm2(n, Hz, 1);
  cblas_daxpy(n, -1.0, pp->q, 1, r, 1);
  cblas_daxpy(n, -1.0, Hz, 1, r, 1);
  double res1 = cblas_dnrm2(n, r, 1) / scale1;
  double* u = (double*)calloc((size_t)m, sizeof(double));
  if (mk > 0) {
    cblas_dcopy(mk, p->bk, 1, u, 1);
    NM_tgemv(1.0, p->Hk, s->x, 1.0, u);
  }
  cblas_dcopy(m - mk, pp->b, 1, u + mk, 1);
  NM_tgemv(1.0, pp->H, s->x, 1.0, u + mk);
  double scale2 = cblas_dnrm2(m, u, 1) + cblas_dnrm2(m, s->y, 1);
  cblas_daxpy(m, -1.0, s->y, 1, u, 1);
  double res2 = cblas_dnrm2(m, u, 1) / scale2;
  int plastic = 0, active = 0;
  for (int e = 0; e < pp->numberOfCones; e++)
    if (cblas_dnrm2(3, s->z + mk + 3 * e, 1) > 1e-10) plastic++;
  for (int c = 0; c < p->numberOfContacts; c++)
    if (fabs(s->z[c * p->contactDimension]) > 0.0) active++;
  free(r);
  free(Hz);
  free(u);
  int fail = !(res1 < 1e-10 && res2 < 1e-10);
  printf("  %-48s |Wx - q - Hz| %.1e, |y - H^T x - b| %.1e, %d plastic, %d contacts %s\n",
         label, res1, res2, plastic, active, fail ? "FAILED" : "");
  return fail;
}

static double rel_diff(int n, const double* a, const double* b) {
  double d = 0.0, s = 0.0;
  for (int i = 0; i < n; i++) {
    d = fmax(d, fabs(a[i] - b[i]));
    s = fmax(s, fabs(a[i]));
  }
  return d / (s > 0.0 ? s : 1.0);
}

static int continuation = 1; /* SICONOS_MIXED_NSN_IPARAM_CONTINUATION of the options */
/* SICONOS_MIXED_NSN_IPARAM_NEWTON_FACTORIZATION of the options */
static int factorization = SICONOS_MIXED_NSN_NEWTON_FACTORIZATION_REUSE;

static SolverOptions* options_of(int newton_system) {
  SolverOptions* options = solver_options_create(SICONOS_MIXED_NSN);
  options->dparam[SICONOS_MIXED_DPARAM_TOL] = 1e-12;
  options->iparam[SICONOS_MIXED_IPARAM_MAX_ITER] = 200;
  options->iparam[SICONOS_MIXED_NSN_IPARAM_NEWTON_SYSTEM] = newton_system;
  options->iparam[SICONOS_MIXED_NSN_IPARAM_CONTINUATION] = continuation;
  options->iparam[SICONOS_MIXED_NSN_IPARAM_NEWTON_FACTORIZATION] = factorization;
  return options;
}

/* SICONOS_MIXED_NSN from the warm start s, check the global equations */
static int solve_from(GlobalMixedProblem* p, Solution* s, int newton_system,
                      const char* label) {
  SolverOptions* options = options_of(newton_system);
  int info = globalMixedProblem_driver(p, s->z, s->y, s->x, options);
  solver_options_delete(options);
  if (info) printf("  %s: solver info %d FAILED\n", label, info);
  return info || check_global(p, s, label);
}

/* cold start */
static int solve(GlobalMixedProblem* p, Solution* s, int newton_system, const char* label) {
  memset(s->y, 0, (size_t)s->m * sizeof(double));
  memset(s->z, 0, (size_t)s->m * sizeof(double));
  return solve_from(p, s, newton_system, label);
}

/* PLASTICITY_2D_NSN on the plasticity problem (reference), cold start */
static int solve_plasticity(GlobalPlasticityProblem* p, Solution* s) {
  SolverOptions* options = solver_options_create(PLASTICITY_2D_NSN);
  options->dparam[SICONOS_DPARAM_TOL] = 1e-12;
  options->iparam[SICONOS_IPARAM_MAX_ITER] = 200;
  memset(s->y, 0, (size_t)s->m * sizeof(double));
  memset(s->z, 0, (size_t)s->m * sizeof(double));
  int info = globalPlasticity_driver(p, s->z, s->y, s->x, options);
  solver_options_delete(options);
  if (info) printf("  PLASTICITY_2D_NSN: solver info %d FAILED\n", info);
  return info;
}

static int test_strip(void) {
  int fail = 0;
  printf("%s\n", STRIP);
  GlobalPlasticityProblem* pp = globalPlasticity_new_from_filename(STRIP);
  if (!pp) return 1;
  GlobalMixedProblem* p = view_of(pp);
  Solution ref = solution_new(p), s = solution_new(p);
  fail |= solve_plasticity(pp, &ref);
  const int systems[2] = {SICONOS_MIXED_NSN_NEWTON_SYSTEM_VELOCITY,
                          SICONOS_MIXED_NSN_NEWTON_SYSTEM_REDUCED};
  const char* names[2] = {"SICONOS_MIXED_NSN, Newton on the velocities",
                          "SICONOS_MIXED_NSN, Newton on z"};
  for (int k = 0; k < 2; k++) {
    fail |= solve(p, &s, systems[k], names[k]);
    double d = rel_diff(s.m, ref.y, s.y);
    printf("  y PLASTICITY_2D_NSN vs SICONOS_MIXED_NSN: %.1e\n", d);
    fail |= !(d < 1e-8);
  }
  solution_free(&ref);
  solution_free(&s);
  globalMixedProblem_free(p); /* does not own pp */
  globalPlasticityProblem_free(pp);
  return fail;
}

static int test_block(void) {
  int fail = 0;
  printf("%s\n", BLOCK);
  GlobalMixedProblem* p = globalMixedProblem_new_from_filename(BLOCK);
  if (!p) return 1;
  Solution s = solution_new(p), t = solution_new(p);
  fail |= solve(p, &s, SICONOS_MIXED_NSN_NEWTON_SYSTEM_VELOCITY,
                "SICONOS_MIXED_NSN, Newton on the velocities");
  fail |=
      solve(p, &t, SICONOS_MIXED_NSN_NEWTON_SYSTEM_REDUCED, "SICONOS_MIXED_NSN, Newton on z");
  double d = rel_diff(s.m, s.y, t.y);
  printf("  y velocities vs z: %.1e\n", d);
  fail |= !(d < 1e-8);
  /* fixed pattern (default: every contact kept, values in place, refactorization, scaling)
     vs the bordered system rebuilt and factorized at each iteration */
  factorization = SICONOS_MIXED_NSN_NEWTON_FACTORIZATION_NEW;
  fail |= solve(p, &t, SICONOS_MIXED_NSN_NEWTON_SYSTEM_VELOCITY,
                "SICONOS_MIXED_NSN, Newton on the velocities, new factorization");
  factorization = SICONOS_MIXED_NSN_NEWTON_FACTORIZATION_REUSE;
  d = rel_diff(s.m, s.y, t.y);
  printf("  y fixed pattern vs new factorization: %.1e\n", d);
  fail |= !(d < 1e-8);

  /* write / read */
  globalMixedProblem_printInFilename(p, "global_mixed_test_copy.dat");
  GlobalMixedProblem* p2 = globalMixedProblem_new_from_filename("global_mixed_test_copy.dat");
  if (!p2) {
    fail = 1;
  } else {
    fail |= solve(p2, &t, SICONOS_MIXED_NSN_NEWTON_SYSTEM_AUTO, "read back");
    d = rel_diff(s.m, s.y, t.y);
    printf("  y read back: %.1e\n", d);
    fail |= !(d < 1e-8);
    globalMixedProblem_free(p2);
  }

  /* a plasticity solver is refused */
  SolverOptions* options = solver_options_create(PLASTICITY_2D_NSN);
  int info = globalMixedProblem_driver(p, s.z, s.y, s.x, options);
  solver_options_delete(options);
  printf("  PLASTICITY_2D_NSN refused: %s\n", info ? "yes" : "no FAILED");
  fail |= !info;
  solution_free(&s);
  solution_free(&t);
  globalMixedProblem_free(p);
  return fail;
}

/* large load step warm-started from the previous step: continuation on q */
static int test_continuation(void) {
  int fail = 0;
  printf("%s\n", FOOTING);
  GlobalPlasticityProblem* pp = globalPlasticity_new_from_filename(FOOTING);
  FILE* f = fopen(FOOTING_Q, "r");
  double* q_previous = NULL;
  int n = 0, read_ok = pp && f && fscanf(f, "%d", &n) == 1 && n == pp->W->size0;
  if (read_ok) {
    q_previous = (double*)malloc((size_t)n * sizeof(double));
    for (int i = 0; i < n && read_ok; i++) read_ok = fscanf(f, "%lf", &q_previous[i]) == 1;
  }
  if (f) fclose(f);
  if (!read_ok) {
    printf("  cannot read %s / %s FAILED\n", FOOTING, FOOTING_Q);
    free(q_previous);
    if (pp) globalPlasticityProblem_free(pp);
    return 1;
  }
  GlobalMixedProblem* p = view_of(pp);
  Solution previous = solution_new(p), cold = solution_new(p), s = solution_new(p);
  double* q = pp->q;
  pp->q = q_previous;
  fail |=
      solve(p, &previous, SICONOS_MIXED_NSN_NEWTON_SYSTEM_AUTO, "previous step (warm start)");
  pp->q = q;
  fail |= solve(p, &cold, SICONOS_MIXED_NSN_NEWTON_SYSTEM_AUTO, "cold start");
  /* without continuation: reported, not required to fail */
  continuation = 0;
  solution_copy(&previous, &s);
  SolverOptions* options = options_of(SICONOS_MIXED_NSN_NEWTON_SYSTEM_AUTO);
  int info = globalMixedProblem_driver(p, s.z, s.y, s.x, options);
  solver_options_delete(options);
  printf("  warm start, without continuation: info %d%s\n", info, info ? " (expected)" : "");
  continuation = 1;
  solution_copy(&previous, &s);
  fail |= solve_from(p, &s, SICONOS_MIXED_NSN_NEWTON_SYSTEM_AUTO, "warm start, continuation");
  double d = rel_diff(s.m, cold.y, s.y);
  printf("  y continuation vs cold start: %.1e\n", d);
  fail |= !(d < 1e-8);
  free(q_previous);
  solution_free(&previous);
  solution_free(&cold);
  solution_free(&s);
  globalMixedProblem_free(p);
  globalPlasticityProblem_free(pp);
  return fail;
}

int main(void) {
  numerics_set_verbose(0);
  int fail = test_strip();
  fail |= test_block();
  fail |= test_continuation();
  printf("%s\n", fail ? "FAILED" : "OK");
  return fail;
}
