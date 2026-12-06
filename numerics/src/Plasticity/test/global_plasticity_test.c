// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/* Global plasticity problem (W, H, q, b) condensed by globalPlasticity_driver, on problems
 * dumped from the siconos-tutorials FEM plasticity examples
 * (fem::nonsmooth_formulations::Plasticity::setProblemDump):
 * - StripWithHole (Von Mises plane stress, 60 T3), plastic step: PLASTICITY_2D_NSN with the
 *   Newton systems on the velocities and on the stresses (same y);
 *   W_vv made non-diagonal (factorized path of the condensation); second call with
 *   another q (reuse of the condensation) against a new condensation; write / read;
 * - Footing (Mohr-Coulomb, crossed T3 mesh h_min = 0.1, 360 T3), third step of a loading with
 *   a settlement of 0.2 per step (twice the element size), warm-started from the solution
 *   of the second step (q of the second step in ..._q_previous.dat): PLASTICITY_2D_NSN fails
 *   without the continuation on q (PLASTICITY_NSN_CONTINUATION), converges with it, to the
 *   solution of a cold start.
 * Checked: the global equations W x = q + H z and y = H^T x + b. The same problems with the
 * mixed solvers, and with frictional contacts: MixedProblems/test/global_mixed_test.c. */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "CSparseMatrix.h"
#include "GlobalPlasticityProblem.h"
#include "NumericsMatrix.h"
#include "NumericsVerbose.h"
#include "Plasticity_options.h"
#include "SiconosBlas.h"
#include "SolverOptions.h"

static const char* STRIP = "./data/global_plasticity_strip_vonmises.dat";
static const char* FOOTING = "./data/global_plasticity_footing_large_step.dat";
static const char* FOOTING_Q = "./data/global_plasticity_footing_large_step_q_previous.dat";

typedef struct {
  int n, m;
  double *x, *y, *z;
} Solution;

static Solution solution_new(GlobalPlasticityProblem* p) {
  Solution s;
  s.n = p->W->size0;
  s.m = p->H->size1;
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

/* relative residuals of W x = q + H z and y = H^T x + b */
static int check_global(GlobalPlasticityProblem* p, Solution* s, const char* label) {
  int n = s->n, m = s->m;
  double* r = (double*)calloc((size_t)n, sizeof(double));
  double* Hz = (double*)calloc((size_t)n, sizeof(double));
  NM_gemv(1.0, p->H, s->z, 0.0, Hz);
  NM_gemv(1.0, p->W, s->x, 0.0, r);
  double scale1 = cblas_dnrm2(n, r, 1) + cblas_dnrm2(n, p->q, 1) + cblas_dnrm2(n, Hz, 1);
  cblas_daxpy(n, -1.0, p->q, 1, r, 1);
  cblas_daxpy(n, -1.0, Hz, 1, r, 1);
  double res1 = cblas_dnrm2(n, r, 1) / scale1;
  double* u = (double*)calloc((size_t)m, sizeof(double));
  cblas_dcopy(m, p->b, 1, u, 1);
  NM_tgemv(1.0, p->H, s->x, 1.0, u);
  double scale2 = cblas_dnrm2(m, u, 1) + cblas_dnrm2(m, s->y, 1);
  cblas_daxpy(m, -1.0, s->y, 1, u, 1);
  double res2 = cblas_dnrm2(m, u, 1) / scale2;
  int plastic = 0;
  for (int e = 0; e < p->numberOfCones; e++)
    if (cblas_dnrm2(3, s->z + 3 * e, 1) > 1e-10) plastic++;
  free(r);
  free(Hz);
  free(u);
  int fail = !(res1 < 1e-10 && res2 < 1e-10);
  printf("  %-48s |Wx - q - Hz| %.1e, |y - H^T x - b| %.1e, %d plastic %s\n", label, res1,
         res2, plastic, fail ? "FAILED" : "");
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

static int continuation = 1; /* PLASTICITY_NSN_CONTINUATION of options_of */

static SolverOptions* options_of(int solver, int newton_system) {
  SolverOptions* options = solver_options_create(solver);
  options->dparam[SICONOS_DPARAM_TOL] = 1e-12;
  options->iparam[SICONOS_IPARAM_MAX_ITER] = 200;
  if (solver == PLASTICITY_2D_NSN) {
    options->iparam[PLASTICITY_NSN_NEWTON_SYSTEM] = newton_system;
    options->iparam[PLASTICITY_NSN_CONTINUATION] = continuation;
  }
  return options;
}

/* solve from the warm start s (cold start: zero), check the global equations */
static int solve_from(GlobalPlasticityProblem* p, Solution* s, int solver, int newton_system,
                      const char* label) {
  SolverOptions* options = options_of(solver, newton_system);
  int info = globalPlasticity_driver(p, s->z, s->y, s->x, options);
  solver_options_delete(options);
  if (info) printf("  %s: solver info %d FAILED\n", label, info);
  return info || check_global(p, s, label);
}

/* solve (cold start), check the global equations */
static int solve(GlobalPlasticityProblem* p, Solution* s, int solver, int newton_system,
                 const char* label) {
  memset(s->y, 0, (size_t)s->m * sizeof(double));
  memset(s->z, 0, (size_t)s->m * sizeof(double));
  return solve_from(p, s, solver, newton_system, label);
}

static void solution_copy(const Solution* from, Solution* to) {
  memcpy(to->x, from->x, (size_t)from->n * sizeof(double));
  memcpy(to->y, from->y, (size_t)from->m * sizeof(double));
  memcpy(to->z, from->z, (size_t)from->m * sizeof(double));
}

/* W + coupling of consecutive unknowns r (rows not touched by H): W_vv not diagonal */
static void couple_Wrr(GlobalPlasticityProblem* p) {
  int n = p->W->size0;
  CSparseMatrix* H = NM_csc(p->H);
  char* c = (char*)calloc((size_t)n, 1);
  for (CS_INT k = 0; k < H->p[H->n]; k++) c[H->i[k]] = 1;
  NumericsMatrix* E = NM_create(NM_SPARSE, n, n);
  NM_triplet_alloc(E, 2 * n);
  int prev = -1;
  for (int i = 0; i < n; i++) {
    if (c[i]) continue;
    double wii = NM_get_value(p->W, i, i);
    if (prev >= 0) {
      double e = 0.1 * fmin(wii, NM_get_value(p->W, prev, prev));
      NM_zentry(E, i, prev, e, 0.0);
      NM_zentry(E, prev, i, e, 0.0);
    }
    prev = i;
  }
  NumericsMatrix* W = NM_add(1.0, p->W, 1.0, E);
  NM_free(E);
  NM_free(p->W);
  p->W = W;
  free(c);
  globalPlasticity_reset_condensation(p);
}

static int test_strip(void) {
  int fail = 0;
  printf("%s\n", STRIP);
  GlobalPlasticityProblem* p = globalPlasticity_new_from_filename(STRIP);
  if (!p) return 1;
  Solution s = solution_new(p), t = solution_new(p);

  fail |= solve(p, &s, PLASTICITY_2D_NSN, PLASTICITY_NSN_NEWTON_SYSTEM_VELOCITY,
                "PLASTICITY_2D_NSN, Newton on the velocities");
  fail |= solve(p, &t, PLASTICITY_2D_NSN, PLASTICITY_NSN_NEWTON_SYSTEM_REDUCED,
                "PLASTICITY_2D_NSN, Newton on the stresses");
  double d = rel_diff(s.m, s.y, t.y);
  printf("  y velocities vs stresses: %.1e\n", d);
  fail |= !(d < 1e-8);

  /* write / read */
  globalPlasticity_printInFilename(p, "global_plasticity_test_copy.dat");
  GlobalPlasticityProblem* p2 =
      globalPlasticity_new_from_filename("global_plasticity_test_copy.dat");
  if (!p2) return 1;
  Solution s2 = solution_new(p2);
  fail |= solve(p2, &s2, PLASTICITY_2D_NSN, PLASTICITY_NSN_NEWTON_SYSTEM_AUTO, "read back");
  d = rel_diff(s.m, s.y, s2.y);
  printf("  y read back: %.1e\n", d);
  fail |= !(d < 1e-12);

  /* second call with another q (condensation kept) vs a new condensation */
  cblas_dscal(s.n, 1.5, p2->q, 1);
  fail |= solve(p2, &s2, PLASTICITY_2D_NSN, PLASTICITY_NSN_NEWTON_SYSTEM_AUTO,
                "1.5 q, condensation kept");
  globalPlasticity_reset_condensation(p2);
  fail |= solve(p2, &t, PLASTICITY_2D_NSN, PLASTICITY_NSN_NEWTON_SYSTEM_AUTO,
                "1.5 q, new condensation");
  d = rel_diff(s.m, s2.y, t.y);
  printf("  y kept vs new condensation: %.1e\n", d);
  fail |= !(d < 1e-12);

  /* W_vv not diagonal (LU of W_vv in the condensation) */
  couple_Wrr(p2);
  fail |= solve(p2, &s2, PLASTICITY_2D_NSN, PLASTICITY_NSN_NEWTON_SYSTEM_AUTO,
                "W_vv not diagonal, Newton on the velocities");
  fail |= solve(p2, &t, PLASTICITY_2D_NSN, PLASTICITY_NSN_NEWTON_SYSTEM_REDUCED,
                "W_vv not diagonal, Newton on the stresses");
  d = rel_diff(s.m, s2.y, t.y);
  printf("  y velocities vs stresses: %.1e\n", d);
  fail |= !(d < 1e-8);

  solution_free(&s);
  solution_free(&t);
  solution_free(&s2);
  globalPlasticityProblem_free(p);
  globalPlasticityProblem_free(p2);
  return fail;
}

/* large load step warm-started from the previous step: continuation on q */
static int test_continuation(void) {
  int fail = 0;
  printf("%s\n", FOOTING);
  GlobalPlasticityProblem* p = globalPlasticity_new_from_filename(FOOTING);
  FILE* f = fopen(FOOTING_Q, "r");
  double* q_previous = NULL;
  int n = 0, read_ok = p && f && fscanf(f, "%d", &n) == 1 && n == p->W->size0;
  if (read_ok) {
    q_previous = (double*)malloc((size_t)n * sizeof(double));
    for (int i = 0; i < n && read_ok; i++) read_ok = fscanf(f, "%lf", &q_previous[i]) == 1;
  }
  if (f) fclose(f);
  if (!read_ok) {
    printf("  cannot read %s / %s FAILED\n", FOOTING, FOOTING_Q);
    free(q_previous);
    if (p) globalPlasticityProblem_free(p);
    return 1;
  }
  Solution previous = solution_new(p), cold = solution_new(p), s = solution_new(p);
  /* the previous step (same W, H), its solution is the warm start */
  double* q = p->q;
  p->q = q_previous;
  fail |= solve(p, &previous, PLASTICITY_2D_NSN, PLASTICITY_NSN_NEWTON_SYSTEM_AUTO,
                "previous step (warm start)");
  p->q = q;
  fail |= solve(p, &cold, PLASTICITY_2D_NSN, PLASTICITY_NSN_NEWTON_SYSTEM_AUTO, "cold start");
  /* without continuation: reported, not required to fail */
  continuation = 0;
  solution_copy(&previous, &s);
  SolverOptions* options = options_of(PLASTICITY_2D_NSN, PLASTICITY_NSN_NEWTON_SYSTEM_AUTO);
  int info = globalPlasticity_driver(p, s.z, s.y, s.x, options);
  solver_options_delete(options);
  printf("  warm start, without continuation: info %d%s\n", info, info ? " (expected)" : "");
  continuation = 1;
  solution_copy(&previous, &s);
  fail |= solve_from(p, &s, PLASTICITY_2D_NSN, PLASTICITY_NSN_NEWTON_SYSTEM_AUTO,
                     "warm start, continuation");
  double d = rel_diff(s.m, cold.y, s.y);
  printf("  y continuation vs cold start: %.1e\n", d);
  fail |= !(d < 1e-8);
  free(q_previous);
  solution_free(&previous);
  solution_free(&cold);
  solution_free(&s);
  globalPlasticityProblem_free(p);
  return fail;
}

int main(int argc, char* argv[]) {
  numerics_set_verbose(0);
  if (argc > 1) STRIP = argv[1]; /* another file */
  int fail = test_strip();
  fail |= test_continuation();
  printf("%s\n", fail ? "FAILED" : "OK");
  return fail;
}
