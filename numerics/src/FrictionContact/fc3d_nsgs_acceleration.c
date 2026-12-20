// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/* Acceleration of the NSGS sweeps (Nesterov extrapolation with restart, Anderson),
 * docs/devel/FRICTION_CONTACT.md#nsgs-acc. */

#include "fc3d_nsgs_acceleration.h"

#include <float.h>   // for DBL_MAX
#include <math.h>    // for sqrt
#include <stdlib.h>  // for calloc, free
#include <string.h>  // for memcpy

#include "FrictionContactProblem.h"   // for FrictionContactProblem
#include "FrictionContact_options.h"  // for SICONOS_FRICTION_3D_NSGS_ACCELERATION
#include "NumericsVector.h"           // for NV_calloc, NV_copy, NV_dot
#include "SolverOptions.h"            // for SolverOptions
#include "numerics_verbose.h"         // for numerics_printf_verbose
#include "projection_soc.h"           // for soc_projection_3d

int fc3d_nsgs_acceleration_resolve_auto(SolverOptions* options, int rigid_bodies) {
  int* a = &options->iparam[SICONOS_FRICTION_3D_NSGS_IPARAM_ACCELERATION];
  const int previous = *a;
  if (previous == SICONOS_FRICTION_3D_NSGS_ACCELERATION_AUTO) {
    *a = rigid_bodies ? SICONOS_FRICTION_3D_NSGS_ACCELERATION_NESTEROV
                      : SICONOS_FRICTION_3D_NSGS_ACCELERATION_NONE;
    numerics_printf_verbose(
        1, "------- FC3D - NSGS - acceleration AUTO: %s",
        rigid_bodies ? "Nesterov (rigid bodies)" : "none (M not rigid bodies)");
  }
  return previous;
}

int fc3d_nsgs_acceleration_init(FC3D_NSGS_Acceleration* acc, int nc, SolverOptions* options,
                                const double* reaction) {
  memset(acc, 0, sizeof(*acc));
  acc->type = options->iparam[SICONOS_FRICTION_3D_NSGS_IPARAM_ACCELERATION];
  /* AUTO reaching the loop: Nesterov (the global solvers resolve it from M before) */
  if (acc->type == SICONOS_FRICTION_3D_NSGS_ACCELERATION_AUTO)
    acc->type = SICONOS_FRICTION_3D_NSGS_ACCELERATION_NESTEROV;
  if (acc->type != SICONOS_FRICTION_3D_NSGS_ACCELERATION_NESTEROV &&
      acc->type != SICONOS_FRICTION_3D_NSGS_ACCELERATION_ANDERSON) {
    acc->type = SICONOS_FRICTION_3D_NSGS_ACCELERATION_NONE;
    return 0;
  }
  acc->nc = nc;
  acc->n = 3 * nc;
  nesterov_momentum_init(&acc->momentum);
  acc->e_best = DBL_MAX;
  acc->e_ref = DBL_MAX;
  if (acc->type == SICONOS_FRICTION_3D_NSGS_ACCELERATION_NESTEROV) {
    acc->window = options->iparam[SICONOS_FRICTION_3D_NSGS_IPARAM_ACCELERATION_WINDOW];
    if (acc->window < 0) acc->window = 0;
    if (acc->window > 0) acc->restarted = calloc((size_t)acc->window, sizeof(char));
  }
  acc->best = NV_calloc(acc->n);
  acc->prev = NV_calloc(acc->n);
  acc->work = NV_calloc(acc->n);
  NV_copy(acc->n, reaction, acc->best);
  NV_copy(acc->n, reaction, acc->prev);
  if (acc->type == SICONOS_FRICTION_3D_NSGS_ACCELERATION_ANDERSON) {
    int m = options->iparam[SICONOS_FRICTION_3D_NSGS_IPARAM_ANDERSON_MEMORY];
    if (m <= 0) m = 5;
    acc->memory = m;
    acc->X = calloc((size_t)(m + 1), sizeof(double*));
    acc->F = calloc((size_t)(m + 1), sizeof(double*));
    for (int i = 0; i <= m; ++i) {
      acc->X[i] = NV_calloc(acc->n);
      acc->F[i] = NV_calloc(acc->n);
    }
    acc->small = NV_calloc(m * (m + 2));
  }
  return 1;
}

void fc3d_nsgs_acceleration_free(FC3D_NSGS_Acceleration* acc) {
  free(acc->restarted);
  free(acc->best);
  free(acc->prev);
  free(acc->work);
  if (acc->X) {
    for (int i = 0; i <= acc->memory; ++i) {
      free(acc->X[i]);
      free(acc->F[i]);
    }
  }
  free(acc->X);
  free(acc->F);
  free(acc->small);
  memset(acc, 0, sizeof(*acc));
}

/* reaction <- x, the hooks notified for every contact (old value: the current reaction) */
static void set_reaction(FC3D_NSGS_Acceleration* acc, double* reaction, const double* x,
                         const FC3D_NSGS_Hooks* hooks) {
  for (int c = 0; c < acc->nc; ++c) {
    double r_old[3] = {reaction[3 * c], reaction[3 * c + 1], reaction[3 * c + 2]};
    reaction[3 * c] = x[3 * c];
    reaction[3 * c + 1] = x[3 * c + 1];
    reaction[3 * c + 2] = x[3 * c + 2];
    if (hooks && hooks->reaction_changed)
      hooks->reaction_changed(hooks->data, c, r_old, reaction);
  }
}

static void keep_best(FC3D_NSGS_Acceleration* acc, const double* r, double e) {
  if (e < acc->e_best) {
    acc->e_best = e;
    NV_copy(acc->n, r, acc->best);
  }
}

/* Switch between Nesterov and plain sweeps (docs/devel/FRICTION_CONTACT.md#nsgs-acc).
   The best error "progresses" when it goes below 0.99 x its reference; the reference is reset
   then and at each switch. Nesterov -> plain: no progress for W sweeps and more than W/3
   restarts among them (the extrapolation harms: FEM problems). Plain -> Nesterov: after W
   plain sweeps in any case (the plateaus of Nesterov on stacks are not a reason to stop
   extrapolating). Both go on from the current sweep result. \return 1 after a switch. */
static int nesterov_switch(FC3D_NSGS_Acceleration* acc, double* reaction, double e,
                           const FC3D_NSGS_Hooks* hooks) {
  const int k = acc->sweeps;
  if (acc->e_best < 0.99 * acc->e_ref) {
    acc->e_ref = acc->e_best;
    acc->sweep_ref = k;
  }
  if (acc->window <= 0) return 0;
  int stalled;
  if (acc->plain) {
    /* plain sweeps are a probe of W sweeps: back to the extrapolation in any case (plain
       sweeps that keep improving by a few % per window never stall but may be much slower
       than the extrapolation once it leaves its plateau: BoxesStack1-i8248-254) */
    stalled = k - acc->sweep_switch >= acc->window;
  } else {
    stalled = k - acc->sweep_ref >= acc->window;
    /* restart flag of this sweep in the ring buffer */
    const char restart = e > acc->momentum.e_old;
    char* slot = &acc->restarted[k % acc->window];
    acc->restarts_in_window += restart - *slot;
    *slot = restart;
    stalled = stalled && 3 * acc->restarts_in_window > acc->window;
  }
  if (!stalled) return 0;
  acc->plain = !acc->plain;
  if (acc->plain) acc->fallback++;
  numerics_printf_verbose(1,
                          "------- FC3D - NSGS - Nesterov: %s at sweep %i (best error %e, "
                          "%i restarts in the last %i sweeps)",
                          acc->plain ? "plain sweeps" : "extrapolation again", k, acc->e_best,
                          acc->restarts_in_window, acc->window);
  /* from the current sweep result T(y) (restarting from the best iterate repeats the same
     trajectory: Capsules-i122-1617 cycles), momentum and restart window reset */
  NV_copy(acc->n, reaction, acc->prev);
  nesterov_momentum_init(&acc->momentum);
  memset(acc->restarted, 0, (size_t)acc->window);
  acc->restarts_in_window = 0;
  acc->e_ref = acc->e_best;
  acc->sweep_ref = k;
  acc->sweep_switch = k;
  return 1;
}

static void nesterov_step(FC3D_NSGS_Acceleration* acc, double* reaction, double e,
                          const FC3D_NSGS_Hooks* hooks) {
  int n = acc->n;
  if (nesterov_switch(acc, reaction, e, hooks)) return;
  if (acc->plain) return; /* plain sweeps: the next one starts from T(y) */
  /* function restart: the next sweep starts from T(y) when the error grew */
  double beta = nesterov_momentum_function_restart(&acc->momentum, e);
  if (beta == 0.0) {
    NV_copy(n, reaction, acc->prev);
    return;
  }
  /* work = y = r+ + beta (r+ - r), prev = r+ */
  for (int i = 0; i < n; ++i) {
    acc->work[i] = reaction[i] + beta * (reaction[i] - acc->prev[i]);
    acc->prev[i] = reaction[i];
  }
  set_reaction(acc, reaction, acc->work, hooks);
}

/* Solve the k x k SPD system A g = b in place (Cholesky, column-major A); 0 if not SPD. */
static int small_cholesky_solve(int k, double* A, double* b) {
  for (int j = 0; j < k; ++j) {
    double d = A[j + j * k];
    for (int p = 0; p < j; ++p) d -= A[j + p * k] * A[j + p * k];
    if (!(d > 0.0)) return 0;
    d = sqrt(d);
    A[j + j * k] = d;
    for (int i = j + 1; i < k; ++i) {
      double s = A[i + j * k];
      for (int p = 0; p < j; ++p) s -= A[i + p * k] * A[j + p * k];
      A[i + j * k] = s / d;
    }
  }
  for (int i = 0; i < k; ++i) { /* L y = b */
    double s = b[i];
    for (int p = 0; p < i; ++p) s -= A[i + p * k] * b[p];
    b[i] = s / A[i + i * k];
  }
  for (int i = k - 1; i >= 0; --i) { /* L^T g = y */
    double s = b[i];
    for (int p = i + 1; p < k; ++p) s -= A[p + i * k] * b[p];
    b[i] = s / A[i + i * k];
  }
  return 1;
}

static int anderson_step(FC3D_NSGS_Acceleration* acc, FrictionContactProblem* problem,
                         SolverOptions* options, ComputeErrorPtr computeError,
                         double* reaction, double* velocity, double tolerance, double e_T,
                         double* error, const FC3D_NSGS_Hooks* hooks) {
  int n = acc->n;
  int m = acc->memory;
  /* push (T(x), f = T(x) - x); prev holds x, the start of the sweep */
  if (acc->nhist == m + 1) { /* drop the oldest pair (rotate the pointers) */
    double* x0 = acc->X[0];
    double* f0 = acc->F[0];
    for (int i = 0; i < m; ++i) {
      acc->X[i] = acc->X[i + 1];
      acc->F[i] = acc->F[i + 1];
    }
    acc->X[m] = x0;
    acc->F[m] = f0;
    acc->nhist = m;
  }
  double* Xk = acc->X[acc->nhist];
  double* Fk = acc->F[acc->nhist];
  for (int i = 0; i < n; ++i) {
    Xk[i] = reaction[i];
    Fk[i] = reaction[i] - acc->prev[i];
  }
  acc->nhist++;

  int accepted = 0;
  int k = acc->nhist - 1; /* number of differences */
  if (k >= 1) {
    double* A = acc->small; /* k x k, then the right-hand side (k) */
    double* g = acc->small + k * k;
    double trace = 0.0;
    for (int a = 0; a < k; ++a) {
      for (int b = 0; b <= a; ++b) {
        double s = 0.0;
        for (int i = 0; i < n; ++i)
          s += (acc->F[a + 1][i] - acc->F[a][i]) * (acc->F[b + 1][i] - acc->F[b][i]);
        A[a + b * k] = s;
        A[b + a * k] = s;
      }
      trace += A[a + a * k];
      double s = 0.0;
      for (int i = 0; i < n; ++i) s += (acc->F[a + 1][i] - acc->F[a][i]) * Fk[i];
      g[a] = s;
    }
    double reg = 1e-10 * trace / k + DBL_MIN;
    for (int a = 0; a < k; ++a) A[a + a * k] += reg;
    if (small_cholesky_solve(k, A, g)) {
      /* candidate P_K(T(x) - dX gamma) */
      for (int i = 0; i < n; ++i) {
        double s = Xk[i];
        for (int a = 0; a < k; ++a) s -= (acc->X[a + 1][i] - acc->X[a][i]) * g[a];
        acc->work[i] = s;
      }
      for (int c = 0; c < acc->nc; ++c) soc_projection_3d(&acc->work[3 * c], problem->mu[c]);
      /* error of the candidate (reaction and velocity hold it during the evaluation) */
      double ec = DBL_MAX;
      double* saved = acc->prev; /* x no longer needed: keep T(x) there */
      NV_copy(n, reaction, saved);
      set_reaction(acc, reaction, acc->work, hooks);
      (*computeError)(problem, reaction, velocity, tolerance, options, &ec);
      keep_best(acc, reaction, ec);
      if (ec < e_T) {
        accepted = 1;
        *error = ec;
        if (ec < tolerance) return 0;
      } else {
        set_reaction(acc, reaction, saved, hooks); /* back to T(x) */
      }
    }
  }
  if (!accepted && k >= 1) {
    /* rejected: the plain step, the memory restarted from (T(x), f) */
    acc->count++;
    if (Xk != acc->X[0]) {
      NV_copy(n, Xk, acc->X[0]);
      NV_copy(n, Fk, acc->F[0]);
    }
    acc->nhist = 1;
  }
  /* the next sweep starts from reaction */
  NV_copy(n, reaction, acc->prev);
  return 1;
}

int fc3d_nsgs_acceleration_step(FC3D_NSGS_Acceleration* acc, FrictionContactProblem* problem,
                                SolverOptions* options, ComputeErrorPtr computeError,
                                double* reaction, double* velocity, double tolerance,
                                double* error, const FC3D_NSGS_Hooks* hooks) {
  double e = DBL_MAX;
  acc->sweeps++;
  (*computeError)(problem, reaction, velocity, tolerance, options, &e);
  *error = e;
  keep_best(acc, reaction, e);
  if (e < tolerance) return 0;
  if (acc->type == SICONOS_FRICTION_3D_NSGS_ACCELERATION_NESTEROV) {
    nesterov_step(acc, reaction, e, hooks);
    return 1;
  }
  return anderson_step(acc, problem, options, computeError, reaction, velocity, tolerance, e,
                       error, hooks);
}

void fc3d_nsgs_acceleration_finish(FC3D_NSGS_Acceleration* acc,
                                   FrictionContactProblem* problem, SolverOptions* options,
                                   ComputeErrorPtr computeError, double* reaction,
                                   double* velocity, double tolerance, double* error,
                                   const FC3D_NSGS_Hooks* hooks) {
  /* the best iterate (the current reaction may be an extrapolated point outside K) */
  set_reaction(acc, reaction, acc->best, hooks);
  (*computeError)(problem, reaction, velocity, tolerance, options, error);
  const int count = acc->type == SICONOS_FRICTION_3D_NSGS_ACCELERATION_NESTEROV
                        ? acc->momentum.restarts
                        : acc->count;
  options->iparam[SICONOS_FRICTION_3D_NSGS_IPARAM_ACCELERATION_COUNT] = count;
  options->iparam[SICONOS_FRICTION_3D_NSGS_IPARAM_ACCELERATION_FALLBACK] = acc->fallback;
  numerics_printf_verbose(
      1, "------- FC3D - NSGS - acceleration %i: %i %s, error %e", acc->type, count,
      acc->type == SICONOS_FRICTION_3D_NSGS_ACCELERATION_NESTEROV ? "restarts"
                                                                  : "rejected candidates",
      *error);
}
