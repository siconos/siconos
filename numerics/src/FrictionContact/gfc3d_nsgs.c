// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/* Velocity-update NSGS for the global friction-contact problem
 *
 *   M v = q + H r,  u = H^T v + b,  K* ∋ u + g(u) ⊥ r ∈ K.
 *
 * Same iterates as fc3d_nsgs() on the reduced problem (W = H^T M^{-1} H,
 * q_red = H^T M^{-1} q + b), up to rounding, without W: the global velocity
 * v = v_free + Z r (v_free = M^{-1} q, Z = M^{-1} H) is kept up to date and
 *
 *   q_red,i + sum_{j != i} W_ij r_j = H_i^T v + b_i - W_ii r_i,   W_ii = H_i^T Z_i,
 *   after a change delta_i of r_i:   v += Z_i delta_i.
 *
 * The NSGS loop is the one of fc3d_nsgs() (fc3d_nsgs_with_hooks()) on a problem whose M
 * holds only the diagonal blocks W_ii and whose q is rewritten before each local solve.
 * The stopping test is the error of the global problem (gfc3d_compute_error()), the error
 * reported at the end.
 * See docs/devel/GLOBAL_FRICTION_CONTACT.md#nsgs-velocity.
 */

#include <assert.h>  // for assert
#include <stdbool.h>
#include <stdlib.h>  // for calloc, malloc, free
#include <string.h>  // for memcpy, memset

#include "CSparseMatrix.h"  // for CSparseMatrix
#include "FrictionContactProblem.h"
#include "FrictionContact_options.h"
#include "GlobalFrictionContactProblem.h"
#include "NumericsFwd.h"
#include "NumericsMatrix.h"  // for NM_gemv, NM_tgemv, NM_LU_solve, NM_multiply...
#include "NumericsSparseMatrix.h"
#include "NumericsVector.h"  // for NV_alloc
#include "SiconosBlas.h"     // for cblas_dnrm2, cblas_dcopy
#include "SolverOptions.h"
#include "SparseBlockMatrix.h"
#include "fc3d_Solvers.h"            // for fc3d_nsgs_set_default
#include "fc3d_nsgs_acceleration.h"  // for fc3d_nsgs_acceleration_resolve_auto
#include "fc3d_nsgs_hooks.h"         // for fc3d_nsgs_with_hooks
#include "gfc3d_Solvers.h"           // for gfc3d_nsgs
#include "gfc3d_compute_error.h"     // for gfc3d_compute_error
#include "gfc3d_ipm_tools.h"         // for gfc3d_rigid_bodies_mass
#include "gfc3d_reduced_operator.h"  // for GFC3D_ReducedOperator
#include "numerics_errors.h"         // for numerics_error
#include "numerics_verbose.h"        // for numerics_printf_verbose
#include "safe_casts.h"              // for to_blasint
#include "solver_registry.h"

/* Data of the hooks. The proxy problem is the first member: the error hook receives a
 * pointer to it (ComputeErrorPtr has no user data). */
typedef struct {
  /** problem given to fc3d_nsgs: M = diag(W_ii) (NM_SPARSE_BLOCK), q = local q (rewritten
   * by before_local), mu of the global problem */
  FrictionContactProblem proxy;
  int n, m, nc;
  const double* b;
  /** the global problem and the norms of q and b (its error is the stopping test) */
  GlobalFrictionContactProblem* global;
  double norm_q, norm_b;
  double* v_err; /* v = v_free + Z r of the evaluated reaction */
  /** Z = M^{-1} H, v_free, q_red, diag(W_ii) (gfc3d_reduced_operator.h) */
  GFC3D_ReducedOperator op;
  double* v; /* current global velocity v_free + Z r */
  double* work_m;
  int recompute_interval;
} GFC3D_NSGS_Data;

/* v = v_free + Z r */
static void gfc3d_nsgs_velocity_from_reaction(GFC3D_NSGS_Data* d, const double* r, double* v) {
  gfc3d_reduced_operator_velocity(&d->op, r, v);
}

static void hook_start_sweep(void* data, int iter, const double* reaction) {
  GFC3D_NSGS_Data* d = (GFC3D_NSGS_Data*)data;
  /* v = v_free + Z r at the start of the first sweep (already done) and every
   * recompute_interval sweeps, against the drift of the accumulated updates */
  if (iter > 1 && d->recompute_interval > 0 && (iter - 1) % d->recompute_interval == 0)
    gfc3d_nsgs_velocity_from_reaction(d, reaction, d->v);
}

/* local q of contact c: H_c^T v + b_c - W_cc r_c = q_red,c + sum_{j != c} W_cj r_j */
static void hook_before_local(void* data, int contact, const double* reaction) {
  GFC3D_NSGS_Data* d = (GFC3D_NSGS_Data*)data;
  const CS_INT* Hp = d->op.Hc->p;
  const CS_INT* Hi = d->op.Hc->i;
  const double* Hx = d->op.Hc->x;
  const int pos = 3 * contact;
  const double* Wcc = d->proxy.M->sparse_block->block[contact];
  const double* rc = &reaction[pos];
  double* q = &d->proxy.q[pos];
  for (int k = 0; k < 3; k++) {
    double s = 0.0;
    for (CS_INT p = Hp[pos + k]; p < Hp[pos + k + 1]; p++) s += Hx[p] * d->v[Hi[p]];
    q[k] = s + d->b[pos + k] - (Wcc[k] * rc[0] + Wcc[k + 3] * rc[1] + Wcc[k + 6] * rc[2]);
  }
}

/* v += Z_c (r_c - r_old) */
static void hook_reaction_changed(void* data, int contact, const double* r_old,
                                  const double* reaction) {
  GFC3D_NSGS_Data* d = (GFC3D_NSGS_Data*)data;
  const CS_INT* Zp = d->op.Zc->p;
  const CS_INT* Zi = d->op.Zc->i;
  const double* Zx = d->op.Zc->x;
  const int pos = 3 * contact;
  for (int k = 0; k < 3; k++) {
    const double delta = reaction[pos + k] - r_old[k];
    if (delta == 0.0) continue;
    for (CS_INT p = Zp[pos + k]; p < Zp[pos + k + 1]; p++) d->v[Zi[p]] += Zx[p] * delta;
  }
}

/* error of the global problem, the stopping test (the error reported at the end: the test
   and the result agree), w = u = H^T v + b. Same scale as the error of the reduced problem
   (reference |H^T v - H^T M^{-1} q| + |H^T M^{-1} q + b|, cached with rho in the options).
   The relative residual of M v = q + H r is left out: v = v_free + Z r by construction, so it
   is round-off (two sparse products less). When the error is below the tolerance, the full
   error of the global problem (with that residual, the error reported at the end) decides:
   the complementarity error alone can be 0 (tolerance 1e-300 reached, final error above). */
static int hook_compute_error(FrictionContactProblem* problem, double* z, double* w,
                              double tolerance, SolverOptions* options, double* error) {
  GFC3D_NSGS_Data* d = (GFC3D_NSGS_Data*)problem; /* problem == &d->proxy */
  /* v of z: the v kept by the hooks (every write of the reaction goes through
     reaction_changed, so d->v = v_free + Z z up to the drift of the accumulated updates,
     removed every recompute_interval sweeps); a product with Z less per evaluation (half the
     cost of a sweep with a dense Z: FEM) */
  NV_copy(d->n, d->v, d->v_err);
  int info = gfc3d_compute_error_complementarity(d->global, z, w, d->v_err, options, error);
  if (info || *error > tolerance) return 1;
  return gfc3d_compute_error(d->global, z, w, d->v_err, tolerance, options, d->norm_q,
                             d->norm_b, error);
}

static void gfc3d_nsgs_data_free(GFC3D_NSGS_Data* d) {
  free(d->proxy.q);
  gfc3d_reduced_operator_free(&d->op); /* owns proxy.M = op.W_diag */
  free(d->v);
  free(d->work_m);
  free(d->v_err);
}

void gfc3d_nsgs(GlobalFrictionContactProblem* restrict problem, double* restrict reaction,
                double* restrict velocity, double* restrict globalVelocity, int* restrict info,
                SolverOptions* restrict options) {
  const int nc = problem->numberOfContacts;
  const int n = problem->M->size0;
  const int m = 3 * nc;

  assert(problem->dimension == 3);
  assert(problem->M->size0 == problem->M->size1);
  assert(nc == 0 || problem->H->size0 == n);
  assert(nc == 0 || problem->H->size1 == m);

  GFC3D_NSGS_Data d;
  memset(&d, 0, sizeof(d));
  d.n = n;
  d.m = m;
  d.nc = nc;
  d.b = problem->b;
  d.global = problem;
  d.norm_q = NV_nrm2(n, problem->q);
  d.norm_b = NV_nrm2(m, problem->b);
  d.v_err = NV_calloc(n);
  d.recompute_interval = options->iparam[SICONOS_GLOBAL_FRICTION_3D_NSGS_IPARAM_RECOMPUTE_V];
  d.v = NV_calloc(n);

  if (nc == 0) {
    /* no contact: v = M^{-1} q */
    NV_copy(n, problem->q, globalVelocity);
    NumericsMatrix* Ms = NM_copy(problem->M);
    *info = NM_LU_solve(Ms, globalVelocity, 1);
    NM_free(Ms);
    options->dparam[SICONOS_DPARAM_RESIDU] = 0.0;
    options->iparam[SICONOS_IPARAM_ITER_DONE] = 0;
    gfc3d_nsgs_data_free(&d);
    return;
  }

  *info = gfc3d_reduced_operator_init(&d.op, problem);
  if (*info) {
    gfc3d_nsgs_data_free(&d);
    return;
  }

  d.work_m = NV_calloc(m);

  d.proxy.dimension = 3;
  d.proxy.numberOfContacts = nc;
  d.proxy.mu = problem->mu;
  d.proxy.q = NV_alloc(m);
  /* before the first local solve, q is rewritten; q_red is a consistent initial value */
  NV_memcpy(d.proxy.q, d.op.q_red, m);
  d.proxy.M = d.op.W_diag;

  gfc3d_nsgs_velocity_from_reaction(&d, reaction, d.v);

  FC3D_NSGS_Hooks hooks = {&d, hook_start_sweep, hook_before_local, hook_reaction_changed,
                           hook_compute_error};
  /* AUTO acceleration: Nesterov on rigid bodies only */
  const int acceleration =
      fc3d_nsgs_acceleration_resolve_auto(options, gfc3d_rigid_bodies_mass(problem->M));
  fc3d_nsgs_with_hooks(&d.proxy, reaction, velocity, info, options, &hooks);
  options->iparam[SICONOS_FRICTION_3D_NSGS_IPARAM_ACCELERATION] = acceleration;

  /* outputs from the final reaction (not from the accumulated v) */
  gfc3d_nsgs_velocity_from_reaction(&d, reaction, globalVelocity);
  NV_copy(m, problem->b, velocity);
  NM_tgemv(1.0, d.op.Hs, globalVelocity, 1.0, velocity);

  /* error of the global problem, as gfc3d_nsgs_wr */
  double norm_q = NV_nrm2(n, problem->q);
  double norm_b = NV_nrm2(m, problem->b);
  double error = 0.0;
  gfc3d_compute_error(problem, reaction, velocity, globalVelocity,
                      options->dparam[SICONOS_DPARAM_TOL], options, norm_q, norm_b, &error);
  options->dparam[SICONOS_DPARAM_RESIDU] = error;

  gfc3d_nsgs_data_free(&d);
}

void gfc3d_nsgs_set_default(SolverOptions* options) {
  /* same options as fc3d_nsgs (it allocates the internal solver) */
  fc3d_nsgs_set_default(options);
  /* every 10 sweeps (2026-12-20; was 1): the recomputation is a product with Z, half the cost
     of a sweep when Z is dense (FEM: 3.9 -> 2.1 ms per sweep on LMA_block nc 160), 13-15 % on
     rigid bodies; the drift of 10 sweeps of updates is round-off (reactions within 5e-13 of
     GFC3D_NSGS_WR, docs/devel/GLOBAL_FRICTION_CONTACT.md#nsgs-velocity) */
  options->iparam[SICONOS_GLOBAL_FRICTION_3D_NSGS_IPARAM_RECOMPUTE_V] = 10;
}

/* ===========================================================================
 * Solver Registration
 * ===========================================================================
 * This registers SICONOS_GLOBAL_FRICTION_3D_NSGS in the global solver registry, enabling:
 * - Dynamic solver lookup by ID
 * - Runtime solver introspection
 * - Elimination of giant switch statements in drivers
 */

static int gfc3d_nsgs_init_wrap(void* problem, SolverOptions* options) {
  /* set_default already called by solver_options_create */
  (void)problem;
  (void)options;
  return NUMERICS_OK;
}

static int gfc3d_nsgs_solve_wrap(void* problem, double* reaction, double* velocity,
                                 double* globalVelocity, SolverOptions* options) {
  int info = NUMERICS_OK;
  gfc3d_nsgs((GlobalFrictionContactProblem*)problem, reaction, velocity, globalVelocity, &info,
             options);
  return info;
}

static void gfc3d_nsgs_free_wrap(void* problem, SolverOptions* options) {
  (void)problem;
  (void)options;
}

REGISTER_SOLVER_3VAR(SICONOS_GLOBAL_FRICTION_3D_NSGS, "GFC3D_NSGS",
                     "Non-smooth Gauss-Seidel for 3D Global Friction Contact, velocity update "
                     "(same iterates as GFC3D_NSGS_WR without W)",
                     gfc3d_nsgs_init_wrap, gfc3d_nsgs_solve_wrap, gfc3d_nsgs_free_wrap,
                     NULL,                   /* error function */
                     gfc3d_nsgs_set_default, /* set_default */
                     10000,                  /* default_max_iter */
                     1e-4,                   /* default_tol */
                     0 /* is_local_solver */);
