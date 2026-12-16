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
#include "fc3d_Solvers.h"         // for fc3d_nsgs_set_default
#include "fc3d_compute_error.h"   // for fc3d_compute_error_given_Mz
#include "fc3d_nsgs_hooks.h"      // for fc3d_nsgs_with_hooks
#include "gfc3d_Solvers.h"        // for gfc3d_nsgs
#include "gfc3d_compute_error.h"  // for gfc3d_compute_error
#include "numerics_errors.h"      // for numerics_error
#include "numerics_verbose.h"     // for numerics_printf_verbose
#include "safe_casts.h"           // for to_blasint
#include "solver_registry.h"

/* Data of the hooks. The proxy problem is the first member: the error hook receives a
 * pointer to it (ComputeErrorPtr has no user data). */
typedef struct {
  /** problem given to fc3d_nsgs: M = diag(W_ii) (NM_SPARSE_BLOCK), q = local q (rewritten
   * by before_local), mu of the global problem */
  FrictionContactProblem proxy;
  /** reduced problem seen by the error: M = diag(W_ii), q = q_red */
  FrictionContactProblem reduced;
  int n, m, nc;
  const double* b;
  NumericsMatrix* Hs; /* sparse copy of H (CSC) */
  NumericsMatrix* Z;  /* M^{-1} H (CSC) */
  CSparseMatrix* Hc;
  CSparseMatrix* Zc;
  double* v_free; /* M^{-1} q */
  double* v;      /* current global velocity v_free + Z r */
  double* q_red;  /* H^T v_free + b */
  double* work_n;
  double* work_m;
  int recompute_interval;
} GFC3D_NSGS_Data;

/* v = v_free + Z r */
static void gfc3d_nsgs_velocity_from_reaction(GFC3D_NSGS_Data* d, const double* r, double* v) {
  NV_copy(d->n, d->v_free, v);
  if (d->m > 0) NM_gemv(1.0, d->Z, r, 1.0, v);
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
  const CS_INT* Hp = d->Hc->p;
  const CS_INT* Hi = d->Hc->i;
  const double* Hx = d->Hc->x;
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
  const CS_INT* Zp = d->Zc->p;
  const CS_INT* Zi = d->Zc->i;
  const double* Zx = d->Zc->x;
  const int pos = 3 * contact;
  for (int k = 0; k < 3; k++) {
    const double delta = reaction[pos + k] - r_old[k];
    if (delta == 0.0) continue;
    for (CS_INT p = Zp[pos + k]; p < Zp[pos + k + 1]; p++) d->v[Zi[p]] += Zx[p] * delta;
  }
}

/* error of the reduced problem without W: W r = H^T (Z r) */
static int hook_compute_error(FrictionContactProblem* problem, double* z, double* w,
                              double tolerance, SolverOptions* options, double* error) {
  GFC3D_NSGS_Data* d = (GFC3D_NSGS_Data*)problem; /* problem == &d->proxy */
  NM_gemv(1.0, d->Z, z, 0.0, d->work_n);
  NM_tgemv(1.0, d->Hs, d->work_n, 0.0, d->work_m);
  return fc3d_compute_error_given_Mz(&d->reduced, z, d->work_m, w, tolerance, options, error);
}

/* Largest diagonal block of M inverted densely. Above it (FEM matrices are one connected
 * component, i.e. one block of size n), Z is computed by a sparse LU of M. */
#define GFC3D_NSGS_MAX_DIAGONAL_BLOCK 64

static int gfc3d_nsgs_build_Z(GlobalFrictionContactProblem* problem, GFC3D_NSGS_Data* d) {
  const int n = d->n;
  const int m = d->m;
  int info = 0;

  NumericsMatrix* Minv = NULL;
  NumericsMatrix* Ms = NULL;

  if (problem->M_inverse) {
    numerics_printf_verbose(1, "gfc3d_nsgs: Z = M^{-1} H with the given inverse of M");
    Minv = NM_copy_to_sparse(problem->M_inverse, 0.0);
  } else {
    Ms = NM_copy_to_sparse(problem->M, 0.0);
    size_t block_number = 0;
    size_t* blocksizes = NULL;
    if (NM_is_small_diagonal_block_matrix(Ms, GFC3D_NSGS_MAX_DIAGONAL_BLOCK, &block_number,
                                          &blocksizes)) {
      numerics_printf_verbose(1, "gfc3d_nsgs: M is block diagonal (%zu blocks)", block_number);
      Minv = NM_inverse_diagonal_block_matrix(Ms, (int)block_number, blocksizes);
    }
    free(blocksizes);
  }

  if (Minv) {
    NM_gemv(1.0, Minv, problem->q, 0.0, d->v_free);
    d->Z = NM_multiply(Minv, d->Hs);
    NM_free(Minv);
  } else {
    /* general M: one LU factorization, then 3 solves per contact (columns of H) */
    numerics_printf_verbose(1, "gfc3d_nsgs: M is not block diagonal, Z by %d solves", d->nc);
    info = NM_LU_factorize(Ms);
    if (info) {
      NM_free(Ms);
      return numerics_error("gfc3d_nsgs", "LU factorization of M failed (info = %d)", info);
    }
    NV_copy(n, problem->q, d->v_free);
    info = NM_LU_solve(Ms, d->v_free, 1);

    d->Z = NM_create(NM_SPARSE, n, m);
    NM_triplet_alloc(d->Z, (CS_INT)(d->Hc->p[m] > 0 ? d->Hc->p[m] : 1));
    d->Z->sparse->origin = NSM_TRIPLET;
    double* cols = NV_calloc(3 * n);
    const CS_INT* Hp = d->Hc->p;
    const CS_INT* Hi = d->Hc->i;
    const double* Hx = d->Hc->x;
    for (int c = 0; c < d->nc && !info; c++) {
      NV_memzero(cols, 3 * n);
      for (int k = 0; k < 3; k++)
        for (CS_INT p = Hp[3 * c + k]; p < Hp[3 * c + k + 1]; p++) cols[k * n + Hi[p]] = Hx[p];
      info = NM_LU_solve(Ms, cols, 3);
      for (int k = 0; k < 3; k++)
        for (int i = 0; i < n; i++)
          if (cols[k * n + i] != 0.0) NM_entry(d->Z, i, 3 * c + k, cols[k * n + i]);
    }
    free(cols);
    if (info) {
      NM_free(Ms);
      return numerics_error("gfc3d_nsgs", "solve with M failed (info = %d)", info);
    }
  }
  if (Ms) NM_free(Ms);

  d->Zc = NM_csc(d->Z);
  return d->Zc ? 0 : numerics_error("gfc3d_nsgs", "Z = M^{-1} H could not be built");
}

/* proxy M: the diagonal blocks W_cc = H_c^T Z_c in a block-diagonal NM_SPARSE_BLOCK */
static NumericsMatrix* gfc3d_nsgs_diagonal_blocks(GFC3D_NSGS_Data* d) {
  const int nc = d->nc;
  NumericsMatrix* W = NM_create(NM_SPARSE_BLOCK, d->m, d->m);
  SparseBlockStructuredMatrix* sbm = W->sparse_block;
  sbm->nbblocks = nc;
  sbm->blocknumber0 = nc;
  sbm->blocknumber1 = nc;
  sbm->block = (double**)malloc((size_t)nc * sizeof(double*));
  sbm->blocksize0 = NA_alloc(nc);
  sbm->blocksize1 = NA_alloc(nc);
  sbm->filled1 = nc + 1;
  sbm->filled2 = nc;
  sbm->index1_data = NA_alloc(nc + 1);
  sbm->index2_data = NA_alloc(nc);

  const CS_INT* Hp = d->Hc->p;
  const CS_INT* Hi = d->Hc->i;
  const double* Hx = d->Hc->x;
  const CS_INT* Zp = d->Zc->p;
  const CS_INT* Zi = d->Zc->i;
  const double* Zx = d->Zc->x;
  double* zcol = d->work_n; /* scattered column of Z, zero outside the scatter */
  NV_memzero(zcol, d->n);

  for (int c = 0; c < nc; c++) {
    sbm->blocksize0[c] = 3 * (c + 1);
    sbm->blocksize1[c] = 3 * (c + 1);
    sbm->index1_data[c] = c;
    sbm->index2_data[c] = c;
    double* block = NV_alloc(9);
    for (int l = 0; l < 3; l++) {
      const int col = 3 * c + l;
      for (CS_INT p = Zp[col]; p < Zp[col + 1]; p++) zcol[Zi[p]] = Zx[p];
      for (int k = 0; k < 3; k++) {
        const int row = 3 * c + k;
        double s = 0.0;
        for (CS_INT p = Hp[row]; p < Hp[row + 1]; p++) s += Hx[p] * zcol[Hi[p]];
        block[k + 3 * l] = s;
      }
      for (CS_INT p = Zp[col]; p < Zp[col + 1]; p++) zcol[Zi[p]] = 0.0;
    }
    sbm->block[c] = block;
  }
  sbm->index1_data[nc] = nc;
  return W;
}

static void gfc3d_nsgs_data_free(GFC3D_NSGS_Data* d) {
  if (d->proxy.M) NM_free(d->proxy.M);
  free(d->proxy.q);
  if (d->Hs) NM_free(d->Hs);
  if (d->Z) NM_free(d->Z);
  free(d->v_free);
  free(d->v);
  free(d->q_red);
  free(d->work_n);
  free(d->work_m);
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
  d.recompute_interval = options->iparam[SICONOS_GLOBAL_FRICTION_3D_NSGS_IPARAM_RECOMPUTE_V];
  d.v_free = NV_calloc(n);
  d.v = NV_calloc(n);
  d.work_n = NV_calloc(n);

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

  d.Hs = NM_copy_to_sparse(problem->H, 0.0);
  d.Hc = NM_csc(d.Hs);
  *info = gfc3d_nsgs_build_Z(problem, &d);
  if (*info) {
    gfc3d_nsgs_data_free(&d);
    return;
  }

  d.q_red = NV_calloc(m);
  d.work_m = NV_calloc(m);
  NV_copy(m, problem->b, d.q_red);
  NM_tgemv(1.0, d.Hs, d.v_free, 1.0, d.q_red); /* q_red = H^T v_free + b */

  d.proxy.dimension = 3;
  d.proxy.numberOfContacts = nc;
  d.proxy.mu = problem->mu;
  d.proxy.q = NV_alloc(m);
  /* before the first local solve, q is rewritten; q_red is a consistent initial value */
  NV_memcpy(d.proxy.q, d.q_red, m);
  d.proxy.M = gfc3d_nsgs_diagonal_blocks(&d);
  d.reduced = d.proxy;
  d.reduced.q = d.q_red;

  gfc3d_nsgs_velocity_from_reaction(&d, reaction, d.v);

  FC3D_NSGS_Hooks hooks = {&d, hook_start_sweep, hook_before_local, hook_reaction_changed,
                           hook_compute_error};
  fc3d_nsgs_with_hooks(&d.proxy, reaction, velocity, info, options, &hooks);

  /* outputs from the final reaction (not from the accumulated v) */
  gfc3d_nsgs_velocity_from_reaction(&d, reaction, globalVelocity);
  NV_copy(m, problem->b, velocity);
  NM_tgemv(1.0, d.Hs, globalVelocity, 1.0, velocity);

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
  options->iparam[SICONOS_GLOBAL_FRICTION_3D_NSGS_IPARAM_RECOMPUTE_V] = 1;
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
