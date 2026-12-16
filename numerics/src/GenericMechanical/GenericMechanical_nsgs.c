// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*! \file GenericMechanical_nsgs.c
 *  \brief Non-Smooth Gauss-Seidel solver for GenericMechanicalProblem.
 */

#include <assert.h>  // for assert
#include <math.h>    // for fabs, sqrt, isnan
#ifndef __cplusplus
#include <stdbool.h>  // for true
#endif
#include <stdio.h>   // for printf, size_t
#include <stdlib.h>  // for free, malloc
#include <string.h>  // for NULL, memcpy

#include "FrictionContactProblem.h"     // IWYU pragma: keep
#include "GenericMechanicalProblem.h"   // for GMP_LocalProblem, GenericM...
#include "GenericMechanical_Solvers.h"  // for gmp_compute_error, gmp_gauss_seidel
#include "GenericMechanical_cst.h"      // for SICONOS_GENERIC_MECHANICAL...
#include "LCP_Solvers.h"                // for lcp_compute_error_only
#include "NonSmoothDrivers.h"           // for fc3d_driver, linearComplem...
#include "NumericsFwd.h"                // for SolverOptions
#include "NumericsMatrix.h"             // for NM_row_prod_no_diag, NM_ex...
#include "NumericsVector.h"             // for NV_alloc, NV_memcpy...
#include "RelayProblem.h"               // for RelayProblem
#include "Relay_Solvers.h"              // for relay_compute_error
#include "SiconosBlas.h"                // for cblas_dnrm2, cblas_dgemv
#include "SolverOptions.h"              // for SolverOptions, solver_opti...
#include "convex_set.h"                 // for convex_set
#include "fc2d_compute_error.h"         // for fc2d_compute_modified_local_velocity
#include "fc3d_compute_error.h"         // for fc3d_compute_modified_local_velocity
#include "natural_map_error.h"          // for natural_map_error_add
#include "numerics_errors.h"
#include "numerics_verbose.h"

/* #define DEBUG_NOCOLOR */
/* #define DEBUG_STDOUT */
/* #define DEBUG_MESSAGES */
#include "siconos_debug.h"  // for DEBUG_PRINTF, DEBUG_EXPR

#ifdef DEBUG_MESSAGES
#include "NumericsVector.h"
#endif

/* ===========================================================================
 * Local problem operations (vtable)
 * ===========================================================================
 * Each supported problem type registers three callbacks:
 *  - solve_local:     solve one block given its diagonal block and q_local
 *  - detach_diag_block: clean up the view on the global diagonal block
 * ===========================================================================
 */

/** Operations for one local problem type inside a GenericMechanicalProblem. */
typedef struct {
  const char* name;
  int solver_options_index; /* index in options->internalSolvers used by this type */
  int (*solve_local)(GMP_LocalProblem* local, double* diag_block, double* sol, double* w,
                     SolverOptions* options);
  void (*detach_diag_block)(GMP_LocalProblem* local);
} GMP_ProblemOps;

/* EQUALITY: linear system -M R = q_local */
static int gmp_equality_solve_local(GMP_LocalProblem* local, double* diag_block, double* sol,
                                    double* w, SolverOptions* options) {
  (void)w;
  (void)options;
  NumericsMatrix* M =
      NM_create_with_data(NM_DENSE, (int)local->size, (int)local->size, diag_block);

  for (size_t i = 0; i < local->size; ++i) sol[i] = -local->q_local[i];

  int info = NM_LU_solve(NM_preserve(M), sol, 1);
  NM_unpreserve(M);
  M->dense = NULL;
  NM_free(M);
  return info;
}

static void gmp_equality_detach_diag_block(GMP_LocalProblem* local) { (void)local; }

/* LCP */
static int gmp_lcp_solve_local(GMP_LocalProblem* local, double* diag_block, double* sol,
                               double* w, SolverOptions* options) {
  LinearComplementarityProblem* lcpProblem = (LinearComplementarityProblem*)local->problem;
  lcpProblem->M->dense = diag_block;
  return linearComplementarity_driver(lcpProblem, sol, w, options);
}

static void gmp_lcp_detach_diag_block(GMP_LocalProblem* local) {
  LinearComplementarityProblem* lcpProblem = (LinearComplementarityProblem*)local->problem;
  lcpProblem->M->dense = NULL;
}

/* RELAY */
static int gmp_relay_solve_local(GMP_LocalProblem* local, double* diag_block, double* sol,
                                 double* w, SolverOptions* options) {
  RelayProblem* relayProblem = (RelayProblem*)local->problem;
  relayProblem->M->dense = diag_block;
  return relay_driver(relayProblem, sol, w, options);
}

static void gmp_relay_detach_diag_block(GMP_LocalProblem* local) {
  RelayProblem* relayProblem = (RelayProblem*)local->problem;
  relayProblem->M->dense = NULL;
}

/* FC3D */
static int gmp_fc3d_solve_local(GMP_LocalProblem* local, double* diag_block, double* sol,
                                double* w, SolverOptions* options) {
  FrictionContactProblem* fcProblem = (FrictionContactProblem*)local->problem;
  assert(fcProblem);
  assert(fcProblem->M);
  assert(fcProblem->q);
  fcProblem->M->dense = diag_block;
  return fc3d_driver(fcProblem, sol, w, options);
}

static void gmp_fc3d_detach_diag_block(GMP_LocalProblem* local) {
  FrictionContactProblem* fcProblem = (FrictionContactProblem*)local->problem;
  fcProblem->M->dense = NULL;
}

/* FC2D */
static int gmp_fc2d_solve_local(GMP_LocalProblem* local, double* diag_block, double* sol,
                                double* w, SolverOptions* options) {
  FrictionContactProblem* fcProblem = (FrictionContactProblem*)local->problem;
  assert(fcProblem);
  assert(fcProblem->M);
  assert(fcProblem->q);
  fcProblem->M->dense = diag_block;
  return fc2d_driver(fcProblem, sol, w, options);
}

static void gmp_fc2d_detach_diag_block(GMP_LocalProblem* local) {
  FrictionContactProblem* fcProblem = (FrictionContactProblem*)local->problem;
  fcProblem->M->dense = NULL;
}

/** Lookup table of operations, indexed by SICONOS_NUMERICS_PROBLEM_TYPE. */
static const GMP_ProblemOps* gmp_get_ops(int type) {
  static const GMP_ProblemOps equality_ops = {"EQUALITY", -1, gmp_equality_solve_local,
                                              gmp_equality_detach_diag_block};
  static const GMP_ProblemOps lcp_ops = {"LCP", 0, gmp_lcp_solve_local,
                                         gmp_lcp_detach_diag_block};
  static const GMP_ProblemOps relay_ops = {"RELAY", 2, gmp_relay_solve_local,
                                           gmp_relay_detach_diag_block};
  static const GMP_ProblemOps fc2d_ops = {"FC2D", 3, gmp_fc2d_solve_local,
                                          gmp_fc2d_detach_diag_block};
  static const GMP_ProblemOps fc3d_ops = {"FC3D", 1, gmp_fc3d_solve_local,
                                          gmp_fc3d_detach_diag_block};

  switch (type) {
    case SICONOS_NUMERICS_PROBLEM_EQUALITY:
      return &equality_ops;
    case SICONOS_NUMERICS_PROBLEM_LCP:
      return &lcp_ops;
    case SICONOS_NUMERICS_PROBLEM_RELAY:
      return &relay_ops;
    case SICONOS_NUMERICS_PROBLEM_FC2D:
      return &fc2d_ops;
    case SICONOS_NUMERICS_PROBLEM_FC3D:
      return &fc3d_ops;
    default:
      return NULL;
  }
}

/** Build the local right-hand side q for one block of a GenericMechanicalProblem.
 *
 *  For the global problem
 *      M reaction + q = velocity
 *  the local problem associated with block \a blockRowIndex is built from the
 *  off-diagonal contribution of the current iterate \a reaction:
 *
 *      q_local = q_global(blockRowIndex) + M_offdiag(blockRowIndex,:) * reaction
 *
 *  In practice, this function copies the corresponding block of the global
 *  vector problem->q into \a q_local and then adds the row-block product of M
 *  excluding the diagonal block (via NM_row_prod_no_diag).
 *
 *  \param[in]  problem         the global GenericMechanicalProblem
 *  \param[in]  blockRowIndex    block-row index in M (used for SBM storage)
 *  \param[in]  row_start    first row of the block in dense storage (unused for SBM)
 *  \param[in]  block_size   size of the local block
 *  \param[in]  reaction     current global reaction iterate
 *  \param[out] q_local      local right-hand side, must be allocated with size >= block_size
 */
static void gmp_build_local_q(const GenericMechanicalProblem* problem, int blockRowIndex,
                              size_t row_start, size_t block_size, const double* reaction,
                              double* q_local) {
  assert(problem);
  assert(problem->q);
  assert(reaction);
  assert(q_local);

  NV_memcpy(q_local, &(problem->q[row_start]), block_size);
  /* Add the off-diagonal block row product.  NM_row_prod_no_diag temporarily
   * zeros the diagonal block in the x vector and restores it; the cast below
   * reflects that the function is not const-correct, but the input vector is
   * logically unchanged on return. */
  CHECK_RETURN(NM_row_prod_no_diag((int)problem->globalSize, (int)block_size, blockRowIndex,
                                   (int)row_start, problem->M, (double*)reaction, q_local,
                                   NULL, 0) == NUMERICS_OK);
}

/* ===========================================================================
 * Gauss-Seidel workspace
 * ===========================================================================
 */

/** Workspace used by the Non-Smooth Gauss-Seidel iteration.
 *
 *  If \a owns_memory is false, the buffers are views into options->dWork and
 *  must not be freed by the workspace destructor.
 */
typedef struct {
  double* previous_reaction;
  double* buff_velocity;
  double* diag_dense_buffer;
  int owns_memory;
} GMP_GS_Workspace;

/** Create a workspace for gmp_gauss_seidel.
 *
 *  If \a options->dWork is non-NULL it is reused (previous_reaction/buff_velocity);
 *  otherwise memory is allocated and \a owns_memory is set to true.
 *  The dense diagonal buffer is allocated only when needed.
 */
static GMP_GS_Workspace gmp_gs_workspace_create(GenericMechanicalProblem* problem,
                                                SolverOptions* options, NM_types storageType) {
  GMP_GS_Workspace ws = {0};
  if (options->dWork) {
    ws.previous_reaction = options->dWork;
    ws.owns_memory = 0;
  } else {
    ws.previous_reaction = NV_alloc((size_t)gmp_get_number_of_doubles(problem, options));
    ws.owns_memory = 1;
  }
  ws.buff_velocity = ws.previous_reaction + problem->globalSize;

  if (storageType == NM_DENSE) {
    ws.diag_dense_buffer = NV_alloc(problem->maxLocalSize * problem->maxLocalSize);
  }
  return ws;
}

/** Destroy a Gauss-Seidel workspace.
 *
 *  Only frees buffers that were allocated by gmp_gs_workspace_create.
 */
static void gmp_gs_workspace_destroy(GMP_GS_Workspace* ws) {
  if (!ws) return;
  if (ws->diag_dense_buffer) {
    free(ws->diag_dense_buffer);
    ws->diag_dense_buffer = NULL;
  }
  if (ws->owns_memory && ws->previous_reaction) {
    free(ws->previous_reaction);
    ws->previous_reaction = NULL;
  }
  ws->buff_velocity = NULL;
}

/* Scaled natural-map error of a GenericMechanicalProblem (natural_map_error.h,
 * docs/devel/NATURAL_MAP_ERROR.md): the product of the sets of its blocks, each block as the
 * error of its own problem type: equality (free set: F = rho v), LCP (orthant), relay (box
 * [lb, ub]) per component, FC3D / FC2D (second-order cone, De Saxce velocity) per contact;
 * rho per element (1/|M_ii| or 1/||M_cc||_F) and reference |M r| + |q|. One safeguard for
 * the whole problem. Replaces the max over the blocks of their former errors (FC3D / FC2D:
 * absolute per-contact natural map / (1 + ||q_local||); relay: divided twice). */
static double gmp_natural_map_error(const GenericMechanicalProblem* problem,
                                    const double* reaction, const double* velocity,
                                    SolverOptions* options) {
  const int n = (int)problem->globalSize;
  int nblocks = 0, nelements = 0;
  for (GMP_LocalProblem* local = problem->firstLocal; local; local = local->next) {
    nblocks++;
    nelements += (local->type == SICONOS_NUMERICS_PROBLEM_FC3D ||
                  local->type == SICONOS_NUMERICS_PROBLEM_FC2D)
                     ? 1
                     : (int)local->size;
  }
  /* v (n, De Saxce velocity), vref (n), rho (nelements) */
  double* buffer = (double*)malloc((2 * (size_t)n + (size_t)nelements + 1) * sizeof(double));
  unsigned int* index = (unsigned int*)malloc(((size_t)nelements + 1) * sizeof(unsigned int));
  ConvexSet* sets = (ConvexSet*)malloc(((size_t)nblocks + 1) * sizeof(ConvexSet));
  if (!buffer || !index || !sets) {
    free(buffer);
    free(index);
    free(sets);
    (void)numerics_error("gmp_compute_error", "bad alloc");
    return INFINITY;
  }
  double *v = buffer, *vref = buffer + n, *rho_work = buffer + 2 * n;
  for (int i = 0; i < n; i++) {
    v[i] = velocity[i];
    vref[i] = fabs(velocity[i] - problem->q[i]) + fabs(problem->q[i]);
  }
  int b = 0, e = 0;
  size_t offset = 0;
  for (GMP_LocalProblem* local = problem->firstLocal; local; local = local->next, b++) {
    const int size = (int)local->size;
    switch (local->type) {
      case SICONOS_NUMERICS_PROBLEM_FC3D:
      case SICONOS_NUMERICS_PROBLEM_FC2D: {
        const FrictionContactProblem* fc = (const FrictionContactProblem*)local->problem;
        double work;
        if (size == 3)
          fc3d_compute_modified_local_velocity(1, v + offset, fc->mu, v + offset, &work);
        else
          fc2d_compute_modified_local_velocity(1, v + offset, fc->mu, v + offset, &work);
        sets[b] = convex_set(CONVEX_SET_SOC, size, 1, fc->mu, NULL);
        index[e++] = (unsigned int)offset;
        break;
      }
      case SICONOS_NUMERICS_PROBLEM_RELAY: {
        const RelayProblem* relay = (const RelayProblem*)local->problem;
        sets[b] = convex_set(CONVEX_SET_BOX, 1, size, relay->lb, relay->ub);
        break;
      }
      case SICONOS_NUMERICS_PROBLEM_LCP:
        sets[b] = convex_set(CONVEX_SET_ORTHANT, 1, size, NULL, NULL);
        break;
      default: /* equality: r free, v = 0 */
        sets[b] = convex_set(CONVEX_SET_FREE, 1, size, NULL, NULL);
        break;
    }
    if (local->type != SICONOS_NUMERICS_PROBLEM_FC3D &&
        local->type != SICONOS_NUMERICS_PROBLEM_FC2D)
      for (int k = 0; k < size; k++) index[e++] = (unsigned int)(offset + (size_t)k);
    offset += (size_t)size;
  }
  index[nelements] = (unsigned int)n;

  const NaturalMapErrorScaling defaults = NATURAL_MAP_ERROR_DEFAULT_SCALING;
  NaturalMapErrorScaling scaling = natural_map_error_scaling(options, defaults);
  /* without options: per block, as the options of gmp_set_default */
  if (!options) scaling.scope = NATURAL_MAP_ERROR_SCOPE_PER_BLOCK;
  const double* rho = natural_map_error_rho_cached(options, problem->M, nelements, 0, index,
                                                   scaling.rho_mode, rho_work);
  NaturalMapErrorSum sum;
  natural_map_error_init(&sum);
  for (int pass = 0; pass < 2; pass++) {
    offset = 0;
    e = 0;
    b = 0;
    for (GMP_LocalProblem* local = problem->firstLocal; local; local = local->next, b++) {
      const double* rho_b = rho ? rho + e : NULL;
      if (pass == 0)
        natural_map_error_scale_add(&scaling, &sets[b], reaction + offset, v + offset,
                                    vref + offset, rho_b, &sum);
      else
        natural_map_error_add(&scaling, &sets[b], reaction + offset, v + offset, vref + offset,
                              rho_b, &sum);
      e += sets[b].nblocks;
      offset += local->size;
    }
  }
  double error = natural_map_error_value(&scaling, &sum);
  free(buffer);
  free(index);
  free(sets);
  return error;
}

int gmp_compute_error(const GenericMechanicalProblem* problem, const double* reaction,
                      double* velocity, double tolerance, SolverOptions* options,
                      double* error) {
  (void)options;
  GMP_LocalProblem* local = problem->firstLocal;
  NM_types storageType = problem->M->storageType;
  NumericsMatrix* numMat = problem->M;
  size_t blockRowIndex = 0;
  size_t local_size = 0;
  *error = 0.0;
  double* bufForLocalProblemDense =
      (storageType == NM_DENSE) ? NV_alloc(problem->maxLocalSize * problem->maxLocalSize)
                                : NULL;

  DEBUG_PRINT("GenericMechanical compute_error BEGIN\n");
  /* Update each local problem->q and compute V = M*R + Q of the GMP. */
  size_t global_offset = 0;
  while (local) {
    local_size = local->size;

    gmp_build_local_q(problem, (int)blockRowIndex, global_offset, local_size, reaction,
                      local->q_local);
    DEBUG_PRINT_MAT_STR("q", local->q_local, (unsigned)local_size, 1);
    DEBUG_PRINT_MAT_STR("reaction", reaction, (unsigned)problem->globalSize, 1);
    DEBUG_PRINT_MAT_STR("qnodiag", local->q_local, (unsigned)local_size, 1);
    /* Computation of the velocity of the GMP. */
    NV_memcpy(velocity + global_offset, local->q_local, local_size);
    /* Add the missing diagonal product to the velocity. */

    double* diagBlock = 0;
    if (storageType == NM_DENSE) {
      CHECK_RETURN(NM_extract_diag_block(numMat, (int)blockRowIndex, (int)global_offset,
                                         (int)local_size,
                                         &bufForLocalProblemDense) == NUMERICS_OK);
      diagBlock = bufForLocalProblemDense;
    } else {
      CHECK_RETURN(NM_extract_diag_block(numMat, (int)blockRowIndex, (int)global_offset,
                                         (int)local_size, &diagBlock) == NUMERICS_OK);
    }
    DEBUG_PRINT_MAT_STR("diagBlock", diagBlock, (unsigned)local_size, (unsigned)local_size);
    DEBUG_PRINT_MAT_STR("Rlocal", reaction + global_offset, (unsigned)local_size, 1);
    cblas_dgemv(CblasColMajor, CblasNoTrans, (blasint)local_size, (blasint)local_size, 1.0,
                diagBlock, (blasint)local_size, reaction + global_offset, 1, 1.0,
                velocity + global_offset, 1);
    DEBUG_PRINT_MAT_STR("velocity", velocity + global_offset, (unsigned)local_size, 1);
    /* Next block. */
    global_offset += local->size;
    local = local->next;
    blockRowIndex++;
  }

  if (storageType == NM_DENSE) free(bufForLocalProblemDense);
  bufForLocalProblemDense = NULL;

  /* NaN in the iterate: error 10 (as before) */
  for (size_t i = 0; i < problem->globalSize; i++)
    if (isnan(velocity[i]) || isnan(reaction[i])) {
      *error = 10;
      return 1;
    }
  *error = gmp_natural_map_error(problem, reaction, velocity, options);
  DEBUG_PRINTF("GenericMechanical compute_error: %e\n", *error);
  if (*error > tolerance)
    return 1;
  else
    return 0;
}

/** Apply a relaxation to the GS iterate.
 *
 *  Computes the unscaled residual, builds a relaxed reaction,
 *  computes the corresponding residual, and accepts the relaxed direction if
 *  it improves the residual. The reaction/velocity vectors and the relaxation
 *  coefficient are updated in place.
 *
 *  \return 0 if the (accepted) residual is below tolerance, 1 otherwise
 */
static int gmp_gauss_seidel_relaxation(GenericMechanicalProblem* problem, double* reaction,
                                       double* velocity, double tolerance, double* error,
                                       double* relaxationError, GMP_GS_Workspace* ws,
                                       double* relaxationCoefficient, SolverOptions* options) {
  int toleranceViolation =
      gmp_compute_error(problem, reaction, ws->buff_velocity, tolerance, options, error);
  for (size_t i = 0; i < problem->globalSize; i++)
    ws->previous_reaction[i] =
        reaction[i] + (*relaxationCoefficient) * (reaction[i] - ws->previous_reaction[i]);
  int relaxationToleranceViolation = gmp_compute_error(
      problem, ws->previous_reaction, velocity, tolerance, options, relaxationError);

  DEBUG_PRINTF("GMP :noscale error=%e error relaxation=%e\n", *error, *relaxationError);
  DEBUG_PRINTF("GMP :relaxation coefficient=%e\n", *relaxationCoefficient);

  if (*relaxationError < *error) {
    if ((*relaxationCoefficient) < 10.0)
      (*relaxationCoefficient) = 1.0 + (*relaxationCoefficient);
    NV_memcpy(reaction, ws->previous_reaction, problem->globalSize);
    *error = *relaxationError;
    return relaxationToleranceViolation;
  }
  *relaxationCoefficient = 1.0;
  NV_memcpy(velocity, ws->buff_velocity, problem->globalSize);
  return toleranceViolation;
}

static void gmp_gauss_seidel_internal(GenericMechanicalProblem* problem, double* reaction,
                                      double* velocity, int* info, SolverOptions* options,
                                      GMP_GS_Workspace* ws) {
  DEBUG_BEGIN("gmp_gauss_seidel_internal(...)\n");

  GMP_LocalProblem* local = 0;
  NM_types storageType = problem->M->storageType;
  NumericsMatrix* numMat = problem->M;
  int maxIterations = options->iparam[SICONOS_IPARAM_MAX_ITER];
  int iteration = 0;
  size_t blockRowIndex = 0;
  double tolerance = options->dparam[SICONOS_DPARAM_TOL];
  double* error = &(options->dparam[SICONOS_DPARAM_RESIDU]);
  double* relaxationError = &(options->dparam[SICONOS_DPARAM_GMP_RELAXATION_ERROR]);
  int toleranceViolation = 1;
  double* sol = 0;
  double* w = 0;
  int resLocalSolver = 0;
  int local_solver_error_occurred = 0;
  int withRelaxation = options->iparam[SICONOS_GENERIC_MECHANICAL_IPARAM_WITH_RELAXATION];
  double* relaxationCoefficient = &(options->dparam[SICONOS_DPARAM_GMP_RELAXATION_COEFF]);

  while (iteration < maxIterations && toleranceViolation) {
    NV_memcpy(ws->previous_reaction, reaction, problem->globalSize);
    blockRowIndex = 0;
    local = problem->firstLocal;
    size_t global_offset = 0;
    size_t local_size = 0;

    DEBUG_PRINTF("GS iteration %d, initial value:\n", iteration);
    DEBUG_EXPR(for (size_t ii = 0; ii < problem->globalSize; ii++) numerics_printf(
                   "R[%i]=%e | V[%i]=%e ", ii, reaction[ii], ii, velocity[ii]););

    while (local) {
      numerics_printf_verbose(1, "Gauss-Seidel iteration %d. Problem (row) number %d ",
                              iteration, blockRowIndex);
      local_size = local->size;
      local->error = 0;

      /* Extract the diagonal block for the local solver. */
      double* diagBlock = 0;
      if (storageType == NM_DENSE) {
        CHECK_RETURN(NM_extract_diag_block(numMat, (int)blockRowIndex, (int)global_offset,
                                           (int)local_size,
                                           &ws->diag_dense_buffer) == NUMERICS_OK);
        diagBlock = ws->diag_dense_buffer;
      } else {
        CHECK_RETURN(NM_extract_diag_block(numMat, (int)blockRowIndex, (int)global_offset,
                                           (int)local_size, &diagBlock) == NUMERICS_OK);
      }

      sol = reaction + global_offset;
      w = velocity + global_offset;

      /* Build local q and solve the local problem. */
      gmp_build_local_q(problem, (int)blockRowIndex, global_offset, local_size, reaction,
                        local->q_local);

      const GMP_ProblemOps* ops = gmp_get_ops(local->type);
      if (ops) {
        numerics_printf_verbose(1, "solve SICONOS_NUMERICS_PROBLEM_%s", ops->name);
        SolverOptions* local_opts = (ops->solver_options_index >= 0)
                                        ? options->internalSolvers[ops->solver_options_index]
                                        : NULL;
        resLocalSolver = ops->solve_local(local, diagBlock, sol, w, local_opts);
      } else {
        numerics_printf(
            "genericMechanical_GS Numerics : gmp_gauss_seidel unknown problem type "
            "%d.\n",
            local->type);
        resLocalSolver = 1;
      }

      if (resLocalSolver) {
        local->error = 1;
        local_solver_error_occurred = 1;
      }

      global_offset += local->size;
      local = local->next;
      blockRowIndex++;
    }
    /* Compute global error. */

    if (withRelaxation) {
      toleranceViolation =
          gmp_gauss_seidel_relaxation(problem, reaction, velocity, tolerance, error,
                                      relaxationError, ws, relaxationCoefficient, options);
    } else {
      toleranceViolation =
          gmp_compute_error(problem, reaction, velocity, tolerance, options, error);
    }
    numerics_printf_verbose(
        1, "--------------- GMP - GS - Iteration %i Residual = %14.7e <= %7.3e\n", iteration,
        *error, options->dparam[SICONOS_DPARAM_TOL]);

    /* Next GS iteration. */
    iteration++;
  }

  /* Detach diagonal blocks that were only views on the global matrix. */
  local = problem->firstLocal;
  while (local) {
    const GMP_ProblemOps* ops = gmp_get_ops(local->type);
    if (ops) ops->detach_diag_block(local);
    local = local->next;
  }

  if (toleranceViolation) {
    if (verbose > 0)
      numerics_printf("gmp_gauss_seidel failed with Iteration %i Residual = %14.7e <= %7.3e\n",
                      iteration, *error, options->dparam[SICONOS_DPARAM_TOL]);
  }

  if (local_solver_error_occurred) {
    blockRowIndex = 0;
    local = problem->firstLocal;
    while (local) {
      if (local->error && verbose)
        numerics_printf(
            "genericMechanical_GS Numerics : Local solver FAILED row %d of type %s\n",
            blockRowIndex, ns_problem_id_to_name((SICONOS_NUMERICS_PROBLEM_TYPE)local->type));
      local = local->next;
      blockRowIndex++;
    }
  }

  *info = toleranceViolation;
  if (local_solver_error_occurred && !*info) *info = 1;

  options->iparam[SICONOS_IPARAM_ITER_DONE] = iteration;

  DEBUG_END("gmp_gauss_seidel_internal(...)\n");
}

/** Print a summary of the local problems and their selected solvers.
 *
 *  Output is produced only when verbose > 0.
 */
static void gmp_print_local_problem_summary(GenericMechanicalProblem* problem,
                                            SolverOptions* options) {
  if (verbose <= 0) return;

  int count = 0;
  size_t total_size = 0;
  GMP_LocalProblem* local = problem->firstLocal;
  while (local) {
    count++;
    total_size += local->size;
    local = local->next;
  }

  numerics_printf("GenericMechanical NSGS: %d local problem(s), total size %zu", count,
                  total_size);

  local = problem->firstLocal;
  int block = 0;
  while (local) {
    const GMP_ProblemOps* ops = gmp_get_ops(local->type);
    const char* type_name = ns_problem_id_to_name((SICONOS_NUMERICS_PROBLEM_TYPE)local->type);
    if (ops && ops->solver_options_index >= 0) {
      SolverOptions* local_opts = options->internalSolvers[ops->solver_options_index];
      numerics_printf("  block %d: %s size %zu (%s)", block, type_name, local->size,
                      solver_options_id_to_name(local_opts->solverId));
    } else {
      numerics_printf("  block %d: %s size %zu (direct solve)", block, type_name, local->size);
    }
    local = local->next;
    block++;
  }
}

void gmp_gauss_seidel(GenericMechanicalProblem* problem, double* reaction, double* velocity,
                      int* info, SolverOptions* options) {
  DEBUG_BEGIN("gmp_gauss_seidel(...)\n");
  DEBUG_EXPR_WE({
    FILE* toto1 = fopen("GMP_CURRENT.txt", "w");
    if (toto1) {
      CHECK_RETURN(genericMechanicalProblem_printInFile(problem, toto1) == NUMERICS_OK);
      fclose(toto1);
    }
  });

  gmp_print_local_problem_summary(problem, options);

  NM_types storageType = problem->M->storageType;
  GMP_GS_Workspace ws = gmp_gs_workspace_create(problem, options, storageType);
  gmp_gauss_seidel_internal(problem, reaction, velocity, info, options, &ws);
  gmp_gs_workspace_destroy(&ws);

  DEBUG_END("gmp_gauss_seidel(...)\n");
}

/** Allocate working memory if not already present.
 *
 *  This function allocates options->dWork only if it is currently NULL.
 *  The layout expected by the GS workspace is:
 *    [0 .. globalSize-1]              previous_reaction
 *    [globalSize .. 2*globalSize-1]   buff_velocity
 */
int gmp_working_memory_alloc(GenericMechanicalProblem* problem, SolverOptions* options) {
  if (options->dWork) return 0;

  options->dWork = NV_alloc((size_t)gmp_get_number_of_doubles(problem, options));
  return 1;
}

/** Return the size (number of doubles) needed for options->dWork. */
int gmp_get_number_of_doubles(GenericMechanicalProblem* problem, SolverOptions* options) {
  (void)options;
  return (int)(2 * problem->globalSize);
}
