// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*!\file MixedProblems_options.h
 * \brief Solver options and constants for Mixed Problems
 *
 * This header defines:
 * - Solver IDs (enum MIXED_SOLVER): All available solvers for mixed problems
 * - Integer parameter indices (iparam): Configuration options
 * - Double parameter indices (dparam): Numerical parameters
 *
 * Mixed problems combine heterogeneous model types (friction 2D/3D,
 * rolling friction 2D/3D, Von Mises plasticity, Drucker-Prager plasticity)
 * in a single unified problem structure with shared M matrix and q vector.
 */

#ifndef MIXEDPROBLEMS_OPTIONS_H
#define MIXEDPROBLEMS_OPTIONS_H

#include "SolverOptions.h"
#include "natural_map_error.h"  // for the NATURAL_MAP_ERROR_* scaling options

#if defined(__cplusplus) && !defined(BUILD_AS_CPP)
extern "C" {
#endif

/* ===========================================================================
 * Solver IDs (enum MIXED_SOLVER)
 * ===========================================================================
 * Each solver is assigned a unique integer ID to avoid string-based errors.
 * IDs 21000-21099 are reserved for Mixed Problems solvers (700-799 until 2026-12-02: they
 * collided with the MCP and GFC2D solvers, so the mixed solvers could not be registered and
 * solver_options_create(SICONOS_MIXED_NSN) returned the options of MCP_NEWTON_MIN_FBLSA).
 */

/** \enum MIXED_SOLVER
 * \brief Unique identifiers for all Mixed Problem solvers
 */
enum MIXED_SOLVER {
  /* -----------------------------------------------------------------------
   * Mixed Problems solvers (IDs 21000-21099)
   * -----------------------------------------------------------------------
   * These solvers work on MixedProblems that combine heterogeneous
   * model types (friction, rolling friction, plasticity) in a single
   * unified problem structure.
   */

  /** Non-smooth Gauss-Seidel for MixedProblems */
  SICONOS_MIXED_NSGS = 21000,

  /** Global semi-smooth Newton method on the natural map (mixedProblem_NSN) */
  SICONOS_MIXED_NSN = 21001,

}; /* end of enum MIXED_SOLVER */

/* ===========================================================================
 * Integer Parameter Indices (iparam)
 * ===========================================================================
 * These enums define indices into the iparam array of SolverOptions.
 */

/** Indices for Mixed Problem solver integer parameters */
enum SICONOS_MIXED_IPARAM {
  /** Maximum number of iterations */
  SICONOS_MIXED_IPARAM_MAX_ITER = 0,

  /** Number of iterations done */
  SICONOS_MIXED_IPARAM_ITER_DONE = 1,

  /** Error evaluation method (see SICONOS_MIXED_ERROR_EVALUATION) */
  SICONOS_MIXED_IPARAM_ERROR_EVALUATION = 2,

  /** Frequency of error evaluation */
  SICONOS_MIXED_IPARAM_ERROR_EVALUATION_FREQUENCY = 3,

  /** Shuffle strategy (0=none, 1=once, 2=each iteration) */
  SICONOS_MIXED_IPARAM_SHUFFLE = 4,

  /** Current block number (for debugging) */
  SICONOS_MIXED_IPARAM_CURRENT_BLOCK = 5,

  /** Scaling of the error of mixedProblem_compute_error (natural_map_error.h): norm
      (::NATURAL_MAP_ERROR_NORM values, EUCLIDEAN by default, NO: absolute error) */
  SICONOS_MIXED_IPARAM_SCALING_NORM = NATURAL_MAP_ERROR_IPARAM_NORM,
  /** scope of the scaling (::NATURAL_MAP_ERROR_SCOPE values: per block, whole vector;
      default natural_map_error_default_scope(), per vector) */
  SICONOS_MIXED_IPARAM_SCALING_SCOPE = NATURAL_MAP_ERROR_IPARAM_SCOPE,
  /** reduction of the two norms (::NATURAL_MAP_ERROR_REDUCTION values: MIXED (default), MEAN,
      MAX) */
  SICONOS_MIXED_IPARAM_SCALING_REDUCTION = NATURAL_MAP_ERROR_IPARAM_REDUCTION,
  /** rho of the natural map (::NATURAL_MAP_ERROR_RHO values: per element (default), 1,
      global) */
  SICONOS_MIXED_IPARAM_SCALING_RHO = NATURAL_MAP_ERROR_IPARAM_RHO
};

/* ===========================================================================
 * Double Parameter Indices (dparam)
 * ===========================================================================
 */

/** Indices for Mixed Problem solver double parameters */
enum SICONOS_MIXED_DPARAM {
  /** Tolerance for convergence */
  SICONOS_MIXED_DPARAM_TOL = 0,

  /** Computed residual/error */
  SICONOS_MIXED_DPARAM_RESIDU = 1,

  /** Relaxation parameter (omega) */
  SICONOS_MIXED_DPARAM_RELAXATION = 2
};

/* ===========================================================================
 * SICONOS_MIXED_NSN (MixedProblem_nsn.c)
 * ===========================================================================
 * Same indices and values as the options of PLASTICITY_2D_NSN (Plasticity_options.h), of
 * which SICONOS_MIXED_NSN is the generalization to mixed problems (checked in
 * MixedProblem_nsn.c): the same option arrays can be given to both. See MixedProblem_nsn.h
 * and docs/devel/PLASTICITY.md.
 */

/** iparam indices of SICONOS_MIXED_NSN */
enum SICONOS_MIXED_NSN_IPARAM {
  /** rho_e of the natural map (SICONOS_MIXED_NSN_RHO_STRATEGY_ENUM) */
  SICONOS_MIXED_NSN_IPARAM_RHO_STRATEGY = 9,
  /** largest number of steps of the line searches (default 30) */
  SICONOS_MIXED_NSN_IPARAM_LINESEARCH_MAX_ITER = 12,
  /** linear system of the Newton steps (SICONOS_MIXED_NSN_NEWTON_SYSTEM_ENUM) */
  SICONOS_MIXED_NSN_IPARAM_NEWTON_SYSTEM = 20,
  /** continuation on q when the first solve fails (1, default: on; 0: off), see
      nonsmooth_newton_continuation.h */
  SICONOS_MIXED_NSN_IPARAM_CONTINUATION = 21,
  /** largest number of iterations of the first solve and of the intermediate solves
      (t < 1) of the continuation (default 50) */
  SICONOS_MIXED_NSN_IPARAM_CONTINUATION_FIRST_MAX_ITER = 22,
  /** factorization of the bordered Newton system on the velocities
      (SICONOS_MIXED_NSN_NEWTON_FACTORIZATION_ENUM) */
  SICONOS_MIXED_NSN_IPARAM_NEWTON_FACTORIZATION = 23,
  /** Levenberg-Marquardt fallback when a merit line search fails (1, default) */
  SICONOS_MIXED_NSN_IPARAM_LM_FALLBACK = 28,
  /** globalization (SICONOS_MIXED_NSN_GLOBALIZATION_ENUM) */
  SICONOS_MIXED_NSN_IPARAM_GLOBALIZATION = 29
};

/** dparam indices of SICONOS_MIXED_NSN */
enum SICONOS_MIXED_NSN_DPARAM {
  /** smallest increment of t of the continuation on q (default 1/64) */
  SICONOS_MIXED_NSN_DPARAM_CONTINUATION_MIN_INCREMENT = 23,
  /** coefficient of the Levenberg-Marquardt regularization (default 1) */
  SICONOS_MIXED_NSN_DPARAM_LM_COEF = 28,
  /** factor c of rho_e = c ||M_ee^-1||_2 of the full Newton steps (default 1: c = 10, the
      default of PLASTICITY_2D_NSN, cycles between active sets with contacts) */
  SICONOS_MIXED_NSN_DPARAM_RHO_FACTOR = 29
};

/** values of iparam[SICONOS_MIXED_NSN_IPARAM_RHO_STRATEGY] */
enum SICONOS_MIXED_NSN_RHO_STRATEGY_ENUM {
  /** rho_e = c / ||M_ee||_2 */
  SICONOS_MIXED_NSN_RHO_STRATEGY_SPECTRAL_NORM = 1,
  /** rho_e = c ||M_ee^-1||_2 (default) */
  SICONOS_MIXED_NSN_RHO_STRATEGY_INVERSE_SPECTRAL_NORM = 5
};

/** values of iparam[SICONOS_MIXED_NSN_IPARAM_NEWTON_SYSTEM] */
enum SICONOS_MIXED_NSN_NEWTON_SYSTEM_ENUM {
  /** on the velocities when MixedProblem::schur is given, on z otherwise (default) */
  SICONOS_MIXED_NSN_NEWTON_SYSTEM_AUTO = 0,
  /** sparse LU of the Jacobian on z */
  SICONOS_MIXED_NSN_NEWTON_SYSTEM_REDUCED = 1,
  /** condensed on the velocities (needs MixedProblem::schur): elements with a
      well-conditioned D_e eliminated, the others (closed frictional contacts) kept in a
      bordered system */
  SICONOS_MIXED_NSN_NEWTON_SYSTEM_VELOCITY = 2
};

/** values of iparam[SICONOS_MIXED_NSN_IPARAM_NEWTON_FACTORIZATION] */
enum SICONOS_MIXED_NSN_NEWTON_FACTORIZATION_ENUM {
  /** every frictional contact (C_e = 0) kept in the bordered system, the other elements
      eliminated: the system has a fixed pattern, assembled element by element and kept with
      its factorization in the Schur structure between the iterations
      (plasticity_nsn_velocity_matrix.h; symbolic analysis kept, with KLU the pivot sequence
      as well) (default) */
  SICONOS_MIXED_NSN_NEWTON_FACTORIZATION_REUSE = 0,
  /** only the contacts with a singular D_e (sticking or sliding) kept, system built by sparse
      products and factorized from scratch at each iteration */
  SICONOS_MIXED_NSN_NEWTON_FACTORIZATION_NEW = 1
};

/** values of iparam[SICONOS_MIXED_NSN_IPARAM_GLOBALIZATION] */
enum SICONOS_MIXED_NSN_GLOBALIZATION_ENUM {
  /** full Newton steps with a watchdog, merit phases (default) */
  SICONOS_MIXED_NSN_GLOBALIZATION_WATCHDOG = 0,
  /** line search on the merit function at every step */
  SICONOS_MIXED_NSN_GLOBALIZATION_MERIT = 1,
  /** full Newton steps only */
  SICONOS_MIXED_NSN_GLOBALIZATION_NONE = 2
};

/** watchdog of SICONOS_MIXED_NSN: largest number of steps of a full-step phase */
#define SICONOS_MIXED_NSN_WATCHDOG_ITERATIONS 50
/** steps without progress that end a full-step phase (doubled at each cycle) */
#define SICONOS_MIXED_NSN_WATCHDOG_NO_PROGRESS 10
/** progress: below this factor times the best error of the phase */
#define SICONOS_MIXED_NSN_WATCHDOG_PROGRESS 0.99
/** decrease of the error that ends a merit phase */
#define SICONOS_MIXED_NSN_WATCHDOG_DECREASE 0.1
/** largest number of returns to full steps */
#define SICONOS_MIXED_NSN_WATCHDOG_MAX_CYCLES 5

/* ===========================================================================
 * Error Evaluation Types
 * ===========================================================================
 */

enum SICONOS_MIXED_ERROR_EVALUATION {
  /** Full error computation with expensive residual calculation */
  SICONOS_MIXED_ERROR_EVALUATION_FULL = 0,

  /** Light error using incremental variation */
  SICONOS_MIXED_ERROR_EVALUATION_LIGHT = 1,

  /** Light during iterations, full at the end */
  SICONOS_MIXED_ERROR_EVALUATION_LIGHT_WITH_FULL_FINAL = 2
};

#if defined(__cplusplus) && !defined(BUILD_AS_CPP)
}
#endif

#endif /* MIXEDPROBLEMS_OPTIONS_H */
