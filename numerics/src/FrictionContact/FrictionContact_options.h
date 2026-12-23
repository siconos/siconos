// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*!\file FrictionContact_options.h
 * \brief Solver options and constants for Friction Contact problems
 *
 * This header defines:
 * - Solver IDs (enum FRICTION_SOLVER): All available solvers for friction contact problems
 * - Integer parameter indices (iparam): Configuration options stored as integers
 * - Double parameter indices (dparam): Configuration options stored as doubles
 * - Enumerated values: Valid values for various configuration options
 *
 * The friction contact solvers are organized into several categories:
 * - 2D Frictional Contact solvers
 * - 3D Frictional Contact solvers (local formulation)
 * - One-contact solvers (used as local solvers within NSGS)
 * - Global formulation solvers
 * - Rolling friction solvers
 *
 * NSGS-specific options have been moved to NonSmoothSolvers/NonSmoothGaussSeidel_options.h
 * but backward compatibility macros are provided.
 */

#ifndef FRICTION_CST_H
#define FRICTION_CST_H

#include "natural_map_error.h"  // for the NATURAL_MAP_ERROR_* scaling options

/* ===========================================================================
 * Solver IDs (enum FRICTION_SOLVER)
 * ===========================================================================
 * Each solver is assigned a unique integer ID to avoid string-based errors.
 * The IDs are organized by solver category.
 */
/** \enum FRICTION_SOLVER
 * \brief Unique identifiers for all friction contact solvers
 *
 * Solvers are grouped by problem formulation (2D, 3D, global, rolling)
 * and solver family (NSGS, Proximal, Newton, etc.)
 */

enum FRICTION_SOLVER {
  /* -----------------------------------------------------------------------
   * 2D Frictional Contact solvers (IDs 400-499)
   * ----------------------------------------------------------------------- */
  /** Non-smooth Gauss-Seidel for 2D friction contact */
  SICONOS_FRICTION_2D_NSGS = 400,
  SICONOS_FRICTION_2D_CPG = 402,
  SICONOS_FRICTION_2D_LEMKE = 404,
  /** Enumerative solver for 2D friction contact */
  SICONOS_FRICTION_2D_ENUM = 405,
  // #if defined SICONOS_OMP && defined SICONOS_PETSC
  SICONOS_FRICTION_2D_NSGS_GRAPH = 406,
  SICONOS_FRICTION_2D_NSGS_GRAPH_OPTI = 407,
  SICONOS_FRICTION_2D_NSGS_GRAPH_PERMUT = 408,
  SICONOS_FRICTION_2D_NSGS_PERMUT = 411,
  SICONOS_FRICTION_2D_NSGS_GRAPH_PERMUT_NOCOPY = 412,
  SICONOS_FRICTION_2D_NSGS_GRAPH_PERMUT_FIRSTTOUCH = 413,
  // #endif
  // #if defined SICONOS_CUDA && defined SICONOS_PETSC
  SICONOS_FRICTION_2D_NSGS_GRAPH_PERMUT_CUDA = 409,
  SICONOS_FRICTION_2D_NSGS_GRAPH_PERMUT_CUDA_BLOCKLEGACY = 410,
  // #endif

  /* -----------------------------------------------------------------------
   * 3D Frictional Contact solvers - Local formulation (IDs 500-549)
   * -----------------------------------------------------------------------
   * These solvers work on the local (contact-level) formulation of the
   * 3D friction contact problem. They typically use a block decomposition
   * where each contact is solved individually (e.g., NSGS).
   */
  SICONOS_FRICTION_3D_NSGS = 500,
  /** Non-smooth Gauss Seidel-velocity, local formulation */
  SICONOS_FRICTION_3D_NSGSV = 501,
  /** proximal, local formulation */
  SICONOS_FRICTION_3D_PROX = 502,
  /** Tresca, fixed point, local formulation */
  SICONOS_FRICTION_3D_TFP = 503,
  /** Non-smooth Newton Alart-Curnier, local formulation */
  SICONOS_FRICTION_3D_NSN_AC = 504,
  /** De Saxce fixed point, local formulation */
  SICONOS_FRICTION_3D_DSFP = 505,
  /** VI formulation, fixed point projection, local formulation */
  SICONOS_FRICTION_3D_VI_FPP = 506,
  /** VI formulation, Extra-gradient, local formulation */
  SICONOS_FRICTION_3D_VI_EG = 507,
  /** Hyperplane projection, local formulation */
  SICONOS_FRICTION_3D_HP = 508,
  /** Fischer Burmeister fixed point, local formulation */
  SICONOS_FRICTION_3D_NCPGlockerFBFixedPoint = 510,
  /** Fixed point projection, local formulation */
  SICONOS_FRICTION_3D_FPP = 511,
  /** Extra-gradient, local formulation */
  SICONOS_FRICTION_3D_EG = 512,
  /** Non-smooth Newton Fischer Burmeister, local formulation */
  SICONOS_FRICTION_3D_NSN_FB = 513,
  /** GAMS/Path (Ferris), local formulation */
  SICONOS_FRICTION_3D_GAMS_PATH = 514,
  /** VI formulation, GAMS/Path (Ferris), local formulation */
  SICONOS_FRICTION_3D_GAMS_PATHVI = 515,
  /** Alart-Curnier fixed point, local formulation */
  SICONOS_FRICTION_3D_ACLMFP = 516,
  /** Second-order Cone LCP, local formulation */
  SICONOS_FRICTION_3D_SOCLCP = 517,
  /** GAMS/PATH (Ferris) LCP, local formulation */
  SICONOS_FRICTION_3D_GAMS_LCP_PATH = 518,
  /** VI formulation, GAMS/PATH (Ferris) LCP, local formulation */
  SICONOS_FRICTION_3D_GAMS_LCP_PATHVI = 519,
  /** Non-smooth Newton, natural map, local formulation */
  SICONOS_FRICTION_3D_NSN_NM = 520,
  /** Non-smooth Newton, Alart-Curnier, new implementation */
  SICONOS_FRICTION_3D_NSN_AC_NEW = 521,
  /** Panagiotopoulos fixed point, local formulation */
  SICONOS_FRICTION_3D_PFP = 522,
  /** ADMM local formulation */
  SICONOS_FRICTION_3D_ADMM = 523,
  /** Accelerated projected gradient descent (APGD), fc3d_apgd() */
  SICONOS_FRICTION_3D_APGD = 526,
/** Parallel NSGS using graph coloring */
#if defined SICONOS_OMP && defined SICONOS_PETSC
  SICONOS_FRICTION_3D_NSGS_GRAPH = 530,
#endif

  /* 3D Frictional Contact solvers for one contact (used mainly inside NSGS solvers) */

  /** Non-smooth Newton Alart-Curnier, 'direct', one contact solver */
  /** IPM local formulation */
  SICONOS_FRICTION_3D_IPM = 524,
  /** IPM-SNM local formulation */
  SICONOS_FRICTION_3D_IPM_SNM = 525,

  /* -----------------------------------------------------------------------
   * One-contact solvers (IDs 550-599)
   * -----------------------------------------------------------------------
   * These solvers are designed to solve a single contact problem.
   * They are primarily used as local solvers within NSGS-type methods.
   */

  /** Non-smooth Newton, Alart-Curnier 'direct', one contact solver */
  SICONOS_FRICTION_3D_ONECONTACT_NSN = 550,
  /** Non-smooth Newton Alart-Curnier, 'damped', one contact solver */
  SICONOS_FRICTION_3D_ONECONTACT_NSN_GP = 551,
  SICONOS_FRICTION_3D_ONECONTACT_NSN_GP_HYBRID = 565,
  /** Projection on cone, one contact solver */
  SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnCone = 552,
  /** Projection on cone, one contact solver */
  SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnConeWithLocalIteration = 553,
  SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnConeWithRegularization = 554,
  SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnConeWithDiagonalization = 555,
  SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnCone_velocity = 558,
  SICONOS_FRICTION_3D_ONECONTACT_QUARTIC = 562,
  SICONOS_FRICTION_3D_ONECONTACT_QUARTIC_NU = 563,
  SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnCylinder = 557,
  SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnCylinderWithLocalIteration = 564,

  /** Fischer Burmeister/Path, Glocker formulation, one contact solver */
  SICONOS_FRICTION_3D_NCPGlockerFBPATH = 556,
  /** Newton/Fischer Burmeister, Glocker formulation, one contact solver */
  SICONOS_FRICTION_3D_NCPGlockerFBNewton = 561,

  SICONOS_FRICTION_3D_VI_FPP_Cylinder = 566,
  SICONOS_FRICTION_3D_CONVEXQP_PG_CYLINDER = 567,

  /* -----------------------------------------------------------------------
   * Global formulation solvers (IDs 600-699)
   * -----------------------------------------------------------------------
   * These solvers work on the global (aggregated) formulation of the
   * friction contact problem, treating all contacts simultaneously.
   * The "_WR" suffix indicates wrappers for reduced-space formulations.
   */

  /** Non-smooth Gauss-Seidel, global formulation with wrapper */
  SICONOS_GLOBAL_FRICTION_3D_NSGS_WR = 600,
  /* 601: SICONOS_GLOBAL_FRICTION_3D_NSGSV_WR, removed (its fc3d solver NSGSV rejected the
     default local solver ONECONE_NSN); not to be reused */
  SICONOS_GLOBAL_FRICTION_3D_PROX_WR = 602,
  SICONOS_GLOBAL_FRICTION_3D_DSFP_WR = 603,
  SICONOS_GLOBAL_FRICTION_3D_TFP_WR = 604,
  SICONOS_GLOBAL_FRICTION_3D_NSGS = 605,
  SICONOS_GLOBAL_FRICTION_3D_NSN_AC_WR = 606,
  SICONOS_GLOBAL_FRICTION_3D_NSN_AC = 607,
  SICONOS_GLOBAL_FRICTION_3D_GAMS_PATH = 608,
  SICONOS_GLOBAL_FRICTION_3D_GAMS_PATHVI = 609,
  /** VI formulation, Fixed Point Projection, local formulation */
  SICONOS_GLOBAL_FRICTION_3D_VI_FPP = 610,
  /** VI formulation, Extra-gradient, local formulation */
  SICONOS_GLOBAL_FRICTION_3D_VI_EG = 611,
  SICONOS_GLOBAL_FRICTION_3D_ACLMFP = 612,
  SICONOS_GLOBAL_FRICTION_3D_ADMM = 613,
  SICONOS_GLOBAL_FRICTION_3D_ADMM_WR = 614,
  /** Interior point method, s = ||u_T|| of the De Saxce term updated by a fixed point
      (SICONOS_FRICTION_3D_IPM_IPARAM_UPDATE_S; UPDATE_S = 0: the associated convex problem) */
  SICONOS_GLOBAL_FRICTION_3D_IPM_FP = 615,
  /** deprecated name of SICONOS_GLOBAL_FRICTION_3D_IPM_FP */
  SICONOS_GLOBAL_FRICTION_3D_IPM = SICONOS_GLOBAL_FRICTION_3D_IPM_FP,
  SICONOS_GLOBAL_FRICTION_3D_IPM_WR = 616,
  SICONOS_GLOBAL_FRICTION_3D_IPM_SNM = 617,
  SICONOS_GLOBAL_FRICTION_3D_IPM_SNM_WR = 618,
  /** Interior point method, continuation of the central path by the asymptotic numerical
      method (power series in an arc-length parameter,
     docs/devel/GLOBAL_FRICTION_CONTACT.md#ipm-anm) */
  SICONOS_GLOBAL_FRICTION_3D_IPM_ANM = 619,
  /** GFC3D_IPM_SNM, then the proximal point method (FC3D_PROX, internalSolvers[0], at the
      tolerance of the IPM) on the reduced problem from the IPM end point; the NSN polishing of
      GFC3D_IPM_SNM is off (gfc3d_driver) */
  SICONOS_GLOBAL_FRICTION_3D_IPM_SNM_PROX = 620,
  /** APGD (SICONOS_FRICTION_3D_APGD) on the reduced problem W = H^T M^{-1} H */
  SICONOS_GLOBAL_FRICTION_3D_APGD_WR = 621,
  /** APGD without W: products W x = H^T (M^{-1} H x) (velocity update, as
      SICONOS_GLOBAL_FRICTION_3D_NSGS) */
  SICONOS_GLOBAL_FRICTION_3D_APGD = 622,

  /* -----------------------------------------------------------------------
   * Global 2D Frictional Contact solvers (IDs 700-799)
   * -----------------------------------------------------------------------
   * These solvers work on the global (aggregated) formulation of the
   * 2D friction contact problem.
   */

  /** Non-smooth Newton Alart-Curnier, global 2D formulation */
  SICONOS_GLOBAL_FRICTION_2D_NSN_AC = 720,
  /** VI formulation, Fixed Point Projection, global 2D formulation */
  SICONOS_GLOBAL_FRICTION_2D_VI_FPP = 721,
  /** VI formulation, Extra Gradient, global 2D formulation */
  SICONOS_GLOBAL_FRICTION_2D_VI_EG = 722,
  /** Non-smooth Gauss-Seidel, global 2D formulation with wrapper */
  SICONOS_GLOBAL_FRICTION_2D_NSGS_WR = 723,

}; /* end of enum FRICTION_SOLVER */

/* ===========================================================================
 * Integer Parameter Indices (iparam)
 * ===========================================================================
 * These enums define indices into the iparam array of SolverOptions.
 * Use these to configure integer-valued solver options.
 *
 * Example:
 *   options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] =
 *       SICONOS_NSGS_ERROR_EVALUATION_LIGHT;
 */

/** Indices for general friction contact 3D solver parameters */
enum SICONOS_FRICTION_3D_IPARAM {

  /** Error strategy for the internal/local solver (see SICONOS_NSGS_INTERNAL_ERROR_STRATEGY)
   */
  SICONOS_FRICTION_3D_IPARAM_INTERNAL_ERROR_STRATEGY = 2,
  /** Rescaling strategy for the problem (see SICONOS_FRICTION_3D_RESCALING_ENUM) */
  SICONOS_FRICTION_3D_IPARAM_RESCALING = 3,
  /** Rescaling strategy for friction cones (see SICONOS_FRICTION_3D_RESCALING_CONE_ENUM) */
  SICONOS_FRICTION_3D_IPARAM_RESCALING_CONE = 4,
  /** Current contact/block number (used by one-contact solvers) */
  SICONOS_FRICTION_3D_CURRENT_CONTACT_NUMBER = 5,
  /** Number of contacts in the problem */
  SICONOS_FRICTION_3D_NUMBER_OF_CONTACTS = 17,
  /** Norm used when computing the FC3D/GFC3D complementarity error
   *  (see SICONOS_FRICTION_3D_SCALING) */
  SICONOS_FRICTION_3D_SCALING_NORM = NATURAL_MAP_ERROR_IPARAM_NORM,
  /** Scope over which the error scaling is computed:
   *  per cone or over the whole vector (see SICONOS_FRICTION_3D_SCALING_SCOPE) */
  SICONOS_FRICTION_3D_SCALING_SCOPE = NATURAL_MAP_ERROR_IPARAM_SCOPE,
  /** Reduction used to combine the two vector norms in the scaling:
   *  max, geometric mean, or sum (see SICONOS_FRICTION_3D_SCALING_REDUCTION) */
  SICONOS_FRICTION_3D_SCALING_REDUCTION = NATURAL_MAP_ERROR_IPARAM_REDUCTION,
  /** Sparse storage strategy for friction-contact 3D solvers
   *  (see SICONOS_FRICTION_3D_STORAGE) */
  SICONOS_FRICTION_3D_IPARAM_SPARSE_STORAGE = 27,
};

/** Indices of the parameters of the velocity-update NSGS of the global problem
 *  (SICONOS_GLOBAL_FRICTION_3D_NSGS, gfc3d_nsgs()); the other parameters are those of
 *  fc3d_nsgs(). */
enum SICONOS_GLOBAL_FRICTION_3D_NSGS_IPARAM {
  /** the global velocity v = M^{-1}(q + H r) is recomputed from r every k sweeps
   *  (k = iparam[...], 0: never, only updated contact by contact); default 10 */
  SICONOS_GLOBAL_FRICTION_3D_NSGS_IPARAM_RECOMPUTE_V = 20,
};

/** Indices of the acceleration of the sweeps of fc3d_nsgs() (FC3D_NSGS and the solvers that
 *  run it: GFC3D_NSGS, GFC3D_NSGS_WR), docs/devel/FRICTION_CONTACT.md#nsgs-acc */
enum SICONOS_FRICTION_3D_NSGS_ACCELERATION_IPARAM {
  /** acceleration of the sweeps (see SICONOS_FRICTION_3D_NSGS_ACCELERATION), default AUTO
      (since 2026-12-20; none before) */
  SICONOS_FRICTION_3D_NSGS_IPARAM_ACCELERATION = 21,
  /** memory m of the Anderson acceleration (default 5) */
  SICONOS_FRICTION_3D_NSGS_IPARAM_ANDERSON_MEMORY = 22,
  /** output: restarts (Nesterov) or rejected candidates (Anderson) */
  SICONOS_FRICTION_3D_NSGS_IPARAM_ACCELERATION_COUNT = 23,
  /** window W of the safeguard of the Nesterov acceleration (default 200, 0: none): W plain
      sweeps when, over the last W sweeps, more than W/3 restarts happened and the best error
      did not go below 0.99 x its reference, then back to the extrapolation */
  SICONOS_FRICTION_3D_NSGS_IPARAM_ACCELERATION_WINDOW = 28,
  /** output: number of switches to plain sweeps (Nesterov safeguard) */
  SICONOS_FRICTION_3D_NSGS_IPARAM_ACCELERATION_FALLBACK = 29
};

/** Acceleration of the NSGS sweeps. With an acceleration the full error is evaluated after
 *  each sweep (one product with M) and is the convergence test; the best iterate is
 *  returned. */
enum SICONOS_FRICTION_3D_NSGS_ACCELERATION {
  /** plain sweeps */
  SICONOS_FRICTION_3D_NSGS_ACCELERATION_NONE = 0,
  /** Nesterov extrapolation between sweeps (beta of APGD/FISTA), restart when the full error
      grows */
  SICONOS_FRICTION_3D_NSGS_ACCELERATION_NESTEROV = 1,
  /** Anderson acceleration of the fixed point of the sweep (memory m), candidate projected on
      the cones, safeguarded by the full error */
  SICONOS_FRICTION_3D_NSGS_ACCELERATION_ANDERSON = 2,
  /** default: NESTEROV on rigid bodies, NONE otherwise. FC3D_NSGS: NESTEROV (the local
      problems of Siconos come from rigid bodies; finite elements use the global
      formulation); GFC3D_NSGS, GFC3D_NSGS_WR: NESTEROV when M is the mass matrix of rigid
      bodies (block diagonal with blocks of at most 12 dofs, gfc3d_rigid_bodies_mass()), NONE
      otherwise (finite elements: on LMA_block at 1e-8 Nesterov solved 2 problems of 25
      against 5, docs/devel/FRICTION_CONTACT.md#nsgs-default) */
  SICONOS_FRICTION_3D_NSGS_ACCELERATION_AUTO = 3
};

/** Sparse storage strategy values for friction-contact 3D solvers. */
enum SICONOS_FRICTION_3D_STORAGE {
  /** Keep the original storage type of the problem matrices. */
  SICONOS_FRICTION_3D_KEEP_STORAGE = 0,
  /** Force a copy of block-sparse matrices into sparse (triplet) storage. */
  SICONOS_FRICTION_3D_FORCED_SPARSE_STORAGE = 1
};

/** Backward-compatibility aliases for the unified sparse-storage option. */
#define SICONOS_FRICTION_3D_IPM_IPARAM_SPARSE_STORAGE SICONOS_FRICTION_3D_IPARAM_SPARSE_STORAGE
#define SICONOS_FRICTION_3D_ADMM_IPARAM_SPARSE_STORAGE \
  SICONOS_FRICTION_3D_IPARAM_SPARSE_STORAGE
#define SICONOS_FRICTION_3D_IPM_KEEP_STORAGE SICONOS_FRICTION_3D_KEEP_STORAGE
#define SICONOS_FRICTION_3D_IPM_FORCED_SPARSE_STORAGE SICONOS_FRICTION_3D_FORCED_SPARSE_STORAGE
#define SICONOS_FRICTION_3D_ADMM_KEEP_STORAGE SICONOS_FRICTION_3D_KEEP_STORAGE
#define SICONOS_FRICTION_3D_ADMM_FORCED_SPARSE_STORAGE \
  SICONOS_FRICTION_3D_FORCED_SPARSE_STORAGE

/** Backward-compatibility alias for the old error-scaling option name. */
#define SICONOS_FRICTION_3D_ERROR_SCALING SICONOS_FRICTION_3D_SCALING_NORM

/** Norm selection for the FC3D/GFC3D complementarity-error scaling.
 *  The actual scaling is obtained by combining the norm with a scope
 *  (SICONOS_FRICTION_3D_SCALING_SCOPE) and a reduction
 *  (SICONOS_FRICTION_3D_SCALING_REDUCTION). */
enum SICONOS_FRICTION_3D_SCALING {
  /** Default norm value.
   *  Zero-initialized options use Euclidean scaling. */
  SICONOS_FRICTION_3D_SCALING_EUCLIDEAN = NATURAL_MAP_ERROR_NORM_EUCLIDEAN,
  /** No scaling of the complementarity residual. */
  SICONOS_FRICTION_3D_SCALING_NO = NATURAL_MAP_ERROR_NORM_NO,
  /** Second-order cone (spectral) norm */
  SICONOS_FRICTION_3D_SCALING_CONE = NATURAL_MAP_ERROR_NORM_CONE,
  /** Friction-cone norm weighted by mu */
  SICONOS_FRICTION_3D_SCALING_CONE_MU = NATURAL_MAP_ERROR_NORM_CONE_MU,
  /** Weighted cone norm (parameter SICONOS_FRICTION_3D_SCALING_ALPHA) */
  SICONOS_FRICTION_3D_SCALING_CONE_WEIGHTED = NATURAL_MAP_ERROR_NORM_CONE_WEIGHTED,
};

/** Scope of the complementarity-error scaling (default natural_map_error_default_scope():
    per vector, per cone in the tests of Siconos). */
enum SICONOS_FRICTION_3D_SCALING_SCOPE {
  /** Per-contact (per-cone) scaling. */
  SICONOS_FRICTION_3D_SCALING_SCOPE_PER_CONE = NATURAL_MAP_ERROR_SCOPE_PER_BLOCK,
  /** Scaling computed over the whole stacked vector. */
  SICONOS_FRICTION_3D_SCALING_SCOPE_PER_VECTOR = NATURAL_MAP_ERROR_SCOPE_PER_VECTOR,
};

/** Reduction used to combine the two single-vector norms in the scaling. */
enum SICONOS_FRICTION_3D_SCALING_REDUCTION {
  /** Safeguarded maximum (min of the two safeguarded norms). */
  SICONOS_FRICTION_3D_SCALING_REDUCTION_MAX = NATURAL_MAP_ERROR_REDUCTION_MAX,
  /** Safeguarded geometric mean. */
  SICONOS_FRICTION_3D_SCALING_REDUCTION_MEAN = NATURAL_MAP_ERROR_REDUCTION_MEAN,
  /** Safeguarded sum of the two norms. */
  SICONOS_FRICTION_3D_SCALING_REDUCTION_MIXED = NATURAL_MAP_ERROR_REDUCTION_MIXED,
};

/* -------------------------------------------------------------------------- */
/* 2D complementarity-error scaling options                                   */
/* -------------------------------------------------------------------------- */

/** Indices for FC2D/GFC2D integer parameters. */
enum SICONOS_FRICTION_2D_IPARAM {
  /** Norm used when computing the FC2D/GFC2D complementarity error
   *  (see SICONOS_FRICTION_2D_SCALING) */
  SICONOS_FRICTION_2D_SCALING_NORM = NATURAL_MAP_ERROR_IPARAM_NORM,
  /** Scope over which the error scaling is computed:
   *  per cone or over the whole vector (see SICONOS_FRICTION_2D_SCALING_SCOPE) */
  SICONOS_FRICTION_2D_SCALING_SCOPE = NATURAL_MAP_ERROR_IPARAM_SCOPE,
  /** Reduction used to combine the two vector norms in the scaling:
   *  max, geometric mean, or sum (see SICONOS_FRICTION_2D_SCALING_REDUCTION) */
  SICONOS_FRICTION_2D_SCALING_REDUCTION = NATURAL_MAP_ERROR_IPARAM_REDUCTION,
};

/** Norm selection for the FC2D/GFC2D complementarity-error scaling. */
enum SICONOS_FRICTION_2D_SCALING {
  /** Default norm value.
   *  Zero-initialized options use Euclidean scaling. */
  SICONOS_FRICTION_2D_SCALING_EUCLIDEAN = NATURAL_MAP_ERROR_NORM_EUCLIDEAN,
  /** No scaling of the complementarity residual (legacy relative scaling
   *  is applied in FC2D/GFC2D error computation). */
  SICONOS_FRICTION_2D_SCALING_NO = NATURAL_MAP_ERROR_NORM_NO,
  /** Second-order cone (spectral) norm */
  SICONOS_FRICTION_2D_SCALING_CONE = NATURAL_MAP_ERROR_NORM_CONE,
  /** Friction-cone norm weighted by mu */
  SICONOS_FRICTION_2D_SCALING_CONE_MU = NATURAL_MAP_ERROR_NORM_CONE_MU,
  /** Weighted cone norm (parameter SICONOS_FRICTION_2D_SCALING_ALPHA) */
  SICONOS_FRICTION_2D_SCALING_CONE_WEIGHTED = NATURAL_MAP_ERROR_NORM_CONE_WEIGHTED,
};

/** Scope of the FC2D/GFC2D complementarity-error scaling (default
    natural_map_error_default_scope(): per vector, per cone in the tests of Siconos). */
enum SICONOS_FRICTION_2D_SCALING_SCOPE {
  /** Per-contact (per-cone) scaling. */
  SICONOS_FRICTION_2D_SCALING_SCOPE_PER_CONE = NATURAL_MAP_ERROR_SCOPE_PER_BLOCK,
  /** Scaling computed over the whole stacked vector. */
  SICONOS_FRICTION_2D_SCALING_SCOPE_PER_VECTOR = NATURAL_MAP_ERROR_SCOPE_PER_VECTOR,
};

/** Reduction used to combine the two single-vector norms in the FC2D/GFC2D scaling. */
enum SICONOS_FRICTION_2D_SCALING_REDUCTION {
  /** Safeguarded maximum (min of the two safeguarded norms). */
  SICONOS_FRICTION_2D_SCALING_REDUCTION_MAX = NATURAL_MAP_ERROR_REDUCTION_MAX,
  /** Safeguarded geometric mean. */
  SICONOS_FRICTION_2D_SCALING_REDUCTION_MEAN = NATURAL_MAP_ERROR_REDUCTION_MEAN,
  /** Safeguarded sum of the two norms. */
  SICONOS_FRICTION_2D_SCALING_REDUCTION_MIXED = NATURAL_MAP_ERROR_REDUCTION_MIXED,
};

/** Matrix rescaling strategies for friction contact problems */
enum SICONOS_FRICTION_3D_RESCALING {
  /** No rescaling applied */
  SICONOS_FRICTION_3D_RESCALING_NO = 0,
  /** Scalar rescaling (simple scaling factor) */
  SICONOS_FRICTION_3D_RESCALING_SCALAR = 1,
  /** Matrix balancing on M */
  SICONOS_FRICTION_3D_RESCALING_BALANCING_M = 2,
  /** Matrix balancing on M and H */
  SICONOS_FRICTION_3D_RESCALING_BALANCING_MH = 3,
  /** Matrix balancing on M, H, and H^T */
  SICONOS_FRICTION_3D_RESCALING_BALANCING_MHHT = 4
};

/** Friction cone rescaling options */
enum SICONOS_FRICTION_3D_RESCALING_CONE {
  /** No cone rescaling */
  SICONOS_FRICTION_3D_RESCALING_CONE_NO = 0,
  /** Apply cone rescaling */
  SICONOS_FRICTION_3D_RESCALING_CONE_YES = 1
};

/* ===========================================================================
 * Double Parameter Indices (dparam)
 * ===========================================================================
 * These enums define indices into the dparam array of SolverOptions.
 * Use these to configure floating-point solver options like tolerances
 * and numerical parameters.
 */

/* ===========================================================================
 * NSGS Options
 * ===========================================================================
 * NSGS-specific options are now defined in NonSmoothGaussSeidel_options.h.
 * The include below provides backward compatibility macros so existing code
 * using the old FRICTION_3D_NSGS_* names continues to work.
 */
#include "NonSmoothGaussSeidel_options.h"

/* ===========================================================================
 * Non-Smooth Newton (NSN) Solver Options
 * ===========================================================================
 * Parameters for Alart-Curnier, Fischer-Burmeister, and Natural Map
 * Newton-type solvers. These are nonsmooth Newton methods for solving
 * the friction contact problem via complementarity formulations.
 */

/** Indices for NSN solver integer parameters */
enum SICONOS_FRICTION_3D_NSN_IPARAM {
  /** Strategy for computing the rho parameter (see SICONOS_FRICTION_3D_NSN_RHO_STRATEGY_ENUM).
   * Global solvers SICONOS_GLOBAL_FRICTION_3D_NSN_AC and SICONOS_GLOBAL_FRICTION_2D_NSN_AC:
   * default SPLIT_SPECTRAL_NORM, i.e. rho_i = GLOBAL_FRICTION_NSN_RHO_DIAGONAL_FACTOR /
   * (H_i^T diag(M)^{-1} H_i) per component (diagonal approximation of W); CONSTANT uses
   * dparam[SICONOS_FRICTION_3D_NSN_RHO] (see
   * docs/devel/GLOBAL_FRICTION_CONTACT.md#nsn-fem-profile).
   */
  SICONOS_FRICTION_3D_NSN_RHO_STRATEGY = 9,
  /** Complementarity formulation (see SICONOS_FRICTION_3D_NSN_FORMULATION_ENUM) */
  SICONOS_FRICTION_3D_NSN_FORMULATION = 10,
  /** Line-search strategy (see SICONOS_FRICTION_3D_NSN_LINESEARCH_ENUM) */
  SICONOS_FRICTION_3D_NSN_LINESEARCH = 11,
  /** Maximum iterations for line-search */
  SICONOS_FRICTION_3D_NSN_LINESEARCH_MAX_ITER = 12,
  /** Linear solver for Newton systems (see SICONOS_FC3D_NSN_LINEAR_SOLVER) */
  SICONOS_FRICTION_3D_NSN_LINEAR_SOLVER = 13,
  /** Hybrid solver strategy (see SICONOS_FRICTION_3D_NSN_HYBRID_ENUM) */
  SICONOS_FRICTION_3D_NSN_HYBRID_STRATEGY = 14,
  /** Maximum outer loops for hybrid solver */
  SICONOS_FRICTION_3D_NSN_HYBRID_MAX_LOOP = 15,
  /** Maximum iterations for projection solver in hybrid mode */
  SICONOS_FRICTION_3D_NSN_HYBRID_MAX_ITER = 16,
  /** Flag: internal work array allocated (1=yes, 0=no) */
  SICONOS_FRICTION_3D_NSN_MEMORY_ALLOCATED = 17,
  /** MPI communicator for distributed solving */
  SICONOS_FRICTION_3D_NSN_MPI_COM = 18,
  /** Factorization of the Newton matrix of SICONOS_GLOBAL_FRICTION_3D_NSN_AC (see
     SICONOS_FRICTION_3D_NSN_NEWTON_FACTORIZATION; default KLU_REFACTORIZE) */
  SICONOS_FRICTION_3D_NSN_NEWTON_FACTORIZATION = 19,
  /** Warm-start strategy for SICONOS_GLOBAL_FRICTION_3D_NSN_AC (see
     SICONOS_FRICTION_3D_NSN_WARM_START) */
  SICONOS_FRICTION_3D_NSN_WARM_START_STRATEGY = 20,
  /** Maximum number of warm-start iterations for SICONOS_GLOBAL_FRICTION_3D_NSN_AC */
  SICONOS_FRICTION_3D_NSN_WARM_START_MAX_ITER = 21,
  /** Jacobian regularization strategy for SICONOS_GLOBAL_FRICTION_3D_NSN_AC
   *  (see SICONOS_FRICTION_3D_NSN_REGULARIZATION; default PROXIMAL)
   */
  SICONOS_FRICTION_3D_NSN_REGULARIZATION = 22,
  /** Levenberg--Marquardt fallback of SICONOS_GLOBAL_FRICTION_3D_NSN_AC (default 1) and
   * SICONOS_FRICTION_3D_NSN_AC/FB/NM (default 0): 0 off, 1 on. When the Newton iteration
   * stalls (the residual decreases by less than 1% from one iteration to the next), the
   * direction of the iteration is computed from
   *  \f$ (J^\top J + \lambda D) d = -J^\top \Psi \f$ with
   *  \f$ \lambda \f$ = SICONOS_FRICTION_3D_NSN_LM_COEF \f$ \times \|\Psi\| \f$
   *  instead of \f$ J d = -\Psi \f$ (see
   * docs/devel/GLOBAL_FRICTION_CONTACT.md#nsn-lm-fallback). Global solvers: D = diag(J^T J)
   * (Marquardt's scaling) and one LM iteration at a time (the next one tries Newton again);
   * reduced solvers: D = I, LM as long as stalled.
   */
  SICONOS_FRICTION_3D_NSN_LM_FALLBACK = 23,
  /** GFC3D_NSN_AC: proximal point rescue after a Newton stall (0: no; 1: yes, default).
   *  When the iteration stalls (and, with SICONOS_FRICTION_3D_NSN_LM_FALLBACK, a
   *  Levenberg--Marquardt step did not help), the rest of the run solves
   *  \f$ \Phi_{AC}(u, r) + \tau D (r - \bar r) = 0 \f$ with the centre \f$ \bar r \f$ held
   *  over several iterations (corrected right-hand side), instead of the proximal term
   *  recentred at each iteration: \f$ (J + \tau D) d = -(\Psi + \tau D (r - \bar r)) \f$,
   *  new centre when this residual is below 0.1 \f$ \|\Psi(\bar r)\| \f$ or after 10
   *  iterations, \f$ \tau = \min(1, c\,\varepsilon) \f$ at each centre (c =
   *  SICONOS_FRICTION_3D_NSN_TAU, D as for SICONOS_FRICTION_3D_NSN_REGULARIZATION_PROXIMAL),
   *  backtracking line search on that residual; back to the Newton / LM iteration when
   *  this line search fails, at most 2 activations per run
   *  (docs/devel/GLOBAL_FRICTION_CONTACT.md#nsn-ppa-rescue) */
  SICONOS_FRICTION_3D_NSN_PROXIMAL_POINT_RESCUE = 29

};

/** Indices for global 2D NSN solver integer parameters */
enum SICONOS_FRICTION_2D_NSN_IPARAM {
  /** Factorization of the Newton matrix (values of
   * SICONOS_FRICTION_3D_NSN_NEWTON_FACTORIZATION, default KLU_REFACTORIZE), same index as
   * SICONOS_FRICTION_3D_NSN_NEWTON_FACTORIZATION */
  SICONOS_FRICTION_2D_NSN_NEWTON_FACTORIZATION = 19,
  /** Warm-start strategy: run a few SICONOS_GLOBAL_FRICTION_2D_VI_FPP iterations before NSN
   *  (see SICONOS_FRICTION_2D_NSN_WARM_START)
   */
  SICONOS_FRICTION_2D_NSN_WARM_START_STRATEGY = 20,
  /** Maximum number of warm-start iterations */
  SICONOS_FRICTION_2D_NSN_WARM_START_MAX_ITER = 21,
  /** Jacobian regularization strategy (see SICONOS_FRICTION_2D_NSN_REGULARIZATION; default
   * ZERO_DIAGONAL) */
  SICONOS_FRICTION_2D_NSN_REGULARIZATION = 22,
  /** Complementarity formulation for the 2D NSN solver
   *  (see SICONOS_FRICTION_2D_NSN_FORMULATION_ENUM)
   */
  SICONOS_FRICTION_2D_NSN_FORMULATION = 23,
  /** Levenberg--Marquardt fallback of SICONOS_GLOBAL_FRICTION_2D_NSN_AC (0: off, 1: on,
   * default 0), as SICONOS_FRICTION_3D_NSN_LM_FALLBACK (index 28: 24 to 26 are the
   * error-scaling options)
   */
  SICONOS_FRICTION_2D_NSN_LM_FALLBACK = 28,
};

/** Warm-start strategy values for SICONOS_GLOBAL_FRICTION_2D_NSN_AC */
enum SICONOS_FRICTION_2D_NSN_WARM_START {
  /** No warm start: use the user-provided initial guess */
  SICONOS_FRICTION_2D_NSN_WARM_START_NO = 0,
  /** Run SICONOS_GLOBAL_FRICTION_2D_VI_FPP for a few iterations to build the initial guess */
  SICONOS_FRICTION_2D_NSN_WARM_START_YES = 1,
  /** Run SICONOS_GLOBAL_FRICTION_2D_VI_FPP only if the first Newton linear solve fails */
  SICONOS_FRICTION_2D_NSN_WARM_START_AUTO = 2,
  /** Compute rho from the diagonal approximation of the reduced problem */
  SICONOS_FRICTION_2D_NSN_WARM_START_RHO_FROM_DIAGONAL = 3,
};

/** Warm-start strategy values for SICONOS_GLOBAL_FRICTION_3D_NSN_AC */
enum SICONOS_FRICTION_3D_NSN_WARM_START {
  /** No warm start: use the user-provided initial guess */
  SICONOS_FRICTION_3D_NSN_WARM_START_NO = 0,
  /** Run SICONOS_GLOBAL_FRICTION_3D_VI_FPP for a few iterations to build the initial guess */
  SICONOS_FRICTION_3D_NSN_WARM_START_YES = 1,
  /** Run SICONOS_GLOBAL_FRICTION_3D_VI_FPP only if the first Newton linear solve fails */
  SICONOS_FRICTION_3D_NSN_WARM_START_AUTO = 2,
  /** Compute rho from the diagonal approximation of the reduced problem */
  SICONOS_FRICTION_3D_NSN_WARM_START_RHO_FROM_DIAGONAL = 3,
};

/** Jacobian regularization values for SICONOS_GLOBAL_FRICTION_3D_NSN_AC */
enum SICONOS_FRICTION_3D_NSN_REGULARIZATION {
  /** No Jacobian regularization */
  SICONOS_FRICTION_3D_NSN_REGULARIZATION_NO = 0,
  /** Add regul * I to the Jacobian before each linear solve (approximate Newton direction) */
  SICONOS_FRICTION_3D_NSN_REGULARIZATION_YES = 1,
  /** Add regul on the zero diagonal entries of the contact block B of the Newton
   * matrix J = [-M 0 H; H^T -I 0; 0 A B] (normal component of the closed contacts, stuck
   * tangential components), factorize this matrix, and solve J d = -Psi by iterative
   * refinement on the exact J (NM_LU_solve_refined): the Newton direction is unchanged (to
   * round-off). The zero diagonals forced the sparse LU to pivot off the diagonal and to
   * leave its fill-reducing order: 2 to 4 times the fill and 4 to 10 times the time of the
   * factorization on the 3D LMA block (docs/devel/GLOBAL_FRICTION_CONTACT.md#nsn-fem-profile
   * §10). Default until 2026-12-15.
   */
  SICONOS_FRICTION_3D_NSN_REGULARIZATION_ZERO_DIAGONAL = 2,
  /** Default. Proximal term on the reactions: \f$ \tau_k D (r - r_k) \f$ is added to the
   * Alart--Curnier equations, i.e. \f$ \tau_k s_i \f$ on the diagonal of the contact block B,
   * and \f$ (J + \tau_k D) d = -\Psi \f$ is solved exactly (D = diag(s) on the reaction
   * unknowns), with \f$ \tau_k = \min(1, c\, \varepsilon_{k-1}) \f$,
   * c = dparam[SICONOS_FRICTION_3D_NSN_TAU] (default 1), \f$ \varepsilon_{k-1} \f$ the
   * relative error of the previous iterate (1 at the first iteration), and
   * \f$ s_i = \rho_i W_{ii} \f$ (W_ii from the exact diagonal blocks of W when M is block
   * diagonal, otherwise from its diagonal approximation): on a stuck component the row is
   * \f$ \rho_i du_i + \tau_k s_i dr_i \f$ with \f$ du_i \approx W_{ii} dr_i \f$, so that
   * \f$ \tau_k \f$ is relative to the other term whatever the scales of rho and W. When H is
   * rank deficient (several contact points between two flat faces: the friction forces are not
   * unique), J is singular on the stuck contacts; the proximal term selects the solution
   * closest to r_k and vanishes with the error. It also removes the zero diagonal entries of
   * B. FCLIB Global/siconos at 1e-8: 335 of 1106 problems solved instead of 206 with
   * ZERO_DIAGONAL (docs/devel/GLOBAL_FRICTION_CONTACT.md#nsn-proximal).
   */
  SICONOS_FRICTION_3D_NSN_REGULARIZATION_PROXIMAL = 3,
};

/** Jacobian regularization values for SICONOS_GLOBAL_FRICTION_2D_NSN_AC */
enum SICONOS_FRICTION_2D_NSN_REGULARIZATION {
  /** No Jacobian regularization */
  SICONOS_FRICTION_2D_NSN_REGULARIZATION_NO = 0,
  /** Add regul * I to the Jacobian before each linear solve (approximate Newton direction) */
  SICONOS_FRICTION_2D_NSN_REGULARIZATION_YES = 1,
  /** Default. Add regul on the zero diagonal entries of the contact block B of the Newton
   * matrix J = [-M 0 H; H^T -I 0; 0 A B] (normal component of the closed contacts, stuck
   * tangential components), factorize this matrix, and solve J d = -Psi by iterative
   * refinement on the exact J (NM_LU_solve_refined): the Newton direction is unchanged (to
   * round-off). The zero diagonals forced the sparse LU to pivot off the diagonal and to
   * leave its fill-reducing order: 2 to 4 times the fill and 4 to 10 times the time of the
   * factorization on the 3D LMA block (docs/devel/GLOBAL_FRICTION_CONTACT.md#nsn-fem-profile
   * §10).
   */
  SICONOS_FRICTION_2D_NSN_REGULARIZATION_ZERO_DIAGONAL = 2,
};

/** Formulation variants for the GFC2D NSN solver */
enum SICONOS_FRICTION_2D_NSN_FORMULATION {
  /** Alart--Curnier radius mu * max(0, r_N - rho_N u_N) */
  SICONOS_FRICTION_2D_NSN_FORMULATION_ALART_CURNIER = 0,
  /** Jean--Moreau radius mu * r_N */
  SICONOS_FRICTION_2D_NSN_FORMULATION_JEAN_MOREAU = 1,
};

/** Factorization of the Newton matrix J (regularized) of SICONOS_GLOBAL_FRICTION_3D_NSN_AC
 * and SICONOS_GLOBAL_FRICTION_2D_NSN_AC (nonsmooth_newton_factorization.h,
 * docs/devel/GLOBAL_FRICTION_CONTACT.md#nsn-fem-profile, docs/devel/FRICTION_CONTACT.md
 * #nsn-ac-refactorize). The pattern of J is the same at every iteration (its entries are
 * rewritten in place; the regularizations add to its diagonal): the pivot sequence of the
 * previous factorization can be kept. */
enum SICONOS_FRICTION_3D_NSN_NEWTON_FACTORIZATION {
  /** new factorization at each iteration, default sparse solver (NSM_default_linear_solver);
      the behaviour before 2026-12-20 */
  SICONOS_FRICTION_3D_NSN_NEWTON_FACTORIZATION_NEW = 0,
  /** KLU when it is built (default sparse solver otherwise): one factorization, then
      refactorizations with the same pivot sequence while the pattern does not change, a new
      factorization when KLU finds the refactorization unstable (pivot growth, condition
      estimate: NM_KLU_refactorize) */
  SICONOS_FRICTION_3D_NSN_NEWTON_FACTORIZATION_KLU_REFACTORIZE = 1
};

enum SICONOS_FC3D_NSN_LINEAR_SOLVER {
  SICONOS_FRICTION_3D_NSN_USE_CSLUSOL = 0,
  SICONOS_FRICTION_3D_NSN_USE_MUMPS = 1
};

enum SICONOS_FRICTION_3D_NSN_DPARAM {
  /** index in dparam to store the rho value for projection formulation */
  SICONOS_FRICTION_3D_NSN_RHO = 3,
  /** Jacobian regularization coefficient (default 1e-6): regul * I added to the Jacobian
   * (REGULARIZATION_YES) or regul on its zero diagonal entries (REGULARIZATION_ZERO_DIAGONAL)
   */
  SICONOS_FRICTION_3D_NSN_REGUL = 4,
  /** Weight for SICONOS_FRICTION_3D_SCALING_CONE_WEIGHTED (default 1.0) */
  SICONOS_FRICTION_3D_SCALING_ALPHA = NATURAL_MAP_ERROR_DPARAM_ALPHA,
  /** Coefficient c of the Levenberg--Marquardt fallback of SICONOS_GLOBAL_FRICTION_3D_NSN_AC:
   *  \f$ \lambda = c \|\Psi\| \f$ (default 1.0, see SICONOS_FRICTION_3D_NSN_LM_FALLBACK) */
  SICONOS_FRICTION_3D_NSN_LM_COEF = 6,
  /** Coefficient c of the proximal term of SICONOS_GLOBAL_FRICTION_3D_NSN_AC,
   *  \f$ \tau_k = \min(1, c\, \varepsilon_{k-1}) \f$ (default 1.0, see
   *  SICONOS_FRICTION_3D_NSN_REGULARIZATION_PROXIMAL) */
  SICONOS_FRICTION_3D_NSN_TAU = 7,
};

/** Double parameters for global 2D NSN solver */
enum SICONOS_FRICTION_2D_NSN_DPARAM {
  /** Jacobian regularization coefficient (default 1e-6): regul * I added to the Jacobian
   * (REGULARIZATION_YES) or regul on its zero diagonal entries (REGULARIZATION_ZERO_DIAGONAL)
   */
  SICONOS_FRICTION_2D_NSN_REGUL = 4,
  /** Weight for SICONOS_FRICTION_2D_SCALING_CONE_WEIGHTED (default 1.0) */
  SICONOS_FRICTION_2D_SCALING_ALPHA = NATURAL_MAP_ERROR_DPARAM_ALPHA,
  /** Coefficient c of the Levenberg--Marquardt fallback of SICONOS_GLOBAL_FRICTION_2D_NSN_AC:
   *  \f$ \lambda = c \|\Psi\| \f$ (default 1.0, see SICONOS_FRICTION_2D_NSN_LM_FALLBACK) */
  SICONOS_FRICTION_2D_NSN_LM_COEF = 6,
};

enum SICONOS_FRICTION_3D_NSN_RHO_STRATEGY {
  /** A constant value given in dparam[SICONOS_FRICTION_3D_NSN_RHO] is used */
  SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_CONSTANT = 0,
  /** A computed value stored in dparam[SICONOS_FRICTION_3D_NSN_RHO] is used */
  SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_SPECTRAL_NORM = 1,
  /** A computed value stored in dparam[SICONOS_FRICTION_3D_NSN_RHO] is used */
  SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_SPLIT_SPECTRAL_NORM_COND = 2,
  /** An adaptive strategy for rho is used */
  SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_SPLIT_SPECTRAL_NORM = 3,
  /** An adaptive strategy for rho is used */
  SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_ADAPTIVE = 4,
  /** A user-provided vector of rho values is used (pointed to by options->solverData) */
  SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_USER_PROVIDED = 5,
};

enum SICONOS_FRICTION_3D_NSN_FORMULATION {
  SICONOS_FRICTION_3D_NSN_FORMULATION_ALARTCURNIER_STD = 0,
  SICONOS_FRICTION_3D_NSN_FORMULATION_JEANMOREAU_STD = 1,
  SICONOS_FRICTION_3D_NSN_FORMULATION_ALARTCURNIER_GENERATED = 2,
  SICONOS_FRICTION_3D_NSN_FORMULATION_JEANMOREAU_GENERATED = 3,
  SICONOS_FRICTION_3D_NSN_FORMULATION_NATURALMAP = 4,
  SICONOS_FRICTION_3D_NSN_FORMULATION_NULL = 5,
};

enum SICONOS_FRICTION_3D_NSN_LINESEARCH {
  SICONOS_FRICTION_3D_NSN_LINESEARCH_GOLDSTEINPRICE = 0,
  SICONOS_FRICTION_3D_NSN_LINESEARCH_ARMIJO = 1,
  SICONOS_FRICTION_3D_NSN_LINESEARCH_NO = -1,
};

enum SICONOS_FRICTION_3D_NSN_HYBRID {
  /** No strategy for the hybrid solver */
  SICONOS_FRICTION_3D_NSN_HYBRID_STRATEGY_NO = 0,
  /** Loop PLI-NSN strategy for the hybrid solver */
  SICONOS_FRICTION_3D_NSN_HYBRID_STRATEGY_PLI_NSN_LOOP = 1,
  /** NSN and after Loop PLI-NSN strategy for the hybrid solver */
  SICONOS_FRICTION_3D_NSN_HYBRID_STRATEGY_NSN_AND_PLI_NSN_LOOP = 2,
  /** VI_EG preconditionning to NSN strategy for the hybrid solver */
  SICONOS_FRICTION_3D_NSN_HYBRID_STRATEGY_VI_EG_NSN = 3
};

/* ===========================================================================
 * Proximal Solver Options
 * ===========================================================================
 * Parameters for the proximal point algorithm and regularization methods
 * for friction contact problems.
 */

/** Indices for Proximal solver integer parameters */
enum SICONOS_FRICTION_3D_PROXIMAL_IPARAM {
  /** index in iparam to store the error strategy for the internal solver */
  SICONOS_FRICTION_3D_FP_ERROR_STRATEGY = 2,
  /** index in iparam to store the relaxation strategy*/
  SICONOS_FRICTION_3D_PROXIMAL_IPARAM_CUMULATIVE_ITER_DONE = 6,
  /** index in iparam to store the relaxation strategy*/
  SICONOS_FRICTION_3D_PROXIMAL_IPARAM_RELAXATION = 8,
  /** index in iparam to store the proximal strategy*/
  SICONOS_FRICTION_3D_PROXIMAL_IPARAM_STRATEGY = 9,
};

enum SICONOS_FRICTION_3D_PROXIMAL_DPARAM {
  /** index in dparam to store the parameter alpha*/
  SICONOS_FRICTION_3D_PROXIMAL_DPARAM_ALPHA = 3,
  SICONOS_FRICTION_3D_PROXIMAL_DPARAM_SIGMA = 4,
  SICONOS_FRICTION_3D_PROXIMAL_DPARAM_NU = 5,
  SICONOS_FRICTION_3D_PROXIMAL_DPARAM_RELAXATION = 8,

};

enum SICONOS_FRICTION_3D_PROXIMAL {
  /** Proximal algorithm */
  SICONOS_FRICTION_3D_PROXIMAL_PROX = 0,

  /** Regularization algorithm */
  SICONOS_FRICTION_3D_PROXIMAL_REGULARIZATION = 1

};

/* ===========================================================================
 * ADMM Solver Options (Alternating Direction Method of Multipliers)
 * ===========================================================================
 * Parameters for the ADMM solver, a first-order optimization method that
 * splits the problem into simpler subproblems.
 */

/* ===========================================================================
 * APGD (SICONOS_FRICTION_3D_APGD, fc3d_apgd(), docs/devel/FRICTION_CONTACT.md#apgd)
 * =========================================================================== */

/** Indices of the integer parameters of APGD */
enum SICONOS_FRICTION_3D_APGD_IPARAM {
  /** variant of the method (see SICONOS_FRICTION_3D_APGD_VARIANT), default De Saxce */
  SICONOS_FRICTION_3D_APGD_IPARAM_VARIANT = 7,
  /** adaptive restart of the momentum (1, default) or not (0) */
  SICONOS_FRICTION_3D_APGD_IPARAM_RESTART = 8,
  /** maximum number of outer iterations of the De Saxce outer variant (default 200) */
  SICONOS_FRICTION_3D_APGD_IPARAM_MAX_OUTER = 9,
  /** output: number of outer iterations done (De Saxce outer variant) */
  SICONOS_FRICTION_3D_APGD_IPARAM_OUTER_DONE = 10,
  /** output: number of products with W */
  SICONOS_FRICTION_3D_APGD_IPARAM_PRODUCTS_DONE = 11
};

/** Indices of the double parameters of APGD */
enum SICONOS_FRICTION_3D_APGD_DPARAM {
  /** factor applied to the Lipschitz estimate L after each iteration (default 0.9) */
  SICONOS_FRICTION_3D_APGD_DPARAM_L_SHRINK = 2,
  /** initial Lipschitz estimate L (<= 0, default: ||W(r0 - 1)|| / ||r0 - 1||) */
  SICONOS_FRICTION_3D_APGD_DPARAM_L0 = 3
};

/** Variants of APGD: the linear term c of the quadratic 1/2 r'Wr + c'r */
enum SICONOS_FRICTION_3D_APGD_VARIANT {
  /** c = q: the convex relaxation of Anitescu-Tasora (cone complementarity problem); its
      solution is not a Coulomb solution when contacts slide */
  SICONOS_FRICTION_3D_APGD_CONVEX = 0,
  /** c = q + s e_N, s = mu ||(W y + q)_T|| recomputed at each iteration from the extrapolated
      point y (De Saxce velocity in the projected step; default) */
  SICONOS_FRICTION_3D_APGD_DE_SAXCE = 1,
  /** outer fixed point on s: APGD on the convex QP with c = q + s e_N, s updated from its
      solution (warm start) */
  SICONOS_FRICTION_3D_APGD_DE_SAXCE_OUTER = 2
};

/** Indices for ADMM solver integer parameters */
enum SICONOS_FRICTION_3D_ADMM_IPARAM {
  /** index in iparam to store the strategy for computing rho */
  SICONOS_FRICTION_3D_ADMM_IPARAM_RHO_STRATEGY = 9,
  /** index in iparam to store the strategy for computing rho */
  SICONOS_FRICTION_3D_ADMM_IPARAM_INITIAL_RHO = 10,
  /** index in iparam to store the acceleration parameter */
  SICONOS_FRICTION_3D_ADMM_IPARAM_ACCELERATION = 11,
  /** index in iparam to store the symmetry parameter */
  SICONOS_FRICTION_3D_ADMM_IPARAM_SYMMETRY = 12,
  /** RHO_STRATEGY_SPECTRAL: iterations between two estimates of rho (default 2; at least the
   *  factorization-cost interval when IPARAM_RHO_UPDATE = FACTORIZATION_COST) */
  SICONOS_FRICTION_3D_ADMM_IPARAM_SPECTRAL_PERIOD = 13,
  /** index in iparam to get problem info (16: index 14 is
   *  SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION_FREQUENCY, read by GFC3D_ADMM) */
  SICONOS_FRICTION_3D_ADMM_IPARAM_GET_PROBLEM_INFO = 16,
  SICONOS_FRICTION_3D_ADMM_IPARAM_UPDATE_S = 15,
  SICONOS_FRICTION_3D_ADMM_IPARAM_FULL_H = 17,
  /** index in iparam to print on screen the output in the same style as in IPM solver */
  SICONOS_FRICTION_3D_ADMM_PRINTING_LIKE_IPM = 18,
  /** when the adaptive rho may change, and how (SICONOS_FRICTION_3D_ADMM_RHO_UPDATE,
   *  docs/devel/GLOBAL_FRICTION_CONTACT.md#admm) */
  SICONOS_FRICTION_3D_ADMM_IPARAM_RHO_UPDATE = 21,
  /** number of factorizations of M + rho H H^T kept for the last values of rho (CHOLMOD,
   *  1 to 8, default 3); with more than 1, rho is rounded to rho_0 2^(k/2) so that its values
   *  repeat (docs/devel/GLOBAL_FRICTION_CONTACT.md#admm) */
  SICONOS_FRICTION_3D_ADMM_IPARAM_FACTORIZATION_CACHE = 23,
  /** SICONOS_FRICTION_3D_ADMM_ANDERSON: number of differences kept (default 10) */
  SICONOS_FRICTION_3D_ADMM_IPARAM_ANDERSON_MEMORY = 22,
  /** SICONOS_FRICTION_3D_ADMM_ANDERSON: plain iterations after a rejected Anderson point;
   *  -1 (default): 0 on mesh-like problems, 20 otherwise */
  SICONOS_FRICTION_3D_ADMM_IPARAM_ANDERSON_COOLDOWN = 28
};

enum SICONOS_FRICTION_3D_ADMM_DPARAM {
  /** index in dparam to store the rho value for projection formulation */
  SICONOS_FRICTION_3D_ADMM_RHO = 3,
  /** index in dparam to store the eta value for the restarting criteria */
  SICONOS_FRICTION_3D_ADMM_RESTART_ETA = 4,
  /** index in dparam to store the tau value for the balancing residual technique */
  SICONOS_FRICTION_3D_ADMM_BALANCING_RESIDUAL_TAU = 5,
  /** index in dparam to store the phi value for the balancing residual technique */
  SICONOS_FRICTION_3D_ADMM_BALANCING_RESIDUAL_PHI = 6,
  /** with SICONOS_FRICTION_3D_ADMM_RHO_UPDATE_FACTORIZATION_COST: rho may change once the
   *  iterations since the last change cost this fraction of a factorization of
   *  M + rho H H^T (default 0.5) */
  SICONOS_FRICTION_3D_ADMM_RHO_UPDATE_COST_FRACTION = 7,
  /** with SICONOS_FRICTION_3D_ADMM_INITIAL_RHO_DELASSUS (or AUTO on a mesh-like problem):
   *  the initial rho is this factor times the geometric mean over the contacts of
   *  1/||W_cc||_F, W = H^T diag(M)^{-1} H (default 0.1) */
  SICONOS_FRICTION_3D_ADMM_RHO_DELASSUS_FACTOR = 8,
  /** RHO_STRATEGY_SPECTRAL: an estimate is used only when the correlation of its differences
   *  exceeds this threshold (default 0.2) */
  SICONOS_FRICTION_3D_ADMM_SPECTRAL_CORRELATION = 9,
  /** RHO_STRATEGY_SPECTRAL: bound of the ratio of two successive values of rho (default 100)
   */
  SICONOS_FRICTION_3D_ADMM_SPECTRAL_MAX_FACTOR = 10
};

/** Update of the adaptive rho (residual balancing,
 * SICONOS_FRICTION_3D_ADMM_IPARAM_RHO_STRATEGY = RESIDUAL_BALANCING or
 * SCALED_RESIDUAL_BALANCING); each change of rho costs a new factorization of W = M + rho H
 * H^T (docs/devel/GLOBAL_FRICTION_CONTACT.md#admm) */
enum SICONOS_FRICTION_3D_ADMM_RHO_UPDATE {
  /** checked at every iteration: rho multiplied or divided by
   *  dparam[SICONOS_FRICTION_3D_ADMM_BALANCING_RESIDUAL_TAU] when the residuals r and s differ
   *  by more than dparam[SICONOS_FRICTION_3D_ADMM_BALANCING_RESIDUAL_PHI] (before 2026-12) */
  SICONOS_FRICTION_3D_ADMM_RHO_UPDATE_EVERY_ITERATION = 0,
  /** default: when W is factorized by CHOLMOD, rho may change only after
   *  k = dparam[SICONOS_FRICTION_3D_ADMM_RHO_UPDATE_COST_FRACTION] x (flops of a
   * factorization) / (flops of an iteration) iterations since the last change (deterministic
   * count, k >= 1; k = 1 with the LU of W). On mesh-like problems (nnz(M + H H^T) <= 2 nnz(M),
   * finite elements) the change is rho <- rho sqrt(r/s), when this factor is above 5 or below
   * 1/5; otherwise (rigid bodies) the EVERY_ITERATION rule. LMA block: 2 to 5 times faster;
   *  rigid bodies: the same within 15 % */
  SICONOS_FRICTION_3D_ADMM_RHO_UPDATE_FACTORIZATION_COST = 1
};

enum SICONOS_FRICTION_3D_ADMM_ACCELERATION {
  SICONOS_FRICTION_3D_ADMM_NO_ACCELERATION = 0,
  SICONOS_FRICTION_3D_ADMM_ACCELERATION = 1,
  SICONOS_FRICTION_3D_ADMM_ACCELERATION_AND_RESTART = 2,
  /** safeguarded Anderson acceleration of the fixed-point map (GFC3D_ADMM only,
   *  docs/devel/GLOBAL_FRICTION_CONTACT.md#admm) */
  SICONOS_FRICTION_3D_ADMM_ANDERSON = 3,
  /** ANDERSON on mesh-like problems (nnz(M + H H^T) <= 2 nnz(M)), ACCELERATION_AND_RESTART
   *  otherwise (GFC3D_ADMM default) */
  SICONOS_FRICTION_3D_ADMM_ACCELERATION_AUTO = 4
};

enum SICONOS_FRICTION_3D_ADMM_SYMMETRY {
  /* default choice. We check symmetry of the problem (Matrix M)
   * if the problem is not symmetric, we called an asymmetric
   * version of the algo is possible */
  SICONOS_FRICTION_3D_ADMM_CHECK_SYMMETRY = 0,
  /* The symmetric version of the algorithm is used even if
   *  the system is not symmetric using the LU solver */
  SICONOS_FRICTION_3D_ADMM_FORCED_SYMMETRY = 1,
  /* The asymmetric version of the algorithm is used even if
   *  the system is symmetric */
  SICONOS_FRICTION_3D_ADMM_FORCED_ASYMMETRY = 2,
  /* The symmetric version of the algorithm is used and the matrix
   *is systematically symmetrized*/
  SICONOS_FRICTION_3D_ADMM_SYMMETRIZE = 3,
  /* The symmetric version of the algorithm is used and we assume
   *  that the data are symmetric */
  SICONOS_FRICTION_3D_ADMM_ASSUME_SYMMETRY = 4
};

enum SICONOS_FRICTION_3D_ADMM_GET_PROBLEM_INFO {
  SICONOS_FRICTION_3D_ADMM_GET_PROBLEM_INFO_NO = 0,
  SICONOS_FRICTION_3D_ADMM_GET_PROBLEM_INFO_YES = 1
};

enum SICONOS_FRICTION_3D_ADMM_UPDATE_S {
  SICONOS_FRICTION_3D_ADMM_UPDATE_S_YES = 0,
  SICONOS_FRICTION_3D_ADMM_UPDATE_S_NO = 1
};

enum SICONOS_FRICTION_3D_ADMM_FULL_H {
  SICONOS_FRICTION_3D_ADMM_FULL_H_NO = 0,
  SICONOS_FRICTION_3D_ADMM_FULL_H_YES = 1
};

enum SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY {
  /** A constant value given in dparam[SICONOS_FRICTION_3D_NSN_RHO] is used */
  SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY_CONSTANT = 0,
  /** An adaptive strategy for rho is used */
  SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY_RESIDUAL_BALANCING = 2,
  /** An adaptive strategy for rho is used */
  SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY_SCALED_RESIDUAL_BALANCING = 3,
  /** GFC3D_ADMM default: SCALED_RESIDUAL_BALANCING on rigid bodies, RESIDUAL_BALANCING on
   *  mesh-like problems (nnz(M + H H^T) <= 2 nnz(M)) */
  SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY_AUTO = 4,
  /** GFC3D_ADMM: spectral adaptive rho (Xu, Figueiredo and Goldstein 2017): rho from the
   *  curvatures of the two sub-steps, estimated by spectral step sizes on the differences of
   *  the iterates (docs/devel/GLOBAL_FRICTION_CONTACT.md#admm; IPARAM_SPECTRAL_PERIOD,
   * SPECTRAL_CORRELATION, SPECTRAL_MAX_FACTOR) */
  SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY_SPECTRAL = 5
};

enum SICONOS_FRICTION_3D_ADMM_INITIAL_RHO {
  /** A constant value given in dparam[SICONOS_FRICTION_3D_NSN_RHO] is used */
  SICONOS_FRICTION_3D_ADMM_INITIAL_RHO_GIVEN = 0,
  /** A computed value stored in dparam[SICONOS_FRICTION_3D_NSN_RHO] is used */
  SICONOS_FRICTION_3D_ADMM_INITIAL_RHO_NORM_INF = 1,
  /** An adaptive strategy for rho is used */
  SICONOS_FRICTION_3D_ADMM_INITIAL_RHO_EIGENVALUES = 2,
  /** dparam[SICONOS_FRICTION_3D_ADMM_RHO_DELASSUS_FACTOR] times the geometric mean over the
   *  contacts of 1/||W_cc||_F, W = H^T diag(M)^{-1} H the approximated Delassus matrix
   *  (docs/devel/GLOBAL_FRICTION_CONTACT.md#admm) */
  SICONOS_FRICTION_3D_ADMM_INITIAL_RHO_DELASSUS = 3,
  /** DELASSUS on a mesh-like problem (nnz(M + H H^T) <= 2 nnz(M)), GIVEN otherwise
   *  (default) */
  SICONOS_FRICTION_3D_ADMM_INITIAL_RHO_AUTO = 4
};

enum SICONOS_FRICTION_3D_ADMM_PRINTING_LIKE_IPM {
  SICONOS_FRICTION_3D_ADMM_PRINTING_LIKE_IPM_FALSE = 0,
  SICONOS_FRICTION_3D_ADMM_PRINTING_LIKE_IPM_TRUE = 1
};

/* ===========================================================================
 * IPM Solver Options (Interior Point Method)
 * ===========================================================================
 * Parameters for the interior point method, a second-order optimization
 * approach that follows the central path to the solution.
 */

/** Indices for IPM solver integer parameters */
enum SICONOS_FRICTION_3D_IPM_IPARAM {
  /** index in iparam to use NT scaling technique */
  SICONOS_FRICTION_3D_IPM_IPARAM_NESTEROV_TODD_SCALING = 11,
  /** index in iparam to get problem info */
  SICONOS_FRICTION_3D_IPM_IPARAM_GET_PROBLEM_INFO = 13,
  /** index in iparam to print iterates (including problem data) into a Matlab file */
  SICONOS_FRICTION_3D_IPM_IPARAM_ITERATES_MATLAB_FILE = 14,
  /** index in iparam to use reduce the linear system */
  SICONOS_FRICTION_3D_IPM_IPARAM_REDUCED_SYSTEM = 15,
  /** index in iparam to finish the solution without scaling */
  SICONOS_FRICTION_3D_IPM_IPARAM_FINISH_WITHOUT_SCALING = 16,
  /** index in iparam to update the vector w for solving nonconvex problem */
  SICONOS_FRICTION_3D_IPM_IPARAM_UPDATE_S = 17,
  /** index in iparam to use Qp or F formula for computing Nesterov-Todd scaling **/
  SICONOS_FRICTION_3D_IPM_IPARAM_NESTEROV_TODD_SCALING_METHOD = 18,
  /** index in iparam to use a reduced symmetric system with Qp2 or QpH inside the matrix **/
  SICONOS_FRICTION_3D_IPM_IPARAM_REDUCED_SYSTEM_METHOD = 19,
  /** index in iparam to choose the linear system formulation **/
  SICONOS_FRICTION_3D_IPM_IPARAM_LS_FORM = 10,
  /** index in iparam to perform iterative refinement with MA57 (LDT) **/
  SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT = 9,
  /** index in iparam to perform Cholesky factorization **/
  SICONOS_FRICTION_3D_IPM_IPARAM_CHOLESKY = 8,
  /** index in iparam to print iterates (including problem data) into a Python file */
  SICONOS_FRICTION_3D_IPM_IPARAM_ITERATES_PYTHON_FILE = 7,
  /** index in iparam to perform Mehrotra scheme **/
  SICONOS_FRICTION_3D_IPM_IPARAM_MEHROTRA = 6,
  /** index in iparam of the polishing of GFC3D_IPM_SNM and GFC3D_IPM_FP
   *  (SICONOS_FRICTION_3D_IPM_POLISH, default YES) */
  SICONOS_FRICTION_3D_IPM_IPARAM_POLISH = 20,
  /** index in iparam of the number of iterations of the polishing (output, 0 when it did not
   *  run); SICONOS_IPARAM_ITER_DONE counts the IPM iterations only */
  SICONOS_FRICTION_3D_IPM_IPARAM_POLISH_ITER_DONE = 21,
  /** index in iparam of the factorization of the Newton matrix
   *  (SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION, default AUTO): GFC3D_IPM_SNM, form
   *  LS_4X4_NOSCAL and LS_4X4_QP2; GFC3D_IPM_FP, form LS_2X2_QPH */
  SICONOS_FRICTION_3D_IPM_IPARAM_NEWTON_FACTORIZATION = 23
};

/** Factorization of the Newton matrix
 * (docs/devel/GLOBAL_FRICTION_CONTACT.md#ipm-linear-systems). GFC3D_IPM_SNM, forms
 * LS_4X4_NOSCAL and LS_4X4_QP2 (values NEW, REFACTORIZE, KLU_REFACTORIZE, AUTO, MUMPS; with
 * LS_4X4_QP2, AUTO without MUMPS uses the default sparse solver instead of KLU): the sparsity
 * pattern of J is the same at every iteration (the entries are rewritten in place), and the
 * sparse LU pivots on its diagonal: the pivot order of the previous factorization can be kept
 * (NM_LU_refactorize). The pattern of J is compared with the factorized one, and a new
 * factorization is done when it differs (first iterations) or when the refactorization is
 * unstable (KLU). */
enum SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION {
  /** new factorization at each iteration, with the default sparse solver
   *  (NSM_default_linear_solver) */
  SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_NEW = 0,
  /** pivot order kept across iterations, default sparse solver */
  SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_REFACTORIZE = 1,
  /** pivot order kept across iterations, KLU when it is built (default sparse solver
   *  otherwise; used by AUTO when MUMPS is not): 1.5 times faster than CSparse per
   * factorization on the FEM problems */
  SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_KLU_REFACTORIZE = 2,
  /** GFC3D_IPM_FP, form LS_2X2_QPH (used by AUTO when MUMPS is not): the 2x2 matrix
   *  JR = [-M, (Qp H)^T; Qp H, I] is solved through its Schur complement on the velocities
   *  K = M + H^T Qp^2 H, symmetric positive definite, by CHOLMOD (simplicial Cholesky, AMD or
   *  METIS ordering) when it is built; LDL^T of JR otherwise, and on the iterations where K
   *  cannot be factorized. The other values: LDL^T of JR. */
  SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_SCHUR_CHOLMOD = 3,
  /** default of GFC3D_IPM_SNM and GFC3D_IPM_FP: MUMPS (multifrontal; LU of J for SNM, LDL^T of
   *  JR for FP, a new factorization at each iteration) when numerics is built with MUMPS and
   *  the problem is mesh-like, nnz(M + H H^T) <= 2 nnz(M) (finite elements: 2 to 6 times
   * faster than KLU / CHOLMOD on the 3D LMA block meshes, 2.5 to 30 times slower on rigid
   * bodies); otherwise KLU_REFACTORIZE for SNM and SCHUR_CHOLMOD for FP */
  SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_AUTO = 4,
  /** MUMPS whatever the problem, when numerics is built with it (AUTO otherwise) */
  SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_MUMPS = 5
};

/** Polishing after the IPM (docs/devel/GLOBAL_FRICTION_CONTACT.md#ipm-stopping). An
 * interior-point method stays inside the cones: on the contacts that are barely open it leaves
 * r_i ~ mu/|u_i| instead of 0, and the per-contact relative error can stay above tol when mu
 * reaches round-off. When the error of the original problem is above tol at the end of the
 * IPM, the nonsmooth Newton method of internalSolvers[0] (GFC3D_NSN_AC, at most 10 iterations
 * by default) starts from the returned point; its point is kept only if its error is smaller.
 */
enum SICONOS_FRICTION_3D_IPM_POLISH {
  SICONOS_FRICTION_3D_IPM_POLISH_NO = 0,
  SICONOS_FRICTION_3D_IPM_POLISH_YES = 1
};

enum SICONOS_FRICTION_3D_IPM_DPARAM {
  /** index in dparam to store the parameter for computation the power of sigma */
  SICONOS_FRICTION_3D_IPM_SIGMA_PARAMETER_1 = 7,
  SICONOS_FRICTION_3D_IPM_SIGMA_PARAMETER_2 = 8,
  SICONOS_FRICTION_3D_IPM_SIGMA_PARAMETER_3 = 9,

  /** index in dparam to store the parameter for computation the safity coefficient of step
     length */
  SICONOS_FRICTION_3D_IPM_GAMMA_PARAMETER_1 = 10,
  SICONOS_FRICTION_3D_IPM_GAMMA_PARAMETER_2 = 11,
};

enum SICONOS_FRICTION_3D_IPM_GET_PROBLEM_INFO {
  SICONOS_FRICTION_3D_IPM_GET_PROBLEM_INFO_NO = 0,
  SICONOS_FRICTION_3D_IPM_GET_PROBLEM_INFO_YES = 1
};

enum SICONOS_FRICTION_3D_IPM_NESTEROV_TODD_SCALING_METHOD {
  SICONOS_FRICTION_3D_IPM_NESTEROV_TODD_SCALING_WITH_QP = 0,
  SICONOS_FRICTION_3D_IPM_NESTEROV_TODD_SCALING_WITH_F = 1
};

enum SICONOS_FRICTION_3D_IPM_IPARAM_REDUCED_SYSTEM_METHOD {
  SICONOS_FRICTION_3D_IPM_IPARAM_REDUCED_SYSTEM_WITH_QP2 = 0,
  SICONOS_FRICTION_3D_IPM_IPARAM_REDUCED_SYSTEM_WITH_QPH = 1
};
enum SICONOS_FRICTION_3D_IPM_IPARAM_LS_FORM {
  SICONOS_FRICTION_3D_IPM_IPARAM_LS_3X3_NOSCAL = 0,
  SICONOS_FRICTION_3D_IPM_IPARAM_LS_3X3_QP2 = 1,
  SICONOS_FRICTION_3D_IPM_IPARAM_LS_3X3_QPH = 2,
  SICONOS_FRICTION_3D_IPM_IPARAM_LS_2X2_QP2 = 3,
  SICONOS_FRICTION_3D_IPM_IPARAM_LS_2X2_QPH = 4,
  SICONOS_FRICTION_3D_IPM_IPARAM_LS_1X1_QPH = 5,
  SICONOS_FRICTION_3D_IPM_IPARAM_LS_1X1_JQJ = 6,
  SICONOS_FRICTION_3D_IPM_IPARAM_LS_2X2_JQJ = 7,
  SICONOS_FRICTION_3D_IPM_IPARAM_LS_2X2_invPH = 8,
  SICONOS_FRICTION_3D_IPM_IPARAM_LS_3X3_JQinv = 9,
  /** GFC3D_IPM_SNM, Newton matrix on (v, u, r, t) without scaling. Its block rows are ordered
   *  equilibrium, primal, complementarity, fixed point, so that its diagonal blocks are
   *  M, I, Arrow(u), I: no structurally zero diagonal block, the sparse LU keeps its
   *  fill-reducing order (docs/devel/GLOBAL_FRICTION_CONTACT.md#ipm-linear-systems) */
  SICONOS_FRICTION_3D_IPM_IPARAM_LS_4X4_NOSCAL = 10,
  /** GFC3D_IPM_SNM, Newton matrix on (v, u, r, t) with the Nesterov-Todd scaling Qp2, same
   *  block row order (diagonal blocks M, I, I, I) */
  SICONOS_FRICTION_3D_IPM_IPARAM_LS_4X4_QP2 = 11,
};

/** Integer parameters of GFC3D_IPM_ANM (continuation of the central path by the asymptotic
 *  numerical method, docs/devel/GLOBAL_FRICTION_CONTACT.md#ipm-anm); it also uses
 *  SICONOS_FRICTION_3D_IPM_IPARAM_POLISH and SICONOS_FRICTION_3D_IPM_IPARAM_POLISH_ITER_DONE
 */
enum SICONOS_FRICTION_3D_IPM_ANM_IPARAM {
  /** degree of the power series of a continuation step (default 25) */
  SICONOS_FRICTION_3D_IPM_ANM_IPARAM_DEGREE = 22,
  /** linear systems of the Newton steps and of the series (see
   *  SICONOS_FRICTION_3D_IPM_ANM_NEWTON_SYSTEM; default FULL) */
  SICONOS_FRICTION_3D_IPM_ANM_IPARAM_NEWTON_SYSTEM = 23,
  /** maximum number of iterative refinement steps of each solve with the Jacobian (default
   *  0: none; on Chute the refinement did not change the steps nor the end point and took 2/3
   *  of the solve time) */
  SICONOS_FRICTION_3D_IPM_ANM_IPARAM_SOLVE_REFINEMENT = 27,
  /** path following (see SICONOS_FRICTION_3D_IPM_ANM_PATH_FOLLOWING; default ANM) */
  SICONOS_FRICTION_3D_IPM_ANM_IPARAM_PATH_FOLLOWING = 28,
  /** output: number of steps of the predictor-corrector (HYBRID) */
  SICONOS_FRICTION_3D_IPM_ANM_IPARAM_PC_STEPS = 29
};

/** Path following of GFC3D_IPM_ANM (docs/devel/GLOBAL_FRICTION_CONTACT.md#ipm-chute, port of
 *  the prototype anm_pade3/anm_pc.c described there) */
enum SICONOS_FRICTION_3D_IPM_ANM_PATH_FOLLOWING {
  /** ANM series (power series of degree iparam DEGREE, Pade step) from the starting point */
  SICONOS_FRICTION_3D_IPM_ANM_PATH_FOLLOWING_ANM = 0,
  /** pseudo-arclength predictor-corrector (chord Newton corrector, s rows smoothed by
   *  dparam PC_SMOOTHING mu^2) from the starting point, then the ANM series from its end
   *  point when mu reaches dparam PC_MU_END mu0 or the error dparam PC_SWITCH_ERROR, or from
   *  a checkpoint of its path when it stalls or goes back up; again from older checkpoints,
   *  at last from the starting point, when the series fail. FCLIB Chute (175 problems, tol
   *  1e-8, 1800 s, prototype): 78 solved against 70 for ANM, at the same speed on the
   *  problems both solve; the gain is robustness on the larger problems (nc 1068 to 3852) */
  SICONOS_FRICTION_3D_IPM_ANM_PATH_FOLLOWING_HYBRID = 1
};

/** Linear systems of GFC3D_IPM_ANM (docs/devel/GLOBAL_FRICTION_CONTACT.md#ipm-anm-schur) */
enum SICONOS_FRICTION_3D_IPM_ANM_NEWTON_SYSTEM {
  /** the Jacobian in (u, r, s, v), size 2 nd + n + m, sparse LU (pattern kept) */
  SICONOS_FRICTION_3D_IPM_ANM_NEWTON_SYSTEM_FULL = 0,
  /** u, s and r eliminated contact by contact (3x3 blocks, Arw(u) inverted): system
   *  K dv = .. of size m, K = M + H P G P^T H^T (G block diagonal, nonsymmetric), sparse LU
   *  (pattern kept); same solutions up to rounding, needs u inside its cone */
  SICONOS_FRICTION_3D_IPM_ANM_NEWTON_SYSTEM_SCHUR_V = 1
};

/** Real parameters of GFC3D_IPM_ANM */
enum SICONOS_FRICTION_3D_IPM_ANM_DPARAM {
  /** tolerance on the series: the step length a_max makes the last term this tolerance times
   *  the first one (default 1e-16) */
  SICONOS_FRICTION_3D_IPM_ANM_DPARAM_TOL_SERIES = 12,
  /** norm of the first-order term x_1 of the series at the first step (arc length; default 1)
   */
  SICONOS_FRICTION_3D_IPM_ANM_DPARAM_ARC_LENGTH = 13,
  /** starting point: u = c (1, 0.1, -0.1), r = c (1, -0.1, 0.1) in each cone (scaled
   *  variables), c = this parameter (default 10) */
  SICONOS_FRICTION_3D_IPM_ANM_DPARAM_STARTING_POINT = 14,
  /** tolerance of the fixed-mu IPM of the roll-backs (default 1e-16, at most 10 iterations) */
  SICONOS_FRICTION_3D_IPM_ANM_DPARAM_TOL_REFINEMENT = 15,
  /** Pade step: tolerance on the difference of the Pade approximants of orders N and N-1,
   *  relative to the increment (default 1e-6; 0: polynomial step, length a_max).
   *  docs/devel/GLOBAL_FRICTION_CONTACT.md#ipm-chute */
  SICONOS_FRICTION_3D_IPM_ANM_DPARAM_PADE_TOL = 16,
  /** HYBRID: hand-over to the ANM series when the error of the predictor-corrector is below
   *  this value (default 1e-6) */
  SICONOS_FRICTION_3D_IPM_ANM_DPARAM_PC_SWITCH_ERROR = 17,
  /** HYBRID: hand-over to the ANM series when mu < this value times mu0 (default 3.06e-11:
   *  mu = 1e-9 from the default starting point, mu0 = 32.67) */
  SICONOS_FRICTION_3D_IPM_ANM_DPARAM_PC_MU_END = 18,
  /** HYBRID: smoothing c of the predictor-corrector, s^2 = |u_T|^2 + c mu^2 (default 1) */
  SICONOS_FRICTION_3D_IPM_ANM_DPARAM_PC_SMOOTHING = 19
};

enum SICONOS_FRICTION_3D_IPM_IPARAM_MEHROTRA {
  SICONOS_FRICTION_3D_IPM_IPARAM_MEHROTRA_NO = 0,
  SICONOS_FRICTION_3D_IPM_IPARAM_MEHROTRA_YES = 1
};

enum SICONOS_FRICTION_3D_IPM_IPARAM_FINISH_WITHOUT_SCALING {
  SICONOS_FRICTION_3D_IPM_IPARAM_FINISH_WITHOUT_SCALING_NO = 0,
  SICONOS_FRICTION_3D_IPM_IPARAM_FINISH_WITHOUT_SCALING_YES = 1
};

enum SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT {
  SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT_NO = 0,
  SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT_YES = 1,
  SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT_AFTER = 2
};

enum SICONOS_FRICTION_3D_IPM_IPARAM_CHOLESKY {
  SICONOS_FRICTION_3D_IPM_IPARAM_CHOLESKY_NO = 0,
  SICONOS_FRICTION_3D_IPM_IPARAM_CHOLESKY_YES = 1
};

enum SICONOS_FRICTION_3D_IPM_IPARAM_UPDATE_S {
  SICONOS_FRICTION_3D_IPM_IPARAM_UPDATE_S_EXTERNAL = 1,
  SICONOS_FRICTION_3D_IPM_IPARAM_UPDATE_S_INTERNAL = 2,
};

/* Backward compatibility macros for renamed enums */
#define SICONOS_FRICTION_3D_RESCALING_ENUM SICONOS_FRICTION_3D_RESCALING
#define SICONOS_FRICTION_3D_RESCALING_CONE_ENUM SICONOS_FRICTION_3D_RESCALING_CONE
#define SICONOS_FRICTION_3D_NSN_RHO_STRATEGY_ENUM SICONOS_FRICTION_3D_NSN_RHO_STRATEGY
#define SICONOS_FRICTION_3D_NSN_FORMULATION_ENUM SICONOS_FRICTION_3D_NSN_FORMULATION
#define SICONOS_FRICTION_3D_NSN_LINESEARCH_ENUM SICONOS_FRICTION_3D_NSN_LINESEARCH
#define SICONOS_FRICTION_3D_NSN_HYBRID_ENUM SICONOS_FRICTION_3D_NSN_HYBRID
#define SICONOS_FRICTION_3D_ADMM_IPARAM_ENUM SICONOS_FRICTION_3D_ADMM_IPARAM
#define SICONOS_FRICTION_3D_ADMM_DPARAM_ENUM SICONOS_FRICTION_3D_ADMM_DPARAM
#define SICONOS_FRICTION_3D_ADMM_ACCELERATION_ENUM SICONOS_FRICTION_3D_ADMM_ACCELERATION
#define SICONOS_FRICTION_3D_ADMM_SYMMETRY_ENUM SICONOS_FRICTION_3D_ADMM_SYMMETRY
#define SICONOS_FRICTION_3D_ADMM_STORAGE_ENUM SICONOS_FRICTION_3D_STORAGE
#define SICONOS_FRICTION_3D_ADMM_GET_PROBLEM_INFO_ENUM \
  SICONOS_FRICTION_3D_ADMM_GET_PROBLEM_INFO
#define SICONOS_FRICTION_3D_ADMM_UPDATE_S_ENUM SICONOS_FRICTION_3D_ADMM_UPDATE_S
#define SICONOS_FRICTION_3D_ADMM_FULL_H_ENUM SICONOS_FRICTION_3D_ADMM_FULL_H
#define SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY_ENUM SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY
#define SICONOS_FRICTION_3D_ADMM_INITIAL_RHO_ENUM SICONOS_FRICTION_3D_ADMM_INITIAL_RHO
#define SICONOS_FRICTION_3D_ADMM_PRINTING_LIKE_IPM_ENUM \
  SICONOS_FRICTION_3D_ADMM_PRINTING_LIKE_IPM
#define SICONOS_FRICTION_3D_IPM_IPARAM_ENUM SICONOS_FRICTION_3D_IPM_IPARAM
#define SICONOS_FRICTION_3D_IPM_DPARAM_ENUM SICONOS_FRICTION_3D_IPM_DPARAM
#define SICONOS_FRICTION_3D_IPM_STORAGE_ENUM SICONOS_FRICTION_3D_STORAGE
#define SICONOS_FRICTION_3D_IPM_GET_PROBLEM_INFO_ENUM SICONOS_FRICTION_3D_IPM_GET_PROBLEM_INFO
#define SICONOS_FRICTION_3D_IPM_NESTEROV_TODD_SCALING_METHOD_ENUM \
  SICONOS_FRICTION_3D_IPM_NESTEROV_TODD_SCALING_METHOD
#define SICONOS_FRICTION_3D_IPM_IPARAM_REDUCED_SYSTEM_METHOD_ENUM \
  SICONOS_FRICTION_3D_IPM_IPARAM_REDUCED_SYSTEM_METHOD
#define SICONOS_FRICTION_3D_IPM_IPARAM_LS_FORM_ENUM SICONOS_FRICTION_3D_IPM_IPARAM_LS_FORM
#define SICONOS_FRICTION_3D_IPM_IPARAM_MEHROTRA_ENUM SICONOS_FRICTION_3D_IPM_IPARAM_MEHROTRA
#define SICONOS_FRICTION_3D_IPM_IPARAM_FINISH_WITHOUT_SCALING_ENUM \
  SICONOS_FRICTION_3D_IPM_IPARAM_FINISH_WITHOUT_SCALING
#define SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT_ENUM \
  SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT
#define SICONOS_FRICTION_3D_IPM_IPARAM_CHOLESKY_ENUM SICONOS_FRICTION_3D_IPM_IPARAM_CHOLESKY
#define SICONOS_FRICTION_3D_IPM_IPARAM_UPDATE_S_ENUM SICONOS_FRICTION_3D_IPM_IPARAM_UPDATE_S

#endif
