// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef natural_map_error_H
#define natural_map_error_H

/*!\file natural_map_error.h
  \brief Scaled error of a complementarity problem over a product of convex sets,
  measured with the natural map.

  For a stack of sets \f$ K \f$ (convex_set.h), \f$ r \f$ the primal variable (reaction,
  stress...), \f$ v \f$ the dual variable (modified velocity, strain rate...), \f$ \rho_i \f$
  the balance of the units of block i (::NATURAL_MAP_ERROR_RHO) and \f$ v_{ref} \f$ the
  reference of v (\f$ |Mz| + |q| \f$ for \f$ v = Mz + q \f$), the residual is the natural map
  \f$ F_i = r_i - P_{K_i}(r_i - \rho_i v_i) \f$ and the default error (recommended,
  docs/devel/Error_SOC_natural_map.tex, "Recommended Error") is
  \f[
     e = \sqrt{\sum_i \|F_i\|^2 / s_i^2}, \qquad
     s_i = \max\bigl(s_{\min}, \|r_i\| + \rho_i \max(\|v_i\|, \|v_{ref,i}\|)\bigr),
     \qquad s_{\min} = \delta \max_j s_j.
  \f]
  It is invariant under the scale of the data \f$ (W, \lambda q) \f$ and the units
  \f$ (\kappa W, \kappa q) \f$, and its floating-point floor at a solution is of order
  \f$ \epsilon \f$. In general:
  - no scaling: \f$ \|F\| \f$;
  - per block (::NATURAL_MAP_ERROR_SCOPE_PER_BLOCK):
    \f$ \sqrt{\sum_i \|F_i\|^2 / \sigma(r_i, \rho_i v_i)^2} \f$;
  - per vector (::NATURAL_MAP_ERROR_SCOPE_PER_VECTOR, default):
    \f$ \|F\| / \sigma(r, \rho v) \f$;

  The default scope is the one of natural_map_error_default_scope(): per vector unless
  changed by natural_map_error_set_default_scope(). It is written in iparam[25] of every
  SolverOptions when created, and used by the errors computed without options. The tests of
  Siconos set it to per block (cmake/tests/natural_map_error_scope.c, compiled into every test
  executable, and python/conftest.py.in for the python tests): per block is the stricter test,
  used to validate the solvers; per vector measures each block against the whole vector, so
  that lightly loaded contacts do not decide the stop
  (docs/devel/NATURAL_MAP_ERROR.md#default-scope). Some solvers set the scope of their own
  options in their set_default (plasticity: per element; GenericMechanical: per block, since
  the large reactions of the joints would set a single scale; the local problems of the mixed
  NSGS: per block).

  where the scale \f$ \sigma \f$ combines a norm (::NATURAL_MAP_ERROR_NORM) of r and of
  \f$ \rho v \f$ (\f$ \max(\|\rho v\|, \|\rho v_{ref}\|) \f$ when a reference is given)
  with a reduction (::NATURAL_MAP_ERROR_REDUCTION):
  - MIXED (default): \f$ \max(s_{\min}, \|r\| + \|v\|) \f$;
  - MEAN: \f$ \sqrt{\max(s_{\min}, \|r\|) \max(s_{\min}, \|v\|)} \f$;
  - MAX: \f$ \min(\max(s_{\min}, \|r\|), \max(s_{\min}, \|v\|)) \f$, i.e. the error is the
    max of the two relative errors; absolute in the variable that vanishes at a solution.

  The safeguard is \f$ s_{\min} = \delta \max_j s_j \f$ (relative to the problem,
  ::NATURAL_MAP_ERROR_DPARAM_SAFEGUARD), or 1 (the former absolute safeguard) for
  \f$ \delta < 0 \f$. Per block it sets a floor: a block at round-off (r, v and q of the
  order of eps times the problem) has an error of about \f$ c\,\epsilon / \delta \f$, 1e-8 to
  1e-7 for the default \f$ \delta \f$, whatever the number of iterations; tolerances below
  about 1e-6 may not be reachable (docs/devel/NATURAL_MAP_ERROR.md, section 3.3).
  natural_map_error_scale() (two vectors, no blocks) keeps
  \f$ s_{\min} = 1 \f$.

  The norms of a block \f$ x = (x_N, x_T) \f$ are
  - EUCLIDEAN: \f$ \|x\|_2 \f$;
  - CONE (spectral norm of the Jordan algebra of the second-order cone):
    \f$ |x_N| + \|x_T\| \f$;
  - CONE_MU: \f$ |x_N| + \mu \|x_T\| \f$, \f$ \mu \f$ the coefficient of a cone block
    (1 for the other sets);
  - CONE_WEIGHTED: \f$ \sqrt{x_N^2 + \alpha \|x_T\|^2} \f$;

  and over a stack: the sum of the block norms (CONE, CONE_MU), the square root of the sum
  of the squares (EUCLIDEAN, CONE_WEIGHTED). The theory (scale invariance, behaviour on
  the three regions of the cone) is in docs/devel/Error_SOC_natural_map.tex; the use in
  the solvers in docs/devel/NATURAL_MAP_ERROR.md.

  The same option indices are used by all the problems (FrictionContact 2D/3D, global
  FrictionContact, Plasticity, MixedProblem, rolling, cohesive, LCP, Relay, SOCLCP):
  iparam[::NATURAL_MAP_ERROR_IPARAM_NORM], ..., dparam[::NATURAL_MAP_ERROR_DPARAM_ALPHA],
  iparam[::NATURAL_MAP_ERROR_IPARAM_RHO], dparam[::NATURAL_MAP_ERROR_DPARAM_SAFEGUARD].
*/

#include "NumericsFwd.h"  // for SolverOptions, NumericsMatrix
#include "convex_set.h"   // for ConvexSet

/** Norm used in the scale of the error */
enum NATURAL_MAP_ERROR_NORM {
  /** Euclidean norm (default: value 0 of zero-initialized options) */
  NATURAL_MAP_ERROR_NORM_EUCLIDEAN = 0,
  /** no scaling: absolute error \f$ \|F\| \f$ */
  NATURAL_MAP_ERROR_NORM_NO = 1,
  /** \f$ |x_N| + \|x_T\| \f$ */
  NATURAL_MAP_ERROR_NORM_CONE = 3,
  /** \f$ |x_N| + \mu \|x_T\| \f$ */
  NATURAL_MAP_ERROR_NORM_CONE_MU = 5,
  /** \f$ \sqrt{x_N^2 + \alpha \|x_T\|^2} \f$ */
  NATURAL_MAP_ERROR_NORM_CONE_WEIGHTED = 6
};

/** Scope of the scale (default: natural_map_error_default_scope()) */
enum NATURAL_MAP_ERROR_SCOPE {
  /** one scale per block (contact, element) */
  NATURAL_MAP_ERROR_SCOPE_PER_BLOCK = 0,
  /** one scale for the whole vector (default) */
  NATURAL_MAP_ERROR_SCOPE_PER_VECTOR = 1
};

/** Reduction of the norms of r and v into the scale (\f$ s_{\min} \f$: safeguard, see
    ::NATURAL_MAP_ERROR_DPARAM_SAFEGUARD). MIXED is the default (value 0): at a solution one of
    the two variables of each block vanishes (complementarity), so that MAX and MEAN are
    absolute in that variable and their floor is not attainable for large data
    (docs/devel/Error_SOC_natural_map.tex, "Behaviour at a Solution"). */
enum NATURAL_MAP_ERROR_REDUCTION {
  /** \f$ \max(s_{\min}, \|r\| + \|v\|) \f$ (default) */
  NATURAL_MAP_ERROR_REDUCTION_MIXED = 0,
  /** \f$ \sqrt{\max(s_{\min}, \|r\|) \max(s_{\min}, \|v\|)} \f$ */
  NATURAL_MAP_ERROR_REDUCTION_MEAN = 1,
  /** \f$ \min(\max(s_{\min}, \|r\|), \max(s_{\min}, \|v\|)) \f$: max of the two relative
      errors, a diagnostic of iterates rather than a stopping test */
  NATURAL_MAP_ERROR_REDUCTION_MAX = 2
};

/** Indices of the scaling options in SolverOptions, common to all the problems */
enum NATURAL_MAP_ERROR_OPTIONS {
  /** iparam: norm (::NATURAL_MAP_ERROR_NORM) */
  NATURAL_MAP_ERROR_IPARAM_NORM = 24,
  /** iparam: scope (::NATURAL_MAP_ERROR_SCOPE) */
  NATURAL_MAP_ERROR_IPARAM_SCOPE = 25,
  /** iparam: reduction (::NATURAL_MAP_ERROR_REDUCTION) */
  NATURAL_MAP_ERROR_IPARAM_REDUCTION = 26,
  /** dparam: weight alpha of ::NATURAL_MAP_ERROR_NORM_CONE_WEIGHTED */
  NATURAL_MAP_ERROR_DPARAM_ALPHA = 5,
  /** iparam: balance of the units of r and v (::NATURAL_MAP_ERROR_RHO) */
  NATURAL_MAP_ERROR_IPARAM_RHO = 30,
  /** dparam: safeguard delta of the scale, \f$ s_{\min} = \delta \max_j s_j \f$ with
      \f$ s_j = \|r_j\| + \rho_j \max(\|v_j\|, \|v_{ref,j}\|) \f$ the scale of block j:
      0 (zero-initialized options) gives ::NATURAL_MAP_ERROR_DEFAULT_DELTA, a negative value
     the former absolute safeguard \f$ s_{\min} = 1 \f$ (in the unit of r) */
  NATURAL_MAP_ERROR_DPARAM_SAFEGUARD = 30,
  /** dparam of the options of a local (one-block) solver: safeguard s_min of its error
      (natural_map_error_block()), set by the Gauss-Seidel solver from the scale of the whole
      problem; 0: floor sqrt(DBL_MIN) (purely relative) */
  NATURAL_MAP_ERROR_DPARAM_LOCAL_SMIN = 31,
  /** iparam of the options of a local (one-block) solver: 1 if the caller reads its residual
      (the solver then computes the error of its local problem), 0 otherwise (a solver that
     does not need the error for itself may then skip it and report -1) */
  NATURAL_MAP_ERROR_IPARAM_LOCAL_RESIDUAL = 31
};

/** Default delta of the safeguard (::NATURAL_MAP_ERROR_DPARAM_SAFEGUARD) */
#define NATURAL_MAP_ERROR_DEFAULT_DELTA 1e-8

/** Balance of the units of r and v: v is replaced by rho_i v_i in the natural map and in the
    scale, rho_i = 1/||M_ii||_F, M_ii the diagonal block of block i of the matrix that gives v
    (M for v = Mz + q, the Delassus matrix W = H^T M^{-1} H, approximated by
    H^T diag(M)^{-1} H, for the global problems). Without it, F = r - P_K(r - v) mixes the
    units of r and v and an interior block (F_i = v_i) is compared with the scale of r. */
enum NATURAL_MAP_ERROR_RHO {
  /** rho_i = 1/||M_ii||_F per block (default: value 0 of zero-initialized options) */
  NATURAL_MAP_ERROR_RHO_BLOCK = 0,
  /** rho = 1 (no balance) */
  NATURAL_MAP_ERROR_RHO_ONE = 1,
  /** rho = min_i 1/||M_ii||_F for all the blocks */
  NATURAL_MAP_ERROR_RHO_GLOBAL = 2
};

/** Scaling of the error */
typedef struct {
  /** norm (::NATURAL_MAP_ERROR_NORM) */
  int norm;
  /** scope (::NATURAL_MAP_ERROR_SCOPE) */
  int scope;
  /** reduction (::NATURAL_MAP_ERROR_REDUCTION) */
  int reduction;
  /** weight of ::NATURAL_MAP_ERROR_NORM_CONE_WEIGHTED */
  double alpha;
  /** balance of the units (::NATURAL_MAP_ERROR_RHO) */
  int rho_mode;
  /** safeguard (::NATURAL_MAP_ERROR_DPARAM_SAFEGUARD): 0 default, < 0 absolute (1) */
  double delta;
} NaturalMapErrorScaling;

/** Partial sums of an error over several stacks of sets (product of sets of different
    types), see natural_map_error_add() */
typedef struct {
  /** sum of the squared residuals (divided by the squared block scales per block) */
  double F2;
  /** accumulated norm of r (sum, or sum of squares, depending on the norm) */
  double nr;
  /** accumulated norm of v */
  double nv;
  /** accumulated norm of the reference of v (see natural_map_error_add()) */
  double nvref;
  /** max over the blocks of their scale (first pass, natural_map_error_scale_add()) */
  double smax;
} NaturalMapErrorSum;

#if defined(__cplusplus)
extern "C" {
#endif

/** Set the default scope of the errors (::NATURAL_MAP_ERROR_SCOPE): the value written in
    iparam[::NATURAL_MAP_ERROR_IPARAM_SCOPE] of the SolverOptions created afterwards
    (solver_options_create()) and the scope of the errors computed without options. The
    initial default is ::NATURAL_MAP_ERROR_SCOPE_PER_VECTOR; the tests of Siconos set
    ::NATURAL_MAP_ERROR_SCOPE_PER_BLOCK. Options that exist already are not changed.

    \param scope ::NATURAL_MAP_ERROR_SCOPE_PER_BLOCK or ::NATURAL_MAP_ERROR_SCOPE_PER_VECTOR
*/
void natural_map_error_set_default_scope(int scope);

/** Default scope of the errors (see natural_map_error_set_default_scope())

    \return the scope (::NATURAL_MAP_ERROR_SCOPE)
*/
int natural_map_error_default_scope(void);

/** Scaling read from the options (indices ::NATURAL_MAP_ERROR_OPTIONS).

    \param options solver options, may be NULL
    \param defaults scaling returned when options is NULL, with the scope replaced by
           natural_map_error_default_scope()
    \return the scaling
*/
NaturalMapErrorScaling natural_map_error_scaling(const SolverOptions* options,
                                                 NaturalMapErrorScaling defaults);

/** Norm of a stack of m blocks of dimension dim (see natural_map_error.h).

    \param norm the norm (::NATURAL_MAP_ERROR_NORM; NO gives 1)
    \param x vector of size m * dim
    \param m number of blocks
    \param dim dimension of a block
    \param mu coefficients of the blocks for ::NATURAL_MAP_ERROR_NORM_CONE_MU (may be NULL:
           1)
    \param alpha weight of ::NATURAL_MAP_ERROR_NORM_CONE_WEIGHTED
    \return the norm
*/
double natural_map_error_norm(int norm, const double* x, int m, int dim, const double* mu,
                              double alpha);

/** Scale \f$ \sigma(x, y) \geq 1 \f$ combining the norms of two stacks (see
    natural_map_error.h).

    \param norm the norm (::NATURAL_MAP_ERROR_NORM; NO gives 1)
    \param reduction the reduction (::NATURAL_MAP_ERROR_REDUCTION)
    \param x first vector, size m * dim
    \param y second vector, size m * dim
    \param m number of blocks
    \param dim dimension of a block
    \param mu coefficients of the blocks for CONE_MU (may be NULL: 1)
    \param alpha weight of CONE_WEIGHTED
    \return the safeguarded scale
*/
double natural_map_error_scale(int norm, int reduction, const double* x, const double* y,
                               int m, int dim, const double* mu, double alpha);

/** Start an error sum.

    \param[out] sum the sum to initialize
*/
void natural_map_error_init(NaturalMapErrorSum* sum);

/** First pass: add the scales of the blocks of a stack to an error sum (max over the blocks of
    \f$ \|r_i\| + \rho_i \max(\|v_i\|, \|v_{ref,i}\|) \f$), needed by the relative
    safeguard. Call it for all the stacks of a product before natural_map_error_add()
    (natural_map_error() does both passes). O(n), no projection.

    \param s the scaling
    \param K the stack of sets
    \param r primal variable
    \param v dual variable
    \param vref reference of v, may be NULL
    \param rho balance of the units per block, may be NULL
    \param[in,out] sum the error sum
*/
void natural_map_error_scale_add(const NaturalMapErrorScaling* s, const ConvexSet* K,
                                 const double* r, const double* v, const double* vref,
                                 const double* rho, NaturalMapErrorSum* sum);

/** Add the residuals of a stack of sets to an error sum.

    \param s the scaling
    \param K the stack of sets
    \param r primal variable, size K->dim * K->nblocks
    \param v dual variable (modified, multiplied by rho), same size
    \param vref reference of v, same size, may be NULL: the norm of v in the scale is
           \f$ \max(\|v\|, \|v_{ref}\|) \f$. For \f$ v = Mz + q \f$ (before the
           problem-specific terms) use \f$ |Mz| + |q| \f$ component-wise
           (natural_map_error_affine_terms()), transformed as v (rho, change of variables):
           v is computed with an absolute error of order \f$ \epsilon (|Mz| + |q|) \f$ and
           is close to 0 at a solution, so that \f$ \|v\| \f$ alone would make the
           error absolute in v.
    \param rho balance of the units per block (see ::NATURAL_MAP_ERROR_RHO): v and vref are
           multiplied by rho[i] for block i; may be NULL (rho = 1), see natural_map_error_rho()
    \param[in,out] sum the error sum
*/
void natural_map_error_add(const NaturalMapErrorScaling* s, const ConvexSet* K,
                           const double* r, const double* v, const double* vref,
                           const double* rho, NaturalMapErrorSum* sum);

/** Error from an error sum.

    \param s the scaling
    \param sum the error sum
    \return the error
*/
double natural_map_error_value(const NaturalMapErrorScaling* s, const NaturalMapErrorSum* sum);

/** Scaled error of one stack of sets: natural_map_error_init(), natural_map_error_add(),
    natural_map_error_value().

    \param s the scaling
    \param K the stack of sets
    \param r primal variable, size K->dim * K->nblocks
    \param v dual variable (modified, multiplied by rho), same size
    \param vref reference of v (see natural_map_error_add()), may be NULL
    \param rho balance of the units per block (see natural_map_error_add()), may be NULL
    \return the error
*/
double natural_map_error(const NaturalMapErrorScaling* s, const ConvexSet* K, const double* r,
                         const double* v, const double* vref, const double* rho);

/** Safeguard s_min of the local errors (natural_map_error_block()) consistent with a global
    error sum, passed by the Gauss-Seidel solvers to their local options
    (dparam[::NATURAL_MAP_ERROR_DPARAM_LOCAL_SMIN], docs/devel/NATURAL_MAP_ERROR.md section 7):
    delta max_j s_j, the safeguard of the per-block error, in both scopes (with the scale S of
    the vectors in the per-vector scope, the local errors of the lightly loaded contacts were
    tiny and the hybrid local solver accepted loose solutions: more sweeps). 0 for the absolute
    error (::NATURAL_MAP_ERROR_NORM_NO, delta < 0).

    \param s the scaling of the global error
    \param sum the error sum after natural_map_error_scale_add() and natural_map_error_add()
    \return s_min of the local errors
*/
double natural_map_error_local_smin_of_sum(const NaturalMapErrorScaling* s,
                                           const NaturalMapErrorSum* sum);

/** natural_map_error(), and the safeguard of the local errors consistent with it
    (natural_map_error_local_smin_of_sum()).

    \param[out] local_smin s_min of the local errors, may be NULL
*/
double natural_map_error_with_local_smin(const NaturalMapErrorScaling* s, const ConvexSet* K,
                                         const double* r, const double* v, const double* vref,
                                         const double* rho, double* local_smin);

/** Balance of the units per block (::NATURAL_MAP_ERROR_RHO): rho_i = 1/||M_ii||_F
    (1/|M_ii| for blocks of size 1, 1 if the block is zero), M_ii the diagonal block of
    block i, or their minimum (::NATURAL_MAP_ERROR_RHO_GLOBAL).

    \param M the matrix (v = M z + q)
    \param nblocks number of blocks
    \param dim size of the blocks if index is NULL
    \param index start of the blocks (size nblocks + 1, block i is rows index[i] ..
           index[i+1]-1), may be NULL (blocks of size dim). For a sparse-block M, the block
           rows of M must be the blocks.
    \param rho_mode ::NATURAL_MAP_ERROR_RHO
    \param[out] rho the values, size nblocks
    \return a pointer to rho, or NULL for ::NATURAL_MAP_ERROR_RHO_ONE (pass it to
            natural_map_error_add())
*/
const double* natural_map_error_rho(NumericsMatrix* M, int nblocks, int dim, const int* index,
                                    int rho_mode, double* rho);

/** Affine terms of \f$ w = Mz + q \f$: on input Mz, on output w and the reference
    \f$ |Mz| + |q| \f$ (component-wise) of the scaled error (natural_map_error_add()).

    \param n size
    \param[in,out] Mz on input \f$ Mz \f$, on output \f$ |Mz| + |q| \f$
    \param q the vector q
    \param[out] w \f$ Mz + q \f$
*/
void natural_map_error_affine_terms(int n, double* Mz, const double* q, double* w);

/** Error of one block (local problem of a Gauss-Seidel solver, docs/devel/NATURAL_MAP_ERROR.md
    section 7): \f$ \|F\| / s \f$ with \f$ F = r - P_K(r - \rho v) \f$ and
    \f$ s = \max(s_{\min}, \sigma(r, \rho v)) \f$, the norm of \f$ \rho v \f$ in the scale
   being
    \f$ \max(\|\rho v\|, \|\rho v_{ref}\|) \f$ (the scope of s is ignored: one block).

    \param s the scaling (norm, reduction, alpha)
    \param K the set: block 0 is used
    \param r primal variable of the block (size K->dim)
    \param v dual variable of the block, with the problem-specific shift (not multiplied by
   rho)
    \param vref reference of v (|W r| + |q_loc|), may be NULL
    \param rho balance of the units of the block (1/||W_ii||_F)
    \param smin safeguard (<= 0: floor sqrt(DBL_MIN))
    \return the error of the block (||F|| for the NO norm)
*/
double natural_map_error_block(const NaturalMapErrorScaling* s, const ConvexSet* K,
                               const double* r, const double* v, const double* vref,
                               double rho, double smin);

/** Terms of the error of a dense one-block problem v = W r + q (local problem of a
    Gauss-Seidel sweep, docs/devel/NATURAL_MAP_ERROR.md section 7): v, its reference
    vref = |W r| + |q| and the balance rho = 1/||W||_F (1 if W = 0). The caller then adds its
    shift to v (De Saxce, dilatancy...) and calls natural_map_error_block().
    \param n size of the block
    \param W matrix (n x n, column-major)
    \param q vector
    \param r primal variable
    \param[out] v W r + q
    \param[out] vref |W r| + |q|
    \return rho
*/
/** default scaling (Euclidean norm, per block, MIXED, alpha 1, rho per block, default
    safeguard): the one of the local errors */
#define NATURAL_MAP_ERROR_DEFAULT_SCALING                                  \
  ((NaturalMapErrorScaling){                                               \
      NATURAL_MAP_ERROR_NORM_EUCLIDEAN, NATURAL_MAP_ERROR_SCOPE_PER_BLOCK, \
      NATURAL_MAP_ERROR_REDUCTION_MIXED, 1.0, NATURAL_MAP_ERROR_RHO_BLOCK, 0.0})

double natural_map_error_local_terms(int n, const double* W, const double* q, const double* r,
                                     double* v, double* vref);

/** Stopping residual of a one-block nonsmooth Newton (docs/devel/NATURAL_MAP_ERROR.md
    section 7): the Newton's own function F (natural map or Alart-Curnier, with its own rho)
    scaled like the local error,
    \f$ \|F\| / \max(s_{\min}, \|r\| + \max(\|\rho \tilde v\|, \|\rho v_{ref}\|)) \f$,
    \f$ v_{ref} = |v - q| + |q| = |W r| + |q| \f$, \f$ \tilde v = v + shift\, e_0 \f$:
    dimensionless, about 1 at r = 0 far from the solution, no projection beyond the one of F.
    Replaces ||F|| / ||q|| (proportional to rho at r = 0, it stopped loose local solves before
    the first Newton step).
    \param n size of the block
    \param F the Newton function at r
    \param r primal variable
    \param v W r + q (without shift)
    \param q the vector of the block
    \param rho balance of F: rho[i] per component if rho_per_component, else rho[0]
    \param rho_per_component 0 or 1
    \param shift added to the first component of v in the scale (De Saxce: mu ||v_T||...)
    \param smin safeguard (<= 0: floor sqrt(DBL_MIN))
    \return the scaled residual */
double natural_map_error_newton_residual(int n, const double* F, const double* r,
                                         const double* v, const double* q, const double* rho,
                                         int rho_per_component, double shift, double smin);

/** 1 if the caller of a local solver reads its residual
    (iparam[::NATURAL_MAP_ERROR_IPARAM_LOCAL_RESIDUAL] of its options): a local solver that
    does not need the error of its problem for itself computes it only then, and reports -1
    otherwise. */
int natural_map_error_local_residual_requested(const SolverOptions* local_options);

/** Set iparam[::NATURAL_MAP_ERROR_IPARAM_LOCAL_RESIDUAL] of the options of a local solver
    (the Gauss-Seidel solvers set it when their local-solution filter reads the residual) */
void natural_map_error_request_local_residual(SolverOptions* local_options, int requested);

/** Store the s_min of the local errors of the last global evaluation in the cache of the
    options (natural_map_error_cache_begin(); no effect without an open cache): the
    global error functions store it, the Gauss-Seidel solvers read it for their local options.
*/
void natural_map_error_cache_set_local_smin(SolverOptions* options, double local_smin);

/** s_min of the local errors stored by the last global evaluation with these options
    (natural_map_error_cache_set_local_smin()), 0 if none (local errors then purely relative,
    floor sqrt(DBL_MIN)) */
double natural_map_error_cache_local_smin(const SolverOptions* options);

/** Copy the s_min of the local errors stored by the last global evaluation with options
    (natural_map_error_cache_local_smin()) to dparam[::NATURAL_MAP_ERROR_DPARAM_LOCAL_SMIN] of
    the local options: done by the Gauss-Seidel solvers at each sweep */
void natural_map_error_pass_local_smin(const SolverOptions* options,
                                       SolverOptions* local_options);

/** safeguard s_min of the error of a local problem
    (dparam[::NATURAL_MAP_ERROR_DPARAM_LOCAL_SMIN] of its options, 0 if absent) */
double natural_map_error_local_smin(const SolverOptions* local_options);

/** \name Cache of the balance rho during a solve

    rho (natural_map_error_rho(), globalFrictionContact_compute_error_rho()) depends only on
   the matrix of the problem. The drivers open a cache in their options
    (natural_map_error_cache_begin() / natural_map_error_cache_end(), nested calls allowed):
    rho is computed at the first error evaluation and reused by the following ones of the same
    driver call. Outside a driver call (solver called directly) rho is computed at each
    evaluation. The cache is keyed by the matrices and the number of blocks, so that a solver
    working on a rescaled copy of the problem gets its own values. */
/**@{*/

/** Open the cache of the error in the options (nested calls: counted).
    \param options the options of the driver call, may be NULL */
void natural_map_error_cache_begin(SolverOptions* options);

/** Close the cache opened by natural_map_error_cache_begin(); the outermost call frees it.
    \param options the options of the driver call, may be NULL */
void natural_map_error_cache_end(SolverOptions* options);

/** Free the cache whatever its state (solver_options_delete()).
    \param options the options, may be NULL */
void natural_map_error_cache_free(SolverOptions* options);

/** rho stored in the cache for the keys, or NULL.
    \param options the options (may be NULL)
    \param key1 first key (the matrix M)
    \param key2 second key (H for the global problems, NULL otherwise)
    \param nblocks number of blocks
    \param rho_mode ::NATURAL_MAP_ERROR_RHO
    \return the stored values (nblocks), or NULL if absent or no cache is open */
const double* natural_map_error_cache_lookup(const SolverOptions* options, const void* key1,
                                             const void* key2, int nblocks, int rho_mode);

/** Store rho in the cache (if one is open), replacing the previous values.
    \param options the options (may be NULL)
    \param key1 first key
    \param key2 second key
    \param nblocks number of blocks
    \param rho_mode ::NATURAL_MAP_ERROR_RHO
    \param rho the values (nblocks)
    \return the stored copy, or rho if no cache is open */
const double* natural_map_error_cache_store(SolverOptions* options, const void* key1,
                                            const void* key2, int nblocks, int rho_mode,
                                            const double* rho);

/** Reference vector of the error stored in the cache for the keys, or NULL (the global
    friction problems store H^T M^{-1} q: globalFrictionContact_compute_error_Hq_cached()).
    \param options the options (may be NULL)
    \param key1 first key (M)
    \param key2 second key (H)
    \param key3 third key (q)
    \param size size of the vector
    \return the stored vector, or NULL if absent or no cache is open */
const double* natural_map_error_cache_lookup_reference(const SolverOptions* options,
                                                       const void* key1, const void* key2,
                                                       const void* key3, int size);

/** Store the reference vector of the error in the cache (if one is open).
    \param options the options (may be NULL)
    \param key1 first key
    \param key2 second key
    \param key3 third key
    \param size size of the vector
    \param ref the vector
    \return the stored copy, or ref if no cache is open */
const double* natural_map_error_cache_store_reference(SolverOptions* options, const void* key1,
                                                      const void* key2, const void* key3,
                                                      int size, const double* ref);

/** Copy rho and the reference vector, with their keys, from the cache of from to the cache of
    to (both open), for a solver that evaluates the error of the same problem with other
    options (the IPM and its polish): the values are computed once.
    \param to the options receiving the values (no effect without an open cache)
    \param from the options holding the values (no effect without an open cache) */
void natural_map_error_cache_copy(SolverOptions* to, const SolverOptions* from);

/** natural_map_error_rho() through the cache of the options: computed once per driver call.
    \param options the options (may be NULL: no cache)
    \param M the matrix
    \param nblocks number of blocks
    \param dim size of the blocks if index is NULL
    \param index start of the blocks, may be NULL
    \param rho_mode ::NATURAL_MAP_ERROR_RHO
    \param[out] work array of size nblocks used when there is no cache
    \return rho (cache or work), or NULL for ::NATURAL_MAP_ERROR_RHO_ONE */
const double* natural_map_error_rho_cached(SolverOptions* options, NumericsMatrix* M,
                                           int nblocks, int dim, const int* index,
                                           int rho_mode, double* work);
/**@}*/

#if defined(__cplusplus)
}
#endif

#endif
