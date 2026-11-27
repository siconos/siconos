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

  For a stack of sets \f$ K \f$ (convex_set.h), \f$ r \f$ the primal variable
  (reaction, stress...) and \f$ v \f$ the dual variable (modified velocity, strain
  rate..., already multiplied by \f$ \rho \f$), the residual is the natural map
  \f$ F = r - P_K(r - v) \f$ and the error is
  - no scaling: \f$ \|F\| \f$;
  - per block (::NATURAL_MAP_ERROR_SCOPE_PER_BLOCK):
    \f$ \sqrt{\sum_i \|F_i\|^2 / \sigma(r_i, v_i)^2} \f$;
  - per vector (::NATURAL_MAP_ERROR_SCOPE_PER_VECTOR): \f$ \|F\| / \sigma(r, v) \f$;

  where the scale \f$ \sigma \f$ combines a norm (::NATURAL_MAP_ERROR_NORM) of r and of v
  with a reduction (::NATURAL_MAP_ERROR_REDUCTION):
  - MAX: \f$ \min(\max(1, \|r\|), \max(1, \|v\|)) \f$, i.e. the error is the max of the
    two relative errors \f$ \|F\|/\max(1,\|r\|) \f$ and \f$ \|F\|/\max(1,\|v\|) \f$;
  - MEAN: \f$ \sqrt{\max(1, \|r\|) \max(1, \|v\|)} \f$;
  - MIXED: \f$ \max(1, \|r\| + \|v\|) \f$.

  When a reference \f$ v_{ref} \f$ of v is given, \f$ \|v\| \f$ is replaced by
  \f$ \max(\|v\|, \|v_{ref}\|) \f$. For \f$ v = Mz + q \f$ the reference is
  \f$ |Mz| + |q| \f$: v is computed with an absolute error of order
  \f$ \epsilon (|Mz| + |q|) \f$ and tends to 0 at a solution, so that without the
  reference the error would be absolute in v (not reachable for large or ill-conditioned
  data). All the compute_error functions of numerics pass it.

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
  FrictionContact, Plasticity, MixedProblem): iparam[::NATURAL_MAP_ERROR_IPARAM_NORM],
  ..., dparam[::NATURAL_MAP_ERROR_DPARAM_ALPHA].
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

/** Scope of the scale */
enum NATURAL_MAP_ERROR_SCOPE {
  /** one scale per block (contact, element) */
  NATURAL_MAP_ERROR_SCOPE_PER_BLOCK = 0,
  /** one scale for the whole vector */
  NATURAL_MAP_ERROR_SCOPE_PER_VECTOR = 1
};

/** Reduction of the norms of r and v into the scale */
enum NATURAL_MAP_ERROR_REDUCTION {
  /** \f$ \min(\max(1, \|r\|), \max(1, \|v\|)) \f$ */
  NATURAL_MAP_ERROR_REDUCTION_MAX = 0,
  /** \f$ \sqrt{\max(1, \|r\|) \max(1, \|v\|)} \f$ */
  NATURAL_MAP_ERROR_REDUCTION_MEAN = 1,
  /** \f$ \max(1, \|r\| + \|v\|) \f$ */
  NATURAL_MAP_ERROR_REDUCTION_MIXED = 2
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
  NATURAL_MAP_ERROR_IPARAM_RHO = 30
};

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
} NaturalMapErrorSum;

#if defined(__cplusplus)
extern "C" {
#endif

/** Scaling read from the options (indices ::NATURAL_MAP_ERROR_OPTIONS).

    \param options solver options, may be NULL
    \param defaults scaling returned when options is NULL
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
           is close to 0 at a solution, so that \f$ \max(1, \|v\|) \f$ alone would make
           the error absolute in v.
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
const double* natural_map_error_rho(NumericsMatrix* M, int nblocks, int dim,
                                    const unsigned int* index, int rho_mode, double* rho);

/** Affine terms of \f$ w = Mz + q \f$: on input Mz, on output w and the reference
    \f$ |Mz| + |q| \f$ (component-wise) of the scaled error (natural_map_error_add()).

    \param n size
    \param[in,out] Mz on input \f$ Mz \f$, on output \f$ |Mz| + |q| \f$
    \param q the vector q
    \param[out] w \f$ Mz + q \f$
*/
void natural_map_error_affine_terms(int n, double* Mz, const double* q, double* w);

#if defined(__cplusplus)
}
#endif

#endif
