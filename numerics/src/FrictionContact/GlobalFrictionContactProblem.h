// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef GLOBALFRICTIONCONTACTPROBLEM_H
#define GLOBALFRICTIONCONTACTPROBLEM_H

/*!\file GlobalFrictionContactProblem.h
  Definition of a structure to handle global friction-contact (2D or 3D)
  problems.

  A global friction-contact problem is defined by the data
  \f$(M, H, q, b, \mu)\f$. It consists in finding a global velocity
  \f$v\in{\mathrm{I\!R}}^n\f$ and a local reaction
  \f$r\in{\mathrm{I\!R}}^m\f$ such that
  \f[
    M v = q + H r,
  \f]
  and, for each contact \f$\alpha=1,\dots,n_c\f$, the local velocity
  \f$u_\alpha = (H^T v + b)_\alpha\f$ and the local reaction
  \f$r_\alpha\f$ satisfy the Signorini--Coulomb friction conditions in
  dimension \f$d\f$ (with \f$d=2\f$ or \f$d=3\f$ and \f$m = d\,n_c\f$).

  Eliminating the global velocity yields the equivalent (reduced or local)
  friction-contact problem
  \f[
    W r + q_{\text{loc}} = u
  \f]
  where \f$W = H^T M^{-1} H\f$, \f$q_{\text{loc}} = H^T M^{-1} q + b\f$,
  and \f$C_\mu\f$ is the product of Coulomb friction cones defined by the
  friction coefficients \f$\mu\f$.
*/

#include <stdio.h>  // for NULL, FILE

#include "NumericsFwd.h"  // for GlobalFrictionContactProblem, NumericsMatrix

/**
    The structure that defines a global Friction-Contact (3D or 2D) problem.

    Given the data \f$(M, H, q, b, \mu)\f$, the unknowns are a global
    velocity \f$v\in{\mathrm{I\!R}}^n\f$ and a local reaction
    \f$r\in{\mathrm{I\!R}}^m\f$ satisfying
    \f[
      M v = q + H r,
    \f]
    together with the Signorini--Coulomb friction law between the local
    velocity \f$u = H^T v + b\f$ and the reaction \f$r\f$, contact-wise in
    dimension \f$d\f$ (\f$d=2\f$ or \f$d=3\f$, \f$m = d\,n_c\f$).

    An equivalent local formulation is obtained by eliminating \f$v\f$:
    \f[
      W r + q_{\text{loc}} = u
    \f]
    with \f$W = H^T M^{-1} H\f$ and \f$q_{\text{loc}} = H^T M^{-1} q + b\f$.
*/

struct GlobalFrictionContactProblem {
  /** dimension \f$ d=2 \f$ or \f$ d=3 \f$ of the contact space (3D or 2D ) */
  int dimension;
  /** the number of contacts \f$ n_c \f$ */
  int numberOfContacts;
  /** \f$ M \in {\mathrm{I\!R}}^{n \times n} \f$,
      a matrix with \f$ n\f$ the number of dof in the system */
  NumericsMatrix* M;
  /**  \f$ {H} \in {{\mathrm{I\!R}}}^{n \times m} \f$,
       a matrix with \f$ m = d  n_c\f$ stored in NumericsMatrix structure */
  NumericsMatrix* H;
  /** \f$ {q} \in {{\mathrm{I\!R}}}^{n} \f$ */
  double* q;
  /** norm-2 of q */
  double norm_q;
  /** \f$ {b} \in {{\mathrm{I\!R}}}^{m} \f$ */
  double* b;
  /** norm-2 of b */
  double norm_b;
  /** \f$ {\mu} \in {{\mathrm{I\!R}}}^{n_c} \f$, vector of friction
      coefficients
      (\f$ n_c = \f$ numberOfContacts) */
  double* mu;

  /** \f$ M^{-1} \in {\mathrm{I\!R}}^{n \times n} \f$ */
  NumericsMatrix* M_inverse;

  /** name of the problem **/
  char* name;

  /** opaque environment, solver specific */
  void* env;
};

#if defined(__cplusplus)
extern "C" {
#endif

/**
   creates an empty GlobalFrictionContactProblem

   \return a pointer to a GlobalFrictionContactProblem
*/
GlobalFrictionContactProblem* globalFrictionContactProblem_new(void);

/** displays the problem onto screen
 *
 *  \param[in] problem to be displayed
 */
void globalFrictionContactProblem_display(GlobalFrictionContactProblem* problem);

/**
   Saves problem struct into a file.

   \param[in] problem structure
   \param[in] file file descriptor
   \return file status (1 if everything has worked properly)
*/
int globalFrictionContactProblem_printInFile(GlobalFrictionContactProblem* problem,
                                             FILE* file);

/**
   Saves problem struct into a file.

   \param[in] problem structure
   \param[in] filename name of the input file
   \return file status (1 if everything has worked properly)
*/
int globalFrictionContactProblem_printInFilename(GlobalFrictionContactProblem* problem,
                                                 const char* filename);

/** read a GlobalFrictionContactProblem from a file descriptor
 *
 *  \param file descriptor
 *  \return problem the problem to read
 */
GlobalFrictionContactProblem* globalFrictionContact_newFromFile(FILE* file);

/** read a GlobalFrictionContactProblem from a file (.dat or hdf5 if fclib is
 *  on) from its filename
 *
 *  \param filename the name of the input file
 *  \return problem the problem to read
 */
GlobalFrictionContactProblem* globalFrictionContact_new_from_filename(const char* filename);

/**
   Release memory for the problem structure

   \param[inout] problem global-Friction problem structure to be freed
*/
void globalFrictionContactProblem_free(GlobalFrictionContactProblem* problem);

GlobalFrictionContactProblem* globalFrictionContact_copy(
    GlobalFrictionContactProblem* problem);

/** Compute the global velocity given the reaction
 *
 *  \param[in] problem to be considered
 *  \param[in] reaction the reaction, can be null if there is no contacts
 *  \param[out] globalVelocity the global velocity computed by inverting the
 *  system.
 */
int globalFrictionContact_computeGlobalVelocity(GlobalFrictionContactProblem* problem,
                                                double* reaction, double* globalVelocity);

/** Compute per-contact rho values from a diagonal approximation of the
 *  reduced friction-contact problem.
 *
 *  The reduced matrix \f$W = H^T M^{-1} H\f$ is approximated by
 *  \f$W_{\mathrm{diag}} = H^T D^{-1} H\f$ where \f$D\f$ is the diagonal of
 *  the global mass matrix \f$M\f$.  For each contact the diagonal block of
 *  this approximation is formed and the NSN rho parameter is derived from it
 *  (reciprocal of the diagonal entries in 2D, split-spectral-norm estimate
 *  in 3D).
 *
 *  \param[in] problem the global friction-contact problem
 *  \param[out] rho vector of rho values, size \c problem->dimension *
 *              problem->numberOfContacts
 *  \return 0 on success, a numerics error code otherwise
 */
int globalFrictionContact_compute_rho_from_diagonal_approximation(
    GlobalFrictionContactProblem* problem, double* rho);

/** Largest diagonal block of M for which
 *  globalFrictionContact_compute_rho_from_diagonal_blocks() inverts M exactly (rigid bodies:
 *  blocks of size 6) */
#define GLOBAL_FRICTION_RHO_MAX_BLOCK 64

/** rho of the contacts from the exact diagonal blocks of the Delassus matrix when M is block
 *  diagonal with blocks of size at most ::GLOBAL_FRICTION_RHO_MAX_BLOCK (rigid bodies):
 *  \f$W_{cc} = H_c^T M^{-1} H_c\f$ with the dense inverse of each block of M, then the same
 *  rule as globalFrictionContact_compute_rho_from_diagonal_approximation(), which is used
 *  otherwise (FEM: M connected, or not NM_SPARSE).
 *
 *  \param[in] problem the global friction-contact problem
 *  \param[out] rho vector of rho values, size \c problem->dimension *
 *              problem->numberOfContacts
 *  \param[out] exact 1 if the blocks are exact, 0 for the diagonal approximation
 *  \return 0 on success, a numerics error code otherwise
 */
int globalFrictionContact_compute_rho_from_diagonal_blocks(
    GlobalFrictionContactProblem* problem, double* rho, int* exact);

/** Factor applied by the global NSN solvers (GFC2D_NSN_AC, GFC3D_NSN_AC) to the rho of
 *  globalFrictionContact_compute_rho_from_diagonal_approximation() with their default rho
 *  strategy (SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_SPLIT_SPECTRAL_NORM). For a
 *  symmetric positive definite M, (M^{-1})_{ii} >= 1/M_{ii}: the approximation underestimates
 *  W_ii and overestimates rho, by 2 to 13 on the elastic LMA benchmark (exact for a diagonal
 *  M). Too large a rho makes the Newton iteration fail without line search, while rho between
 *  0.01/W_ii and 1/W_ii works (docs/devel/GLOBAL_FRICTION_CONTACT.md#nsn-fem-profile). Not
 * applied when the blocks are exact (globalFrictionContact_compute_rho_from_diagonal_blocks(),
 * block-diagonal M): there it made rho 20 times too small for rigid bodies (FCLIB Spheres: 8
 * of 20 solved instead of 16, docs/devel/GLOBAL_FRICTION_CONTACT.md#nsn-ac-rigid). */
#define GLOBAL_FRICTION_NSN_RHO_DIAGONAL_FACTOR 0.05

/** Balance of the units of the scaled natural-map error of a global friction-contact
 *  problem (natural_map_error.h, ::NATURAL_MAP_ERROR_RHO): per contact c,
 *  \f$\rho_c = 1/\|W_{cc}\|_F\f$ with \f$W \approx H^T \mathrm{diag}(M)^{-1} H\f$ the
 *  approximated Delassus matrix (as in
 *  globalFrictionContact_compute_rho_from_diagonal_approximation()), 1 if the block is zero,
 *  or the minimum over the contacts (::NATURAL_MAP_ERROR_RHO_GLOBAL).
 *
 *  \param[in] problem the global friction-contact problem
 *  \param[in] rho_mode ::NATURAL_MAP_ERROR_RHO
 *  \param[out] rho values per contact, size problem->numberOfContacts
 *  \return rho, or NULL for ::NATURAL_MAP_ERROR_RHO_ONE or on failure (then rho = 1)
 */
const double* globalFrictionContact_compute_error_rho(GlobalFrictionContactProblem* problem,
                                                      int rho_mode, double* rho);

/** globalFrictionContact_compute_error_rho() through the cache of the options
 *  (natural_map_error_cache_begin()): computed once per driver call.
 *
 *  \param[in,out] options the options (may be NULL: no cache)
 *  \param[in] problem the global friction-contact problem
 *  \param[in] rho_mode ::NATURAL_MAP_ERROR_RHO
 *  \param[out] work array of size problem->numberOfContacts used when there is no cache
 *  \return rho, or NULL for ::NATURAL_MAP_ERROR_RHO_ONE or on failure (then rho = 1)
 */
const double* globalFrictionContact_compute_error_rho_cached(
    SolverOptions* options, GlobalFrictionContactProblem* problem, int rho_mode, double* work);

/** H^T M^{-1} q, the part of the local velocity u = H^T v + b due to the external forces
 *  (v = M^{-1}(q + H r)): with it, the reference of the scaled error of the global problem is
 *  that of the reduced problem u = W r + q_W (W = H^T M^{-1} H, q_W = H^T M^{-1} q + b),
 *
 *    u_ref = |H^T v - H^T M^{-1} q| + |H^T M^{-1} q + b|  (= |W r| + |q_W| at equilibrium),
 *
 *  so that the global and the reduced errors of the same solution coincide. M^{-1} from
 *  problem->M_inverse if given, otherwise one sparse LU of a copy of M.
 *
 *  \param[in] problem the global friction-contact problem
 *  \param[out] Hq H^T M^{-1} q (size H->size1)
 *  \return 0 on success, nonzero if M cannot be solved (singular, non finite result)
 */
int globalFrictionContact_compute_error_Hq(GlobalFrictionContactProblem* problem, double* Hq);

/** globalFrictionContact_compute_error_Hq() through the cache of the options
 *  (natural_map_error_cache_begin()): one solve with M per driver call. The cache is keyed by
 *  the addresses of M, H and q.
 *
 *  \param[in,out] options the options (may be NULL: no cache)
 *  \param[in] problem the global friction-contact problem
 *  \param[out] work array of size H->size1, used when there is no cache
 *  \return H^T M^{-1} q, or NULL on failure (then the error uses |H^T v| + |b|)
 */
const double* globalFrictionContact_compute_error_Hq_cached(
    SolverOptions* options, GlobalFrictionContactProblem* problem, double* work);

/** Reduce the global friction-contact problem to a local FrictionContactProblem.
 *
 *  This eliminates the global velocity by computing the reduced matrix and
 *  vector of the equivalent local problem: W = H^T M^{-1} H, q = H^T M^{-1} q + b.
 *
 *  - NM_DENSE M: LU of a copy of M, solves with the columns of H.
 *  - NM_SPARSE_BLOCK M: blockwise inverse of the diagonal blocks.
 *  - NM_SPARSE M: the given problem->M_inverse if any; otherwise, if M is block diagonal
 *    with contiguous blocks of at most 64 dofs (NM_is_small_diagonal_block_matrix: rigid
 *    bodies), the blockwise inverse; otherwise (FEM) one sparse LU of a copy of M and m solves
 *    with the columns of H, W being formed by batches of columns without storing M^{-1} or
 *    M^{-1} H (exact zeros of W outside the diagonal contact blocks are dropped). This W is
 *    returned NM_DENSE when at least half of its entries are nonzero (an elastic body), else
 *    NM_SPARSE.
 *
 *  The problem is not modified.
 *  \return the reduced problem, or NULL if M could not be inverted or factorized
 */
FrictionContactProblem* globalFrictionContact_reduce_to_FrictionContact(
    GlobalFrictionContactProblem* problem);

/** Factorization of M kept by globalFrictionContact_reduce_to_FrictionContact_with_factors()
 *  (opaque): sparse Cholesky of M, or LU of a sparse copy of M. */
typedef struct GlobalFrictionContactFactors GlobalFrictionContactFactors;

/** globalFrictionContact_reduce_to_FrictionContact() that also returns the factorization of M
 *  it computed, to be reused by globalFrictionContact_computeGlobalVelocity_with_factors().
 *
 *  For an NM_SPARSE M that is not made of small diagonal blocks, W is computed by a sparse
 *  Cholesky factorization P M P^T = L L^T when M is symmetric (to 1e-12 relative) and
 *  positive definite: W = Y^T Y with Y = L^{-1} P H, one sparse triangular solve with a
 *  sparse right-hand side per column of H. Otherwise by a sparse LU of M and m solves.
 *
 *  \param[in] problem the global problem (not modified)
 *  \param[out] factors the factorization of M, or NULL when none was computed (other
 *              storages, block-diagonal M, given M_inverse); may be NULL. To be freed with
 *              globalFrictionContact_factors_free().
 *  \return the reduced problem, or NULL on failure
 */
FrictionContactProblem* globalFrictionContact_reduce_to_FrictionContact_with_factors(
    GlobalFrictionContactProblem* problem, GlobalFrictionContactFactors** factors);

/** globalFrictionContact_computeGlobalVelocity() with the factorization of M of the
 *  reduction: v = M^{-1}(q + H r) without a new factorization of M.
 *
 *  \param[in] problem the global problem
 *  \param[in] factors from globalFrictionContact_reduce_to_FrictionContact_with_factors();
 *             if NULL, globalFrictionContact_computeGlobalVelocity() is called
 *  \param[in] reaction the reaction r
 *  \param[out] globalVelocity the global velocity v
 *  \return 0 on success
 */
int globalFrictionContact_computeGlobalVelocity_with_factors(
    GlobalFrictionContactProblem* problem, GlobalFrictionContactFactors* factors,
    double* reaction, double* globalVelocity);

/** Free the factorization returned by
 *  globalFrictionContact_reduce_to_FrictionContact_with_factors() (NULL accepted). */
void globalFrictionContact_factors_free(GlobalFrictionContactFactors* factors);

/* Backward compatibility function name (deprecated) */
FrictionContactProblem* globalFrictionContact_reformulation_FrictionContact(
    GlobalFrictionContactProblem* problem);
#if defined(__cplusplus)
}
#endif
#endif
