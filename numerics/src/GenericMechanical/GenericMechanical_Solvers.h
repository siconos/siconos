// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef GENERICMECHANICALSOLVERS_H
#define GENERICMECHANICALSOLVERS_H

/*!\file GenericMechanical_Solvers.h
  \brief Solvers for GenericMechanical problems.

  A GenericMechanical problem is a mixed non-smooth mechanical problem composed
  of several coupled sub-problems (equalities, Linear Complementarity Problems,
  Relay problems, 2D or 3D Friction-Contact problems, ...). The global matrix M
  is a block matrix whose diagonal blocks correspond to the local sub-problems.

  The main solver implemented here is a Non-Smooth Gauss-Seidel (NSGS) method:
  each block is solved sequentially while the values of the other blocks are
  fixed to their current iterate. Several variants are also provided for
  handling equality constraints (reduction, assembly, or MLCP reformulation).

  See \ref GenericMechanical_cst.h for the list of available solver ids and
  option parameters.

*/

#include "NumericsFwd.h"

#if defined(__cplusplus)
extern "C" {
#endif

/** General driver for GenericMechanical problems.
 *
 *  \param[in]     problem  the GenericMechanical problem to solve
 *  \param[in,out] reaction global reaction vector of size problem->globalSize
 *                          (input: initial guess, output: solution)
 *  \param[in,out] velocity global velocity vector of size problem->globalSize
 *                          (output: M*reaction + q)
 *  \param[in,out] options  solver options; must have been created for
 *                          SICONOS_GENERIC_MECHANICAL_NSGS and initialized with
 *                          gmp_set_default() or solver_options_create()
 *  \return 0 if successful, non-zero otherwise
 *
 *  The behavior is controlled by
 *  options->iparam[SICONOS_GENERIC_MECHANICAL_IPARAM_ISREDUCED]:
 *  - SICONOS_GENERIC_MECHANICAL_GS_ON_ALLBLOCKS: standard NSGS on all blocks
 *  - SICONOS_GENERIC_MECHANICAL_SUBSTITUTE_EQUALITIES: eliminate equality blocks
 *    before NSGS
 *  - SICONOS_GENERIC_MECHANICAL_ASSEMBLE_EQUALITIES: assemble all equality
 *    blocks into a single block before NSGS
 *  - SICONOS_GENERIC_MECHANICAL_MLCP_LIKE: reformulate as an MLCP (no FC3D)
 */
int gmp_driver(GenericMechanicalProblem* problem, double* reaction, double* velocity,
               SolverOptions* options);

/** \addtogroup SetSolverOptions
 * @{ */

/** Set default solver options for a GenericMechanical problem.
 *
 *  This fills \a options with default tolerances, iteration counts and default
 *  internal solvers for the four possible local problem types (LCP, FC3D,
 *  Relay, FC2D): tolerance 1e-6 (1e-4 before 2026-12-12), at most 1000 sweeps, no
 *  relaxation, natural-map error per block (gmp_compute_error). The error is relative to the
 *  reactions of each step: at an impact, where the joint reactions are much larger, a looser
 *  tolerance lets the joints drift enough to change the trajectory of sensitive systems
 *  (docs/devel/NATURAL_MAP_ERROR_DEFAULT_SCOPE_PLAN.md).
 *
 *  \param[in,out] options the SolverOptions structure to initialize
 */
void gmp_set_default(SolverOptions* options);

/** @} */

/** Allocate working memory if not already present.
 *
 *  This function allocates options->dWork only if it is currently NULL.
 *
 *  \param[in]     problem the GenericMechanical problem
 *  \param[in,out] options the solver options
 *  \return 0 if memory was already allocated, 1 if it has been allocated
 */
int gmp_working_memory_alloc(GenericMechanicalProblem* problem, SolverOptions* options);

/** Compute the global residual of a GenericMechanical problem.
 *
 *  The local right-hand sides are updated with the current \a reaction iterate and the
 *  velocity M reaction + q is computed. The error is the scaled natural-map error of the
 *  whole problem (natural_map_error.h, docs/devel/NATURAL_MAP_ERROR.md) on the product of the
 *  sets of its blocks: equality (free set, F = rho v), LCP (orthant), relay (box) per
 *  component, FC3D / FC2D (second-order cone, De Saxce velocity) per contact; rho per element
 *  (1/|M_ii|, 1/||M_cc||_F), reference |M r| + |q|, one safeguard for the problem, scaling
 *  options iparam[NATURAL_MAP_ERROR_IPARAM_*], per block by default (gmp_set_default, also
 *  without options), unlike the per-vector default of the other problems. Before 2026-12-11:
 * the max over the blocks of their former errors (FC3D / FC2D: absolute natural map / (1 +
 * ||q_local||)). An iterate with a NaN gives the error 10.
 *
 *  \param[in]  problem  the GenericMechanical problem
 *  \param[in]  reaction current global reaction iterate
 *  \param[out] velocity global velocity vector, M*reaction + q
 *  \param[in]  tolerance      requested tolerance
 *  \param[in]  options  solver options
 *  \param[out] error      the error
 *  \return 0 if error <= tolerance, 1 otherwise
 */
int gmp_compute_error(const GenericMechanicalProblem* problem, const double* reaction,
                      double* velocity, double tolerance, SolverOptions* options,
                      double* error);

/** Return the size (number of doubles) needed for options->dWork.
 *
 *  \param[in] problem the GenericMechanical problem
 *  \param[in] options the solver options
 *  \return the required size of the double working array
 */
int gmp_get_number_of_doubles(GenericMechanicalProblem* problem, SolverOptions* options);

/** Non-Smooth Gauss-Seidel iteration for a GenericMechanical problem.
 *
 *  Sequentially solve each local sub-problem while freezing the other blocks.
 *  The local right-hand side is built from the global q and the off-diagonal
 *  block row product M_offdiag * reaction.
 *
 *  \param[in]     problem      the GenericMechanical problem
 *  \param[in,out] reaction  global reaction vector (initial guess / solution)
 *  \param[in,out] velocity  global velocity vector
 *  \param[out]    info      0 if convergence, non-zero otherwise
 *  \param[in,out] options   solver options
 */
void gmp_gauss_seidel(GenericMechanicalProblem* problem, double* reaction, double* velocity,
                      int* info, SolverOptions* options);

#if defined(__cplusplus)
}
#endif

#endif
