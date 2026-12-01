// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef COHESIVE_FRICTION_3D_COMPUTE_ERROR_H
#define COHESIVE_FRICTION_3D_COMPUTE_ERROR_H

/*!\file cohesive_friction_3d_compute_error.h
  \brief Error computation functions for cohesive friction-contact 3D problems

  This file provides functions for computing the error/residual in cohesive
  friction-contact problems, similar to fc3d_compute_error.h for standard
  friction-contact problems.
*/

#include "CohesiveFrictionContactProblem.h"
#include "SolverOptions.h"

#if defined(__cplusplus)
extern "C" {
#endif

/**
 * Error computation for a cohesive friction-contact 3D problem
 *
 * Computes the residual using the normal map formulation:
 * error = ||r - P_C(r - u)|| where P_C is projection on friction cone
 *
 * \param[in] problem the cohesive friction-contact problem
 * \param[in] reaction the reaction vector r
 * \param[in] velocity the velocity vector u
 * \param[in] tolerance tolerance for convergence check
 * \param[in] norm normalization factor (typically norm of q)
 * \param[out] error the computed error value
 * \return 0 if error <= tolerance (converged), 1 otherwise
 */
int cohesive_friction_3d_compute_error(CohesiveFrictionContactProblem* problem,
                                       double* reaction, double* velocity, double tolerance,
                                       SolverOptions* options, double norm, double* error);

/**
 * Unitary error computation for a single cohesive friction-contact
 *
 * Computes the error contribution from a single contact using
 * the normal map residual formulation.
 *
 * \param[in] r the local reaction (size 3)
 * \param[in] u the local velocity (size 3)
 * \param[in] mu the friction coefficient
 * \param[in,out] error accumulator for error sum of squares
 * \param[out] worktmp work vector (size 3)
 */
/** Error of the one-point problem v = W r + q of a cohesive point in a Gauss-Seidel sweep
    (W includes the compliance when applied): the global error
    (cohesive_friction_3d_compute_error()) restricted to the point, i.e. the tangential part
    r_T - P_B(r_T - rho v_T), B the disk of radius c_t, rho = 1/||W||_F, reference
    |W r| + |q|, default scaling (docs/devel/NATURAL_MAP_ERROR.md section 7).
    \param W local matrix (3x3, column-major)
    \param q local vector
    \param c_t tangential cohesion (radius of the disk)
    \param r reaction
    \param smin safeguard of the scale (0: purely relative)
    \return the error */
double cohesive_friction_3d_cohesive_point_local_error(const double W[9], const double q[3],
                                                       double c_t, const double r[3],
                                                       double smin);

void cohesive_friction_3d_unitary_compute_and_add_error(double r[3], double u[3], double mu,
                                                        double* error, double worktmp[3]);

/**
 * Compute dual cone error for a single cohesive friction-contact
 *
 * Uses the dual cone formulation for error computation.
 *
 * \param[in] r the local reaction (size 3)
 * \param[in] u the local velocity (size 3)
 * \param[in] mu the friction coefficient
 * \param[in,out] error accumulator for error sum of squares
 * \param[out] worktmp work vector (size 3)
 */
void cohesive_friction_3d_unitary_compute_dual_and_add_error(double r[3], double u[3],
                                                             double mu, double* error,
                                                             double worktmp[3]);

#if defined(__cplusplus)
}
#endif

#endif /* COHESIVE_FRICTION_3D_COMPUTE_ERROR_H */
