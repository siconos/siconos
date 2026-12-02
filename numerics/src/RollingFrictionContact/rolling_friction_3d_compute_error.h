// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef rolling_friction_3d_compute_error_H
#define rolling_friction_3d_compute_error_H

/*!\file rolling_friction_3d_compute_error.h
  \brief functions related to error computation for friction-contact problems

*/

#include "NumericsFwd.h"  // for RollingFrictionContactProblem, SolverOptions

#if defined(__cplusplus)
extern "C" {
#endif

/**
   Error computation (using the normal map residual) for friction-contact 3D problem

   \param problem the structure which defines the friction-contact problem
   \param z vector
   \param w vector
   \param tolerance value for error computation
   \param options
   \param norm unused (former normalization; the error is the scaled natural-map error of
   natural_map_error.h)
   \param[in,out] error value
   \return 0 if ok
*/
/** Modified local velocity of the rolling friction-contact 3D problem, the dual variable of
    its natural map: u_mod = u + (mu ||u_T|| + mu_r ||u_R||) e_N for each contact (stride 5).
    Used by rolling_friction_3d_compute_error and by the rolling-friction blocks of
    mixedProblem_compute_error.
    \param nc number of contacts
    \param u local velocities (5 nc)
    \param mu friction coefficients
    \param mur rolling friction coefficients
    \param[out] u_modified modified velocities (5 nc, may be u)
 */
void rolling_friction_3d_compute_modified_local_velocity(int nc, const double* u,
                                                         const double* mu, const double* mur,
                                                         double* u_modified);

int rolling_friction_3d_compute_error(RollingFrictionContactProblem* problem, double* z,
                                      double* w, double tolerance, SolverOptions* options,
                                      double norm, double* error);

/**
   Error computation (using the normal map residual) for one friction-contact 3D problem

   \param r the reaction force
   \param u the local velocity
   \param mu coeficient of friction
   \param worktmp work vector
   \param[in,out] error value
 */
/** Error of the one-contact problem v = W r + q of a Gauss-Seidel sweep: the global error
    (rolling_friction_3d_compute_error()) restricted to the contact, v shifted by
    (mu ||v_T|| + mu_r ||v_R||) e_N, rho = 1/||W||_F, reference |W r| + |q|, default scaling
    (docs/devel/NATURAL_MAP_ERROR.md section 7).
    \param W local matrix (5x5, column-major)
    \param q local vector
    \param mu friction coefficient
    \param mu_r rolling friction coefficient
    \param r reaction
    \param smin safeguard of the scale (0: purely relative)
    \return the error */
double rolling_friction_3d_local_error(const double W[25], const double q[5], double mu,
                                       double mu_r, const double r[5], double smin);

void rolling_friction_3d_unitary_compute_and_add_error(double r[5], double u[5], double mu,
                                                       double mur, double* error,
                                                       double* worktmp);

#if defined(__cplusplus)
}
#endif

#endif
