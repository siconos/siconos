// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef global_rolling_friction_3d_compute_error_H
#define global_rolling_friction_3d_compute_error_H

/*!\file global_rolling_friction_3d_compute_error.h
  \brief functions related to error computation for rolling friction-contact problems

*/

#include "NumericsFwd.h"  // for GlobalRollingFrictionContactProblem, SolverOptions

#if defined(__cplusplus)
extern "C" {
#endif

/** Error of a global rolling friction-contact 3D problem, as gfc3d_compute_error
    (docs/devel/NATURAL_MAP_ERROR.md): relative primal residual |-Mv + Hr + q| /
    max(|Mv|, |Hr|, |q|) plus the scaled natural-map error on the rolling cones, with
    u = H^T v + b recomputed, the reference of the reduced problem
    |H^T v - H^T M^{-1} q| + |H^T M^{-1} q + b| and rho_c = 1 / ||H_c^T diag(M)^{-1} H_c||_F
    (scaling options iparam[NATURAL_MAP_ERROR_IPARAM_*]); at equilibrium, the error of the
    reduced problem (rolling_friction_3d_compute_error) when M is diagonal. Before 2026-12-11:
    primal + dual + absolute complementarity / max(|r|, |u|).
    \param problem the global rolling friction-contact problem
    \param reaction r (size 5 n_c)
    \param[out] velocity u = H^T v + b (size 5 n_c)
    \param globalVelocity v
    \param tolerance tolerance of the test
    \param options options (scaling of the error, cache of rho and H^T M^{-1} q), may be NULL
    \param[out] error the error
    \param problemIsNotConvex 1: De Saxce velocity (the rolling friction problem), 0: the
           convex problem of the cone (no shift)
    \return 1 if error > tolerance, 0 otherwise
 */
int global_rolling_friction_3d_compute_error(GlobalRollingFrictionContactProblem* problem,
                                             double* reaction, double* velocity,
                                             double* globalVelocity, double tolerance,
                                             SolverOptions* options, double* error,
                                             int problemIsNotConvex);

/** Error computation (using the normal map residual) for one rolling friction-contact 3D
   problem \param r the reaction force \param u the local velocity \param mu coeficient of
   friction \param mur coeficient of rolling \param worktmp work vector \param[in,out] error
   value
 */
void global_rolling_friction_3d_unitary_compute_and_add_error(double* r, double* u, double mu,
                                                              double mur, double* error,
                                                              double* worktmp,
                                                              int problemIsNotConvex);

#if defined(__cplusplus)
}
#endif

#endif
