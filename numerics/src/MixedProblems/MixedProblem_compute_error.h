// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef MIXEDPROBLEM_COMPUTE_ERROR_H
#define MIXEDPROBLEM_COMPUTE_ERROR_H

/*!\file MixedProblem_compute_error.h
 * \brief Error of a MixedProblem: the scaled natural-map error (natural_map_error.h) on the
 * product of the sets of the blocks, built from the functions of the single-model errors
 * (fc2d / fc3d / rolling friction / plasticity_2d compute_error).
 */

#include "MixedProblem.h"
#include "NumericsFwd.h"  // for SolverOptions

#if defined(__cplusplus) && !defined(BUILD_AS_CPP)
extern "C" {
#endif

/**
 * Full error of a MixedProblem: w = M z + q is computed, then the scaled natural-map error
 * (natural_map_error.h) on the product of the sets of the blocks,
 *   F_e = r_e - P_{K_e}(r_e - v_e),  v_e = w_e + correction_e,
 * with the conventions of the single-model errors, whose functions build each block:
 * - friction 2D / 3D: cone K_mu, De Saxce term mu |w_T|
 *   (fc2d_compute_modified_local_velocity, fc3d_compute_modified_local_velocity);
 * - rolling friction 2D / 3D: rolling cone, mu |w_T| + mu_r |w_R|
 *   (rolling_friction_2d/3d_compute_modified_local_velocity);
 * - Drucker-Prager: cone K_eta, dilatancy theta |w_T|, r_e = z_e + c/eta e_N with a cohesion c
 *   (plasticity_2d_DruckerPrager_modified_variables);
 * - Von Mises: cylinder R x B(0, sqrt(2/3) sigma_y) in plane strain, ball B(0, sigma_y) in
 *   the scaled variables in plane stress, no correction (plasticity_2d_vonMises_convex_set).
 *
 * The plasticity blocks in Cartesian coordinates / plane stress are measured in the variables
 * of the solvers (y_e = T^{-1} z_e, w_y = T^T w_e, reference |T^T Mz| + |T^T q|,
 * rho_e = 1/||T^T M_ee T||_F, plasticity_2d_compute_error_rho_element): on one plasticity
 * block the error is that of plasticity_2d_compute_error. The scales of all the blocks share
 * one safeguard (two passes, natural_map_error_scale_add then natural_map_error_add). The
 * scaling is read from iparam[NATURAL_MAP_ERROR_IPARAM_NORM/SCOPE/REDUCTION/RHO] (aliases
 * SICONOS_MIXED_IPARAM_SCALING_*) and dparam[NATURAL_MAP_ERROR_DPARAM_ALPHA]; default
 * (options NULL or the defaults of SICONOS_MIXED_NSGS / SICONOS_MIXED_NSN): Euclidean norm,
 * per block, MIXED reduction, rho_e = 1/||M_ee||_F, relative safeguard, as
 * fc3d_compute_error.
 *
 * \param[in] problem the MixedProblem
 * \param[in] z the solution vector
 * \param[out] w w = M z + q
 * \param[in] tolerance error tolerance
 * \param[in] options solver options (scaling of the error), may be NULL
 * \param[out] error the computed error
 * \return 0 if error <= tolerance, 1 otherwise (or a numerics error code)
 */
int mixedProblem_compute_error(MixedProblem* problem, double* z, double* w, double tolerance,
                               SolverOptions* options, double* error);

#if defined(__cplusplus) && !defined(BUILD_AS_CPP)
}
#endif

#endif /* MIXEDPROBLEM_COMPUTE_ERROR_H */
