// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef fc2d_compute_error_H
#define fc2d_compute_error_H

/*!\file fc2d_compute_error.h
  \brief functions related to error computation for friction-contact problems

*/

#include "NumericsFwd.h"    // for FrictionContactProblem
#include "SolverOptions.h"  // for SolverOptions
#if defined(__cplusplus)
extern "C" {
#endif

void fc2d_unitary_compute_and_add_error(const double* restrict r, const double* restrict u,
                                        double mu, double* restrict error, double* worktmp);

/** Build the modified local velocity used by the 2D natural map.

    For each contact i:
    \f$ u^{mod}_{N,i} = u_{N,i} + \mu_i |u_{T,i}| \f$
    \f$ u^{mod}_{T,i} = u_{T,i} \f$

    \param[in]  nc          number of contacts
    \param[in]  u           velocity vector of length 2*nc
    \param[in]  mu          friction coefficients, array of length nc
    \param[out] u_modified  modified velocity vector of length 2*nc
    \param[in]  work        scratch array of length nc (may be NULL)
 */
void fc2d_compute_modified_local_velocity(int nc, const double* u, const double* mu,
                                          double* u_modified, double* work);

/** Compute the 2D complementarity error with selectable scaling.

    The function mirrors fc3d_compute_complementarity_error for the 2D case.

    \param[in] nc         number of contacts
    \param[in] r          reaction vector of length 2*nc
    \param[in] u          velocity vector of length 2*nc
    \param[in] u_ref      reference of u, |Mz| + |q| component-wise (may be NULL),
                          see natural_map_error_add()
    \param[in] rho         balance of the units per contact, may be NULL
   (natural_map_error_rho())
    \param[in] mu         friction coefficients, array of length nc
    \param[in] norm       scaling norm (see SICONOS_FRICTION_2D_SCALING)
    \param[in] scope      scaling scope (see SICONOS_FRICTION_2D_SCALING_SCOPE)
    \param[in] reduction  reduction type (see SICONOS_FRICTION_2D_SCALING_REDUCTION)
    \param[in] alpha      weight for the weighted cone norm
    \param[in] work       scratch array of length nc
    \param[in,out] tmp    working vector of length 2*nc
    \return the scaled complementarity error
 */
double fc2d_compute_complementarity_error(int nc, const double* r, const double* u,
                                          const double* u_ref, const double* rho,
                                          const double* mu, int norm, int scope, int reduction,
                                          double alpha, double* work, double* tmp);

/** Error computation for friction-contact 2D problem
    \param problem the structure which defines the friction-contact problem
    \param z vector
    \param w vector
    \param tolerance value for error computation
    \param options solver options (scaling options are read from iparam/dparam)
    \param[in,out] error value
    \return 0 if ok
 */
int fc2d_compute_error(FrictionContactProblem* problem, double* z, double* w, double tolerance,
                       SolverOptions* options, double* error);

#if defined(__cplusplus)
}
#endif

#endif
