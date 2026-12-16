// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef fc3d_compute_error_H
#define fc3d_compute_error_H

/*!\file fc3d_compute_error.h
  \brief functions related to error computation for friction-contact problems

*/

#include "FrictionContact_options.h"  // for SICONOS_FRICTION_3D_SCALING
#include "NumericsFwd.h"              // for FrictionContactProblem, SolverOptions

#if defined(__cplusplus)
extern "C" {
#endif

/**
    Error computation using the norm infinity conic for friction-contact 3D problem

    \param problem the structure which defines the friction-contact problem
    \param z vector
    \param w vector
    \param tolerance value for error computation
    \param options
    \param norm norm of a vector (problem->q) for relative error
    \param[in,out] error value
    \return 0 if ok
 */
int fc3d_compute_error_norm_infinity_conic(FrictionContactProblem* problem, double* z,
                                           double* w, double tolerance, SolverOptions* options,
                                           double norm, double* error, int on_dual_cone);

/**
    Error computation on dual cone (using the normal map residual) for one friction-contact 3D
   problem

    \param r the reaction force
    \param u the local velocity
    \param mu coeficient of friction
    \param worktmp work vector
    \param[in,out] error value
 */
void fc3d_unitary_compute_dual_and_add_error(double* restrict r, double* restrict u, double mu,
                                             double* error, double* worktmp);

/**
    Error computation for a friction-contact 3D problem

    \param problem the structure which defines the friction-contact problem
    \param z vector
    \param w vector
    \param options
    \param tolerance value for error computation
    \param[in,out] error value
    \return 0 if ok
 */
int fc3d_compute_error_velocity(FrictionContactProblem* problem, double* z, double* w,
                                double tolerance, SolverOptions* options, double* error);

/**
    Error computation for a friction-contact 3D problem with selectable scaling.

    The scaling is controlled by three options in \p options->iparam:
      - SICONOS_FRICTION_3D_SCALING_NORM     (see SICONOS_FRICTION_3D_SCALING)
      - SICONOS_FRICTION_3D_SCALING_SCOPE    (see SICONOS_FRICTION_3D_SCALING_SCOPE)
      - SICONOS_FRICTION_3D_SCALING_REDUCTION (see SICONOS_FRICTION_3D_SCALING_REDUCTION)
    For SICONOS_FRICTION_3D_SCALING_CONE_WEIGHTED the weight is read from
    options->dparam[SICONOS_FRICTION_3D_SCALING_ALPHA].

    \param problem the structure which defines the friction-contact problem
    \param z vector
    \param w vector
    \param tolerance value for error computation
    \param options
    \param[in,out] error value
    \return 0 if ok
*/
int fc3d_compute_error(FrictionContactProblem* problem, double* z, double* w, double tolerance,
                       SolverOptions* options, double* error);

/**
    fc3d_compute_error() with the product Mz given by the caller.

    Used when M is not assembled, e.g. by the velocity-update NSGS of the global problem
    (gfc3d_nsgs()), where Mz = H^T M^{-1} H z is obtained from the global velocity. Only the
    diagonal blocks of problem->M are read (for the balance rho of the units, see
    natural_map_error_rho()), together with problem->q and problem->mu. Same value as
    fc3d_compute_error() when Mz is the product with the assembled matrix.

    \param problem the friction-contact problem (q, mu and the diagonal blocks of M)
    \param z the reaction
    \param Mz the product M z (size 3 nc)
    \param[out] w the velocity Mz + q
    \param tolerance value for error computation
    \param options the solver options (error scaling)
    \param[in,out] error value
    \return 0 if the error is below the tolerance
*/
int fc3d_compute_error_given_Mz(FrictionContactProblem* problem, double* z, const double* Mz,
                                double* w, double tolerance, SolverOptions* options,
                                double* error);

/**
    Compute the modified local velocity for a stack of 3D friction cones.

    For each contact i, the modified velocity is
    \f$ \tilde u_i = ( u_{N,i} + \mu_i \|u_{T,i}\|, u_{T,i} ) \f$.
    The tangential norm is computed with a vectorized loop over all contacts.

    \param[in]  nc          number of contacts
    \param[in]  u           local velocity vector of length 3*nc
    \param[in]  mu          friction coefficients, array of length nc
    \param[out] u_modified  modified local velocity vector of length 3*nc
    \param[in,out] work     scratch array of length nc (may be NULL)
 */
void fc3d_compute_modified_local_velocity(int nc, const double* u, const double* mu,
                                          double* u_modified, double* work);

/**
    Vectorized computation of the (scaled) complementarity error for a stack of 3D
    friction cones.

    Computes the modified local velocity \f$ \tilde u \f$, evaluates the unscaled
    natural map \f$ F(r, \tilde u) = r - P_K(r - \tilde u) \f$, and scales the
    residual according to the selected norm, scope and reduction.
    The function returns \f$ \|F_s\|_2 \f$.

    \param[in] nc          number of contacts
    \param[in] r           reaction vector of length 3*nc
    \param[in] u           local velocity vector of length 3*nc
    \param[in] u_ref       reference of u, |Mz| + |q| component-wise (may be NULL),
                           see natural_map_error_add()
    \param[in] rho         balance of the units per contact, may be NULL
   (natural_map_error_rho())
    \param[in] mu          friction coefficients, array of length nc
    \param[in] scaling     scaling of the error (natural_map_error.h)
    \param[in,out] work    scratch array of length nc
    \param[in,out] tmp     scratch array of length 3*nc
    \return the scaled complementarity error (Euclidean norm)
 */
double fc3d_compute_complementarity_error(int nc, const double* r, const double* u,
                                          const double* u_ref, const double* rho,
                                          const double* mu,
                                          const NaturalMapErrorScaling* scaling, double* work,
                                          double* tmp);

void fc3d_unitary_compute_and_add_error(const double r[3], const double u[3], double mu,
                                        double* error, double worktmp[3]);

/** Error of a one-contact problem (local problem of the Gauss-Seidel solvers), with the
    definition of the global error restricted to the contact (docs/devel/NATURAL_MAP_ERROR.md,
    section 7): v = W r + q, u_mod = v + mu ||v_T|| e_N, rho = 1/||W||_F, reference |W r| +
   |q|, MIXED scale safeguarded by smin.

    \param W the 3x3 matrix of the contact (column-major)
    \param q the vector of the local problem (q_i + coupling with the other contacts)
    \param mu friction coefficient
    \param r the reaction
    \param smin safeguard (dparam[NATURAL_MAP_ERROR_DPARAM_LOCAL_SMIN] of the local options;
           <= 0: purely relative)
    \return the error of the contact
*/
double fc3d_local_error(const double W[9], const double q[3], double mu, const double r[3],
                        double smin);

/**
    Error computation for one friction-contact 3D problem

    \param z vector
    \param w vector
    \param R radius of the cylinder
    \param worktmp work vector
    \param[in,out] error value
 */
void fc3d_Tresca_unitary_compute_and_add_error(double z[3], double w[3], double R,
                                               double* error, double* worktmp);

/**
    Error computation for friction-contact 3D problem with Tresca Friction

    \param problem the structure which defines the friction-contact problem
    \param z vector
    \param w vector
    \param tolerance value for error computation
    \param options
    \param[in,out] error value
    \return 0 if ok
 */
int fc3d_Tresca_compute_error(FrictionContactProblem* problem, double* z, double* w,
                              double tolerance, SolverOptions* options, double* error);

#if defined(__cplusplus)
}
#endif

#endif
