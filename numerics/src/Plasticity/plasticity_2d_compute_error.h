// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef plasticity_2d_compute_error_H
#define plasticity_2d_compute_error_H

/*!\file plasticity_2d_compute_error.h
  \brief functions related to error computation for Mohr Coulomb 2D plasticity

*/

#include "NumericsFwd.h"        // for PlasticityProblem, SolverOptions
#include "PlasticityProblem.h"  // for PlasticityVonMisesHypothesis
#include "convex_set.h"         // for ConvexSet

#if defined(__cplusplus)
#undef restrict
#define restrict __restrict
extern "C" {
#endif

/**
    Error of a plasticity problem (Drucker-Prager or Von Mises), scaled as in
    fc3d_compute_error.

    For each element e, in the variables of the solvers (cone coordinates, cohesion shift,
    plane stress scaling), with r_e the stress and v_e the modified strain rate
    (w + theta ||w_T|| e_N for Drucker-Prager, w for Von Mises), the natural-map residual
    F_e = r_e - P_K(r_e - rho_e v_e) is divided by a scale s computed from r_e and rho_e v_e.
    rho balances the stress and the strain rate (options->iparam[PLASTICITY_SCALING_RHO]):
    rho_e = 1/||M_ee||_F per element (default), 1/max_e ||M_ee||_F, or 1 (as in fc3d); the
    diagonal blocks are taken in the variables of the solvers. Then:
    - PER_CONE scope (default): error = sqrt(sum_e ||F_e||^2 / s_e^2), s_e from r_e, v_e;
    - PER_VECTOR scope: error = ||F|| / s, s from the whole vectors r, v.
    The scale combines the norms of r and v, each safeguarded by max(1, .):
    sum (PLASTICITY_SCALING_REDUCTION_MIXED, default), min of the two (MAX, the fc3d
    default), or geometric mean (MEAN); norms: Euclidean (default), cone |x_N| + ||x_T||, cone
   weighted by eta (Von Mises: eta = 1), sqrt(x_N^2 + alpha ||x_T||^2), or no scaling (absolute
   error). Options: options->iparam[PLASTICITY_SCALING_NORM / _SCOPE / _REDUCTION / _RHO],
    options->dparam[PLASTICITY_SCALING_ALPHA], set by plasticity_2d_nsgs_set_default
    (Euclidean, per cone, MIXED, rho_e, alpha = 1); options == NULL: same defaults.
    Options of other solvers (zero-initialized) give the fc3d scaling (MAX, rho = 1).
    w is set to M z + q (in the coordinates of the problem).

    \param problem the problem
    \param z stress
    \param[out] w strain rate M z + q
    \param tolerance value for error computation
    \param options solver options (scaling), may be NULL
    \param norm unused
    \param[in,out] error value
    \return 0 if error <= tolerance, 1 otherwise
 */
int plasticity_2d_compute_error(PlasticityProblem* problem, double* z, double* w,
                                double tolerance, SolverOptions* options, double norm,
                                double* error);

/** plasticity_2d_compute_error with the per-element rho precomputed by
 *  plasticity_2d_compute_error_rho (it depends on M only): used by the solvers to avoid
 *  extracting the diagonal blocks of M at every evaluation of the error.
 *  \param rho_element per-element rho (size numberOfCones), NULL: computed here
 *  (other parameters: see plasticity_2d_compute_error)
 */
int plasticity_2d_compute_error_with_rho(PlasticityProblem* problem, double* z, double* w,
                                         double tolerance, SolverOptions* options, double norm,
                                         double* error, const double* rho_element);

/** Per-element rho of plasticity_2d_compute_error (PLASTICITY_SCALING_RHO_ELEMENT):
 *  rho_e = 1/||T^T M_ee T||_F, T the change of variables to the variables of the solvers.
 *  \param problem the problem
 *  \param[out] rho per-element rho (size numberOfCones)
 *  \return 0
 */
int plasticity_2d_compute_error_rho(PlasticityProblem* problem, double* rho);

/** rho of one element for the error: 1/||T^T B T||_F, B the diagonal block M_ee and T the
 *  change of variables to the variables of the solvers (s = T y), 1 if the norm is 0. Used by
 *  plasticity_2d_compute_error_rho and by the plasticity blocks with a change of variables of
 *  mixedProblem_compute_error.
 *  \param B diagonal block (3x3, column-major)
 *  \param T change of variables (3x3, row-major), NULL: identity
 *  \return rho_e
 */
double plasticity_2d_compute_error_rho_element(const double B[9], const double* T);

/** Variables of the natural map of Drucker-Prager cones, in place (cone coordinates, stride
 *  3): r_e += c_e/eta_e e_N (cohesion shift: the cone without cohesion) and the modified
 *  strain rate v_e += theta_e ||v_T|| e_N (dilatancy). Used by plasticity_2d_compute_error
 *  and by the Drucker-Prager blocks of mixedProblem_compute_error.
 *  \param nc number of cones
 *  \param eta cone coefficients
 *  \param theta dilatancy coefficients
 *  \param cohesion cohesions (NULL: none)
 *  \param[in,out] r stresses (3 nc)
 *  \param[in,out] v strain rates (3 nc)
 */
void plasticity_2d_DruckerPrager_modified_variables(int nc, const double* eta,
                                                    const double* theta,
                                                    const double* cohesion, double* r,
                                                    double* v);

/** Sets of the natural map of Von Mises elements (in the variables of the solvers): the
 *  cylinders R x B(0, sqrt(2/3) sigma_y) in plane strain, the balls B(0, sigma_y) otherwise
 *  (plane stress in the scaled variables, PLASTICITY_VONMISES_BALL). Used by
 *  plasticity_2d_compute_error and by the Von Mises blocks of mixedProblem_compute_error.
 *  \param nc number of elements
 *  \param sigma_y yield stresses
 *  \param hypothesis yield set of the elements
 *  \param[out] radius radii of the sets (nc), referenced by the returned stack
 *  \return the stack of sets
 */
ConvexSet plasticity_2d_vonMises_convex_set(int nc, const double* sigma_y,
                                            PlasticityVonMisesHypothesis hypothesis,
                                            double* radius);

/** Error of one Drucker-Prager cone with the default scaling of plasticity_2d_compute_error
 *  (MIXED, rho = 1/||M||_F): ||r - P_K(r - rho v)|| / max(1, ||r|| + rho ||v||),
 *  v = w + theta ||w_T|| e_N, w = M r + q. Used by the local solvers
 *  (PLASTICITY_2D_ONECONE_NSN*, projection with local iterations) for their stopping tests,
 *  so that the local tolerance has the meaning of the global one.
 *  \param M local matrix (3x3, column-major)
 *  \param q local vector
 *  \param eta cone coefficient
 *  \param theta dilatancy coefficient
 *  \param r stress
 *  \return the scaled error
 */
double plasticity_2d_DruckerPrager_local_scaled_error(const double M[9], const double q[3],
                                                      double eta, double theta,
                                                      const double r[3]);

/** Error of the one-cone Drucker-Prager problem w = M r + q of a Gauss-Seidel sweep: the
 *  global error restricted to the cone (docs/devel/NATURAL_MAP_ERROR.md section 7), with the
 *  safeguard smin of the scale (plasticity_2d_DruckerPrager_local_scaled_error() is smin = 0,
 *  purely relative).
 *  \param M local matrix (3x3, column-major)
 *  \param q local vector
 *  \param eta cone coefficient
 *  \param theta dilatancy coefficient
 *  \param r stress
 *  \param smin safeguard of the scale
 *  \return the error
 */
double plasticity_2d_DruckerPrager_local_error(const double M[9], const double q[3],
                                               double eta, double theta, const double r[3],
                                               double smin);

/** Error of the one-element Von Mises problem w = M r + q of a Gauss-Seidel sweep (stress in
 *  cone coordinates): ||r - P_C(r - rho w)|| / s, C the cylinder of radius sqrt(2/3) sigma_y
 *  (plane strain) or the ball of radius sigma_y, rho = 1/||M||_F, reference |M r| + |q|,
 *  default scaling (docs/devel/NATURAL_MAP_ERROR.md section 7).
 *  \param M local matrix (3x3, column-major)
 *  \param q local vector
 *  \param sigma_y yield stress
 *  \param ball 1 for the ball (PLASTICITY_VONMISES_BALL), 0 for the cylinder
 *  \param r stress
 *  \param smin safeguard of the scale (0: purely relative)
 *  \return the error
 */
double plasticity_2d_vonMises_local_error(const double M[9], const double q[3], double sigma_y,
                                          int ball, const double r[3], double smin);

/** Residual reported by a local solver of the plasticity Gauss-Seidel methods: the error of
 *  its one-cone problem (plasticity_2d_DruckerPrager_local_error() or
 *  plasticity_2d_vonMises_local_error(), from the model of the local problem) when the caller
 *  reads it (natural_map_error_local_residual_requested()), -1 otherwise.
 *  \param localproblem the one-cone problem (dense M)
 *  \param stress its stress
 *  \param options options of the local solver
 *  \return the error, or -1 */
double plasticity_2d_local_residual(const PlasticityProblem* localproblem,
                                    const double* stress, const SolverOptions* options);

/**
    Error computation (using the normal map residual) for one Mohr Coulomb 2D plasticity

    \param r the reaction force
    \param u the local velocity
    \param eta coefficient of the cone
    \param theta coefficient of the dilatency
    \param worktmp work vector
    \param[in,out] error value
 */
void plasticity_2d_unitary_compute_and_add_error(double* restrict r, double* restrict u,
                                                 double eta, double theta, double* error,
                                                 double* worktmp);

/** Check whether sigma = 0 solves the one-cone Drucker-Prager problem with w = q:
 *  q + theta ||q_T|| e_N must be in the dual cone K_eta^* = {eta ||v_T|| <= v_N}, i.e.
 *  eta ||q_T|| <= q_N + theta ||q_T||. (q_N >= 0 is enough only when theta >= eta.)
 *  \param[in] q the local vector (w for sigma = 0)
 *  \param[in] eta cone coefficient
 *  \param[in] theta dilatancy coefficient
 *  \return 1 if sigma = 0 is a solution, 0 otherwise
 */
int plasticity_2d_DruckerPrager_zero_is_solution(const double q[3], double eta, double theta);

#if defined(__cplusplus)
}
#endif

#endif
