// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef GLOBALFRICTIONCONTACT3DSOLVERS_H
#define GLOBALFRICTIONCONTACT3DSOLVERS_H

/*!\file gfc3d_Solvers.h
  Subroutines for the resolution of contact problems with friction (3-dimensional case).

*/

#include "GlobalFrictionContactProblem.h"  // IWYU pragma: keep

typedef void (*SolverGlobalPtr)(int, int, double*, int*, double*);
typedef void (*PostSolverGlobalPtr)(int, double*);

typedef void (*FreeSolverGlobalPtr)(GlobalFrictionContactProblem*);

/** pointer to function used to update velocity and compute error */
typedef int (*ComputeErrorGlobalPtr)(GlobalFrictionContactProblem*, double*, double*, double*,
                                     double, SolverOptions*, double, double, double*);

#if defined(__cplusplus)
extern "C" {
#endif

int gfc3d_set_internalsolver_tolerance(GlobalFrictionContactProblem* problem,
                                       SolverOptions* options,
                                       SolverOptions* internalsolver_options, double error);

/**
   Check for trivial solution in the friction-contact 3D problem

   \param dim of the problem
   \param q global vector (n)
   \param velocity global vector (n), in-out parameter
   \param reaction global vector (n), in-out parameters
   \param globalVelocity the velocity in global coordinates
   \param options the pointer to the array of options to set
   \return int =0 if a trivial solution has been found, else = -1
*/
int gfc3d_checkTrivialCaseGlobal(int dim, double* q, double* velocity, double* reaction,
                                 double* globalVelocity, SolverOptions* options);

/**
    Non-Smooth Gauss Seidel solver with reformulation for friction-contact 3D problem

    \param problem the friction-contact 3D problem to solve
    \param velocity global vector (n), in-out parameter
    \param reaction global vector (n), in-out parameters
    \param globalVelocity global vector (m), in-out parameters
    \param info return 0 if the solution is found
    \param options the solver options :
    iparam[0] : Maximum iteration number
    iparam[4] : localsolver choice
    - 0: projection on Cone,
    - 1: Newton/AlartCurnier,
    - 2: projection on Cone with local iteration,
    dparam[0] : tolerance
    dparam[2] : localtolerance
    dparam[1] : (out) error
  */
void gfc3d_nsgs_wr(GlobalFrictionContactProblem* problem, double* reaction, double* velocity,
                   double* globalVelocity, int* info, SolverOptions* options);

void gfc3d_admm_wr(GlobalFrictionContactProblem* problem, double* reaction, double* velocity,
                   double* globalVelocity, int* info, SolverOptions* options);

/** APGD (fc3d_apgd()) on the reduced problem W = H^T M^{-1} H, q_red, then the global
    velocity; the residual returned is the global error (gfc3d_compute_error()).
    docs/devel/FRICTION_CONTACT.md#apgd */
void gfc3d_apgd_wr(GlobalFrictionContactProblem* problem, double* reaction, double* velocity,
                   double* globalVelocity, int* info, SolverOptions* options);

/** APGD (fc3d_apgd_with_product()) without W: the products W x = H^T (Z x), Z = M^{-1} H
    (gfc3d_reduced_operator.h, as gfc3d_nsgs()); same iterates as gfc3d_apgd_wr() up to
    rounding. Faster than gfc3d_apgd_wr() for a block-diagonal M; slower for a connected
    (FEM) M, where Z is nearly dense. Options of fc3d_apgd().
    docs/devel/FRICTION_CONTACT.md#apgd-global */
void gfc3d_apgd(GlobalFrictionContactProblem* problem, double* reaction, double* velocity,
                double* globalVelocity, int* info, SolverOptions* options);

void gfc3d_nonsmooth_Newton_AlartCurnier_wr(GlobalFrictionContactProblem* problem,
                                            double* reaction, double* velocity,
                                            double* globalVelocity, int* info,
                                            SolverOptions* options);

/**
    Proximal point solver with reformulation for friction-contact 3D problem

    \param problem the friction-contact 3D problem to solve
    \param velocity global vector (n), in-out parameter
    \param reaction global vector (n), in-out parameters
    \param globalVelocity global vector (m), in-out parameters
    \param info return 0 if the solution is found
    \param options the solver options :
    iparam[0] : Maximum iteration number
    iparam[4] : localsolver choice 0: projection on Cone, 1: Newton/AlartCurnier,  2:
   projection on Cone with local iteration, 2: projection on Disk  with diagonalization,
    dparam[0] : tolerance
    dparam[2] : localtolerance
    dparam[1] : (out) error
*/
void gfc3d_proximal_wr(GlobalFrictionContactProblem* problem, double* reaction,
                       double* velocity, double* globalVelocity, int* info,
                       SolverOptions* options);

/**
   Fixed Point iteration on De Saxe formulation solver with reformulation for friction-contact
   3D problem

   \param problem the friction-contact 3D problem to solve
   \param velocity global vector (n), in-out parameter
   \param reaction global vector (n), in-out parameters
   \param globalVelocity global vector (m), in-out parameters
   \param info return 0 if the solution is found
   \param options the solver options :
   iparam[0] : Maximum iteration number
   dparam[0] : tolerance
   dparam[2] : localtolerance
   dparam[1] : (out) error
*/
void gfc3d_DeSaxceFixedPoint_wr(GlobalFrictionContactProblem* problem, double* reaction,
                                double* velocity, double* globalVelocity, int* info,
                                SolverOptions* options);

/**
   Fixed Point iteration on Tresca Friction Cylinder with reformulation for friction-contact 3D
   problem

   \param problem the friction-contact 3D problem to solve
   \param velocity global vector (n), in-out parameter
   \param reaction global vector (n), in-out parameters
   \param globalVelocity global vector (m), in-out parameters
   \param info return 0 if the solution is found
   \param options the solver options :
   iparam[0] : Maximum iteration number
   dparam[0] : tolerance
   dparam[2] : localtolerance
   dparam[1] : (out) error
*/
void gfc3d_TrescaFixedPoint_wr(GlobalFrictionContactProblem* problem, double* reaction,
                               double* velocity, double* globalVelocity, int* info,
                               SolverOptions* options);

/**
   Non-Smooth Gauss Seidel solver  for friction-contact 3D problem with iteration on velocities

   \param problem the friction-contact 3D problem to solve
   \param velocity global vector (n), in-out parameter
   \param reaction global vector (n), in-out parameters
   \param globalVelocity global vector (m), in-out parameters
   \param info return 0 if the solution is found
   \param options the solver options :
   iparam[0] : Maximum iteration number
   dparam[0] : tolerance
   dparam[2] : localtolerance
   dparam[1] : (out) error
*/
void gfc3d_nsgs_velocity_wr(GlobalFrictionContactProblem* problem, double* reaction,
                            double* velocity, double* globalVelocity, int* info,
                            SolverOptions* options);

/**
   Non-Smooth Gauss-Seidel with velocity update for the global friction-contact 3D problem
   (SICONOS_GLOBAL_FRICTION_3D_NSGS).

   Same iterates as SICONOS_GLOBAL_FRICTION_3D_NSGS_WR (fc3d_nsgs() on the reduced problem
   W = H^T M^{-1} H, q_red = H^T M^{-1} q + b), up to rounding, without forming W (but not
   the same stopping test, see below). The
   global velocity v = M^{-1}(q + H r) is kept up to date: for contact i the local problem
   is built from W_ii = H_i^T Z_i and q_i = H_i^T v + b_i - W_ii r_i, and after a change
   delta_i of the reaction, v += Z_i delta_i, with Z = M^{-1} H computed once (sparse, exact
   nonzeros: as sparse as H for a block-diagonal M, one LU factorization and 3 solves per
   contact otherwise, or problem->M_inverse when given). The loop, the options and the local
   solvers are those of fc3d_nsgs(); the error, during the iterations (stopping test) and at
   the end, is the error of the global problem gfc3d_compute_error() (since 2026-12-19; it
   was the error of the reduced problem, so that a run stopped at the tolerance could report
   a final error above it).
   See docs/devel/GLOBAL_FRICTION_CONTACT.md#nsgs-velocity.

   \param problem the global friction-contact 3D problem to solve
   \param[in,out] reaction the reaction r (m = 3 nc), initial guess and solution
   \param[out] velocity the local velocity u = H^T v + b (m)
   \param[out] globalVelocity the global velocity v (n)
   \param[out] info 0 if the solution is found
   \param options the options of fc3d_nsgs() and
   iparam[SICONOS_GLOBAL_FRICTION_3D_NSGS_IPARAM_RECOMPUTE_V]: v recomputed from r every k
   sweeps (0: never; default 10)
*/
void gfc3d_nsgs(GlobalFrictionContactProblem* problem, double* reaction, double* velocity,
                double* globalVelocity, int* info, SolverOptions* options);

/**
    Solver based on the fixed-point iteration proposed by Cadoux for friction-contact 3D
   problem

    \param problem the friction-contact 3D problem to solve
    \param velocity global vector (n), in-out parameter
    \param reaction global vector (n), in-out parameters
    \param globalVelocity global vector (m), in-out parameters
    \param info return 0 if the solution is found
    \param options the solver options :
    iparam[0] : Maximum iteration number
    iparam[4] ; local strategy
    dparam[0] : tolerance
    dparam[2] : localtolerance
    dparam[1] : (out) error
*/
void gfc3d_ACLMFixedPoint(GlobalFrictionContactProblem* problem, double* reaction,
                          double* velocity, double* globalVelocity, int* info,
                          SolverOptions* options);

/**
   solver using PATH (via GAMS) for friction-contact 3D problem based on an AVI reformulation

   \param problem the friction-contact 3D problem to solve
   \param velocity global vector (n), in-out parameter
   \param reaction global vector (n), in-out parameters
   \param info return 0 if the solution is found
   \param options the solver options
*/
void gfc3d_AVI_gams_path(GlobalFrictionContactProblem* problem, double* reaction,
                         double* velocity, int* info, SolverOptions* options);

/**
   solver using PATHVI (via GAMS) for friction-contact 3D problem based on an AVI reformulation

   \param problem the friction-contact 3D problem to solve
   \param velocity global vector (n), in-out parameter
   \param reaction global vector (n), in-out parameters
   \param info return 0 if the solution is found
   \param options the solver options
*/
void gfc3d_AVI_gams_pathvi(GlobalFrictionContactProblem* problem, double* reaction,
                           double* velocity, int* info, SolverOptions* options);

/** Research code (gfc3d_ipm_fp_fixed.c, convex model of Acary, Armand, Nguyen, Shpakovych,
 * Optimization Methods and Software 39(3), 2024, doi:10.1080/10556788.2023.2296438): damped
 * Newton method on the barrier system of the convex model at a FIXED barrier parameter
 * barr_param (no Mehrotra predictor-corrector), so that the iterates converge to the point u o
 * r = 2 barr_param e of the central path, not to the solution of the friction problem. The
 * parameter s = |u_T| of the model is updated according to
 * iparam[SICONOS_FRICTION_3D_IPM_IPARAM_UPDATE_S]: after the convergence of the fixed-s
 * problem (SICONOS_FRICTION_3D_IPM_IPARAM_UPDATE_S_EXTERNAL) or at each iteration
 * (SICONOS_FRICTION_3D_IPM_IPARAM_UPDATE_S_INTERNAL). The Newton system is the 2X2_QPH one,
 * solved by MA57: the function runs only in builds with HSL. reaction, velocity and
 * globalVelocity must be initialized. Not a registered solver (no solver id).
 */
void gfc3d_IPM_fixed(GlobalFrictionContactProblem* problem, double* reaction, double* velocity,
                     double* globalVelocity, int* info, SolverOptions* options,
                     double barr_param, const char* problem_name);

/* @brief allocate memory for internal parameters of the ipm solver
 * @param[in] problem the gfc3d problem
 * @param[in,out] options options (options->solverData and dWork might be modified)
 * @param[in] work_size required (minimal) size for dwork vector
 */
void gfc3d_IPM_init(GlobalFrictionContactProblem* problem, SolverOptions* options,
                    size_t work_size);

void gfc3d_nonsmooth_Newton_AlartCurnier(GlobalFrictionContactProblem* problem,
                                         double* reaction, double* velocity,
                                         double* globalVelocity, int* info,
                                         SolverOptions* options);

void gfc3d_VI_ExtraGradient(GlobalFrictionContactProblem* problem, double* reaction,
                            double* velocity, double* globalVelocity, int* info,
                            SolverOptions* options);

void gfc3d_VI_FixedPointProjection(GlobalFrictionContactProblem* problem, double* reaction,
                                   double* velocity, double* globalVelocity, int* info,
                                   SolverOptions* options);

/** Interior point method with a semismooth Newton treatment of the De Saxce term
 *  (u + mu ||u_T|| e_N, with s = ||u_T|| as an extra variable).
 *
 *  Reference:
 *  V. Acary, P. Armand, H. M. Nguyen. Solving contact problems with Coulomb friction using an
 *  interior point algorithm and path following techniques. Computer Methods in Applied
 *  Mechanics and Engineering 461:119227, 2026. doi:10.1016/j.cma.2026.119227,
 *  https://hal.science/hal-05551912
 *
 *  Stopping test (since 2026-12-09, docs/devel/GLOBAL_FRICTION_CONTACT.md#ipm-stopping): the
 * IPM test (absolute primal, dual, |s - ||u_T|||, complementarity residuals of its scaled
 * problem, <= tol) is a necessary condition; the solver returns info = 0 only when the error
 * of the original problem (gfc3d_compute_error, natural-map parameters of the options, the
 * user's M even if it is not symmetric) is <= tol. When the IPM test is met but not the error,
 * the IPM tolerance is divided by 10 (down to 1e-16) and the error is checked at each
 * following iteration; info = 1 when it has not decreased by 10 % in 20 iterations, and the
 * iterate of smallest error is returned. M is not symmetrized: the Newton systems are solved
 * by LU and hold M itself, so a non-symmetric M (rotational terms) is the problem solved; the
 * solves with M (starting point, projection error) use LU instead of Cholesky for it.
 *
 *  On return: velocity = H^T v + b (not the modified velocity of the IPM),
 *  dparam[SICONOS_DPARAM_RESIDU] = the error of the original problem,
 *  iparam[SICONOS_IPARAM_ITER_DONE] = the number of iterations. Output only for verbose >= 1.
 */
void gfc3d_IPM_SNM(GlobalFrictionContactProblem* problem, double* reaction, double* velocity,
                   double* globalVelocity, int* info, SolverOptions* options);

void gfc3d_IPM_SNM_set_default(SolverOptions* options);

/** Interior point method with a continuation of the central path by the asymptotic numerical
 *  method (ANM), docs/devel/GLOBAL_FRICTION_CONTACT.md#ipm-anm.
 *
 *  Reference:
 *  V. Acary, P. Armand, H. M. Nguyen. Solving contact problems with Coulomb friction using an
 *  interior point algorithm and path following techniques. Computer Methods in Applied
 *  Mechanics and Engineering 461:119227, 2026. doi:10.1016/j.cma.2026.119227,
 *  https://hal.science/hal-05551912
 *
 *  Unknowns x = (u, r, s, v), with the friction-coefficient scaling P = diag(1, mu, mu) per
 *  contact: u - P H^T v - P b - E s = 0, u o r = 2 mu e, s^2 = |u_T|^2, M v - H P r - q = 0.
 *  The starting point x0 (iparam/dparam of SICONOS_FRICTION_3D_IPM_ANM_DPARAM) is put on the
 *  path of the homotopy R(x) = mu (F + R0) with F = (0, 2 e, 0, 0) and R0 = R(x0)/mu0 - F.
 *  Each step computes the Taylor series of (x, mu) in an arc-length parameter a up to the
 *  degree SICONOS_FRICTION_3D_IPM_ANM_IPARAM_DEGREE (one LU of the Jacobian, one solve per
 *  order) and goes to a_max = (tol_series |x_1| / |x_N|)^(1/(N-1)), or further with the Pade
 *  approximant [N-1/N-1] of the series (common denominator; dparam
 *  SICONOS_FRICTION_3D_IPM_ANM_DPARAM_PADE_TOL, default 1e-6: the largest step where the
 *  approximants of orders N and N-1 agree to this tolerance relative to the increment, the
 *  homotopy residual stays within 10 times that of the polynomial point and the point stays
 *  inside the cones; 2 to 3.4 times a_max on Chute). The solves are not refined by default
 *  (iparam SICONOS_FRICTION_3D_IPM_ANM_IPARAM_SOLVE_REFINEMENT). Since a is not mu, the
 *  path is followed through the turning points of mu(a): a change of monotony of mu(a) rolls
 *  back to the previous step, and turns the direction if the next step sees it again. A
 *  roll-back (also every 10 steps while the error is above 1e-5, then every 50, and when a
 *  step leaves the cones or s < 0) brings the previous point back to the central path by a
 *  fixed-mu IPM and updates R0.
 *
 *  Stopping test: the error of the original problem (gfc3d_compute_error) <= tol. On return:
 *  reaction and velocity = H^T v + b in the original variables, dparam[SICONOS_DPARAM_RESIDU]
 *  = the error (of the best step if not converged), iparam[SICONOS_IPARAM_ITER_DONE] = the
 *  number of steps. The continuation also stops when it is stuck: 10 consecutive steps
 *  without progress (a step from a mu already started from in the last 16 steps, or a step
 *  that moves x and mu by less than 1e-10 relative). Then NSN polishing as for the other IPMs
 * (gfc3d_ipm_polish), with at most 100 iterations by default: at the end of the path, contacts
 * where r_i and u_i are both nonzero (degenerate, both ~ sqrt(mu)) are still undecided. */
void gfc3d_IPM_ANM(GlobalFrictionContactProblem* problem, double* reaction, double* velocity,
                   double* globalVelocity, int* info, SolverOptions* options);

void gfc3d_IPM_ANM_set_default(SolverOptions* options);

void gfc3d_ipm_snm_wr(GlobalFrictionContactProblem* problem, double* reaction,
                      double* velocity, double* globalVelocity, int* info,
                      SolverOptions* options);

/** \addtogroup SetSolverOptions
 * @{
 */
void gfc3d_nonsmooth_newton_alart_curnier_set_default(SolverOptions* options);
void gfc3d_alart_curnier_lm_fixed_point_set_default(SolverOptions* options);
void gfc3d_alternating_direction_method_of_multipliers_set_default(SolverOptions* options);

/** ADMM (GFC3D_ADMM) for the global friction-contact problem
 * (docs/devel/GLOBAL_FRICTION_CONTACT.md#admm). Splitting on u = H^T v + b + mu |u_T| e_1 in
 * the dual cone, scaled dual variable r / rho; each iteration solves (M + rho H H^T) v = q +
 * rho H (u - b_s + r / rho). Default: rho = 0.1 adapted by residual balancing, Nesterov
 * acceleration with restart. Stopping: the primal and dual residuals of the splitting below
 * tol (relative, Boyd et al. 2011) trigger gfc3d_compute_error on the user's M and H (every
 *  iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION_FREQUENCY] = 50 iterations also); info =
 * 0 when it is < tol, otherwise the residual tolerance is reduced by tol / error. On return
 *  velocity = H^T v + b (u of the splitting with UPDATE_S_NO). */
void gfc3d_ADMM(GlobalFrictionContactProblem* problem, double* reaction, double* velocity,
                double* globalVelocity, int* info, SolverOptions* options);

void gfc3d_ADMM_init(GlobalFrictionContactProblem* problem, SolverOptions* options);

void gfc3d_ADMM_free(GlobalFrictionContactProblem* problem, SolverOptions* options);

/** solver based on Interior Point Method (IPM) for friction-contact 3D problem, on the
 * associated second-order cone (convex) problem, or on an AVI reformulation.
 *
 * References:
 *  V. Acary, P. Armand, H. M. Nguyen, M. Shpakovych. Second-order cone programming for
 *  frictional contact mechanics using interior point algorithm. Optimization Methods and
 *  Software 39(3):634-663, 2024. doi:10.1080/10556788.2023.2296438,
 *  https://hal.science/hal-03913568
 *
 *  V. Acary, P. Armand, H. M. Nguyen. High-accuracy computation of rolling friction contact
 *  problems. 2022. https://hal.inria.fr/hal-03741048
 *
 * GFC3D_IPM_FP (formerly GFC3D_IPM, renamed 2026-12-09; SICONOS_GLOBAL_FRICTION_3D_IPM is kept
 * as a deprecated alias): the De Saxce term is handled by a fixed point on s = ||u_T||
 * (w_N = b_N + s updated inside the iterations, SICONOS_FRICTION_3D_IPM_IPARAM_UPDATE_S =
 * INTERNAL by default, or EXTERNAL); with UPDATE_S = 0 the solver solves the associated
 * (convex, second-order cone) problem.
 *
 * Stopping test: as GFC3D_IPM_SNM (gfc3d_ipm_tools.h, GFC3D_IPM_MIN_INTERNAL_TOL): info = 0
 * only when the error of the original problem (gfc3d_compute_error, the user's M) is <= tol;
 * the iterate of smallest error is returned otherwise. M is still symmetrized here.
 *
 * On return velocity = H^T v + b (since 2026-12-09; the IPM works with the modified velocity
 * u + mu ||u_T|| e_N, kept as its warm start).
 */
void gfc3d_IPM_FP(GlobalFrictionContactProblem* problem, double* reaction, double* velocity,
                  double* globalVelocity, int* info, SolverOptions* options);

void gfc3d_IPM_free(GlobalFrictionContactProblem* problem, SolverOptions* options);

void gfc3d_ipm_fp_set_default(SolverOptions* options);

/** \addtogroup SetSolverOptions
 * @{
 */
void gfc3d_nonsmooth_newton_alart_curnier_set_default(SolverOptions* options);
void gfc3d_alart_curnier_lm_fixed_point_set_default(SolverOptions* options);
void gfc3d_alternating_direction_method_of_multipliers_set_default(SolverOptions* options);
void gfc3d_nsgs_set_default(SolverOptions* options);
void gfc3d_VI_extra_gradient_set_default(SolverOptions* options);
void gfc3d_VI_fixed_point_projection_set_default(SolverOptions* options);

/** @} */

#if defined(__cplusplus)
}
#endif

#endif
