// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef FRICTIONCONTACT3DSOLVERS_H
#define FRICTIONCONTACT3DSOLVERS_H

/*!\file fc3d_Solvers.h
  Subroutines for the resolution of contact problems with friction
  (3-dimensional case).

*/

#include "NumericsFwd.h"

#if defined(__cplusplus)
extern "C" {
#endif

#include "SolverOptions.h"

/**
    Non-Smooth Gauss Seidel solver for friction-contact 3D problem

    \param problem the friction-contact 3D problem to solve
    \param velocity global vector (n), in-out parameter
    \param reaction global vector (n), in-out parameters
    \param info return 0 if the solution is found
    \param options the solver options :
    [in] iparam[0] : Maximum iteration number

    [in] iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION (7)] : error
    computation method : SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_FULL (0) :
    Full error computation with velocity computation
    SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT_WITH_FULL_FINAL (1) : Light
    error computation with incremental values on reaction verification of
    absolute error at the end SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT
    (2) : only light error computation (velocity not computed)
    SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_ADAPTIVE (3) :  we adapt the
    frequency of the full erro evaluation.

    [in] iparam[SICONOS_FRICTION_3D_NSGS_FILTER_LOCAL_SOLUTION(14)] : filter
    local solution if the local error is greater than 1.0
    SICONOS_FRICTION_3D_NSGS_FILTER_LOCAL_SOLUTION_FALSE (0) the filter is not
    applied SICONOS_FRICTION_3D_NSGS_FILTER_LOCAL_SOLUTION_TRUE  (1) the filter
    is applied

    [in] iparam[SICONOS_FRICTION_3D_NSGS_RELAXATION(4)] : method uses
    overrelaxation SICONOS_FRICTION_3D_NSGS_RELAXATION_FALSE (0) relaxation is
    not used, SICONOS_FRICTION_3D_NSGS_RELAXATION_TRUE  (1) relaxation is used
    with parameter dparam[8],

    [in] iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE(5)] : shuffle the contact
    indices in the loop SICONOS_FRICTION_3D_NSGS_SHUFFLE_FALSE (0) : no shuffle
    SICONOS_FRICTION_3D_NSGS_SHUFFLE_TRUE (1) : shuffle only at the beginning
    SICONOS_FRICTION_3D_NSGS_SHUFFLE_TRUE_EACH_LOOP (2) : shuffle in each
    iteration

    [in] iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE_SEED(6)] : seed for the random
    generator in shuffling  contacts

    [out] iparam[SICONOS_IPARAM_ITER_DONE(1)] = iter number of performed
    iterations

    [in]  iparam[8] = error computation frequency

    [in]  dparam[SICONOS_DPARAM_TOL(0)] user tolerance on the loop
    [in]  dparam[8]  the relaxation parameter omega
    [out] dparam[SICONOS_DPARAM_RESIDU(1)]  reached error

    The internal (local) solver must set by the SolverOptions options[1]

*/
void fc3d_nsgs(FrictionContactProblem* problem, double* reaction, double* velocity, int* info,
               SolverOptions* options);
void fc3d_nsgs_update(int contact, FrictionContactProblem* problem,
                      FrictionContactProblem* localproblem, double* reaction,
                      SolverOptions* options);
void fc3d_nsgs_generic(FrictionContactProblem* problem, double* reaction, double* velocity,
                       int* info, SolverOptions* options);

#if defined SICONOS_OMP && defined SICONOS_PETSC
void fc3d_nsgs_graph(FrictionContactProblem* problem, double* reaction, double* velocity,
                     int* info, SolverOptions* options);
#endif

/* void fc3d_nsgs_initialize_local_solver(SolverPtr *solve, UpdatePtr *update,
                                       FreeSolverNSGSPtr *freeSolver,
                                       ComputeErrorPtr *computeError,
                                       FrictionContactProblem *problem,
                                       FrictionContactProblem *localproblem,
                                       SolverOptions *options); */

void fc3d_admm(FrictionContactProblem* problem, double* reaction, double* velocity, int* info,
               SolverOptions* options);

void fc3d_admm_init(FrictionContactProblem* problem, SolverOptions* options);
void fc3d_admm_free(FrictionContactProblem* problem, SolverOptions* options);
/**
    Non-Smooth Gauss Seidel in velocity solver for friction-contact 3D problem

    \param problem the friction-contact 3D problem to solve
    \param velocity global vector (n), in-out parameter
    \param reaction global vector (n), in-out parameters
    \param info return 0 if the solution is found
    \param options the solver options
*/

void fc3d_nsgs_velocity(FrictionContactProblem* problem, double* reaction, double* velocity,
                        int* info, SolverOptions* options);

/**
   Proximal point solver for friction-contact 3D problem

   \param problem the friction-contact 3D problem to solve
   \param velocity global vector (n), in-out parameter
   \param reaction global vector (n), in-out parameters
   \param info return 0 if the solution is found
   \param options the solver options :
*/
void fc3d_proximal(FrictionContactProblem* problem, double* reaction, double* velocity,
                   int* info, SolverOptions* options);

/**
   Fixed point solver for friction-contact 3D problem based on the Tresca
   problem with fixed friction threshold

   \param problem the friction-contact 3D problem to solve
   \param velocity global vector (n), in-out parameter
   \param reaction global vector (n), in-out parameters
   \param info return 0 if the solution is found
   \param options the solver options
   \return error code
*/
int fc3d_TrescaFixedPoint(FrictionContactProblem* problem, double* reaction, double* velocity,
                          int* info, SolverOptions* options);

/**
    Fixed point solver for friction-contact 3D problem based on the
    Panagiotopoulos method based on an alternative technique between the normal
    problem and the tangential one.

    \param problem the friction-contact 3D problem to solve
    \param velocity global vector (n), in-out parameter
    \param reaction global vector (n), in-out parameters
    \param info return 0 if the solution is found
    \param options the solver options
    \return error code
*/
int fc3d_Panagiotopoulos_FixedPoint(FrictionContactProblem* problem, double* reaction,
                                    double* velocity, int* info, SolverOptions* options);

void fc3d_SOCLCP(FrictionContactProblem* problem, double* reaction, double* velocity,
                 int* info, SolverOptions* options);

/**
   Fixed point solver for friction-contact 3D problem based on the ACLM

   \param problem the friction-contact 3D problem to solve
   \param velocity global vector (n), in-out parameter
   \param reaction global vector (n), in-out parameters
   \param info return 0 if the solution is found
   \param options the solver options :
   \retuen error code
*/
int fc3d_ACLMFixedPoint(FrictionContactProblem* problem, double* reaction, double* velocity,
                        int* info, SolverOptions* options);

/**
    Projected Gradient on Cylinder solver for  Friction-contact 3D problem

    \param problem the friction-contact 3D problem to solve
    \param velocity global vector (n), in-out parameter
    \param reaction global vector (n), in-out parameters
    \param info return 0 if the solution is found
    \param options the solver options :
    if dparam[3] >0 = rho
    if dparam[3] <= 0 then  a line-search is performed. iparam[2] is the
    maximum number of iteration is the line--search. The internal (local) solver
    must set by the SolverOptions options->internalsolvers.
 */
void fc3d_ConvexQP_ProjectedGradient_Cylinder(FrictionContactProblem* problem,
                                              double* reaction, double* velocity, int* info,
                                              SolverOptions* options);

/**
   Fixed Point solver for friction-contact 3D problem based on the De Saxce
   Formulation

   \param problem : the friction-contact 3D problem to solve
   \param velocity global vector (n), in-out parameter
   \param reaction global vector(n), in-out parameters
   \param info return 0 if the solution is found
   \param options the solver options : dparam[3] : rho . if dparam[3] >0 then
   rho=dparam[3] otherwise a computataion of rho is assumed.
*/
void fc3d_DeSaxceFixedPoint(FrictionContactProblem* problem, double* reaction,
                            double* velocity, int* info, SolverOptions* options);

/**
   Fixed Point Projection solver for friction-contact 3D problem based on the De
   Saxce Formulation

   \param problem : the friction-contact 3D problem to solve
   \param velocity global vector (n), in-out parameter
   \param reaction global vector (n), in-out parameters
   \param info return 0 if the solution is found
   \param options the solver options :
   dparam[3] : rho . if dparam[3] >0 then rho=dparam[3] otherwise a
   computataion of rho is assumed.
*/
void fc3d_fixedPointProjection(FrictionContactProblem* problem, double* reaction,
                               double* velocity, int* info, SolverOptions* options);

/**
   Fixed Point solver for friction-contact 3D problem based on the VI
   reformulation

   \param problem : the friction-contact 3D problem to solve
   \param velocity global vector (n), in-out parameter
   \param reaction global vector (n), in-out parameters
   \param info return 0 if the solution is found
   \param options the solver options :
*/
void fc3d_VI_FixedPointProjection(FrictionContactProblem* problem, double* reaction,
                                  double* velocity, int* info, SolverOptions* options);

void fc3d_VI_FixedPointProjection_Cylinder(FrictionContactProblem* problem, double* reaction,
                                           double* velocity, int* info,
                                           SolverOptions* options);

/**
   Accelerated projected gradient descent (APGD, Mazhar, Heyn, Negrut, Tasora, ACM TOG 2015)
   for the friction-contact 3D problem, with three variants
   (iparam[SICONOS_FRICTION_3D_APGD_IPARAM_VARIANT], see SICONOS_FRICTION_3D_APGD_VARIANT):
   the convex relaxation (CCP), the De Saxce velocity in the projected step (default), and an
   outer fixed point on the De Saxce term. Nesterov momentum, backtracking on the Lipschitz
   estimate L, adaptive restart; stops on fc3d_compute_error() and returns the best iterate.
   See docs/devel/FRICTION_CONTACT.md#apgd.

   \param problem the friction-contact 3D problem to solve
   \param reaction global vector (n), in-out parameter (starting point)
   \param velocity global vector (n), out parameter
   \param info return 0 if the solution is found
   \param options the solver options
*/
void fc3d_apgd(FrictionContactProblem* problem, double* reaction, double* velocity, int* info,
               SolverOptions* options);

/** y = W x, the product with the Delassus matrix given to fc3d_apgd_with_product() */
typedef void (*FC3D_APGD_Product)(void* data, const double* x, double* y);

/**
   fc3d_apgd() with the product y = W x given by a function: W is not assembled (e.g. the
   global problem, W = H^T M^{-1} H, gfc3d_apgd()). Only the diagonal blocks of problem->M
   are read (balance rho of the error, fc3d_compute_error_given_Mz()), with problem->q and
   problem->mu. product = NULL: fc3d_apgd().

   \param problem the problem (q, mu, and the diagonal blocks of M)
   \param reaction in-out, the starting point and the solution
   \param velocity out, W r + q
   \param info 0 if the solution is found
   \param options the options of fc3d_apgd()
   \param product y = W x, or NULL
   \param data first argument of product
*/
void fc3d_apgd_with_product(FrictionContactProblem* problem, double* reaction,
                            double* velocity, int* info, SolverOptions* options,
                            FC3D_APGD_Product product, void* data);

/** Default parameters of fc3d_apgd() (set_default of the solver registry). */
void fc3d_apgd_set_default(SolverOptions* options);

/**
   Extra Gradient solver for friction-contact 3D problem based on the De Saxce
   Formulation

   \param problem the friction-contact 3D problem to solve
   \param velocity global vector (n), in-out parameter
   \param reaction global vector (n), in-out parameters
   \param info return 0 if the solution is found
   \param options the solver options
*/
void fc3d_ExtraGradient(FrictionContactProblem* problem, double* reaction, double* velocity,
                        int* info, SolverOptions* options);

/**
   Extra Gradient solver (VI_EG) for friction-contact 3D problem based on a VI
   reformulation

   \param problem the friction-contact 3D problem to solve
   \param velocity global vector (n), in-out parameter
   \param reaction global vector (n), in-out parameters
   \param info return 0 if the solution is found
   \param options the solver options
*/
void fc3d_VI_ExtraGradient(FrictionContactProblem* problem, double* reaction, double* velocity,
                           int* info, SolverOptions* options);

/**
   Hyperplane Projection solver for friction-contact 3D problem based on the De
   Saxce Formulation

   \param problem the friction-contact 3D problem to solve
   \param velocity global vector (n), in-out parameter
   \param reaction global vector (n), in-out parameters
   \param info return 0 if the solution is found
   \param options the solver options
*/
void fc3d_HyperplaneProjection(FrictionContactProblem* problem, double* reaction,
                               double* velocity, int* info, SolverOptions* options);

/**
   solver using PATH (via GAMS) for friction-contact 3D problem based on an AVI
   reformulation

   \param problem the friction-contact 3D problem to solve
   \param velocity global vector (n), in-out parameter
   \param reaction global vector (n), in-out parameters
   \param info return 0 if the solution is found
   \param uoptions the solver options
*/
void fc3d_AVI_gams_path(FrictionContactProblem* problem, double* reaction, double* velocity,
                        int* info, SolverOptions* options);

/**
   solver using PATHVI (via GAMS) for friction-contact 3D problem based on an
   AVI reformulation

   \param problem the friction-contact 3D problem to solve
   \param velocity global vector (n), in-out parameter
   \param reaction global vector (n), in-out parameters
   \param info return 0 if the solution is found
   \param options the solver options
*/
void fc3d_AVI_gams_pathvi(FrictionContactProblem* problem, double* reaction, double* velocity,
                          int* info, SolverOptions* options);

/**
    solver using PATH (via GAMS) for friction-contact 3D problem based on an AVI
    reformulation

    \param problem the friction-contact 3D problem to solve
    \param velocity global vector (n), in-out parameter
    \param reaction global vector (n), in-out parameters
    \param info return 0 if the solution is found
    \param options the solver options
*/
void fc3d_lcp_gams_path(FrictionContactProblem* problem, double* reaction, double* velocity,
                        int* info, SolverOptions* options);

/**
   solver using PATHVI (via GAMS) for friction-contact 3D problem based on an
   AVI reformulation

   \param problem the friction-contact 3D problem to solve
   \param velocity global vector (n), in-out parameter
   \param reaction global vector (n), in-out parameters
   \param info return 0 if the solution is found
   \param options the solver options
*/
void fc3d_lcp_gams_pathvi(FrictionContactProblem* problem, double* reaction, double* velocity,
                          int* info, SolverOptions* options);

void fc3d_nonsmooth_Newton_AlartCurnier_reformulated(FrictionContactProblem* problem,
                                                     double* reaction, double* velocity,
                                                     int* info, SolverOptions* options);

void fc3d_nonsmooth_newton_alart_curnier_reformulated_set_default(SolverOptions* options);

/** Interior point method with a semismooth Newton treatment of the De Saxce term
 *  (s = ||u_T|| as an extra variable) for the friction-contact 3D problem.
 *
 *  Reference:
 *  V. Acary, P. Armand, H. M. Nguyen. Solving contact problems with Coulomb friction using an
 *  interior point algorithm and path following techniques. Computer Methods in Applied
 *  Mechanics and Engineering 461:119227, 2026. doi:10.1016/j.cma.2026.119227,
 *  https://hal.science/hal-05551912
 */
void fc3d_IPM_SNM(FrictionContactProblem* problem, double* reaction, double* velocity,
                  int* info, SolverOptions* options);

void fc3d_IPM_SNM_init(FrictionContactProblem* problem, SolverOptions* options);

void fc3d_IPM_SNM_set_default(SolverOptions* options);

/** \addtogroup SetSolverOptions
 * @{
 */
void fc3d_nsgs_set_default(SolverOptions* options);
void fc3d_nsgs_velocity_set_default(SolverOptions* options);
void fc3d_proximal_set_default(SolverOptions* options);
void fc3d_tresca_fixed_point_set_default(SolverOptions* options);
void fc3d_nonsmooth_newton_alart_curnier_set_default(SolverOptions* options);
void fc3d_de_saxce_fixed_point_set_default(SolverOptions* options);
void fc3d_hyperplane_projection_set_default(SolverOptions* options);
void fc3d_fixed_point_projection_set_default(SolverOptions* options);
void fc3d_extra_gradient_set_default(SolverOptions* options);
void fc3d_nonsmooth_newton_fischer_burmeister_set_default(SolverOptions* options);
void fc3d_alart_curnier_lm_fixed_point_set_default(SolverOptions* options);
void fc3d_nonsmooth_newton_jean_moreau_set_default(SolverOptions* options);
void fc3d_panagiotopoulos_fixed_point_set_default(SolverOptions* options);
void fc3d_admm_set_default(SolverOptions* options);
void fc3d_onecontact_nsn_set_default(SolverOptions* options);
void fc3d_onecontact_nsn_gp_set_default(SolverOptions* options);
void fc3d_poc_set_default(SolverOptions* options);
/** @} */

/* Driver and convenience functions */
int fc3d_driver(FrictionContactProblem* problem, double* reaction, double* velocity,
                SolverOptions* options);

SolverOptions* fc3d_solver_options_create(solver_id_t solver_id);

void fc3d_list_available_solvers(void);

void fc3d_print_solver_info(solver_id_t solver_id);

#if defined(__cplusplus)
}
#endif

#endif
