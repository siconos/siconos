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
   W = H^T M^{-1} H, q_red = H^T M^{-1} q + b), up to rounding, without forming W. The
   global velocity v = M^{-1}(q + H r) is kept up to date: for contact i the local problem
   is built from W_ii = H_i^T Z_i and q_i = H_i^T v + b_i - W_ii r_i, and after a change
   delta_i of the reaction, v += Z_i delta_i, with Z = M^{-1} H computed once (sparse, exact
   nonzeros: as sparse as H for a block-diagonal M, one LU factorization and 3 solves per
   contact otherwise, or problem->M_inverse when given). The loop, the options and the local
   solvers are those of fc3d_nsgs(); the error during the iterations is the one of the
   reduced problem (fc3d_compute_error_given_Mz()), the final one is gfc3d_compute_error().
   See docs/devel/GFC3D_NSGS_VELOCITY.md.

   \param problem the global friction-contact 3D problem to solve
   \param[in,out] reaction the reaction r (m = 3 nc), initial guess and solution
   \param[out] velocity the local velocity u = H^T v + b (m)
   \param[out] globalVelocity the global velocity v (n)
   \param[out] info 0 if the solution is found
   \param options the options of fc3d_nsgs() and
   iparam[SICONOS_GLOBAL_FRICTION_3D_NSGS_IPARAM_RECOMPUTE_V]: v recomputed from r every k
   sweeps (0: never; default 1)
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

/* This routine is a short version of gfc3d_IPM. It allows to solve the convex model with fixed
 * barrier parameter and s parameter. Param s will be updated (s = || u_bar ||) according to
 * different strategies. SICONOS_FRICTION_3D_IPM_IPARAM_UPDATE_S_EXTERNAL: after solving the
 * system with a desired tolerance SICONOS_FRICTION_3D_IPM_IPARAM_UPDATE_S_INTERNAL: at each
 * iteration Currently, gfc3d_IPM_fixed solves the optimaltily system under format 2X2_QPH
 * (more detail in the paper/documentation) 03 inputs reaction, velocity, globalVelocity must
 * be assigned values before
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

/*
 * Info to complete
 */
void gfc3d_IPM_SNM(GlobalFrictionContactProblem* problem, double* reaction, double* velocity,
                   double* globalVelocity, int* info, SolverOptions* options);

void gfc3d_IPM_SNM_set_default(SolverOptions* options);

void gfc3d_ipm_snm_wr(GlobalFrictionContactProblem* problem, double* reaction,
                      double* velocity, double* globalVelocity, int* info,
                      SolverOptions* options);

/** \addtogroup SetSolverOptions
 * @{
 */
void gfc3d_nonsmooth_newton_alart_curnier_set_default(SolverOptions* options);
void gfc3d_alart_curnier_lm_fixed_point_set_default(SolverOptions* options);
void gfc3d_alternating_direction_method_of_multipliers_set_default(SolverOptions* options);

void gfc3d_ADMM(GlobalFrictionContactProblem* problem, double* reaction, double* velocity,
                double* globalVelocity, int* info, SolverOptions* options);

void gfc3d_ADMM_init(GlobalFrictionContactProblem* problem, SolverOptions* options);

void gfc3d_ADMM_free(GlobalFrictionContactProblem* problem, SolverOptions* options);

/** solver based on Interior Point Method (IPM) for friction-contact 3D problem based on an AVI
 * reformulation Vincent Acary, Paul Armand, Hoang Minh NGUYEN. High-accuracy computation of
 * rolling friction contact problems. 2022. https://hal.inria.fr/hal-03741048
 */
void gfc3d_IPM(GlobalFrictionContactProblem* problem, double* reaction, double* velocity,
               double* globalVelocity, int* info, SolverOptions* options);

void gfc3d_IPM_free(GlobalFrictionContactProblem* problem, SolverOptions* options);

void gfc3d_ipm_set_default(SolverOptions* options);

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
