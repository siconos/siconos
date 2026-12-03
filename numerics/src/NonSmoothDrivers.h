// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*!\file NonSmoothDrivers.h
  This file provides all generic functions (drivers), interfaces to the different formulations
  for Non-Smooth Problems available in Numerics.

  \todo solve_qp does not exist

  Use fc3d tools.
*/
#ifndef NonSmoothSolvers_H
#define NonSmoothSolvers_H

#include <stddef.h>  // size_t

#include "GlobalMixedProblem.h"
#include "GlobalPlasticityProblem.h"
#include "NumericsFwd.h"
#include "PlasticityProblem.h"

#if defined(__cplusplus)
extern "C" {
#endif

/**
    General interface to solvers for Linear Complementarity Problems

    \param[in] problem the LinearComplementarityProblem structure which handles the problem
   (M,q) \param[in,out] z a n-vector of doubles which contains the solution of the problem.
    \param[in,out] w a n-vector of doubles which contains the solution of the problem.
    \param[in,out] options structure used to define the solver(s) and their parameters
    \return info termination value
    - 0 : successful
    - >0 : otherwise see each solver for more information about the log info
*/
int linearComplementarity_driver(LinearComplementarityProblem* problem, double* z, double* w,
                                 SolverOptions* options);

/**
   General interface to solver for MLCP problems

   \param[in] problem the MixedLinearComplementarityProblem structure which handles the problem
   (M,q) \param[in,out] z a m+n-vector of doubles which contains the solution of the problem.
   \param[in,out] w a m+n-vector of doubles which contains the solution of the problem.
   \param[in,out] options structure used to define the solver(s) and their parameters
   \return info termination value,

   - 0 : successful
   - >0 : otherwise see each solver for more information about the log info
   \todo Sizing the regularization parameter and apply it only on null diagnal term
*/
int mlcp_driver(MixedLinearComplementarityProblem* problem, double* z, double* w,
                SolverOptions* options);

/**
   General interface to solvers for friction-contact 2D problem

   \param[in] problem the structure which handles the Friction-Contact problem
   \param[in,out] reaction global vector (n)
   \param[in,out] velocity global vector (n)
   \param[in,out] options structure used to define the solver(s) and their parameters
   \return result (0 if successful otherwise 1).
*/
int fc2d_driver(FrictionContactProblem* problem, double* reaction, double* velocity,
                SolverOptions* options);

/**
    General interface to solvers for friction-contact 3D problem

    \param[in] problem the structure which handles the Friction-Contact problem
    \param[in,out] reaction global vector (n)
    \param[in,out] velocity global vector (n)
    \param[in,out] options structure used to define the solver(s) and their parameters
    \return result (0 if successful otherwise 1).
*/
int fc3d_driver(FrictionContactProblem* problem, double* reaction, double* velocity,
                SolverOptions* options);

/**
   General interface to solvers for rolling friction-contact 3D problem

   \param[in] problem the structure which handles the Friction-Contact problem
   \param[in,out] reaction global vector (n)
   \param[in,out] velocity global vector (n)
   \param[in,out] options structure used to define the solver(s) and their parameters
   \return result (0 if successful otherwise 1).
*/
int rolling_friction_3d_driver(RollingFrictionContactProblem* problem, double* reaction,
                               double* velocity, SolverOptions* options);

/**
   General interface to solvers for rolling friction-contact 2D problem

   \param[in] problem the structure which handles the Friction-Contact problem
   \param[in,out] reaction global vector (n)
   \param[in,out] velocity global vector (n)
   \param[in,out] options structure used to define the solver(s) and their parameters
   \return result (0 if successful otherwise 1).
*/
int rolling_friction_2d_driver(RollingFrictionContactProblem* problem, double* reaction,
                               double* velocity, SolverOptions* options);

/**
   General interface to solvers for cohesive friction-contact 3D problem

   \param[in] problem the structure which handles the Cohesive Friction-Contact problem
   \param[in,out] reaction global vector (n)
   \param[in,out] velocity global vector (n)
   \param[in,out] options structure used to define the solver(s) and their parameters
   \return result (0 if successful otherwise 1).
*/
int cohesive_friction_3d_driver(CohesiveFrictionContactProblem* problem, double* reaction,
                                double* velocity, SolverOptions* options);

/**
   General interface to solvers for global friction-contact 2D problem

   \param[in] problem the structure which handles the Friction-Contact problem
   \param[in,out] reaction global vector (n)
   \param[in,out] velocity global vector (n)
   \param[in,out] globalVelocity global vector
   \param[in,out] options structure used to define the solver(s) and their parameters
   \return result (0 if successful otherwise 1).
*/
int gfc2d_driver(GlobalFrictionContactProblem* problem, double* reaction, double* velocity,
                 double* globalVelocity, SolverOptions* options);

/**
   General interface to solvers for global friction-contact 3D problem

   \param[in] problem the structure which handles the Friction-Contact problem
   \param[in,out] reaction global vector (n)
   \param[in,out] velocity global vector (n)
   \param[in,out] globalVelocity global vector
   \param[in,out] options structure used to define the solver(s) and their parameters
   \return result (0 if successful otherwise 1).
*/
int gfc3d_driver(GlobalFrictionContactProblem* problem, double* reaction, double* velocity,
                 double* globalVelocity, SolverOptions* options);

/**
   General interface to solvers for global rolling friction-contact 3D problem

   \param[in] problem the structure which handles the Friction-Contact problem
   \param[in,out] reaction global vector (n)
   \param[in,out] velocity global vector (n)
   \param[in,out] options structure used to define the solver(s) and their parameters
   \return result (0 if successful otherwise 1).
*/
int global_rolling_friction_3d_driver(GlobalRollingFrictionContactProblem* problem,
                                      double* reaction, double* velocity,
                                      double* globalVelocity, SolverOptions* options);

/**
    General interface to solvers for friction-contact 3D problem

    \param[in] problem the structure which handles the Friction-Contact problem
    \param[in,out] x global vector (n)
    \param[in,out] w global vector (n)
    \param[in,out] options structure used to define the solver(s) and their parameters
    \return result (0 if successful otherwise 1).
 */
int variationalInequality_driver(VariationalInequality* problem, double* x, double* w,
                                 SolverOptions* options);

/**
    General interface to solvers for Affine Variational Inequalities (AVI)

    \param[in] problem the AffineVariationalInequalities structure which handles the problem
   (M,q) \param[in,out] z a n-vector of doubles which contains the solution of the problem.
    \param[in,out] w a n-vector of doubles which contains the solution of the problem.
    \param[in,out] options structure used to define the solver(s) and their parameters
    \return info termination value
    - 0 : successful
    - >0 : otherwise see each solver for more information about the log info
*/
int avi_driver(AffineVariationalInequalities* problem, double* z, double* w,
               SolverOptions* options);

/**
   General interface to solver for MCP problems

   \param[in] problem the MixedComplementarityProblem_old structure which handles the problem
   \param[in,out] z a m+n-vector of doubles which contains the solution of the problem.
   \param[in,out] w a m+n-vector of doubles which contains the solution of the problem.
   \param[in,out] options structure used to define the solver(s) and its(their) parameters
   \return info termination value  0 : successful, else error.
*/
int mcp_old_driver(MixedComplementarityProblem_old* problem, double* z, double* w,
                   SolverOptions* options);

/**
   General interface to solver for MCP problems -- new version

   \param[in] problem the MixedComplementarityProblem structure which handles the problem
   \param[in,out] z a m+n-vector of doubles which contains the solution of the problem.
   \param[in,out] w a m+n-vector of doubles which contains the solution of the problem.
   \param[in,out] options structure used to define the solver(s) and its(their) parameters
   \return info termination value  0 : successful, else error.
*/
int mcp_driver(MixedComplementarityProblem* problem, double* z, double* w,
               SolverOptions* options);

/**
   General interface to solver for NCP problems

   \param[in] problem the NonlinearComplementarityProblem structure which handles the problem
   \param[in,out] z a n-vector of doubles which contains the solution of the problem.
   \param[in,out] F a n-vector of doubles which contains value of the function evaluated at the
   solution of the problem. \param[in,out] options structure used to define the solver(s) and
   its(their) parameters \return info termination value  0 : successful, else error
*/
int ncp_driver(NonlinearComplementarityProblem* problem, double* z, double* F,
               SolverOptions* options);

/**
   General interface to solvers for SOCLCP problem

   \param[in] problem the structure which handles the Friction-Contact problem
   \param[in,out] r global vector (n)
   \param[in,out] v global vector (n)
   \param[in,out] options structure used to define the solver(s) and their parameters
   \return result (0 if successful otherwise 1).
*/
int soclcp_driver(SecondOrderConeLinearComplementarityProblem* problem, double* r, double* v,
                  SolverOptions* options);

/**
    General interface to solvers for Mohr Coulomb 2D problem

    \param[in] problem the structure which handles the Friction-Contact problem
    \param[in,out] stress global vector (n)
    \param[in,out] plastic_strain_rate global vector (n)
    \param[in,out] options structure used to define the solver(s) and their parameters
    \return result (0 if successful otherwise 1).
*/
int plasticity_2d_driver(PlasticityProblem* problem, double* stress,
                         double* plastic_strain_rate, SolverOptions* options);

/**
    General interface to the solvers of the mixed problems (MixedProblem: friction, rolling
    friction and plasticity blocks sharing M and q), SICONOS_MIXED_NSGS or SICONOS_MIXED_NSN.
    Implemented in MixedProblems/MixedProblem_driver.c (see also MixedProblem.h).

    \param[in] problem the MixedProblem
    \param[in,out] z initial guess (warm start; z = 0 for a cold start) / solution
    \param[out] w w = M z + q
    \param[in,out] options structure used to define the solver and its parameters
    \return 0 if successful, otherwise 1 or an error code
*/
int mixedProblem_driver(MixedProblem* problem, double* z, double* w, SolverOptions* options);

int fc3d_LmgcDriver(double* reaction, double* velocity, double* q, double* mu, double* W,
                    size_t* row, size_t* column, size_t nc, size_t nb, int solver_id,
                    double tolerance, int itermax, int verbose, int outputFile,
                    int freq_output, int ndof);

/**
   LMGC interface to solvers for global friction-contact 3D problem

   \param[in,out] reaction global vector (nc*3)
   \param[in,out] velocity global vector (nc*3)
   \param[in,out] globalVelocity global velocity vector (n)
   \param[in] q global vector (n)
   \param[in] b global vector (nc*3)
   \param[in] mu global vector (nc)
   \param[in] Mdata the sparse matrix in coordinate format
   \param[in] nzM number of non zeros in Mdata
   \param[in] rowM  row indices of M
   \param[in] colM  column indices of M
   \param[in] Hdata the sparse matrix in coordinate format
   \param[in] nzH number of non zeros in Hdata
   \param[in] rowH  row indices of H
   \param[in] colH  column indices of H
   \param[in] n size of global velocity
   \param[in] nc number of contacts
   \param[in] solver_id id an int to be mapped to actual solver in Numerics
   \param[in] isize sive of integer parameters array
   \param[in] iparam integer parameters array
   \param[in] dsize sive of double parameters array
   \param[in] dparam double parameters array
   \param[in] verbose level 0 : nothing, 1: mid level 2: high level
   \param[in] outputFile outputFile option 0 : nothing 1 : C file , 1 :  dat file 3: FCLIB HDF5
   file if FCLIB is found \param[in] freq_output \return result (0 if successful otherwise 1).

 */
int gfc3d_LmgcDriver(double* reaction, double* velocity, double* globalVelocity, double* q,
                     double* b, double* mu, double* Mdata, size_t nzM, size_t* rowM,
                     size_t* colM, double* Hdata, size_t nzH, size_t* rowH, size_t* colH,
                     size_t n, size_t nc, int solver_id, size_t isize, int* iparam,
                     size_t dsize, double* dparam, int verbose, int outputFile,
                     int freq_output);

/**
   General interface to solver for relay problems

   \param[in] problem the RelayProblem structure which handles the problem (M,q)
   \param[in,out] z a n-vector of doubles which contains the solution of the problem.
   \param[in,out] w a n-vector of doubles which contains the solution of the problem.
   \param[in,out] options structure used to define the solver(s) and its (their) parameters
   \return info termination value

   - 0 : successful
   - >0 : otherwise see each solver for more information about the log info
*/
int relay_driver(RelayProblem* problem, double* z, double* w, SolverOptions* options);

#if defined(__cplusplus)
}
#endif

#endif
