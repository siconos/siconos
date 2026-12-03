// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef MIXEDPROBLEM_NSN_H
#define MIXEDPROBLEM_NSN_H

/*!\file MixedProblem_nsn.h
 * \brief Global semi-smooth Newton method for MixedProblem (SICONOS_MIXED_NSN).
 */

#include "MixedProblem.h"
#include "SiconosConfig.h"

#if defined(__cplusplus) && !defined(BUILD_AS_CPP)
extern "C" {
#endif

/**
 * Global semi-smooth Newton method on the natural map of a MixedProblem (generalization of
 * PLASTICITY_2D_NSN): for each element e, Phi_e(z) = z_e - P_{K_e}(z_e - rho_e v_e(w)),
 * w = M z + q, v_e the modified rate (De Saxce term mu |w_T| for friction, dilatancy theta
 * |w_T| for Drucker-Prager), K_e the 2D/3D Coulomb cone (the Drucker-Prager cone with
 * eta = theta = mu), the Drucker-Prager cone (translated by the cohesion), the Von Mises
 * cylinder or ball. Generalized Jacobian H = (I - J_P) + blockdiag(J_P R G) M (sparse LU).
 * rho_e = c ||M_ee^{-1}||_2 (iparam[SICONOS_MIXED_NSN_IPARAM_RHO_STRATEGY], c =
 * dparam[SICONOS_MIXED_NSN_DPARAM_RHO_FACTOR] for the full steps). Globalization
 * (iparam[SICONOS_MIXED_NSN_IPARAM_GLOBALIZATION]): full Newton steps with a watchdog
 * (default; if c > 1, full steps with c = 1 after a first phase without convergence), then a
 * merit function (QP objective when all the elements are associated and M is symmetric,
 * 1/2 ||Phi||^2 with Armijo and Levenberg-Marquardt fallback otherwise). Stopping test:
 * mixedProblem_compute_error <= dparam[SICONOS_MIXED_DPARAM_TOL]. Rolling-friction blocks
 * are not supported. The problem must be in the variables of the solvers (called by
 * mixedProblem_driver, which performs the change of variables).
 * See docs/devel/MIXED_PROBLEMS.md.
 *
 * \param[in] problem the MixedProblem
 * \param[in,out] z initial guess / solution
 * \param[out] w w = M z + q
 * \param[out] info 0 if converged
 * \param[in,out] options solver options (SICONOS_MIXED_NSN)
 */
void mixedProblem_NSN(MixedProblem* problem, double* z, double* w, int* info,
                      SolverOptions* options);

/**
 * Default options of SICONOS_MIXED_NSN: those of the mixed solvers (error scaling), 100
 * iterations, tolerance 1e-10, and the options of PLASTICITY_2D_NSN (watchdog,
 * Levenberg-Marquardt fallback) except the rho factor of the full steps: 1 (10 for
 * PLASTICITY_2D_NSN; with contacts the full steps with c = 10 cycle between active sets).
 *
 * \param[in] problem the MixedProblem
 * \param[in,out] options the options (allocated by the caller, filled here)
 */
void mixedProblem_NSN_set_default_solver_options(MixedProblem* problem,
                                                 SolverOptions* options);

/**
 * Default parameters of SICONOS_MIXED_NSN (those of
 * mixedProblem_NSN_set_default_solver_options) in options whose iparam and dparam are
 * allocated: the set_default of the solver registry, solver_options_create(SICONOS_MIXED_NSN)
 * gives the same options.
 *
 * \param[in,out] options solver options structure
 */
void mixedProblem_NSN_set_default(SolverOptions* options);

#if defined(__cplusplus) && !defined(BUILD_AS_CPP)
}
#endif

#endif /* MIXEDPROBLEM_NSN_H */
