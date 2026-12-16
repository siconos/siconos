// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef GFC3D_EXISTENCE_H
#define GFC3D_EXISTENCE_H

/*!\file gfc3d_existence.h
 * Numerical check of the sufficient condition for the existence of a solution of a global
 * friction-contact problem (docs/devel/GLOBAL_FRICTION_CONTACT.md#existence).
 *
 * With M symmetric positive definite, a solution exists when there is a velocity v that
 * strictly separates every contact in the sense of Coulomb's dual cone:
 *   H^T v + b in int K*,   K* = prod_c { u : u_N >= mu_c |u_T| }.
 * By conic duality the condition fails exactly when there is a self-stress: contact forces
 * r in K = prod_c { r : mu_c r_N >= |r_T| } (Coulomb's cone; K* above is its dual), r != 0,
 * with H r = 0 and b^T r <= 0 (with b = 0: forces in equilibrium without load, a jammed
 * packing).
 *
 * The check solves, with a primal-dual interior point method (Nesterov-Todd scaling,
 * Mehrotra predictor-corrector), the homogenized margin problem in the friction-scaled
 * variables (P = diag(1, mu_c, mu_c), e = (1, 0, 0) per contact):
 *   min 1/2 v^T M v + 1/2 beta tau^2 - t
 *   s.t. P (H^T v + tau b) - t e in L (Lorentz cones),   tau >= 0.
 * Its optimum is t = eta^2, |(v, tau)| = eta with
 *   eta = max { t : P (H^T v + tau b) - t e in L, v^T M v + beta tau^2 <= 1, tau >= 0 },
 * the largest uniform normal separating speed reachable with unit kinetic energy. eta > 0 if
 * and only if the condition holds (tau > 0: v / tau separates for b itself; tau = 0: H^T v in
 * int K*, hence for every b). When eta = 0, the multiplier r of the cone constraint, with
 * sum_c r_N = 1, is the self-stress certificate. The margin is reported relative to sigma,
 * the largest singular value of M^{-1/2} H P (eta_rel = eta / sigma in [0, 1]);
 * beta = |P b|^2 / sigma^2 makes tau b comparable to H^T v at unit energy.
 */

#include "GlobalFrictionContactProblem.h"
#include "SiconosConfig.h"

/** Outcome of gfc3d_check_existence */
typedef enum {
  /** eta_lower > eta_tol sigma: v strictly separates (the condition holds) */
  GFC3D_EXISTENCE_STRICTLY_FEASIBLE = 0,
  /** eta_upper <= eta_tol sigma: no velocity separates by more than eta_tol sigma; r is a
   * self-stress certificate */
  GFC3D_EXISTENCE_JAMMED = 1,
  /** eta_lower <= eta_tol sigma < eta_upper (the interior point method stopped before
   * deciding), or M is not positive definite */
  GFC3D_EXISTENCE_UNDECIDED = 2
} gfc3d_existence_status;

/** Options of gfc3d_check_existence (gfc3d_existence_options_default) */
typedef struct {
  /** tolerance on the relative residuals and on the complementarity (default 1e-8); a
   * numerical failure (Newton matrix, cones) with residuals below 100 tol still decides */
  double tol;
  /** maximum number of interior point iterations (default 100) */
  int max_iter;
  /** threshold of eta_rel below which the problem is declared jammed (default 1e-8) */
  double eta_tol;
  /** stop when eta_upper - eta_lower <= bracket_tol eta_upper (default 1e-6) */
  double bracket_tol;
  /** 1: ignore b (tau = 0), the condition for b = 0, which implies it for every b (default
   * 0) */
  int homogeneous;
  /** 0 silent, 1 summary, 2 one line per iteration (default 0) */
  int verbose;
} gfc3d_existence_options;

/** Result of gfc3d_check_existence; the arrays are allocated by the check and freed by
 * gfc3d_existence_result_free */
typedef struct {
  gfc3d_existence_status status;
  /** absolute margin eta (velocity per square root of energy) */
  double eta;
  /** eta / sigma */
  double eta_rel;
  /** rigorous bounds eta_lower <= eta <= eta_upper (round-off aside): eta_lower is the margin
   * of the returned v, eta_upper the bound given by the returned r; eta is their midpoint
   * (eta_lower if eta_upper is infinite) */
  double eta_lower, eta_upper;
  /** largest singular value of M^{-1/2} H P */
  double sigma;
  /** weight of tau (0 when b = 0 or homogeneous) */
  double beta;
  /** tau of v: > 0 when the separating velocity needs b */
  double tau;
  /** interior point iterations */
  int iterations;
  /** final relative primal, dual and complementarity residuals */
  double primal_residual, dual_residual, complementarity;
  /** |M - M^T|_F / |M|_F (the symmetric part of M is used) */
  double M_asymmetry;
  /** generalized velocity v of size n with v^T M v + beta tau^2 = 1 and margin eta_lower:
   * H^T v + tau b - eta_lower e in K* (divide by tau for a velocity separating with b) */
  double* v;
  /** certificate r of size 3 nc in K, original variables, sum of the normal components 1:
   * it bounds eta by eta_upper; when jammed, a self-stress (H r ~ 0, b^T r <= 0) */
  double* r;
  /** |H r|_{M^-1} / sigma (relative residual of the certificate, = eta_rel at optimum) */
  double certificate_residual;
  /** b^T r */
  double b_dot_r;
  /** number of contacts with r_N > 1e-6 max r_N (size of the jammed cluster when eta = 0) */
  int support;
} gfc3d_existence_result;

#if defined(__cplusplus) && !defined(BUILD_AS_CPP)
extern "C" {
#endif

/** Default options: tol 1e-8, max_iter 100, eta_tol 1e-8, bracket_tol 1e-6, homogeneous 0,
 * verbose 0
 * \param options the options to set
 */
void gfc3d_existence_options_default(gfc3d_existence_options* options);

/** Check the sufficient condition for the existence of a solution of a 3D global
 * friction-contact problem (see the file documentation).
 * \param problem the problem (dimension 3; M is used through its symmetric part, which must
 *        be positive definite; M and H are not modified)
 * \param options the options (NULL: the defaults)
 * \param[out] result the outcome; its arrays must be freed by gfc3d_existence_result_free
 * \return 0 on success, 1 on failure (dimension, memory, M not positive definite): then
 *         result->status is GFC3D_EXISTENCE_UNDECIDED
 */
int gfc3d_check_existence(GlobalFrictionContactProblem* problem,
                          const gfc3d_existence_options* options,
                          gfc3d_existence_result* result);

/** Free the arrays of a result
 * \param result the result
 */
void gfc3d_existence_result_free(gfc3d_existence_result* result);

#if defined(__cplusplus) && !defined(BUILD_AS_CPP)
}
#endif

#endif
