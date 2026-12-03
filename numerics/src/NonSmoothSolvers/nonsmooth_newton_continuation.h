// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef NONSMOOTH_NEWTON_CONTINUATION_H
#define NONSMOOTH_NEWTON_CONTINUATION_H

/*!\file nonsmooth_newton_continuation.h
 * \brief Continuation on q of the semi-smooth Newton solvers of the problems
 * \f$ 0 \in w + N_K(z) \f$-like, \f$ w = M z + q \f$ (PLASTICITY_2D_NSN, SICONOS_MIXED_NSN).
 *
 * The semi-smooth Newton iteration linearizes the projection on K around the current
 * partition of the elements (inside K, on its boundary, at the apex...). When the solution
 * of the step is far from the warm start in that sense (FEM plasticity: large load increment
 * compared with the element size, a thousand elements turning plastic in one step), the full
 * Newton steps overshoot, the merit phases stall and the solver fails although each problem
 * has a solution.
 *
 * Any z_0 in K solves the problem with \f$ q_0 = -M z_0 \f$ (w = 0 is in every normal cone
 * and, for the natural maps with a De Saxcé or dilatancy term, the modified w vanishes as
 * well). The continuation solves the problems
 * \f[ q(t) = q_0 + t\,(q - q_0), \qquad z_0 = P_K(z_{\rm warm}), \f]
 * from t = 0 to 1, each one warm-started from the solution of the previous one: the
 * increment of t (1/2 at first) is halved when a solve fails and doubled when it converges,
 * down to a smallest increment. The last problem is the given one (q itself, not q(1)
 * evaluated in floating point), so the result solves the original problem: the continuation
 * only changes the path of the Newton iterations, not the problem (unlike a subdivision of
 * the time step).
 *
 * Sequence (nonsmooth_newton_continuation):
 * 1. a first solve from the warm start with at most first_max_iter iterations;
 * 2. on failure, the continuation, each solve with at most first_max_iter iterations, but
 *    max_iter for the solves of the given problem (t = 1);
 * 3. if the continuation does not reach t = 1, a last solve from the warm start with
 *    max_iter iterations (the behaviour without continuation, so a problem solved before is
 *    still solved).
 *
 * See docs/devel/PLASTICITY.md, "Continuation on q".
 */

#include "NumericsFwd.h"  // for NumericsMatrix

#if defined(__cplusplus)
extern "C" {
#endif

/** solve the problem with the vector q from the warm start z.
 *  \param data the data of the solver
 *  \param q the vector q of the problem to solve (the given q or q(t))
 *  \param[in,out] z warm start, solution (or best iterate) on return
 *  \param[out] w w = M z + q (or the output of the solver)
 *  \param max_iter the largest number of iterations
 *  \param[out] iterations the number of iterations done
 *  \param[out] error the error of the solution
 *  \return 0 if the solver converged
 */
typedef int (*nonsmooth_newton_continuation_solve)(void* data, double* q, double* z, double* w,
                                                   int max_iter, int* iterations,
                                                   double* error);

/** projection of z on K (in place) */
typedef void (*nonsmooth_newton_continuation_project)(void* data, double* z);

/** statistics of a call of nonsmooth_newton_continuation */
typedef struct {
  /** number of solves of the continuation (first and last solves excluded) */
  int solves;
  /** number of solves of the continuation that failed */
  int failed;
  /** the largest t reached (1: solved by the continuation, 0 when it was not used) */
  double t;
  /** total number of iterations (all the solves) */
  int iterations;
  /** 1 if the continuation was used (the first solve failed) */
  int used;
} NonsmoothNewtonContinuationStats;

/** Default of the largest number of iterations of the first solve and of the intermediate
 *  solves of the continuation (t < 1): a few phases of the watchdog of the Newton solvers. */
#define NONSMOOTH_NEWTON_CONTINUATION_FIRST_MAX_ITER 50

/** Default smallest increment of t */
#define NONSMOOTH_NEWTON_CONTINUATION_MIN_INCREMENT (1.0 / 64.0)

/** first solve, continuation on q if it fails, then a last solve with max_iter iterations
 *  if the continuation fails (see the description of the file).
 *  \param n size of z, w and q
 *  \param M the matrix M (w = M z + q), used for q_0 = -M P_K(z_warm)
 *  \param q the vector q of the problem
 *  \param[in,out] z warm start, solution (or best iterate) on return
 *  \param[out] w as returned by solve for the result
 *  \param solve the solver
 *  \param project the projection on K
 *  \param data data passed to solve and project
 *  \param first_max_iter largest number of iterations of the first solve and of the solves of
 *  the continuation with t < 1 (<= 0 or >= max_iter: max_iter)
 *  \param max_iter largest number of iterations of the solves of the given problem (t = 1)
 *  and of the last solve
 *  \param min_increment smallest increment of t (<= 0: the default)
 *  \param[out] error the error of the result
 *  \param[out] stats statistics (may be NULL)
 *  \return 0 if the result solves the problem (the info of the last solve otherwise)
 */
int nonsmooth_newton_continuation(int n, NumericsMatrix* M, double* q, double* z, double* w,
                                  nonsmooth_newton_continuation_solve solve,
                                  nonsmooth_newton_continuation_project project, void* data,
                                  int first_max_iter, int max_iter, double min_increment,
                                  double* error, NonsmoothNewtonContinuationStats* stats);

#if defined(__cplusplus)
}
#endif

#endif
