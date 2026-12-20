// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef NESTEROV_MOMENTUM_H
#define NESTEROV_MOMENTUM_H

/** \file nesterov_momentum.h
 *  Nesterov momentum shared by the accelerated solvers (fc3d_apgd(), the acceleration of the
 *  NSGS sweeps, fc3d_nsgs_acceleration.h), docs/devel/FRICTION_CONTACT.md#acceleration.
 *
 *  The sequence of FISTA / APGD (Mazhar et al. 2015, Alg. 1) in the theta form:
 *  \f$ \theta_{k+1} = (-\theta_k^2 + \theta_k \sqrt{\theta_k^2 + 4})/2 \f$, i.e.
 *  \f$ \theta_{k+1}^2 = (1 - \theta_{k+1}) \theta_k^2 \f$, and the extrapolation coefficient
 *  \f$ \beta_k = \theta_k (1 - \theta_k)/(\theta_k^2 + \theta_{k+1}) \f$, equal to
 *  \f$ (t_k - 1)/t_{k+1} \f$ with \f$ t = 1/\theta \f$ (the tau form of fc3d_admm()).
 *  The point of the next iteration is \f$ y = x_{k+1} + \beta_k (x_{k+1} - x_k) \f$.
 *
 *  Restart (theta = 1, beta = 0): adaptive rules of O'Donoghue and Candès (2015), chosen by
 *  the solver: the gradient rule \f$ g^T(x_{k+1} - x_k) > 0 \f$ (APGD) or the function rule
 *  on an error (nesterov_momentum_function_restart(), NSGS).
 */

#include <float.h>  // for DBL_MAX
#include <math.h>   // for sqrt

/** State of the momentum */
typedef struct {
  double theta; /**< current theta (1 at a start or a restart) */
  double e_old; /**< error of the last iterate (function restart), DBL_MAX at the start */
  int restarts; /**< number of restarts */
} NesterovMomentum;

/** Start: theta = 1, no previous error. */
static inline void nesterov_momentum_init(NesterovMomentum* m) {
  m->theta = 1.0;
  m->e_old = DBL_MAX;
  m->restarts = 0;
}

/** Advance the sequence: theta_k -> theta_{k+1}. \return beta_k */
static inline double nesterov_momentum_advance(NesterovMomentum* m) {
  const double theta = m->theta;
  const double theta_n = 0.5 * (-theta * theta + theta * sqrt(theta * theta + 4.0));
  const double beta = theta * (1.0 - theta) / (theta * theta + theta_n);
  m->theta = theta_n;
  return beta;
}

/** Restart: theta = 1 (the next point is the new iterate, beta = 0). */
static inline void nesterov_momentum_restart(NesterovMomentum* m) {
  m->theta = 1.0;
  m->restarts++;
}

/** Function restart on an error e of the new iterate: restart if e > e_old, otherwise
    advance the sequence. \return beta (0 after a restart) */
static inline double nesterov_momentum_function_restart(NesterovMomentum* m, double e) {
  const double e_old = m->e_old;
  m->e_old = e;
  if (e > e_old) {
    nesterov_momentum_restart(m);
    return 0.0;
  }
  return nesterov_momentum_advance(m);
}

#endif
