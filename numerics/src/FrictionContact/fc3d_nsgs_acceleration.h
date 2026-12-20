// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef FC3D_NSGS_ACCELERATION_H
#define FC3D_NSGS_ACCELERATION_H

/** \file fc3d_nsgs_acceleration.h
 *  Acceleration of the sweeps of fc3d_nsgs() (internal to fc3d_nsgs.c), option
 *  iparam[SICONOS_FRICTION_3D_NSGS_IPARAM_ACCELERATION]: one sweep is a map r -> T(r), and
 *  - Nesterov: r+ = T(y), y+ = r+ + beta (r+ - r), beta of APGD/FISTA, restart (theta = 1,
 *    y = r+) when the full error grows; switch to W plain sweeps when, over the last W sweeps
 *    (iparam ACCELERATION_WINDOW), more than W/3 restarts happened and the best error did not
 *    go below 0.99 x its reference (the extrapolation harms: FEM problems, where the NSGS
 *    error is not monotone), then back to the extrapolation;
 *  - Anderson (type II, memory m): the next sweep starts from P_K(T(x) - dX gamma), gamma the
 *    least-squares coefficients of the last m differences of f = T(x) - x, accepted only if
 *    its full error is below that of T(x) (otherwise T(x) and the memory is cleared).
 *  The full error (computeError, one product with W) is evaluated after each sweep and is the
 *  convergence test; the best iterate is returned. docs/devel/FRICTION_CONTACT.md#nsgs-acc
 */

#include "Friction_tools.h"     // for ComputeErrorPtr
#include "NumericsFwd.h"        // for FrictionContactProblem, SolverOptions
#include "fc3d_nsgs_hooks.h"    // for FC3D_NSGS_Hooks
#include "nesterov_momentum.h"  // for NesterovMomentum

#if defined(__cplusplus)
extern "C" {
#endif

/** State of the acceleration of the NSGS sweeps */
typedef struct {
  int type;                  /**< SICONOS_FRICTION_3D_NSGS_ACCELERATION value */
  int n;                     /**< size of the reaction */
  int nc;                    /**< number of contacts */
  int memory;                /**< Anderson memory m */
  int count;                 /**< rejected candidates (Anderson) */
  NesterovMomentum momentum; /**< Nesterov momentum and its restarts */
  int sweeps;                /**< number of sweeps done */
  int window;                /**< fallback window W (0: no fallback) */
  char* restarted;           /**< restart flags of the last W sweeps (ring buffer) */
  int restarts_in_window;    /**< number of flags set in restarted */
  double e_ref;              /**< reference of the best error (fallback test) */
  int sweep_ref;             /**< sweep where e_ref was set */
  int sweep_switch;          /**< sweep of the last switch */
  int plain;                 /**< 1: plain sweeps (Nesterov switched off), 0: extrapolation */
  int fallback;              /**< number of switches to plain sweeps */
  double e_best;             /**< error of the best iterate */
  double* best;              /**< best iterate */
  double* prev;  /**< previous sweep result (Nesterov) / sweep start x (Anderson) */
  double* work;  /**< work vector */
  int nhist;     /**< number of stored pairs (Anderson) */
  double** X;    /**< history of T(x) (Anderson), memory + 1 vectors */
  double** F;    /**< history of f = T(x) - x (Anderson), memory + 1 vectors */
  double* small; /**< least-squares system (Anderson), memory (memory + 2) doubles */
} FC3D_NSGS_Acceleration;

/** Resolve SICONOS_FRICTION_3D_NSGS_ACCELERATION_AUTO for a global solver (GFC3D_NSGS,
 *  GFC3D_NSGS_WR): NESTEROV when rigid_bodies, NONE otherwise; other values unchanged.
 *  \param options the options of fc3d_nsgs()
 *  \param rigid_bodies 1 if M is the mass matrix of rigid bodies (gfc3d_rigid_bodies_mass())
 *  \return the previous value, to be restored (options belong to the caller) */
int fc3d_nsgs_acceleration_resolve_auto(SolverOptions* options, int rigid_bodies);

/** Initialize from the options. \return 1 if an acceleration is selected, 0 otherwise. */
int fc3d_nsgs_acceleration_init(FC3D_NSGS_Acceleration* acc, int nc, SolverOptions* options,
                                const double* reaction);

/** After a sweep: reaction = T(start point). Computes the full error of T(start point)
    (velocity filled), then writes the start point of the next sweep in reaction (hooks
    notified per contact). \return 0 if the error is below tolerance (reaction = T(start)). */
int fc3d_nsgs_acceleration_step(FC3D_NSGS_Acceleration* acc, FrictionContactProblem* problem,
                                SolverOptions* options, ComputeErrorPtr computeError,
                                double* reaction, double* velocity, double tolerance,
                                double* error, const FC3D_NSGS_Hooks* hooks);

/** End: the best iterate in reaction (hooks notified), its error and velocity. */
void fc3d_nsgs_acceleration_finish(FC3D_NSGS_Acceleration* acc,
                                   FrictionContactProblem* problem, SolverOptions* options,
                                   ComputeErrorPtr computeError, double* reaction,
                                   double* velocity, double tolerance, double* error,
                                   const FC3D_NSGS_Hooks* hooks);

/** Free the work arrays. */
void fc3d_nsgs_acceleration_free(FC3D_NSGS_Acceleration* acc);

#if defined(__cplusplus)
}
#endif

#endif
