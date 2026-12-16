// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef FC3D_NSGS_HOOKS_H
#define FC3D_NSGS_HOOKS_H

/** \file fc3d_nsgs_hooks.h
 *  Hooks of the fc3d NSGS loop, for solvers that run the same iterations without
 *  an assembled Delassus matrix W.
 *
 *  fc3d_nsgs_with_hooks() is fc3d_nsgs() (same order of the contacts, shuffle, relaxation,
 *  freezing, filtering, error evaluation and local solvers) with calls to the hooks:
 *  - start_sweep(data, iter, reaction): at the beginning of each sweep;
 *  - before_local(data, contact, reaction): before the local problem of a contact is built
 *    from problem->M and problem->q;
 *  - reaction_changed(data, contact, r_old, reaction): after every write of the reaction of
 *    a contact (r_old is its previous value);
 *  - compute_error: replaces the full error function of the local solver.
 *
 *  The velocity-update NSGS of the global problem (gfc3d_nsgs()) gives a problem whose M
 *  holds only the diagonal blocks W_ii and whose q is rewritten by before_local:
 *  q_i = q_i^{red} + sum_{j != i} W_ij r_j, which is what the local problem needs.
 *  See docs/devel/GLOBAL_FRICTION_CONTACT.md#nsgs-velocity.
 */

#include "Friction_tools.h"  // for ComputeErrorPtr
#include "NumericsFwd.h"     // for FrictionContactProblem, SolverOptions

#if defined(__cplusplus)
extern "C" {
#endif

/** Hooks of fc3d_nsgs_with_hooks(); every member except data may be NULL. */
typedef struct FC3D_NSGS_Hooks {
  /** user data passed to the hooks */
  void* data;
  /** called at the beginning of each sweep (iter starts at 1) */
  void (*start_sweep)(void* data, int iter, const double* reaction);
  /** called before the local problem of a contact is built */
  void (*before_local)(void* data, int contact, const double* reaction);
  /** called after the reaction of a contact has been written (r_old: previous value) */
  void (*reaction_changed)(void* data, int contact, const double* r_old,
                           const double* reaction);
  /** full error function, replaces the one of the local solver */
  ComputeErrorPtr compute_error;
} FC3D_NSGS_Hooks;

/** fc3d_nsgs() with hooks (NULL: fc3d_nsgs()).
 *
 *  \param problem the friction-contact problem
 *  \param[in,out] reaction the reaction (initial guess, solution)
 *  \param[in,out] velocity the velocity
 *  \param[out] info 0 if the solver converged
 *  \param options the options of fc3d_nsgs()
 *  \param hooks the hooks, or NULL
 */
void fc3d_nsgs_with_hooks(FrictionContactProblem* problem, double* reaction, double* velocity,
                          int* info, SolverOptions* options, const FC3D_NSGS_Hooks* hooks);

#if defined(__cplusplus)
}
#endif

#endif
