// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef GLOBALMIXEDPROBLEM_H
#define GLOBALMIXEDPROBLEM_H

/*!\file GlobalMixedProblem.h
  Global (unreduced) problem of a FEM step with plasticity elements and frictional contacts.

  Given a GlobalPlasticityProblem (W, q, the plasticity columns of H, b_p) and the contact
  part (the contact columns of H, b_k, \f$\mu\f$), find the global unknowns
  \f$x \in \mathrm{I\!R}^n\f$, the contact reactions \f$r\f$ and the plastic multipliers
  \f$z_p\f$ such that

  \f[
    W x = q + H \begin{bmatrix} r \\ z_p \end{bmatrix}, \qquad
    \begin{bmatrix} u \\ y_p \end{bmatrix} = H^T x + \begin{bmatrix} b_k \\ b_p \end{bmatrix},
    \qquad H = \begin{bmatrix} H_v & 0 \\ 0 & H_\sigma \end{bmatrix},
  \f]

  the rows of x ordered (up to a permutation) as \f$x = [x_v; x_\sigma]\f$: \f$x_\sigma\f$
  the element stresses (the rows touched by the plasticity columns), \f$x_v\f$ the
  velocities. The contacts act on the velocities only (\f$H_v\f$, d n_k columns) and the
  plasticity elements on the stresses only (\f$H_\sigma\f$, 3 n_c columns, square and
  invertible). The subscripts k and p of the local quantities stand for contact and
  plasticity:

  - \f$n_k\f$ frictional contacts of dimension d = 2 or 3: \f$r_\alpha\f$ the reaction,
    \f$u_\alpha\f$ the local velocity, Coulomb's law with friction coefficient
    \f$\mu_\alpha\f$ (as in GlobalFrictionContactProblem);
  - the plasticity elements of the GlobalPlasticityProblem: \f$y_e\f$ the stress,
    \f$z_e\f$ the plastic multiplier, \f$0 \in z_e + N_{K_e}(y_e)\f$.

  The contact columns must be zero on the rows \f$\sigma\f$ (checked; the rows of the
  plasticity condensation, global_plasticity_condensation.h).

  globalMixedProblem_driver condenses the plasticity part (the condensation of the
  GlobalPlasticityProblem, kept from a call to the other), eliminates the other unknowns
  (velocities) and solves the MixedProblem in \f$[r; y_p]\f$ with a mixed solver
  (SICONOS_MIXED_NSN, SICONOS_MIXED_NSGS):
  \f[
    \begin{bmatrix} u \\ z_p \end{bmatrix} =
    \begin{bmatrix} H_v^T X_k & -H_v^T X H_\sigma^{-T} \\
      H_\sigma^{-1} W_{\sigma v} X_k & M_p
    \end{bmatrix} \begin{bmatrix} r \\ y_p \end{bmatrix} + \begin{bmatrix} q_k \\ q_p
    \end{bmatrix},
  \f]
  \f$X = W_{vv}^{-1} W_{v\sigma}\f$, \f$X_k = W_{vv}^{-1} H_v\f$,
  \f$q_k = H_v^T W_{vv}^{-1} q_v + H_v^T X H_\sigma^{-T} b_p + b_k\f$, with its block
  structure (MixedProblem::schur) for the Newton systems of SICONOS_MIXED_NSN on the
  velocities. The contacts (their number, H_v, b_k, mu) may change between calls; the contact
  part is rebuilt at each call.

  See docs/devel/FEM_PLASTICITY_SCHEME.md (section 9) and docs/devel/PLASTICITY.md.
*/

#include <stdio.h>  // for FILE

#include "GlobalPlasticityProblem.h"  // for GlobalPlasticityProblem
#include "NumericsFwd.h"              // for NumericsMatrix, SolverOptions

/** contact part of the condensation (global_mixed_driver.c) */
typedef struct GlobalMixedContactPart GlobalMixedContactPart;

/** The global mixed problem (see the file documentation) */
struct GlobalMixedProblem {
  /** the plasticity elements (W, q, plasticity columns of H: [0; H_sigma], b_p, model) */
  GlobalPlasticityProblem* plasticity;
  /** number of frictional contacts \f$n_k\f$ (0: plasticity only) */
  int numberOfContacts;
  /** dimension of the contacts (2 or 3) */
  int contactDimension;
  /** contact columns of H, \f$[H_v; 0] \in \mathrm{I\!R}^{n \times d n_k}\f$ in the rows of
      x (zero on the stresses), NULL without contacts */
  NumericsMatrix* Hk;
  /** \f$b_k \in \mathrm{I\!R}^{d n_k}\f$ */
  double* bk;
  /** friction coefficients (\f$n_k\f$) */
  double* mu;
  /** contact part built by globalMixedProblem_driver at each call. Owned by the problem. */
  GlobalMixedContactPart* contact_part;
  /** 1: globalMixedProblem_free also frees plasticity, Hk, bk and mu (problems read from a
      file); 0 (default): they belong to the caller */
  int owns_data;
};

#if defined(__cplusplus)
extern "C" {
#endif

/** new problem, all fields NULL / zero (owns nothing)
 *  \return the problem
 */
GlobalMixedProblem* globalMixedProblem_new(void);

/** free the contact part of the condensation and the condensation of the plasticity
 *  problem (to call when W or the plasticity columns of H change)
 *  \param problem the problem
 */
void globalMixedProblem_reset_condensation(GlobalMixedProblem* problem);

/** free the problem, its contact part and, if owns_data, its data (plasticity problem
 *  included)
 *  \param problem the problem
 */
void globalMixedProblem_free(GlobalMixedProblem* problem);

/** write the problem (numerics .dat format: a "global_mixed" line, numberOfContacts,
 *  contactDimension, Hk (the contact columns of H), b_k, mu, then the plasticity problem as
 * written by globalPlasticity_printInFile)
 *  \param problem the problem
 *  \param file the dest file
 *  \return 0 if successful
 */
int globalMixedProblem_printInFile(GlobalMixedProblem* problem, FILE* file);

/** globalMixedProblem_printInFile into a file given by its name
 *  \param problem the problem
 *  \param filename the file name
 *  \return 0 if successful
 */
int globalMixedProblem_printInFilename(GlobalMixedProblem* problem, const char* filename);

/** read a problem written by globalMixedProblem_printInFile (owns_data = 1)
 *  \param file the source file
 *  \return the problem, NULL on error
 */
GlobalMixedProblem* globalMixedProblem_newFromFile(FILE* file);

/** globalMixedProblem_newFromFile from a file name
 *  \param filename the file name
 *  \return the problem, NULL on error
 */
GlobalMixedProblem* globalMixedProblem_new_from_filename(const char* filename);

/** solve the problem through its condensation (see the file documentation)
 *
 *  \param problem the problem
 *  \param[in,out] z multipliers (d n_k + 3 n_c): contact reactions (input: warm start),
 *  then plastic multipliers (output)
 *  \param[in,out] y local outputs (d n_k + 3 n_c): local velocities of the contacts
 *  (output), then stresses of the elements (input: warm start)
 *  \param[out] x global unknowns (n)
 *  \param options options of a mixed solver (SICONOS_MIXED_NSN, SICONOS_MIXED_NSGS; the
 *  other solvers are refused)
 *  \return the solver info (0: converged), or a non-zero code if the condensation fails
 */
int globalMixedProblem_driver(GlobalMixedProblem* problem, double* z, double* y, double* x,
                              SolverOptions* options);

#if defined(__cplusplus)
}
#endif

#endif
