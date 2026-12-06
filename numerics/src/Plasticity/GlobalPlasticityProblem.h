// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef GLOBALPLASTICITYPROBLEM_H
#define GLOBALPLASTICITYPROBLEM_H

/*!\file GlobalPlasticityProblem.h
  Global (unreduced) plasticity problem of a FEM step (with frictional contacts as well:
  GlobalMixedProblem, MixedProblems).

  Given \f$(W, H, q, b)\f$, find the global unknowns \f$x \in \mathrm{I\!R}^n\f$
  (velocities and element stresses) and the multipliers \f$z \in \mathrm{I\!R}^m\f$ such that

  \f[
    W x = q + H z, \qquad y = H^T x + b,
  \f]

  with \f$m = 3 n_c\f$, one block of 3 columns of H per plasticity element: \f$y_e\f$ the
  stress seen by the element, \f$z_e\f$ its plastic multiplier (strain rate),
  \f$0 \in z_e + N_{K_e}(y_e)\f$, K_e the elastic domain (model of PlasticityProblem: Von
  Mises or Drucker-Prager, in the coordinates stress_coordinates).

  The convention is the one of GlobalFrictionContactProblem (\f$Wx = q + Hz\f$). For the FEM
  problems (mechanics fem::nonsmooth_formulations::Plasticity), W is the iteration matrix
  [M, h theta B^T; -h theta B, S] of fem::MoreauJeanGOSI.

  The plasticity solvers (PLASTICITY_2D_NSN, PLASTICITY_2D_NSGS...) work on the
  PlasticityProblem built by globalPlasticity_driver: with \f$x = [x_v; x_\sigma]\f$,
  \f$\sigma\f$ the rows of x touched by H (the constrained stresses,
  \f$H_\sigma = H(\sigma, :)\f$ square and invertible) and v the others (the velocities),
  \f$z = M_p y + q_p\f$ with
  \f[ M_p = H_\sigma^{-1}(W_{\sigma\sigma} - W_{\sigma v} W_{vv}^{-1} W_{v\sigma})
      H_\sigma^{-T} \f]
  and its block structure
  (PlasticitySchurStructure: Newton systems of PLASTICITY_2D_NSN on the velocities). The
  condensation is global_plasticity_condensation.h.

  See docs/devel/FEM_PLASTICITY_SCHEME.md (condensation) and docs/devel/PLASTICITY.md.
*/

#include <stdio.h>  // for FILE

#include "NumericsFwd.h"        // for NumericsMatrix, SolverOptions
#include "PlasticityProblem.h"  // for the models

/** cache of the condensation (global_plasticity_driver.c) */
typedef struct GlobalPlasticityCondensation GlobalPlasticityCondensation;

/** The global plasticity problem (see the file documentation) */
struct GlobalPlasticityProblem {
  /** size of a plasticity block (3: the 2D stress) */
  int dimension;
  /** number of plasticity elements \f$n_c\f$ */
  int numberOfCones;
  /** \f$W \in \mathrm{I\!R}^{n \times n}\f$ */
  NumericsMatrix* W;
  /** \f$H \in \mathrm{I\!R}^{n \times m}\f$, \f$m = 3 n_c\f$ */
  NumericsMatrix* H;
  /** \f$q \in \mathrm{I\!R}^n\f$ */
  double* q;
  /** \f$b \in \mathrm{I\!R}^m\f$ */
  double* b;
  /** plasticity model (see PlasticityProblem) */
  PlasticityModelType model_type;
  /** parameters of the plasticity model (see PlasticityProblem) */
  PlasticityModelUnion model;
  /** coordinates of y and z on the plasticity elements (see PlasticityProblem) */
  PlasticityStressCoordinates stress_coordinates;
  /** condensation built by globalPlasticity_driver (or globalMixedProblem_driver) at its
      first call and kept for the next ones: q and b may change between calls. Call
      globalPlasticity_reset_condensation when W or H change. Owned by the problem. */
  GlobalPlasticityCondensation* condensation;
};

#if defined(__cplusplus)
extern "C" {
#endif

/** new problem, all fields NULL / zero (owns nothing until filled)
 *  \return the problem
 */
GlobalPlasticityProblem* globalPlasticityProblem_new(void);

/** free the condensation of the problem and set it to NULL (to call when W or H change)
 *  \param problem the problem
 */
void globalPlasticity_reset_condensation(GlobalPlasticityProblem* problem);

/** free the problem and all its data (W, H, q, b, model, condensation), as read by
 *  globalPlasticity_newFromFile. A problem whose data belong to the caller must instead be
 *  released with globalPlasticity_reset_condensation and free.
 *  \param problem the problem
 */
void globalPlasticityProblem_free(GlobalPlasticityProblem* problem);

/** write the problem (numerics .dat format: a "global_plasticity" line, dimension,
 *  numberOfCones, model_type, W, H, q, b, then the model part of plasticity_printInFile)
 *  \param problem the problem
 *  \param file the dest file
 *  \return 0 if successful
 */
int globalPlasticity_printInFile(GlobalPlasticityProblem* problem, FILE* file);

/** globalPlasticity_printInFile into a file given by its name
 *  \param problem the problem
 *  \param filename the file name
 *  \return 0 if successful
 */
int globalPlasticity_printInFilename(GlobalPlasticityProblem* problem, const char* filename);

/** read a problem written by globalPlasticity_printInFile (the problem owns its data)
 *  \param file the source file
 *  \return the problem, NULL on error
 */
GlobalPlasticityProblem* globalPlasticity_newFromFile(FILE* file);

/** globalPlasticity_newFromFile from a file name
 *  \param filename the file name
 *  \return the problem, NULL on error
 */
GlobalPlasticityProblem* globalPlasticity_new_from_filename(const char* filename);

/** solve the problem through its condensation (built at the first call, see
 *  GlobalPlasticityProblem::condensation)
 *
 *  \param problem the problem
 *  \param[out] z plastic multipliers (m)
 *  \param[in,out] y stresses \f$H^T x + b\f$ (m; input: warm start)
 *  \param[out] x global unknowns (n)
 *  \param options options of the target plasticity solver (PLASTICITY_2D_NSN,
 *  PLASTICITY_2D_NSGS...; the other solvers are refused)
 *  \return the solver info (0: converged), or a non-zero code if the condensation fails
 */
int globalPlasticity_driver(GlobalPlasticityProblem* problem, double* z, double* y, double* x,
                            SolverOptions* options);

/** times of the last calls of globalPlasticity_driver (seconds, wall clock)
 *  \param problem the problem
 *  \param[out] t_build condensation of the plasticity part (cumulated)
 *  \param[out] t_step right-hand sides, back-substitution (cumulated; with
 *  globalMixedProblem_driver, the contact part as well)
 *  \param[out] t_solve target solver (cumulated)
 */
void globalPlasticity_condensation_times(const GlobalPlasticityProblem* problem,
                                         double* t_build, double* t_step, double* t_solve);

#if defined(__cplusplus)
}
#endif

#endif
