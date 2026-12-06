// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef GLOBAL_PLASTICITY_CONDENSATION_H
#define GLOBAL_PLASTICITY_CONDENSATION_H

/*!\file global_plasticity_condensation.h
  Condensation of a GlobalPlasticityProblem on the stresses (global_plasticity_driver.c):
  numerics-internal API, for the drivers that build other condensed problems on top of it
  (globalMixedProblem_driver: frictional contacts + plasticity).

  Rows of x: c (touched by the columns of H: the constrained stresses), r (the others:
  velocities, unconstrained stresses). With H_c = H(c, :) square and invertible,
  x_c = H_c^-T (y - b) and

    M_p = H_c^-1 (W_cc - W_cr W_rr^-1 W_rc) H_c^-T,   q_p = -M_p b - H_c^-1 q~,
    q~ = q_c - W_cr W_rr^-1 q_r,
    x_r = W_rr^-1 (q_r - W_rc x_c) (+ dx_r, e.g. W_rr^-1 H_kr r for contact reactions r).

  Built once per problem (GlobalPlasticityProblem::condensation), see
  docs/devel/FEM_PLASTICITY_SCHEME.md (sections 7 and 9).
*/

#include "CSparseMatrix.h"            // for CSparseMatrix, CS_INT
#include "GlobalPlasticityProblem.h"  // for GlobalPlasticityProblem
#include "PlasticityProblem.h"        // for PlasticityProblem, PlasticitySchurStructure

/** condensation of a GlobalPlasticityProblem (owned by the problem) */
struct GlobalPlasticityCondensation {
  /** sizes: x, stresses (= rows c = columns of H), rows r */
  int n, np, nr;
  /** row of x -> position in c / in r (-1 if not there) */
  CS_INT *map_c, *map_r;
  /** W_cr, X = W_rr^-1 W_rc, H_c^-1, H_c^-T, B2 = H_c^-1 W_cr */
  CSparseMatrix *Wcr, *X, *Hc_inv, *Hc_inv_t, *B2;
  /** X H_c^-T (globalPlasticity_condensation_XH, built on demand) */
  CSparseMatrix* XH;
  /** W_rr (A of the Schur structure) */
  NumericsMatrix* Wrr;
  /** factorized copy of W_rr (when not diagonal) */
  NumericsMatrix* Wrr_lu;
  /** inverse diagonal of W_rr, or NULL */
  double* dinv;
  /** M_p, B1 = W_rc H_c^-T */
  NumericsMatrix *Mp, *B1;
  /** 3x3 blocks C_e of H_c^-1 W_cc H_c^-T, NULL if not block diagonal */
  double* C;
  /** Schur structure of M_p (when C is block diagonal) */
  PlasticitySchurStructure schur;
  /** the condensed problem: M_p, q_p, model of the global problem (not owned) */
  PlasticityProblem local;
  /** the condensed problem in the variables of the solver (plasticity_2d_change_of_variables:
      cone coordinates, scaled plane stress), built at the first call of
      globalPlasticity_driver and kept (the change of variables of M_p and of its Schur
      structure was redone by plasticity_2d_driver at each call): solved = local when
      T = I (change = 0); otherwise M_y = T^T M_p T (My), its Schur structure (schur_y), q_y */
  int change;
  double T[9], Tinv[9];
  PlasticityProblem solved;
  Plasticity_VonMises_model von_mises;
  NumericsMatrix* My;
  PlasticitySchurStructure* schur_y;
  double* qy;
  /** q_p, q_c, q_r, W_rr^-1 q_r and work vectors */
  double *qp, *qc, *qr, *wqr, *work_c, *work_r;
  /** times (seconds): build, right-hand sides and back-substitution, target solver */
  double t_build, t_step, t_solve;
};

#if defined(__cplusplus)
extern "C" {
#endif

/** the condensation of the problem, built at the first call (NULL with a message if it
 *  fails)
 *  \param problem the problem
 *  \return the condensation (owned by the problem)
 */
GlobalPlasticityCondensation* globalPlasticity_condensation(GlobalPlasticityProblem* problem);

/** right-hand sides of the condensed problem for the current q and b: cond->qp and
 *  cond->wqr = W_rr^-1 q_r
 *  \return 0, or 1 if the solve with W_rr fails
 */
int globalPlasticity_condensed_rhs(GlobalPlasticityProblem* problem,
                                   GlobalPlasticityCondensation* cond);

/** x from the stresses y (after globalPlasticity_condensed_rhs)
 *  \param dxr term added to x_r (n_r, rows r in their order), NULL for none
 */
void globalPlasticity_back_substitution(GlobalPlasticityProblem* problem,
                                        GlobalPlasticityCondensation* cond, const double* y,
                                        const double* dxr, double* x);

/** W_rr^-1 B for a sparse B with n_r rows (NULL if the solve fails) */
CSparseMatrix* globalPlasticity_Wrr_solve_matrix(GlobalPlasticityCondensation* cond,
                                                 const CSparseMatrix* B);

/** X H_c^-T = W_rr^-1 W_rc H_c^-T, built at the first call (owned by cond) */
CSparseMatrix* globalPlasticity_condensation_XH(GlobalPlasticityCondensation* cond);

/** rows r (or c) of A (n rows), exact zeros dropped
 *  \param rows_r 1: rows r (n_r rows), 0: rows c (n_p rows)
 */
CSparseMatrix* globalPlasticity_select_rows(const GlobalPlasticityCondensation* cond,
                                            const CSparseMatrix* A, int rows_r);

/** NumericsMatrix (NM_SPARSE) owning the compressed-column matrix C */
NumericsMatrix* globalPlasticity_nm_of_csc(CSparseMatrix* C);

/** rows sorted in each column, exact zeros dropped; frees A */
CSparseMatrix* globalPlasticity_csc_clean(CSparseMatrix* A);

/** compressed-column form of A (a sparse copy in *tmp if A is not NM_SPARSE, to free with
 *  NM_free; *tmp NULL otherwise) */
CSparseMatrix* globalPlasticity_csc_of(NumericsMatrix* A, NumericsMatrix** tmp);

/** wall clock (seconds) */
double globalPlasticity_clock(void);

#if defined(__cplusplus)
}
#endif

#endif
