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

  Unknowns x = [x_v; x_s]: s (sigma), the rows of x touched by the columns of H (the
  stresses constrained by the cones), v the others (the velocities, and the stresses without
  a cone if any: none in the FEM problems). Blocks W_vv, W_vs, W_sv, W_ss of W, q_v, q_s of
  q, H_s = H(s, :). With H_s square and invertible,
  x_s = H_s^-T (y - b) and

    M_p = H_s^-1 (W_ss - W_sv W_vv^-1 W_vs) H_s^-T,   q_p = -M_p b - H_s^-1 q~,
    q~ = q_s - W_sv W_vv^-1 q_v,
    x_v = W_vv^-1 (q_v - W_vs x_s) (+ dx_v, e.g. W_vv^-1 H_v r for contact reactions r
    acting on the velocities through H_v, GlobalMixedProblem.h).

  Built once per problem (GlobalPlasticityProblem::condensation), see
  docs/devel/FEM_PLASTICITY_SCHEME.md (sections 7 and 9).
*/

#include "CSparseMatrix.h"            // for CSparseMatrix, CS_INT
#include "GlobalPlasticityProblem.h"  // for GlobalPlasticityProblem
#include "PlasticityProblem.h"        // for PlasticityProblem, PlasticitySchurStructure

/** condensation of a GlobalPlasticityProblem (owned by the problem) */
struct GlobalPlasticityCondensation {
  /** sizes: x, stresses s (= columns of H), velocities v */
  int n, n_s, n_v;
  /** row of x -> position in x_s / in x_v (-1 if not there) */
  CS_INT *map_s, *map_v;
  /** W_sv, X = W_vv^-1 W_vs, H_s^-1, H_s^-T, B2 = H_s^-1 W_sv */
  CSparseMatrix *Wsv, *X, *Hs_inv, *Hs_inv_t, *B2;
  /** X H_s^-T (globalPlasticity_condensation_XH, built on demand) */
  CSparseMatrix* XH;
  /** W_vv (A of the Schur structure) */
  NumericsMatrix* Wvv;
  /** factorized copy of W_vv (when not diagonal) */
  NumericsMatrix* Wvv_lu;
  /** inverse diagonal of W_vv, or NULL */
  double* dinv;
  /** M_p, B1 = W_vs H_s^-T */
  NumericsMatrix *Mp, *B1;
  /** 3x3 blocks C_e of H_s^-1 W_ss H_s^-T, NULL if not block diagonal */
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
  /** q_p, q_s, q_v, W_vv^-1 q_v and work vectors */
  double *qp, *qs, *qv, *wqv, *work_s, *work_v;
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
 *  cond->wqv = W_vv^-1 q_v
 *  \return 0, or 1 if the solve with W_vv fails
 */
int globalPlasticity_condensed_rhs(GlobalPlasticityProblem* problem,
                                   GlobalPlasticityCondensation* cond);

/** x from the stresses y (after globalPlasticity_condensed_rhs)
 *  \param dxv term added to x_v (n_v values), NULL for none
 */
void globalPlasticity_back_substitution(GlobalPlasticityProblem* problem,
                                        GlobalPlasticityCondensation* cond, const double* y,
                                        const double* dxv, double* x);

/** W_vv^-1 B for a sparse B with n_v rows (NULL if the solve fails) */
CSparseMatrix* globalPlasticity_Wvv_solve_matrix(GlobalPlasticityCondensation* cond,
                                                 const CSparseMatrix* B);

/** X H_s^-T = W_vv^-1 W_vs H_s^-T, built at the first call (owned by cond) */
CSparseMatrix* globalPlasticity_condensation_XH(GlobalPlasticityCondensation* cond);

/** rows v (or s) of A (n rows), exact zeros dropped
 *  \param rows_v 1: rows v (n_v rows), 0: rows s (n_s rows)
 */
CSparseMatrix* globalPlasticity_select_rows(const GlobalPlasticityCondensation* cond,
                                            const CSparseMatrix* A, int rows_v);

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
