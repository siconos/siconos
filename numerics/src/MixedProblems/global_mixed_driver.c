// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/* Condensation of the global mixed problem (GlobalMixedProblem.h: frictional contacts and
 * plasticity elements) and call of the mixed solver.
 *
 * The plasticity part is the condensation of the GlobalPlasticityProblem
 * (global_plasticity_condensation.h: rows s of the constrained stresses, rows v of the
 * velocities, M_p, X = W_vv^-1 W_vs, H_s^-1, built once). The contact part is rebuilt at
 * each call (the contacts change): the contact columns of H (problem->Hk) are [H_v; 0] in
 * the rows of x [x_v; x_s] (their rows s must be zero), and X_k = W_vv^-1 H_v:
 *
 *   [u  ]   [ H_v^T X_k          -H_v^T X H_s^-T ] [r  ]   [q_k]
 *   [z_p] = [ H_s^-1 W_sv X_k    M_p             ] [y_p] + [q_p],
 *
 *   q_k = H_v^T W_vv^-1 q_v + H_v^T X H_s^-T b_p + b_k,
 *   x_v = W_vv^-1 (q_v - W_vs x_s) + X_k r.
 *
 * docs/devel/FEM_PLASTICITY_SCHEME.md, section 9. */

#include <stdlib.h>
#include <string.h>

#include "CSparseMatrix.h"
#include "GlobalMixedProblem.h"
#include "MixedProblem.h"
#include "MixedProblems_options.h"
#include "NonSmoothDrivers.h"
#include "NumericsMatrix.h"
#include "SolverOptions.h"
#include "global_plasticity_condensation.h"
#include "numerics_verbose.h"

struct GlobalMixedContactPart {
  CSparseMatrix *Hv, *Xk; /* rows v of the contact columns, W_vv^-1 H_v */
  NumericsMatrix* Mm;     /* matrix of the MixedProblem (NULL without contacts: M_p) */
  MixedProblem* mixed;
  PlasticitySchurStructure schur; /* B1 = [-H_v, B1_p], B2 = [H_v^T; B2_p] */
  double *q_mixed, *zm, *wm, *dxv;
};

static void free_contact_part(GlobalMixedContactPart* cp) {
  if (!cp) return;
  if (cp->mixed) mixedProblem_free(cp->mixed); /* does not own M and q */
  if (cp->Mm) NM_free(cp->Mm);
  if (cp->Hv) cs_spfree(cp->Hv);
  if (cp->Xk) cs_spfree(cp->Xk);
  plasticitySchurStructure_clear_workspace(&cp->schur);
  if (cp->schur.B1) NM_free(cp->schur.B1);
  if (cp->schur.B2) NM_free(cp->schur.B2);
  free(cp->schur.C);
  free(cp->q_mixed);
  free(cp->zm);
  free(cp->wm);
  free(cp->dxv);
  free(cp);
}

GlobalMixedProblem* globalMixedProblem_new(void) {
  return (GlobalMixedProblem*)calloc(1, sizeof(GlobalMixedProblem));
}

void globalMixedProblem_reset_condensation(GlobalMixedProblem* problem) {
  if (!problem) return;
  free_contact_part(problem->contact_part);
  problem->contact_part = NULL;
  globalPlasticity_reset_condensation(problem->plasticity);
}

void globalMixedProblem_free(GlobalMixedProblem* problem) {
  if (!problem) return;
  free_contact_part(problem->contact_part);
  if (problem->owns_data) {
    globalPlasticityProblem_free(problem->plasticity);
    if (problem->Hk) NM_free(problem->Hk);
    free(problem->bk);
    free(problem->mu);
  }
  free(problem);
}

/* Schur structure of the mixed matrix (MixedProblem::schur): M_m = C_m - B_2 A^-1 B_1 with
 * A = W_vv, B_1 = [-H_v, B_1p] (n_v x (mk + n_s)), B_2 = [H_v^T; B_2p], C_m = blockdiag(0 on
 * the contacts, C_e on the elements): the blocks of build_mixed, M_kk = H_v^T A^-1 H_v,
 * M_kp = -H_v^T A^-1 B_1p, M_pk = B_2p A^-1 H_v, M_pp = M_p. */
static void build_mixed_schur(GlobalMixedProblem* problem, GlobalPlasticityCondensation* cond,
                              GlobalMixedContactPart* cp) {
  int nk = problem->numberOfContacts, mk = nk * problem->contactDimension;
  int n_s = cond->n_s, n_v = cond->n_v, size = mk + n_s;
  int nc = problem->plasticity->numberOfCones;
  PlasticitySchurStructure* s = &cp->schur;
  CSparseMatrix* B1p = NM_csc(cond->B1);
  CS_INT nz_k = (mk > 0) ? cp->Hv->p[mk] : 0;
  s->n_v = n_v;
  s->A = cond->Wvv;
  s->B1 = NM_create(NM_SPARSE, n_v, size);
  s->B2 = NM_create(NM_SPARSE, size, n_v);
  NM_triplet_alloc(s->B1, (CS_INT)(nz_k + B1p->p[B1p->n]) + 1);
  NM_triplet_alloc(s->B2, (CS_INT)(nz_k + cond->B2->p[cond->B2->n]) + 1);
  for (CS_INT j = 0; j < mk; j++)
    for (CS_INT p = cp->Hv->p[j]; p < cp->Hv->p[j + 1]; p++) {
      NM_zentry(s->B1, (int)cp->Hv->i[p], (int)j, -cp->Hv->x[p], 0.0);
      NM_zentry(s->B2, (int)j, (int)cp->Hv->i[p], cp->Hv->x[p], 0.0);
    }
  for (CS_INT j = 0; j < B1p->n; j++)
    for (CS_INT p = B1p->p[j]; p < B1p->p[j + 1]; p++)
      NM_zentry(s->B1, (int)B1p->i[p], mk + (int)j, B1p->x[p], 0.0);
  for (CS_INT j = 0; j < cond->B2->n; j++)
    for (CS_INT p = cond->B2->p[j]; p < cond->B2->p[j + 1]; p++)
      NM_zentry(s->B2, mk + (int)cond->B2->i[p], (int)j, cond->B2->x[p], 0.0);
  s->C = (double*)calloc((size_t)(9 * (nk + nc > 0 ? nk + nc : 1)), sizeof(double));
  memcpy(s->C + 9 * nk, cond->C, (size_t)(9 * nc) * sizeof(double));
}

/* the MixedProblem in [r; y_p] (see the top of the file); NULL on failure */
static GlobalMixedContactPart* build_mixed(GlobalMixedProblem* problem,
                                           GlobalPlasticityCondensation* cond) {
  GlobalPlasticityProblem* plasticity = problem->plasticity;
  int nk = problem->numberOfContacts, mk = nk * problem->contactDimension;
  int n_s = cond->n_s, size = mk + n_s;
  GlobalMixedContactPart* cp = (GlobalMixedContactPart*)calloc(1, sizeof(*cp));
  cp->q_mixed = (double*)calloc((size_t)(size > 0 ? size : 1), sizeof(double));
  cp->zm = (double*)calloc((size_t)(size > 0 ? size : 1), sizeof(double));
  cp->wm = (double*)calloc((size_t)(size > 0 ? size : 1), sizeof(double));
  cp->dxv = (double*)calloc((size_t)(cond->n_v > 0 ? cond->n_v : 1), sizeof(double));
  memcpy(cp->q_mixed + mk, cond->qp, (size_t)n_s * sizeof(double));
  NumericsMatrix* M = cond->Mp;
  if (mk > 0) {
    NumericsMatrix* tmpH;
    CSparseMatrix* H = globalPlasticity_csc_of(problem->Hk, &tmpH);
    CSparseMatrix* Hk_s = globalPlasticity_select_rows(cond, H, 0);
    CS_INT nz_kc = Hk_s->p[mk];
    cs_spfree(Hk_s);
    if (nz_kc > 0) {
      NM_free(tmpH);
      free_contact_part(cp);
      numerics_error_log("globalMixedProblem_driver",
                         "the contacts must not act on the constrained stresses");
      return NULL;
    }
    cp->Hv = globalPlasticity_select_rows(cond, H, 1);
    NM_free(tmpH);
    cp->Xk = globalPlasticity_Wvv_solve_matrix(cond, cp->Hv);
    if (!cp->Xk) {
      free_contact_part(cp);
      numerics_error_log("globalMixedProblem_driver", "solve with W_vv failed");
      return NULL;
    }
    CSparseMatrix* XH = globalPlasticity_condensation_XH(cond);
    CSparseMatrix* Hv_t = cs_transpose(cp->Hv, 1);
    CSparseMatrix* A = cs_multiply(Hv_t, cp->Xk);
    CSparseMatrix* Bkp = cs_multiply(Hv_t, XH);
    CSparseMatrix* G = cs_multiply(cond->B2, cp->Xk);
    /* q_k */
    CSparseMatrix_aaxpby(1.0, Hv_t, cond->wqv, 1.0, cp->q_mixed);
    CSparseMatrix_aaxpby(1.0, Bkp, plasticity->b, 1.0, cp->q_mixed);
    for (int i = 0; i < mk; i++) cp->q_mixed[i] += problem->bk[i];
    cs_spfree(Hv_t);
    /* assembly */
    CSparseMatrix* Mp = NM_csc(cond->Mp);
    CS_INT nz = A->p[A->n] + Bkp->p[Bkp->n] + G->p[G->n] + Mp->p[Mp->n];
    CSparseMatrix* T = cs_spalloc(size, size, nz > 0 ? nz : 1, 1, 1);
    struct {
      CSparseMatrix* B;
      int r0, c0;
      double s;
    } blocks[4] = {{A, 0, 0, 1.0}, {Bkp, 0, mk, -1.0}, {G, mk, 0, 1.0}, {Mp, mk, mk, 1.0}};
    for (int b = 0; b < 4; b++) {
      CSparseMatrix* B = blocks[b].B;
      for (CS_INT j = 0; j < B->n; j++)
        for (CS_INT p = B->p[j]; p < B->p[j + 1]; p++)
          if (B->x[p] != 0.0)
            cs_entry(T, blocks[b].r0 + B->i[p], blocks[b].c0 + j, blocks[b].s * B->x[p]);
    }
    cs_spfree(A);
    cs_spfree(Bkp);
    cs_spfree(G);
    CSparseMatrix* Mm = cs_compress(T);
    cs_spfree(T);
    cp->Mm = globalPlasticity_nm_of_csc(globalPlasticity_csc_clean(Mm));
    M = cp->Mm;
  }

  int n_blocks = (mk > 0) ? 2 : 1;
  MixedProblem* mixed = mixedProblem_new_with_data(n_blocks, M, cp->q_mixed);
  cp->mixed = mixed;
  if (cond->C) {
    /* Newton systems of SICONOS_MIXED_NSN on the velocities */
    build_mixed_schur(problem, cond, cp);
    mixed->schur = &cp->schur;
  }
  int b = 0;
  if (mk > 0) {
    if (problem->contactDimension == 2) {
      mixedProblem_set_block(mixed, 0, 0, 2, nk, MIXED_MODEL_FRICTION_2D);
      mixedProblem_set_friction2d_params(mixed, 0, problem->mu);
    } else {
      mixedProblem_set_block(mixed, 0, 0, 3, nk, MIXED_MODEL_FRICTION_3D);
      mixedProblem_set_friction3d_params(mixed, 0, problem->mu);
    }
    b = 1;
  }
  int nc = plasticity->numberOfCones;
  if (plasticity->model_type == PLASTICITY_MODEL_VON_MISES) {
    mixedProblem_set_block(mixed, b, mk, 3, nc, MIXED_MODEL_VON_MISES);
    mixedProblem_set_vonmises_params(mixed, b, plasticity->model.von_mises->sigma_y);
    mixedProblem_set_vonmises_hypothesis(mixed, b, plasticity->model.von_mises->hypothesis);
  } else if (plasticity->model_type == PLASTICITY_MODEL_DRUCKER_PRAGER) {
    Plasticity_DruckerPrager_model* dp = plasticity->model.drucker_prager;
    mixedProblem_set_block(mixed, b, mk, 3, nc, MIXED_MODEL_DRUCKER_PRAGER);
    mixedProblem_set_druckerprager_params(mixed, b, dp->eta, dp->theta);
    if (dp->cohesion) mixedProblem_set_druckerprager_cohesion(mixed, b, dp->cohesion);
  } else {
    free_contact_part(cp);
    numerics_error_log("globalMixedProblem_driver", "unknown plasticity model");
    return NULL;
  }
  mixedProblem_set_stress_coordinates(mixed, b, plasticity->stress_coordinates);
  return cp;
}

int globalMixedProblem_driver(GlobalMixedProblem* problem, double* z, double* y, double* x,
                              SolverOptions* options) {
  if (!problem || !problem->plasticity) {
    numerics_error_log("globalMixedProblem_driver", "no plasticity problem");
    return 1;
  }
  if (options->solverId != SICONOS_MIXED_NSN && options->solverId != SICONOS_MIXED_NSGS) {
    numerics_error_log("globalMixedProblem_driver",
                       "%s is not a mixed solver (SICONOS_MIXED_NSN or SICONOS_MIXED_NSGS)",
                       solver_options_id_to_name(options->solverId));
    return 1;
  }
  GlobalPlasticityProblem* plasticity = problem->plasticity;
  GlobalPlasticityCondensation* cond = globalPlasticity_condensation(plasticity);
  if (!cond) return 1;
  int mk = problem->numberOfContacts * problem->contactDimension, n_s = cond->n_s;
  if (plasticity->H->size1 != n_s || plasticity->H->size0 != cond->n) {
    numerics_error_log("globalMixedProblem_driver",
                       "sizes changed since the condensation: call "
                       "globalMixedProblem_reset_condensation");
    return 1;
  }
  if (mk > 0 && (!problem->Hk || problem->Hk->size0 != cond->n || problem->Hk->size1 != mk ||
                 !problem->bk || !problem->mu)) {
    numerics_error_log("globalMixedProblem_driver",
                       "contact part: Hk (n x d n_k), b_k and mu are needed");
    return 1;
  }

  double t0 = globalPlasticity_clock();
  if (globalPlasticity_condensed_rhs(plasticity, cond)) {
    numerics_error_log("globalMixedProblem_driver", "solve with W_vv failed");
    return 1;
  }
  free_contact_part(problem->contact_part);
  problem->contact_part = build_mixed(problem, cond);
  GlobalMixedContactPart* cp = problem->contact_part;
  if (!cp) return 1;
  /* warm start: contact reactions z_k, stresses y_p */
  memcpy(cp->zm, z, (size_t)mk * sizeof(double));
  memcpy(cp->zm + mk, y + mk, (size_t)n_s * sizeof(double));
  double t1 = globalPlasticity_clock();
  cond->t_step += t1 - t0;
  int info = mixedProblem_driver(cp->mixed, cp->zm, cp->wm, options);
  double t2 = globalPlasticity_clock();
  cond->t_solve += t2 - t1;
  /* z = [r; z_p], y = [u; y_p] */
  memcpy(z, cp->zm, (size_t)mk * sizeof(double));
  memcpy(y + mk, cp->zm + mk, (size_t)n_s * sizeof(double));
  memcpy(y, cp->wm, (size_t)mk * sizeof(double));
  memcpy(z + mk, cp->wm + mk, (size_t)n_s * sizeof(double));
  /* x_v += X_k r */
  if (mk > 0) {
    memset(cp->dxv, 0, (size_t)cond->n_v * sizeof(double));
    CSparseMatrix_aaxpby(1.0, cp->Xk, z, 1.0, cp->dxv);
  }
  globalPlasticity_back_substitution(plasticity, cond, y + mk, mk > 0 ? cp->dxv : NULL, x);
  cond->t_step += globalPlasticity_clock() - t2;
  return info;
}
