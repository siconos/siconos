// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/* gfc3d_IPM_fixed: research code (M. Nguyen, 2023), kept out of the GFC3D_IPM_FP solver of
 * gfc3d_ipm_fp.c with which it shares the workspace (gfc3d_ipm_fp_internal.h).
 *
 * Damped Newton method on the barrier system of the convex (De Saxce) model at a FIXED barrier
 * parameter mu: one Newton step per iteration on the 2X2_QPH system, no Mehrotra
 * predictor-corrector, so that the iterates converge to the point of the central path
 * u o r = 2 mu e, not to the solution of the friction problem. The parameter s = |u_T| of the
 * model is updated by the strategy of SICONOS_FRICTION_3D_IPM_IPARAM_UPDATE_S: after the
 * convergence of the fixed-s problem (EXTERNAL, fixed point on s at fixed mu) or at each
 * iteration (INTERNAL).
 *
 * Status: not a registered solver (no solver id, driver, test or Python binding); the
 * reaction, velocity and globalVelocity must be initialized by the caller; the Newton system
 * is assembled at each iteration and solved by MA57 (NSM_HSL), so it runs only in builds with
 * HSL.
 */

/* Research code: interior point method on the convex model at a fixed barrier parameter.
 *
 *  Reference:
 *  V. Acary, P. Armand, H. M. Nguyen, M. Shpakovych. Second-order cone programming for
 *  frictional contact mechanics using interior point algorithm. Optimization Methods and
 *  Software 39(3):634-663, 2024. doi:10.1080/10556788.2023.2296438,
 *  https://hal.science/hal-03913568
 */

#include <assert.h>
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

#include "CSparseMatrix.h"
#include "FrictionContactProblem.h"
#include "FrictionContact_options.h"
#include "JordanAlgebra.h"
#include "NumericsMatrix.h"
#include "NumericsSparseMatrix.h"
#include "NumericsVector.h"
#include "SiconosBlas.h"
#include "SolverOptions.h"
#include "float.h"
#include "gfc3d_Solvers.h"
#include "numerics_errors.h"
#include "numerics_verbose.h"
#include "projection_soc.h"
#include "safe_casts.h"
/* #define DEBUG_MESSAGES */
/* #define DEBUG_STDOUT */
#include <time.h>

#include "NumericsMatrix_internal.h"  // NM_CHOLMOD_*
#include "gfc3d_ipm_fp_internal.h"
#include "gfc3d_ipm_kkt.h"
#include "gfc3d_ipm_tools.h"
#include "siconos_debug.h"

static void gfc3d_ipm_fixed_step(gfc3d_IPM_workspace* ws) {
  /* problem dimensions, handles, matrices, vectors and scalars */
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wunused-variable"
  const int m = ws->m;
  const int nd = ws->nd;
  const int d = ws->d;
  const int n = ws->n;
  const int type = ws->type;
  const double tol = ws->tol;
  SolverOptions* options = ws->options;
  GlobalFrictionContactProblem* problem = ws->problem;
  Gfc3d_IPM_init_data* data = ws->data;
  const double sgmp1 = ws->sgmp1;
  const double sgmp2 = ws->sgmp2;
  const double sgmp3 = ws->sgmp3;
  const double gmmp1 = ws->gmmp1;
  const double gmmp2 = ws->gmmp2;
  NumericsMatrix* M = ws->M;
  NumericsMatrix* H_tilde = ws->H_tilde;
  NumericsMatrix* H = ws->H;
  NumericsMatrix* minus_H = ws->minus_H;
  NumericsMatrix* minus_Ht = ws->minus_Ht;
  NumericsMatrix* Ht = ws->Ht;
  NumericsMatrix* minus_M = ws->minus_M;
  NumericsMatrix* Minv = ws->Minv;
  NumericsMatrix* eye_nd = ws->eye_nd;
  NumericsMatrix* J = ws->J;
  NumericsMatrix* JR = ws->JR;
  NumericsMatrix* Qp2 = ws->Qp2;
  double* w = ws->w;
  double* w_tilde = ws->w_tilde;
  double* f = ws->f;
  double* reaction = ws->reaction;
  double* velocity = ws->velocity;
  double* globalVelocity = ws->globalVelocity;
  double* primalConstraint = ws->primalConstraint;
  double* dualConstraint = ws->dualConstraint;
  double* complemConstraint = ws->complemConstraint;
  double* rhs = ws->rhs;
  double* rhs_2 = ws->rhs_2;
  double* v_plus_dv = ws->v_plus_dv;
  double* r_plus_dr = ws->r_plus_dr;
  double* dvdr_jprod = ws->dvdr_jprod;
  double* r_rhs = ws->r_rhs;
  double* r_rhs_2 = ws->r_rhs_2;
  double* sr_rhs = ws->sr_rhs;
  double* sr_rhs_2 = ws->sr_rhs_2;
  double* d_globalVelocity = ws->d_globalVelocity;
  double* d_velocity = ws->d_velocity;
  double* d_reaction = ws->d_reaction;
  double* Hvw = ws->Hvw;
  double* p2 = ws->p2;
  double* velocity_t = ws->velocity_t;
  double* d_velocity_t = ws->d_velocity_t;
  double* d_reaction_t = ws->d_reaction_t;
  double* velocity_t_inv = ws->velocity_t_inv;
  double* d_s = ws->d_s;
  double* s = ws->s;
  double* phiu = ws->phiu;
  double* r_dv = ws->r_dv;
  double* r_du = ws->r_du;
  double* r_dr = ws->r_dr;
  double* r_dv_a = ws->r_dv_a;
  double* r_du_a = ws->r_du_a;
  double* r_dr_a = ws->r_dr_a;
  double* r_adu = ws->r_adu;
  double* r_adr = ws->r_adr;
  short* a_velo = ws->a_velo;
  short* a_reac = ws->a_reac;
  double* diff_fixp_vec = ws->diff_fixp_vec;
  double* r_Qp_u = ws->r_Qp_u;
  double* r_Qp_u_inv = ws->r_Qp_u_inv;
  int iteration = ws->iteration;
  int hasNotConverged = ws->hasNotConverged;
  int jacobian_is_nan = ws->jacobian_is_nan;
  double pinfeas = ws->pinfeas;
  double dinfeas = ws->dinfeas;
  double complem = ws->complem;
  double udotr = ws->udotr;
  double dualgap = ws->dualgap;
  double projerr = ws->projerr;
  double totalresidual = ws->totalresidual;
  double totalresidual_Jor = ws->totalresidual_Jor;
  double totalresidual_mu = ws->totalresidual_mu;
  double diff_fixp = ws->diff_fixp;
  double barr_param = ws->barr_param;
  double barr_param_a = ws->barr_param_a;
  double sigma = ws->sigma;
  double e = ws->e;
  double alpha_primal = ws->alpha_primal;
  double alpha_dual = ws->alpha_dual;
  double alpha_tmp = ws->alpha_tmp;
  double gmm = ws->gmm;
  double LS_norm_p = ws->LS_norm_p;
  double LS_norm_d = ws->LS_norm_d;
  double LS_norm_c = ws->LS_norm_c;
  double norm_f = ws->norm_f;
  double norm_w = ws->norm_w;
  long J_nzmax = ws->J_nzmax;
  long JR_nzmax = ws->JR_nzmax;
  size_t H_nzmax = ws->H_nzmax;
  int nB = ws->nB;
  int nN = ws->nN;
  int nR = ws->nR;
  int nT = ws->nT;
  double nub = ws->nub;
  double unitur = ws->unitur;
  FILE* iterates = ws->iterates;
  char fws = ws->fws;
  char* str = ws->str;
  char* strToken = ws->strToken;

  switch (options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_UPDATE_S]) {
    case SICONOS_FRICTION_3D_IPM_IPARAM_UPDATE_S_EXTERNAL: {
      if (iteration == 0) {
        for (int i = 0; i < nd; i += d) {
          nub = NV_nrm2(2, velocity + i + 1);
          w[i] = w_tilde[i] + nub;
          s[i / d] = nub;
        }
      }

      primalResidual(velocity, H, globalVelocity, w, primalConstraint, &pinfeas,
                     tol);  // primalConstraint = u - H*v -w
      dualResidual(M, globalVelocity, H, reaction, f, dualConstraint, &dinfeas,
                   tol);  // dualConstraint =  M*v - H'*r - f
      dualgap = dualGap(M, f, w, globalVelocity, reaction, nd, m);
      JA_prod(velocity, reaction, nd, n, complemConstraint);
      for (int k = 0; k < nd; complemConstraint[k] -= 2. * barr_param, k += d);
      complem = NV_nrm2(nd, complemConstraint);
      udotr = NV_dot(nd, velocity, reaction);
      projerr = projectionError(velocity, reaction, n, tol);
      for (int i = 0; i < nd; i += d) {
        nub = NV_nrm2(2, velocity + i + 1);
        diff_fixp_vec[i / d] = s[i / d] - nub;
      }
      diff_fixp = NV_nrm2(n, diff_fixp_vec);

      totalresidual_mu = fmax(fmax(pinfeas, dinfeas), complem);
      totalresidual = fmax(totalresidual_mu, diff_fixp);

      if (totalresidual <= tol)  // SUCCESS => need to quit the main loop
      {
        numerics_printf_verbose(
            1, "| %3i | %8.1e | %.1e | %.1e | %.1e | %.1e | %.1e | %.1e | %.1e |", iteration,
            dualgap, pinfeas, dinfeas, udotr, diff_fixp, complem, projerr, barr_param);

        for (int i = 0; i < n; i++) {
          unitur = NV_dot(3, velocity + 3 * i, reaction + 3 * i);
          if (unitur < 0)
            numerics_printf_verbose(1, "gfc3d_ipm_fp: cone %d, u.r < 0: %9.2e", i, unitur);
        }

        hasNotConverged = 0;
      }

      else if (totalresidual_mu <= tol)  // Finish solving ls (1 time) => update s after
      {
        numerics_printf_verbose(
            1, "| %3i | %8.1e | %.1e | %.1e | %.1e | %.1e | %.1e | %.1e | %.1e |", iteration,
            dualgap, pinfeas, dinfeas, udotr, diff_fixp, complem, projerr, barr_param);

        numerics_printf_verbose(1,
                                "| it  |  dualgap | pinfeas | dinfeas |  <u, r> |  |s-ub| | "
                                "complem | prj err | barpram |  2*n*mu |  alpha  |  |dv|   "
                                "|  |du|   |  |dr|   | ls prim | ls dual | ls comp |");

        // update s
        for (int i = 0; i < nd; i += d) {
          nub = NV_nrm2(2, velocity + i + 1);
          w[i] = w_tilde[i] + nub;
          s[i / d] = nub;
        }
      }

      break;
    }

    case SICONOS_FRICTION_3D_IPM_IPARAM_UPDATE_S_INTERNAL: {
      // update s
      for (int i = 0; i < nd; i += d) {
        nub = NV_nrm2(2, velocity + i + 1);
        w[i] = w_tilde[i] + nub;
        s[i / d] = nub;
      }
      diff_fixp = 0.;

      primalResidual(velocity, H, globalVelocity, w, primalConstraint, &pinfeas,
                     tol);  // primalConstraint = u - H*v -w
      dualResidual(M, globalVelocity, H, reaction, f, dualConstraint, &dinfeas,
                   tol);  // dualConstraint =  M*v - H'*r - f
      dualgap = dualGap(M, f, w, globalVelocity, reaction, nd, m);
      JA_prod(velocity, reaction, nd, n, complemConstraint);
      for (int k = 0; k < nd; complemConstraint[k] -= 2. * barr_param, k += d);
      complem = NV_nrm2(nd, complemConstraint);
      udotr = NV_dot(nd, velocity, reaction);
      projerr = projectionError(velocity, reaction, n, tol);

      totalresidual = fmax(fmax(pinfeas, dinfeas), complem);

      if (totalresidual <= tol)  // SUCCESS => need to quit the main loop
      {
        numerics_printf_verbose(
            1, "| %3i | %8.1e | %.1e | %.1e | %.1e | %.1e | %.1e | %.1e | %.1e |", iteration,
            dualgap, pinfeas, dinfeas, udotr, diff_fixp, complem, projerr, barr_param);

        for (int i = 0; i < n; i++) {
          unitur = NV_dot(3, velocity + 3 * i, reaction + 3 * i);
          if (unitur < 0)
            numerics_printf_verbose(1, "gfc3d_ipm_fp: cone %d, u.r < 0: %9.2e", i, unitur);
        }

        hasNotConverged = 0;
      }
      break;
    }

    default: {
      printf("gfc3d_IPM_fixed: update_s strategy is unknown. \n\n");
    }
  }

  /* ---- copy back modified state ---- */
  ws->hasNotConverged = hasNotConverged;
  ws->pinfeas = pinfeas;
  ws->dinfeas = dinfeas;
  ws->complem = complem;
  ws->dualgap = dualgap;
  ws->udotr = udotr;
  ws->projerr = projerr;
  ws->totalresidual = totalresidual;
  ws->totalresidual_mu = totalresidual_mu;
  ws->diff_fixp = diff_fixp;
  ws->nub = nub;
  ws->unitur = unitur;
}
#pragma GCC diagnostic pop

void gfc3d_IPM_fixed(GlobalFrictionContactProblem* restrict problem, double* restrict reaction,
                     double* restrict velocity, double* restrict globalVelocity,
                     int* restrict info, SolverOptions* restrict options, double barr_param,
                     const char* problem_name) {
  int m = problem->M->size0;
  int nd = problem->H->size1;
  int d = problem->dimension;
  int n = problem->numberOfContacts;

  int no_m = 0, no_nd = 0;

  NumericsMatrix* M = NULL;
  NumericsMatrix* M_original = NULL;
  NumericsMatrix* H_tilde = NULL;
  NumericsMatrix* eye_nd = NM_eye(nd);

  /* symmetrization of the matrix M */
  if (!(NM_is_symmetric(problem->M))) {
    numerics_printf_verbose(1, "gfc3d_ipm_fp: M is not symmetric, (M + M^T)/2 is used");
    NumericsMatrix* MT = NM_transpose(problem->M);
    NumericsMatrix* MSym = NM_add(1 / 2., problem->M, 1 / 2., MT);
    M_original = problem->M; /* keep the user-provided matrix for restoration */
    problem->M = MSym;
    NM_free(MT);
  }

  M = problem->M;
  H_tilde = NM_transpose(problem->H);

  NumericsMatrix* minus_M = NM_copy(M);
  NM_scal(-1.0, minus_M);

  // initialize solver if it is not set
  int internal_allocation = 0;
  size_t work_size = (size_t)(m + nd + nd);
  if (!options->dWork || (options->dWorkSize < work_size)) {
    gfc3d_IPM_init(problem, options, work_size);
    internal_allocation = 1;
  }

  Gfc3d_IPM_init_data* data = (Gfc3d_IPM_init_data*)options->solverData;
  data->cholesky_failed = 0;
  NumericsMatrix* P_mu = data->P_mu->mat;
  // NumericsMatrix* P_mu_inv = data->P_mu->inv_mat;

  double* w_tilde = problem->b;
  double* w = data->tmp_vault_nd[no_nd++];
  double* f = problem->q;

  NumericsMatrix* H = NM_multiply(P_mu, H_tilde);
  NM_gemv(1.0, P_mu, w_tilde, 0.0, w);

  double alpha_primal = data->internal_params->alpha_primal;
  double alpha_dual = data->internal_params->alpha_dual;

  // Copy the initial data into executive vars
  NV_copy(nd, data->starting_point->reaction, reaction);
  NV_copy(nd, data->starting_point->velocity, velocity);
  NV_copy(m, data->starting_point->globalVelocity, globalVelocity);

  // // computation of the global velocity vector: v = M\(H'*r+f)
  // for (int  i = 0; i<m; i++) globalVelocity[i] = f[i];
  // NM_tgemv(1.0, H, reaction, 1.0, globalVelocity);
  // NM_Cholesky_solve(NM_preserve(M), globalVelocity, 1);

  double tol = options->dparam[SICONOS_DPARAM_TOL];
  int max_iter = options->iparam[SICONOS_IPARAM_MAX_ITER];

  double gmmp1 = options->dparam[SICONOS_FRICTION_3D_IPM_GAMMA_PARAMETER_1];
  double gmmp2 = options->dparam[SICONOS_FRICTION_3D_IPM_GAMMA_PARAMETER_2];

  int hasNotConverged = 1;
  int iteration = 0;
  double pinfeas = 1e300;
  double dinfeas = 1e300;
  double complem = 1e300;
  double dualgap = 1e300;
  double udotr = 1e300;
  double projerr = 1e300;
  double unitur = 1e300;
  double totalresidual = 1e300, totalresidual_mu = 1e300;
  double diff_fixp = 1e300, nub = 1e300;
  double* diff_fixp_vec = NV_calloc(n);

  double* primalConstraint = data->tmp_vault_nd[no_nd++];
  double* dualConstraint = data->tmp_vault_m[no_m++];
  double* complemConstraint = data->tmp_vault_nd[no_nd++];

  double gmm = gmmp1 + gmmp2;
  // double barr_param_a, e;
  // double norm_f = NV_nrm2(m, f);
  // double norm_w = NV_nrm2(nd, w);

  double* d_globalVelocity = data->tmp_vault_m[no_m++];
  double* d_velocity = data->tmp_vault_nd[no_nd++];
  double* d_reaction = data->tmp_vault_nd[no_nd++];
  double* s = NV_calloc(n);

  double* rhs = options->dWork;
  double* rhs_2 = NV_calloc(m + 2 * nd);

  double* Hvw = data->tmp_vault_nd[no_nd++];
  double* r_Qp_u = data->tmp_vault_nd[no_nd++];
  double* r_Qp_u_inv = data->tmp_vault_nd[no_nd++];

  // double norm_q = NV_nrm2(m, problem->q);
  // double norm_b = NV_nrm2(nd, problem->b);

  /* norm of the residuals of teh second linear system */
  double LS_norm_d = 0;  // dual feaqsibility
  double LS_norm_c = 0;  // complementarity

  NumericsMatrix* J = NULL;
  long J_nzmax = 0;
  size_t H_nzmax = NM_nnz(H);

  numerics_printf_verbose(1, "LS solution: 2x2 NT scaling with QpH, mu fixed, s fixed\n");

  numerics_printf_verbose(
      1,
      "| it  |  dualgap | pinfeas | dinfeas |  <u, r> |  |s-ub| | complem | prj err | barpram "
      "|  2*n*mu |  alpha  |  |dv|   |  |du|   |  |dr|   | ls dual | ls comp |");
  numerics_printf_verbose(
      1,
      "---------------------------------------------------------------------------------------"
      "-----------------------------------------------------------------------");

  FILE* iterates = NULL;

  char* str = strdup(problem_name);
  const char* separators = "/";
  char* strToken = strtok(str, separators);
  for (int i = 0; i < 5; i++) {
    if (strToken != NULL) strToken = strtok(NULL, separators);
  }
  strToken = strtok(strToken, ".");

  char matlab_name[100];

  /* writing data in a Matlab file */
  if (options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_ITERATES_MATLAB_FILE]) {
    snprintf(matlab_name, sizeof(matlab_name), "iterates_muF_sF.m");
    iterates = fopen(matlab_name, "a+");
    fprintf(iterates, "data(end+1).name = \"%s\";\n", strToken);
    fprintf(iterates, "data(end).val = [\n");
  }

  /* ---- Pack all workspace into a single struct for the fixed step function ---- */
  gfc3d_IPM_workspace ws = {0};
  ws.m = m;
  ws.nd = nd;
  ws.d = d;
  ws.n = n;
  ws.type = NORM_2;
  ws.tol = tol;
  ws.max_iter = max_iter;
  ws.problem = problem;
  ws.options = options;
  ws.data = data;
  ws.gmmp1 = gmmp1;
  ws.gmmp2 = gmmp2;
  ws.gmm = gmm;
  ws.M = M;
  ws.H_tilde = H_tilde;
  ws.H = H;
  ws.minus_M = minus_M;
  ws.eye_nd = eye_nd;
  ws.J = J;
  ws.w_tilde = w_tilde;
  ws.w = w;
  ws.f = f;
  ws.reaction = reaction;
  ws.velocity = velocity;
  ws.globalVelocity = globalVelocity;
  ws.primalConstraint = primalConstraint;
  ws.dualConstraint = dualConstraint;
  ws.complemConstraint = complemConstraint;
  ws.d_globalVelocity = d_globalVelocity;
  ws.d_velocity = d_velocity;
  ws.d_reaction = d_reaction;
  ws.s = s;
  ws.rhs = rhs;
  ws.rhs_2 = rhs_2;
  ws.Hvw = Hvw;
  ws.r_Qp_u = r_Qp_u;
  ws.r_Qp_u_inv = r_Qp_u_inv;
  ws.diff_fixp_vec = diff_fixp_vec;
  ws.internal_allocation = internal_allocation;
  ws.hasNotConverged = hasNotConverged;
  ws.iteration = iteration;
  ws.pinfeas = pinfeas;
  ws.dinfeas = dinfeas;
  ws.complem = complem;
  ws.udotr = udotr;
  ws.dualgap = dualgap;
  ws.projerr = projerr;
  ws.totalresidual = totalresidual;
  ws.totalresidual_mu = totalresidual_mu;
  ws.diff_fixp = diff_fixp;
  ws.barr_param = barr_param;
  ws.alpha_primal = alpha_primal;
  ws.alpha_dual = alpha_dual;
  ws.LS_norm_d = LS_norm_d;
  ws.LS_norm_c = LS_norm_c;
  ws.J_nzmax = J_nzmax;
  ws.H_nzmax = H_nzmax;
  ws.nub = nub;
  ws.unitur = unitur;
  ws.iterates = iterates;
  ws.str = str;
  ws.strToken = strToken;

  while (iteration < max_iter) {
    gfc3d_ipm_fixed_step(&ws);

    /* ---- sync main-loop locals from workspace ---- */
    hasNotConverged = ws.hasNotConverged;
    pinfeas = ws.pinfeas;
    dinfeas = ws.dinfeas;
    complem = ws.complem;
    udotr = ws.udotr;
    dualgap = ws.dualgap;
    projerr = ws.projerr;
    totalresidual = ws.totalresidual;
    totalresidual_mu = ws.totalresidual_mu;
    diff_fixp = ws.diff_fixp;
    nub = ws.nub;
    unitur = ws.unitur;

    if (hasNotConverged == 0) {
      if (options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_ITERATES_MATLAB_FILE]) {
        fprintf(
            iterates,
            "%d %.10e %.10e %.10e %.10e %.10e %.10e %.10e %.10e %.10e %.10e %.10e %.10e;\n",
            iteration, pinfeas, dinfeas, udotr, complem, projerr, barr_param, alpha_primal,
            fabs(d_globalVelocity[NV_iamax(m, d_globalVelocity)]),
            fabs(d_velocity[NV_iamax(nd, d_velocity)]),
            fabs(d_reaction[NV_iamax(nd, d_reaction)]), LS_norm_d, LS_norm_c);
      }
      break;
    }

    J = NM_create(NM_SPARSE, m + nd, m + nd);
    J_nzmax = (long)((size_t)((d * d) * (m / d)) + H_nzmax + H_nzmax + (size_t)nd);
    NM_triplet_alloc(J, J_nzmax);
    J->sparse->origin = NSM_TRIPLET;

    NumericsMatrix* QpH = gfc3d_ipm_fp_qnt_ph(velocity, reaction, H, nd, n);
    NumericsMatrix* QpHt = NM_transpose(QpH);

    NM_insert(J, minus_M, 0, 0);
    NM_insert(J, QpH, m, 0);
    NM_insert(J, QpHt, 0, m);
    NM_insert(J, eye_nd, m, m);

    if (QpH) QpH = NM_free(QpH);
    if (QpHt) QpHt = NM_free(QpHt);

    if (NM_isnan(J)) {
      numerics_printf_verbose(1, "The Jacobian matrix J contains NaN");
      hasNotConverged = 2;
      if (J) J = NM_free(J);
      break;
    }

    QNTpz(velocity, reaction, velocity, nd, n, r_Qp_u);  // r_Qp_u <- u_hat
    JA_inv(r_Qp_u, nd, n, r_Qp_u_inv);                   // r_Qp_u_inv <- u_hat_inv
    NV_scal(nd, -2. * barr_param, r_Qp_u_inv);           // r_Qp_u_inv <= -2 * mu * u_hat_inv

    NV_copy(m, dualConstraint, rhs);
    NM_gemv(1.0, H, globalVelocity, 0.0, Hvw);
    NV_axpy(nd, 1.0, w, Hvw);  // Hvw will be used for the computation of r_du
    QNTpz(velocity, reaction, Hvw, nd, n, rhs + m);
    NV_axpy(nd, 1.0, r_Qp_u_inv, rhs + m);
    NV_scal(nd, -1.0, rhs + m);

    NV_copy(m + nd, rhs, rhs_2);

    NSM_linearSolverParams(J)->solver = NSM_HSL;
    NM_LDLT_solve(J, rhs, 1);

    NV_copy(m, rhs, d_globalVelocity);
    QNTpz(velocity, reaction, rhs + m, nd, n, d_reaction);
    NM_gemv(1.0, H, d_globalVelocity, 0.0, d_velocity);  // d_velocity <- H*dv
    NV_axpy(nd, 1.0, Hvw, d_velocity);                   // d_velocity <- H*v + w + H*dv
    NV_axpy(nd, -1.0, velocity, d_velocity);             // d_velocity <- H*(v + dv) + w  - u

    double* rhs_tmp = NV_calloc(m + nd);
    NV_copy(m + nd, rhs_2, rhs_tmp);
    NM_gemv(1.0, J, rhs, -1.0, rhs_tmp);
    LS_norm_d = NV_nrm2(m, rhs_tmp);
    LS_norm_c = NV_nrm2(nd, rhs_tmp + m);

    free(rhs_tmp);

    if (J) J = NM_free(J);

    /* computing the affine step-length */
    alpha_primal = getStepLength(velocity, d_velocity, nd, n, gmm);
    alpha_dual = getStepLength(reaction, d_reaction, nd, n, gmm);

    if (alpha_primal < alpha_dual)
      alpha_dual = alpha_primal;
    else
      alpha_primal = alpha_dual;

    /* updating the gamma parameter used to compute the step-length */
    gmm = gmmp1 + gmmp2 * fmin(alpha_primal, alpha_dual);

    numerics_printf_verbose(1,
                            "| %3i | %8.1e | %.1e | %.1e | %.1e | %.1e | %.1e | %.1e | %.1e | "
                            "%.1e | %.1e | %.1e | %.1e | %.1e | %.1e | %.1e |",
                            iteration, dualgap, pinfeas, dinfeas, udotr, diff_fixp, complem,
                            projerr, barr_param, 2 * n * barr_param, alpha_primal,
                            fabs(d_globalVelocity[NV_iamax(m, d_globalVelocity)]),
                            fabs(d_velocity[NV_iamax(nd, d_velocity)]),
                            fabs(d_reaction[NV_iamax(nd, d_reaction)]), LS_norm_d, LS_norm_c);

    if (options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_ITERATES_MATLAB_FILE]) {
      fprintf(iterates,
              "%d %.10e %.10e %.10e %.10e %.10e %.10e %.10e %.10e %.10e %.10e %.10e %.10e;\n",
              iteration, pinfeas, dinfeas, udotr, complem, projerr, barr_param, alpha_primal,
              fabs(d_globalVelocity[NV_iamax(m, d_globalVelocity)]),
              fabs(d_velocity[NV_iamax(nd, d_velocity)]),
              fabs(d_reaction[NV_iamax(nd, d_reaction)]), LS_norm_d, LS_norm_c);
    }

    /* ----- Update variables ----- */

    if (NV_isnan(d_globalVelocity, m) | NV_isnan(d_velocity, nd) | NV_isnan(d_reaction, nd)) {
      hasNotConverged = 2;
      break;
    }
    NV_axpy(m, alpha_primal, d_globalVelocity, globalVelocity);
    NV_axpy(nd, alpha_primal, d_velocity, velocity);
    NV_axpy(nd, alpha_dual, d_reaction, reaction);

    iteration++;
  }  // while loop

  int nB = 0, nN = 0, nR = 0;
  double ns = 0.0;
  double somme_norm = 0.0;
  int nsc = FrictionContactProblem_compute_strict_complementarity_3d_bnrt(
      velocity, reaction, (size_t)n, &nB, &nN, &nR, &ns, &somme_norm, 0);
  if (nsc < n)
    numerics_printf_verbose(1, "Ratio of Strict complementarity solutions: %4i / %4d = %4.2f",
                            nsc, n, (double)nsc / n);
  else
    numerics_printf_verbose(
        1, "Strict complementarity satisfied: %4i / %4d  %9.2e %9.2e  %4i %4i %4i", nsc, n, ns,
        ns / somme_norm, nB, nN, nR);

  /* ----- cleanup: save starting point and free memory ------ */
  gfc3d_IPM_cleanup_data cd = {0};
  cd.problem = problem;
  cd.options = options;
  cd.internal_allocation = internal_allocation;
  cd.hasNotConverged = hasNotConverged;
  cd.m = m;
  cd.nd = nd;
  cd.iteration = iteration;
  cd.velocity = velocity;
  cd.reaction = reaction;
  cd.globalVelocity = globalVelocity;
  cd.s = s;
  cd.diff_fixp_vec = diff_fixp_vec;
  cd.totalresidual = totalresidual;
  cd.M = M;
  cd.M_original = M_original;
  cd.H_tilde = H_tilde;
  cd.H = H;
  cd.minus_M = minus_M;
  cd.eye_nd = eye_nd;
  cd.iterates = iterates;
  cd.write_matlab_footer = 1;
  cd.restore_scaling = 0;

  gfc3d_ipm_fp_cleanup(&cd, info);
  free(str);
}
