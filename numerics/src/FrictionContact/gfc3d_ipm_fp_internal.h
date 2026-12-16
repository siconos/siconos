// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef GFC3D_IPM_FP_INTERNAL_H
#define GFC3D_IPM_FP_INTERNAL_H

/*!\file gfc3d_ipm_fp_internal.h
  \brief Internal state of the GFC3D interior point method of gfc3d_ipm_fp.c, shared with the
  fixed barrier parameter research solver gfc3d_IPM_fixed (gfc3d_ipm_fp_fixed.c). Not
  installed.
*/

#include <stdio.h>  // for FILE

#include "CSparseMatrix.h"
#include "GlobalFrictionContactProblem.h"
#include "NumericsFwd.h"
#include "NumericsMatrix.h"
#include "SolverOptions.h"
#include "gfc3d_ipm_kkt.h"
#include "gfc3d_ipm_tools.h"

#if defined(__cplusplus)
extern "C" {
#endif

/* Bundle of resources that must be released at the end of gfc3d_IPM and gfc3d_IPM_fixed.
 * Keeping them in one place guarantees a single cleanup path for both functions. */
typedef struct {
  GlobalFrictionContactProblem* problem;
  SolverOptions* options;
  int internal_allocation;
  int hasNotConverged;
  int restore_scaling;
  int write_matlab_footer;
  int m;
  int nd;
  int iteration;
  double* velocity;
  double* reaction;
  NumericsMatrix* M;
  NumericsMatrix* M_original;
  double* globalVelocity;
  double* s;
  double* diff_fixp_vec;
  double totalresidual;
  NumericsMatrix* P_mu;
  NumericsMatrix* P_mu_inv;
  NumericsMatrix* H_tilde;
  NumericsMatrix* H;
  NumericsMatrix* minus_H;
  NumericsMatrix* Minv;
  NumericsMatrix* minus_M;
  NumericsMatrix* minus_Ht;
  NumericsMatrix* eye_nd;
  NumericsMatrix* Ht;
  FILE* iterates;

  /* extra workspace used by gfc3d_IPM */
  double* r_rhs;
  double* r_rhs_2;
  double* r_dv;
  double* r_du;
  double* r_dr;
  double* r_adu;
  double* r_adr;
  double* r_dr_a;
  double* r_du_a;
  double* r_dv_a;
  double* Hvw;
  double* rhs_2;
  double* sr_rhs;
  double* sr_rhs_2;
  double* phiu;
  double* d_globalVelocity;
  double* d_velocity;
  double* d_reaction;
  short* a_velo;
  short* a_reac;
} gfc3d_IPM_cleanup_data;

/* Workspace used by gfc3d_IPM and gfc3d_IPM_fixed.  Grouping the state in one struct lets us
 * split the per-linear-system-formulation switch bodies into separate functions without
 * passing dozens of arguments. */
typedef struct {
  /* problem dimensions */
  int m, nd, d, n;
  int type;
  double tol;
  int max_iter;

  /* handles */
  GlobalFrictionContactProblem* problem;
  SolverOptions* options;
  Gfc3d_IPM_init_data* data;

  /* algorithm parameters */
  double sgmp1, sgmp2, sgmp3;
  double gmmp1, gmmp2;
  double gmm;

  /* matrices */
  NumericsMatrix *M, *H_tilde, *H, *minus_H, *minus_Ht, *Ht, *minus_M, *Minv, *eye_nd;
  NumericsMatrix *J, *JR, *Qp2;

  /* vectors */
  double *w, *w_tilde, *f;
  double *reaction, *velocity, *globalVelocity;
  double *primalConstraint, *dualConstraint, *complemConstraint;
  double *rhs, *rhs_2;
  double *v_plus_dv, *r_plus_dr, *dvdr_jprod;
  double *r_rhs, *r_rhs_2, *sr_rhs, *sr_rhs_2;
  double *d_globalVelocity, *d_velocity, *d_reaction;
  double* Hvw;
  double* p2;
  double *velocity_t, *d_velocity_t, *d_reaction_t, *velocity_t_inv;
  double *d_s, *s;
  double* phiu;
  double *r_dv, *r_du, *r_dr, *r_dv_a, *r_du_a, *r_dr_a, *r_adu, *r_adr;
  short *a_velo, *a_reac;

  /* gfc3d_IPM_fixed specific */
  double* diff_fixp_vec;
  double *r_Qp_u, *r_Qp_u_inv;

  /* iteration state */
  int internal_allocation;
  int hasNotConverged;
  int iteration;
  int jacobian_is_nan;
  double pinfeas, dinfeas, complem, udotr, dualgap, projerr;
  double totalresidual, totalresidual_Jor, totalresidual_mu, diff_fixp;
  double barr_param, barr_param_a, sigma, e;
  double alpha_primal, alpha_dual, alpha_tmp;
  double LS_norm_p, LS_norm_d, LS_norm_c;
  double norm_f, norm_w;
  long J_nzmax, JR_nzmax;
  size_t H_nzmax;
  int nB, nN, nR, nT;
  double nub, unitur;

  /* misc */
  FILE* iterates;
  char fws;
  char* str;
  char* strToken;

  /* Schur complement on v of the form LS_2X2_QPH (NEWTON_FACTORIZATION_SCHUR_CHOLMOD,
     gfc3d_ipm_fp_schur_factorize): Cholesky of K = M + B^T B, B = Qp H, kept from the
     predictor to the corrector of an iteration; the symbolic analysis is kept across the
     iterations */
  void* schur_chol; /* NM_CHOLMOD_WS */
  CSparseMatrix* schur_B;
  CSparseMatrix* schur_Bt;
  int schur_ok; /* 1: the systems of this iteration are solved with K */
  /* 0: not decided yet, 1: Schur complement, -1: LDL^T of JR (decided at the first iteration)
   */
  int schur_use;
  /* LDL^T of JR by MUMPS (gfc3d_ipm_use_mumps): 0 not decided yet, 1 yes, -1 no */
  int jr_mumps;
  /* form LS_2X2_QPH: QpH and JR with a fixed pattern, built at the first iteration and
     updated in place (gfc3d_ipm_kkt.h); they own the matrices QpH and JR of the iteration */
  gfc3d_ipm_kkt* kkt;
  /* form LS_2X2_QPH: Nesterov-Todd vector of the iteration, Qp z = Qx50y(nt_p2, z) (computed
     once in the predictor; QNTpz recomputes it at each call), size nd */
  double* nt_p2;
} gfc3d_IPM_workspace;

/** Releases the resources of cd and sets *info to cd->hasNotConverged. */
void gfc3d_ipm_fp_cleanup(gfc3d_IPM_cleanup_data* cd, int* info);

/** \return a new matrix Q_p H, p the Nesterov-Todd vector of the pair (x, y) (varsCount
    cones of size vecSize / varsCount) */
NumericsMatrix* gfc3d_ipm_fp_qnt_ph(const double* const x, const double* const y,
                                    NumericsMatrix* H, const int vecSize, const int varsCount);

#if defined(__cplusplus)
}
#endif

#endif
