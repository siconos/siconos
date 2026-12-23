// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/* solver based on Interior Point Method (IPM) for friction-contact 3D problem based on an AVI
 * reformulation Vincent Acary, Paul Armand, Hoang Minh NGUYEN. High-accuracy computation of
 * rolling friction contact problems. 2022. https://hal.inria.fr/hal-03741048
 */

/* GFC3D_IPM_FP: interior point method on the second-order cone (convex) problem associated
 *  with the friction-contact problem, with a fixed point on s = |u_T|.
 *
 *  References:
 *  V. Acary, P. Armand, H. M. Nguyen, M. Shpakovych. Second-order cone programming for
 *  frictional contact mechanics using interior point algorithm. Optimization Methods and
 *  Software 39(3):634-663, 2024. doi:10.1080/10556788.2023.2296438,
 *  https://hal.science/hal-03913568
 *
 *  V. Acary, P. Armand, H. M. Nguyen. High-accuracy computation of rolling friction contact
 *  problems. 2022. https://hal.inria.fr/hal-03741048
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

#include "gfc3d_ipm_fp_internal.h"
#include "gfc3d_ipm_kkt.h"
#include "gfc3d_ipm_tools.h"
#ifdef SICONOS_HAS_CHOLMOD
#include "NumericsMatrix_internal.h"  // NM_CHOLMOD_*
#endif
#include "siconos_debug.h"

/* Returns the product Q_{p}*H where p is the NT vector related to the pair (x,y) and H is the
 * matrix of the linear constraint. */
NumericsMatrix* gfc3d_ipm_fp_qnt_ph(const double* const x, const double* const y,
                                    NumericsMatrix* H, const int vecSize,
                                    const int varsCount) {
  double* a = NV_calloc(vecSize);
  double* b = NV_calloc(vecSize);

  Qx05y(x, y, vecSize, varsCount, a);
  Jsqrtinv(a, vecSize, varsCount, b);
  Qx05y(x, b, vecSize, varsCount, a);

  NumericsMatrix* QpH = NM_new();

  // Qx50y(a, z, vecSize, varsCount, out);
  NM_types storage = H->storageType;
  switch (storage) {
      /* case NM_DENSE: */
      /*   cblas_dgemv(CblasColMajor, CblasNoTrans, sizeY, sizeX, alpha, A->dense, sizeY, x,
       * 1, beta, y, 1); */
      /*   break; */
      /* /\* SparseBlock storage *\/ */
      /* case NM_SPARSE_BLOCK: */
      /*   SBM_gemv_3x3(sizeX, sizeY, A->sparse_block, x, y); */
      /*   break; */
      /* coordinate */
    case NM_SPARSE: {
      CSparseMatrix* H_csc = NM_csc(H);
      CSparseMatrix* QpH_csc =
          cs_spalloc(H->size0, H->size1, H_csc->nzmax, 1, 0); /* allocate result */

      CS_INT i, p, *Hp, *Hi;
      Hp = H_csc->p;
      Hi = H_csc->i;

      CS_INT *QpHp, *QpHi;
      QpHp = QpH_csc->p;

      CS_ENTRY *Hx, *QpHx;
      Hx = H_csc->x;

      // int dimension = (int)(vecSize / varsCount);  // should be used to work
      // properly
      //                                                       // on different dimension of
      //                                                       cones.

      double* z_beta = b;
      for (CS_INT k = 0; k < H->size0; k++) z_beta[k] = 0;

      int* beta = (int*)malloc((size_t)(H->size0 / 3) * sizeof(int));
      for (CS_INT k = 0; k < H->size0 / 3; k++) beta[k] = -1;

      CS_INT nz = 0;
      for (CS_INT k = 0; k < H->size1; k++) {
        /* search for beta and z_beta that are non null in the column k of H */
        CS_INT n_beta = -1, beta_old = -1;
        for (p = Hp[k]; p < Hp[k + 1]; p++) {
          i = Hi[p];
          z_beta[i] = Hx[p];
          CS_INT beta_current = i / 3;
          if (beta_old != beta_current) {
            n_beta++;
            beta_old = beta_current;
          }
          beta[n_beta] = (int)beta_current;
        }
        n_beta++;

        QpHp[k] = nz; /* column k of QpH starts here */

        /* reallocate if needed */
        if ((nz + H->size0) > QpH_csc->nzmax &&
            !cs_sprealloc(QpH_csc, 2 * (QpH_csc->nzmax) + H->size0)) {
          free(beta);
          return NULL; /* out of memory */
        }
        QpHi = QpH_csc->i;
        QpHx = QpH_csc->x; /* C->i and C->x may be reallocated */

        /* multiplication and storage */
        for (int b = 0; b < n_beta; b++) {
          CS_INT alpha = beta[b];

          Qx50y(&a[alpha * 3], &z_beta[alpha * 3], 3, 1, QpHx + nz);

          /* store out in QpH */
          QpHi[nz++] = alpha * 3;
          QpHi[nz++] = alpha * 3 + 1;
          QpHi[nz++] = alpha * 3 + 2;

          z_beta[alpha * 3] = 0.0;
          z_beta[alpha * 3 + 1] = 0.0;
          z_beta[alpha * 3 + 2] = 0.0;
          beta[b] = -1;
        }
      }  // end loop k

      QpHp[H->size1] = nz;
      cs_sprealloc(QpH_csc, 0);

      QpH->storageType = H->storageType;
      numericsSparseMatrix(QpH)->csc = QpH_csc;
      QpH->size0 = (int)QpH->sparse->csc->m;
      QpH->size1 = (int)QpH->sparse->csc->n;
      numericsSparseMatrix(QpH)->origin = NSM_CSC;
      free(beta);
      break;
    } break;
    default:
      fprintf(stderr, "Numerics, GFC3D IPM, qnt_ph failed, unknown storage type for H.\n");
      return NULL;
  }
  free(a);
  free(b);
  return QpH;
}

/* Writing problem data under a Matlab format in a file  */
/* The data are printed under the form of a dense format */
/* problem: min .5 v'*M*v + f'*v, s.t. H*v + w \in K (Lorentz cone)
   d = dimenion
   n = number of contact points
   m = number of degrees of freedom
   M = m x m matrix
   f = m-vector
   H = n*d x m matrix
   w = n*d-vector */
static void print_data_prob_matlab_file(NumericsMatrix* M, double* f, NumericsMatrix* H,
                                        double* w, int d, int n, int m, double* mu,
                                        FILE* file) {
  fprintf(file, "d = %3i;\n", d);
  fprintf(file, "n = %6i;\n", n);
  fprintf(file, "m = %6i;\n", m);

  fprintf(file, "M = [\n");
  CSparseMatrix_print_in_Matlab_file(NM_triplet(M), 0, file);
  fprintf(file, "];\n");
  fprintf(file, "M = sparse(int32(M(:,1)), int32(M(:,2)), M(:,3));\n");

  fprintf(file, "H = [\n");
  CSparseMatrix_print_in_Matlab_file(NM_triplet(H), 0, file);
  fprintf(file, "];\n");
  fprintf(file, "H = sparse(int32(H(:,1)), int32(H(:,2)), H(:,3));\n");

  fprintf(file, "f = [");
  for (int i = 0; i < m; i++) {
    fprintf(file, "%22.14e; ", -f[i]);
  }
  fprintf(file, "];\n");

  fprintf(file, "w = [");
  for (int i = 0; i < n * d; i++) {
    fprintf(file, "%22.14e; ", w[i]);
  }
  fprintf(file, "];\n");

  fprintf(file, "mu = [");
  for (int i = 0; i < n; i++) {
    fprintf(file, "%22.14e; ", mu[i]);
  }
  fprintf(file, "];\n");
}

// /* print iteres under a Matlab format in a file */
// /* iteration = index of the iteration
//    v = global velocity
//    u = velocity
//    r = reaction
//    d = dimenion
//    n = number of contact points
//    m = number of degrees of freedom
// */
// static void printIteresProbMatlabFile(int iteration, double* v, double* u, double* r,
//                                       double* dv, double* du, double* dr, int d, int n, int
//                                       m, FILE* file) {
//   fprintf(file, "v(%3i,:) = [", iteration + 1);
//   for (int i = 0; i < m; i++) {
//     fprintf(file, "%8.20e, ", v[i]);
//   }
//   fprintf(file, "];\n");

//   fprintf(file, "u(%3i,:) = [", iteration + 1);
//   for (int i = 0; i < n * d; i++) {
//     fprintf(file, "%8.20e, ", u[i]);
//   }
//   fprintf(file, "];\n");

//   fprintf(file, "r(%3i,:) = [", iteration + 1);
//   for (int i = 0; i < n * d; i++) {
//     fprintf(file, "%8.20e, ", r[i]);
//   }
//   fprintf(file, "];\n");

//   fprintf(file, "dv(%3i,:) = [", iteration + 1);
//   for (int i = 0; i < m; i++) {
//     fprintf(file, "%8.20e, ", dv[i]);
//   }
//   fprintf(file, "];\n");

//   fprintf(file, "du(%3i,:) = [", iteration + 1);
//   for (int i = 0; i < n * d; i++) {
//     fprintf(file, "%8.20e, ", du[i]);
//   }
//   fprintf(file, "];\n");

//   fprintf(file, "dr(%3i,:) = [", iteration + 1);
//   for (int i = 0; i < n * d; i++) {
//     fprintf(file, "%8.20e, ", dr[i]);
//   }
//   fprintf(file, "];\n");

//   // fprintf(file,"pinfeas(%3i) = %20.16e;\n",iteration+1,pinfeas);
//   // fprintf(file,"dinfeas(%3i) = %20.16e;\n",iteration+1,dinfeas);
//   // fprintf(file,"udotr(%3i) = %20.16e;\n",iteration+1,udotr);
//   // fprintf(file,"residu(%3i) = %20.16e;\n",iteration+1,totalresidual);
//   // fprintf(file,"phiu(%3i) = %20.16e;\n",iteration+1,norm_phiu);
//   // // fprintf(file,"alpha_diff_phi(%3i) = %20.16e;\n",iteration+1,alpha_diff_phi);
//   // fprintf(file,"alpha_u(%3i) = %20.16e;\n",iteration+1,alpha_diff_phi);

//   return;
// }

// static void printVectorMatlabFile(int iteration, double* vec, int vecSize, FILE* file) {
//   fprintf(file, "vector(%4i,:) = [", iteration + 1);
//   for (int i = 0; i < vecSize; i++) {
//     fprintf(file, "%24.16e, ", vec[i]);
//   }
//   fprintf(file, "];\n");
//   return;
// }

/* Prepare the problem matrices: symmetrize M, optionally force sparse storage, and compute the
 * block-diagonal inverse Minv needed by the 1x1 QPH formulation. Outputs M (may point to
 * problem->M or a fresh copy), the original problem->M if it was symmetrized (NULL otherwise),
 * H_tilde and Minv. */
static void gfc3d_ipm_prepare_problem(GlobalFrictionContactProblem* problem,
                                      SolverOptions* options, int m, int nd,
                                      NumericsMatrix** M_out, NumericsMatrix** M_original_out,
                                      NumericsMatrix** H_tilde_out,
                                      NumericsMatrix** Minv_out) {
  /* symmetrization of the matrix M */
  *M_original_out = NULL;
  if (!(NM_is_symmetric(problem->M))) {
    numerics_printf_verbose(1, "gfc3d_ipm_fp: M is not symmetric, (M + M^T)/2 is used");
    NumericsMatrix* MT = NM_transpose(problem->M);
    NumericsMatrix* MSym = NM_add(1 / 2., problem->M, 1 / 2., MT);
    *M_original_out = problem->M; /* keep the user-provided matrix for restoration */
    problem->M = MSym;
    NM_free(MT);
  }

  /* if SICONOS_FRICTION_3D_FORCED_SPARSE_STORAGE is set, force a copy into NM_SPARSE
   * storageType */
  DEBUG_PRINTF("problem->M->storageType : %i\n", problem->M->storageType);
  if (options->iparam[SICONOS_FRICTION_3D_IPARAM_SPARSE_STORAGE] ==
          SICONOS_FRICTION_3D_FORCED_SPARSE_STORAGE &&
      problem->M->storageType == NM_SPARSE_BLOCK) {
    DEBUG_PRINT("Force a copy to sparse storage type\n");
    numerics_printf_verbose(1, "gfc3d_ipm_fp: force sparse storage");
    *M_out = NM_copy_to_sparse(problem->M, DBL_EPSILON);
  } else {
    *M_out = problem->M;
  }

  *Minv_out = NULL;
  if (options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_LS_FORM] ==
      SICONOS_FRICTION_3D_IPM_IPARAM_LS_1X1_QPH) {
    int block_number_of_M = (*M_out)->size0 / 3;
    size_t* blocksizes_of_M = (size_t*)malloc((size_t)block_number_of_M * sizeof(size_t));
    for (int i = 0; i < block_number_of_M; i++) *(blocksizes_of_M + i) = 3;
    *Minv_out = NM_inverse_diagonal_block_matrix(*M_out, block_number_of_M, blocksizes_of_M);
    free(blocksizes_of_M);
  }

  DEBUG_PRINTF("problem->M->storageType : %i\n", problem->H->storageType);
  if (options->iparam[SICONOS_FRICTION_3D_IPARAM_SPARSE_STORAGE] ==
          SICONOS_FRICTION_3D_FORCED_SPARSE_STORAGE &&
      problem->H->storageType == NM_SPARSE_BLOCK) {
    DEBUG_PRINT("Force a copy to sparse storage type\n");
    *H_tilde_out = NM_copy_to_sparse(NM_transpose(problem->H), DBL_EPSILON);
  } else {
    *H_tilde_out = NM_transpose(problem->H);
  }

  numerics_printf_verbose(
      1, "nnz M = %8zu density = %9.4f, \t size = (%i, %i)", NM_nnz(problem->M),
      (double)NM_nnz(problem->M) / 1.0 / problem->M->size0 / problem->M->size1,
      problem->M->size0, problem->M->size1);
  numerics_printf_verbose(1, "nnz H = %8zu density = %9.4f, \t mu = %.2e", NM_nnz(problem->H),
                          (double)NM_nnz(problem->H) / 1.0 / nd / m, problem->mu[0]);
}

/* Apply the friction-coefficient scaling (P_mu) to H_tilde and w, then build the derived
 * matrices needed by the IPM iterations (-H, -H^T, H^T, -M). */
static void gfc3d_ipm_scale_problem(NumericsMatrix* M, NumericsMatrix* H_tilde,
                                    GlobalFrictionContactProblem* problem,
                                    Gfc3d_IPM_init_data* data, int nd, NumericsMatrix** H_out,
                                    double** w_out, NumericsMatrix** minus_H_out,
                                    NumericsMatrix** minus_Ht_out, NumericsMatrix** Ht_out,
                                    NumericsMatrix** minus_M_out) {
  NumericsMatrix* P_mu = data->P_mu->mat;

  double* w_tilde = problem->b;
  double* w = data->tmp_vault_nd[0];

  NumericsMatrix* H = NM_multiply(P_mu, H_tilde);
  NM_gemv(1.0, P_mu, w_tilde, 0.0, w);

  NumericsMatrix* minus_H = NM_copy(H);
  NM_scal(-1.0, minus_H);
  NumericsMatrix* minus_Ht = NM_transpose(minus_H);
  NumericsMatrix* Ht = NM_transpose(H);

  NumericsMatrix* minus_M = NM_copy(M);
  NM_scal(-1.0, minus_M);

  *H_out = H;
  *w_out = w;
  *minus_H_out = minus_H;
  *minus_Ht_out = minus_Ht;
  *Ht_out = Ht;
  *minus_M_out = minus_M;
}

/* Initialize the IPM iterate (reaction, velocity, globalVelocity) with a default interior
 * point. */
static void gfc3d_ipm_compute_starting_point(int m, int nd, int d, NumericsMatrix* M,
                                             NumericsMatrix* H, const double* f,
                                             double* reaction, double* velocity,
                                             double* globalVelocity,
                                             Gfc3d_IPM_init_data* data) {
  for (int i = 0; i < nd; i++)
    if (i % d == 0)
      reaction[i] = 0.1;
    else
      reaction[i] = 0.01;

  for (int i = 0; i < m; i++) globalVelocity[i] = f[i];
  NM_tgemv(1.0, H, reaction, 1.0, globalVelocity);
  if (!data->cholesky_failed) {
    int info_cholesky = NM_Cholesky_solve(NM_preserve(M), globalVelocity, 1);
    if (info_cholesky) {
      data->cholesky_failed = 1;
      numerics_printf_verbose(1,
                              "Cholesky failed. We continue as if M is the identity matrix");
    }
  } else {
    numerics_printf_verbose(
        2, "gfc3d_ipm_compute_starting_point: using LU after previous Cholesky failure");
    int info_lu = NM_LU_solve(NM_preserve(M), globalVelocity, 1);
    if (info_lu) {
      numerics_printf_verbose(1, "LU failed. We continue as if M is the identity matrix");
    }
  }

  for (int i = 0; i < nd; i++)
    if (i % d == 0)
      velocity[i] = 0.1;
    else
      velocity[i] = 0.01;
}

/* Single cleanup routine for gfc3d_IPM and gfc3d_IPM_fixed. */
void gfc3d_ipm_fp_cleanup(gfc3d_IPM_cleanup_data* cd, int* info) {
  Gfc3d_IPM_init_data* data = (Gfc3d_IPM_init_data*)cd->options->solverData;

  if (cd->restore_scaling) {
    NM_gemv(1.0, cd->P_mu_inv, cd->velocity, 0.0, data->tmp_point->t_velocity);
    NV_copy(cd->nd, data->tmp_point->t_velocity, cd->velocity);
    NM_gemv(1.0, cd->P_mu, cd->reaction, 0.0, data->tmp_point->t_reaction);
    NV_copy(cd->nd, data->tmp_point->t_reaction, cd->reaction);
  }

  cd->options->dparam[SICONOS_DPARAM_RESIDU] = cd->totalresidual;
  cd->options->iparam[SICONOS_IPARAM_ITER_DONE] = cd->iteration;

  if (cd->globalVelocity) {
    NV_copy(cd->nd, cd->velocity, data->starting_point->velocity);
    NV_copy(cd->nd, cd->reaction, data->starting_point->reaction);
    NV_copy(cd->m, cd->globalVelocity, data->starting_point->globalVelocity);
  }

  /* returned local velocity u = H^T v + b, as the other global solvers (the IPM works with the
     modified velocity u + mu ||u_T|| e_N, kept above for the warm start) */
  if (cd->globalVelocity) {
    NV_copy(cd->nd, cd->problem->b, cd->velocity);
    NM_tgemv(1.0, cd->problem->H, cd->globalVelocity, 1.0, cd->velocity);
  }

  if (cd->s) free(cd->s);
  if (cd->internal_allocation) {
    gfc3d_IPM_free(cd->problem, cd->options);
  }

  cd->options->solverData = (double*)malloc(sizeof(double));

  /* Free any working copy of M that is not the problem's own matrix (e.g. a
   * sparse-storage copy), then restore the original user-provided M if
   * symmetrization replaced it. */
  if (cd->M && cd->M != cd->problem->M) {
    cd->M = NM_free(cd->M);
  }
  if (cd->M_original) {
    cd->problem->M = NM_free(cd->problem->M);
    cd->problem->M = cd->M_original;
  }

  if (cd->H_tilde) cd->H_tilde = NM_free(cd->H_tilde);
  if (cd->minus_H) cd->minus_H = NM_free(cd->minus_H);
  if (cd->H) cd->H = NM_free(cd->H);
  if (cd->Minv) cd->Minv = NM_free(cd->Minv);
  if (cd->minus_M) cd->minus_M = NM_free(cd->minus_M);
  if (cd->minus_Ht) cd->minus_Ht = NM_free(cd->minus_Ht);
  if (cd->eye_nd) cd->eye_nd = NM_free(cd->eye_nd);
  if (cd->Ht) cd->Ht = NM_free(cd->Ht);

  if (cd->options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_ITERATES_MATLAB_FILE]) {
    if (cd->write_matlab_footer) fprintf(cd->iterates, "];\n\n");
    fclose(cd->iterates);
  }

  if (cd->r_rhs) free(cd->r_rhs);
  if (cd->r_rhs_2) free(cd->r_rhs_2);
  if (cd->r_dv) free(cd->r_dv);
  if (cd->r_du) free(cd->r_du);
  if (cd->r_dr) free(cd->r_dr);
  if (cd->r_adu) free(cd->r_adu);
  if (cd->r_adr) free(cd->r_adr);
  if (cd->r_dr_a) free(cd->r_dr_a);
  if (cd->r_du_a) free(cd->r_du_a);
  if (cd->r_dv_a) free(cd->r_dv_a);
  if (cd->Hvw) free(cd->Hvw);
  if (cd->a_velo) free(cd->a_velo);
  if (cd->a_reac) free(cd->a_reac);
  if (cd->rhs_2) free(cd->rhs_2);
  if (cd->sr_rhs) free(cd->sr_rhs);
  if (cd->sr_rhs_2) free(cd->sr_rhs_2);

  if (cd->phiu) free(cd->phiu);

  if (cd->d_globalVelocity) free(cd->d_globalVelocity);
  if (cd->d_velocity) free(cd->d_velocity);
  if (cd->d_reaction) free(cd->d_reaction);
  if (cd->diff_fixp_vec) free(cd->diff_fixp_vec);

  *info = cd->hasNotConverged;
}

/* ---- Schur complement on v of the form LS_2X2_QPH ----
   JR = [-M, B^T; B, I] with B = Qp H (Nesterov-Todd scaling) is symmetric quasi-definite.
   Eliminating the second block row gives K = M + B^T B, symmetric positive definite (M SPD):
     JR [x; y] = [b1; b2]  <=>  K x = B^T b2 - b1,  y = b2 - B x.
   With SICONOS_FRICTION_3D_IPM_IPARAM_NEWTON_FACTORIZATION = SCHUR_CHOLMOD (default when
   CHOLMOD is built), K is factorized by CHOLMOD (simplicial, AMD or METIS ordering) instead of
   the LDL^T of JR: on the 3D LMA block meshes K has the pattern of M and the factorization is
   1.4 to 2 times faster (docs/devel/GLOBAL_FRICTION_CONTACT.md#ipm-linear-systems). On rigid
   bodies M is (block) diagonal and B^T B couples the bodies in contact: nnz(K) is 7 to 20
   times nnz(M) (Capsules, Spheres) and the LDL^T of JR is cheaper. The Schur complement is
   therefore used only when nnz(K) <= GFC3D_IPM_FP_SCHUR_FILL nnz(M), decided at the first
   iteration. When K cannot be factorized (not positive definite in floating point, M not
   NM_SPARSE), the iteration uses the LDL^T of JR. */
#define GFC3D_IPM_FP_SCHUR_FILL 2
static void gfc3d_ipm_fp_schur_release(gfc3d_IPM_workspace* ws) {
  if (ws->schur_B) ws->schur_B = cs_spfree(ws->schur_B);
  if (ws->schur_Bt) ws->schur_Bt = cs_spfree(ws->schur_Bt);
  ws->schur_ok = 0;
}

static void gfc3d_ipm_fp_schur_free(gfc3d_IPM_workspace* ws) {
  gfc3d_ipm_fp_schur_release(ws);
#ifdef SICONOS_HAS_CHOLMOD
  NM_CHOLMOD_free((NM_CHOLMOD_WS*)ws->schur_chol);
#endif
  ws->schur_chol = NULL;
}

/* Choice of the factorization of JR for this iteration (form LS_2X2_QPH), called in the
   predictor after the assembly of JR: with AUTO or MUMPS, MUMPS LDL^T of JR on a mesh-like
   problem when numerics is built with MUMPS (gfc3d_ipm_use_mumps, decided at the first
   iteration); otherwise, with AUTO or SCHUR_CHOLMOD, the Schur complement on v by CHOLMOD
   (when nnz(K) <= GFC3D_IPM_FP_SCHUR_FILL nnz(M)); LDL^T of JR by the default sparse solver
   in the other cases. */
static void gfc3d_ipm_fp_schur_factorize(gfc3d_IPM_workspace* ws, NumericsMatrix* QpH,
                                         NumericsMatrix* JR) {
  gfc3d_ipm_fp_schur_release(ws);
  const int mode = ws->options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_NEWTON_FACTORIZATION];
  if (ws->jr_mumps == 0) ws->jr_mumps = gfc3d_ipm_use_mumps(ws->options, ws->M, QpH) ? 1 : -1;
  if (ws->jr_mumps > 0) {
    NSM_linear_solver_params* p = NSM_linearSolverParams(JR);
    if (p) p->solver = p->LDLT_solver = NSM_MUMPS;
    return;
  }
  if (mode == SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_AUTO) {
    /* not mesh-like: LDL^T of CSparse even when MUMPS is the default sparse solver of the
       build (1.6 times faster on Spheres) */
    NSM_linear_solver_params* p = NSM_linearSolverParams(JR);
    if (p) p->LDLT_solver = NSM_CSPARSE;
  }
#ifdef SICONOS_HAS_CHOLMOD
  if ((mode != SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_SCHUR_CHOLMOD &&
       mode != SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_AUTO &&
       mode != SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_MUMPS) ||
      ws->schur_use < 0 || ws->M->storageType != NM_SPARSE || !QpH ||
      QpH->storageType != NM_SPARSE)
    return;
  CSparseMatrix* Mc = NM_csc(ws->M);
  CSparseMatrix* B = NM_csc(QpH);
  if (!Mc || !B) return;
  ws->schur_Bt = cs_transpose(B, 1);
  ws->schur_B = ws->schur_Bt ? cs_transpose(ws->schur_Bt, 1) : NULL; /* copy, sorted */
  CSparseMatrix* BtB = ws->schur_B ? cs_multiply(ws->schur_Bt, ws->schur_B) : NULL;
  CSparseMatrix* K0 = BtB ? cs_add(Mc, BtB, 1.0, 1.0) : NULL;
  /* sorted columns: the same pattern gives the same arrays (analysis kept) */
  CSparseMatrix* Kt = K0 ? cs_transpose(K0, 1) : NULL;
  CSparseMatrix* K = Kt ? cs_transpose(Kt, 1) : NULL;
  if (BtB) cs_spfree(BtB);
  if (K0) cs_spfree(K0);
  if (Kt) cs_spfree(Kt);
  if (K && ws->schur_use == 0) {
    ws->schur_use = K->p[K->n] <= GFC3D_IPM_FP_SCHUR_FILL * Mc->p[Mc->n] ? 1 : -1;
    numerics_printf_verbose(
        1, "gfc3d_ipm_fp: nnz(K) %ld, nnz(M) %ld: %s", (long)K->p[K->n], (long)Mc->p[Mc->n],
        ws->schur_use > 0 ? "Schur complement on v (CHOLMOD)" : "LDL^T of the 2x2 matrix");
    if (ws->schur_use < 0) {
      cs_spfree(K);
      gfc3d_ipm_fp_schur_release(ws);
      return;
    }
  }
  if (!ws->schur_chol) ws->schur_chol = NM_CHOLMOD_new();
  const int fail = !K || !ws->schur_chol || NM_CHOLMOD_factorize(ws->schur_chol, K);
  if (K) cs_spfree(K);
  if (fail) {
    numerics_printf_verbose(1, "gfc3d_ipm_fp: Cholesky of the Schur complement failed, LDL^T");
    gfc3d_ipm_fp_schur_release(ws);
    return;
  }
  ws->schur_ok = 1;
#else
  (void)QpH;
  (void)mode;
#endif
}

/* b := JR^-1 b with the factors of K (ws->schur_ok) */
static int gfc3d_ipm_fp_schur_solve(gfc3d_IPM_workspace* ws, double* b) {
#ifdef SICONOS_HAS_CHOLMOD
  const int m = ws->m;
  double* b2 = b + m;
  double* x = NV_alloc(m);
  if (!x) return 1;
  for (int i = 0; i < m; i++) x[i] = -b[i];
  CSparseMatrix_aaxpby(1.0, ws->schur_Bt, b2, 1.0, x); /* x = B^T b2 - b1 */
  int info = NM_CHOLMOD_solve((NM_CHOLMOD_WS*)ws->schur_chol, x);
  CSparseMatrix_aaxpby(-1.0, ws->schur_B, x, 1.0, b2); /* y = b2 - B x */
  NV_copy(m, x, b);
  free(x);
  return info;
#else
  (void)ws;
  (void)b;
  return 1;
#endif
}

/* Solve JR x = b of the form LS_2X2_QPH (b overwritten by x): Schur complement when
   ws->schur_ok, LDL^T of JR otherwise; with refine, iterative refinement on JR (relative
   residual tol, at most 10 corrections) */
static void gfc3d_ipm_fp_solve_2x2_qph(gfc3d_IPM_workspace* ws, NumericsMatrix* JR, double* b,
                                       int refine, double tol) {
  const int size = ws->m + ws->nd;
  if (!ws->schur_ok) {
    if (refine) {
      double* rhs_save = NV_calloc(size);
      NV_copy(size, b, rhs_save);
      NM_LDLT_refine(JR, b, rhs_save, 1, tol, 10, 0);
      free(rhs_save);
    } else {
      NM_LDLT_solve(JR, b, 1);
    }
    return;
  }
  if (!refine) {
    gfc3d_ipm_fp_schur_solve(ws, b);
    return;
  }
  double* b0 = NV_alloc(2 * size);
  double* r = b0 + size;
  NV_copy(size, b, b0);
  gfc3d_ipm_fp_schur_solve(ws, b);
  const double nb = NV_nrm2(size, b0);
  for (int k = 0; k < 10; k++) {
    NV_copy(size, b0, r);
    NM_gemv(-1.0, JR, b, 1.0, r);
    if (!(NV_nrm2(size, r) > tol * nb)) break;
    gfc3d_ipm_fp_schur_solve(ws, r);
    NV_axpy(size, 1.0, r, b);
  }
  free(b0);
}

/* ---- per-linear-system-formulation step helpers ---- */
/* Each helper unpacks the whole workspace: -Wunused-variable is ignored up to the end of the
   function, since gcc emits it at the end of the scope (clang at the declaration). */

static void gfc3d_ipm_predictor_3x3_noscal(gfc3d_IPM_workspace* ws) {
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

  switch (0) {
    case 0: {
      // t1 = clock();
      // First linear linear system
      J = NM_create(NM_SPARSE, m + 2 * nd, m + 2 * nd);
      J_nzmax = (long)((size_t)((d * d) * (m / d)) + H_nzmax + (size_t)((3 * d - 2) * n) +
                       (size_t)(3 * d * n) + H_nzmax + (size_t)nd);
      NM_triplet_alloc(J, J_nzmax);
      J->sparse->origin = NSM_TRIPLET;

      NumericsMatrix* arrow_r = Arrow_repr(reaction, nd, n);
      NumericsMatrix* arrow_u = Arrow_repr(velocity, nd, n);

      NM_insert(J, M, 0, 0);
      NM_insert(J, minus_H, m + nd, 0);
      NM_insert(J, arrow_r, m, m);
      NM_insert(J, eye_nd, m + nd, m);
      NM_insert(J, minus_Ht, 0, m + nd);
      NM_insert(J, arrow_u, m, m + nd);

      /* regularization */
      // NM_insert(J, NM_scalar(nd, -fmin(1e-7,barr_param)), m + nd, m + nd);

      NM_free(arrow_r);
      NM_free(arrow_u);

      NV_copy(m + 2 * nd, rhs, rhs_2);
      if (options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT] ==
          SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT_YES) {
        double* rhs_save = NV_calloc(m + 2 * nd);
        NV_copy(m + 2 * nd, rhs, rhs_save);
        // NM_LU_refine(J, rhs, rhs_save, 1, tol, 10, 0);
        double residu;
        NM_LU_refine(J, rhs, 1e-14, 10, &residu);
        free(rhs_save);
      } else
        NM_LU_solve(J, rhs, 1);

      jacobian_is_nan = NM_isnan(J);
      if (jacobian_is_nan) {
        numerics_printf_verbose(1, "The Jacobian matrix J contains NaN");
        break;
      }

      JA_prod(velocity, reaction, nd, n, complemConstraint);

      NV_copy(m, dualConstraint, rhs);
      NV_copy(nd, complemConstraint, rhs + m);
      NV_copy(nd, primalConstraint, rhs + m + nd);

      NV_scal(m + nd + nd, -1.0, rhs);

      NV_copy(m + 2 * nd, rhs, rhs_2);

      NM_LU_solve(J, rhs, 1);

      NV_copy(m, rhs, d_globalVelocity);
      NV_copy(nd, rhs + m, d_velocity);
      NV_copy(nd, rhs + m + nd, d_reaction);

      // t2 = clock();
      // total_time += (double)(t2 - t1) / (double)clk_tck;
      break;
    }
  }

  /* ---- copy back modified state ---- */
  ws->jacobian_is_nan = jacobian_is_nan;
  ws->hasNotConverged = hasNotConverged;
  ws->J = J;
  ws->JR = JR;
  ws->Qp2 = Qp2;
  ws->J_nzmax = J_nzmax;
  ws->JR_nzmax = JR_nzmax;
  ws->pinfeas = pinfeas;
  ws->dinfeas = dinfeas;
  ws->complem = complem;
  ws->udotr = udotr;
  ws->dualgap = dualgap;
  ws->projerr = projerr;
  ws->totalresidual = totalresidual;
  ws->totalresidual_Jor = totalresidual_Jor;
  ws->totalresidual_mu = totalresidual_mu;
  ws->diff_fixp = diff_fixp;
  ws->barr_param = barr_param;
  ws->barr_param_a = barr_param_a;
  ws->sigma = sigma;
  ws->e = e;
  ws->alpha_primal = alpha_primal;
  ws->alpha_dual = alpha_dual;
  ws->alpha_tmp = alpha_tmp;
  ws->gmm = gmm;
  ws->LS_norm_p = LS_norm_p;
  ws->LS_norm_d = LS_norm_d;
  ws->LS_norm_c = LS_norm_c;
  ws->nB = nB;
  ws->nN = nN;
  ws->nR = nR;
  ws->nT = nT;
  ws->nub = nub;
  ws->unitur = unitur;
}
#pragma GCC diagnostic pop

static void gfc3d_ipm_predictor_3x3_qp2(gfc3d_IPM_workspace* ws) {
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

  switch (0) {
    case 0: {
      // First linear linear system
      J = NM_create(NM_SPARSE, m + 2 * nd, m + 2 * nd);
      J_nzmax = (long)((size_t)((d * d) * (m / d)) + H_nzmax + (size_t)(2 * (d * 3 - 2) * n) +
                       H_nzmax + (size_t)nd);
      NM_triplet_alloc(J, J_nzmax);
      J->sparse->origin = NSM_TRIPLET;

      Nesterov_Todd_vector(2, velocity, reaction, nd, n, p2);
      Qp2 = QRmat(p2, nd, n);

      NM_insert(J, M, 0, 0);
      NM_insert(J, minus_H, m + nd, 0);
      NM_insert(J, Qp2, m, m);
      NM_insert(J, eye_nd, m + nd, m);
      NM_insert(J, minus_Ht, 0, m + nd);
      NM_insert(J, eye_nd, m, m + nd);

      if (Qp2) Qp2 = NM_free(Qp2);

      jacobian_is_nan = NM_isnan(J);
      if (jacobian_is_nan) {
        numerics_printf_verbose(1, "The Jacobian matrix J contains NaN");
        break;
      }

      NV_copy(m, dualConstraint, rhs);
      NV_copy(nd, reaction, rhs + m);
      NV_copy(nd, primalConstraint, rhs + m + nd);

      NV_scal(m + nd + nd, -1.0, rhs);

      NV_copy(m + 2 * nd, rhs, rhs_2);

      NM_LDLT_solve(J, rhs, 1);

      NV_copy(m, rhs, d_globalVelocity);
      NV_copy(nd, rhs + m, d_velocity);
      NV_copy(nd, rhs + m + nd, d_reaction);

      break;
    }
  }

  /* ---- copy back modified state ---- */
  ws->jacobian_is_nan = jacobian_is_nan;
  ws->hasNotConverged = hasNotConverged;
  ws->J = J;
  ws->JR = JR;
  ws->Qp2 = Qp2;
  ws->J_nzmax = J_nzmax;
  ws->JR_nzmax = JR_nzmax;
  ws->pinfeas = pinfeas;
  ws->dinfeas = dinfeas;
  ws->complem = complem;
  ws->udotr = udotr;
  ws->dualgap = dualgap;
  ws->projerr = projerr;
  ws->totalresidual = totalresidual;
  ws->totalresidual_Jor = totalresidual_Jor;
  ws->totalresidual_mu = totalresidual_mu;
  ws->diff_fixp = diff_fixp;
  ws->barr_param = barr_param;
  ws->barr_param_a = barr_param_a;
  ws->sigma = sigma;
  ws->e = e;
  ws->alpha_primal = alpha_primal;
  ws->alpha_dual = alpha_dual;
  ws->alpha_tmp = alpha_tmp;
  ws->gmm = gmm;
  ws->LS_norm_p = LS_norm_p;
  ws->LS_norm_d = LS_norm_d;
  ws->LS_norm_c = LS_norm_c;
  ws->nB = nB;
  ws->nN = nN;
  ws->nR = nR;
  ws->nT = nT;
  ws->nub = nub;
  ws->unitur = unitur;
}
#pragma GCC diagnostic pop

static void gfc3d_ipm_predictor_3x3_qph(gfc3d_IPM_workspace* ws) {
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

  switch (0) {
    case 0: {
      // First linear linear system
      J = NM_create(NM_SPARSE, m + 2 * nd, m + 2 * nd);
      J_nzmax = (long)((size_t)((d * d) * (m / d)) + H_nzmax + (size_t)(2 * (d * 3 - 2) * n) +
                       H_nzmax + (size_t)nd);
      NM_triplet_alloc(J, J_nzmax);
      J->sparse->origin = NSM_TRIPLET;

      NumericsMatrix* minusQpH = gfc3d_ipm_fp_qnt_ph(velocity, reaction, H, nd, n);
      NM_scal(-1.0, minusQpH);
      NumericsMatrix* minusQpHt = NM_transpose(minusQpH);

      NM_insert(J, M, 0, 0);
      NM_insert(J, minusQpH, m + nd, 0);
      NM_insert(J, eye_nd, m, m);
      NM_insert(J, eye_nd, m + nd, m);
      NM_insert(J, minusQpHt, 0, m + nd);
      NM_insert(J, eye_nd, m, m + nd);

      NM_free(minusQpH);
      NM_free(minusQpHt);

      double* r_check = NV_calloc(nd);
      QNTpinvz(velocity, reaction, reaction, nd, n, r_check);

      double* Qp_primalConstraint = NV_calloc(nd);
      QNTpz(velocity, reaction, primalConstraint, nd, n, Qp_primalConstraint);
      NV_copy(nd, Qp_primalConstraint, primalConstraint);

      NV_copy(m, dualConstraint, rhs);
      NV_copy(nd, r_check, rhs + m);
      NV_copy(nd, primalConstraint, rhs + m + nd);
      NV_scal(m + nd + nd, -1.0, rhs);

      NV_copy(m + 2 * nd, rhs, rhs_2);

      free(r_check);
      free(Qp_primalConstraint);
      jacobian_is_nan = NM_isnan(J);
      if (jacobian_is_nan) {
        numerics_printf_verbose(1, "The Jacobian matrix J contains NaN");
        break;
      }

      if (options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT] ==
          SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT_YES) {
        double* rhs_save = NV_calloc(m + 2 * nd);
        NV_copy(m + 2 * nd, rhs, rhs_save);
        NM_LDLT_refine(J, rhs, rhs_save, 1, 1e-14, 10, 0);
        free(rhs_save);
      } else {
        NM_LDLT_solve(J, rhs, 1);
      }

      NV_copy(m, rhs, d_globalVelocity);
      QNTpinvz(velocity, reaction, rhs + m, nd, n, d_velocity);
      QNTpz(velocity, reaction, rhs + m + nd, nd, n, d_reaction);

      break;
    }
  }

  /* ---- copy back modified state ---- */
  ws->jacobian_is_nan = jacobian_is_nan;
  ws->hasNotConverged = hasNotConverged;
  ws->J = J;
  ws->JR = JR;
  ws->Qp2 = Qp2;
  ws->J_nzmax = J_nzmax;
  ws->JR_nzmax = JR_nzmax;
  ws->pinfeas = pinfeas;
  ws->dinfeas = dinfeas;
  ws->complem = complem;
  ws->udotr = udotr;
  ws->dualgap = dualgap;
  ws->projerr = projerr;
  ws->totalresidual = totalresidual;
  ws->totalresidual_Jor = totalresidual_Jor;
  ws->totalresidual_mu = totalresidual_mu;
  ws->diff_fixp = diff_fixp;
  ws->barr_param = barr_param;
  ws->barr_param_a = barr_param_a;
  ws->sigma = sigma;
  ws->e = e;
  ws->alpha_primal = alpha_primal;
  ws->alpha_dual = alpha_dual;
  ws->alpha_tmp = alpha_tmp;
  ws->gmm = gmm;
  ws->LS_norm_p = LS_norm_p;
  ws->LS_norm_d = LS_norm_d;
  ws->LS_norm_c = LS_norm_c;
  ws->nB = nB;
  ws->nN = nN;
  ws->nR = nR;
  ws->nT = nT;
  ws->nub = nub;
  ws->unitur = unitur;
}
#pragma GCC diagnostic pop

static void gfc3d_ipm_predictor_2x2_qp2(gfc3d_IPM_workspace* ws) {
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

  switch (0) {
    case 0: {
      // First linear linear system
      JR = NM_create(NM_SPARSE, m + nd, m + nd);
      JR_nzmax = (long)((size_t)((d * d) * (m / d)) + H_nzmax + H_nzmax + (size_t)nd);
      NM_triplet_alloc(JR, JR_nzmax);
      JR->sparse->origin = NSM_TRIPLET;

      Nesterov_Todd_vector(3, velocity, reaction, nd, n, p2);
      Qp2 = QRmat(p2, nd, n);

      NM_insert(JR, minus_M, 0, 0);
      NM_insert(JR, Ht, 0, m);
      NM_insert(JR, H, m, 0);
      NM_insert(JR, Qp2, m, m);

      if (Qp2) Qp2 = NM_free(Qp2);

      jacobian_is_nan = NM_isnan(JR);
      if (jacobian_is_nan) {
        numerics_printf_verbose(1, "The Jacobian matrix J contains NaN");
        break;
      }

      NV_insert(r_rhs, m + nd, dualConstraint, m, 0);
      NM_gemv(1.0, H, globalVelocity, 0.0, Hvw);  // Hvw <- H*v
      NV_axpy(nd, 1.0, w,
              Hvw);  // Hvw <- H*v + w. Hvw will be used for the computation of r_du
      NV_insert(r_rhs, m + nd, Hvw, nd, m);
      NV_scal(nd, -1.0, r_rhs + m);

      NV_copy(m + nd, r_rhs, r_rhs_2);

      NSM_linearSolverParams(JR)->solver = NSM_HSL;
      NM_LDLT_solve(JR, r_rhs, 1);

      NV_copy(m, r_rhs, d_globalVelocity);
      NV_copy(nd, r_rhs + m, d_reaction);
      NM_gemv(1.0, H, d_globalVelocity, 0.0, d_velocity);  // d_velocity <- H*dv
      NV_axpy(nd, 1.0, Hvw, d_velocity);                   // d_velocity <- H*v + w + H*dv
      NV_axpy(nd, -1.0, velocity, d_velocity);             // d_velocity <- H*(v + dv) + w  - u

      break;
    }
  }

  /* ---- copy back modified state ---- */
  ws->jacobian_is_nan = jacobian_is_nan;
  ws->hasNotConverged = hasNotConverged;
  ws->J = J;
  ws->JR = JR;
  ws->Qp2 = Qp2;
  ws->J_nzmax = J_nzmax;
  ws->JR_nzmax = JR_nzmax;
  ws->pinfeas = pinfeas;
  ws->dinfeas = dinfeas;
  ws->complem = complem;
  ws->udotr = udotr;
  ws->dualgap = dualgap;
  ws->projerr = projerr;
  ws->totalresidual = totalresidual;
  ws->totalresidual_Jor = totalresidual_Jor;
  ws->totalresidual_mu = totalresidual_mu;
  ws->diff_fixp = diff_fixp;
  ws->barr_param = barr_param;
  ws->barr_param_a = barr_param_a;
  ws->sigma = sigma;
  ws->e = e;
  ws->alpha_primal = alpha_primal;
  ws->alpha_dual = alpha_dual;
  ws->alpha_tmp = alpha_tmp;
  ws->gmm = gmm;
  ws->LS_norm_p = LS_norm_p;
  ws->LS_norm_d = LS_norm_d;
  ws->LS_norm_c = LS_norm_c;
  ws->nB = nB;
  ws->nN = nN;
  ws->nR = nR;
  ws->nT = nT;
  ws->nub = nub;
  ws->unitur = unitur;
}
#pragma GCC diagnostic pop

static void gfc3d_ipm_predictor_2x2_qph(gfc3d_IPM_workspace* ws) {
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

  switch (0) {
    case 0: {
      // t1 = clock();
      // First linear linear system
      /* JR = [-M, QpH^T; QpH, I] has a fixed pattern: it is built once and its values are
         updated in place, with the Nesterov-Todd vector of the iteration computed once
         (gfc3d_ipm_kkt.h). The arrays of JR are those of the matrix assembled before at each
         iteration by NM_insert and cs_compress: same ordering, same factors. */
      if (!ws->nt_p2) ws->nt_p2 = NV_alloc(nd);
      if (!ws->kkt) ws->kkt = gfc3d_ipm_kkt_new(minus_M, H, n);
      if (!ws->kkt || !ws->nt_p2) {
        numerics_printf_verbose(1, "gfc3d_ipm_fp: the Newton matrix cannot be built");
        jacobian_is_nan = 1;
        break;
      }
      Nesterov_Todd_vector(3, velocity, reaction, nd, n, ws->nt_p2);
      gfc3d_ipm_kkt_update(ws->kkt, H, ws->nt_p2);
      JR = gfc3d_ipm_kkt_JR(ws->kkt);

      /* MUMPS, or K = M + QpH^T QpH (CHOLMOD) */
      gfc3d_ipm_fp_schur_factorize(ws, gfc3d_ipm_kkt_QpH(ws->kkt), JR);

      jacobian_is_nan = gfc3d_ipm_kkt_isnan(ws->kkt);
      if (jacobian_is_nan) {
        numerics_printf_verbose(1, "The Jacobian matrix J contains NaN");
        JR = NULL; /* owned by ws->kkt */
        break;
      }
      /* LDL^T of JR when the Schur complement is not used: numeric factorization only after
         the first iteration */
      if (!ws->schur_ok && gfc3d_ipm_kkt_factorize(ws->kkt)) {
        /* zero pivot in the LDL^T of JR: no Newton step (stops as for a NaN Jacobian) */
        numerics_printf_verbose(1, "gfc3d_ipm_fp: the LDL^T factorization of JR failed");
        jacobian_is_nan = 1;
        JR = NULL; /* owned by ws->kkt */
        break;
      }

      NV_insert(r_rhs, m + nd, dualConstraint, m, 0);
      NM_gemv(1.0, H, globalVelocity, 0.0, Hvw);
      NV_axpy(nd, 1.0, w, Hvw);                // Hvw will be used for the computation of r_du
      Qx50y(ws->nt_p2, Hvw, nd, n, r_rhs + m); /* Qp (H v + w) */
      NV_scal(nd, -1.0, r_rhs + m);

      NV_copy(m + nd, r_rhs, r_rhs_2);

      gfc3d_ipm_fp_solve_2x2_qph(ws, JR, r_rhs,
                                 options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT] ==
                                     SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT_YES,
                                 1e-14);

      NV_copy(m, r_rhs, d_globalVelocity);
      Qx50y(ws->nt_p2, r_rhs + m, nd, n, d_reaction);
      NM_gemv(1.0, H, d_globalVelocity, 0.0, d_velocity);  // d_velocity <- H*dv
      NV_axpy(nd, 1.0, Hvw, d_velocity);                   // d_velocity <- H*v + w + H*dv
      NV_axpy(nd, -1.0, velocity, d_velocity);             // d_velocity <- H*(v + dv) + w  - u

      // t2 = clock();
      // total_time += (double)(t2 - t1) / (double)clk_tck;

      break;
    }
  }

  /* ---- copy back modified state ---- */
  ws->jacobian_is_nan = jacobian_is_nan;
  ws->hasNotConverged = hasNotConverged;
  ws->J = J;
  ws->JR = JR;
  ws->Qp2 = Qp2;
  ws->J_nzmax = J_nzmax;
  ws->JR_nzmax = JR_nzmax;
  ws->pinfeas = pinfeas;
  ws->dinfeas = dinfeas;
  ws->complem = complem;
  ws->udotr = udotr;
  ws->dualgap = dualgap;
  ws->projerr = projerr;
  ws->totalresidual = totalresidual;
  ws->totalresidual_Jor = totalresidual_Jor;
  ws->totalresidual_mu = totalresidual_mu;
  ws->diff_fixp = diff_fixp;
  ws->barr_param = barr_param;
  ws->barr_param_a = barr_param_a;
  ws->sigma = sigma;
  ws->e = e;
  ws->alpha_primal = alpha_primal;
  ws->alpha_dual = alpha_dual;
  ws->alpha_tmp = alpha_tmp;
  ws->gmm = gmm;
  ws->LS_norm_p = LS_norm_p;
  ws->LS_norm_d = LS_norm_d;
  ws->LS_norm_c = LS_norm_c;
  ws->nB = nB;
  ws->nN = nN;
  ws->nR = nR;
  ws->nT = nT;
  ws->nub = nub;
  ws->unitur = unitur;
}
#pragma GCC diagnostic pop

static void gfc3d_ipm_predictor_1x1_qph(gfc3d_IPM_workspace* ws) {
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

  switch (0) {
    case 0: {
      // First linear linear system
      JR = NM_create(NM_SPARSE, nd, nd);
      // JR_nzmax = 2*H_nzmax + nd;
      // NM_triplet_alloc(JR, JR_nzmax);
      // JR->sparse->origin = NSM_TRIPLET;

      NumericsMatrix* JR_a = NULL;
      NumericsMatrix* JR_b = NULL;

      NumericsMatrix* QpH = gfc3d_ipm_fp_qnt_ph(velocity, reaction, H, nd, n);
      NumericsMatrix* QpHt = NM_transpose(QpH);

      JR_a = NM_multiply(Minv, QpHt);
      JR_b = NM_multiply(QpH, JR_a);
      JR = NM_add(1.0, JR_b, 1.0, eye_nd);
      JR_a = NM_free(JR_a);
      JR_b = NM_free(JR_b);

      jacobian_is_nan = NM_isnan(JR);
      if (jacobian_is_nan) {
        numerics_printf_verbose(1, "The Jacobian matrix J contains NaN");
        break;
      }

      //      if (iteration == 0) printf("NNZ1X1_QPH %zu\n",NM_nnz(JR));

      double* fHr = NV_calloc(m);
      double* MfHr = NV_calloc(m);
      double* vdv = NV_calloc(m);
      double* rdr = NV_calloc(nd);
      double* w_h = NV_calloc(nd);

      NV_copy(m, f, fHr);
      NM_gemv(1.0, Ht, reaction, 1.0, fHr);  // fHr <- H'*r + f
      NM_gemv(1.0, Minv, fHr, 0.0, MfHr);    // MfHr <- M^{-1}* (H'*r + f)
      NM_gemv(-1.0, QpH, MfHr, 0.0, sr_rhs);
      QNTpz(velocity, reaction, w, nd, n, w_h);
      NV_axpy(nd, -1.0, w_h, sr_rhs);

      NV_copy(nd, sr_rhs, sr_rhs_2);

      /* NM_Cholesky_solve(JR, sr_rhs, 1); */

      NSM_linearSolverParams(JR)->solver = NSM_HSL;
      NM_LDLT_solve(JR, sr_rhs, 1);

      QNTpz(velocity, reaction, sr_rhs, nd, n, d_reaction);

      NV_add(reaction, d_reaction, nd, rdr);
      NV_copy(m, f, MfHr);
      NM_gemv(1.0, Ht, rdr, 1.0, MfHr);
      NM_gemv(1.0, Minv, MfHr, 0.0, d_globalVelocity);
      NV_axpy(m, -1.0, globalVelocity, d_globalVelocity);

      NV_add(globalVelocity, d_globalVelocity, m, vdv);
      NV_copy(nd, w, d_velocity);
      NM_gemv(1.0, H, vdv, 1.0, d_velocity);
      NV_axpy(nd, -1.0, velocity, d_velocity);

      free(fHr);
      free(MfHr);
      free(vdv);
      free(rdr);
      free(w_h);
      QpH = NM_free(QpH);
      QpHt = NM_free(QpHt);

      break;
    }
  }

  /* ---- copy back modified state ---- */
  ws->jacobian_is_nan = jacobian_is_nan;
  ws->hasNotConverged = hasNotConverged;
  ws->J = J;
  ws->JR = JR;
  ws->Qp2 = Qp2;
  ws->J_nzmax = J_nzmax;
  ws->JR_nzmax = JR_nzmax;
  ws->pinfeas = pinfeas;
  ws->dinfeas = dinfeas;
  ws->complem = complem;
  ws->udotr = udotr;
  ws->dualgap = dualgap;
  ws->projerr = projerr;
  ws->totalresidual = totalresidual;
  ws->totalresidual_Jor = totalresidual_Jor;
  ws->totalresidual_mu = totalresidual_mu;
  ws->diff_fixp = diff_fixp;
  ws->barr_param = barr_param;
  ws->barr_param_a = barr_param_a;
  ws->sigma = sigma;
  ws->e = e;
  ws->alpha_primal = alpha_primal;
  ws->alpha_dual = alpha_dual;
  ws->alpha_tmp = alpha_tmp;
  ws->gmm = gmm;
  ws->LS_norm_p = LS_norm_p;
  ws->LS_norm_d = LS_norm_d;
  ws->LS_norm_c = LS_norm_c;
  ws->nB = nB;
  ws->nN = nN;
  ws->nR = nR;
  ws->nT = nT;
  ws->nub = nub;
  ws->unitur = unitur;
}
#pragma GCC diagnostic pop

static void gfc3d_ipm_corrector_3x3_noscal(gfc3d_IPM_workspace* ws) {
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

  switch (0) {
    case 0: {
      // t1 = clock();

      JA_prod(d_velocity, d_reaction, nd, n, dvdr_jprod);
      NV_axpy(nd, -1.0, dvdr_jprod, rhs_2 + m);
      for (int k = 0; k < nd; rhs_2[m + k] += 2 * sigma * barr_param, k += d);

      double* rhs_tmp = NV_calloc(m + 2 * nd);
      NV_copy(m + 2 * nd, rhs_2, rhs_tmp);

      if (options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT] ==
          SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT_YES) {
        double* rhs_save = NV_calloc(m + 2 * nd);
        NV_copy(m + 2 * nd, rhs_tmp, rhs_save);
        // NM_LU_refine(J, rhs, rhs_save, 1, tol, 10, 0);
        double residu;
        NM_LU_refine(J, rhs_tmp, 1e-14, 10, &residu);
        free(rhs_save);
      } else
        NM_LU_solve(J, rhs_tmp, 1);

      NV_copy(m, rhs_tmp, d_globalVelocity);
      NV_copy(nd, rhs_tmp + m, d_velocity);
      NV_copy(nd, rhs_tmp + m + nd, d_reaction);
      NM_gemv(1.0, J, rhs_tmp, -1.0, rhs_2);

      LS_norm_d = NV_nrm2(m, rhs_2);
      LS_norm_c = NV_nrm2(nd, rhs_2 + m);
      LS_norm_p = NV_nrm2(nd, rhs_2 + m + nd);

      // t2 = clock();
      // total_time += (double)(t2 - t1) / (double)clk_tck;

      free(rhs_tmp);
      // free(sol);

      J = NM_free(J);

      break;
    }
  }

  /* ---- copy back modified state ---- */
  ws->jacobian_is_nan = jacobian_is_nan;
  ws->hasNotConverged = hasNotConverged;
  ws->J = J;
  ws->JR = JR;
  ws->Qp2 = Qp2;
  ws->J_nzmax = J_nzmax;
  ws->JR_nzmax = JR_nzmax;
  ws->pinfeas = pinfeas;
  ws->dinfeas = dinfeas;
  ws->complem = complem;
  ws->udotr = udotr;
  ws->dualgap = dualgap;
  ws->projerr = projerr;
  ws->totalresidual = totalresidual;
  ws->totalresidual_Jor = totalresidual_Jor;
  ws->totalresidual_mu = totalresidual_mu;
  ws->diff_fixp = diff_fixp;
  ws->barr_param = barr_param;
  ws->barr_param_a = barr_param_a;
  ws->sigma = sigma;
  ws->e = e;
  ws->alpha_primal = alpha_primal;
  ws->alpha_dual = alpha_dual;
  ws->alpha_tmp = alpha_tmp;
  ws->gmm = gmm;
  ws->LS_norm_p = LS_norm_p;
  ws->LS_norm_d = LS_norm_d;
  ws->LS_norm_c = LS_norm_c;
  ws->nB = nB;
  ws->nN = nN;
  ws->nR = nR;
  ws->nT = nT;
  ws->nub = nub;
  ws->unitur = unitur;
}
#pragma GCC diagnostic pop

static void gfc3d_ipm_corrector_3x3_qp2(gfc3d_IPM_workspace* ws) {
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

  switch (0) {
    case 0: {
      // Second linear linear system
      QNTpz(velocity, reaction, d_velocity, nd, n, d_velocity_t);
      QNTpinvz(velocity, reaction, d_reaction, nd, n, d_reaction_t);
      JA_prod(d_velocity_t, d_reaction_t, nd, n, dvdr_jprod);
      QNTpz(velocity, reaction, velocity, nd, n, velocity_t);
      JA_inv(velocity_t, nd, n, velocity_t_inv);
      JA_prod(velocity_t_inv, dvdr_jprod, nd, n, d_velocity_t);
      QNTpz(velocity, reaction, d_velocity_t, nd, n, dvdr_jprod);
      NV_axpy(nd, -1.0, dvdr_jprod, rhs_2 + m);

      JA_inv(velocity, nd, n, d_velocity_t);
      for (int k = 0; k < nd; rhs_2[m + k] += 2 * sigma * barr_param * d_velocity_t[k], k++);

      double* rhs_tmp = NV_calloc(m + 2 * nd);
      NV_copy(m + 2 * nd, rhs_2, rhs_tmp);

      if (options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT] ==
          SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT_YES) {
        double* rhs_save = NV_calloc(m + 2 * nd);
        NV_copy(m + 2 * nd, rhs_2, rhs_save);
        NM_LDLT_refine(J, rhs_2, rhs_save, 1, 1e-14, 10, 0);
        free(rhs_save);
      } else {
        NM_LDLT_solve(J, rhs_2, 1);
      }

      NV_copy(m, rhs_2, d_globalVelocity);
      NV_copy(nd, rhs_2 + m, d_velocity);
      NV_copy(nd, rhs_2 + m + nd, d_reaction);

      NM_gemv(1.0, J, rhs_2, -1.0, rhs_tmp);

      LS_norm_d = NV_nrm2(m, rhs_tmp);
      LS_norm_c = NV_nrm2(nd, rhs_tmp + m);
      LS_norm_p = NV_nrm2(nd, rhs_tmp + m + nd);

      free(rhs_tmp);

      J = NM_free(J);

      break;
    }
  }

  /* ---- copy back modified state ---- */
  ws->jacobian_is_nan = jacobian_is_nan;
  ws->hasNotConverged = hasNotConverged;
  ws->J = J;
  ws->JR = JR;
  ws->Qp2 = Qp2;
  ws->J_nzmax = J_nzmax;
  ws->JR_nzmax = JR_nzmax;
  ws->pinfeas = pinfeas;
  ws->dinfeas = dinfeas;
  ws->complem = complem;
  ws->udotr = udotr;
  ws->dualgap = dualgap;
  ws->projerr = projerr;
  ws->totalresidual = totalresidual;
  ws->totalresidual_Jor = totalresidual_Jor;
  ws->totalresidual_mu = totalresidual_mu;
  ws->diff_fixp = diff_fixp;
  ws->barr_param = barr_param;
  ws->barr_param_a = barr_param_a;
  ws->sigma = sigma;
  ws->e = e;
  ws->alpha_primal = alpha_primal;
  ws->alpha_dual = alpha_dual;
  ws->alpha_tmp = alpha_tmp;
  ws->gmm = gmm;
  ws->LS_norm_p = LS_norm_p;
  ws->LS_norm_d = LS_norm_d;
  ws->LS_norm_c = LS_norm_c;
  ws->nB = nB;
  ws->nN = nN;
  ws->nR = nR;
  ws->nT = nT;
  ws->nub = nub;
  ws->unitur = unitur;
}
#pragma GCC diagnostic pop

static void gfc3d_ipm_corrector_3x3_qph(gfc3d_IPM_workspace* ws) {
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

  switch (0) {
    case 0: {
      // Second linear linear system
      JA_prod(rhs + m, rhs + m + nd, nd, n, dvdr_jprod);
      for (int k = 0; k < nd; dvdr_jprod[k] -= 2 * sigma * barr_param, k += d);

      QNTpz(velocity, reaction, velocity, nd, n, velocity_t);
      JA_inv(velocity_t, nd, n, velocity_t_inv);
      JA_prod(velocity_t_inv, dvdr_jprod, nd, n, d_velocity_t);
      NV_axpy(nd, -1.0, d_velocity_t, rhs_2 + m);

      double* rhs_tmp = NV_calloc(m + 2 * nd);
      NV_copy(m + 2 * nd, rhs_2, rhs_tmp);

      if (options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT] ==
          SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT_YES) {
        double* rhs_save = NV_calloc(m + 2 * nd);
        NV_copy(m + 2 * nd, rhs_2, rhs_save);
        NM_LDLT_refine(J, rhs_2, rhs_save, 1, tol, 10, 0);
        free(rhs_save);
      } else {
        NM_LDLT_solve(J, rhs_2, 1);
      }

      NM_gemv(1.0, J, rhs_2, -1.0, rhs_tmp);

      LS_norm_d = NV_nrm2(m, rhs_tmp);
      LS_norm_c = NV_nrm2(nd, rhs_tmp + m);
      LS_norm_p = NV_nrm2(nd, rhs_tmp + m + nd);

      free(rhs_tmp);

      NV_copy(m, rhs_2, d_globalVelocity);
      QNTpinvz(velocity, reaction, rhs_2 + m, nd, n, d_velocity);
      QNTpz(velocity, reaction, rhs_2 + m + nd, nd, n, d_reaction);

      if (J) J = NM_free(J);

      break;
    }
  }

  /* ---- copy back modified state ---- */
  ws->jacobian_is_nan = jacobian_is_nan;
  ws->hasNotConverged = hasNotConverged;
  ws->J = J;
  ws->JR = JR;
  ws->Qp2 = Qp2;
  ws->J_nzmax = J_nzmax;
  ws->JR_nzmax = JR_nzmax;
  ws->pinfeas = pinfeas;
  ws->dinfeas = dinfeas;
  ws->complem = complem;
  ws->udotr = udotr;
  ws->dualgap = dualgap;
  ws->projerr = projerr;
  ws->totalresidual = totalresidual;
  ws->totalresidual_Jor = totalresidual_Jor;
  ws->totalresidual_mu = totalresidual_mu;
  ws->diff_fixp = diff_fixp;
  ws->barr_param = barr_param;
  ws->barr_param_a = barr_param_a;
  ws->sigma = sigma;
  ws->e = e;
  ws->alpha_primal = alpha_primal;
  ws->alpha_dual = alpha_dual;
  ws->alpha_tmp = alpha_tmp;
  ws->gmm = gmm;
  ws->LS_norm_p = LS_norm_p;
  ws->LS_norm_d = LS_norm_d;
  ws->LS_norm_c = LS_norm_c;
  ws->nB = nB;
  ws->nN = nN;
  ws->nR = nR;
  ws->nT = nT;
  ws->nub = nub;
  ws->unitur = unitur;
}
#pragma GCC diagnostic pop

static void gfc3d_ipm_corrector_2x2_qp2(gfc3d_IPM_workspace* ws) {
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

  switch (0) {
    case 0: {
      // Second linear linear system
      double* r_Qp_u = NV_calloc(nd);
      double* r_Qp_du = NV_calloc(nd);
      double* r_dudr = NV_calloc(nd);
      double* r_ududr = NV_calloc(nd);
      double* r_Qpinv_dr = NV_calloc(nd);

      QNTpz(velocity, reaction, d_velocity, nd, n, r_Qp_du);        // du_affine_hat
      QNTpinvz(velocity, reaction, d_reaction, nd, n, r_Qpinv_dr);  // dr_affine_check
      JA_prod(r_Qp_du, r_Qpinv_dr, nd, n,
              r_dudr);  // Jordan product du_affine__hat o dr_affine_check
      for (int k = 0; k < nd; r_dudr[k] -= 2 * sigma * barr_param,
               k += d);  // du_affine_hat o dr_affine_check - 2*sigma*mu*e
      QNTpz(velocity, reaction, velocity, nd, n, r_Qp_u);  // u_hat
      Jxinvprody(r_Qp_u, r_dudr, nd, n,
                 r_ududr);  // Jordan product u_hat_inv o (du_affine__hat o dr_affine_check)
      QNTpinvz(velocity, reaction, r_ududr, nd, n,
               r_ududr);  // Qp_inv * u_hat_inv o du_affine_hat o dr_affine_check -
                          // 2*sigma*mu*u_hatinv)
      NV_axpy(nd, -1.0, r_ududr, r_rhs_2 + m);

      double* rhs_tmp = NV_calloc(m + nd);
      NV_copy(m + nd, r_rhs_2, rhs_tmp);

      NSM_linearSolverParams(JR)->solver = NSM_HSL;
      NM_LDLT_solve(JR, r_rhs_2, 1);

      NV_copy(m, r_rhs_2, d_globalVelocity);
      NV_copy(nd, r_rhs_2 + m, d_reaction);
      NM_gemv(1.0, H, d_globalVelocity, 0.0, d_velocity);
      NV_axpy(nd, 1.0, Hvw, d_velocity);
      NV_axpy(nd, -1.0, velocity, d_velocity);

      NM_gemv(1.0, JR, r_rhs_2, -1.0, rhs_tmp);
      LS_norm_d = NV_nrm2(m, rhs_tmp);
      LS_norm_c = NV_nrm2(nd, rhs_tmp + m);

      free(rhs_tmp);

      if (JR) JR = NM_free(JR);
      free(r_Qp_u);
      free(r_Qp_du);
      free(r_dudr);
      free(r_ududr);
      free(r_Qpinv_dr);

      break;
    }
  }

  /* ---- copy back modified state ---- */
  ws->jacobian_is_nan = jacobian_is_nan;
  ws->hasNotConverged = hasNotConverged;
  ws->J = J;
  ws->JR = JR;
  ws->Qp2 = Qp2;
  ws->J_nzmax = J_nzmax;
  ws->JR_nzmax = JR_nzmax;
  ws->pinfeas = pinfeas;
  ws->dinfeas = dinfeas;
  ws->complem = complem;
  ws->udotr = udotr;
  ws->dualgap = dualgap;
  ws->projerr = projerr;
  ws->totalresidual = totalresidual;
  ws->totalresidual_Jor = totalresidual_Jor;
  ws->totalresidual_mu = totalresidual_mu;
  ws->diff_fixp = diff_fixp;
  ws->barr_param = barr_param;
  ws->barr_param_a = barr_param_a;
  ws->sigma = sigma;
  ws->e = e;
  ws->alpha_primal = alpha_primal;
  ws->alpha_dual = alpha_dual;
  ws->alpha_tmp = alpha_tmp;
  ws->gmm = gmm;
  ws->LS_norm_p = LS_norm_p;
  ws->LS_norm_d = LS_norm_d;
  ws->LS_norm_c = LS_norm_c;
  ws->nB = nB;
  ws->nN = nN;
  ws->nR = nR;
  ws->nT = nT;
  ws->nub = nub;
  ws->unitur = unitur;
}
#pragma GCC diagnostic pop

static void gfc3d_ipm_corrector_2x2_qph(gfc3d_IPM_workspace* ws) {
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

  switch (0) {
    case 0: {
      // t1 = clock();

      // Second linear linear system
      double* r_Qp_u = NV_calloc(nd);
      double* r_Qp_du = NV_calloc(nd);
      double* r_dudr = NV_calloc(nd);
      double* r_ududr = NV_calloc(nd);

      Qx50y(ws->nt_p2, velocity, nd, n, r_Qp_u);  // r_Qp_u <- u_hat  (Qp formula)
      NV_copy(nd, r_Qp_u, r_Qp_du);               // r_Qp_du <- u_hat
      NV_axpy(nd, 1.0, r_rhs + m, r_Qp_du);       // r_Qp_du <- dr_check + u_hat
      NV_scal(nd, -1.0,
              r_Qp_du);  // r_Qp_du <- -(dr_check + u_hat) = du_hat.
                         // Here we use the following formula satisfied by the affine step
                         //    u_hat o dr_check + r_check o du_hat = - u_hat o r_check
                         // Then we use the fact that for the NT scaling we have: u_hat =
                         // r_check. Therefore du_hat = -dr_check - r_check = -dr_check - u_hat

      JA_prod(r_Qp_du, r_rhs + m, nd, n, r_dudr);  // r_dudr <- du_hat o dr_check

      for (int k = 0; k < nd; r_dudr[k] -= 2 * sigma * barr_param,
               k += d);  // r_dudr <- du_hat o dr_check - 2*sigma*mu*e
      Jxinvprody(r_Qp_u, r_dudr, nd, n,
                 r_ududr);  // r_ududr <- u_hat^{-1} o  (du_hat o dr_check - 2*sigma*mu*e)

      NV_axpy(nd, -1.0, r_ududr, r_rhs_2 + m);  // r_rhs_2+m <- -Qp*(Hv+w) - u_hat^{-1} o
                                                // (du_hat o dr_check) + 2*sigma*mu*u_hat^{-1}

      /* right-hand side kept for the residuals of the log */
      double* rhs_tmp = verbose >= 1 ? NV_alloc(m + nd) : NULL;
      if (rhs_tmp) NV_copy(m + nd, r_rhs_2, rhs_tmp);

      gfc3d_ipm_fp_solve_2x2_qph(ws, JR, r_rhs_2,
                                 options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT] ==
                                     SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT_YES,
                                 1e-14);

      NV_copy(m, r_rhs_2, d_globalVelocity);
      Qx50y(ws->nt_p2, r_rhs_2 + m, nd, n, d_reaction);
      NM_gemv(1.0, H, d_globalVelocity, 0.0, d_velocity);
      NV_axpy(nd, 1.0, Hvw, d_velocity);
      NV_axpy(nd, -1.0, velocity, d_velocity);

      /* residuals of the second system, for the log only */
      if (rhs_tmp) {
        NM_gemv(1.0, JR, r_rhs_2, -1.0, rhs_tmp);
        LS_norm_d = NV_nrm2(m, rhs_tmp);
        LS_norm_c = NV_nrm2(nd, rhs_tmp + m);
      }
      free(rhs_tmp);

      // t2 = clock();
      // total_time += (double)(t2 - t1) / (double)clk_tck;

      JR = NULL; /* owned by ws->kkt, kept for the next iteration */
      gfc3d_ipm_fp_schur_release(ws);
      free(r_Qp_u);
      free(r_Qp_du);
      free(r_dudr);
      free(r_ududr);

      break;
    }
  }

  /* ---- copy back modified state ---- */
  ws->jacobian_is_nan = jacobian_is_nan;
  ws->hasNotConverged = hasNotConverged;
  ws->J = J;
  ws->JR = JR;
  ws->Qp2 = Qp2;
  ws->J_nzmax = J_nzmax;
  ws->JR_nzmax = JR_nzmax;
  ws->pinfeas = pinfeas;
  ws->dinfeas = dinfeas;
  ws->complem = complem;
  ws->udotr = udotr;
  ws->dualgap = dualgap;
  ws->projerr = projerr;
  ws->totalresidual = totalresidual;
  ws->totalresidual_Jor = totalresidual_Jor;
  ws->totalresidual_mu = totalresidual_mu;
  ws->diff_fixp = diff_fixp;
  ws->barr_param = barr_param;
  ws->barr_param_a = barr_param_a;
  ws->sigma = sigma;
  ws->e = e;
  ws->alpha_primal = alpha_primal;
  ws->alpha_dual = alpha_dual;
  ws->alpha_tmp = alpha_tmp;
  ws->gmm = gmm;
  ws->LS_norm_p = LS_norm_p;
  ws->LS_norm_d = LS_norm_d;
  ws->LS_norm_c = LS_norm_c;
  ws->nB = nB;
  ws->nN = nN;
  ws->nR = nR;
  ws->nT = nT;
  ws->nub = nub;
  ws->unitur = unitur;
}
#pragma GCC diagnostic pop

static void gfc3d_ipm_corrector_1x1_qph(gfc3d_IPM_workspace* ws) {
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

  switch (0) {
    case 0: {
      // Second linear linear system
      double* vdv = NV_calloc(m);
      double* rdr = NV_calloc(nd);
      double* rhs_cor = NV_calloc(nd);
      double* MfHr = NV_calloc(m);

      QNTpz(velocity, reaction, d_velocity, nd, n, d_velocity_t);
      JA_prod(d_velocity_t, sr_rhs, nd, n, dvdr_jprod);
      for (int k = 0; k < nd; dvdr_jprod[k] -= 2 * sigma * barr_param, k += d);
      QNTpz(velocity, reaction, velocity, nd, n, velocity_t);
      JA_inv(velocity_t, nd, n, velocity_t_inv);
      JA_prod(velocity_t_inv, dvdr_jprod, nd, n, rhs_cor);
      NV_axpy(nd, -1.0, rhs_cor, sr_rhs_2);

      double* rhs_tmp = NV_calloc(nd);
      NV_copy(nd, sr_rhs_2, rhs_tmp);

      /* NM_Cholesky_solve(JR, sr_rhs_2, 1); */

      if (options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT] ==
          SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT_YES) {
        double* rhs_save = NV_calloc(nd);
        NV_copy(nd, sr_rhs_2, rhs_save);
        NM_LDLT_refine(JR, sr_rhs_2, rhs_save, 1, 1e-10, 10, 0);
        free(rhs_save);
      } else {
        NM_LDLT_solve(JR, sr_rhs_2, 1);
      }

      QNTpz(velocity, reaction, sr_rhs_2, nd, n, d_reaction);

      NV_add(reaction, d_reaction, nd, rdr);
      NV_copy(m, f, MfHr);
      NM_gemv(1.0, Ht, rdr, 1.0, MfHr);
      NM_gemv(1.0, Minv, MfHr, 0.0, d_globalVelocity);
      NV_axpy(m, -1.0, globalVelocity, d_globalVelocity);

      NV_add(globalVelocity, d_globalVelocity, m, vdv);
      NV_copy(nd, w, d_velocity);
      NM_gemv(1.0, H, vdv, 1.0, d_velocity);
      NV_axpy(nd, -1.0, velocity, d_velocity);

      NM_gemv(1.0, JR, sr_rhs_2, -1.0, rhs_tmp);
      LS_norm_c = NV_nrm2(nd, rhs_tmp);
      free(rhs_tmp);

      JR = NM_free(JR);
      free(vdv);
      free(rdr);
      free(rhs_cor);
      free(MfHr);

      break;
    }
  }

  /* ---- copy back modified state ---- */
  ws->jacobian_is_nan = jacobian_is_nan;
  ws->hasNotConverged = hasNotConverged;
  ws->J = J;
  ws->JR = JR;
  ws->Qp2 = Qp2;
  ws->J_nzmax = J_nzmax;
  ws->JR_nzmax = JR_nzmax;
  ws->pinfeas = pinfeas;
  ws->dinfeas = dinfeas;
  ws->complem = complem;
  ws->udotr = udotr;
  ws->dualgap = dualgap;
  ws->projerr = projerr;
  ws->totalresidual = totalresidual;
  ws->totalresidual_Jor = totalresidual_Jor;
  ws->totalresidual_mu = totalresidual_mu;
  ws->diff_fixp = diff_fixp;
  ws->barr_param = barr_param;
  ws->barr_param_a = barr_param_a;
  ws->sigma = sigma;
  ws->e = e;
  ws->alpha_primal = alpha_primal;
  ws->alpha_dual = alpha_dual;
  ws->alpha_tmp = alpha_tmp;
  ws->gmm = gmm;
  ws->LS_norm_p = LS_norm_p;
  ws->LS_norm_d = LS_norm_d;
  ws->LS_norm_c = LS_norm_c;
  ws->nB = nB;
  ws->nN = nN;
  ws->nR = nR;
  ws->nT = nT;
  ws->nub = nub;
  ws->unitur = unitur;
}
#pragma GCC diagnostic pop

void gfc3d_IPM_FP(GlobalFrictionContactProblem* restrict problem, double* restrict reaction,
                  double* restrict velocity, double* restrict globalVelocity,
                  int* restrict info, SolverOptions* restrict options) {
  if (gfc3d_ipm_refuse_frictionless(problem->mu, problem->numberOfContacts, "gfc3d_IPM_FP",
                                    info, options))
    return;
  // verbose = 3;

  // int type = NORM_2;
  int type = NORM_INF;

  // the size of the problem detection
  int m = problem->M->size0;
  int nd = problem->H->size1;
  int d = problem->dimension;
  int n = problem->numberOfContacts;

  NumericsMatrix* M = NULL;
  NumericsMatrix* M_original = NULL;
  NumericsMatrix* H_tilde = NULL;

  /* globalFrictionContactProblem_display(problem); */

  NumericsMatrix* Minv = NULL;
  gfc3d_ipm_prepare_problem(problem, options, m, nd, &M, &M_original, &H_tilde, &Minv);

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
  NumericsMatrix* P_mu_inv = data->P_mu->inv_mat;

  double* w_tilde = problem->b;
  double* f = problem->q;

  NumericsMatrix* H = NULL;
  double* w = NULL;
  NumericsMatrix* minus_H = NULL;
  NumericsMatrix* minus_Ht = NULL;
  NumericsMatrix* Ht = NULL;
  NumericsMatrix* minus_M = NULL;
  gfc3d_ipm_scale_problem(M, H_tilde, problem, data, nd, &H, &w, &minus_H, &minus_Ht, &Ht,
                          &minus_M);

  double alpha_primal = data->internal_params->alpha_primal;
  double alpha_dual = data->internal_params->alpha_dual;
  double barr_param = data->internal_params->barr_param;
  double sigma = data->internal_params->sigma;
  double alpha_tmp = 0.0;

  NV_copy(nd, data->starting_point->reaction, reaction);
  NV_copy(nd, data->starting_point->velocity, velocity);
  NV_copy(m, data->starting_point->globalVelocity, globalVelocity);

  /* COMPUTATION OF A NEW STARTING POINT */
  gfc3d_ipm_compute_starting_point(m, nd, d, M, H, f, reaction, velocity, globalVelocity,
                                   data);

  double tol = options->dparam[SICONOS_DPARAM_TOL];
  int max_iter = options->iparam[SICONOS_IPARAM_MAX_ITER];

  double sgmp1 = options->dparam[SICONOS_FRICTION_3D_IPM_SIGMA_PARAMETER_1];
  double sgmp2 = options->dparam[SICONOS_FRICTION_3D_IPM_SIGMA_PARAMETER_2];
  double sgmp3 = options->dparam[SICONOS_FRICTION_3D_IPM_SIGMA_PARAMETER_3];
  double gmmp1 = options->dparam[SICONOS_FRICTION_3D_IPM_GAMMA_PARAMETER_1];
  double gmmp2 = options->dparam[SICONOS_FRICTION_3D_IPM_GAMMA_PARAMETER_2];

  int hasNotConverged = 1;
  int iteration = 0;
  double pinfeas = 1e300;
  //  double pinfeas_new = 1e300;
  double dinfeas = 1e300;
  double complem = 1e300;
  // double complem_p = 1e300;
  double dualgap = 1e300;
  double udotr = 1e300;
  double projerr = 1e300;
  double error[6];
  double totalresidual = 1e300, totalresidual_Jor = 1e300;
  // double diff_fixp = 1e300, nub = 1e300;

  double* primalConstraint = data->tmp_vault_nd[1];
  double* dualConstraint = data->tmp_vault_m[0];
  double* complemConstraint = data->tmp_vault_nd[2];

  double gmm = gmmp1 + gmmp2;
  double barr_param_a = 0.0, e = 0.0;  //, barr_param_fixed;
  double norm_f = NV_nrm2(m, f);
  double norm_w = NV_nrm2(nd, w);

  double* d_globalVelocity = NV_calloc(m);
  double* d_velocity = NV_calloc(nd);
  double* d_reaction = NV_calloc(nd);
  // double* dw = NV_calloc(nd);
  //  double* u_plus_phiu = NV_calloc(nd);
  double* d_s = NV_calloc(n);
  double* s = NV_calloc(n);
  for (int i = 0; i < n; i++) s[i] = NV_nrm2(2, velocity + i * d + 1);

  /* double *tmpsol = NV_calloc(m+2*nd); // temporary solution */

  double* rhs = options->dWork;
  double* rhs_2 = NV_calloc(m + 2 * nd);
  // double* gv_plus_dgv = data->tmp_vault_m[1];
  // double* vr_jprod = data->tmp_vault_nd[3];
  double* v_plus_dv = data->tmp_vault_nd[4];
  double* r_plus_dr = data->tmp_vault_nd[5];
  //  double* vr_prod_sub_iden = data->tmp_vault_nd[6];
  double* dvdr_jprod = data->tmp_vault_nd[7];

  // double * r_p = NV_calloc(nd);                          // scaling
  // vector p
  // NumericsMatrix* r_Qp = NULL;  // matrix Qp
  // NumericsMatrix *QpH = NM_create(H->storageType, H->size0, H->size1);        // store the
  // matrix Qp*H
  double* r_rhs = NV_calloc(m + nd);
  double* r_rhs_2 = NV_calloc(m + nd);
  double* sr_rhs = NV_calloc(nd);
  double* sr_rhs_2 = NV_calloc(nd);
  double* r_dv = NV_calloc(m);
  double* r_dr = NV_calloc(nd);
  double* r_du = NV_calloc(nd);
  double* r_dv_a = NV_calloc(m);
  double* r_dr_a = NV_calloc(nd);
  double* r_du_a = NV_calloc(nd);
  double* r_adu = NV_calloc(nd);
  double* r_adr = NV_calloc(nd);
  // double r_alpha_p, r_alpha_d; /* primal and dual steplengths */
  // double r_alpha_primal, r_alpha_dual;
  // double r_mu, r_mu_a;    /* duality gap, affine duality gap */
  NumericsMatrix* JR = 0; /* Reduced Jacobian with NT scaling */

  long JR_nzmax = 0;
  double* Hvw = NV_calloc(nd);
  // double err = 1e300;
  char fws = ' '; /* finish without scaling */

  /* list of active constraints : = 0 if x_0 <= epsilon, = 1 if lambda_2 <= epsilon , = 3
   * either */
  short* a_velo = (short*)calloc((size_t)n, sizeof(short));
  short* a_reac = (short*)calloc((size_t)n, sizeof(short));

  /* norm of the residuals of teh second linear system */
  double LS_norm_p = 0;  // primal feasibility
  double LS_norm_d = 0;  // dual feaqsibility
  double LS_norm_c = 0;  // complementarity

  // Timer
  // long clk_tck = CLOCKS_PER_SEC;
  // clock_t t1, t2;
  //  double total_time = 0;  //, max_time = 5.;

  int nB, nN, nR, nT;
  nB = nN = nR = nT = 0;

  NumericsMatrix* J = 0;
  long J_nzmax = 0;

  size_t H_nzmax = NM_nnz(H);

  if (options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_GET_PROBLEM_INFO] ==
      SICONOS_FRICTION_3D_IPM_GET_PROBLEM_INFO_YES) {
    numerics_printf_verbose(1, "---- GFC3D - IPM - Problem information");
    numerics_printf_verbose(1, "---- GFC3D - IPM - 1-norm of M = %g norm of f = %g ",
                            NM_norm_1(M), norm_f);
    numerics_printf_verbose(1, "---- GFC3D - IPM - inf-norm of M = %g ", NM_norm_inf(M));

    numerics_printf_verbose(1, "---- GFC3D - IPM - 1-norm of H = %g norm of w = %g ",
                            NM_norm_1(problem->H), norm_w);
    numerics_printf_verbose(1, "---- GFC3D - IPM - inf-norm of H = %g ",
                            NM_norm_inf(problem->H));
    numerics_printf_verbose(1, "---- GFC3D - IPM - M is symmetric = %i ", NM_is_symmetric(M));

    numerics_printf_verbose(1, "---- GFC3D - IPM - M size = (%i, %i) ", M->size0, M->size1);
    numerics_printf_verbose(1, "---- GFC3D - IPM - H size = (%i, %i) ", problem->H->size0,
                            problem->H->size1);
  }

  /* ---- IPM iterations ---- */
  numerics_printf_verbose(1, "problem dimensions n, nd x m: %1i, %6i x %-6i", n, nd, m);
  switch (options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_LS_FORM]) {
    case SICONOS_FRICTION_3D_IPM_IPARAM_LS_3X3_NOSCAL: {
      numerics_printf_verbose(1, "LS solution: 3x3 no scaling\n");
      break;
    }
    case SICONOS_FRICTION_3D_IPM_IPARAM_LS_3X3_QP2: {
      numerics_printf_verbose(1, "LS solution: 3x3 NT scaling with Qp2\n");
      break;
    }
    case SICONOS_FRICTION_3D_IPM_IPARAM_LS_3X3_QPH: {
      numerics_printf_verbose(1, "LS solution: 3x3 NT scaling with QpH\n");
      break;
    }
    case SICONOS_FRICTION_3D_IPM_IPARAM_LS_2X2_QP2: {
      numerics_printf_verbose(1, "LS solution: 2x2 NT scaling with Qp2\n");
      break;
    }
    case SICONOS_FRICTION_3D_IPM_IPARAM_LS_2X2_QPH: {
      // numerics_printf_verbose(1,"LS solution: 2x2 NT scaling with QpH\n");
      if (type == NORM_2)
        numerics_printf_verbose(
            1, "LS solution: 2x2 NT scaling with QpH,\t stopping test: norm 2\n");
      else if (type == NORM_INF)
        numerics_printf_verbose(
            1, "LS solution: 2x2 NT scaling with QpH,\t stopping test: norm inf\n");
      else
        numerics_printf_verbose(1, "LS solution: 2x2 NT scaling with QpH\n");
      break;
    }
    case SICONOS_FRICTION_3D_IPM_IPARAM_LS_1X1_QPH: {
      numerics_printf_verbose(1, "LS solution: 1x1 NT scaling with QpH\n");
      break;
    }
    default: {
      printf("ERROR\n");
    }
  }

  numerics_printf_verbose(
      1,
      "| it  |  dualgap | pinfeas | dinfeas |  <u, r> | complem | prj err | barpram | alpha_p "
      "| alpha_d |  sigma  |  |dv|   |  |du|   |  |dr|   | ls prim | ls dual | ls comp |");
  numerics_printf_verbose(
      1,
      "---------------------------------------------------------------------------------------"
      "--------------------------------------------------------------------------------");

  // double* p = data->tmp_vault_nd[8];
  double* p2 = data->tmp_vault_nd[9];
  // double* pinv = data->tmp_vault_nd[10];
  NumericsMatrix* Qp = NULL;
  NumericsMatrix* Qpinv = NULL;
  // NumericsMatrix* F = NULL;
  // NumericsMatrix* Finv = NULL;
  // NumericsMatrix* tmpmat = NULL;
  // NumericsMatrix* Qp_F = NULL;
  NumericsMatrix* Qp2 = NULL;
  //  NumericsMatrix* F2 = NULL;
  NumericsMatrix* eye_nd = NM_eye(nd);
  // NumericsMatrix* eye_phiu = NULL;
  double* velocity_t = data->tmp_vault_nd[11];
  double* d_velocity_t = data->tmp_vault_nd[12];
  double* d_reaction_t = data->tmp_vault_nd[13];
  double* velocity_t_inv = data->tmp_vault_nd[14];
  // double* Qp_velocity_t_inv = data->tmp_vault_nd[15];
  //  double * tmp1 = data->tmp_vault_nd[16];
  FILE* iterates = NULL;
  // FILE* matrixH;

  /* strToken points into str: str is freed at the end, after the last use of strToken */
  char* str = strdup(problem->name ? problem->name : "foo_");

  const char* separators = "/";
  char* strToken = strtok(str, separators);
  for (int i = 0; i < 5; i++) {
    if (strToken != NULL) strToken = strtok(NULL, separators);
  }

  strToken = strtok(strToken, ".");
  // for(int i=0; i<strlen(strToken); i++)
  // {
  //   if(strToken[i] == '-') strToken[i] = '_';
  // }

  char matlab_name[100];
  snprintf(matlab_name, sizeof(matlab_name), "iterates.m");
  /* writing data in a Matlab file */
  if (options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_ITERATES_MATLAB_FILE]) {
    iterates = fopen(matlab_name, "w");
    print_data_prob_matlab_file(M, f, H, w, d, n, m, problem->mu, iterates);
  }

  // ComputeErrorGlobalPtr computeError = NULL;
  // computeError = (ComputeErrorGlobalPtr)&gfc3d_compute_error_convex;
  // if(options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_UPDATE_S] == 1)
  // {
  //   computeError = (ComputeErrorGlobalPtr)&gfc3d_compute_error;
  // }
  // else
  // {
  //   computeError = (ComputeErrorGlobalPtr)&gfc3d_compute_error_convex;
  // }
  /* check the full criterion */
  // double norm_q = NV_nrm2(m, problem->q);
  // double norm_b = NV_nrm2(nd, problem->b);

  double* phiu = NV_calloc(n);
  // double phiu_val = 0.0, alpha_diff_phi = 0.0;
  // int load_starting_point = 0, save_sol_point = 0;
  // FILE* sol_file = NULL;
  // barr_param = NV_dot(nd, reaction, velocity) / n ;
  /* ---- Pack all workspace into a single struct for the per-LS-form step functions ---- */
  gfc3d_IPM_workspace ws = {0};
  ws.m = m;
  ws.nd = nd;
  ws.d = d;
  ws.n = n;
  ws.type = type;
  ws.tol = tol;

  /* stopping test on the original problem (gfc3d_ipm_original_error, gfc3d_ipm_tools.h): the
     IPM test (absolute residuals of the scaled problem, <= ipm_tol) is a necessary condition
   */
  SolverOptions* error_options = gfc3d_ipm_error_options_new(options);
  const double norm_q = NV_nrm2(m, problem->q);
  const double norm_b = NV_nrm2(nd, problem->b);
  double* error_r = NV_alloc(2 * nd);
  double* error_u = error_r + nd;
  double original_error = INFINITY;
  double ipm_tol = tol;
  int checking = 0; /* the IPM test was met once but not the error of the original problem */
  double best_error = INFINITY;
  int since_best = 0;
  /* iterate of smallest error (IPM variables), returned if the error is not met */
  double* best_point = NV_alloc(2 * nd + m);
  ws.max_iter = max_iter;
  ws.problem = problem;
  ws.options = options;
  ws.data = data;
  ws.sgmp1 = sgmp1;
  ws.sgmp2 = sgmp2;
  ws.sgmp3 = sgmp3;
  ws.gmmp1 = gmmp1;
  ws.gmmp2 = gmmp2;
  ws.gmm = gmm;
  ws.M = M;
  ws.H_tilde = H_tilde;
  ws.H = H;
  ws.minus_H = minus_H;
  ws.minus_Ht = minus_Ht;
  ws.Ht = Ht;
  ws.minus_M = minus_M;
  ws.Minv = Minv;
  ws.eye_nd = eye_nd;
  ws.J = J;
  ws.JR = JR;
  ws.Qp2 = Qp2;
  ws.w = w;
  ws.w_tilde = w_tilde;
  ws.f = f;
  ws.reaction = reaction;
  ws.velocity = velocity;
  ws.globalVelocity = globalVelocity;
  ws.primalConstraint = primalConstraint;
  ws.dualConstraint = dualConstraint;
  ws.complemConstraint = complemConstraint;
  ws.rhs = rhs;
  ws.rhs_2 = rhs_2;
  ws.v_plus_dv = v_plus_dv;
  ws.r_plus_dr = r_plus_dr;
  ws.dvdr_jprod = dvdr_jprod;
  ws.r_rhs = r_rhs;
  ws.r_rhs_2 = r_rhs_2;
  ws.sr_rhs = sr_rhs;
  ws.sr_rhs_2 = sr_rhs_2;
  ws.d_globalVelocity = d_globalVelocity;
  ws.d_velocity = d_velocity;
  ws.d_reaction = d_reaction;
  ws.Hvw = Hvw;
  ws.p2 = p2;
  ws.velocity_t = velocity_t;
  ws.d_velocity_t = d_velocity_t;
  ws.d_reaction_t = d_reaction_t;
  ws.velocity_t_inv = velocity_t_inv;
  ws.d_s = d_s;
  ws.s = s;
  ws.phiu = phiu;
  ws.r_dv = r_dv;
  ws.r_du = r_du;
  ws.r_dr = r_dr;
  ws.r_dv_a = r_dv_a;
  ws.r_du_a = r_du_a;
  ws.r_dr_a = r_dr_a;
  ws.r_adu = r_adu;
  ws.r_adr = r_adr;
  ws.a_velo = a_velo;
  ws.a_reac = a_reac;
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
  ws.totalresidual_Jor = totalresidual_Jor;
  ws.barr_param = barr_param;
  ws.barr_param_a = barr_param_a;
  ws.sigma = sigma;
  ws.e = e;
  ws.alpha_primal = alpha_primal;
  ws.alpha_dual = alpha_dual;
  ws.alpha_tmp = alpha_tmp;
  ws.LS_norm_p = LS_norm_p;
  ws.LS_norm_d = LS_norm_d;
  ws.LS_norm_c = LS_norm_c;
  ws.norm_f = norm_f;
  ws.norm_w = norm_w;
  ws.J_nzmax = J_nzmax;
  ws.JR_nzmax = JR_nzmax;
  ws.H_nzmax = H_nzmax;
  ws.nB = nB;
  ws.nN = nN;
  ws.nR = nR;
  ws.nT = nT;
  ws.iterates = iterates;
  ws.fws = fws;
  ws.str = str;
  ws.strToken = strToken;

  while (iteration < max_iter) {
    // t1 = clock();
    /** Correction of w to take into account the dependence on the tangential velocity */
    // if (options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_UPDATE_S] == 1)
    if (options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_UPDATE_S] ==
        SICONOS_FRICTION_3D_IPM_IPARAM_UPDATE_S_INTERNAL) {
      for (int i = 0; i < nd; ++i) {
        if (i % d == 0) {
          w[i] = w_tilde[i] + NV_nrm2(2, velocity + i + 1);
        }
      }
    } else if (options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_UPDATE_S] ==
               SICONOS_FRICTION_3D_IPM_IPARAM_UPDATE_S_EXTERNAL) {
      primalResidual_type(velocity, H, globalVelocity, w, primalConstraint, &pinfeas, tol,
                          type);
      dualResidual_type(M, globalVelocity, H, reaction, f, dualConstraint, &dinfeas, tol,
                        type);
      udotr = xdoty_type(n, nd, velocity, reaction, type);
      complem = complemResidualNorm_type(velocity, reaction, nd, n, NORM_2_INF);

      if (fmax(pinfeas, fmax(dinfeas, complem)) < tol) {
        numerics_printf_verbose(
            1, "| %3i%c| %8.1e | %.1e | %.1e | %.1e | %.1e | %.1e | %.1e |", iteration, fws,
            dualgap, pinfeas, dinfeas, udotr, complem, projerr, barr_param);
        iteration++;

        for (int i = 0; i < nd; ++i) {
          if (i % d == 0) {
            w[i] = w_tilde[i] + NV_nrm2(2, velocity + i + 1);
          }
        }
        numerics_printf_verbose(1,
                                "| it  |  dualgap | pinfeas | dinfeas |  <u, r> | complem | "
                                "prj err | barpram | alpha_p | alpha_d |  sigma  |  |dv|   |  "
                                "|du|   |  |dr|   | ls prim | ls dual | ls comp |");
        numerics_printf_verbose(1,
                                "-------------------------------------------------------------"
                                "-------------------------------------------------------------"
                                "---------------------------------------------");
      }
    }

    /* Computation of the values of
     - primal residual: u - H*v - w
     - dual residual: M*v - f - H'*r
     - duality gap: u'*r
     - true duality gap: (value_of_primal - value_of_dual)
     - complementarity: u o r
     - projection error: r - proj(r-u)
    */

    // Stopping test using norm type
    primalResidual_type(velocity, H, globalVelocity, w, primalConstraint, &pinfeas, tol, type);
    dualResidual_type(M, globalVelocity, H, reaction, f, dualConstraint, &dinfeas, tol, type);
    udotr = xdoty_type(n, nd, velocity, reaction, type);
    dualgap = dualGap(M, f, w, globalVelocity, reaction, nd, m);
    // complem = complemResidualNorm(velocity, reaction, nd, n);
    complem = complemResidualNorm_type(velocity, reaction, nd, n, NORM_2_INF);

    // barr_param = NV_dot(nd, reaction, velocity) / n / 3.;
    // barr_param = NV_dot(nd, reaction, velocity) / n;
    if (options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_UPDATE_S] > 0) {
      barr_param = complemResidualNorm(velocity, reaction, nd, n) / n;
      // barr_param = NV_dot(nd, reaction, velocity) / n;
    } else {
      barr_param = NV_dot(nd, reaction, velocity) / n / 3.;
    }

    /* Keep the workspace copy of the barrier parameter in sync; the corrector (and some
     * predictors) read it from the workspace. */
    ws.barr_param = barr_param;

    // t2 = clock();
    //    total_time += (double)(t2 - t1) / (double)clk_tck;

    if (options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_UPDATE_S] > 0) {
      projerr = projectionError_norm_infinity_conic(velocity, reaction, n);
    } else
      projerr = projectionError(velocity, reaction, n, tol);

    setErrorArray(error, pinfeas, dinfeas, udotr, dualgap, complem, projerr);

    // check exit condition
    totalresidual = fmax(fmax(error[0], error[1]), error[2]);
    totalresidual_Jor = fmax(fmax(pinfeas, dinfeas), complem);

    // if (total_time > max_time)
    if (0 == 1) {
      // hasNotConverged = 5;
      // numerics_printf_verbose(1, "| %3i%c| %8.1e | %.1e | %.1e | %.1e | %.1e | %.1e | %.1e
      // |",
      //                         iteration, fws, dualgap, pinfeas, dinfeas, udotr, complem,
      //                         projerr, barr_param);
      // printf("\nREQUEST TIMEOUT\n");
      // double unitur;
      // for (int i = 0; i < n; i++) {
      //   unitur = NV_dot(3, velocity + 3 * i, reaction + 3 * i);
      //   if (unitur < 0) printf("UR NEGATIF %9.2e\n", unitur);
      // }
      // break;
    }

    if (alpha_primal < 1e-10) {
      numerics_printf_verbose(1, "gfc3d_ipm_fp: small step length");
      break;
    }

    // double worktmp[3];
    // if ( totalresidual <= tol )
    {
      /* error of the original problem at each iteration, as GFC3D_IPM_SNM: the solver stops
         as soon as it is <= tol (the IPM residuals of the scaled problem are stricter: waiting
         for them gave errors 10 to 100 times below tol). Unlike GFC3D_IPM_SNM, the stall test
         (GFC3D_IPM_STALL_ITERATIONS) applies only once the IPM test has been met: before, the
         error may stay flat for more than 50 iterations while the IPM still converges (FCLIB
         Spheres-ndof-12000-nc-2152-6278, BoxStacks-ndof-450-nc-644-12) */
      const int ipm_test_met = (totalresidual_Jor <= ipm_tol);
      /* the error only near convergence of the IPM, and every GFC3D_IPM_ERROR_PERIOD
         iterations for the best point (GFC3D_IPM_ERROR_GATE, gfc3d_ipm_tools.h); once the IPM
         test is met (ipm_tol <= tol), at each iteration */
      const int evaluate = ipm_test_met || totalresidual_Jor <= GFC3D_IPM_ERROR_GATE * tol ||
                           iteration % GFC3D_IPM_ERROR_PERIOD == 0;
      if (evaluate)
        original_error =
            gfc3d_ipm_original_error(problem, M_original, P_mu, reaction, globalVelocity, nd,
                                     tol, error_options, norm_q, norm_b, error_r, error_u);
      if (evaluate && original_error > tol) {
        if (ipm_test_met && !checking) {
          checking = 1; /* the IPM test is met for the first time: new stall window */
          since_best = 0;
        }
        if (original_error < GFC3D_IPM_STALL_DECREASE * best_error) {
          best_error = original_error;
          since_best = 0;
          if (best_point) {
            NV_copy(nd, reaction, best_point);
            NV_copy(nd, velocity, best_point + nd);
            NV_copy(m, globalVelocity, best_point + 2 * nd);
          }
        } else {
          since_best++;
        }
        if ((checking && since_best >= GFC3D_IPM_STALL_ITERATIONS) ||
            (ipm_test_met && ipm_tol <= GFC3D_IPM_MIN_INTERNAL_TOL)) {
          numerics_printf_verbose(1, "gfc3d_ipm_fp: error %.2e > tol %.2e, stalled",
                                  original_error, tol);
          hasNotConverged = 1;
          if (Qp) Qp = NM_free(Qp);
          if (Qpinv) Qpinv = NM_free(Qpinv);
          break;
        }
        if (ipm_test_met) {
          ipm_tol = fmax(ipm_tol * 0.1, GFC3D_IPM_MIN_INTERNAL_TOL);
          numerics_printf_verbose(1, "gfc3d_ipm_fp: error %.2e > tol %.2e, IPM tolerance %.1e",
                                  original_error, tol, ipm_tol);
        }
      }
    }

    if (original_error <= tol) {
      numerics_printf_verbose(1, "| %3i%c| %8.1e | %.1e | %.1e | %.1e | %.1e | %.1e | %.1e |",
                              iteration, fws, dualgap, pinfeas, dinfeas, udotr, complem,
                              projerr, barr_param);

      double unitur;
      for (int i = 0; i < n; i++) {
        unitur = NV_dot(3, velocity + 3 * i, reaction + 3 * i);
        // unitur = NV_dot(3, u_plus_phiu+3*i, reaction+3*i);
        if (unitur < 0) numerics_printf_verbose(1, "gfc3d_ipm_fp: u.r < 0: %9.2e", unitur);
      }

      hasNotConverged = 0;
      if (Qp) Qp = NM_free(Qp);
      if (Qpinv) Qpinv = NM_free(Qpinv);
      break;
    }

    /*  Build the Jacobian matrix without reducing the linear system.
     *
     *
     *  In the case where the NT scaling is not used, the matrix to factorize is the following:
     *
     *         m     nd       nd
     *      |  M     0      -H^T  | m
     *      |                     |
     *  J = |  0   Arw(r)  Arw(u) | nd
     *      |                     |
     *      | -H     I        0   | nd
     *
     *
     *  In the case where the NT scaling is used, the matrix to factorize is the following:
     *
     *         m     nd       nd
     *      |  M     0      -H^T  | m
     *      |                     |
     *  J = |  0     Qp2      I   | nd
     *      |                     |
     *      | -H     I        0   | nd
     *
     *  where Qp2 is the square of the quadratic representation of the Nesterov-Todd scaling
     * vector p
     *
     */
    /* Build the Jacobian matrix corresponding to a reduced linear system. The variable du
     (velocity) is eliminated.
     *
     * In this case, NT scaling is always performed, but two posible ways can be done to solve
     the linear system.
     *
     * In a first approach, the reduced matrix is of the following form:
     *
     *         m       nd
     *      |  -M      H^T    | m
     * JR = |                 |
     *      |   H     Qp^{-2} | nd
     *
     * where Qp^2 is the square of the quadratic representation of the vector p.
     *
     * A second possibility, which deals with a better contioned matrix, is to factorize the
     following reduced matrix:
     *
     *         m       nd
     *      |  -M     QpH^T  | m
     * JR = |                |
     *      |  QpH     I     | nd
     *
     *  where QpH = Qp * H.
     *
     *  The matrix QpH is computed by means of the function qnt_ph.
     *
     * Case of a non-reduced system. Building the right-hand side related to the first system

       without NT scaling
       rhs = -
       [ M*v - H'*r - f ]  m         dualConstraint
       [     u o r      ]  nd        complemConstraint
       [  u - H*v - w   ]  nd        primalConstraint

       with NT scaling
       rhs = -
       [ M*v - H'*r - f ]  m         dualConstraint
       [       r        ]  nd        complemConstraint
       [  u - H*v - w   ]  nd        primalConstraint
    */

    /* Building the rhs for the first linear system in case of a reduced linear system  */
    /* In the case where Qp2 is inside the matrix, the rhs is the of the form           */
    /*         [ M*v - f - H'*r                ]  m         dualConstraint              */
    /* r_rhs = [                               ]                                        */
    /*         [ u - H*v - w - Qp_inv*r_check  ]  nd                                    */
    /*                                                                                  */
    /* In the case where QpH is inside the matrix, the rhs is the of the form           */
    /*        [ M*v - f - H'*r ]  m         dualConstraint                             */
    /* r_rhs = [                ]                                                       */
    /*         [ -Qp*(H*v + w)  ]  nd                                                   */

    int jacobian_is_nan = 0;
    ws.jacobian_is_nan = 0;
    switch (options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_LS_FORM]) {
      case SICONOS_FRICTION_3D_IPM_IPARAM_LS_3X3_NOSCAL:
        gfc3d_ipm_predictor_3x3_noscal(&ws);
        break;

      case SICONOS_FRICTION_3D_IPM_IPARAM_LS_3X3_QP2:
        gfc3d_ipm_predictor_3x3_qp2(&ws);
        break;

      case SICONOS_FRICTION_3D_IPM_IPARAM_LS_3X3_QPH:
        gfc3d_ipm_predictor_3x3_qph(&ws);
        break;

      case SICONOS_FRICTION_3D_IPM_IPARAM_LS_2X2_QP2:
        gfc3d_ipm_predictor_2x2_qp2(&ws);
        break;

      case SICONOS_FRICTION_3D_IPM_IPARAM_LS_2X2_QPH:
        gfc3d_ipm_predictor_2x2_qph(&ws);
        break;

      case SICONOS_FRICTION_3D_IPM_IPARAM_LS_1X1_QPH:
        gfc3d_ipm_predictor_1x1_qph(&ws);
        break;

      default: {
        printf("ERROR 1\n");
      }
    }

    /* ---- sync main-loop locals from workspace ---- */
    jacobian_is_nan = ws.jacobian_is_nan;
    J = ws.J;
    JR = ws.JR;
    Qp2 = ws.Qp2;
    J_nzmax = ws.J_nzmax;
    JR_nzmax = ws.JR_nzmax;

    if (jacobian_is_nan) {
      hasNotConverged = 2;
      if (J) J = NM_free(J);
      if (JR) JR = NM_free(JR);
      break;
    }

    /* computing the affine step-length */
    alpha_primal = getStepLength(velocity, d_velocity, nd, n, gmm);
    alpha_dual = getStepLength(reaction, d_reaction, nd, n, gmm);

    if (alpha_primal < alpha_dual)
      alpha_dual = alpha_primal;
    else
      alpha_primal = alpha_dual;

    /* updating the gamma parameter used to compute the step-length */
    gmm = gmmp1 + gmmp2 * fmin(alpha_primal, alpha_dual);

    /* ----- Predictor step of Mehrotra ----- */
    NV_copy(nd, velocity, v_plus_dv);
    NV_copy(nd, reaction, r_plus_dr);
    NV_axpy(nd, alpha_primal, d_velocity, v_plus_dv);
    NV_axpy(nd, alpha_dual, d_reaction, r_plus_dr);

    if (options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_UPDATE_S] > 0) {
      barr_param_a = complemResidualNorm(v_plus_dv, r_plus_dr, nd, n) / n;
      // barr_param_a = NV_dot(nd, v_plus_dv, r_plus_dr) / n;
    } else
      barr_param_a = NV_dot(nd, v_plus_dv, r_plus_dr) / n / 3.;

    /* computing the centralization parameter */
    e = barr_param > sgmp1 ? fmax(1.0, sgmp2 * pow(fmin(alpha_primal, alpha_dual), 2)) : sgmp3;
    sigma = fmin(1.0, pow(barr_param_a / barr_param, e));

    /* Computing the corrector step of Mehrotra algorithm */

    /*      without NT scaling */
    /*      rhs = - */
    /*      [         M*v - H'*r - f             ]  m         dualConstraint */
    /*      [ u o r + da^u o da^r - 2*sigma*mu*e ]  nd        complemConstraint */
    /*      [         u - H*v - w                ]  nd        primalConstraint */

    /*      with NT scaling */
    /*      rhs = - */
    /*      [ M*v - H'*r - f ]  m         dualConstraint */
    /*      [       r        ]  nd        complemConstraint */
    /*      [  u - H*v - w   ]  nd        primalConstraint */

    /* ---- sync intermediate values into workspace before corrector ---- */
    ws.alpha_primal = alpha_primal;
    ws.alpha_dual = alpha_dual;
    ws.gmm = gmm;
    ws.barr_param_a = barr_param_a;
    ws.e = e;
    ws.sigma = sigma;

    switch (options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_LS_FORM]) {
      case SICONOS_FRICTION_3D_IPM_IPARAM_LS_3X3_NOSCAL:
        gfc3d_ipm_corrector_3x3_noscal(&ws);
        break;

      case SICONOS_FRICTION_3D_IPM_IPARAM_LS_3X3_QP2:
        gfc3d_ipm_corrector_3x3_qp2(&ws);
        break;

      case SICONOS_FRICTION_3D_IPM_IPARAM_LS_3X3_QPH:
        gfc3d_ipm_corrector_3x3_qph(&ws);
        break;

      case SICONOS_FRICTION_3D_IPM_IPARAM_LS_2X2_QP2:
        gfc3d_ipm_corrector_2x2_qp2(&ws);
        break;

      case SICONOS_FRICTION_3D_IPM_IPARAM_LS_2X2_QPH:
        gfc3d_ipm_corrector_2x2_qph(&ws);
        break;

      case SICONOS_FRICTION_3D_IPM_IPARAM_LS_1X1_QPH:
        gfc3d_ipm_corrector_1x1_qph(&ws);
        break;

      default: {
        printf("ERROR 2\n");
      }
    }

    /* ---- sync main-loop locals from workspace ---- */
    J = ws.J;
    JR = ws.JR;
    Qp2 = ws.Qp2;
    LS_norm_p = ws.LS_norm_p;
    LS_norm_d = ws.LS_norm_d;
    LS_norm_c = ws.LS_norm_c;

    if (Qp) {
      Qp = NM_free(Qp);
    }
    if (Qpinv) {
      Qpinv = NM_free(Qpinv);
    }

    // t1 = clock();

    alpha_primal = getStepLength(velocity, d_velocity, nd, n, gmm);
    alpha_dual = getStepLength(reaction, d_reaction, nd, n, gmm);
    alpha_tmp = alpha_dual;

    if (alpha_primal < alpha_dual)
      alpha_dual = alpha_primal;
    else
      alpha_primal = alpha_dual;

    /* updating the gamma parameter used to compute the step-length at the next iteration */

    gmm = gmmp1 + gmmp2 * fmin(alpha_primal, alpha_dual);

    // t2 = clock();
    // total_time += (double)(t2 - t1) / (double)clk_tck;

    numerics_printf_verbose(
        1,
        "| %3i%c| %8.1e | %.1e | %.1e | %.1e | %.1e | %.1e | %.1e | %.1e "
        "| %.1e | %.1e | %.1e | %.1e | %.1e | %.1e | %.1e | %.1e |",
        iteration, fws, dualgap, pinfeas, dinfeas, udotr, complem, projerr, barr_param,
        alpha_primal, alpha_tmp, sigma, fabs(d_globalVelocity[NV_iamax(m, d_globalVelocity)]),
        fabs(d_velocity[NV_iamax(nd, d_velocity)]), fabs(d_reaction[NV_iamax(nd, d_reaction)]),
        LS_norm_p, LS_norm_d, LS_norm_c);
    // numerics_printf_verbose(1, "| %3i%c| %8.1e | %.1e | %.1e | %.1e | %.1e | %.1e | %.1e |
    // %.1e | %.1e | %.1e | %.1e | %.1e | %.1e | %.1e | %.1e | %.1e |",
    //                       iteration, fws, dualgap, pinfeas, dinfeas, udotr, complem,
    //                       projerr, barr_param, alpha_primal, alpha_tmp, sigma,
    //                       NV_nrm2(m, d_globalVelocity),
    //                       NV_nrm2(nd, d_velocity),
    //                       NV_nrm2(nd, d_reaction),
    //     LS_norm_p, LS_norm_d, LS_norm_c);

    /* ----- Update variables ----- */
    if (NV_isnan(d_globalVelocity, m) | NV_isnan(d_velocity, nd) | NV_isnan(d_reaction, nd)) {
      hasNotConverged = 2;
      break;
    }

    // if (options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_ITERATES_MATLAB_FILE])
    //   printIteresProbMatlabFile(iteration, globalVelocity, velocity, reaction,
    //   d_globalVelocity, d_velocity, d_reaction, d, n, m, iterates);

    for (int i = 0; i < n; i++) {
      d_s[i] = NV_dot(2, velocity + i * d + 1, d_velocity + i * d + 1) /
                   NV_nrm2(2, velocity + i * d + 1) -
               s[i] + NV_nrm2(2, velocity + i * d + 1);
    }

    NV_axpy(m, alpha_primal, d_globalVelocity, globalVelocity);
    NV_axpy(nd, alpha_primal, d_velocity, velocity);
    NV_axpy(nd, alpha_dual, d_reaction, reaction);

    if (NV_isnan(globalVelocity, m) | NV_isnan(velocity, nd) | NV_isnan(reaction, nd)) {
      hasNotConverged = 2;
      break;
    }

    iteration++;

  }  // while loop
  gfc3d_ipm_fp_schur_free(&ws);        /* CHOLMOD factors (SCHUR_CHOLMOD) */
  ws.kkt = gfc3d_ipm_kkt_free(ws.kkt); /* QpH, JR and its factors (LS_2X2_QPH) */
  free(ws.nt_p2);
  ws.nt_p2 = NULL;
  free(d_s);
  /* Checking strict complementarity */
  double ns = 0.0;
  double norm_sum = 0.0;
  int nsc = FrictionContactProblem_compute_strict_complementarity_3d_bnrt(
      velocity, reaction, (size_t)n, &nB, &nN, &nR, &ns, &norm_sum, 0);
  (void)norm_sum;
  if (nsc < n)
    numerics_printf_verbose(1, "Ratio of Strict complementarity solutions: %4i / %4d = %4.2f",
                            nsc, n, (double)nsc / n);
  else
    numerics_printf_verbose(
        1, "Strict complementarity satisfied: %4i / %4d  %9.2e %9.2e  %4i %4i %4i", nsc, n, ns,
        ns / NV_nrm2(3, s), nB, nN, nR);
  free(s);
  numerics_printf_verbose(1, "test IPM: %s, %.1e  %.1e,     iter=%3d, n=%4d, \t%s",
                          hasNotConverged == 0 ? "success" : "failure", totalresidual, projerr,
                          iteration, n, strToken);
  // classify_BNRT(velocity, reaction, nd, n, &nB, &nN, &nR, &nT);

  if (hasNotConverged != 0 && best_point && isfinite(best_error)) {
    /* not converged: return the iterate of smallest error of the original problem */
    NV_copy(nd, best_point, reaction);
    NV_copy(nd, best_point + nd, velocity);
    NV_copy(m, best_point + 2 * nd, globalVelocity);
    original_error = best_error;
  }
  free(best_point);
  if (hasNotConverged != 0 || !isfinite(original_error))
    original_error =
        gfc3d_ipm_original_error(problem, M_original, P_mu, reaction, globalVelocity, nd, tol,
                                 error_options, norm_q, norm_b, error_r, error_u);
  free(error_r);
  gfc3d_ipm_error_options_free(error_options, options);

  /* ----- cleanup: restore scaling and free memory ------ */
  gfc3d_IPM_cleanup_data cd = {0};
  cd.problem = problem;
  cd.options = options;
  cd.internal_allocation = internal_allocation;
  cd.hasNotConverged = hasNotConverged;
  cd.restore_scaling = 1;
  cd.write_matlab_footer = 0;
  cd.m = m;
  cd.nd = nd;
  cd.iteration = iteration;
  cd.velocity = velocity;
  cd.reaction = reaction;
  cd.totalresidual =
      original_error; /* dparam[SICONOS_DPARAM_RESIDU]: error of the original problem */
  cd.M = M;
  cd.M_original = M_original;
  cd.P_mu = P_mu;
  cd.P_mu_inv = P_mu_inv;
  cd.H_tilde = H_tilde;
  cd.H = H;
  cd.minus_H = minus_H;
  cd.Minv = Minv;
  cd.minus_M = minus_M;
  cd.minus_Ht = minus_Ht;
  cd.eye_nd = eye_nd;
  cd.Ht = Ht;
  cd.iterates = iterates;
  cd.r_rhs = r_rhs;
  cd.r_rhs_2 = r_rhs_2;
  cd.r_dv = r_dv;
  cd.r_du = r_du;
  cd.r_dr = r_dr;
  cd.r_adu = r_adu;
  cd.r_adr = r_adr;
  cd.r_dr_a = r_dr_a;
  cd.r_du_a = r_du_a;
  cd.r_dv_a = r_dv_a;
  cd.Hvw = Hvw;
  cd.a_velo = a_velo;
  cd.a_reac = a_reac;
  cd.rhs_2 = rhs_2;
  cd.sr_rhs = sr_rhs;
  cd.sr_rhs_2 = sr_rhs_2;
  cd.phiu = phiu;
  cd.d_globalVelocity = d_globalVelocity;
  cd.d_velocity = d_velocity;
  cd.d_reaction = d_reaction;

  gfc3d_ipm_fp_cleanup(&cd, info);
  /* NSN polishing when the error is above tol (the problem holds the user's data again) */
  gfc3d_ipm_polish(problem, reaction, velocity, globalVelocity, info, options);
  free(str);
}

/* Solver registration system */
#include "numerics_errors.h"
#include "solver_registry.h"

void gfc3d_ipm_fp_set_default(SolverOptions* options) {
  options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_GET_PROBLEM_INFO] =
      SICONOS_FRICTION_3D_IPM_GET_PROBLEM_INFO_NO;

  // options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_UPDATE_S] = 0;
  // options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_UPDATE_S] =
  // SICONOS_FRICTION_3D_IPM_IPARAM_UPDATE_S_EXTERNAL;
  options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_UPDATE_S] =
      SICONOS_FRICTION_3D_IPM_IPARAM_UPDATE_S_INTERNAL;

  // options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_LS_FORM] =
  // SICONOS_FRICTION_3D_IPM_IPARAM_LS_3X3_NOSCAL;
  // options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_LS_FORM] =
  // SICONOS_FRICTION_3D_IPM_IPARAM_LS_3X3_QP2;
  options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_LS_FORM] =
      SICONOS_FRICTION_3D_IPM_IPARAM_LS_2X2_QPH;

  // options->iparam[SICONOS_FRICTION_3D_IPARAM_RESCALING] =
  // SICONOS_FRICTION_3D_RESCALING_BALANCING_MHHT;
  options->iparam[SICONOS_FRICTION_3D_IPARAM_RESCALING] = SICONOS_FRICTION_3D_RESCALING_NO;

  // options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_NESTEROV_TODD_SCALING_METHOD] =
  // SICONOS_FRICTION_3D_IPM_NESTEROV_TODD_SCALING_WITH_QP;

  options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_ITERATES_MATLAB_FILE] = 0;

  options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT] =
      SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT_NO;
  // options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT] =
  // SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT_YES;
  /* LS_2X2_QPH: MUMPS on mesh-like problems when it is built, else the Cholesky of the Schur
     complement on v by CHOLMOD when it is built and pays, LDL^T of the 2x2 matrix otherwise
     (gfc3d_ipm_fp_schur_factorize) */
  options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_NEWTON_FACTORIZATION] =
      SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_AUTO;

  options->iparam[SICONOS_IPARAM_MAX_ITER] = 1000;
  options->dparam[SICONOS_DPARAM_TOL] = 1e-8;
  options->dparam[SICONOS_FRICTION_3D_IPM_SIGMA_PARAMETER_1] = 1e-10;
  options->dparam[SICONOS_FRICTION_3D_IPM_SIGMA_PARAMETER_2] = 3.;
  options->dparam[SICONOS_FRICTION_3D_IPM_SIGMA_PARAMETER_3] = 1.;
  options->dparam[SICONOS_FRICTION_3D_IPM_GAMMA_PARAMETER_1] = 0.9;
  options->dparam[SICONOS_FRICTION_3D_IPM_GAMMA_PARAMETER_2] = 0.09;  // 0.095
  gfc3d_ipm_polish_set_default(options);
}

/* ===========================================================================
 * Solver Registration
 * ===========================================================================
 * This registers SICONOS_GLOBAL_FRICTION_3D_IPM_FP in the global solver registry, enabling:
 * - Dynamic solver lookup by ID
 * - Runtime solver introspection
 * - Elimination of giant switch statements in drivers
 */

static int gfc3d_ipm_init_wrap(void* problem, SolverOptions* options) {
  /* set_default is now called by the registry before init_wrap */
  (void)problem;
  (void)options;
  return NUMERICS_OK;
}

static int gfc3d_ipm_solve_wrap(void* problem, double* reaction, double* velocity,
                                double* globalVelocity, SolverOptions* options) {
  int info = NUMERICS_OK;
  gfc3d_IPM_FP((GlobalFrictionContactProblem*)problem, reaction, velocity, globalVelocity,
               &info, options);
  return info;
}

static void gfc3d_ipm_free_wrap(void* problem, SolverOptions* options) {
  /* Cleanup if needed */
  (void)problem;
  (void)options;
}

REGISTER_SOLVER_3VAR(SICONOS_GLOBAL_FRICTION_3D_IPM_FP, "GFC3D_IPM_FP",
                     "Interior Point Method for 3D Global Friction Contact, fixed point on s",
                     gfc3d_ipm_init_wrap, gfc3d_ipm_solve_wrap, gfc3d_ipm_free_wrap,
                     NULL,                     /* error function */
                     gfc3d_ipm_fp_set_default, /* set_default */
                     1000,                     /* default_max_iter */
                     1e-8,                     /* default_tol */
                     0 /* is_local_solver */);
