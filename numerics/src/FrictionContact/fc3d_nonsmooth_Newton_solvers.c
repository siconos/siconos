// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/* Factorisation with Newton_methods.c is needed */
#include "fc3d_nonsmooth_Newton_solvers.h"

#include <assert.h>  // for assert
#include <math.h>    // for isnan, isinf, pow

#include "FischerBurmeisterGenerated.h"
#include "NumericsVector.h"                        // for NV_alloc, NV_memcpy...
#include "nonsmooth_newton_levenberg_marquardt.h"  // for nonsmooth_newton_lm_direction
#ifndef __cplusplus
#include <stdbool.h>  // for true
#endif
#include <stdio.h>   // for printf, NULL
#include <stdlib.h>  // for free, calloc, exit

#include "CSparseMatrix.h"           // for CSparseMatrix_z...
#include "FrictionContactProblem.h"  // for FrictionContact...
#include "FrictionContact_options.h"
#include "NumericsMatrix.h"        // for NumericsMatrix
#include "NumericsSparseMatrix.h"  // for NSM_linearSolve...
#include "SolverOptions.h"         // for SolverOptions
#include "SparseBlockMatrix.h"     // for SparseBlockStru...
/* #define DEBUG_MESSAGES */
/* #define DEBUG_STDOUT */
#include "SiconosBlas.h"                              // for cblas_dcopy
#include "fc3d_AlartCurnier_functions.h"              // for compute_rho_spe...
#include "fc3d_compute_error.h"                       // for fc3d_compute_error
#include "fc3d_local_problem_tools.h"                 // for fc3d_local_prob...
#include "fc3d_nonsmooth_Newton_FischerBurmeister.h"  // for fc3d_FischerBur...
#include "float.h"                                    // for DBL_EPSILON
#include "naming_conventions.h"                       // SOLVER_MAX_ITER ...
#include "nsn_formulation/fc3d_nonsmooth_Newton_AlartCurnier.h"
#include "nsn_formulation/fc3d_nonsmooth_Newton_FischerBurmeister.h"
#include "nsn_formulation/fc3d_nonsmooth_Newton_natural_map.h"
#include "numerics_errors.h"
#include "numerics_verbose.h"
#include "op3x3.h"          // for extract3x3, add3x3
#include "sanitizer.h"      // for cblas_dcopy_msan
#include "siconos_debug.h"  // for DEBUG_EXPR_WE
#include "solver_registry.h"

static void nm_dense_to_sparse_diag_t(double* A, NumericsMatrix* B, size_t block_row_size,
                                      size_t block_col_size) {
  /* TODO  CSC, CSR version*/
  assert(A);
  if (!B->sparse->triplet) NM_triplet_alloc(B, (CS_INT)(block_row_size * block_col_size));
  CSparseMatrix* Btriplet = B->sparse->triplet;
  B->sparse->origin = NSM_TRIPLET;
  double* Alocal = A;
  for (size_t i = 0, j = 0; i < (size_t)B->size0; i += block_row_size, j += block_col_size) {
    {
      for (size_t col_indx = j; col_indx < block_col_size + j; ++col_indx) {
        for (size_t row_indx = i; row_indx < block_row_size + i; ++row_indx, ++Alocal) {
          CHECK_RETURN(CSparseMatrix_zentry(Btriplet, (CS_INT)row_indx, (CS_INT)col_indx,
                                            *Alocal, DBL_EPSILON));
        }
        //        Alocal = ;
      }
      //      Alocal = A + block_row_size*block_col_size;
    }
  }
}

static void compute_dense_awpb(double* A, NumericsMatrix* W, double* B, NumericsMatrix* AWpB) {
  unsigned problemSize = (unsigned int)W->size0;

  double* result = AWpB->dense;
  double* Wx = W->dense;
  assert(result);
  assert(Wx);

  assert(problemSize >= 3);

  double Wij[9], Ai[9], Bi[9], tmp[9];

  for (unsigned int ip3 = 0, ip9 = 0; ip3 < problemSize; ip3 += 3, ip9 += 9) {
    assert(ip9 < 3 * problemSize - 8);

    extract3x3(3, (int)ip9, 0, A, Ai);
    extract3x3(3, (int)ip9, 0, B, Bi);

    for (unsigned int jp3 = 0; jp3 < problemSize; jp3 += 3) {
      assert(jp3 < problemSize - 2);
      assert(ip3 < problemSize - 2);

      extract3x3((int)problemSize, (int)ip3, (int)jp3, Wx, Wij);
      mm3x3(Ai, Wij, tmp);
      if (jp3 == ip3) add3x3(Bi, tmp);
      insert3x3((int)problemSize, (int)ip3, (int)jp3, result, tmp);
    }
  }
}

static void compute_sparse_block_awpb(double* A, NumericsMatrix* W, double* B,
                                      NumericsMatrix* AWpB) {
  /* unsigned int problemSize = W->size0; */

  SparseBlockStructuredMatrix* Wb = W->sparse_block;
  SparseBlockStructuredMatrix* result = AWpB->sparse_block;
  assert(Wb);
  assert(result);

  /* Check for not allocated matrix  */
  if (result->nbblocks != Wb->nbblocks) {
    NumericsMatrix* W_copy = NM_copy(W);
    NM_clear(AWpB);
    *AWpB = *W_copy;
    AWpB->destructible = AWpB;
    free(W_copy);
    result = AWpB->sparse_block;
  }

  assert((unsigned)W->size0 >= 3);
  assert((unsigned)W->size0 / 3 >= Wb->filled1 - 1);

  double Ai[9], Bi[9], tmp[9];

  for (unsigned int row = 0, ip9 = 0, i0 = 0; row < Wb->filled1 - 1;
       ++row, ip9 += 9, i0 += 3) {
    assert(ip9 < 3 * (unsigned)W->size0 - 8);

    extract3x3(3, (int)ip9, 0, A, Ai);
    extract3x3(3, (int)ip9, 0, B, Bi);

    for (unsigned int blockn = (unsigned int)Wb->index1_data[row];
         blockn < Wb->index1_data[row + 1]; ++blockn) {
      unsigned int col = (unsigned int)Wb->index2_data[blockn];

      mm3x3(Ai, Wb->block[blockn], tmp);
      if (col == row) add3x3(Bi, tmp);

      cpy3x3(tmp, result->block[blockn]);
    }
  }
  /* Invalidation of sparse storage, if any. */
  NM_clearSparseStorage(AWpB);
}

static void compute_sparse_awpb(double* A, NumericsMatrix* W, double* B,
                                NumericsMatrix* AWpB) {
  unsigned problemSize = (unsigned int)W->size0;
  assert(problemSize >= 3);

  assert(AWpB->sparse);
  assert(W->sparse);

  NM_clearSparseStorage(AWpB);
  NumericsMatrix* Amat = NM_create(NM_SPARSE, (int)problemSize, (int)problemSize);
  NumericsMatrix* Bmat = NM_create(NM_SPARSE, (int)problemSize, (int)problemSize);

  nm_dense_to_sparse_diag_t(A, Amat, 3, 3);
  nm_dense_to_sparse_diag_t(B, Bmat, 3, 3);

  /* AWpB = B */
  NumericsMatrix* Bmat_copy = NM_copy(Bmat);
  NM_clear(AWpB);
  *AWpB = *Bmat_copy;
  AWpB->destructible = AWpB;
  free(Bmat_copy);

  /*  AWpB += AW */
  CHECK_RETURN(NM_gemm(1., Amat, W, 1., AWpB) == NUMERICS_OK);

  NM_clear(Amat);
  NM_clear(Bmat);
  free(Amat);
  free(Bmat);
}

void fc3d_nonsmooth_Newton_computeAWpB(double* A, NumericsMatrix* W, double* B,
                                       NumericsMatrix* AWpB) {
  switch (W->storageType) {
    case NM_DENSE: {
      compute_dense_awpb(A, W, B, AWpB);
      break;
    }
    case NM_SPARSE_BLOCK: {
      compute_sparse_block_awpb(A, W, B, AWpB);
      break;
    }
    case NM_SPARSE: {
      compute_sparse_awpb(A, W, B, AWpB);
      break;
    }
    default: {
      printf("computeAWpB :: Unsupported storage type %d, exiting!\n", W->storageType);
      exit(EXIT_FAILURE);
    }
  }
}

/* Goldstein--Price line search with an upper bound alpha_max_initial of the step: 1 for a
 * Levenberg--Marquardt direction (already damped, it must not be stretched), 1e10 for a Newton
 * direction. */
static int fc3d_nonsmooth_Newton_linesearch_GoldsteinPrice_bounded(
    fc3d_nonsmooth_Newton_solvers* equation, double* reaction, double* velocity, double* mu,
    double* rho, double* F, double* A, double* B, NumericsMatrix* W, double* qfree,
    NumericsMatrix* AWpB, double* direction, double* tmp, double alpha[1],
    unsigned int maxiter_ls, double alpha_max_initial) {
  unsigned problemSize = (unsigned int)W->size0;

  double inf = 1e10;
  double alphamin = 0.0;
  double alphamax = alpha_max_initial;

  double m1 = 0.01, m2 = 0.99;

  // Computation of q(t) and q'(t) for t =0

  double q0 = 0.5 * cblas_ddot((blasint)problemSize, F, 1, F, 1);

  if (isnan(q0) || isinf(q0)) {
    if (verbose > 0) {
      fprintf(stderr, "global line search warning. q0 is not a finite number.\n");
    }
    return -1;
  }

  //  tmp <- AWpB * direction
  NM_gemv(1., AWpB, direction, 0., tmp);

  double dqdt0 = cblas_ddot((blasint)problemSize, F, 1, tmp, 1);

  for (unsigned int iter = 0; iter < maxiter_ls; ++iter) {
    // tmp <- alpha*direction+reaction
    cblas_dcopy((blasint)problemSize, reaction, 1, tmp, 1);
    cblas_daxpy((blasint)problemSize, alpha[0], direction, 1, tmp, 1);

    // velocity <- W*tmp + qfree
    cblas_dcopy((blasint)problemSize, qfree, 1, velocity, 1);
    NM_gemv(1., W, tmp, 1., velocity);

    int info_fun =
        equation->function(equation->data, problemSize, tmp, velocity, mu, rho, F, NULL, NULL);
    if (info_fun) return -2;

    double q = 0.5 * cblas_ddot((blasint)problemSize, F, 1, F, 1);

    if (isnan(q) || isinf(q)) {
      printf("global line search warning. q is not a finite number.\n");
      return -1;
    }

    assert(q >= 0);

    double slope = (q - q0) / alpha[0];

    int C1 = (slope >= m2 * dqdt0);
    int C2 = (slope <= m1 * dqdt0);

    if (C1 && C2) {
      numerics_printf_verbose(2,
                              "fc3d_nonsmooth_Newton_linesearch_GoldsteinPrice. success. "
                              "ls_iter = %i  alpha = %.10e, q = %.10e\n",
                              iter, alpha[0], q);
      return (int)iter;

    } else if (!C1) {
      alphamin = alpha[0];
    } else {
      // not(C2)
      alphamax = alpha[0];
    }

    if (alpha[0] < inf) {
      alpha[0] = 0.5 * (alphamin + alphamax);
    } else {
      alpha[0] = alphamin;
    }
  }
  if (verbose > 0) {
    printf(
        "global line search reached the  max number of iteration  = %i  with alpha = %.10e \n",
        maxiter_ls, alpha[0]);
  }

  numerics_printf_verbose(
      1,
      "global line search reached the  max number of iteration  = %i  with alpha = %.10e \n",
      maxiter_ls, alpha[0]);

  return -1;
}

/* cf Facchinei & Pang, Finite-Dimensional Variational Inequalities
 * and Complementarity Problems, Volume II, p 805. */

int fc3d_nonsmooth_Newton_linesearch_GoldsteinPrice(fc3d_nonsmooth_Newton_solvers* equation,
                                                    double* reaction, double* velocity,
                                                    double* mu, double* rho, double* F,
                                                    double* A, double* B, NumericsMatrix* W,
                                                    double* qfree, NumericsMatrix* AWpB,
                                                    double* direction, double* tmp,
                                                    double alpha[1], unsigned int maxiter_ls) {
  return fc3d_nonsmooth_Newton_linesearch_GoldsteinPrice_bounded(
      equation, reaction, velocity, mu, rho, F, A, B, W, qfree, AWpB, direction, tmp, alpha,
      maxiter_ls, 1e10);
}

int fc3d_nonsmooth_Newton_linesearch_FBLSA(fc3d_nonsmooth_Newton_solvers* equation,
                                           double* reaction, double* velocity, double* mu,
                                           double* rho, double* F, double* A, double* B,
                                           NumericsMatrix* W, double* qfree,
                                           NumericsMatrix* blockAWpB, double* direction,
                                           double* tmp, double alpha[1],
                                           unsigned int maxiter_ls) {
  unsigned problemSize = (unsigned int)W->size0;

  // notes :
  // - F contains FB or grad FB merit
  // - tmp contains direction, scal*direction, reaction+scal*direction

  // cf Newton_methods.c, L59
  double p = 2.1;
  double fblsa_rho = 1e-8;
  double gamma = 1e-4;
  double scal = 1.;

  // F <- compute fb
  int info_fb =
      fc3d_FischerBurmeisterFunction(problemSize, fc3d_FischerBurmeisterFunctionGenerated,
                                     reaction, velocity, mu, rho, F, NULL, NULL);
  if (info_fb) return -2;

  double thetafb0 = 0.5 * cblas_ddot((blasint)problemSize, F, 1, F, 1);

  // F <- compute gradient of fb merit function (ugly)
  info_fb = fc3d_FischerBurmeisterFunction(problemSize,
                                           fc3d_FischerBurmeisterGradMeritFunctionGenerated,
                                           reaction, velocity, mu, rho, F, NULL, NULL);
  if (info_fb) return -2;
  double norm_dir_exp_p = pow(cblas_dnrm2((blasint)problemSize, direction, 1), p);
  double gradmeritfb_dir = cblas_ddot((blasint)problemSize, F, 1, direction, 1);

  if (!isnan(gradmeritfb_dir) && !isinf(gradmeritfb_dir) &&
      gradmeritfb_dir > (-fblsa_rho * norm_dir_exp_p)) {
    if (verbose > 0) {
      printf("fc3d FBLSA: condition 9.1.6 unsatisfied, gradmeritfb_dir=%g, norm_r=%g\n",
             gradmeritfb_dir, norm_dir_exp_p);
    }

    // FIX: failure...
    if (verbose > 0) {
      printf("fc3d FBLSA: set d^k to - grad merit(fb)\n");
    }

    cblas_dcopy((blasint)problemSize, F, 1, direction, 1);
    cblas_dscal((blasint)problemSize, -1, direction, 1);
  }

  for (unsigned int iter = 0; iter < maxiter_ls; ++iter) {
    scal /= 2.;

    // tmp <- 2^(-ik)*direction+reaction
    cblas_dcopy((blasint)problemSize, reaction, 1, tmp, 1);
    cblas_daxpy((blasint)problemSize, scal, direction, 1, tmp, 1);

    // velocity <- W*tmp + qfree
    cblas_dcopy((blasint)problemSize, qfree, 1, velocity, 1);
    NM_gemv(1., W, tmp, 1., velocity);

    // compute fb
    info_fb =
        fc3d_FischerBurmeisterFunction(problemSize, fc3d_FischerBurmeisterFunctionGenerated,
                                       tmp, velocity, mu, rho, F, NULL, NULL);
    if (info_fb) return -2;

    double thetafb = 0.5 * cblas_ddot((blasint)problemSize, F, 1, F, 1);

    // compute grad merit fb (ugly)
    info_fb = fc3d_FischerBurmeisterFunction(problemSize,
                                             fc3d_FischerBurmeisterGradMeritFunctionGenerated,
                                             tmp, velocity, mu, rho, F, NULL, NULL);
    if (info_fb) return -2;

    // tmp <- scal*direction
    cblas_dscal((blasint)problemSize, 0., tmp, 1);
    cblas_daxpy((blasint)problemSize, scal, direction, 1, tmp, 1);
    double grad_meritf_reaction = cblas_ddot((blasint)problemSize, F, 1, tmp, 1);

    if (!isinf(grad_meritf_reaction) && !isnan(grad_meritf_reaction) &&
        thetafb < thetafb0 + gamma * scal * grad_meritf_reaction) {
      numerics_printf_verbose(2,
                              "fc3d FBLSA success. iteration  = %i, thetafb=%g, thetafb0=%g, "
                              "gradmeritf_reaction=%g",
                              iter, thetafb, thetafb0, gamma * scal * grad_meritf_reaction);
      // tmp <- reaction + tmp
      cblas_daxpy((blasint)problemSize, 1, reaction, 1, tmp, 1);
      *alpha = scal;
      return (int)iter;
    }
  }

  numerics_printf_verbose(1, "fc3d FBLSA reached the max number of iteration reached  = %i",
                          maxiter_ls);

  return -1;
}

void fc3d_nonsmooth_Newton_solvers_solve(fc3d_nonsmooth_Newton_solvers* equation,
                                         double* reaction, double* velocity, int* info,
                                         SolverOptions* options) {
  assert(equation);
  /* verbose=1; */
  FrictionContactProblem* problem = equation->problem;

  assert(problem);
  assert(reaction);
  assert(velocity);
  assert(info);
  assert(options);

  assert(problem->dimension == 3);

  assert(options->iparam);
  assert(options->dparam);

  assert(problem->q);
  assert(problem->mu);
  assert(problem->M);

  assert(problem->M->dense || problem->M->sparse_block || problem->M->sparse);

  assert(!options->iparam[4]);  // only host

  unsigned int problemSize = (unsigned int)(3 * problem->numberOfContacts);

  unsigned int iter = 0;
  unsigned int itermax = (unsigned int)SOLVER_MAX_ITER(options);
  // unsigned int erritermax =
  //     options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION_FREQUENCY];

  assert(itermax > 0);

  double tolerance = SOLVER_TOL(options);
  assert(tolerance > 0);

  numerics_printf_verbose(1, "---- FC3D - NSN - start with tolerance = %g", tolerance);

  unsigned int _3problemSize = 3 * problemSize;

  void* buffer;

  if (!options->dWork) {
    buffer = NV_calloc(11 * problemSize);  // F(1),
    // tmp1(1),
    // tmp2(1),
    // tmp3(1),
    // A(3),
    // B(3), rho
  } else {
    buffer = options->dWork;
  }
  double* F = (double*)buffer;
  double* direction = (double*)F + problemSize;
  double* reaction_ls_tmp = (double*)direction + problemSize;
  double* tmp3 = (double*)reaction_ls_tmp + problemSize;

  double* Ax = tmp3 + problemSize;
  double* Bx = Ax + _3problemSize;
  double* rho = Bx + _3problemSize;

  NumericsMatrix* AWpB;
  if (!options->dWork) {
    AWpB = NM_create(problem->M->storageType, problem->M->size0, problem->M->size1);
  } else {
    AWpB = (NumericsMatrix*)(rho + problemSize);
  }

  /* just for allocations, mumps_id and mpi communicator may be passed also */
  NumericsMatrix* M_copy = NM_copy(problem->M);
  if (!options->dWork) {
    NM_free(AWpB);
    AWpB = M_copy;
  } else {
    NM_clear(AWpB);
    *AWpB = *M_copy;
    AWpB->destructible = AWpB;
    free(M_copy);
  }

  if (problem->M->storageType != NM_DENSE) {
    switch (options->iparam[SICONOS_FRICTION_3D_NSN_LINEAR_SOLVER]) {
      case SICONOS_FRICTION_3D_NSN_USE_CSLUSOL: {
        NSM_linearSolverParams(AWpB)->solver = NSM_CSPARSE;
        break;
      }
      case SICONOS_FRICTION_3D_NSN_USE_MUMPS: {
        NSM_linearSolverParams(AWpB)->solver = NSM_MUMPS;
        break;
      }
      default: {
        *info =
            numerics_error("fc3d_nonsmooth_Newton_solvers_solve", "Unknown linear solver.\n");
      }
    }
  }

  // compute rho here
  FrictionContactProblem* localproblem = fc3d_local_problem_allocate(problem->M->storageType);
  assert(options->dparam[SICONOS_FRICTION_3D_NSN_RHO] > 0.0);
  SparseBlockStructuredMatrix* matrix1 = problem->M->sparse_block;
  if (problem->M->storageType == NM_SPARSE) {
    if (problem->M->sparse_block) {
      printf("Warning matrix 1 different from NULL");
    }

    problem->M->sparse_block =
        NM_extract_diagonal_blocks(problem->M, (size_t)problem->dimension);
  }

  for (int contact = 0; contact < problem->numberOfContacts; ++contact) {
    if (options->iparam[SICONOS_FRICTION_3D_NSN_RHO_STRATEGY] ==
        SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_SPLIT_SPECTRAL_NORM_COND) {
      fc3d_local_problem_fill_M(problem, localproblem, contact);
      compute_rho_split_spectral_norm_cond(localproblem, &rho[3 * contact]);
    } else if (options->iparam[SICONOS_FRICTION_3D_NSN_RHO_STRATEGY] ==
               SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_SPLIT_SPECTRAL_NORM) {
      fc3d_local_problem_fill_M(problem, localproblem, contact);
      compute_rho_split_spectral_norm(localproblem, &rho[3 * contact]);
    } else if (options->iparam[SICONOS_FRICTION_3D_NSN_RHO_STRATEGY] ==
               SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_SPECTRAL_NORM) {
      fc3d_local_problem_fill_M(problem, localproblem, contact);
      compute_rho_spectral_norm(localproblem, &rho[3 * contact]);
    } else if (options->iparam[SICONOS_FRICTION_3D_NSN_RHO_STRATEGY] ==
               SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_CONSTANT) {
      rho[3 * contact] = options->dparam[SICONOS_FRICTION_3D_NSN_RHO];
      rho[3 * contact + 1] = options->dparam[SICONOS_FRICTION_3D_NSN_RHO];
      rho[3 * contact + 2] = options->dparam[SICONOS_FRICTION_3D_NSN_RHO];
    } else if (options->iparam[SICONOS_FRICTION_3D_NSN_RHO_STRATEGY] ==
               SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_ADAPTIVE) {
      *info = numerics_error("fc3d_nonsmooth_Newton_solvers_solve",
                             "Adaptive strategy for computing rho not yet implemented");
    } else
      *info = numerics_error("fc3d_nonsmooth_Newton_solvers_solve",
                             "unknown strategy for computing rho");
    numerics_printf_verbose(2,
                            "fc3d_ac_initialize"
                            "contact = %i, rho[0] = %4.2e, rho[1] = %4.2e, rho[2] = %4.2e",
                            contact, rho[3 * contact], rho[3 * contact + 1],
                            rho[3 * contact + 2]);
  }
  if (problem->M->storageType == NM_SPARSE) {
    SBM_free(problem->M->sparse_block, SBM_FREE_ALL);
    problem->M->sparse_block = matrix1;
    localproblem->M->dense = NULL;
  }
  if (problem->M->storageType == NM_SPARSE_BLOCK) {
    /* we release the pointer to avoid deallocation of the diagonal blocks of the original
     * matrix of the problem*/
    localproblem->M->dense = NULL;
  }
  frictionContactProblem_free(localproblem);

  // velocity <- M*reaction + qfree
  cblas_dcopy((blasint)problemSize, problem->q, 1, velocity, 1);
  NM_gemv(1., problem->M, reaction, 1., velocity);

  numerics_printf_verbose(
      1, "---- FC3D - NSN | it  | residual | merit    | ls iter  | ls step  |  Ax=b error |");
  numerics_printf_verbose(
      1, "---- FC3D - NSN |---------------------------------------------------------------|");

  double linear_solver_residual = 0.0;

  /* Levenberg--Marquardt fallback (see nonsmooth_newton_levenberg_marquardt.h). */
  const int lm_fallback = options->iparam[SICONOS_FRICTION_3D_NSN_LM_FALLBACK];
  const double lm_coef = options->dparam[SICONOS_FRICTION_3D_NSN_LM_COEF];
  double previous_residual_norm = INFINITY;
  int lm_stalled_iterations = 0;

  while (iter++ < itermax) {
    int info_fun = equation->function(equation->data, problemSize, reaction, velocity,
                                      equation->problem->mu, rho, F, Ax, Bx);
    if (info_fun) {
      *info = numerics_error("fc3d_nonsmooth_Newton_solvers_solve",
                             "Equation function evaluation failed (non-finite values).\n");
      break;
    }
    // AW + B
    fc3d_nonsmooth_Newton_computeAWpB(Ax, problem->M, Bx, AWpB);

    cblas_dcopy_msan((int)problemSize, F, 1, direction, 1);
    cblas_dscal((blasint)problemSize, -1., direction, 1);

    /* Solve: AWpB X = -F */

    //    NM_copy(AWpB, AWpB_backup);
    // int lsi = NM_gesv(AWpB, direction, true);
    NM_unpreserve(AWpB);
    NM_preserve(AWpB);
    NM_set_LU_factorized(AWpB, false);

    /* Stalled Newton iteration (residual decreased by less than 1% during the last
     * NONSMOOTH_NEWTON_LM_STALL_ITERATIONS iterations): use the
     * Levenberg--Marquardt direction instead of the Newton direction. */
    const double residual_norm = cblas_dnrm2((blasint)problemSize, F, 1);
    const int use_lm = lm_fallback && lm_coef > 0.0 &&
                       nonsmooth_newton_lm_is_stalled(residual_norm, previous_residual_norm,
                                                      &lm_stalled_iterations);
    previous_residual_norm = residual_norm;
    int lsi = 1;
    int lm_ok = 0;
    if (use_lm) {
      lsi = nonsmooth_newton_lm_direction(AWpB, F, lm_coef * residual_norm, direction);
      lm_ok = (lsi == 0);
      numerics_printf_verbose(1,
                              "---- FC3D - NSN iteration %d, Newton stalled (||F|| = %e): "
                              "Levenberg--Marquardt direction, info = %d",
                              iter, residual_norm, lsi);
      if (lsi) {  // fall back to the Newton direction
        cblas_dcopy_msan((int)problemSize, F, 1, direction, 1);
        cblas_dscal((blasint)problemSize, -1., direction, 1);
      }
    }
    if (!use_lm || lsi) lsi = NM_LU_solve(AWpB, direction, 1);

    /* NM_copy needed here */
    //    NM_copy(AWpB_backup, AWpB);

    if (lsi) {
      if (verbose > 0) {
        numerics_warning("fc3d_nonsmooth_Newton_solvers_solve -",
                         "warning! linear solver exit with code = %d\n", lsi);
      }
    }

    // for verbose, we compute the residual of the linear solver
    if (verbose > 0) {
      cblas_dcopy_msan((int)problemSize, F, 1, tmp3, 1);
      NM_gemv(1., AWpB, direction, 1., tmp3);
      linear_solver_residual = cblas_dnrm2((blasint)problemSize, tmp3, 1);
      /* fprintf(stderr, "fc3d esolve: linear equation residual = %g\n", */
      /*         cblas_dnrm2(problemSize, tmp3, 1)); */
      /* for the component wise scaled residual: cf mumps &
       * http://www.netlib.org/lapack/lug/node81.html */
    }
    // line search
    double alpha = 1;
    int info_ls = 0;

    cblas_dcopy_msan((int)problemSize, direction, 1, tmp3, 1);

    switch (options->iparam[SICONOS_FRICTION_3D_NSN_LINESEARCH]) {
      case SICONOS_FRICTION_3D_NSN_LINESEARCH_NO:
        /* without line search */
        info_ls = 1;
        break;
      case SICONOS_FRICTION_3D_NSN_LINESEARCH_GOLDSTEINPRICE:
        /* Goldstein Price */
        info_ls = fc3d_nonsmooth_Newton_linesearch_GoldsteinPrice_bounded(
            equation, reaction, velocity, problem->mu, rho, F, Ax, Bx, problem->M, problem->q,
            AWpB, direction, reaction_ls_tmp, &alpha, (unsigned int)options->iparam[12],
            lm_ok ? 1.0 : 1e10);
        break;
      case SICONOS_FRICTION_3D_NSN_LINESEARCH_ARMIJO:
        /* FBLSA */
        info_ls = fc3d_nonsmooth_Newton_linesearch_FBLSA(
            equation, reaction, velocity, problem->mu, rho, F, Ax, Bx, problem->M, problem->q,
            AWpB, direction, reaction_ls_tmp, &alpha, (unsigned int)options->iparam[12]);
        break;
      default: {
        *info = numerics_error("fc3d_nonsmooth_Newton_solvers_solve",
                               "Unknown line search option.\n");
      }
    }

    if (info_ls == -2) {
      *info = numerics_error("fc3d_nonsmooth_Newton_solvers_solve",
                             "Fischer-Burmeister evaluation failed (non-finite values).\n");
      break;
    }

    if (info_ls >= 0) {
      // line search success
      // reaction_ls_tmp should contains the reaction iterate of the line search
      // for GP this should be the same as
      // cblas_daxpy(problemSize, alpha, direction, 1, reaction, 1);
      cblas_dcopy((blasint)problemSize, reaction_ls_tmp, 1, reaction, 1);
    } else {
      double alpha_ls_fail = 1.;  // 1e-08;
      // line search failed
      cblas_daxpy((blasint)problemSize, alpha_ls_fail, tmp3, 1., reaction,
                  1);  // full Newton step
    }
    // velocity <- M*reaction + qfree
    cblas_dcopy((blasint)problemSize, problem->q, 1, velocity, 1);
    NM_gemv(1., problem->M, reaction, 1., velocity);

    /* SET_SOLVER_RESIDUAL(options, INFINITY); */

    /* if (!(iter % erritermax)) */ {
      fc3d_compute_error(
          problem, reaction, velocity,
          //      fc3d_FischerBurmeister_compute_error(problem, reaction, velocity,
          tolerance, options, &SOLVER_RESIDUAL(options));

      int info_fun_dbg = equation->function(equation->data, problemSize, reaction, velocity,
                                            equation->problem->mu, rho, F, NULL, NULL);
      if (info_fun_dbg) {
        *info = numerics_error("fc3d_nonsmooth_Newton_solvers_solve",
                               "Equation function evaluation failed (non-finite values).\n");
        break;
      }

      DEBUG_EXPR_WE(assert(
          (cblas_dnrm2(problemSize, F, 1) / (1 + cblas_dnrm2(problemSize, problem->q, 1))) <=
          (10 * SOLVER_RESIDUAL(options) + 1e-15)));
    }

    if (verbose > 0) {
      int info_fun_v = equation->function(equation->data, problemSize, reaction, velocity,
                                          equation->problem->mu, rho, F, NULL, NULL);
      if (info_fun_v) {
        *info = numerics_error("fc3d_nonsmooth_Newton_solvers_solve",
                               "Equation function evaluation failed (non-finite values).\n");
        break;
      }
      numerics_printf_verbose(1, "---- FC3D - NSN | %3i | %.1e | %.1e | %8i | %.1e | %.1e |",
                              iter, SOLVER_RESIDUAL(options),
                              cblas_dnrm2((blasint)problemSize, F, 1), info_ls, alpha,
                              linear_solver_residual);
      /* printf("   ---- fc3d_nonsmooth_Newton_solvers_solve: iteration %d : , linear solver
       * residual =%g, residual=%g, ||F||=%g\n", iter, linear_solver_residual,
       * options->dparam[SICONOS_DPARAM_RESIDU],cblas_dnrm2(problemSize, F, 1)); */
    }

    if (options->callback) {
      options->callback->collectStatsIteration(options->callback->env, problemSize, reaction,
                                               velocity, SOLVER_RESIDUAL(options), NULL);
    }

    if (isnan(SOLVER_RESIDUAL(options))) {
      if (verbose > 0) {
        printf(
            "            fc3d_nonsmooth_Newton_solvers_solve: iteration %d : computed "
            "residual is not a number, stop.\n",
            iter);
      }
      info[0] = 2;
      break;
    }

    if (SOLVER_RESIDUAL(options) < tolerance) {
      info[0] = 0;
      break;
    }
  }

  if (verbose > 0) {
    if (!info[0])
      numerics_printf_verbose(
          1, "---- FC3D - NSN - convergence after %d iterations, residual : %g < %g", iter,
          SOLVER_RESIDUAL(options), tolerance);
    else {
      numerics_printf_verbose(
          1, "---- FC3D - NSN - no convergence after %d iterations, residual : %g  < %g ",
          iter, SOLVER_RESIDUAL(options), tolerance);
    }
  }

  SET_SOLVER_ITER_DONE(options, (int)iter);

  if (!options->dWork) {
    assert(buffer);
    free(buffer);
    options->dWork = NULL;
  } else {
    assert(buffer == options->dWork);
  }

  if (!options->dWork) {
    NM_clear(AWpB);

    free(AWpB);
  }
}

/* Wrappers and registration for SICONOS_FRICTION_3D_NSN_AC */
static int fc3d_nsn_ac_init_wrap(void* problem, SolverOptions* options) {
  (void)problem;
  (void)options;
  return NUMERICS_OK;
}

static int fc3d_nsn_ac_solve_wrap(void* problem, double* reaction, double* velocity,
                                  SolverOptions* options) {
  int info = NUMERICS_OK;
  fc3d_nonsmooth_Newton_AlartCurnier((FrictionContactProblem*)problem, reaction, velocity,
                                     &info, options);
  return info;
}

REGISTER_SOLVER(SICONOS_FRICTION_3D_NSN_AC, "FC3D_NSN_AC",
                "Nonsmooth Newton method based on Alart-Curnier formulation",
                fc3d_nsn_ac_init_wrap, fc3d_nsn_ac_solve_wrap, NULL, NULL,
                fc3d_nonsmooth_newton_alart_curnier_set_default, /* set_default */
                200, 1e-6, 0);

/* Wrappers and registration for SICONOS_FRICTION_3D_NSN_FB */
static int fc3d_nsn_fb_init_wrap(void* problem, SolverOptions* options) {
  (void)problem;
  (void)options;
  return NUMERICS_OK;
}

static int fc3d_nsn_fb_solve_wrap(void* problem, double* reaction, double* velocity,
                                  SolverOptions* options) {
  int info = NUMERICS_OK;
  fc3d_nonsmooth_Newton_FischerBurmeister((FrictionContactProblem*)problem, reaction, velocity,
                                          &info, options);
  return info;
}

REGISTER_SOLVER(SICONOS_FRICTION_3D_NSN_FB, "FC3D_NSN_FB",
                "Nonsmooth Newton method based on Fischer-Burmeister formulation",
                fc3d_nsn_fb_init_wrap, fc3d_nsn_fb_solve_wrap, NULL, NULL,
                fc3d_nonsmooth_newton_fischer_burmeister_set_default, /* set_default */
                200, 1e-6, 0);

/* Wrappers and registration for SICONOS_FRICTION_3D_NSN_NM */
static int fc3d_nsn_nm_init_wrap(void* problem, SolverOptions* options) {
  (void)problem;
  (void)options;
  return NUMERICS_OK;
}

static int fc3d_nsn_nm_solve_wrap(void* problem, double* reaction, double* velocity,
                                  SolverOptions* options) {
  int info = NUMERICS_OK;
  fc3d_nonsmooth_Newton_NaturalMap((FrictionContactProblem*)problem, reaction, velocity, &info,
                                   options);
  return info;
}

REGISTER_SOLVER(SICONOS_FRICTION_3D_NSN_NM, "FC3D_NSN_NM",
                "Nonsmooth Newton method based on Natural Map formulation",
                fc3d_nsn_nm_init_wrap, fc3d_nsn_nm_solve_wrap, NULL, NULL,
                fc3d_nonsmooth_newton_jean_moreau_set_default, /* set_default */
                200, 1e-6, 0);
