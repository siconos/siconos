// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "rolling_friction_2d_projection.h"  // for rolling_friction_2d_projectio...

#include <assert.h>  // for assert
#include <math.h>    // for sqrt
#include <stdlib.h>  // for calloc, realloc, free
#include <string.h>  // for memcpy, NULL

#include "FrictionContact_options.h"        // for SICONOS_FRICTION_3D_NS...
#include "NumericsFwd.h"                    // for SolverOptions, Rolling...
#include "NumericsMatrix.h"                 // for NumericsMatrix
#include "NumericsVector.h"                 // for NV_alloc, NV_memcpy...
#include "RollingFrictionContactProblem.h"  // for RollingFrictionContact...
#include "RollingFrictionContact_options.h"
#include "SiconosLapack.h"      // for DGETRF, DGETRS, LA_NOTRANS
#include "SolverOptions.h"      // for SolverOptions, solver_...
#include "natural_map_error.h"  // for the local error
#include "numerics_verbose.h"
#include "projection_rolling_cone.h"  // for rolling_cone_projection
#include "rolling_fc_Solvers.h"
#include "rolling_friction_2d_compute_error.h"
#include "rolling_friction_2d_local_problem_tools.h"  // for rolling_friction_2d_local_pro...
#include "siconos_debug.h"                            // for DEBUG_PRINTF, DEBUG_END

/* Solver registration system */
#include "numerics_errors.h"
#include "solver_registry.h"

#ifdef DEBUG_MESSAGES
#include "NumericsVector.h"
#endif

void rolling_friction_2d_projection_update(int contact, RollingFrictionContactProblem* problem,
                                           RollingFrictionContactProblem* localproblem,
                                           double* reaction, SolverOptions* options) {
  /* Build a local problem for a specific contact
     reaction corresponds to the global vector (size n) of the global problem.
  */

  /* Call the update function which depends on the storage for MGlobal/MBGlobal */
  /* Build a local problem for a specific contact
   reaction corresponds to the global vector (size n) of the global problem.
  */

  /* The part of MGlobal which corresponds to the current block is copied into MLocal */
  rolling_friction_2d_local_problem_fill_M(problem, localproblem, contact);

  /****  Computation of qLocal = qBlock + sum over a row of blocks in MGlobal of the products
     MLocal.reactionBlock, excluding the block corresponding to the current contact. ****/
  rolling_friction_2d_local_problem_compute_q(problem, localproblem, reaction, contact);

  /* Friction coefficient for current block*/
  localproblem->mu[0] = problem->mu[contact];
  /* Rolling Friction coefficient for current block*/
  localproblem->mu_r[0] = problem->mu_r[contact];
}

void rolling_friction_2d_projection_initialize(RollingFrictionContactProblem* problem,
                                               RollingFrictionContactProblem* localproblem) {}

void rolling_friction_2d_projection_free(RollingFrictionContactProblem* problem,
                                         RollingFrictionContactProblem* localproblem,
                                         SolverOptions* localsolver_options) {}

int rolling_friction_2d_projectionOnCone_solve(RollingFrictionContactProblem* localproblem,
                                               double* reaction, SolverOptions* options) {
  DEBUG_BEGIN("rolling_friction_2d_projectionOnCone_solve(...)\n");

  double* MLocal = localproblem->M->dense;
  double* qLocal = localproblem->q;
  double mu_i = localproblem->mu[0];
  double mu_r_i = localproblem->mu_r[0];
  /* int nLocal = 3; */

  /* this part is critical for the success of the projection */
  /*double an = 1./(MLocal[0]);*/
  /*   double alpha = MLocal[nLocal+1] + MLocal[2*nLocal+2]; */
  /*   double det = MLocal[1*nLocal+1]*MLocal[2*nLocal+2] - MLocal[2*nLocal+1] +
   * MLocal[1*nLocal+2]; */
  /*   double beta = alpha*alpha - 4*det; */
  /*   double at = 2*(alpha - beta)/((alpha + beta)*(alpha + beta)); */

  // double an = 1./(MLocal[0]+mu_i);
  // double an = 1. / (MLocal[0]);

  double an = 1.0;

  /* int incx = 1, incy = 1; */
  double velocity[3];
  double normUT, normOmegaT;
  /* cblas_dcopy_msan(nLocal , qLocal, incx , velocity , incy); */
  /* cblas_dgemv(CblasColMajor,CblasNoTrans, nLocal, nLocal, 1.0, MLocal, 3, reaction,
   * incx, 1.0, velocity, incy); */
  for (int i = 0; i < 3; i++)
    velocity[i] = MLocal[i + 0 * 3] * reaction[0] + qLocal[i] +
                  MLocal[i + 1 * 3] * reaction[1] + MLocal[i + 2 * 3] * reaction[2];
  DEBUG_EXPR(NV_display(velocity, 3););

  normUT = fabs(velocity[1]);
  normOmegaT = fabs(velocity[2]);

  reaction[0] -= an * (velocity[0] + mu_i * normUT + mu_r_i * normOmegaT);
  reaction[1] -= an * velocity[1];
  reaction[2] -= an * velocity[2];

#ifdef DEBUG_MESSAGES
  rolling_cone_projection_status_display(rolling_cone_2d_projection(reaction, mu_i, mu_r_i));
#else
  rolling_cone_2d_projection(reaction, mu_i, mu_r_i);
#endif

  DEBUG_EXPR(NV_display(reaction, 3););
  DEBUG_END("rolling_friction_2d_projectionOnCone_solve(...)\n");
  return 0;
}

void rolling_friction_2d_projectionOnConeWithLocalIteration_initialize(
    RollingFrictionContactProblem* problem, RollingFrictionContactProblem* localproblem,
    SolverOptions* localsolver_options) {
  size_t nc = (size_t)problem->numberOfContacts;
  localsolver_options->iparam[SICONOS_FRICTION_3D_NUMBER_OF_CONTACTS] = (int)nc;
  /* printf("rolling_friction_2d_projectionOnConeWithLocalIteration_initialize. Allocation of
   * dwork\n"); */
  if (!localsolver_options->dWork || localsolver_options->dWorkSize < nc) {
    if (localsolver_options
            ->iparam[SICONOS_FRICTION_3D_NSGS_LOCALSOLVER_IPARAM_USE_TRIVIAL_SOLUTION] ==
        SICONOS_FRICTION_3D_NSGS_LOCALSOLVER_USE_TRIVIAL_SOLUTION_TRUE) {
      /* nc for rho parameter + 30 * nc for inverse of diagonal matrix */
      unsigned int d_size = (unsigned int)(nc + 10 * nc);
      localsolver_options->dWork =
          (double*)realloc(localsolver_options->dWork, d_size * sizeof(double));
      localsolver_options->dWorkSize = d_size;
      unsigned int i_size = (unsigned int)(3 * nc);
      localsolver_options->iWork =
          (int*)realloc(localsolver_options->iWork, i_size * sizeof(int));
      localsolver_options->iWorkSize = i_size;

    } else {
      /* nc for rho parameter */
      unsigned int size = (unsigned int)nc;
      localsolver_options->dWork =
          (double*)realloc(localsolver_options->dWork, size * sizeof(double));
      localsolver_options->dWorkSize = size;
    }
  }

  for (size_t i = 0; i < nc; i++) {
    localsolver_options->dWork[i] = 1.0;

    if (localsolver_options
            ->iparam[SICONOS_FRICTION_3D_NSGS_LOCALSOLVER_IPARAM_USE_TRIVIAL_SOLUTION] ==
        SICONOS_FRICTION_3D_NSGS_LOCALSOLVER_USE_TRIVIAL_SOLUTION_TRUE) {
      /* The part of MGlobal which corresponds to the current block is copied into MLocal */
      rolling_friction_2d_local_problem_fill_M(problem, localproblem, (int)i);
      double* MLocal = localproblem->M->dense;
      unsigned int pos = (unsigned int)(i * 10 + nc);
      double* MLocal_LU = &(localsolver_options->dWork[pos]);
      NV_memcpy(MLocal_LU, MLocal, 9);
      int* ipiv = &(localsolver_options->iWork[i * 3]);
      int info = 0;
      DGETRF(3, 3, MLocal_LU, 3, ipiv, &info);
      assert(!info);
    }
  }
}

void rolling_friction_2d_projectionOnConeWithLocalIteration_free(
    RollingFrictionContactProblem* problem, RollingFrictionContactProblem* localproblem,
    SolverOptions* localsolver_options) {
  free(localsolver_options->dWork);
  localsolver_options->dWork = NULL;
}

static int rolling_friction_2d_check_trivial_solution(unsigned int contact, unsigned int nc,
                                                      double* q, double mu, double mur,
                                                      double* reaction,
                                                      SolverOptions* localsolver_options) {
  if (q[0] > 0) {
    reaction[0] = 0.0;
    reaction[1] = 0.0;
    reaction[2] = 0.0;
    return 1;
  }

  unsigned int pos = contact * 10 + nc;
  double* MLocal_LU = &(localsolver_options->dWork[pos]);
  int* ipiv = &(localsolver_options->iWork[3 * contact]);
  /* double * tmp = localsolver_options->dWork[pos+25]; */
  NV_memcpy(reaction, q, 3);
  int info = 0;
  DGETRS(LA_NOTRANS, 3, 1, MLocal_LU, 3, ipiv, reaction, 3, &info);
  assert(!info);

  /* DEBUG_EXPR(NM_dense_display(M, 5,5,5);); */
  /* double * A =  NV_alloc(25); */

  /* NV_memcpy(A, M, 25); */
  /* DEBUG_EXPR(NM_dense_display(A, 5,5,5);); */
  /* double tmp[5];  */

  /* NV_memcpy(tmp, q, 5); */
  /* DEBUG_EXPR(NV_display(q,5);); */

  /* DEBUG_EXPR(NV_display(tmp,5);); */

  /* DEBUG_PRINT("solve\n"); */
  /* /\* solve_nxn_gepp(5, A, tmp, reaction); *\/ */

  /* int ipiv[25]; */
  /* int info=0; */
  /* DGESV(5, 1, A, 5, ipiv, tmp, 5, &info); */
  /* NV_memcpy(reaction, tmp, 5); */

  /* for (int i = 0; i < 5; i++) tmp[i] */
  /*                           = M[i + 0 * 5] * reaction[0] - q[i] */
  /*                           + M[i + 1 * 5] * reaction[1] */
  /*                           + M[i + 2 * 5] * reaction[2] */
  /*                           + M[i + 3 * 5] * reaction[3] */
  /*                           + M[i + 4 * 5] * reaction[4]; */
  /* /\* NV_display(tmp,5) *\/ */
  /* DEBUG_EXPR(NV_display(reaction,5);); */
  /* if (NV_nrm2(5, tmp) >= 1e-10) */
  /* { */
  /*   NM_dense_display(M, 5,5,5); */
  /*   NM_dense_display(MLocal_LU, 5,5,5); */
  /* } */

  /* assert(NV_nrm2(5, tmp) < 1e-10); */
  double normT = fabs(reaction[1]);
  double normMT = fabs(reaction[2]);

  if ((normT <= mu * -reaction[0]) && (normMT <= mur * -reaction[0])) {
    reaction[0] = -reaction[0];
    reaction[1] = -reaction[1];
    reaction[2] = -reaction[2];
    return 2;
  }
  return 0;
}

int rolling_friction_2d_projectionOnConeWithLocalIteration_solve(
    RollingFrictionContactProblem* localproblem, double* reaction, SolverOptions* options) {
  DEBUG_BEGIN("rolling_friction_2d_projectionOnConeWithLocalIteration_solve(...)\n");
  // DEBUG_EXPR(rollingFrictionContact_display(localproblem););
  /* int and double parameters */
  int* iparam = options->iparam;
  double* dparam = options->dparam;

  double* MLocal = localproblem->M->dense;
  double* qLocal = localproblem->q;
  double mu_i = localproblem->mu[0];
  double mu_r_i = localproblem->mu_r[0]; /* int nLocal = 5; */

  DEBUG_EXPR(NM_dense_display(MLocal, 3, 3, 3););

  double rho = options->dWork[options->iparam[SICONOS_FRICTION_3D_CURRENT_CONTACT_NUMBER]];
  DEBUG_PRINTF("Contact number = %i,\t",
               options->iparam[SICONOS_FRICTION_3D_CURRENT_CONTACT_NUMBER]);
  DEBUG_PRINTF("saved rho = %14.7e\n", rho);
  assert(rho > 0.0);

  /* int incx = 1, incy = 1; */
  int i;

  double velocity[3], velocity_k[3], reaction_k[3];

  // double trivial_error=0.0;

  if (options->iparam[SICONOS_FRICTION_3D_NSGS_LOCALSOLVER_IPARAM_USE_TRIVIAL_SOLUTION] ==
      SICONOS_FRICTION_3D_NSGS_LOCALSOLVER_USE_TRIVIAL_SOLUTION_TRUE) {
    int trivial = rolling_friction_2d_check_trivial_solution(
        (unsigned int)options->iparam[SICONOS_FRICTION_3D_CURRENT_CONTACT_NUMBER],
        (unsigned int)options->iparam[SICONOS_FRICTION_3D_NUMBER_OF_CONTACTS], qLocal, mu_i,
        mu_r_i, reaction_k, options);
    if (trivial) {
      /* rolling_friction_2d_unitary_compute_and_add_error(reaction_k , velocity_k, */
      /*                                            mu_i, mu_r_i, */
      /*                                            &trivial_error, worktmp); */
      /* assert(trivial_error < 1e-14); */
      numerics_printf_verbose(2, "found trivial solution = %i\t error = %e", trivial);
      /* printf( "found trivial solution = %i\t error = %e\n", trivial, trivial_error );  */
      options->dparam[SICONOS_DPARAM_RESIDU] = 0.0;
      NV_memcpy(reaction, reaction_k, 3);
      /* NV_display(reaction,5); */
      /* NV_display(velocity_k,5); */
      DEBUG_END("rolling_friction_2d_projectionOnConeWithLocalIteration_solve(...)\n");
      return 0;
    } else
      numerics_printf_verbose(2, "trivial solution not found = %i", trivial);
  }
  double localerror = 1.0;
  // printf ("localerror = %14.7e\n",localerror );
  int localiter = 0;
  double localtolerance = dparam[SICONOS_DPARAM_TOL];
  const double local_smin = natural_map_error_local_smin(options);

  /* Variable for Line_search */
  double a1, a2;

  double tau = 2.0 / 3.0, tauinv = 3.0 / 2.0, L = 0.9, Lmin = 0.3;

  int status = -1;
  numerics_printf_verbose(
      2, "--  rolling_friction_2d_projectionOnConeWithLocalIteration_solve contact = %i",
      options->iparam[SICONOS_FRICTION_3D_CURRENT_CONTACT_NUMBER]);
  numerics_printf_verbose(2,
                          "--  rolling_friction_2d_projectionOnConeWithLocalIteration_solve | "
                          "localiter \t| rho \t\t\t| error\t\t\t| status\t|");
  numerics_printf_verbose(2,
                          "--                                                        | %i "
                          "\t\t| %.10e\t| %.10e\t|%i \t\t|",
                          localiter, rho, localerror, status);

  /*     printf ("localtolerance = %14.7e\n",localtolerance ); */
  while ((localerror > localtolerance) && (localiter < iparam[SICONOS_IPARAM_MAX_ITER])) {
    DEBUG_PRINT("\n Local iteration starts \n");
    localiter++;

    double rho_k;
    double normUT, normOmegaT;
    double localerror_k;

    /* Store the error */
    localerror_k = localerror;

    /* store the reaction at the beginning of the iteration */
    /* NV_copy(nLocal, reaction, reaction_k); */
    NV_memcpy(reaction_k, reaction, 3);
    /* reaction_k[0]=reaction[0]; */
    /* reaction_k[1]=reaction[1]; */
    /* reaction_k[2]=reaction[2]; */
    /* reaction_k[3]=reaction[3]; */
    /* reaction_k[4]=reaction[4]; */
    /* DEBUG_EXPR(NV_display(reaction_k,5);); */

    /* /\* velocity_k <- q  *\/ */
    /* cblas_dcopy_msan(nLocal , qLocal , 1 , velocity_k, 1); */
    /* /\* velocity_k <- q + M * reaction  *\/ */
    /* cblas_dgemv(CblasColMajor,CblasNoTrans, nLocal, nLocal, 1.0,
       MLocal, 3, reaction, incx, 1.0, velocity_k, incy); */

    for (i = 0; i < 3; i++)
      velocity_k[i] = MLocal[i + 0 * 3] * reaction[0] + qLocal[i] +
                      MLocal[i + 1 * 3] * reaction[1] + MLocal[i + 2 * 3] * reaction[2];

    /* NV_memcpy(velocity_k, qLocal, 5); */
    /* mvp5x5(MLocal, reaction, velocity_k); */
    /* DEBUG_EXPR(NV_display(velocity_k,5);); */

    int ls_iter = 0;
    int ls_itermax = 100;
    int success = 0;

    rho_k = rho / tau;

    normUT = fabs(velocity_k[1]);
    normOmegaT = fabs(velocity_k[2]);
    /* hypot of libm is sure but really slow */
    /* normUT = hypot(velocity_k[1], velocity_k[2]); */
    /* normOmegaT = hypot(velocity_k[3], velocity_k[4]); */
    /* ls_itermax=1; */
    /* DEBUG_PRINTF("ls_itermax =%i\n", ls_itermax); */
    while (!success && (ls_iter < ls_itermax)) {
      rho_k = rho_k * tau;
      reaction[0] =
          reaction_k[0] - rho_k * (velocity_k[0] + mu_i * normUT + mu_r_i * normOmegaT);
      reaction[1] = reaction_k[1] - rho_k * velocity_k[1];
      reaction[2] = reaction_k[2] - rho_k * velocity_k[2];
      /* DEBUG_PRINT("r-rho tilde v before projection") */
      /* DEBUG_EXPR(NV_display(reaction,5);); */
      /* #ifdef DEBUG_MESSAGES */
      /*       rolling_cone_projection_status_display(rolling_cone_projection(&reaction[0],
       * mu_i, mu_r_i)); */
      /* #else */
      status = (int)rolling_cone_2d_projection(&reaction[0], mu_i, mu_r_i);
      /* #endif */
      /* DEBUG_EXPR(NV_display(reaction,5);); */
      /* velocity <- q  */
      /* NV_copy(nLocal, qLocal, velocity); */
      /* velocity <- q + M * reaction  */
      /* cblas_dgemv(CblasColMajor,CblasNoTrans, nLocal, nLocal, 1.0, MLocal, 3, reaction,
       * incx, 1.0, velocity, incy); */

      for (i = 0; i < 3; i++)
        velocity[i] = MLocal[i + 0 * 3] * reaction[0] + qLocal[i] +
                      MLocal[i + 1 * 3] * reaction[1] + MLocal[i + 2 * 3] * reaction[2];

      /* /\* DEBUG_EXPR(NV_display(velocity,5);); *\/ */

      /* The evaluation of Lipschitz constant takes into account the nonlinear part
       *  M r + q +  g(Wr+q) */
      /* double normUT_1 = sqrt(velocity[1] * velocity[1] + velocity[2] * velocity[2]); */
      /* double normOmegaT_1 = sqrt(velocity[3] * velocity[3] + velocity[4] * velocity[4]); */

      /* a1 = sqrt( */
      /*   (velocity_k[0] + mu_i * normUT + mu_r_i*normOmegaT - velocity[0] - mu_i * normUT_1 -
       * mu_r_i*normOmegaT_1) * */
      /*   (velocity_k[0] + mu_i * normUT + mu_r_i*normOmegaT - velocity[0] - mu_i * normUT_1 -
       * mu_r_i*normOmegaT_1) + */
      /*   (velocity_k[1] - velocity[1]) * (velocity_k[1] - velocity[1]) + */
      /*   (velocity_k[2] - velocity[2]) * (velocity_k[2] - velocity[2]) + */
      /*   (velocity_k[3] - velocity[3]) * (velocity_k[3] - velocity[3]) + */
      /*   (velocity_k[4] - velocity[4]) * (velocity_k[4] - velocity[4])); */

      /* The evaluation of Lipschitz constant is only made with the linear part
       * M r + q */
      a1 = sqrt((velocity_k[0] - velocity[0]) * (velocity_k[0] - velocity[0]) +
                (velocity_k[1] - velocity[1]) * (velocity_k[1] - velocity[1]) +
                (velocity_k[2] - velocity[2]) * (velocity_k[2] - velocity[2]));

      a2 = sqrt((reaction_k[0] - reaction[0]) * (reaction_k[0] - reaction[0]) +
                (reaction_k[1] - reaction[1]) * (reaction_k[1] - reaction[1]) +
                (reaction_k[2] - reaction[2]) * (reaction_k[2] - reaction[2]));

      success = (rho_k * a1 <= L * a2) ? 1 : 0;

      DEBUG_PRINTF("rho_k = %12.8e\t", rho_k);
      DEBUG_PRINTF("a1 = %12.8e\t", a1);
      DEBUG_PRINTF("a2 = %12.8e\t", a2);
      DEBUG_PRINTF("a1/a2 = %12.8e\t", a1 / a2);
      DEBUG_PRINTF("norm reaction = %12.8e\t", hypot5(reaction));
      DEBUG_PRINTF("norm velocity = %12.8e\n", hypot5(velocity));
      DEBUG_PRINTF("success = %i\n", success);

      ls_iter++;
    } /* end of the line search loop  */

    /* printf("--  localiter = %i\t, rho= %.10e\t, error = %.10e \n", localiter, rho,
     * localerror); */

    /* compute local error */
    /* scaled natural map at r_k (docs/devel/NATURAL_MAP_ERROR.md section 7): F = r_k - r_k+1,
       the step, with the accepted rho_k; before 2026-12-11 the absolute step a2 (reaction
       units) was compared to the tolerance */
    {
      double F_k[3];
      for (int j = 0; j < 3; j++) F_k[j] = reaction_k[j] - reaction[j];
      localerror =
          natural_map_error_newton_residual(3, F_k, reaction_k, velocity_k, qLocal, &rho_k, 0,
                                            mu_i * normUT + mu_r_i * normOmegaT, local_smin);
    }
    /* rolling_friction_2d_unitary_compute_and_add_error(reaction , velocity, */
    /*                                            mu_i, mu_r_i, */
    /*                                            &localerror, worktmp); */
    /* DEBUG_EXPR(NV_display(reaction,5);); */
    /* DEBUG_EXPR(NV_display(velocity,5);); */

    /*Update rho*/
    if ((rho_k * a1 < Lmin * a2) && (localerror < localerror_k)) {
      rho = rho_k * tauinv;
    } else
      rho = rho_k;

    /* rho_k=1e-4; */
    /* rho=1e-4; */
    /* numerics_printf_verbose(3,"--                                                        |
     * %i \t\t| %.10e\t| %.10e\t|%i \t\t|", localiter, rho, localerror, status); */

  } /* end of the global while loop  */

  numerics_printf_verbose(2,
                          "--                                                        | %i "
                          "\t\t| %.10e\t| %.10e\t|%i \t\t|",
                          localiter, rho, localerror, status);
  options->dWork[options->iparam[SICONOS_FRICTION_3D_CURRENT_CONTACT_NUMBER]] = rho;
  /* the loop stops on the step ||r_{k+1} - r_k||; the reported residual is the error of the
     local problem (docs/devel/NATURAL_MAP_ERROR.md section 7), computed only when the caller
     reads it (-1 otherwise) */
  options->dparam[SICONOS_DPARAM_RESIDU] =
      natural_map_error_local_residual_requested(options)
          ? rolling_friction_2d_local_error(MLocal, qLocal, mu_i, mu_r_i, reaction,
                                            natural_map_error_local_smin(options))
          : -1.0;

  DEBUG_PRINTF("final rho  =%e\n", rho);
  DEBUG_END("rolling_friction_2d_projectionOnConeWithLocalIteration_solve(...)\n");
  if (localerror > localtolerance) return 1;
  return 0;
}

void rolling_friction_2d_poc_withLocalIteration_set_default(SolverOptions* options) {
  options->iparam[SICONOS_FRICTION_3D_CURRENT_CONTACT_NUMBER] =
      0;  // this will be set by external solver
  options->iparam[SICONOS_FRICTION_3D_NSGS_LOCALSOLVER_IPARAM_USE_TRIVIAL_SOLUTION] =
      SICONOS_FRICTION_3D_NSGS_LOCALSOLVER_USE_TRIVIAL_SOLUTION_TRUE;
}

void rolling_friction_2d_poc_set_default(SolverOptions* options) {
  options->iparam[SICONOS_FRICTION_3D_CURRENT_CONTACT_NUMBER] =
      0;  // this will be set by external solver
  options->iparam[SICONOS_FRICTION_3D_NSGS_LOCALSOLVER_IPARAM_USE_TRIVIAL_SOLUTION] =
      SICONOS_FRICTION_3D_NSGS_LOCALSOLVER_USE_TRIVIAL_SOLUTION_FALSE;
}

/* Solver registration wrapper functions for ProjectionOnCone */
static int rolling_friction_2d_poc_init_wrap(void* problem, SolverOptions* options) {
  (void)problem;
  (void)options;
  return NUMERICS_OK;
}

static int rolling_friction_2d_poc_solve_wrap(void* problem, double* reaction,
                                              double* velocity, SolverOptions* options) {
  int info = NUMERICS_OK;
  (void)velocity;
  info = rolling_friction_2d_projectionOnCone_solve((RollingFrictionContactProblem*)problem,
                                                    reaction, options);
  return info;
}

static void rolling_friction_2d_poc_free_wrap(void* problem, SolverOptions* options) {
  /* Cleanup if needed */
  (void)problem;
  (void)options;
}

REGISTER_SOLVER(SICONOS_ROLLING_FRICTION_2D_ONECONTACT_ProjectionOnCone, "RFC2D_OC_PROJ",
                "Projection on Rolling Cone for 2D Rolling Friction Contact",
                rolling_friction_2d_poc_init_wrap, rolling_friction_2d_poc_solve_wrap,
                rolling_friction_2d_poc_free_wrap, NULL,  /* error function */
                rolling_friction_2d_poc_set_default, 100, /* default_max_iter */
                1e-6,                                     /* default_tol */
                1 /* is_local_solver */);

/* Solver registration wrapper functions for ProjectionOnConeWithLocalIteration */
static int rolling_friction_2d_poc_li_init_wrap(void* problem, SolverOptions* options) {
  (void)problem;
  (void)options;
  return NUMERICS_OK;
}

static int rolling_friction_2d_poc_li_solve_wrap(void* problem, double* reaction,
                                                 double* velocity, SolverOptions* options) {
  int info = NUMERICS_OK;
  (void)velocity;
  /* called directly by a driver: the caller reads the residual */
  natural_map_error_request_local_residual(options, 1);
  info = rolling_friction_2d_projectionOnConeWithLocalIteration_solve(
      (RollingFrictionContactProblem*)problem, reaction, options);
  return info;
}

static void rolling_friction_2d_poc_li_free_wrap(void* problem, SolverOptions* options) {
  /* Cleanup if needed */
  (void)problem;
  (void)options;
}

REGISTER_SOLVER(
    SICONOS_ROLLING_FRICTION_2D_ONECONTACT_ProjectionOnConeWithLocalIteration,
    "RFC2D_OC_PROJ_LI",
    "Projection on Rolling Cone with Local Iteration for 2D Rolling Friction Contact",
    rolling_friction_2d_poc_li_init_wrap, rolling_friction_2d_poc_li_solve_wrap,
    rolling_friction_2d_poc_li_free_wrap, NULL,                  /* error function */
    rolling_friction_2d_poc_withLocalIteration_set_default, 100, /* default_max_iter */
    1e-6,                                                        /* default_tol */
    1 /* is_local_solver */);
