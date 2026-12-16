// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "fc3d_projection.h"  // for fc3d_projectionOnConeWithDiago...

#include <assert.h>  // for assert
#include <float.h>   // for DBL_EPSILON
#include <math.h>    // for sqrt
#include <stdio.h>   // for fprintf, printf, NULL, stderr
#include <stdlib.h>  // for calloc, free, exit, EXIT_FAILURE

#include "FrictionContactProblem.h"  // IWYU pragma: keep
#include "FrictionContact_options.h"
#include "NumericsFwd.h"        // for SolverOptions, FrictionContact...
#include "NumericsMatrix.h"     // for NumericsMatrix, RawNumericsMatrix
#include "NumericsVector.h"     // for NV_alloc, NV_memcpy...
#include "SiconosBlas.h"        // for cblas_ddot
#include "SolverOptions.h"      // for SolverOptions, solver_options_...
#include "SparseBlockMatrix.h"  // for SBM_row_prod
#include "fc3d_Solvers.h"
#include "fc3d_compute_error.h"        // for fc3d_Tresca_unitary_compute_an...
#include "fc3d_local_problem_tools.h"  // for fc3d_local_problem_compute_q
#include "natural_map_error.h"         // for the local error
#include "numerics_errors.h"
#include "numerics_verbose.h"
#include "projection_ball.h"  // for positive_cylinder_projection
#include "projection_soc.h"   // for soc_projection_3d
#include "safe_casts.h"
#include "solver_registry.h"

/* #define DEBUG_NOCOLOR */
/* #define DEBUG_MESSAGES */
/* #define DEBUG_STDOUT */
#include "siconos_debug.h"  // for DEBUG_PRINTF, DEBUG_EXPR, DEBU...
#ifdef DEBUG_MESSAGES
#include "NumericsVector.h"
#endif

/* Static variables */

/* The global problem of size n= 3*nc, nc being the number of contacts, is locally saved in
 * MGlobal and qGlobal */
/* mu corresponds to the vector of friction coefficients */
/* note that either MGlobal or MBGlobal is used, depending on the chosen storage */
/* static int n=0; */
/* static const NumericsMatrix* MGlobal = NULL; */
/* static const double* qGlobal = NULL; */
/* static const double* mu = NULL; */

/* Local problem operators */
/* static const int nLocal = 3; */
/* static double* MLocal; */
/* static int isMAllocatedIn = 0; /\* True if a malloc is done for MLocal, else false *\/ */
/* static double qLocal[3]; */
/* static double mu_i = 0.0; */

void fc3d_projection_initialize(FrictionContactProblem* main_problem) {}

void fc3d_projection_update(int contact, FrictionContactProblem* problem,
                            FrictionContactProblem* localproblem, double* reaction,
                            SolverOptions* options) {
  /* Build a local problem for a specific contact
     reaction corresponds to the global vector (size n) of the global problem.
  */

  /* Call the update function which depends on the storage for MGlobal/MBGlobal */
  /* Build a local problem for a specific contact
   reaction corresponds to the global vector (size n) of the global problem.
  */

  /* The part of MGlobal which corresponds to the current block is copied into MLocal */
  fc3d_local_problem_fill_M(problem, localproblem, contact);

  /****  Computation of qLocal = qBlock + sum over a row of blocks in MGlobal of the products
     MLocal.reactionBlock, excluding the block corresponding to the current contact. ****/
  fc3d_local_problem_compute_q(problem, localproblem, reaction, contact);

  /* Friction coefficient for current block*/
  localproblem->mu[0] = problem->mu[contact];
}

void fc3d_projection_update_parallel(int contact, FrictionContactProblem* problem,
                                     FrictionContactProblem* localproblem, double* reaction,
                                     SolverOptions* options) {
  /* Build a local problem for a specific contact
     reaction corresponds to the global vector (size n) of the global problem.
  */

  /* Call the update function which depends on the storage for MGlobal/MBGlobal */
  /* Build a local problem for a specific contact
   reaction corresponds to the global vector (size n) of the global problem.
  */

  /* The part of MGlobal which corresponds to the current block is copied into MLocal */
  fc3d_local_problem_fill_M(problem, localproblem, contact);

  /****  Computation of qLocal = qBlock + sum over a row of blocks in MGlobal of the products
     MLocal.reactionBlock, excluding the block corresponding to the current contact. ****/
  fc3d_local_problem_compute_q_parallel(problem, localproblem, reaction, contact);

  /* Friction coefficient for current block*/
  localproblem->mu[0] = problem->mu[contact];
}

void fc3d_projectionWithDiagonalization_update(int contact,
                                               FrictionContactProblem* main_problem,
                                               FrictionContactProblem* localproblem,
                                               double* reaction, SolverOptions* options) {
  /* Build a local problem for a specific contact
     reaction corresponds to the global vector (size n) of the global problem.
  */

  /* Call the update function which depends on the storage for MGlobal/MBGlobal */
  /* Build a local problem for a specific contact
   reaction corresponds to the global vector (size n) of the global problem.
  */

  /* The part of MGlobal which corresponds to the current block is copied into MLocal */
  fc3d_local_problem_fill_M(main_problem, localproblem, contact);

  /****  Computation of qLocal = qBlock + sum over a row of blocks in MGlobal of the products
     MLocal.reactionBlock, excluding the block corresponding to the current contact. ****/

  NumericsMatrix* MGlobal = main_problem->M;
  double* MLocal = localproblem->M->dense;

  double* qLocal = localproblem->q;
  double* qGlobal = main_problem->q;
  int n = 3 * main_problem->numberOfContacts;

  int in = 3 * contact, it = in + 1, is = it + 1;
  /* reaction current block set to zero, to exclude current contact block */
  /*   double rin= reaction[in] ; double rit= reaction[it] ; double ris= reaction[is] ;  */
  /* qLocal computation*/
  qLocal[0] = qGlobal[in];
  qLocal[1] = qGlobal[it];
  qLocal[2] = qGlobal[is];

  if (MGlobal->storageType == NM_DENSE) {
    double* MM = MGlobal->dense;
    int incx = n, incy = 1;
    qLocal[0] += cblas_ddot(n, &MM[in], incx, reaction, incy);
    qLocal[1] += cblas_ddot(n, &MM[it], incx, reaction, incy);
    qLocal[2] += cblas_ddot(n, &MM[is], incx, reaction, incy);
    // Substract diagonal term
    qLocal[0] -= MM[in + n * in] * reaction[in];
    qLocal[1] -= MM[it + n * it] * reaction[it];
    qLocal[2] -= MM[is + n * is] * reaction[is];
  } else if (MGlobal->storageType == NM_SPARSE_BLOCK) {
    /* qLocal += rowMB * reaction
       with rowMB the row of blocks of MGlobal which corresponds to the current contact
    */
    SBM_row_prod(n, 3, contact, MGlobal->sparse_block, reaction, qLocal, 0);
    // Substract diagonal term
    qLocal[0] -= MLocal[0] * reaction[in];
    qLocal[1] -= MLocal[4] * reaction[it];
    qLocal[2] -= MLocal[8] * reaction[is];

  } else {
    /* NM_SPARSE (the assert(0) used to leave qLocal = q_i in release builds): rows of the
     * other blocks, then the off-diagonal terms of the diagonal block, as above */
    CHECK_RETURN(NM_row_prod_no_diag3(to_size_t(n), contact, to_size_t(in), MGlobal, reaction,
                                      qLocal, false) == NUMERICS_OK);
    qLocal[0] += MLocal[3] * reaction[it] + MLocal[6] * reaction[is];
    qLocal[1] += MLocal[1] * reaction[in] + MLocal[7] * reaction[is];
    qLocal[2] += MLocal[2] * reaction[in] + MLocal[5] * reaction[it];
  }
  /*   reaction[in] = rin; reaction[it] = rit; reaction[is] = ris; */

  /* Friction coefficient for current block*/
  localproblem->mu[0] = main_problem->mu[contact];
}

void fc3d_projection_initialize_with_regularization(FrictionContactProblem* main_problem,
                                                    FrictionContactProblem* localproblem) {
  if (!localproblem->M->dense) localproblem->M->dense = NV_calloc(9);
}

void fc3d_projection_update_with_regularization(int contact,
                                                FrictionContactProblem* main_problem,
                                                FrictionContactProblem* localproblem,
                                                double* reaction, SolverOptions* options) {
  /* Build a local problem for a specific contact
     reaction corresponds to the global vector (size n) of the global problem.
  */

  /* Call the update function which depends on the storage for MGlobal/MBGlobal */
  /* Build a local problem for a specific contact
   reaction corresponds to the global vector (size n) of the global problem.
  */

  /* The part of MGlobal which corresponds to the current block is copied into MLocal */

  CHECK_RETURN(NM_copy_diag_block3(main_problem->M, contact, &localproblem->M->dense) ==
               NUMERICS_OK);

  /****  Computation of qLocal = qBlock + sum over a row of blocks in MGlobal of the products
     MLocal.reactionBlock, excluding the block corresponding to the current contact. ****/
  fc3d_local_problem_compute_q(main_problem, localproblem, reaction, contact);

  double rho = options->dparam[SICONOS_FRICTION_3D_NSN_RHO];
  for (int i = 0; i < 3; i++) localproblem->M->dense[i + 3 * i] += rho;

  double* qLocal = localproblem->q;
  int in = 3 * contact, it = in + 1, is = it + 1;

  /* qLocal computation*/
  qLocal[0] -= rho * reaction[in];
  qLocal[1] -= rho * reaction[it];
  qLocal[2] -= rho * reaction[is];

  /* Friction coefficient for current block*/
  localproblem->mu[0] = main_problem->mu[contact];
}
void fc3d_projection_with_regularization_free(FrictionContactProblem* localproblem,
                                              SolverOptions* localsolver_options) {
  free(localproblem->M->dense);
  localproblem->M->dense = NULL;
}
static int fc3d_proj_cone_with_regularization_init_wrap(void* problem,
                                                        SolverOptions* options) {
  (void)problem;
  (void)options;
  return NUMERICS_OK;
}

static int fc3d_proj_cone_with_regularization_solve_wrap(void* problem, double* reaction,
                                                         double* velocity,
                                                         SolverOptions* options) {
  (void)velocity;
  return fc3d_projectionOnCone_solve((FrictionContactProblem*)problem, reaction, options);
}
/* Projection on Cone _with_regularization*/
static void fc3d_proj_cone_with_regularization_set_default(SolverOptions* options) {
  /* No specific defaults */
}
REGISTER_SOLVER(SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnConeWithRegularization,
                "OC_PROJ_REG", "Projection on Cone (local solver) with regularization",
                fc3d_proj_cone_with_regularization_init_wrap,
                fc3d_proj_cone_with_regularization_solve_wrap, NULL, NULL,
                fc3d_proj_cone_with_regularization_set_default, 100, 1e-4, 1);

void fc3d_projection_update_with_regularization_parallel(int contact,
                                                         FrictionContactProblem* problem,
                                                         FrictionContactProblem* localproblem,
                                                         double* reaction,
                                                         SolverOptions* options) {
  /* Build a local problem for a specific contact
     reaction corresponds to the global vector (size n) of the global problem.
  */

  /* Call the update function which depends on the storage for MGlobal/MBGlobal */
  /* Build a local problem for a specific contact
   reaction corresponds to the global vector (size n) of the global problem.
  */

  /* The part of MGlobal which corresponds to the current block is copied into MLocal */

  CHECK_RETURN(NM_copy_diag_block3(problem->M, contact, &localproblem->M->dense) ==
               NUMERICS_OK);

  /****  Computation of qLocal = qBlock + sum over a row of blocks in MGlobal of the products
     MLocal.reactionBlock, excluding the block corresponding to the current contact. ****/
  fc3d_local_problem_compute_q_parallel(problem, localproblem, reaction, contact);

  double rho = options->dparam[SICONOS_FRICTION_3D_NSN_RHO];
  for (int i = 0; i < 3; i++) localproblem->M->dense[i + 3 * i] += rho;

  double* qLocal = localproblem->q;
  int in = 3 * contact, it = in + 1, is = it + 1;

  /* qLocal computation*/
  qLocal[0] -= rho * reaction[in];
  qLocal[1] -= rho * reaction[it];
  qLocal[2] -= rho * reaction[is];

  /* Friction coefficient for current block*/
  localproblem->mu[0] = problem->mu[contact];
}

int fc3d_projectionWithDiagonalization_solve(FrictionContactProblem* localproblem,
                                             double* reaction, SolverOptions* options) {
  /* Current block position */

  /* Builds local problem for the current contact */
  /*  fc3d_projection_update(contact, reaction); */
  /*  fc3d_projectionWithDiagonalization_update(contact, reaction);  */

  double* MLocal = localproblem->M->dense;
  double* qLocal = localproblem->q;
  double mu_i = localproblem->mu[0];
  int nLocal = 3;

  double mrn, num, mu2 = mu_i * mu_i;

  /* projection */
  if (qLocal[0] > 0.) {
    reaction[0] = 0.;
    reaction[1] = 0.;
    reaction[2] = 0.;
  } else {
    if (MLocal[0] < DBL_EPSILON || MLocal[nLocal + 1] < DBL_EPSILON ||
        MLocal[2 * nLocal + 2] < DBL_EPSILON) {
      CHECK_ARG(0, "fc3d_projection error: null term on MLocal diagonal.\n");
    }

    reaction[0] = -qLocal[0] / MLocal[0];
    reaction[1] = -qLocal[1] / MLocal[nLocal + 1];
    reaction[2] = -qLocal[2] / MLocal[2 * nLocal + 2];

    mrn = reaction[1] * reaction[1] + reaction[2] * reaction[2];

    if (mrn > mu2 * reaction[0] * reaction[0]) {
      num = mu_i * reaction[0] / sqrt(mrn);
      reaction[1] = reaction[1] * num;
      reaction[2] = reaction[2] * num;
    }
  }
  return 0;
}

void fc3d_projectionOnConeWithLocalIteration_initialize(FrictionContactProblem* main_problem,
                                                        SolverOptions* localsolver_options) {
  size_t nc = (size_t)main_problem->numberOfContacts;
  /* printf("fc3d_projectionOnConeWithLocalIteration_initialize. Allocation of dwork\n"); */
  if (!localsolver_options->dWork || localsolver_options->dWorkSize < nc) {
    localsolver_options->dWork =
        (double*)realloc(localsolver_options->dWork, nc * sizeof(double));
    localsolver_options->dWorkSize = nc;
  }
  for (size_t i = 0; i < nc; i++) {
    localsolver_options->dWork[i] = 1.0;
  }
}

void fc3d_projectionOnConeWithLocalIteration_free(FrictionContactProblem* localproblem,
                                                  SolverOptions* localsolver_options) {
  free(localsolver_options->dWork);
  localsolver_options->dWork = NULL;
}

int fc3d_projectionOnConeWithLocalIteration_solve(FrictionContactProblem* localproblem,
                                                  double* reaction, SolverOptions* options) {
  DEBUG_BEGIN("fc3d_projectionOnConeWithLocalIteration_solve(...)\n");

  DEBUG_EXPR(frictionContactProblem_display(localproblem););
  /* int and double parameters */
  int* iparam = options->iparam;
  double* dparam = options->dparam;

  double* MLocal = localproblem->M->dense;
  double* qLocal = localproblem->q;
  double mu_i = localproblem->mu[0];
  const double local_smin = natural_map_error_local_smin(options);
  /* int nLocal = 3; */

  /*   /\* Builds local problem for the current contact *\/ */
  /*   fc3d_projection_update(localproblem, reaction); */

  /*double an = 1./(MLocal[0]);*/
  /*   double alpha = MLocal[nLocal+1] + MLocal[2*nLocal+2]; */
  /*   double det = MLocal[1*nLocal+1]*MLocal[2*nLocal+2] - MLocal[2*nLocal+1] +
   * MLocal[1*nLocal+2]; */
  /*   double beta = alpha*alpha - 4*det; */
  /*   double at = 2*(alpha - beta)/((alpha + beta)*(alpha + beta)); */

  /* double an = 1. / (MLocal[0]); */

  /* double at = 1.0 / (MLocal[4] + mu_i); */
  /* double as = 1.0 / (MLocal[8] + mu_i); */
  /* at = an; */
  /* as = an; */
  double rho = options->dWork[options->iparam[SICONOS_FRICTION_3D_CURRENT_CONTACT_NUMBER]],
         rho_k;
  DEBUG_PRINTF(" Contact options->iparam[SICONOS_FRICTION_3D_CURRENT_CONTACT_NUMBER] = %i\n",
               options->iparam[SICONOS_FRICTION_3D_CURRENT_CONTACT_NUMBER]);
  DEBUG_PRINTF("saved rho = %14.7e\n", rho);
  assert(rho > 0);

  /* int incx = 1, incy = 1; */
  int i;

  double velocity[3], velocity_k[3], reaction_k[3];
  double normUT;
  double localerror = 1.0;
  // printf ("localerror = %14.7e\n",localerror );
  int localiter = 0;
  double localtolerance = dparam[SICONOS_DPARAM_TOL];

  /* Variable for Line_search */
  double a1, a2;
  int success = 0;
  int ls_iter = 0;
  int ls_itermax = 10;

  double tau = 2.0 / 3.0, tauinv = 3.0 / 2.0, L = 0.9, Lmin = 0.3;

  numerics_printf_verbose(2, "--  fc3d_projectionOnConeWithLocalIteration_solve contact = %i",
                          options->iparam[SICONOS_FRICTION_3D_CURRENT_CONTACT_NUMBER]);
  numerics_printf_verbose(2,
                          "--  fc3d_projectionOnConeWithLocalIteration_solve | localiter \t| "
                          "rho \t\t\t| error\t\t\t|");
  numerics_printf_verbose(
      2, "--                                                | %i \t\t| %.10e\t| %.10e\t|",
      localiter, rho, localerror);

  /*     printf ("localtolerance = %14.7e\n",localtolerance ); */
  /* Convergence test on the error of the local problem only when it can save iterations: with
     the default of 2 local iterations (NSGS) it would only cost evaluations; with more (hybrid
     Newton fallback, 100) it stops as soon as the contact is solved
     (docs/devel/NATURAL_MAP_ERROR.md section 7). */
  const int max_local_iter = iparam[SICONOS_IPARAM_MAX_ITER];
  const int with_test = (max_local_iter > 2);
  double localerror_k = localerror;
  while (localiter < max_local_iter && (!with_test || localerror > localtolerance)) {
    DEBUG_PRINT("\n Local iteration starts \n");
    localiter++;

    /*    printf ("reaction[0] = %14.7e\n",reaction[0]); */
    /*    printf ("reaction[1] = %14.7e\n",reaction[1]); */
    /*    printf ("reaction[2] = %14.7e\n",reaction[2]); */

    /* Store the error */

    /* store the reaction at the beginning of the iteration */
    /* NV_copy(nLocal, reaction, reaction_k); */

    reaction_k[0] = reaction[0];
    reaction_k[1] = reaction[1];
    reaction_k[2] = reaction[2];
    DEBUG_EXPR(NV_display(reaction_k, 3););
    /* /\* velocity_k <- q  *\/ */
    /* cblas_dcopy_msan(nLocal , qLocal , 1 , velocity_k, 1); */
    /* /\* velocity_k <- q + M * reaction  *\/ */
    /* cblas_dgemv(CblasColMajor,CblasNoTrans, nLocal, nLocal, 1.0, MLocal, 3, reaction,
     * incx, 1.0, velocity_k, incy); */
    for (i = 0; i < 3; i++)
      velocity_k[i] = MLocal[i + 0 * 3] * reaction[0] + qLocal[i] +
                      MLocal[i + 1 * 3] * reaction[1] + MLocal[i + 2 * 3] * reaction[2];
    DEBUG_EXPR(NV_display(velocity_k, 3););
    ls_iter = 0;
    success = 0;
    rho_k = rho / tau;

    normUT = sqrt(velocity_k[1] * velocity_k[1] + velocity_k[2] * velocity_k[2]);
    while (!success && (ls_iter < ls_itermax)) {
      rho_k = rho_k * tau;
      DEBUG_PRINTF("rho_k =%f\n", rho_k);
      reaction[0] = reaction_k[0] - rho_k * (velocity_k[0] + mu_i * normUT);
      reaction[1] = reaction_k[1] - rho_k * velocity_k[1];
      reaction[2] = reaction_k[2] - rho_k * velocity_k[2];
      DEBUG_PRINT("r-rho tilde v before projection")
      DEBUG_EXPR(NV_display(reaction, 3););

      soc_projection_3d(&reaction[0], mu_i);

      /* velocity <- q  */
      /* NV_copy(nLocal, qLocal, velocity); */
      /* velocity <- q + M * reaction  */
      /* cblas_dgemv(CblasColMajor,CblasNoTrans, nLocal, nLocal, 1.0, MLocal, 3, reaction,
       * incx, 1.0, velocity, incy); */

      for (i = 0; i < 3; i++)
        velocity[i] = MLocal[i + 0 * 3] * reaction[0] + qLocal[i] +
                      MLocal[i + 1 * 3] * reaction[1] + MLocal[i + 2 * 3] * reaction[2];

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
      DEBUG_PRINTF("norm reaction = %12.8e\t",
                   sqrt(reaction[0] * reaction[0] + reaction[1] * reaction[1] +
                        reaction[2] * reaction[2]));
      DEBUG_PRINTF("success = %i\n", success);

      ls_iter++;
    }

    /* printf("--  localiter = %i\t, rho= %.10e\t, error = %.10e \n", localiter, rho,
     * localerror); */

    if (with_test) {
      localerror_k = localerror;
      localerror = fc3d_local_error(MLocal, qLocal, mu_i, reaction, local_smin);
    }
    /*Update rho*/
    if ((rho_k * a1 < Lmin * a2) && (!with_test || localerror < localerror_k)) {
      rho = rho_k * tauinv;
    } else
      rho = rho_k;

    numerics_printf_verbose(
        2, "--                                                | %i \t\t| %.10e\t| %.10e\t|",
        localiter, rho, localerror);
  }
  options->dWork[options->iparam[SICONOS_FRICTION_3D_CURRENT_CONTACT_NUMBER]] = rho;
  /* residual: the error of the local problem, computed only when the caller reads it (NSGS
     filter, direct call); -1 otherwise */
  const int residual_needed = natural_map_error_local_residual_requested(options);
  if (!with_test)
    localerror =
        residual_needed ? fc3d_local_error(MLocal, qLocal, mu_i, reaction, local_smin) : -1.0;
  options->dparam[SICONOS_DPARAM_RESIDU] = localerror;
  DEBUG_PRINTF("final rho  =%e\n", rho);

  DEBUG_END("fc3d_projectionOnConeWithLocalIteration_solve(...)\n");
  if (localerror > localtolerance) return 1;
  return 0;
}

void fc3d_projectionOnCylinder_initialize(FrictionContactProblem* main_problem,
                                          FrictionContactProblem* localproblem,
                                          SolverOptions* options) {
  assert(localproblem);
  assert(!localproblem->mu);
  localproblem->mu = options->dWork;
}

void fc3d_projectionOnCylinder_update(int contact, FrictionContactProblem* main_problem,
                                      FrictionContactProblem* localproblem, double* reaction,
                                      SolverOptions* options) {
  /* Build a local problem for a specific contact
     reaction corresponds to the global vector (size n) of the global problem.
  */

  /* Call the update function which depends on the storage for MGlobal/MBGlobal */
  /* Build a local problem for a specific contact
   reaction corresponds to the global vector (size n) of the global problem.
  */

  /* The part of MGlobal which corresponds to the current block is copied into MLocal */
  fc3d_local_problem_fill_M(main_problem, localproblem, contact);

  /****  Computation of qLocal = qBlock + sum over a row of blocks in MGlobal of the products
     MLocal.reactionBlock, excluding the block corresponding to the current contact. ****/
  fc3d_local_problem_compute_q(main_problem, localproblem, reaction, contact);
}

void fc3d_projectionOnCylinder_update_parallel(int contact, FrictionContactProblem* problem,
                                               FrictionContactProblem* localproblem,
                                               double* reaction, SolverOptions* options) {
  /* Build a local problem for a specific contact
     reaction corresponds to the global vector (size n) of the global problem.
  */

  /* Call the update function which depends on the storage for MGlobal/MBGlobal */
  /* Build a local problem for a specific contact
   reaction corresponds to the global vector (size n) of the global problem.
  */

  /* The part of MGlobal which corresponds to the current block is copied into MLocal */
  fc3d_local_problem_fill_M(problem, localproblem, contact);

  /****  Computation of qLocal = qBlock + sum over a row of blocks in MGlobal of the products
     MLocal.reactionBlock, excluding the block corresponding to the current contact. ****/
  fc3d_local_problem_compute_q_parallel(problem, localproblem, reaction, contact);
}

int fc3d_projectionOnCone_solve(FrictionContactProblem* localproblem, double* reaction,
                                SolverOptions* options) {
  /*  /\* Builds local problem for the current contact *\/ */
  /*   fc3d_projection_update(contact, reaction); */

  double* MLocal = localproblem->M->dense;
  double* qLocal = localproblem->q;
  double mu_i = localproblem->mu[0];
  /* int nLocal = 3; */

  /* this part is critical for the success of the projection */
  /*double an = 1./(MLocal[0]);*/
  /*   double alpha = MLocal[nLocal+1] + MLocal[2*nLocal+2]; */
  /*   double det = MLocal[1*nLocal+1]*MLocal[2*nLocal+2] - MLocal[2*nLocal+1] +
   * MLocal[1*nLocal+2]; */
  /*   double beta = alpha*alpha - 4*det; */
  /*   double at = 2*(alpha - beta)/((alpha + beta)*(alpha + beta)); */

  // double an = 1./(MLocal[0]+mu_i);
  double an = 1. / (MLocal[0]);

  /* int incx = 1, incy = 1; */
  double worktmp[3];
  double normUT;
  /* cblas_dcopy_msan(nLocal , qLocal, incx , worktmp , incy); */
  /* cblas_dgemv(CblasColMajor,CblasNoTrans, nLocal, nLocal, 1.0, MLocal, 3, reaction,
   * incx, 1.0, worktmp, incy); */

  for (int i = 0; i < 3; i++)
    worktmp[i] = MLocal[i + 0 * 3] * reaction[0] + qLocal[i] +
                 MLocal[i + 1 * 3] * reaction[1] + +MLocal[i + 2 * 3] * reaction[2];

  normUT = sqrt(worktmp[1] * worktmp[1] + worktmp[2] * worktmp[2]);
  reaction[0] -= an * (worktmp[0] + mu_i * normUT);
  reaction[1] -= an * worktmp[1];
  reaction[2] -= an * worktmp[2];

  soc_projection_3d(reaction, mu_i);
  return 0;
}

void fc3d_projection_free(FrictionContactProblem* localproblem,
                          SolverOptions* localsolver_options) {}

int fc3d_projectionOnCone_velocity_solve(FrictionContactProblem* localproblem,
                                         double* velocity, SolverOptions* options) {
  /* int and double parameters */
  /*     int* iparam = options->iparam; */
  /*     double* dparam = options->dparam; */
  /* Current block position */

  /* Builds local problem for the current contact */
  /*   fc3d_projection_update(contact, velocity); */

  double* MLocal = localproblem->M->dense;
  double* qLocal = localproblem->q;
  double mu_i = localproblem->mu[0];
  /* int nLocal = 3; */

  /*double an = 1./(MLocal[0]);*/
  /*   double alpha = MLocal[nLocal+1] + MLocal[2*nLocal+2]; */
  /*   double det = MLocal[1*nLocal+1]*MLocal[2*nLocal+2] - MLocal[2*nLocal+1] +
   * MLocal[1*nLocal+2]; */
  /*   double beta = alpha*alpha - 4*det; */
  /*   double at = 2*(alpha - beta)/((alpha + beta)*(alpha + beta)); */

  double an = 1. / (MLocal[0]);
  int i;
  /* int incx = 1, incy = 1; */
  double worktmp[3];
  double normUT;

  /* NV_copy(nLocal, qLocal, worktmp); */
  /* cblas_dgemv(CblasColMajor,CblasNoTrans, nLocal, nLocal, 1.0, MLocal, 3, velocity,
   * incx, 1.0, worktmp, incy); */
  for (i = 0; i < 3; i++)
    worktmp[i] = MLocal[i + 0 * 3] * velocity[0] + qLocal[i] +
                 MLocal[i + 1 * 3] * velocity[1] + +MLocal[i + 2 * 3] * velocity[2];

  normUT = sqrt(velocity[1] * velocity[1] + velocity[2] * velocity[2]);
  velocity[0] -= -mu_i * normUT + an * (worktmp[0]);
  velocity[1] -= an * worktmp[1];
  velocity[2] -= an * worktmp[2];
  double invmui = 1.0 / mu_i;
  soc_projection_3d(velocity, invmui);

  normUT = sqrt(velocity[1] * velocity[1] + velocity[2] * velocity[2]);
  velocity[0] -= mu_i * normUT;
  return 0;
}

int fc3d_projectionOnCylinder_solve(FrictionContactProblem* localproblem, double* reaction,
                                    SolverOptions* options) {
  /* int and double parameters */
  /*   int* iparam = options->iparam; */
  /*   double* dparam = options->dparam; */
  double* MLocal = localproblem->M->dense;
  double* qLocal = localproblem->q;
  /* int nLocal = 3; */

  /* Builds local problem for the current contact */
  /*   fc3d_projection_update(contact, reaction); */

  /*double an = 1./(MLocal[0]);*/
  /*   double alpha = MLocal[nLocal+1] + MLocal[2*nLocal+2]; */
  /*   double det = MLocal[1*nLocal+1]*MLocal[2*nLocal+2] - MLocal[2*nLocal+1] +
   * MLocal[1*nLocal+2]; */
  /*   double beta = alpha*alpha - 4*det; */
  /*   double at = 2*(alpha - beta)/((alpha + beta)*(alpha + beta)); */

  double an = 1. / (MLocal[0]);
  int i;
  /* int incx = 1, incy = 1; */
  double worktmp[3];

  double R = localproblem->mu[options->iparam[SICONOS_FRICTION_3D_CURRENT_CONTACT_NUMBER]];
  // printf("R=%e\n", R);
  /* NV_copy(nLocal, qLocal, worktmp); */
  /* cblas_dgemv(CblasColMajor,CblasNoTrans, nLocal, nLocal, 1.0, MLocal, 3, reaction,
   * incx, 1.0, worktmp, incy); */
  for (i = 0; i < 3; i++)
    worktmp[i] = MLocal[i + 0 * 3] * reaction[0] + qLocal[i] +
                 MLocal[i + 1 * 3] * reaction[1] + +MLocal[i + 2 * 3] * reaction[2];
  reaction[0] -= an * worktmp[0];
  reaction[1] -= an * worktmp[1];
  reaction[2] -= an * worktmp[2];

  positive_cylinder_projection(reaction, 3, R);
  return 0;
}

void fc3d_projectionOnCylinderWithLocalIteration_initialize(
    FrictionContactProblem* main_problem, FrictionContactProblem* localproblem,
    SolverOptions* options, SolverOptions* localsolver_options) {
  size_t nc = to_size_t(main_problem->numberOfContacts);
  /* printf("fc3d_projectionOnConeWithLocalIteration_initialize. Allocation of dwork\n"); */
  if (localproblem->mu) {
    free(localproblem->mu);
  }

  localproblem->mu = options->dWork;

  if (!localsolver_options->dWork) {
    localsolver_options->dWork = NV_alloc(nc);
    localsolver_options->dWorkSize = nc;
  } else {
    assert(0);
  }
  for (size_t i = 0; i < nc; i++) {
    localsolver_options->dWork[i] = 1.0;
  }
}
void fc3d_projectionOnCylinderWithLocalIteration_free(FrictionContactProblem* localproblem,
                                                      SolverOptions* localsolver_options) {
  localproblem->mu = NULL;
  free(localsolver_options->dWork);
  localsolver_options->dWork = NULL;
}

void fc3d_projectionOnCylinder_free(FrictionContactProblem* localproblem,
                                    SolverOptions* localsolver_options) {
  localproblem->mu = NULL;
}

int fc3d_projectionOnCylinderWithLocalIteration_solve(FrictionContactProblem* localproblem,
                                                      double* reaction,
                                                      SolverOptions* options) {
  /* int and double parameters */
  int* iparam = options->iparam;
  double* dparam = options->dparam;

  double* MLocal = localproblem->M->dense;
  double* qLocal = localproblem->q;
  /* int nLocal = 3; */

  /*   /\* Builds local problem for the current contact *\/ */
  /*   fc3d_projection_update(localproblem, reaction); */

  /*double an = 1./(MLocal[0]);*/
  /*   double alpha = MLocal[nLocal+1] + MLocal[2*nLocal+2]; */
  /*   double det = MLocal[1*nLocal+1]*MLocal[2*nLocal+2] - MLocal[2*nLocal+1] +
   * MLocal[1*nLocal+2]; */
  /*   double beta = alpha*alpha - 4*det; */
  /*   double at = 2*(alpha - beta)/((alpha + beta)*(alpha + beta)); */

  /* double an = 1. / (MLocal[0]); */

  /* double at = 1.0 / (MLocal[4] + mu_i); */
  /* double as = 1.0 / (MLocal[8] + mu_i); */
  /* at = an; */
  /* as = an; */
  double rho = options->dWork[options->iparam[SICONOS_FRICTION_3D_CURRENT_CONTACT_NUMBER]],
         rho_k;
  /* printf ("saved rho = %14.7e\n",rho );  */
  /* printf ("options->iparam[SICONOS_FRICTION_3D_CURRENT_CONTACT_NUMBER] =
   * %i\n",options->iparam[SICONOS_FRICTION_3D_CURRENT_CONTACT_NUMBER] );  */

  /* int incx = 1, incy = 1; */
  int i;
  double velocity[3], velocity_k[3], reaction_k[3], worktmp[3];

  double localerror = 1.0;
  // printf ("localerror = %14.7e\n",localerror );
  int localiter = 0;
  double localtolerance = dparam[SICONOS_DPARAM_TOL];

  /* Variable for Line_search */
  double a1, a2;
  int success = 0;
  double localerror_k;
  int ls_iter = 0;
  int ls_itermax = 10;
  double tau = 2.0 / 3.0, tauinv = 3.0 / 2.0, L = 0.9, Lmin = 0.3;

  double R = localproblem->mu[options->iparam[SICONOS_FRICTION_3D_CURRENT_CONTACT_NUMBER]];

  /* printf ("R = %14.7e\n",R ); */
  while ((localerror > localtolerance) && (localiter < iparam[SICONOS_IPARAM_MAX_ITER])) {
    localiter++;

    /*    printf ("reaction[0] = %14.7e\n",reaction[0]); */
    /*    printf ("reaction[1] = %14.7e\n",reaction[1]); */
    /*    printf ("reaction[2] = %14.7e\n",reaction[2]); */

    /* Store the error */
    localerror_k = localerror;

    /* /\* store the reaction at the beginning of the iteration *\/ */
    /* cblas_dcopy_msan(nLocal , reaction , 1 , reaction_k, 1); */

    /* /\* velocity_k <- q  *\/ */
    /* cblas_dcopy_msan(nLocal , qLocal , 1 , velocity_k, 1); */

    /* /\* velocity_k <- q + M * reaction  *\/ */
    /* cblas_dgemv(CblasColMajor,CblasNoTrans, nLocal, nLocal, 1.0, MLocal, 3, reaction,
     * incx, 1.0, velocity_k, incy); */
    reaction_k[0] = reaction[0];
    reaction_k[1] = reaction[1];
    reaction_k[2] = reaction[2];

    /* /\* velocity_k <- q  *\/ */
    /* cblas_dcopy_msan(nLocal , qLocal , 1 , velocity_k, 1); */
    /* /\* velocity_k <- q + M * reaction  *\/ */
    /* cblas_dgemv(CblasColMajor,CblasNoTrans, nLocal, nLocal, 1.0, MLocal, 3, reaction,
     * incx, 1.0, velocity_k, incy); */
    for (i = 0; i < 3; i++)
      velocity_k[i] = MLocal[i + 0 * 3] * reaction[0] + qLocal[i] +
                      MLocal[i + 1 * 3] * reaction[1] + +MLocal[i + 2 * 3] * reaction[2];

    ls_iter = 0;
    success = 0;
    rho_k = rho / tau;

    while (!success && (ls_iter < ls_itermax)) {
      rho_k = rho_k * tau;

      reaction[0] = reaction_k[0] - rho_k * velocity_k[0];
      reaction[1] = reaction_k[1] - rho_k * velocity_k[1];
      reaction[2] = reaction_k[2] - rho_k * velocity_k[2];

      positive_cylinder_projection(&reaction[0], 3, R);

      /* /\* velocity <- q  *\/ */
      /* NV_copy(nLocal, qLocal, velocity); */
      /* /\* velocity <- q + M * reaction  *\/ */
      /* cblas_dgemv(CblasColMajor,CblasNoTrans, nLocal, nLocal, 1.0, MLocal, 3, reaction,
       * incx, 1.0, velocity, incy); */

      for (i = 0; i < 3; i++)
        velocity[i] = MLocal[i + 0 * 3] * reaction[0] + qLocal[i] +
                      MLocal[i + 1 * 3] * reaction[1] + +MLocal[i + 2 * 3] * reaction[2];

      a1 = sqrt((velocity_k[0] - velocity[0]) * (velocity_k[0] - velocity[0]) +
                (velocity_k[1] - velocity[1]) * (velocity_k[1] - velocity[1]) +
                (velocity_k[2] - velocity[2]) * (velocity_k[2] - velocity[2]));

      a2 = sqrt((reaction_k[0] - reaction[0]) * (reaction_k[0] - reaction[0]) +
                (reaction_k[1] - reaction[1]) * (reaction_k[1] - reaction[1]) +
                (reaction_k[2] - reaction[2]) * (reaction_k[2] - reaction[2]));

      success = (rho_k * a1 <= L * a2) ? 1 : 0;

      /* printf("rho_k = %12.8e\t", rho_k); */
      /* printf("a1 = %12.8e\t", a1); */
      /* printf("a2 = %12.8e\t", a2); */
      /* printf("norm reaction = %12.8e\t",sqrt(( reaction[0]) * (reaction[0]) + */
      /*           ( reaction[1]) *  reaction[1]) + */
      /*           ( reaction[2]) * ( reaction[2])); */
      /* printf("success = %i\n", success); */

      ls_iter++;
    }
    /* if (verbose>2) */
    /*   printf("--  localiter = %i\t, rho= %.10e\t, error = %.10e \n", localiter, rho,
     * localerror);  */

    /* compute local error */
    localerror = 0.0;
    fc3d_Tresca_unitary_compute_and_add_error(reaction, velocity, R, &localerror, worktmp);

    /*Update rho*/
    if ((rho_k * a1 < Lmin * a2) && (localerror < localerror_k)) {
      rho = rho_k * tauinv;
    } else
      rho = rho_k;

    if (verbose > 1) {
      printf("--  localiter = %i\t, rho= %.10e\t, error = %.10e \n", localiter, rho,
             localerror);
    }
  }
  options->dWork[options->iparam[SICONOS_FRICTION_3D_CURRENT_CONTACT_NUMBER]] = rho;

  if (verbose > 1) {
    printf("--  localiter = %i\t, rho= %.10e\t, error = %.10e \n", localiter, rho, localerror);
  }

  if (localerror > localtolerance) return 1;
  return 0;
}

void fc3d_poc_set_default(SolverOptions* options) {
  options->iparam[SICONOS_FRICTION_3D_CURRENT_CONTACT_NUMBER] =
      0;  // this will be set by external solver
  options->dparam[SICONOS_FRICTION_3D_NSN_RHO] =
      0.;  // Used only for ProjectionOnConeWithRegularization
}

/* ===========================================================================
 * Solver Registration - Local Projection Solvers
 * ===========================================================================
 * These are one-contact solvers used within NSGS (Non-Smooth Gauss-Seidel)
 */

/* Projection on Cone with diagonalization */
static void fc3d_proj_diag_set_default(SolverOptions* options) { /* No specific defaults */ }

static int fc3d_proj_diag_init_wrap(void* problem, SolverOptions* options) {
  (void)problem;
  (void)options;
  return NUMERICS_OK;
}

static int fc3d_proj_diag_solve_wrap(void* problem, double* reaction, double* velocity,
                                     SolverOptions* options) {
  (void)velocity;
  return fc3d_projectionWithDiagonalization_solve((FrictionContactProblem*)problem, reaction,
                                                  options);
}

REGISTER_SOLVER(SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnConeWithDiagonalization,
                "OC_PROJ_DIAG", "Projection on Cone with Diagonalization (local solver)",
                fc3d_proj_diag_init_wrap, fc3d_proj_diag_solve_wrap, NULL, NULL,
                fc3d_proj_diag_set_default, 1000, 1e-14, 1);

/* Projection on Cone */
static void fc3d_proj_cone_set_default(SolverOptions* options) { /* No specific defaults */ }

static int fc3d_proj_cone_init_wrap(void* problem, SolverOptions* options) {
  (void)problem;
  (void)options;
  return NUMERICS_OK;
}

static int fc3d_proj_cone_solve_wrap(void* problem, double* reaction, double* velocity,
                                     SolverOptions* options) {
  (void)velocity;
  return fc3d_projectionOnCone_solve((FrictionContactProblem*)problem, reaction, options);
}

REGISTER_SOLVER(SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnCone, "OC_PROJ",
                "Projection on Cone (local solver)", fc3d_proj_cone_init_wrap,
                fc3d_proj_cone_solve_wrap, NULL, NULL, fc3d_proj_cone_set_default, 1000, 1e-14,
                1);

/* Projection on Cone with Local Iteration */
static void fc3d_proj_li_set_default(SolverOptions* options) { /* No specific defaults */ }

static int fc3d_proj_li_init_wrap(void* problem, SolverOptions* options) {
  (void)problem;
  (void)options;
  /* this initialize is called when the onde contact solver is called directly by the driver */
  fc3d_projectionOnConeWithLocalIteration_initialize(problem, options);
  return NUMERICS_OK;
}

static int fc3d_proj_li_solve_wrap(void* problem, double* reaction, double* velocity,
                                   SolverOptions* options) {
  (void)velocity;
  /* called directly by a driver: the caller reads the residual */
  natural_map_error_request_local_residual(options, 1);
  return fc3d_projectionOnConeWithLocalIteration_solve((FrictionContactProblem*)problem,
                                                       reaction, options);
}

/* Default: at most 2 local iterations. The loop test is the error of the local problem
   (docs/devel/NATURAL_MAP_ERROR.md section 7); solving each contact further does not pay in a
   Gauss-Seidel sweep (NSGS on Capsules, BoxesStack1, KaplasTower, RockPile: with 1000 local
   iterations 3 to 13 times slower, with 2 the fastest on 4 of 6 problems and the only cap that
   solves Capsules-i122-1617). */
REGISTER_SOLVER(SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnConeWithLocalIteration,
                "OC_PROJ_LI", "Projection on Cone with Local Iteration (local solver)",
                fc3d_proj_li_init_wrap, fc3d_proj_li_solve_wrap, NULL, NULL,
                fc3d_proj_li_set_default, 2, 1e-14, 1);

/* Projection on Cylinder */
static void fc3d_proj_cyl_set_default(SolverOptions* options) { /* No specific defaults */ }

static int fc3d_proj_cyl_init_wrap(void* problem, SolverOptions* options) {
  (void)problem;
  (void)options;
  return NUMERICS_OK;
}

static int fc3d_proj_cyl_solve_wrap(void* problem, double* reaction, double* velocity,
                                    SolverOptions* options) {
  (void)velocity;
  return fc3d_projectionOnCylinder_solve((FrictionContactProblem*)problem, reaction, options);
}

REGISTER_SOLVER(SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnCylinder, "OC_CYLINDER",
                "Projection on Cylinder (local solver)", fc3d_proj_cyl_init_wrap,
                fc3d_proj_cyl_solve_wrap, NULL, NULL, fc3d_proj_cyl_set_default, 1000, 1e-14,
                1);

/* Projection on Cylinder with Local Iteration */
static void fc3d_proj_cyl_li_set_default(SolverOptions* options) { /* No specific defaults */ }

static int fc3d_proj_cyl_li_init_wrap(void* problem, SolverOptions* options) {
  (void)problem;
  (void)options;
  return NUMERICS_OK;
}

static int fc3d_proj_cyl_li_solve_wrap(void* problem, double* reaction, double* velocity,
                                       SolverOptions* options) {
  (void)velocity;
  return fc3d_projectionOnCylinderWithLocalIteration_solve((FrictionContactProblem*)problem,
                                                           reaction, options);
}

REGISTER_SOLVER(SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnCylinderWithLocalIteration,
                "OC_CYLINDER_LI", "Projection on Cylinder with Local Iteration (local solver)",
                fc3d_proj_cyl_li_init_wrap, fc3d_proj_cyl_li_solve_wrap, NULL, NULL,
                fc3d_proj_cyl_li_set_default, 1000, 1e-14, 1);
