// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include <assert.h>  // for assert
#include <float.h>   // for DBL_EPSILON
#include <math.h>    // for fabs, sqrt, INFINITY
#include <stdio.h>   // for NULL, fprintf, printf, stderr
#include <stdlib.h>  // for free, malloc, calloc

#include "NumericsFwd.h"     // for SolverOptions, LinearCompl...
#include "NumericsMatrix.h"  // for NumericsMatrix, RawNumeric...
#include "NumericsVector.h"
#include "SiconosBlas.h"         // for cblas_dnrm2
#include "SolverOptions.h"       // for SolverOptions, SICONOS_DPA...
#include "SparseBlockMatrix.h"   // for SparseBlockStructuredMatrix
#include "fc2d_Solvers.h"        // for fc2d_nsgs_sbm, fc2d_spa...
#include "fc2d_compute_error.h"  // for fc2d_compute_error
#include "naming_conventions.h"
#include "nsgs_utils.h"
#include "numerics_errors.h"
#include "numerics_verbose.h"
#include "solver_registry.h"

/* #define DEBUG_STDOUT */
/* #define DEBUG_MESSAGES 1 */
#include "siconos_debug.h"  // for DEBUG_BEGIN, DEBUG_END
#ifdef DEBUG_MESSAGES
#include "NumericsVector.h"
#endif

#define SGN(x) ((x) < 0 ? -1 : (x) > 0 ? 1 : 0)

static SparseBlockCoordinateMatrix* fc3d_extract_diagonal_blocks(
    FrictionContactProblem* problem) {
  unsigned int nc = (unsigned int)problem->numberOfContacts;

  SparseBlockCoordinateMatrix* sbcm = SBCM_new();
  sbcm->blocknumber0 = nc;
  sbcm->blocknumber1 = nc;
  unsigned int nbblocks = nc;
  sbcm->nbblocks = nc;
  /* sbcm->row = (unsigned int *)  malloc(sizeof(unsigned int) *   nbblocks); */
  /* sbcm->column = (unsigned int *)  malloc(sizeof(unsigned int) *  nbblocks); */
  /* for(unsigned int i = 0; i < sbcm->nbblocks; ++i) */
  /* { */
  /*   sbcm->row[i] = i; */
  /* } */
  /* for(unsigned int i = 0; i < sbcm->nbblocks; ++i) */
  /* { */
  /*   sbcm->column[i] = i; */
  /* } */
  sbcm->block = (double**)malloc(sizeof(double*) * nbblocks);
  //  sbcm->blocksize0 = (unsigned int *) malloc(sizeof(unsigned int) * nbblocks);
  //  sbcm->blocksize1 = (unsigned int *) malloc(sizeof(unsigned int) * nbblocks);

  for (unsigned int contact = 0; contact < nc; ++contact) {
    //    sbcm->blocksize0[contact]=2;
    //    sbcm->blocksize1[contact]=2;
    if (problem->M->storageType != NM_SPARSE_BLOCK)
      sbcm->block[contact] = (double*)calloc(sizeof(double*), 4);
    CHECK_RETURN(NM_extract_diag_block2(problem->M, (int)contact, &sbcm->block[contact]) ==
                 NUMERICS_OK);
  }

  return sbcm;
}
static SparseBlockCoordinateMatrix* fc3d_free_diagonal_blocks(
    FrictionContactProblem* problem, SparseBlockCoordinateMatrix* sbcm) {
  if (sbcm->row) free(sbcm->row);
  if (sbcm->column) free(sbcm->column);
  for (unsigned int contact = 0; contact < sbcm->nbblocks; ++contact) {
    if (problem->M->storageType != NM_SPARSE_BLOCK) {
      if (sbcm->block[contact]) free(sbcm->block[contact]);
    }
  }
  if (sbcm->blocksize0) free(sbcm->blocksize0);
  if (sbcm->blocksize0) free(sbcm->blocksize0);
  if (sbcm->block) free(sbcm->block);
  free(sbcm);
  return NULL;
}

static void fc2d_nsgs_build_local_problem(int contact, FrictionContactProblem* problem,
                                          SparseBlockCoordinateMatrix* diagonal_blocks,
                                          LinearComplementarityProblem* local_problem,
                                          double* reaction) {
  // NM_extract_diag_block2(problem->M, contact, &local_problem->M->dense);
  local_problem->M->dense = diagonal_blocks->block[contact];

  local_problem->M->size0 = 2;  // Necessary ?
  local_problem->M->size1 = 2;

  local_problem->q[0] = problem->q[contact * 2];
  local_problem->q[1] = problem->q[contact * 2 + 1];
  CHECK_RETURN(NM_row_prod_no_diag2((size_t)(2 * problem->numberOfContacts), contact,
                                    (size_t)(2 * contact), problem->M, reaction,
                                    local_problem->q, false) == NUMERICS_OK);

  DEBUG_EXPR(NM_display(local_problem->M););
  DEBUG_EXPR(NV_display(local_problem->q, 2););
}
static void shuffle(unsigned int size, unsigned int* randnum)  // size is the given range
{
  unsigned int swap, randindex;
  for (unsigned i = 0; i < size; ++i) {
    swap = randnum[i];
    randindex = (unsigned int)rand() % size;
    randnum[i] = randnum[randindex];
    randnum[randindex] = swap;
  }
}

static double light_error_squared(double localreaction[2], double* oldreaction) {
  return nsgs_light_error_squared(localreaction, oldreaction, 2);
}
static double squared_norm(double localreaction[2]) {
  return nsgs_squared_norm(localreaction, 2);
}

static inline void accumulate_light_error_sum(double* light_error_sum, double localreaction[2],
                                              double* oldreaction) {
  double x0 = oldreaction[0] - localreaction[0];
  double x1 = oldreaction[1] - localreaction[1];
  *light_error_sum += x0 * x0 + x1 * x1;
}
static double calculate_light_error(double light_error_sum, unsigned int nc, double* reaction,
                                    double* norm_r) {
  double error = sqrt(light_error_sum);
  *norm_r = cblas_dnrm2((blasint)(nc * 2), reaction, 1);
  if (fabs(*norm_r) > DBL_EPSILON) error /= (*norm_r);
  return error;
}
static int determine_convergence(double error, double tolerance, unsigned int iter,
                                 SolverOptions* options) {
  int has_not_converged = 1;
  if (error < tolerance) {
    has_not_converged = 0;
    numerics_printf(
        "-- FC2D - NSGS - Iteration %i "
        "Residual = %14.7e < %7.3e\n",
        iter, error, tolerance);
  } else {
    numerics_printf(
        "-- FC2D - NSGS - Iteration %i "
        "Residual = %14.7e > %7.3e\n",
        iter, error, tolerance);
  }
  return has_not_converged;
}

static double calculate_full_error_final(FrictionContactProblem* problem,
                                         SolverOptions* options, double* reaction,
                                         double* velocity, double tolerance, double norm_q) {
  double absolute_error;
  /* (*computeError)(problem, reaction , velocity, tolerance, */
  /*                 options, norm_q, &absolute_error); */

  fc2d_compute_error(problem, reaction, velocity, tolerance, options, &absolute_error);

  if (verbose > 0) {
    if (absolute_error > SOLVER_TOL(options)) {
      numerics_printf(
          "-- FC2D - NSGS - Warning absolute "
          "Residual = %14.7e is larger than required precision = %14.7e",
          absolute_error, SOLVER_TOL(options));
    } else {
      numerics_printf(
          "-- FC2D - NSGS - absolute "
          "Residual = %14.7e is smaller than required precision = %14.7e",
          absolute_error, SOLVER_TOL(options));
    }
  }
  return absolute_error;
}

static int determine_convergence_with_full_final(FrictionContactProblem* problem,
                                                 SolverOptions* options, double* reaction,
                                                 double* velocity, double* tolerance,
                                                 double norm_q, double error,
                                                 unsigned int iter) {
  int has_not_converged = 1;
  if (error < *tolerance) {
    has_not_converged = 0;
    numerics_printf(
        "-- FC2D - NSGS - Iteration %i "
        "Residual = %14.7e < %7.3e",
        iter, error, *tolerance);

    double absolute_error = calculate_full_error_final(problem, options, reaction, velocity,
                                                       SOLVER_TOL(options), norm_q);
    if (absolute_error > SOLVER_TOL(options)) {
      *tolerance = error / absolute_error * SOLVER_TOL(options);
      assert(*tolerance > 0.0 && "tolerance has to be positive");
      numerics_printf(
          "------- FC2D - NSGS - We modify the required incremental precision to reach "
          "accuracy to %e",
          *tolerance);

      has_not_converged = 1;
    } else {
      numerics_printf(
          "------- FC2D - NSGS - The incremental precision is sufficient to reach accuracy "
          "to %e",
          *tolerance);
    }

  } else {
    numerics_printf(
        "--------------- FC2D - NSGS - Iteration %i "
        "Residual = %14.7e > %7.3e",
        iter, error, *tolerance);
  }
  return has_not_converged;
}
static double* fc2d_nsgs_compute_local_problem_determinant(
    SparseBlockCoordinateMatrix* diagonal_blocks) {
  double* diagonal_block_determinant =
      (double*)calloc(sizeof(double), diagonal_blocks->blocknumber0);
  for (unsigned int contact = 0; contact < diagonal_blocks->blocknumber0; ++contact) {
    double* block = diagonal_blocks->block[contact];
    diagonal_block_determinant[contact] = block[0] * block[3] - block[1] * block[2];
    if (diagonal_block_determinant[contact] < DBL_EPSILON) {
      numerics_warning("fc2d_nsgs_compute_local_problem_determinant",
                       "null determinant for block %i : %e", contact,
                       diagonal_block_determinant[contact]);

      free(diagonal_block_determinant);
      return NULL;
    }
  }
  return diagonal_block_determinant;
}

void fc2d_nsgs_local_solve(double* W, double D, double* q, double mu, double* P) {
  /* | Wnn Wnt |
     | Wtn Wtt | */

#define Wnn W[0]
#define Wtn W[1]
#define Wnt W[2]
#define Wtt W[3]

  if (q[0] > 0) {
    P[0] = 0;
    P[1] = 0;
  } else {
    /* solve WP + q = 0  */

    P[0] = -(Wtt * q[0] - Wnt * q[1]) / D;
    P[1] = -(-Wtn * q[0] + Wnn * q[1]) / D;

    double muPn = mu * P[0];

    if (fabs(P[1]) > muPn)
    /* outside cone */
    {
      if (P[1] + muPn < 0) {
        P[0] = -q[0] / (Wnn - mu * Wnt);
        P[1] = -mu * P[0];
      } else {
        P[0] = -q[0] / (Wnn + mu * Wnt);
        P[1] = mu * P[0];
      }
    }
  }
#undef Wnn
#undef Wnt
#undef Wtn
#undef Wtt
}
static unsigned int* f2d_nsgs_allocate_freezing_contacts(FrictionContactProblem* problem,
                                                         SolverOptions* options) {
  unsigned int* fcontacts = 0;
  unsigned int nc = (unsigned int)problem->numberOfContacts;
  if (options->iparam[SICONOS_FRICTION_3D_NSGS_FREEZING_CONTACT] > 0) {
    fcontacts = (unsigned int*)malloc(nc * sizeof(unsigned int));
    for (unsigned int i = 0; i < nc; ++i) {
      fcontacts[i] = 0;
    }
  }
  return fcontacts;
}

void fc2d_nsgs(FrictionContactProblem* problem, double* reaction, double* velocity, int* info,
               SolverOptions* options) {
  /* Notes:
     - we suppose that the trivial solution case has been checked before,
     and that all inputs differs from NULL since this function is
     supposed to be called from lcp_driver_global().
  */
  /* verbose=1; */
  /* Global Solver parameters*/
  int* iparam = options->iparam;
  int itermax = SOLVER_MAX_ITER(options);
  double tolerance = SOLVER_TOL(options);

  unsigned int nc = (unsigned int)problem->numberOfContacts;
  double norm_q = cblas_dnrm2((blasint)(nc * 2), problem->q, 1);
  double norm_r[] = {INFINITY};

  /* Local problem initialization */
  LinearComplementarityProblem* local_problem =
      (LinearComplementarityProblem*)malloc(sizeof(*local_problem));

  SparseBlockCoordinateMatrix* diagonal_blocks = fc3d_extract_diagonal_blocks(problem);

  double* diagonal_block_determinant =
      fc2d_nsgs_compute_local_problem_determinant(diagonal_blocks);
  /* verbose if problem */
  if (!diagonal_block_determinant) {
    /* Number of GS iterations */
    SOLVER_ITER_DONE(options) = 0;
    SOLVER_RESIDUAL(options) = INFINITY;
    numerics_warning("fc2d_nsgs",
                     "-- FC2D - NSGS - error: determinant diagonal block in W is zero \n");
    *info = 1;
    diagonal_blocks = fc3d_free_diagonal_blocks(problem, diagonal_blocks);
    free(diagonal_block_determinant);
    free(local_problem->q);
    free(local_problem->M);
    free(local_problem);
    return;
  }

  local_problem->M = NM_new();
  local_problem->M->storageType = NM_DENSE;
  local_problem->M->size0 = 2;
  local_problem->M->size1 = 2;

  local_problem->q = (double*)malloc(2 * sizeof(double));

  double localreaction[2];

  /*****  Gauss-Seidel iterations *****/
  int iter = 0;            /* Current iteration number */
  double error = INFINITY; /* Current error */
  int has_not_converged = 1;

  unsigned int* freeze_contacts = NULL;
  if (iparam[SICONOS_FRICTION_3D_NSGS_FREEZING_CONTACT] > 0) {
    freeze_contacts = f2d_nsgs_allocate_freezing_contacts(problem, options);
    double* light_error_2 = calloc(nc, sizeof(double));
    while ((iter < itermax) && has_not_converged) {
      ++iter;

      double light_error_sum = 0.0;
      /* Loop over the rows of blocks in blmat */
      /* contact: current row (of blocks) number */
      unsigned int number_of_freezed_contact = 0;
      double tmp_criteria1 = tolerance * tolerance / (nc * nc * 1000);
      double tmp_criteria2 = *norm_r * *norm_r / (nc * nc * 1000);

      if (iparam[SICONOS_FRICTION_3D_NSGS_FREEZING_CONTACT] > 0) {
        for (unsigned int i = 0; i < nc; ++i) {
          if (freeze_contacts[i] > 0) number_of_freezed_contact++;
        }
        if (number_of_freezed_contact >= nc - 1) {
          numerics_printf_verbose(1, "number of freezed contact is too large : %i\n",
                                  number_of_freezed_contact);
          for (unsigned int c = 0; c < nc; ++c) freeze_contacts[c] = 0;
        }
      }
      for (unsigned int pos = 0, contact = 0; contact < nc; ++contact, ++pos, ++pos) {
        if (freeze_contacts[contact] > 0) {
          /* we skip freeze contacts */
          freeze_contacts[contact] -= 1;
          light_error_sum += light_error_2[contact];
          continue;
        }

        /* store  old reaction */
        localreaction[0] = reaction[pos];
        localreaction[1] = reaction[pos + 1];

        /* Local problem formalization */
        fc2d_nsgs_build_local_problem((int)contact, problem, diagonal_blocks, local_problem,
                                      reaction);

        /* Solve local problem */
        fc2d_nsgs_local_solve(local_problem->M->dense, diagonal_block_determinant[contact],
                              local_problem->q, problem->mu[contact], localreaction);

        light_error_2[contact] = light_error_squared(localreaction, &reaction[pos]);
        light_error_sum += light_error_2[contact];
        int relative_convergence_criteria =
            light_error_2[contact] <= tmp_criteria1 * squared_norm(localreaction);
        int small_reaction_criteria = squared_norm(localreaction) <= tmp_criteria2;
        if ((relative_convergence_criteria || small_reaction_criteria) && iter >= 10) {
          /* we  freeze the contact for n iterations*/
          freeze_contacts[contact] =
              (unsigned int)iparam[SICONOS_FRICTION_3D_NSGS_FREEZING_CONTACT];
          DEBUG_EXPR(
              NV_display(localreaction, 2); NV_display(&reaction[pos], 2);
              printf("light_error_2 = %e\n", light_error_2[contact]);
              printf("tmp_criteria1 = %e\n", tmp_criteria1);
              printf("tmp_criteria2 = %e\n", tmp_criteria2);
              printf("first criteria relative_convergence_criteria : light_error_2 <= "
                     "tmp_criteria1 * squared_norm_localreaction ==> %e <= %e, bool =%i\n",
                     light_error_2[contact],
                     tmp_criteria1 * light_error_squared(localreaction, &reaction[pos]),
                     relative_convergence_criteria);
              printf("second criteria :  squared_norm_localreaction <= tmp_criteria2 ==> %e "
                     "<= %e, bool =%i \n",
                     light_error_squared(localreaction, &reaction[pos]), tmp_criteria2,
                     small_reaction_criteria);
              printf("Contact % i is freezed for %i steps\n", contact,
                     options->iparam[SICONOS_FRICTION_3D_NSGS_FREEZING_CONTACT]););
        }
        /* reaction update */
        reaction[pos] = localreaction[0];
        reaction[pos + 1] = localreaction[1];

      }  // end for loop

      DEBUG_EXPR(int frozen_contact = 0;
                 for (unsigned int ii = 0; ii < nc; ++ii) if (freeze_contacts[ii] > 0)
                     frozen_contact++;
                 numerics_printf_verbose(1, "number of frozen contacts %i at iter : %i",
                                         frozen_contact, iter););

      /* error evaluation */
      if (iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
          SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT) {
        error = calculate_light_error(light_error_sum, nc, reaction, norm_r);
        has_not_converged =
            determine_convergence(error, tolerance, (unsigned int)iter, options);
      } else if (iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
                 SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT_WITH_FULL_FINAL) {
        error = calculate_light_error(light_error_sum, nc, reaction, norm_r);
        has_not_converged = determine_convergence_with_full_final(problem, options, reaction,
                                                                  velocity, &tolerance, norm_q,
                                                                  error, (unsigned int)iter);
      }

    }  // end while loop
    free(light_error_2);
  } else {
#ifdef NSGS_FC2D_BATCHED_PASSES
    double* local_solutions = calloc(nc * 2, sizeof(double));
    double* reaction_old = calloc(nc * 2, sizeof(double));

    while ((iter < itermax) && has_not_converged) {
      ++iter;
      double light_error_sum = 0.0;

      memcpy(reaction_old, reaction, nc * 2 * sizeof(double));

      /* Pass 1: local solve and accept (GS update). */
      for (unsigned int pos = 0, contact = 0; contact < nc; ++contact, ++pos, ++pos) {
        /* store old reaction */
        localreaction[0] = reaction[pos];
        localreaction[1] = reaction[pos + 1];

        /* Local problem formalization */
        fc2d_nsgs_build_local_problem(contact, problem, diagonal_blocks, local_problem,
                                      reaction);

        /* Solve local problem */
        fc2d_nsgs_local_solve(local_problem->M->dense, diagonal_block_determinant[contact],
                              local_problem->q, problem->mu[contact], localreaction);

        local_solutions[pos] = localreaction[0];
        local_solutions[pos + 1] = localreaction[1];

        reaction[pos] = localreaction[0];
        reaction[pos + 1] = localreaction[1];
      }

      /* Pass 2: error evaluation over contiguous buffers. */
      if (iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
              SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT ||
          iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
              SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT_WITH_FULL_FINAL) {
        for (unsigned int pos = 0, contact = 0; contact < nc; ++contact, ++pos, ++pos) {
          light_error_sum += light_error_squared(&local_solutions[pos], &reaction_old[pos]);
        }
      }

      /* error evaluation */
      if (iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
          SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT) {
        error = calculate_light_error(light_error_sum, nc, reaction, norm_r);
        has_not_converged = determine_convergence(error, tolerance, iter, options);
      } else if (iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
                 SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT_WITH_FULL_FINAL) {
        error = calculate_light_error(light_error_sum, nc, reaction, norm_r);
        has_not_converged = determine_convergence_with_full_final(
            problem, options, reaction, velocity, &tolerance, norm_q, error, iter);
      }
    }  // end while loop

    free(local_solutions);
    free(reaction_old);
#else
    while ((iter < itermax) && has_not_converged) {
      ++iter;
      double light_error_sum = 0.0;
      /* Loop over the rows of blocks in blmat */
      for (unsigned int pos = 0, contact = 0; contact < nc; ++contact, ++pos, ++pos) {
        /* store  old reaction */
        localreaction[0] = reaction[pos];
        localreaction[1] = reaction[pos + 1];

        /* Local problem formalization */
        fc2d_nsgs_build_local_problem((int)contact, problem, diagonal_blocks, local_problem,
                                      reaction);

        /* Solve local problem */
        fc2d_nsgs_local_solve(local_problem->M->dense, diagonal_block_determinant[contact],
                              local_problem->q, problem->mu[contact], localreaction);

        if (iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
                SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT ||
            iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
                SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT_WITH_FULL_FINAL)
          accumulate_light_error_sum(&light_error_sum, localreaction, &reaction[pos]);

        reaction[pos] = localreaction[0];
        reaction[pos + 1] = localreaction[1];

      }  // end for loop

      /*  error evaluation */
      if (iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
          SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT) {
        error = calculate_light_error(light_error_sum, nc, reaction, norm_r);
        has_not_converged =
            determine_convergence(error, tolerance, (unsigned int)iter, options);
      } else if (iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
                 SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT_WITH_FULL_FINAL) {
        error = calculate_light_error(light_error_sum, nc, reaction, norm_r);
        has_not_converged = determine_convergence_with_full_final(problem, options, reaction,
                                                                  velocity, &tolerance, norm_q,
                                                                  error, (unsigned int)iter);
      }
    }  // end while loop
#endif
  }
  /* Full criterium */
  if (iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
      SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT_WITH_FULL_FINAL) {
    error =
        calculate_full_error_final(problem, options, reaction, velocity, tolerance, norm_q);

    has_not_converged =
        determine_convergence(error, SOLVER_TOL(options), (unsigned int)iter, options);
  }

  // numerics_printf("Siconos Numerics : problem size=%d, nb iterations=%d, error=%g\n",
  //          blmat->blocknumber0,
  //          iter,
  //          error);

  *info = has_not_converged;

  /* Number of GS iterations */
  SOLVER_ITER_DONE(options) = iter;

  /* Resulting error */
  SOLVER_RESIDUAL(options) = error;

  if (freeze_contacts) free(freeze_contacts);
  diagonal_blocks = fc3d_free_diagonal_blocks(problem, diagonal_blocks);
  free(diagonal_block_determinant);
  free(local_problem->q);
  free(local_problem->M);
  free(local_problem);
}

void fc2d_nsgs_dense(FrictionContactProblem* problem, double* reaction, double* velocity,
                     int* info, SolverOptions* options) {
  int nc = problem->numberOfContacts;
  double* vec = problem->M->dense;
  double* q = problem->q;
  double* mu = problem->mu;

  int i, j, k, kk, iter;
  int n = 2 * nc;
  int it_end = 0;
  int incx, incy;

  double alpha, beta;
  double *y, res = INFINITY;
  double normr, avn, avt, det, gplus, gmoins;
  double apn, apt, zn, zt, den1, num1;
  double alm1;
  double aln1;
  int pivot;
  double factor1;
  unsigned int* randomContactList;

  int maxit = SOLVER_MAX_ITER(options);
  double errmax = SOLVER_TOL(options);
  SOLVER_ITER_DONE(options) = 0;
  SOLVER_RESIDUAL(options) = 0.0;

  iter = 0;

  y = (double*)malloc((size_t)n * sizeof(double));

  randomContactList = (unsigned int*)malloc((size_t)nc * sizeof(int));

  for (i = 0; i < nc; i++) {
    randomContactList[i] = (unsigned int)i;
  }

  for (i = 0; i < n; i++) {
    reaction[i] = 0.0;
    velocity[i] = 0.0;
  }

  normr = 1.;

  while ((iter < maxit) && (normr > errmax)) {
    iter = iter + 1;

    if (options->iparam[SICONOS_IPARAM_NSGS_SHUFFLE] > 0) {
      shuffle((unsigned int)nc, randomContactList);
    }

    /*         Loop over contacts                */

    for (kk = 0; kk < nc; kk++) {
      i = (int)randomContactList[kk];

      avn = 0.;
      avt = 0.;
      apn = 0.;
      apt = 0.;

      for (j = 0; j <= 2 * i - 1; j++) {
        avn = avn + vec[j * n + 2 * i] * reaction[j];
        avt = avt + vec[j * n + 2 * i + 1] * reaction[j];
      }

      for (k = 2 * i + 2; k < n; k++) {
        apn = apn + vec[k * n + 2 * i] * reaction[k];
        apt = apt + vec[k * n + 2 * i + 1] * reaction[k];
      }

      zn = -q[2 * i] - avn - apn;
      zt = -q[2 * i + 1] - avt - apt;

      if (-zn >= 0.0) {
        reaction[2 * i] = 0.0;      // PN
        velocity[2 * i] = -zn;      // UN
        reaction[2 * i + 1] = 0.0;  // PT
        velocity[2 * i + 1] = -zt;  // UT

      } else {
        velocity[2 * i] = 0.0;
        velocity[2 * i + 1] = 0.0;

        det = vec[2 * i + 2 * i * n] * vec[(2 * i + 1) + (2 * i + 1) * n] -
              vec[(2 * i + 1) + (2 * i) * n] * vec[(2 * i) + (2 * i + 1) * n];

        if (fabs(det) < 100 * DBL_EPSILON) {
          if (verbose > 0) {
            printf(
                "--------------- FC2D - NSGS -  Warning small denominator : %g . use of "
                "partial pivoting\n",
                fabs(det));
          }
          /* free(y); */
          /* free(randomContactList); */
          /* *info = 2; */
          /* return; */

          alm1 = fabs(vec[2 * i + (2 * i) * n]);
          aln1 = fabs(vec[(2 * i + 1) + n * (2 * i)]);
          pivot = alm1 >= aln1 ? 0 : 1;
          switch (pivot) {
            case 0:
              if (alm1 < DBL_EPSILON) {
                *info = 1;
                return;
              }
              factor1 = vec[(2 * i + 1) + n * (2 * i)] / vec[2 * i + (2 * i) * n];
              reaction[2 * i + 1] =
                  (zt - factor1 * zn) / (vec[(2 * i + 1) + n * (2 * i + 1)] -
                                         factor1 * vec[2 * i + (2 * i + 1) * n]);
              reaction[2 * i] = (zn - vec[2 * i + (2 * i + 1) * n] * reaction[2 * i + 1]) /
                                vec[2 * i + (2 * i) * n];
              break;
            case 1:
              if (aln1 < DBL_EPSILON) {
                *info = 1;
                return;
              }
              factor1 = vec[2 * i + (2 * i) * n] / vec[(2 * i + 1) + n * (2 * i)];
              reaction[2 * i + 1] =
                  (zn - factor1 * zt) / (vec[2 * i + (2 * i + 1) * n] -
                                         factor1 * vec[(2 * i + 1) + n * (2 * i + 1)]);
              reaction[2 * i] =
                  (zt - vec[(2 * i + 1) + n * (2 * i + 1)] * reaction[2 * i + 1]) /
                  vec[(2 * i + 1) + n * (2 * i)];
              break;
            default:
              exit(EXIT_FAILURE);
          }
          DEBUG_PRINTF("contact %i , reaction[2 * i] = %g, reaction[2 * i + 1] = % g \n", i,
                       reaction[2 * i], reaction[2 * i + 1]);

        } else {
          reaction[2 * i] =
              (zn * vec[(2 * i + 1) + n * (2 * i + 1)] - zt * vec[2 * i + (2 * i + 1) * n]) /
              det;
          reaction[2 * i + 1] =
              (-zn * vec[(2 * i + 1) + n * (2 * i)] + zt * vec[2 * i + (2 * i) * n]) / det;
          DEBUG_PRINTF("contact %i , reaction[2 * i] = %g, reaction[2 * i + 1] = % g \n", i,
                       reaction[2 * i], reaction[2 * i + 1]);
        }

        if ((reaction[2 * i] >= 0.0) &&
            ((fabs(reaction[2 * i + 1]) - mu[i] * reaction[2 * i]) <= 0.0)) {
          DEBUG_PRINTF("--------------- FC2D - NSGS - contact %i, Stick status \n", i);
        } else {
          velocity[2 * i] = 0.0;

          gplus = vec[2 * i + 2 * i * n] + mu[i] * vec[(2 * i) + (2 * i + 1) * n];

          if (fabs(gplus) < 1e-12) {
            if (verbose > 0)
              printf(
                  "--------------- FC2D - NSGS -  Warning small denominator (gplus) : %g \n",
                  fabs(gplus));

            free(y);
            free(randomContactList);

            *info = 2;
            return;

          } else {
            velocity[2 * i + 1] =
                -zt + (zn / gplus) * (vec[2 * i + (2 * i + 1) * n] +
                                      mu[i] * vec[(2 * i + 1) + (2 * i + 1) * n]);

            reaction[2 * i] = zn / gplus;
            reaction[2 * i + 1] = mu[i] * reaction[2 * i];
          }

          if ((reaction[2 * i] >= 0.0) && (velocity[2 * i + 1] <= 0.0)) {
            /*    printf("Slip+ status\n");*/

          } else {
            velocity[2 * i] = 0.0;

            gmoins = vec[2 * i + 2 * i * n] - mu[i] * vec[(2 * i) + (2 * i + 1) * n];

            if (fabs(gmoins) < 1e-12) {
              if (verbose > 0)
                printf(
                    "--------------- FC2D - NSGS -  Warning small denominator (gmoins) : %g "
                    "\n",
                    fabs(gmoins));

              free(y);
              free(randomContactList);

              *info = 2;
              return;

            } else {
              velocity[2 * i + 1] =
                  -zt + (zn / gmoins) * (vec[2 * i + (2 * i + 1) * n] -
                                         mu[i] * vec[(2 * i + 1) + (2 * i + 1) * n]);

              reaction[2 * i] = zn / gmoins;
              reaction[2 * i + 1] = -mu[i] * reaction[2 * i];
            }

            /* printf("Slip- status\n");*/
          }
        }
      }
    }

    /*          Convergence criterium           */

    incx = 1;
    incy = 1;

    cblas_dcopy(n, q, incx, y, incy);

    alpha = 1.;
    beta = 1.;
    cblas_dgemv(CblasColMajor, CblasNoTrans, n, n, alpha, vec, n, reaction, incx, beta, y,
                incy);

    alpha = -1.;
    cblas_daxpy(n, alpha, velocity, incx, y, incy);

    num1 = cblas_ddot(n, y, incx, y, incy);
    den1 = cblas_ddot(n, q, incx, q, incy);

    normr = sqrt(num1 / den1);

    it_end = iter;
    res = normr;
    if (verbose > 0)
      printf(
          "--------------- FC2D - NSGS - Iteration %i "
          "Residual = %14.7e < %7.3e\n",
          iter, res, errmax);
  }

  SOLVER_ITER_DONE(options) = it_end;
  SOLVER_RESIDUAL(options) = res;

  if (normr > errmax) {
    if (verbose > 0)
      printf(
          "--------------- FC2D - NSGS - No convergence after %i iterations"
          " residual = %14.7e < %7.3e\n",
          iter, res, errmax);

    *info = 1;
  } else {
    if (verbose > 0)
      printf(
          "--------------- FC2D - NSGS - Convergence after %i iterations"
          " residual = %14.7e < %7.3e\n",
          iter, res, errmax);

    *info = 0;
  }

  free(y);
  free(randomContactList);
}

void fc2d_nsgs_set_default(SolverOptions* options) {
  options->iparam[SICONOS_IPARAM_NSGS_SHUFFLE] = 0;
  options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] =
      SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT_WITH_FULL_FINAL;
  //  useful only for the sparse nsgs case.
}

/* ===========================================================================
 * Solver Registration
 * ===========================================================================
 * This registers SICONOS_FRICTION_2D_NSGS in the global solver registry, enabling:
 * - Dynamic solver lookup by ID
 * - Runtime solver introspection
 * - Elimination of giant switch statements in drivers
 */

static int fc2d_nsgs_init_wrap(void* problem, SolverOptions* options) {
  /* fc2d_nsgs_set_default already called by solver_options_create: calling it again here, at
   * each driver call, reset the options set by the user */
  (void)problem;
  (void)options;
  return NUMERICS_OK;
}

static int fc2d_nsgs_solve_wrap(void* problem, double* reaction, double* velocity,
                                SolverOptions* options) {
  int info = NUMERICS_OK;
  fc2d_nsgs((FrictionContactProblem*)problem, reaction, velocity, &info, options);
  return info;
}

static void fc2d_nsgs_free_wrap(void* problem, SolverOptions* options) {
  /* Cleanup if needed */
  (void)problem;
  (void)options;
}

REGISTER_SOLVER(SICONOS_FRICTION_2D_NSGS, "FC2D_NSGS",
                "Non-smooth Gauss-Seidel for 2D Friction Contact", fc2d_nsgs_init_wrap,
                fc2d_nsgs_solve_wrap, fc2d_nsgs_free_wrap, NULL, /* error function */
                fc2d_nsgs_set_default,                           /* set_default */
                1000,                                            /* default_max_iter */
                1e-4,                                            /* default_tol */
                0);                                              /* is_local_solver */
