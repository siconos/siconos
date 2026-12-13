// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "rolling_friction_3d_local_problem_tools.h"

#include "NumericsVector.h"  // for NV_alloc, NV_memcpy...
#ifndef __cplusplus
#include <stdbool.h>  // for false
#endif
#include <stdlib.h>  // for malloc, NULL

#include "NumericsMatrix.h"                 // for NM_create_with_data, Nume...
#include "RollingFrictionContactProblem.h"  // for RollingFrictionContactPro...
#include "SparseBlockMatrix.h"
#include "numerics_errors.h"
#include "numerics_verbose.h"
void rolling_friction_3d_local_problem_compute_q(RollingFrictionContactProblem* problem,
                                                 RollingFrictionContactProblem* localproblem,
                                                 double* reaction, int contact) {
  double* qLocal = localproblem->q;
  int n = 5 * problem->numberOfContacts;

  int in = 5 * contact, it = in + 1, is = it + 1, iv = is + 1, iw = iv + 1;

  /* qLocal computation*/
  qLocal[0] = problem->q[in];
  qLocal[1] = problem->q[it];
  qLocal[2] = problem->q[is];
  qLocal[3] = problem->q[iv];
  qLocal[4] = problem->q[iw];

  // NM_row_prod_no_diag3(n, contact, 3*contact, problem->M, reaction, qLocal, false);
  CHECK_RETURN(NM_row_prod_no_diag((size_t)n, 5, contact, (size_t)(5 * contact), problem->M,
                                   reaction, qLocal, NULL, false) == NUMERICS_OK);
}

void rolling_friction_3d_local_problem_fill_M(RollingFrictionContactProblem* problem,
                                              RollingFrictionContactProblem* localproblem,
                                              int contact) {
  if (problem->M->storageType == NM_SPARSE) {
    localproblem->M->dense = problem->M->sparse_block->block[contact];
  } else
    CHECK_RETURN(NM_extract_diag_block5(problem->M, contact, &localproblem->M->dense) ==
                 NUMERICS_OK);
}

RollingFrictionContactProblem* rolling_friction_3d_local_problem_allocate(
    RollingFrictionContactProblem* problem) {
  /* Connect local solver and local problem*/
  RollingFrictionContactProblem* localproblem = rollingFrictionContactProblem_new();
  localproblem->numberOfContacts = 1;
  localproblem->dimension = 5;
  localproblem->q = NV_alloc(5);
  localproblem->mu = (double*)malloc(sizeof(double));
  localproblem->mu_r = (double*)malloc(sizeof(double));

  if (problem->M->storageType != NM_SPARSE_BLOCK) {
    localproblem->M = NM_create_with_data(NM_DENSE, 5, 5, NV_alloc(25));
  } else /* NM_SPARSE_BLOCK */
  {
    localproblem->M = NM_create_with_data(
        NM_DENSE, 5, 5, NULL); /* V.A. 14/11/2016 What is the interest of this line */
  }

  return localproblem;
}

void rolling_friction_3d_local_problem_free(RollingFrictionContactProblem* localproblem,
                                            RollingFrictionContactProblem* problem) {
  if (problem->M->storageType == NM_SPARSE_BLOCK || problem->M->storageType == NM_SPARSE) {
    /* we release the pointer to avoid deallocation of the diagonal blocks of the original
     * matrix of the problem*/
    localproblem->M->dense = NULL;
  }
  rollingFrictionContactProblem_free(localproblem);
}
