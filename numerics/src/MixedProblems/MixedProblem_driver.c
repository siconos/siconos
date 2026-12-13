// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*!\file MixedProblem_driver.c
 * \brief Driver of the mixed problems (mixedProblem_driver, declared in NonSmoothDrivers.h
 * and MixedProblem.h), as the drivers of the other formulations (fc3d_driver.c,
 * plasticity_2d_driver.c). Done once per call, for all the solvers: change of variables of
 * the plasticity blocks in Cartesian coordinates / plane stress
 * (MixedProblem_change_of_variables.c), cache of the rho of the error, extraction of the
 * diagonal blocks of the elements of a NM_SPARSE M; then SICONOS_MIXED_NSGS or
 * SICONOS_MIXED_NSN.
 */

#include <stdlib.h>

#include "MixedProblem.h"
#include "MixedProblem_nsgs.h"
#include "MixedProblem_nsn.h"
#include "MixedProblems_options.h"
#include "NonSmoothDrivers.h"
#include "NumericsSparseMatrix.h"  // for NSM_extract_block
#include "NumericsVector.h"        // for NV_alloc, NV_memcpy...
#include "SolverOptions.h"
#include "SparseBlockMatrix.h"  // for SBM_new, SBM_free
#include "natural_map_error.h"  // for natural_map_error_cache_begin
#include "numerics_errors.h"
#include "numerics_verbose.h"

static int mixedProblem_driver_body(MixedProblem* problem, double* z, double* w,
                                    SolverOptions* options) {
  if (problem == NULL || z == NULL || w == NULL || options == NULL) {
    return numerics_error("mixedProblem_driver", "NULL pointer argument");
  }

  int info = NUMERICS_OK;

  /* Cartesian stress coordinates, plane stress Von Mises: change of variables once */
  if (mixedProblem_has_change_of_variables(problem))
    return mixedProblem_driver_change_of_variables(problem, z, w, options);

  /* NM_SPARSE M: the diagonal blocks of the elements are extracted once in M->sparse_block
   * (as the FrictionContact and Plasticity NSGS), read without copy by
   * mixedProblem_extract_diag_block (local problems of the NSGS, rho of the NSN); the former
   * M->sparse_block is restored at the end */
  SparseBlockStructuredMatrix* diagonal = mixedProblem_extract_diagonal_blocks(problem);
  SparseBlockStructuredMatrix* former = problem->M->sparse_block;
  if (diagonal) problem->M->sparse_block = diagonal;

  /* Initialize based on solver ID */
  switch (options->solverId) {
    case SICONOS_MIXED_NSGS:
      mixedProblem_NSGS_init(problem, options);
      if (options->solverData == NULL) {
        info = NUMERICS_ERR_MEMORY;
        break;
      }
      mixedProblem_NSGS(problem, z, w, &info, options);
      mixedProblem_NSGS_free(problem, options);
      break;

    case SICONOS_MIXED_NSN:
      mixedProblem_NSN(problem, z, w, &info, options);
      break;

    default: {
      int err = numerics_error("mixedProblem_driver", "Unknown solver ID");
      (void)err;
    }
      info = NUMERICS_ERR_INVALID_SOLVER;
  }

  if (diagonal) {
    SBM_free(diagonal, SBM_FREE_ALL);
    problem->M->sparse_block = former;
  }
  return info;
}

/* The driver call opens the cache of the error (rho computed once per solve, see
 * natural_map_error_cache_begin). */
int mixedProblem_driver(MixedProblem* problem, double* z, double* w, SolverOptions* options) {
  natural_map_error_cache_begin(options);
  int info = mixedProblem_driver_body(problem, z, w, options);
  natural_map_error_cache_end(options);
  return info;
}

SparseBlockStructuredMatrix* mixedProblem_extract_diagonal_blocks(MixedProblem* problem) {
  NumericsMatrix* M = problem->M;
  if (!M || M->storageType != NM_SPARSE) return NULL;
  int ne = 0;
  for (int b = 0; b < problem->num_blocks; b++) {
    /* the elements must tile the rows of M in order */
    if (problem->blocks[b].start_index !=
        (b == 0 ? 0
                : problem->blocks[b - 1].start_index +
                      problem->blocks[b - 1].dimension * problem->blocks[b - 1].num_elements))
      return NULL;
    ne += problem->blocks[b].num_elements;
  }
  if (ne == 0) return NULL;
  SparseBlockStructuredMatrix* D = SBM_new();
  D->nbblocks = (size_t)ne;
  D->blocknumber0 = D->blocknumber1 = (size_t)ne;
  D->blocksize0 = (size_t*)malloc((size_t)ne * sizeof(size_t));
  D->blocksize1 = D->blocksize0; /* square blocks (freed once by SBM_free) */
  D->filled1 = (size_t)ne + 1;
  D->filled2 = (size_t)ne;
  D->index1_data = (size_t*)malloc(((size_t)ne + 1) * sizeof(size_t));
  D->index2_data = (size_t*)malloc((size_t)ne * sizeof(size_t));
  D->diagonal_blocks = (size_t*)malloc((size_t)ne * sizeof(size_t));
  D->block = (double**)malloc((size_t)ne * sizeof(double*));
  for (int b = 0, e = 0; b < problem->num_blocks; b++) {
    const MixedProblemBlock* block = &problem->blocks[b];
    const int d = block->dimension;
    for (int k = 0; k < block->num_elements; k++, e++) {
      const size_t row = (size_t)(block->start_index + k * d);
      D->blocksize0[e] = row + (size_t)d;
      D->index1_data[e] = (size_t)e;
      D->index2_data[e] = (size_t)e;
      D->diagonal_blocks[e] = (size_t)e;
      D->block[e] = NV_alloc(d * d);
      NSM_extract_block(M, D->block[e], row, row, (size_t)d, (size_t)d);
    }
  }
  D->index1_data[ne] = (size_t)ne;
  return D;
}
