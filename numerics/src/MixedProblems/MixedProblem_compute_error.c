// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*!\file MixedProblem_compute_error.c
 * \brief Error of a MixedProblem (see MixedProblem_compute_error.h).
 */

#include "MixedProblem_compute_error.h"

#include <assert.h>
#include <math.h>
#include <stdlib.h>

#include "MixedProblem.h"
#include "NumericsMatrix.h"
#include "NumericsVector.h"  // for NV_alloc, NV_memcpy...
#include "SiconosBlas.h"
#include "convex_set.h"                         // for ConvexSet
#include "fc2d_compute_error.h"                 // for fc2d_compute_modified_local_velocity
#include "fc3d_compute_error.h"                 // for fc3d_compute_modified_local_velocity
#include "natural_map_error.h"                  // for natural_map_error_add
#include "numerics_verbose.h"                   // for numerics_error
#include "plasticity_2d_compute_error.h"        // for plasticity_2d_DruckerPrager_...
#include "plasticity_2d_stress_coordinates.h"   // for plasticity_2d_block_map
#include "rolling_friction_2d_compute_error.h"  // for rolling_friction_2d_...
#include "rolling_friction_3d_compute_error.h"  // for rolling_friction_3d_...

/* rho_e of the error, one per element (blocks = elements, in order, first rows in index):
 * 1/||M_ee||_F (cached in options->errorData, natural_map_error_rho_cached), and
 * 1/||T^T M_ee T||_F on the blocks with a change of variables (the diagonal block in the
 * variables of the solvers, as plasticity_2d_compute_error_rho; not cached). Returns NULL for
 * rho = 1. */
static const double* mixedProblem_compute_error_rho(MixedProblem* problem,
                                                    SolverOptions* options, int rho_mode,
                                                    int change, int nelements,
                                                    const unsigned int* index,
                                                    double* rho_all) {
  if (rho_mode == NATURAL_MAP_ERROR_RHO_ONE || nelements == 0) return NULL;
  if (!change)
    return natural_map_error_rho_cached(options, problem->M, nelements, 0, index, rho_mode,
                                        rho_all);
  natural_map_error_rho(problem->M, nelements, 0, index, NATURAL_MAP_ERROR_RHO_BLOCK, rho_all);
  for (int b = 0, elem = 0; b < problem->num_blocks; b++) {
    const MixedProblemBlock* block = &problem->blocks[b];
    double T[9], Tinv[9];
    if (!mixedProblem_block_change_of_variables(block, T, Tinv)) {
      elem += block->num_elements;
      continue;
    }
    for (int k = 0; k < block->num_elements; k++, elem++) {
      double buffer[9];
      const double* B =
          mixedProblem_extract_diag_block(problem->M, elem, (size_t)index[elem], 3, buffer);
      rho_all[elem] = plasticity_2d_compute_error_rho_element(B, T);
    }
  }
  if (rho_mode == NATURAL_MAP_ERROR_RHO_GLOBAL) {
    double rho_min = INFINITY;
    for (int e = 0; e < nelements; e++) rho_min = fmin(rho_min, rho_all[e]);
    for (int e = 0; e < nelements; e++) rho_all[e] = rho_min;
  }
  return rho_all;
}

/* r, v of a block in the variables of the solvers (in place in the buffers), its reference
 * vref, and its set K: each model with the functions of its single-model error. work: ne
 * doubles (Von Mises radii, norms of the friction velocities). */
static int mixedProblem_block_natural_map(const MixedProblemBlock* block, const double* z,
                                          const double* w, const double* Mz, const double* q,
                                          double* r, double* v, double* vref, double* work,
                                          ConvexSet* K) {
  const int d = block->dimension, ne = block->num_elements;
  /* plasticity blocks in Cartesian coordinates / plane stress: the error is computed in the
   * variables of the solvers, y_e = T^{-1} z_e, w_y = T^T w_e, reference |T^T Mz| + |T^T q|
   * (as plasticity_2d_compute_error; |.| does not commute with T) */
  double T[9], Tinv[9];
  if (mixedProblem_block_change_of_variables(block, T, Tinv)) {
    plasticity_2d_block_map(Tinv, 0, ne, z, r);
    plasticity_2d_block_map(T, 1, ne, w, v);
    for (int e = 0; e < ne; e++) {
      double vMz[3], vq[3];
      plasticity_2d_block_map(T, 1, 1, Mz + 3 * e, vMz);
      plasticity_2d_block_map(T, 1, 1, q + 3 * e, vq);
      for (int i = 0; i < 3; i++) vref[3 * e + i] = fabs(vMz[i]) + fabs(vq[i]);
    }
  } else {
    cblas_dcopy(d * ne, z, 1, r, 1);
    cblas_dcopy(d * ne, w, 1, v, 1);
  }
  switch (block->model_type) {
    case MIXED_MODEL_FRICTION_2D: {
      const double* mu = block->model.friction2d->mu;
      fc2d_compute_modified_local_velocity(ne, v, mu, v, work);
      *K = convex_set(CONVEX_SET_SOC, 2, ne, mu, NULL);
      return 0;
    }
    case MIXED_MODEL_FRICTION_3D: {
      const double* mu = block->model.friction3d->mu;
      fc3d_compute_modified_local_velocity(ne, v, mu, v, work);
      *K = convex_set(CONVEX_SET_SOC, 3, ne, mu, NULL);
      return 0;
    }
    case MIXED_MODEL_ROLLING_FRICTION_2D: {
      const Mixed_RollingFriction2D_model* m = block->model.rolling_friction2d;
      rolling_friction_2d_compute_modified_local_velocity(ne, v, m->mu, m->mur, v);
      *K = convex_set(CONVEX_SET_ROLLING_CONE, 3, ne, m->mu, m->mur);
      return 0;
    }
    case MIXED_MODEL_ROLLING_FRICTION_3D: {
      const Mixed_RollingFriction3D_model* m = block->model.rolling_friction3d;
      rolling_friction_3d_compute_modified_local_velocity(ne, v, m->mu, m->mur, v);
      *K = convex_set(CONVEX_SET_ROLLING_CONE, 5, ne, m->mu, m->mur);
      return 0;
    }
    case MIXED_MODEL_VON_MISES:
      *K = plasticity_2d_vonMises_convex_set(ne, block->model.von_mises->sigma_y,
                                             block->model.von_mises->hypothesis, work);
      return 0;
    case MIXED_MODEL_DRUCKER_PRAGER: {
      const Mixed_DruckerPrager_model* dp = block->model.drucker_prager;
      plasticity_2d_DruckerPrager_modified_variables(ne, dp->eta, dp->theta, dp->cohesion, r,
                                                     v);
      *K = convex_set(CONVEX_SET_SOC, 3, ne, dp->eta, NULL);
      return 0;
    }
    default:
      return numerics_error("mixedProblem_compute_error", "unknown model type %d",
                            block->model_type);
  }
}

int mixedProblem_compute_error(MixedProblem* problem, double* z, double* w, double tolerance,
                               SolverOptions* options, double* error) {
  assert(problem && z && w && error);
  int n = problem->total_dimension;

  const int change = mixedProblem_has_change_of_variables(problem);
  /* buffer: r (n), v (n), work (n: one per element at most), w_ref (n), rho (n), Mz (n) */
  double* buffer = NV_calloc((change ? 6 : 5) * (size_t)n + 1);
  if (!buffer) return numerics_error("mixedProblem_compute_error", "bad alloc");
  /* w = M z + q, and its reference |Mz| + |q| for the scale of the error (Mz kept for the
   * blocks with a change of variables) */
  double* w_ref = buffer + 3 * n;
  double* Mz = change ? buffer + 5 * n : NULL;
  NM_gemv(1.0, problem->M, z, 1.0, w_ref);
  if (change) cblas_dcopy(n, w_ref, 1, Mz, 1);
  natural_map_error_affine_terms(n, w_ref, problem->q, w);

  /* Scaled natural-map error on the product of the sets of the blocks (natural_map_error.h).
   * Options: iparam[NATURAL_MAP_ERROR_IPARAM_*], dparam[NATURAL_MAP_ERROR_DPARAM_ALPHA]
   * (default: Euclidean norm, per block, MIXED reduction, rho per element). */
  const NaturalMapErrorScaling defaults = {
      NATURAL_MAP_ERROR_NORM_EUCLIDEAN,  NATURAL_MAP_ERROR_SCOPE_PER_BLOCK,
      NATURAL_MAP_ERROR_REDUCTION_MIXED, 1.0,
      NATURAL_MAP_ERROR_RHO_BLOCK,       0.0};
  NaturalMapErrorScaling scaling = natural_map_error_scaling(options, defaults);

  /* first rows of the elements, for rho */
  int nelements = 0;
  for (int b = 0; b < problem->num_blocks; b++) nelements += problem->blocks[b].num_elements;
  unsigned int* index = (unsigned int*)malloc((size_t)(nelements + 1) * sizeof(unsigned int));
  ConvexSet* sets = (ConvexSet*)malloc((size_t)(problem->num_blocks + 1) * sizeof(ConvexSet));
  if (!index || !sets) {
    free(buffer);
    free(index);
    free(sets);
    return numerics_error("mixedProblem_compute_error", "bad alloc");
  }
  for (int b = 0, e = 0; b < problem->num_blocks; b++)
    for (int k = 0; k < problem->blocks[b].num_elements; k++, e++)
      index[e] =
          (unsigned int)(problem->blocks[b].start_index + k * problem->blocks[b].dimension);
  index[nelements] = (unsigned int)n;
  const double* rho = mixedProblem_compute_error_rho(problem, options, scaling.rho_mode,
                                                     change, nelements, index, buffer + 4 * n);

  /* the variables and sets of the blocks (r, v modified in buffer), then the two passes of
   * the error: scales (one safeguard for the problem), residuals */
  int info = 0;
  for (int b = 0; b < problem->num_blocks && !info; b++) {
    const MixedProblemBlock* block = &problem->blocks[b];
    const int start = block->start_index;
    info = mixedProblem_block_natural_map(
        block, z + start, w + start, change ? Mz + start : NULL, problem->q + start,
        buffer + start, buffer + n + start, w_ref + start, buffer + 2 * n + start, &sets[b]);
  }
  NaturalMapErrorSum sum;
  natural_map_error_init(&sum);
  for (int pass = 0; pass < 2 && !info; pass++) {
    int first_element = 0;
    for (int b = 0; b < problem->num_blocks; b++) {
      const int start = problem->blocks[b].start_index;
      const double* rho_b = rho ? rho + first_element : NULL;
      if (pass == 0)
        natural_map_error_scale_add(&scaling, &sets[b], buffer + start, buffer + n + start,
                                    w_ref + start, rho_b, &sum);
      else
        natural_map_error_add(&scaling, &sets[b], buffer + start, buffer + n + start,
                              w_ref + start, rho_b, &sum);
      first_element += problem->blocks[b].num_elements;
    }
  }
  free(sets);
  free(buffer);
  free(index);
  if (info) return info;
  *error = natural_map_error_value(&scaling, &sum);
  return (*error > tolerance);
}
