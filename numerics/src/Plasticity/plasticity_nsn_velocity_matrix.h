// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef PLASTICITY_NSN_VELOCITY_MATRIX_H
#define PLASTICITY_NSN_VELOCITY_MATRIX_H

/*!\file plasticity_nsn_velocity_matrix.h
  Newton matrix condensed on the velocities in a fixed pattern, shared by PLASTICITY_2D_NSN
  (plasticity_2d_nsn.c) and SICONOS_MIXED_NSN (MixedProblem_nsn.c): numerics-internal API.

  For a problem with a Schur structure M = C - B_2 A^{-1} B_1 (PlasticitySchurStructure) and
  the Newton Jacobian H = D + J B_2 (...) of the natural map, D_e = (I - J_P) + J_e C_e and
  J_e = J_P R G per element, the Newton direction solves

    [ A - sum_{e in E} B_1e Z_e B_2e   B_1K ] [ u   ]   [ B_1E D_E^{-1} Phi_E ]
    [ J_K B_2K                         D_K  ] [ d_K ] = [ -Phi_K              ],

  Z_e = D_e^{-1} J_e, E the eliminated elements, K the kept ones (frictional contacts:
  C_e = 0, D_e singular when they stick or slide). Without kept elements it is
  K_v = A - sum_e B_1e Z_e B_2e (PLASTICITY_2D_NSN).

  B_1e (the columns of element e, rows I_e) and B_2e (its rows, columns J_e) are stored
  dense. The pattern of the matrix, A plus a dense block per element ((I_e + kept rows) x
  (J_e + kept columns)), is computed once, every entry of the blocks taken as nonzero, and
  kept in PlasticitySchurStructure::workspace: the values are written in place at each
  iteration, and the factorization reuses the symbolic analysis (and with KLU the pivot
  sequence: NM_LU_refactorize; with CSparse a pivot threshold may be given). See
  docs/devel/PLASTICITY.md, "Pattern and factorization of K_v kept between the iterations".
*/

#include "PlasticityProblem.h"  // for PlasticitySchurStructure

/** the matrix (opaque) */
typedef struct PlasticityVelocityMatrix PlasticityVelocityMatrix;

#if defined(__cplusplus)
extern "C" {
#endif

/** the matrix kept in s->workspace for these elements, built at the first call or when the
 *  structure or the elements change (the previous workspace is then cleared)
 *  \param s Schur structure (A, B_1, B_2 NM_SPARSE or convertible)
 *  \param ne number of elements
 *  \param row first row of each element in M (its columns of B_1, its rows of B_2)
 *  \param dim dimension of each element (at most 3)
 *  \param kept 1: element kept in the bordered system, 0: eliminated (NULL: none kept)
 *  \param pivot_tol pivot threshold of the CSparse LU (DBL_EPSILON: NM_LU_refactorize)
 *  \return the matrix (owned by s), NULL if A, B_1 or B_2 has no compressed-column form
 */
PlasticityVelocityMatrix* plasticity_velocity_matrix(PlasticitySchurStructure* s, int ne,
                                                     const int* row, const int* dim,
                                                     const int* kept, double pivot_tol);

/** size of the system: n_v plus the dimensions of the kept elements */
int plasticity_velocity_matrix_size(const PlasticityVelocityMatrix* m);

/** position of the first kept unknown of element e in the system, -1 if eliminated */
int plasticity_velocity_matrix_kept_position(const PlasticityVelocityMatrix* m, int e);

/** writes the values of the system
 *  \param Z D_e^{-1} J_e of the eliminated elements (9 values per element, column-major 3x3
 *         storage, the leading dim x dim block used)
 *  \param J J_e = J_P R G of the kept elements (same storage; may be NULL without kept)
 *  \param D D_e of the kept elements (same storage; may be NULL without kept)
 */
void plasticity_velocity_matrix_fill(PlasticityVelocityMatrix* m, const double* Z,
                                     const double* J, const double* D);

/** solves the system with the values of the last fill (b overwritten by the solution),
 *  reusing the symbolic analysis (and with KLU the pivot sequence) of the previous
 *  factorization of the matrix
 *  \return 0 on success, 1 if the factorization fails or the solution is not finite
 */
int plasticity_velocity_matrix_solve(PlasticityVelocityMatrix* m, double* b);

#if defined(__cplusplus)
}
#endif

#endif
