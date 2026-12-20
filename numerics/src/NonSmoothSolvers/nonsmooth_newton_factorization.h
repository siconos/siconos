// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef NONSMOOTH_NEWTON_FACTORIZATION_H
#define NONSMOOTH_NEWTON_FACTORIZATION_H

/*!\file nonsmooth_newton_factorization.h
 * \brief Factorization of the Newton matrix kept across the iterations of a semi-smooth
 * Newton solver (GFC3D_NSN_AC, GFC2D_NSN_AC: SICONOS_FRICTION_3D_NSN_NEWTON_FACTORIZATION,
 * SICONOS_FRICTION_2D_NSN_NEWTON_FACTORIZATION = KLU_REFACTORIZE).
 *
 * F is a copy of the matrix of the Newton system in compressed columns. When the matrix of
 * the next iteration has the same pattern (column pointers and row indices), its values are
 * copied into F and F is refactorized with the pivot sequence of the last factorization
 * (NM_LU_refactorize; KLU factorizes again from scratch when the old pivots are unstable for
 * the new values). Otherwise F is replaced by a new copy and factorized (KLU when available,
 * else the default sparse solver). The solvers keep the pattern of J fixed by storing the
 * contact blocks whole (explicit zeros), see
 * docs/devel/FRICTION_CONTACT.md#nsn-ac-refactorize.
 */

#include "CSparseMatrix.h"  // for CS_INT
#include "NumericsFwd.h"    // for NumericsMatrix

/** Newton matrix factorization kept across the iterations (zero-initialized before the
 *  first use, nonsmooth_newton_factorization_free() at the end) */
typedef struct {
  NumericsMatrix* F; /**< copy of the factorized matrix (owned) */
  CS_INT* pattern;   /**< column pointers, then row indices, of F (owned) */
  size_t pattern_size;
  int factorizations; /**< new factorizations (first one, pattern changed, failed refactor) */
  int refactorizations; /**< refactorizations with the kept pivot sequence */
} NonsmoothNewtonFactorization;

#if defined(__cplusplus) && !defined(BUILD_AS_CPP)
extern "C" {
#endif

/** Factorize A, reusing the pivot sequence of the last factorization when the pattern of A
 *  is the same
 *  \param fz the kept factorization
 *  \param A the matrix (NM_SPARSE; not modified, its values are copied)
 *  \return fz->F, factorized with the values of A (to be passed to NM_LU_solve or
 *  NM_LU_solve_refined), or NULL if the factorization failed */
NumericsMatrix* nonsmooth_newton_factorize(NonsmoothNewtonFactorization* fz,
                                           NumericsMatrix* A);

/** Free the data of fz and zero it */
void nonsmooth_newton_factorization_free(NonsmoothNewtonFactorization* fz);

#if defined(__cplusplus) && !defined(BUILD_AS_CPP)
}
#endif

#endif
