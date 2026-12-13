// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef NumericsVector_H
#define NumericsVector_H

/*!\file NumericsVector.h
  \brief Structure definition and functions related to vector storage in Numerics
*/
#ifndef __cplusplus
#include <stdbool.h>  // for bool
#endif
#include <stdio.h>   // for FILE
#include <stdlib.h>  // for malloc, calloc
#include <string.h>  // for memcpy, memset

#include "NumericsMatrix.h"  // IWYU pragma: keep

/** \name Arrays of n doubles
    n may have any integer type (int, size_t, CS_INT…) and must be non-negative: the
    conversion of the count to a size in bytes is done once here, so that the callers need no
    cast. Macros and not functions: a size_t parameter would make every int argument an
    implicit sign conversion again.
    @{ */
/** malloc of n doubles (not initialized) */
#define NV_alloc(n) ((double*)malloc((size_t)(n) * sizeof(double)))
/** calloc of n doubles (set to 0) */
#define NV_calloc(n) ((double*)calloc((size_t)(n), sizeof(double)))
/** copy of n doubles from src to dst (memcpy: no overlap) */
#define NV_memcpy(dst, src, n) memcpy((dst), (src), (size_t)(n) * sizeof(double))
/** n doubles of x set to 0 */
#define NV_memzero(x, n) memset((x), 0, (size_t)(n) * sizeof(double))
/** @} */
#if defined(__cplusplus)
extern "C" {
#endif

/** Screen display of the vector content stored as a double * array
    \param m the vector to be displayed
    \param n the size of the vector
 */
void NV_display(const double* const m, int n);

void NV_copy(const double* const vec, size_t vecSize, double* out);

void NV_write_in_file_python(double* m, int nRow, FILE* file);

/** Test if two vectors are equal up to a given tolerance
    \param x the vector to be tested
    \param y the vector to be tested
    \param n the size of the vector
    \param tol the tolerance
    \return 1 is equal
 */
bool NV_equal(double* x, double* y, int nRow, double tol);

/** Insert the vector y into the vector x starting from position i
    \param x the vector
    \param size_x the size of the vector x
    \param y the vector to be inserted
    \param size_y the size of the vector y
    \param i the position of insertion
 */
void NV_insert(double* x, const size_t xSize, const double* const y, const size_t ySize,
               size_t i);

/** Put all elements of vector to the square (element by element)
    \param vec is the vector
    \param vecSize the size of the vector vec
    \param out is the result power2 vector
 */
void NV_power2(const double* const vec, const size_t vecSize, double* out);

/** Sum all the elements in vector
    \param vec is the vector
    \param vecSize the size of the vector vec
    \return sum of all the elements in vector
 */
double NV_reduce(const double* const vec, const size_t vecSize);

/** Element by element product of two vectors
    \param vec1 is the vector
    \param vec2 is the vector
    \param vecSize the size of the vector vec
    \param out is the result product vector
 */
void NV_prod(const double* const vec1, const double* const vec2, const size_t vecSize,
             double* out);

/** Element by element division of two vectors
    \param x is the vector
    \param y is the vector
    \param vecSize the size of the vector vec
    \return product vector
 */
double* NV_div(const double* const x, const double* const y, const size_t vecSize);

/** Find a minimum value of vertor
    \param vec is the vector
    \param vecSize the size of the vector vec
    \return a minimum value of vertor
 */
double NV_min(const double* const vec, const size_t vecSize);

/** Find a maximum value of vertor
    \param vec is the vector
    \param vecSize the size of the vector vec
    \return a minimum value of vertor
 */
double NV_max(const double* const vec, const size_t vecSize);

/** Compute abs vector
    \param vec is the vector
    \param vecSize the size of the vector vec
    \return elemet by element abs vector
 */
double* NV_abs(const double* const vec, const size_t vecSize);

/** Compute element by element by element sum
    \param vec1 is the vector
    \param vec2 is the vector
    \param vecSize the size of the vector vec
    \param out is the sum vector
 */
void NV_add(const double* const vec1, const double* const vec2, const size_t vecSize,
            double* out);

/** Compute y = alpha * x + beta
    \param x is the vector
    \param vecSize the size of the vector vec
    \param alpha is a scalar
    \param beta is a scalar
    \param out is y = alpha * x + beta
 */

void NV_const_add(const double* const vec, const size_t vecSize, const double alpha,
                  const double beta, double* out);

/** Compute element by element by element subtraction
    \param vec1 is the vector
    \param vec2 is the vector
    \param vecSize the size of the vector vec
    \return subtract vector
 */

void NV_sub(const double* const vec1, const double* const vec2, const size_t vecSize,
            double* out);

/** Find a L-inf norm of vertor ( max(abs(vec)) )
    \param vec is the vector
    \param vecSize the size of the vector vec
    \return a minimum value of vertor
 */
double NV_norm_inf(const double* const vec, const size_t vecSize);

/** Find a L-2 norm of vertor ( sqrt(sum(vec^2)) )
    \param vec is the vector
    \param vecSize the size of the vector vec
    \return a minimum value of vertor
 */
double NV_norm_2(const double* const vec, const size_t vecSize);

/** Compute the L-2 norm of each contiguous block of a vector.
 *
 *  \param vec the input vector of length block_size * n_blocks
 *  \param block_size size of each block (e.g. 3 for a 3D cone)
 *  \param n_blocks number of blocks (e.g. number of contacts)
 *  \param out pre-allocated array of length n_blocks that receives the norms
 */
void NV_block_norm_2(const double* const vec, int block_size, int n_blocks, double* out);

/** Compute the L-2 norm of each 3D cone (blocks of 3 components).
 *
 *  \param vec vector of length 3 * nc
 *  \param nc number of cones / contacts
 *  \param out pre-allocated array of length nc
 */
void NV_cone_norms_3d(const double* const vec, int nc, double* out);

/** Compute the tangential (L-2) norm of each 3D cone.
 *
 *  For each contact i, out[i] = sqrt(vec[3*i+1]^2 + vec[3*i+2]^2).
 *
 *  \param vec vector of length 3 * nc
 *  \param nc number of cones / contacts
 *  \param out pre-allocated array of length nc
 */
void NV_cone_tangential_norms_3d(const double* const vec, int nc, double* out);

/** Compute element by element square root
    \param vec is the vector
    \param vecSize is the size of the vector vec
    \param out is the sqrt vector
 */
void NV_sqrt(const double* const vec, const size_t vecSize, double* out);

/**
 * Compute scalar product x x^T which is a matrix of rank 1.
 * \param vec1 is the vector
 * \param vec2 is the vector
 * \param vecSize is the size of the vector vec
 * \param out is the resut matrix of rank 1.
 */
void NV_dott(const double* const vec1, const double* const vec2, const size_t vecSize,
             NumericsMatrix* out);

int NV_isnan(const double* const vec, const size_t vecSize);

#if defined(__cplusplus)
}
#endif

#endif
