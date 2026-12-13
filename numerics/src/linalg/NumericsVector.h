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

/** \name BLAS level 1 on contiguous arrays (stride 1)
    The sizes are int, as everywhere in numerics: the conversion to the integer type of the
    cblas interface (blasint, 64 bits in ILP64 builds) is done once here, so that the callers
    need no cast. n <= 0 is allowed (nothing done, 0 returned). Strided or level 2/3
    operations call cblas directly.
    @{ */
/** y = x (cblas_dcopy) */
void NV_copy(int n, const double* x, double* y);
/** y = a x + y (cblas_daxpy) */
void NV_axpy(int n, double a, const double* x, double* y);
/** x = a x (cblas_dscal) */
void NV_scal(int n, double a, double* x);
/** y = a x + b y: cblas_daxpby (MKL, OpenBLAS), catlas_daxpby (Accelerate), a loop with
    other cblas (not in reference CBLAS). When b is 0, y is not read (NV_copy + NV_scal): a
    scaled copy into an uninitialized y. */
void NV_axpby(int n, double a, const double* x, double b, double* y);
/** \return x^T y (cblas_ddot) */
double NV_dot(int n, const double* x, const double* y);
/** \return the Euclidean norm of x (cblas_dnrm2: no overflow) */
double NV_nrm2(int n, const double* x);
/** \return the index of the first entry of largest absolute value (cblas_idamax, 0 when n is
    0) */
int NV_iamax(int n, const double* x);
/** @} */

/** \name Operations built on BLAS
    @{ */
/** x[i:i+ySize] = y (NV_copy)
    \param x the vector, of size xSize
    \param xSize the size of x
    \param y the vector to insert, of size ySize
    \param ySize the size of y
    \param i the position of the first inserted entry, i + ySize <= xSize
 */
void NV_insert(double* x, const int xSize, const double* const y, const int ySize, int i);

/** \return the Euclidean norm of vec: same as NV_nrm2(vecSize, vec), kept for compatibility */
double NV_norm_2(const double* const vec, const int vecSize);

/** \return the infinity norm max |vec_i| (NV_iamax), 0 when vecSize is 0 */
double NV_norm_inf(const double* const vec, const int vecSize);

/** Euclidean norm of each contiguous block of a vector (NV_nrm2)
 *  \param vec the input vector of length block_size * n_blocks
 *  \param block_size size of each block (e.g. 3 for a 3D cone)
 *  \param n_blocks number of blocks (e.g. number of contacts)
 *  \param out pre-allocated array of length n_blocks that receives the norms
 */
void NV_block_norm_2(const double* const vec, int block_size, int n_blocks, double* out);

/** Euclidean norm of each 3D cone (blocks of 3 components)
 *  \param vec vector of length 3 * nc
 *  \param nc number of cones / contacts
 *  \param out pre-allocated array of length nc
 */
void NV_cone_norms_3d(const double* const vec, int nc, double* out);

/** Tangential norm of each 3D cone: out[i] = |(vec[3i+1], vec[3i+2])|
 *  \param vec vector of length 3 * nc
 *  \param nc number of cones / contacts
 *  \param out pre-allocated array of length nc
 */
void NV_cone_tangential_norms_3d(const double* const vec, int nc, double* out);

/** Rank-one matrix out = vec1 vec2^T (cblas_dger when out is NM_DENSE, NM_entry otherwise)
 *  \param vec1 the vector
 *  \param vec2 the vector
 *  \param vecSize the size of vec1 and vec2
 *  \param out a vecSize x vecSize matrix, overwritten
 */
void NV_dott(const double* const vec1, const double* const vec2, const int vecSize,
             NumericsMatrix* out);
/** @} */

/** \name Element-wise operations (copy + axpy in BLAS: two passes)
    out may be one of the inputs.
    @{ */
/** out = vec1 + vec2 */
void NV_add(const double* const vec1, const double* const vec2, const int vecSize,
            double* out);

/** out = vec1 - vec2 */
void NV_sub(const double* const vec1, const double* const vec2, const int vecSize,
            double* out);
/** @} */

/** \name Reductions
    @{ */
/** \return the largest entry (-DBL_MAX when vecSize is 0) */
double NV_max(const double* const vec, const int vecSize);
/** @} */

/** \name Tests
    @{ */
/** \return true when |x_i - y_i| < tol for every i and x, y have NaN at the same places */
bool NV_equal(double* x, double* y, int nRow, double tol);

/** \return 1 when an entry is NaN, 0 otherwise */
int NV_isnan(const double* const vec, const int vecSize);
/** @} */

/** \name Output
    @{ */
/** Print the vector on stdout
    \param m the vector
    \param n its size
 */
void NV_display(const double* const m, int n);

/** Write the vector in file as python code (size = ..., data = [...]) */
void NV_write_in_file_python(double* m, int nRow, FILE* file);
/** @} */

#if defined(__cplusplus)
}
#endif

#endif
