// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef NUMERICSARRAYS_H
#define NUMERICSARRAYS_H

/*!\file NumericsArrays.h
  Header to collect basic tools for integer arrays
*/

#include <stddef.h>  // for size_t
#include <stdlib.h>  // for malloc, calloc
#include <string.h>  // for memcpy
#ifdef __cplusplus
#undef restrict
#define restrict __restrict
#endif

/** \name Arrays of n int
    Same as NV_alloc, NV_calloc, NV_memcpy (NumericsVector.h) for int arrays: n may have
    any integer type and must be non-negative, the conversion to a size in bytes is done once
    here.
    @{ */
/** malloc of n int (not initialized) */
#define NA_alloc(n) ((int*)malloc((size_t)(n) * sizeof(int)))
/** calloc of n int (set to 0) */
#define NA_calloc(n) ((int*)calloc((size_t)(n), sizeof(int)))
/** copy of n int from src to dst (memcpy: no overlap) */
#define NA_memcpy(dst, src, n) memcpy((dst), (src), (size_t)(n) * sizeof(int))
/** @} */

#if defined(__cplusplus)
extern "C" {
#endif

/**
   Input na, a, nb, b
   Output nc, c
   a and b: interger vectors in increasing order
   c : vector of integers of a that are not in b.
*/
void NA_diffns(int* na, int* a, int* nb, int* b, int* nc, int* c);

/** */
void NA_sortsn_(int* ddl_i, int* sort, int* n);

/** remove the duplicates of arr (order not kept), return the new length */
int NA_rm_duplicate(int* arr, int len);

/** sort arr in increasing order (bubble sort: short arrays) */
void NA_sort_bubble(int* arr, int len);

/** merge the sorted arrays arr1 (n1) and arr2 (n2) into arr3 (n1 + n2) */
void NA_merge_sorted_arrays(int* arr1, int* arr2, int n1, int n2, int* arr3);

/** merge arr1 (n1) and arr2 (n2) into arr3, sorted and without duplicates; return the
 * length of arr3 */
int NA_merge_and_sort_sorted_arrays(int* arr1, int* arr2, int n1, int n2, int* arr3);

void NA_display(int* arr1, int n1);

/** maximum of arr (INT_MIN if len == 0) */
int NA_max(int* arr, int len);
/** minimum of arr (INT_MAX if len == 0) */
int NA_min(int* arr, int len);
/* swap two indices */
void int_swap(int* a, int* b);
/** shuffle an array of n indices (rand()) */
void int_shuffle(int* a, int n);

/** @brief swap two indices
 * @param[in,out] a first index
 * @param[in,out] b second index
 */
void size_t_swap(size_t* a, size_t* b);

/** @brief shuffle a size_t array
 * @param[in,out] a the array
 * @param[in] n size of the array
 */
void size_t_shuffle(size_t* a, size_t n);

#if defined(__cplusplus)
}
#endif

#endif
