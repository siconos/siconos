// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "SparseBlockMatrix.h"

#include <assert.h>  // for assert
#include <math.h>    // for fabs, NAN
#include <stdint.h>  // for SIZE_MAX
#include <stdio.h>   // for size_t, fprintf, printf, fscanf, NULL
#include <stdlib.h>  // for malloc, free, exit, realloc, calloc
#include <string.h>  // for memcpy
#include <time.h>

#include "CSparseMatrix.h"
#include "NM_conversions.h"
#include "NSSTools.h"          // for min, max
#include "NumericsArrays.h"    // for NA_merge_and_sort_sorted_arrays
#include "NumericsVector.h"    // for NV_alloc, NV_memcpy...
#include "SiconosBlas.h"       // for cblas_dscal, cblas_dgemv, CblasNoTrans, max
#include "SiconosLapack.h"     // for lapack_int, DGETRF, DGETRI
#include "numerics_verbose.h"  // for check_io, numerics_error, numerics_war...
#include "op3x3.h"             // for mvp3x3, mvp_alpha3x3
#include "safe_casts.h"
/* #define DEBUG_NOCOLOR 1 */
/* #define DEBUG_STDOUT 1 */
/* #define DEBUG_MESSAGES 1 */
#include "siconos_debug.h"  // for DEBUG_PRINTF, DEBUG_END, DEBUG_BEGIN

#ifdef DEBUG_MESSAGES
#include "NumericsMatrix.h"
#endif

#include "numerics_errors.h"

// #define VERBOSE_DEBUG

/* Clang 3.6 seems to be at odd with the C99 and C11 std on the conversion from
 * double to _Bool, cf paragraph "6.3.1.2 Boolean type" in the latest C99 or C11 draft  */
#ifdef __clang__
#if (__clang_major__ == 3 && __clang_minor__ == 6)
#pragma clang diagnostic ignored "-Wfloat-conversion"
#endif
#endif

static void SBM_inc_version(SparseBlockStructuredMatrix* M) { NDV_inc(&M->version); }

void SBM_null(SparseBlockStructuredMatrix* sbm) {
  assert(sbm);
  *sbm = (SparseBlockStructuredMatrix){0};
}

SparseBlockStructuredMatrix* SBM_new(void) {
  SparseBlockStructuredMatrix* sbm =
      (SparseBlockStructuredMatrix*)malloc(sizeof(SparseBlockStructuredMatrix));

  SBM_null(sbm);

  return sbm;
}

void SBM_clear_block(SparseBlockStructuredMatrix* sbm, SBMFreeLevel level) {
  assert(sbm);
  if (sbm->block) {
    for (int i = 0; i < sbm->nbblocks; i++) {
      if (sbm->block[i]) {
        if (level & SBM_FREE_BLOCKS) {
          free(sbm->block[i]);
        }
        sbm->block[i] = NULL;
        // Warning: if not SBM_FREE_BLOCKS, we assume the memory of block[i] is
        // owned and handled elsewhere
      }
    }
    if (level & SBM_FREE_BLOCK_ARRAY) {
      free(sbm->block);
    }
  }
  sbm->block = NULL;
}

void SBM_clear(SparseBlockStructuredMatrix* sbm, SBMFreeLevel level) {
  /* Free memory for SparseBlockStructuredMatrix */
  /* Warning: nothing is done to check if memory has really been
   allocated for each component or if it was only pointer links.  Note
   that when used from the Kernel, memory is not directly allocated
   for such structures and this function must not be called. See in
   kernel/src/simulationsTools/SparseBlockMatrix.cpp for details on
   the way the structure is filled in.
  */
  if (!sbm) return;
  if (level & SBM_FREE_SIZES) {
    if (sbm->blocksize0 == sbm->blocksize1) {
      /* same pointer, free only once */
      if (sbm->blocksize0) free(sbm->blocksize0);
    } else {
      if (sbm->blocksize0) free(sbm->blocksize0);
      if (sbm->blocksize1) free(sbm->blocksize1);
    }
    sbm->blocksize0 = NULL;
    sbm->blocksize1 = NULL;
  }

  SBM_clear_block(sbm, level);
  if (level & SBM_FREE_INDEX) {
    if (sbm->index1_data) {
      free(sbm->index1_data);
      sbm->index1_data = NULL;
    }

    if (sbm->index2_data) {
      free(sbm->index2_data);
      sbm->index2_data = NULL;
    }
  }
  if (sbm->diagonal_blocks) {
    free(sbm->diagonal_blocks);
    sbm->diagonal_blocks = NULL;
  }
  sbm->filled1 = 0;
  sbm->filled2 = 0;
  sbm->blocknumber0 = 0;
  sbm->blocknumber1 = 0;
  sbm->nbblocks = 0;
}
SparseBlockStructuredMatrix* SBM_free(SparseBlockStructuredMatrix* sbm, SBMFreeLevel level) {
  if (!sbm) return NULL;

  SBM_clear(sbm, level);
  if (level & SBM_FREE_SBM) {
    free(sbm);
  }
  return NULL;
}

void SBM_print(const SparseBlockStructuredMatrix* const m) {
  assert(m);
  if (m->blocknumber0 == 0) {
    printf("Numerics, SparseBlockStructuredMatrix display: matrix dim = 0.");
    return;
  }

  int size0 = m->blocksize0[m->blocknumber0 - 1];
  int size1 = m->blocksize1[m->blocknumber1 - 1];
  printf("Sparse-Block structured matrix of size %dX%d elements, and  %dX%d blocks\n", size0,
         size1, m->blocknumber0, m->blocknumber1);
  printf("and %d non null blocks\n", m->nbblocks);
  printf("Diagonal blocks sizes = [ ");
  int diagonalblocknumber =
      m->blocknumber1 +
      ((m->blocknumber0 - m->blocknumber1) &
       (int)(-(m->blocknumber0 < m->blocknumber1)));  // min(m->blocknumber0,m->blocknumber1);
  for (int i = 0; i < diagonalblocknumber; i++) {
    size0 = m->blocksize0[i];
    if (i != 0) size0 -= m->blocksize0[i - 1];
    size1 = m->blocksize1[i];
    if (i != 0) size1 -= m->blocksize1[i - 1];
    printf("%dX%d ", size0, size1);
  }
  printf("]\n");
  printf("index1_data of size %li= {", (long int)m->filled1);
  if (m->index1_data) {
    for (int i = 0; i < m->filled1 - 1; i++) printf("%li,  ", (long int)m->index1_data[i]);
    printf("%li}\n", (long int)m->index1_data[m->filled1 - 1]);
  } else
    printf("m->index1_data --> NULL}\n");

  printf("index2_data of size %li= {", (long int)m->filled2);
  if (m->index2_data) {
    for (int i = 0; i < m->filled2 - 1; i++) printf("%li,  ", (long int)m->index2_data[i]);
    printf("%li}\n", (long int)m->index2_data[m->filled2 - 1]);
  } else
    printf("m->index2_data --> NULL}\n");

  printf("blocksize0 of size %li= {", (long int)m->blocknumber0);
  if (m->blocksize0) {
    for (int i = 0; i < m->blocknumber0 - 1; i++) printf("%li,  ", (long int)m->blocksize0[i]);
    printf("%li}\n", (long int)m->blocksize0[m->blocknumber0 - 1]);
  } else
    printf("m->blocksize0 --> NULL}\n");

  printf("blocksize1 of size %li= {", (long int)m->blocknumber1);
  if (m->blocksize1) {
    for (int i = 0; i < m->blocknumber1 - 1; i++) printf("%li,  ", (long int)m->blocksize1[i]);
    printf("%li}\n", (long int)m->blocksize1[m->blocknumber1 - 1]);
  } else
    printf("m->blocksize1 --> NULL}\n");

  int currentRowNumber;

  int nbRows, nbColumns;
  if (m->block) {
    for (currentRowNumber = 0; currentRowNumber < m->filled1 - 1; ++currentRowNumber) {
      /* Get dim. of the current block */
      nbRows = m->blocksize0[currentRowNumber];
      if (currentRowNumber != 0) nbRows -= m->blocksize0[currentRowNumber - 1];
      assert(nbRows > 0);

      for (int blockNum = m->index1_data[currentRowNumber];
           blockNum < m->index1_data[currentRowNumber + 1]; ++blockNum) {
        assert(blockNum < m->filled2);
        int colNumber = m->index2_data[blockNum];
        assert(colNumber < m->blocknumber1);

        nbColumns = m->blocksize1[colNumber];
        if (colNumber != 0) nbColumns -= m->blocksize1[colNumber - 1];
        assert(nbColumns > 0);

        printf("block[ %d ] of size %dX%d\n", blockNum, nbRows, nbColumns);
        if (m->block[blockNum]) {
          int sizemax = 10;
          if ((nbRows <= sizemax) & (nbColumns <= sizemax)) {
            for (int i = 0; i < nbRows; i++) {
              for (int j = 0; j < nbColumns; j++) {
                printf("block[%d](%d,%d) = %12.8e\n", blockNum, i, j,
                       m->block[blockNum][i + j * nbRows]);
              }
            }
          } else {
            printf("Block[%d] is too large to be displayed\n", blockNum);
          }
        } else
          printf("Block[%d] --> NULL \n", blockNum);
      }
    }
  } else
    printf("m->block --> NULL");

  printf("m-diagonal_blocks  ");
  if (m->diagonal_blocks) {
    printf("[ ");
    for (currentRowNumber = 0; currentRowNumber < m->filled1 - 1; ++currentRowNumber) {
      printf(" %d", m->diagonal_blocks[currentRowNumber]);
    }
    printf("]\n");
  } else
    printf("--> NULL");
}

/* a basic iterator scheme for different kind of sparse
 * matrices (csc, csr, triplet) */
typedef struct sparse_matrix_iterator {
  CS_INT counter1;
  CS_INT counter2;
  CS_INT first;
  CS_INT second;
  double third;
  const CSparseMatrix* mat;
} sparse_matrix_iterator;

static sparse_matrix_iterator sparseMatrixBegin(const CSparseMatrix* const sparseMat);
static int sparseMatrixNext(sparse_matrix_iterator* it);

size_t SBM_nnz(SparseBlockStructuredMatrix* A) {
  size_t nnz = 0;
  /* Column (block) position of the current block*/
  int colNumber;
  /* Number of rows/columns of the current block */
  int nbRows, nbColumns = 0;
  for (int currentRowNumber = 0; currentRowNumber < A->filled1 - 1; ++currentRowNumber) {
    /* Get dim. of the current block */
    nbRows = A->blocksize0[currentRowNumber];
    if (currentRowNumber != 0) nbRows -= A->blocksize0[currentRowNumber - 1];
    for (int blockNum = A->index1_data[currentRowNumber];
         blockNum < A->index1_data[currentRowNumber + 1]; ++blockNum) {
      assert(blockNum < A->filled2);
      colNumber = A->index2_data[blockNum];
      if (colNumber != 0) {
        nbColumns -= A->blocksize1[colNumber - 1];
        nnz += (size_t)(nbRows * nbColumns);
      }
    }
  }

  return nnz;
}

void SBM_gemv(int sizeX, int sizeY, double alpha,
              const SparseBlockStructuredMatrix* const restrict A, const double* restrict x,
              double beta, double* restrict y) {
  /* Product SparseMat - vector, y = A*x (init = 1 = true) or y += A*x (init = 0 = false) */

  assert(A);
  assert(x);
  assert(y);
  assert(A->blocksize0);
  assert(A->blocksize1);
  assert(A->index1_data);
  assert(A->index2_data);

  /* Checks sizes */
  assert((int)sizeX == A->blocksize1[A->blocknumber1 - 1]);
  assert((int)sizeY == A->blocksize0[A->blocknumber0 - 1]);

  /* Column (block) position of the current block*/
  int colNumber;
  /* Number of rows/columns of the current block */
  int nbRows, nbColumns;
  /* Position of the sub-block of x multiplied by the sub-block of A */
  int posInX = 0;
  /* Position of the sub-block of y, result of the product */
  int posInY = 0;

  /* Loop over all non-null blocks
     Works whatever the ordering order of the block is, in A->block
  */
  /* beta == 0: y is overwritten, not scaled (as in BLAS gemv; 0 * NaN = NaN) */
  if (beta == 0.0)
    NV_memzero(y, sizeY);
  else
    cblas_dscal(sizeY, beta, y, 1);

  for (int currentRowNumber = 0; currentRowNumber < A->filled1 - 1; ++currentRowNumber) {
    /* Get dim. of the current block */
    nbRows = A->blocksize0[currentRowNumber];
    if (currentRowNumber != 0) nbRows -= A->blocksize0[currentRowNumber - 1];
    assert(nbRows <= (int)sizeY);
    for (int blockNum = A->index1_data[currentRowNumber];
         blockNum < A->index1_data[currentRowNumber + 1]; ++blockNum) {
      assert(blockNum < A->filled2);

      colNumber = A->index2_data[blockNum];

      assert(colNumber < (int)sizeX);

      nbColumns = A->blocksize1[colNumber];
      if (colNumber != 0) nbColumns -= A->blocksize1[colNumber - 1];

      assert(nbColumns <= (int)sizeX);

      /* Get position in x of the sub-block multiplied by A sub-block */
      posInX = 0;
      if (colNumber != 0) posInX += A->blocksize1[colNumber - 1];
      /* Get position in y for the ouput sub-block, result of the product */
      posInY = 0;
      if (currentRowNumber != 0) posInY += A->blocksize0[currentRowNumber - 1];
      /* Computes y[] += currentBlock*x[] */
      if (nbRows == 3 && nbColumns == 3) {
        mvp_alpha3x3(alpha, A->block[blockNum], &x[posInX], &y[posInY]);
      } else {
        cblas_dgemv(CblasColMajor, CblasNoTrans, nbRows, nbColumns, alpha, A->block[blockNum],
                    nbRows, &x[posInX], 1, 1.0, &y[posInY], 1);
      }
    }
  }
}
void SBM_gemv_3x3(int sizeX, int sizeY, const SparseBlockStructuredMatrix* const restrict A,
                  double* const restrict x, double* restrict y) {
  /* Product SparseMat - vector, y = vector product y += alpha*A*x  for block of size 3x3 */

  assert(A);
  assert(x);
  assert(y);
  assert(A->blocksize0);
  assert(A->blocksize1);
  assert(A->index1_data);
  assert(A->index2_data);

  /* Checks sizes */
  assert((int)sizeX == A->blocksize1[A->blocknumber1 - 1]);
  assert((int)sizeY == A->blocksize0[A->blocknumber0 - 1]);

  /* Loop over all non-null blocks
     Works whatever the ordering order of the block is, in A->block
  */

  for (int currentRowNumber = 0; currentRowNumber < A->filled1 - 1; ++currentRowNumber) {
    /* Get dim. of the current block */
    int nbRows = A->blocksize0[currentRowNumber];
    if (currentRowNumber != 0) nbRows -= A->blocksize0[currentRowNumber - 1];

    assert(nbRows <= (int)sizeY);
    (void)nbRows;  // only used in assertions (NDEBUG)
    for (int blockNum = A->index1_data[currentRowNumber];
         blockNum < A->index1_data[currentRowNumber + 1]; ++blockNum) {
      assert(blockNum < A->filled2);

      /* Column (block) position of the current block*/
      int colNumber = A->index2_data[blockNum];

      assert(colNumber < (int)sizeX);

      int nbColumns = A->blocksize1[colNumber];
      if (colNumber != 0) nbColumns -= A->blocksize1[colNumber - 1];

      assert(nbColumns <= (int)sizeX);
      (void)nbColumns;  // only used in assertions NDEBUG

      /* Get position in x of the sub-block multiplied by A sub-block */
      int posInX = 0;
      if (colNumber != 0) posInX += A->blocksize1[colNumber - 1];

      /* Get position in y for the ouput sub-block, result of the product */
      int posInY = 0;
      if (currentRowNumber != 0) posInY += A->blocksize0[currentRowNumber - 1];

      /* Computes y[] += currentBlock*x[] */

      /* cblas_dgemv(CblasColMajor, CblasNoTrans, nbRows, nbColumns, alpha, A->block[blockNum],
       */
      /*             nbRows, &x[posInX], 1, 1.0, &y[posInY], 1); */
      assert((nbColumns == 3));
      assert((nbRows == 3));
      mvp3x3(A->block[blockNum], &x[posInX], &y[posInY]);
    }
  }
}
void SBM_extract_component_3x3(const SparseBlockStructuredMatrix* const restrict A,
                               SparseBlockStructuredMatrix* B, int* row_components,
                               int row_components_size, int* col_components,
                               int col_components_size) {
  assert(A);
  assert(B);
  assert(A->blocksize0);
  assert(A->blocksize1);
  assert(A->index1_data);
  assert(A->index2_data);

  /* allocation of data */
  B->nbblocks = A->nbblocks;
  B->blocknumber0 = A->blocknumber0;
  B->blocknumber1 = A->blocknumber1;
  B->filled1 = A->filled1;
  B->filled2 = A->filled2;

  B->index1_data = NA_alloc(B->filled1);
  NA_memcpy(B->index1_data, A->index1_data, B->filled1);
  B->index2_data = NA_alloc(B->filled2);
  NA_memcpy(B->index2_data, A->index2_data, B->filled2);

  B->blocksize0 = NA_alloc(B->blocknumber0);
  B->blocksize1 = NA_alloc(B->blocknumber1);

  int sum = 0;

  for (int row = 0; row < B->blocknumber0; row++) {
    sum += row_components_size;
    B->blocksize0[row] = sum;
  }
  sum = 0;
  for (int col = 0; col < B->blocknumber1; col++) {
    sum += col_components_size;
    B->blocksize1[col] = sum;
  }

  B->block = (double**)malloc((size_t)B->nbblocks * sizeof(double*));

  /* Loop over all non-null blocks
     Works whatever the ordering order of the block is, in A->block
  */

  for (int currentRowNumber = 0; currentRowNumber < A->filled1 - 1; ++currentRowNumber) {
    /* Get dim. of the current block */
    /* Number of rows of the current block */
    int nbRows = A->blocksize0[currentRowNumber];
    if (currentRowNumber != 0) nbRows -= A->blocksize0[currentRowNumber - 1];

    for (int blockNum = A->index1_data[currentRowNumber];
         blockNum < A->index1_data[currentRowNumber + 1]; ++blockNum) {
      assert(blockNum < A->filled2);

      B->block[blockNum] = NV_alloc(row_components_size * col_components_size);

      for (int i = 0; i < row_components_size; i++) {
        for (int j = 0; j < col_components_size; j++) {
          B->block[blockNum][i + row_components_size * j] =
              A->block[blockNum][row_components[i] + col_components[j] * nbRows];
        }
      }
    }
  }

  DEBUG_EXPR(SBM_print(B));
}

static int SBM_check_compatibility_for_add(const SparseBlockStructuredMatrix* const A,
                                           const SparseBlockStructuredMatrix* const B) {
  DEBUG_BEGIN(" SBM_check_compatibility_for_add(...)\n");
  CHECK_NULL(A);
  CHECK_NULL(B);

  /*     Check the compatibility of size of matrices */
  assert(A->blocksize0);
  assert(A->blocksize1);
  assert(B->blocksize0);
  assert(B->blocksize1);

  assert(A->blocksize1[A->blocknumber1 - 1] == B->blocksize1[B->blocknumber1 - 1]);
  assert(A->blocksize0[A->blocknumber0 - 1] == B->blocksize0[B->blocknumber0 - 1]);

  /*     Check the compatibility of the number and the sizes of blocks */
  int compat = 1;

  if (A->blocknumber0 != B->blocknumber0) compat = 0; /* Compatibility of number of blocks */
  if (A->blocknumber1 != B->blocknumber1) compat = 0; /* Compatibility of number of blocks */

  for (int i = 0; i < A->blocknumber0; i++) {
    if (A->blocksize0[i] != B->blocksize0[i])
      compat = 0; /* Compatibility of sizes of blocks */
  }
  for (int i = 0; i < A->blocknumber1; i++) {
    if (A->blocksize1[i] != B->blocksize1[i])
      compat = 0; /* Compatibility of sizes of blocks */
  }
  DEBUG_PRINTF("compat = %i \n", compat);
  DEBUG_END("SBM_check_compatibility_for_add(...)\n");
  return compat;
}

static SparseBlockStructuredMatrix* SBM_calloc_for_add(
    const SparseBlockStructuredMatrix* const A, const SparseBlockStructuredMatrix* const B) {
  DEBUG_BEGIN("SBM_calloc_for_add(...)\n");
  int max_number_of_blocks_in_row = 0;

  for (int currentRowNumber = 0; currentRowNumber < A->filled1 - 1; ++currentRowNumber) {
    int nb_blocks_in_rowA =
        A->index1_data[currentRowNumber + 1] - A->index1_data[currentRowNumber];
    int nb_blocks_in_rowB =
        B->index1_data[currentRowNumber + 1] - B->index1_data[currentRowNumber];
    max_number_of_blocks_in_row =
        max(max_number_of_blocks_in_row, nb_blocks_in_rowA + nb_blocks_in_rowB);
  }

  int* common_block = NA_alloc(max_number_of_blocks_in_row);

  SparseBlockStructuredMatrix* C = SBM_new();

  C->blocknumber0 = A->blocknumber0;
  C->blocknumber1 = A->blocknumber1;
  C->blocksize0 = NA_alloc(C->blocknumber0);
  C->blocksize1 = NA_alloc(C->blocknumber1);

  for (int i = 0; i < A->blocknumber0; i++) {
    C->blocksize0[i] = A->blocksize0[i];
  }
  for (int i = 0; i < A->blocknumber1; i++) {
    C->blocksize1[i] = A->blocksize1[i];
  }

  C->index1_data = NA_alloc(A->filled1);

  C->index2_data =
      NA_alloc(max_number_of_blocks_in_row * A->blocknumber0); /* We oversize a bit */
  C->block = (double**)malloc((size_t)(max_number_of_blocks_in_row * A->blocknumber0) *
                              sizeof(double*)); /* We oversize a bit */

  C->index1_data[0] = 0;
  C->filled1 = 0;
  C->filled2 = 0;

  for (int currentRowNumber = 0; currentRowNumber < A->filled1 - 1; ++currentRowNumber) {
    int nb_blocks_in_rowA =
        A->index1_data[currentRowNumber + 1] - A->index1_data[currentRowNumber];
    int nb_blocks_in_rowB =
        B->index1_data[currentRowNumber + 1] - B->index1_data[currentRowNumber];
    DEBUG_PRINTF("nb_blocks_in_rowA = %d\n", nb_blocks_in_rowA);
    DEBUG_PRINTF("nb_blocks_in_rowB = %d\n", nb_blocks_in_rowB);

    int number_of_blocks_in_row =
        NA_merge_and_sort_sorted_arrays(&(A->index2_data[A->index1_data[currentRowNumber]]),
                                        &(B->index2_data[B->index1_data[currentRowNumber]]),
                                        nb_blocks_in_rowA, nb_blocks_in_rowB, common_block);

    DEBUG_EXPR(NA_display(common_block, number_of_blocks_in_row););

    DEBUG_PRINTF("number_of_blocks_in_row = %d\n", number_of_blocks_in_row);
    C->index1_data[currentRowNumber + 1] =
        C->index1_data[currentRowNumber] + number_of_blocks_in_row;
    C->filled1++;

    int blocksize0 = C->blocksize0[currentRowNumber];
    if (currentRowNumber != 0) blocksize0 -= C->blocksize0[currentRowNumber - 1];

    int idx = 0;
    for (int blockNum = C->index1_data[currentRowNumber];
         blockNum < C->index1_data[currentRowNumber + 1]; ++blockNum) {
      C->filled2++;
      int currentColNumber = common_block[idx];
      C->index2_data[blockNum] = currentColNumber;
      idx++;

      int blocksize1 = C->blocksize1[currentColNumber];
      if (currentColNumber != 0) blocksize1 -= C->blocksize1[currentColNumber - 1];

      C->block[blockNum] = NV_calloc(blocksize0 * blocksize1);
    }
  }
  free(common_block);
  C->filled1++;
  C->nbblocks = C->filled2;
  DEBUG_END("SBM_calloc_for_add(...)\n");
  return C;
}

void SBM_add_without_allocation(const SparseBlockStructuredMatrix* A,
                                const SparseBlockStructuredMatrix* B, double alpha,
                                double beta, SparseBlockStructuredMatrix* C, double gamma) {
  DEBUG_BEGIN("SBM_add_without_allocation(...)\n");
  assert(SBM_check_compatibility_for_add(A, B) &&
         "Non compatible matrices or blocks sizes.\n");

  int colNumber;
  for (int currentRowNumber = 0; currentRowNumber < C->filled1 - 1; ++currentRowNumber) {
    DEBUG_PRINT("\n");
    DEBUG_PRINTF("Computation of the blocks [%d, %d ] in row %d\n",
                 C->index1_data[currentRowNumber], C->index1_data[currentRowNumber + 1] - 1,
                 currentRowNumber);

    int blocksize0 = C->blocksize0[currentRowNumber];
    if (currentRowNumber != 0) blocksize0 -= C->blocksize0[currentRowNumber - 1];

    for (int blockNum = C->index1_data[currentRowNumber];
         blockNum < C->index1_data[currentRowNumber + 1]; ++blockNum) {
      colNumber = C->index2_data[blockNum];
      int blocksize1 = C->blocksize1[colNumber];
      if (colNumber != 0) blocksize1 -= C->blocksize1[colNumber - 1];

      blasint nm = (blocksize0 * blocksize1);
      DEBUG_PRINTF("gamma*C for block %d of size %dx%d\n", blockNum, blocksize0, blocksize1);
      cblas_dscal(nm, gamma, C->block[blockNum], 1);
    }

    int jC = C->index1_data[currentRowNumber], jA = A->index1_data[currentRowNumber];

    while (jC < C->index1_data[currentRowNumber + 1] &&
           jA < A->index1_data[currentRowNumber + 1]) {
      /* DEBUG_PRINTF("block number jC = %d\t, blocknumber  jA = %d\n", jC, jA); */
      if (C->index2_data[jC] < A->index2_data[jA]) {
        /* DEBUG_PRINT("no block of A to add Block increment jA\n"); */
        jC++;
      } else {
        DEBUG_PRINTF("column number C->index2_data[jC] = %d\t, column number  jA = %d\n",
                     C->index2_data[jC], A->index2_data[jA]);
        DEBUG_PRINTF("add a block number %d of A to blocknumber %d of C\n", jA, jC);

        int blocksize1 = C->blocksize1[C->index2_data[jC]];
        if (C->index2_data[jC] != 0) blocksize1 -= C->blocksize1[C->index2_data[jC] - 1];

        blasint nm = (blocksize0 * blocksize1);
        cblas_daxpy(nm, alpha, A->block[jA], 1, C->block[jC], 1);
        jA++;
      }
    }
    jC = C->index1_data[currentRowNumber];
    int jB = B->index1_data[currentRowNumber];

    while (jC < C->index1_data[currentRowNumber + 1] &&
           jB < B->index1_data[currentRowNumber + 1]) {
      if (C->index2_data[jC] < B->index2_data[jB]) {
        /* DEBUG_PRINT("no block of B to add Block increment jB\n"); */
        jC++;
      } else {
        DEBUG_PRINTF("add a block number %d of B to blocknumber %d of C\n", jB, jC);
        DEBUG_PRINTF("column number C->index2_data[jC] = %d\t, column number  jB = %d\n",
                     C->index2_data[jC], B->index2_data[jB]);
        int blocksize1 = C->blocksize1[C->index2_data[jC]];
        if (C->index2_data[jC] != 0) blocksize1 -= C->blocksize1[C->index2_data[jC] - 1];

        blasint nm = (blocksize0 * blocksize1);
        cblas_daxpy(nm, beta, B->block[jB], 1, C->block[jC], 1);

        jB++;
      }
    }
  }
  DEBUG_END("SBM_add_without_allocation(...)\n");
}

void SBM_scal(double alpha, SparseBlockStructuredMatrix* A) {
  DEBUG_BEGIN("SBM_scal(...)\n");
  int currentRowNumber;
  int colNumber;
  int nbRows, nbColumns;

  for (currentRowNumber = 0; currentRowNumber < A->filled1 - 1; ++currentRowNumber) {
    for (int blockNum = A->index1_data[currentRowNumber];
         blockNum < A->index1_data[currentRowNumber + 1]; ++blockNum) {
      assert(blockNum < A->filled2);
      colNumber = A->index2_data[blockNum];
      /* Get dim. of the current block */
      nbRows = A->blocksize0[currentRowNumber];
      if (currentRowNumber != 0) nbRows -= A->blocksize0[currentRowNumber - 1];
      nbColumns = A->blocksize1[colNumber];

      if (colNumber != 0) nbColumns -= A->blocksize1[colNumber - 1];

      cblas_dscal((nbRows * nbColumns), alpha, A->block[blockNum], 1);
    }
  }

  SBM_inc_version(A);
  DEBUG_END("SBM_scal(...)\n");
}

SparseBlockStructuredMatrix* SBM_add(const SparseBlockStructuredMatrix* A,
                                     const SparseBlockStructuredMatrix* B, double alpha,
                                     double beta) {
  /*     Check the compatibility of the number and the sizes of blocks */
  int compat = SBM_check_compatibility_for_add(A, B);
  if (!compat) {
    numerics_error_log("SBM_add", "Non compatible matrices or blocks sizes.\n");
    return NULL;
  }
  SparseBlockStructuredMatrix* C = SBM_calloc_for_add(A, B);
  SBM_add_without_allocation(A, B, alpha, beta, C, 0.0);

  return C;
}

static struct SBM_index_by_column* SBM_index_by_column_new(void) {
  struct SBM_index_by_column* p =
      (struct SBM_index_by_column*)malloc(sizeof(struct SBM_index_by_column));
  p->filled3 = 0;
  p->filled4 = 0;
  p->index3_data = NULL;
  p->index4_data = NULL;
  p->blockMap = NULL;
  return p;
}
static struct SBM_index_by_column* SBM_index_by_column_free(struct SBM_index_by_column* p) {
  if (p->index3_data) {
    free(p->index3_data);
    p->index3_data = NULL;
  }
  if (p->index4_data) {
    free(p->index4_data);
    p->index4_data = NULL;
  }
  if (p->blockMap) {
    free(p->blockMap);
    p->blockMap = NULL;
  }
  free(p);
  p = NULL;
  return p;
}

static void SBM_index_by_column_compute(const SparseBlockStructuredMatrix* const M,
                                        struct SBM_index_by_column* SBM_index_by_column_M) {
  SBM_index_by_column_M->filled3 = M->blocknumber1 + 1;
  SBM_index_by_column_M->index3_data = NA_alloc(SBM_index_by_column_M->filled3);
  ;

  SBM_index_by_column_M->filled4 = M->nbblocks;
  SBM_index_by_column_M->index4_data = NA_alloc(SBM_index_by_column_M->filled4);
  ;

  int blockNumM = 0;
  SBM_index_by_column_M->index3_data[0] = 0;
  SBM_index_by_column_M->blockMap = NA_alloc(SBM_index_by_column_M->filled4);
  int currentRowNumberofM;
  int currentColNumberofM;
  int colNumberofM;
  for (currentColNumberofM = 0; currentColNumberofM < SBM_index_by_column_M->filled3 - 1;
       ++currentColNumberofM) {
    SBM_index_by_column_M->index3_data[currentColNumberofM + 1] =
        SBM_index_by_column_M->index3_data[currentColNumberofM];

    for (currentRowNumberofM = 0; currentRowNumberofM < M->filled1 - 1;
         ++currentRowNumberofM) {
      for (int blockNum = M->index1_data[currentRowNumberofM];
           blockNum < M->index1_data[currentRowNumberofM + 1]; ++blockNum) {
        assert(blockNum < M->filled2);
        colNumberofM = M->index2_data[blockNum];
        if (colNumberofM == currentColNumberofM) {
          assert(blockNumM < M->nbblocks);
          SBM_index_by_column_M->index3_data[currentColNumberofM + 1]++;
          SBM_index_by_column_M->index4_data[blockNumM] = currentRowNumberofM;
          SBM_index_by_column_M->blockMap[blockNumM] = blockNum;
          blockNumM++;
        }
      }
    }
  }
}

static int SBM_check_compatibility_for_multiply(const SparseBlockStructuredMatrix* const A,
                                                const SparseBlockStructuredMatrix* const B) {
  DEBUG_BEGIN(" SBM_check_compatibility_for_gemm(...)\n");
  CHECK_NULL(A);
  CHECK_NULL(B);

  /*     Check the compatibility of size of matrices */
  assert(A->blocksize0);
  assert(A->blocksize1);
  assert(B->blocksize0);
  assert(B->blocksize1);

  assert(A->blocksize1[A->blocknumber1 - 1] == B->blocksize0[B->blocknumber0 - 1]);

  /*     Check the compatibility of the number and the sizes of blocks */
  int compat = 1;

  if (A->blocknumber1 != B->blocknumber0) compat = 0; /* Compatibility of number of blocks */

  for (int i = 0; i < A->blocknumber1; i++) {
    if (A->blocksize1[i] != B->blocksize0[i])
      compat = 0; /* Compatibility of sizes of blocks */
  }

  DEBUG_PRINTF("compat = %i \n", compat);
  DEBUG_END("SBM_check_compatibility_for_gemm(...)\n");
  return compat;
}

static SparseBlockStructuredMatrix* SBM_calloc_multiply(
    const SparseBlockStructuredMatrix* const A, const SparseBlockStructuredMatrix* const B,
    struct SBM_index_by_column* SBM_index_by_column_B) {
  SparseBlockStructuredMatrix* C = SBM_new();

  C->blocknumber0 = A->blocknumber0;
  C->blocknumber1 = B->blocknumber1;
  C->blocksize0 = NA_alloc(C->blocknumber0);
  C->blocksize1 = NA_alloc(C->blocknumber1);
  for (int i = 0; i < C->blocknumber0; i++) C->blocksize0[i] = A->blocksize0[i];
  for (int j = 0; j < C->blocknumber1; j++) C->blocksize1[j] = B->blocksize1[j];

  int currentRowNumberofA;

  int colNumberAA;
  int rowNumberBB;
  C->nbblocks = 0;
  C->filled2 = 0;
  /*     \warning The implementation is chosen to optimize cpu effort rather than memory.
   * Otherwise a two loops are needed */
  int nbblocksmax = A->blocknumber0 * B->blocknumber1;

  double** Cblocktmp = (double**)malloc((size_t)nbblocksmax * sizeof(double*));
  int* Cindex2_datatmp = NA_alloc(nbblocksmax);
  C->filled1 = C->blocknumber0 + 1;
  C->index1_data = NA_alloc(C->filled1);
  C->index1_data[0] = 0;
  for (currentRowNumberofA = 0; currentRowNumberofA < A->filled1 - 1; ++currentRowNumberofA) {
    C->index1_data[currentRowNumberofA + 1] = C->index1_data[currentRowNumberofA];
    int Cblosksize0 = A->blocksize0[currentRowNumberofA];
    if (currentRowNumberofA != 0) Cblosksize0 -= A->blocksize0[currentRowNumberofA - 1];
    for (int currentColNumberofB = 0; currentColNumberofB < SBM_index_by_column_B->filled3 - 1;
         ++currentColNumberofB) {
      int BlockCexists = 0;

      for (int blockNumAA = A->index1_data[currentRowNumberofA];
           blockNumAA < A->index1_data[currentRowNumberofA + 1]; ++blockNumAA) {
        assert(blockNumAA < A->filled2);
        colNumberAA = A->index2_data[blockNumAA];

        for (int blockNumBB = SBM_index_by_column_B->index3_data[currentColNumberofB];
             blockNumBB < SBM_index_by_column_B->index3_data[currentColNumberofB + 1];
             ++blockNumBB) {
          rowNumberBB = SBM_index_by_column_B->index4_data[blockNumBB];
          if (rowNumberBB == colNumberAA) {
            BlockCexists = 1;
            /*           printf("C block number %d exists for %d %d ",C->nbblocks,
             * currentRowNumberofA, currentColNumberofB ); */

            int Cblocksize1 = B->blocksize1[currentColNumberofB];
            if (currentColNumberofB != 0)
              Cblocksize1 -= B->blocksize1[currentColNumberofB - 1];
            /*           printf("of size %dX%d\n",Cblosksize0,Cblocksize1  ); */
            Cblocktmp[C->nbblocks] = NV_calloc(Cblosksize0 * Cblocksize1);
            for (int i = 0; i < Cblosksize0 * Cblocksize1; i++)
              Cblocktmp[C->nbblocks][i] = 0.0;

            C->index1_data[currentRowNumberofA + 1]++;
            Cindex2_datatmp[C->nbblocks] = currentColNumberofB;
            C->nbblocks++;
            C->filled2++;

            break;
          };
        }
        if (BlockCexists) break;
      }
    }
  }
  assert(C->nbblocks == C->filled2);
  C->block = (double**)malloc((size_t)C->nbblocks * sizeof(double*));
  C->index2_data = NA_alloc(C->nbblocks);

  for (int i = 0; i < C->nbblocks; i++) C->block[i] = Cblocktmp[i];
  /*   for (i =0 ; i <C->nbblocks; i++)   */
  /*       { */
  /*    C->block[i] =  NV_alloc(C->blocksize0[i]*C->blocksize1[i]); */
  /*    for (j = 0; j<C->blocksize0[i]*C->blocksize1[i]; j++) C->block[i][j]=0.0; */
  /*       } */

  for (int i = 0; i < C->nbblocks; i++) C->index2_data[i] = Cindex2_datatmp[i];
  free(Cblocktmp);
  free(Cindex2_datatmp);

  return C;
}
SparseBlockStructuredMatrix* SBM_zero_matrix_for_multiply(
    const SparseBlockStructuredMatrix* const A, const SparseBlockStructuredMatrix* const B) {
  DEBUG_BEGIN("SBM_zero_matrix_for_multiply\n");
  if (!A || !B) return NULL;

  /*     Check the compatibility of the number and the sizes of blocks */
  int compat = SBM_check_compatibility_for_multiply(A, B);
  if (!compat) {
    numerics_error_log("SBM_zero_matrix_for_multiply",
                       "Non compatible matrices or blocks sizes.\n");
    return NULL;
  }

  /* indexation of B by column */
  struct SBM_index_by_column* B_index_by_column = SBM_index_by_column_new();
  SBM_index_by_column_compute(B, B_index_by_column);

  /* allocation of C */
  SparseBlockStructuredMatrix* C = SBM_calloc_multiply(A, B, B_index_by_column);

  SBM_index_by_column_free(B_index_by_column);

  DEBUG_END("SBM_zero_matrix_for_multiply\n");

  return C;
}
SparseBlockStructuredMatrix* SBM_multiply(const SparseBlockStructuredMatrix* const A,
                                          const SparseBlockStructuredMatrix* const B) {
  DEBUG_BEGIN("SBM_multiply\(...)\n");
  if (!A || !B) return NULL;

  /*     Check the compatibility of the number and the sizes of blocks */
  int compat = SBM_check_compatibility_for_multiply(A, B);
  if (!compat) {
    numerics_error_log("SBM_multiply", "Non compatible matrices or blocks sizes.\n");
    return NULL;
  }

  /* indexation of B by column */
  struct SBM_index_by_column* B_index_by_column = SBM_index_by_column_new();
  SBM_index_by_column_compute(B, B_index_by_column);

  /* allocation of C */
  SparseBlockStructuredMatrix* C = SBM_calloc_multiply(A, B, B_index_by_column);

  int Bfilled3 = B_index_by_column->filled3;
  int* Bindex3_data = B_index_by_column->index3_data;
  /* int Bfilled4 =  B_index_by_column->filled4; */
  int* Bindex4_data = B_index_by_column->index4_data;
  int* blockMap = B_index_by_column->blockMap;

  double alpha = 1.0;
  double beta = 1.0; /* We assume that C is zero */

  int colNumberAA;
  int rowNumberBB;

  int Cnbblocks = 0;
  bool first_Cblock = true;

  for (int currentRowNumberofA = 0; currentRowNumberofA < A->filled1 - 1;
       ++currentRowNumberofA) {
    int Ablocksize0 = A->blocksize0[currentRowNumberofA];
    if (currentRowNumberofA != 0) Ablocksize0 -= A->blocksize0[currentRowNumberofA - 1];

    for (int currentColNumberofB = 0; currentColNumberofB < Bfilled3 - 1;
         ++currentColNumberofB) {
      DEBUG_PRINTF("\n computation of the block of C(%d,%d)\n", currentRowNumberofA,
                   currentColNumberofB);
      int Bblocksize1 = B->blocksize1[currentColNumberofB];
      if (currentColNumberofB != 0) Bblocksize1 -= B->blocksize1[currentColNumberofB - 1];
      /*           printf("of size %dX%d\n",Ablocksize0,Bblocksize1  ); */
      bool CblockFound = false; /* true once  C block for (row,col) pair is identified */

      for (int blockNumAA = A->index1_data[currentRowNumberofA];
           blockNumAA < A->index1_data[currentRowNumberofA + 1]; ++blockNumAA) {
        assert(blockNumAA < A->filled2);
        colNumberAA = A->index2_data[blockNumAA];
        DEBUG_PRINTF("blockNumAA = %d, colNumberAA = %d\n", blockNumAA, colNumberAA);

        for (int blockNumBB = Bindex3_data[currentColNumberofB];
             blockNumBB < Bindex3_data[currentColNumberofB + 1]; ++blockNumBB) {
          rowNumberBB = Bindex4_data[blockNumBB];
          DEBUG_PRINTF("blockNumBB = %d, rowNumberBB = %d\n", blockNumBB, rowNumberBB);
          DEBUG_PRINTF("blocMap[blockNumBB] = %d, rowNumberBB = %d\n", blockMap[blockNumBB],
                       rowNumberBB);

          if (rowNumberBB == colNumberAA) {
            if (!CblockFound) {
              if (!first_Cblock) Cnbblocks++;
              first_Cblock = false;
              CblockFound = true;
            }
            assert(Cnbblocks < C->nbblocks);
            /*           printf("Compute C block number %d for %d %d ",
             * Cnbblocks,currentRowNumberofA, currentColNumberofB ); */

            int Ablocksize1 = A->blocksize1[colNumberAA];
            if (colNumberAA != 0) Ablocksize1 -= A->blocksize1[colNumberAA - 1];

            int Bblocksize0 = B->blocksize0[rowNumberBB];
            if (rowNumberBB != 0) Bblocksize0 -= B->blocksize0[rowNumberBB - 1];

            DEBUG_PRINTF(
                "Contribution of the product of blocks matrices A(%d,%d) (block number %d) "
                "and B(%d,%d) (block number %d) of  sizes %dX%d by %dX%d\n",
                currentRowNumberofA, colNumberAA, blockNumAA, rowNumberBB, currentColNumberofB,
                blockMap[blockNumBB], Ablocksize0, Ablocksize1, Bblocksize0, Bblocksize1);

            assert(Ablocksize1 == Bblocksize0);

            /*            printf("DGEMM call\n"); */
            blasint A_block_size0_blas = Ablocksize0;
            blasint A_block_size1_blas = Ablocksize1;
            blasint B_block_size0_blas = Bblocksize0;
            blasint B_block_size1_blas = Bblocksize1;
            cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, A_block_size0_blas,
                        B_block_size1_blas, A_block_size1_blas, alpha, A->block[blockNumAA],
                        A_block_size0_blas, B->block[blockMap[blockNumBB]], B_block_size0_blas,
                        beta, C->block[Cnbblocks], A_block_size0_blas);

            DEBUG_EXPR(NM_dense_display(A->block[blockNumAA], Ablocksize0, Ablocksize1, 0););
            DEBUG_EXPR(NM_dense_display(B->block[blockMap[blockNumBB]], Bblocksize0,
                                        Bblocksize1, 0););
            DEBUG_EXPR(NM_dense_display(C->block[Cnbblocks], Ablocksize0, Bblocksize1, 0););

            /*           for (i=0;i<Ablocksize0;i++) */
            /*        { */
            /*            for (j=0;j<Bblocksize1;j++)  { */
            /*         printf("C->block[%d](%d,%d) = %f\n",Cnbblocks,i,j,
             * C->block[Cnbblocks][i+j*Ablocksize0]); */
            /*            } */
            /*        } */

          }; /* printf("\n"); */

        } /*  printf("\n"); */
      }
    }
  }

  assert((Cnbblocks + 1) == C->nbblocks);

  SBM_index_by_column_free(B_index_by_column);

  /* SBM_print(C); */

  DEBUG_END("SBM_multiply\(...)\n");
  return C;
}
#ifndef NDEBUG
static int SBM_check_C_for_gemm(const SparseBlockStructuredMatrix* const A,
                                const SparseBlockStructuredMatrix* const B,
                                SparseBlockStructuredMatrix* C,
                                struct SBM_index_by_column* SBM_index_by_column_B) {
  DEBUG_BEGIN("SBM_check_C_for_gemm(...)\n");

  CHECK_NULL(A);
  CHECK_NULL(B);
  CHECK_NULL(C);

  /*     Check the compatibility of size of matrices */
  assert(A->blocksize0);
  assert(A->blocksize1);
  assert(B->blocksize0);
  assert(B->blocksize1);
  assert(C->blocksize0);
  assert(C->blocksize1);

  assert(A->blocksize1[A->blocknumber1 - 1] == B->blocksize0[B->blocknumber0 - 1]);

  /*     Check the compatibility of the number and the sizes of blocks */

  if (!C) {
    return 0;
  } else {
    if (C->blocknumber0 != A->blocknumber0) {
      DEBUG_PRINT("blocknumber0 are not consistent\n");
      return 0;
    }
    if (C->blocknumber1 != B->blocknumber1) {
      DEBUG_PRINT("blocknumber1 are not consistent\n");
      return 0;
    }
  }

  int currentRowNumberofA;

  int colNumberAA;
  int rowNumberBB;

  for (currentRowNumberofA = 0; currentRowNumberofA < A->filled1 - 1; ++currentRowNumberofA) {
    if (C->blocksize0[currentRowNumberofA] != A->blocksize0[currentRowNumberofA]) {
      DEBUG_PRINTF("C->blocksize0[%d] is not consistent with A->blocksize0[%d]\n",
                   currentRowNumberofA, currentRowNumberofA);
      return 0;
    }
#ifdef DEBUG_MESSAGES
    int Cblocksize0 = A->blocksize0[currentRowNumberofA];
    if (currentRowNumberofA != 0) Cblocksize0 -= A->blocksize0[currentRowNumberofA - 1];
#endif
    for (int currentColNumberofB = 0; currentColNumberofB < SBM_index_by_column_B->filled3 - 1;
         ++currentColNumberofB) {
      DEBUG_PRINT("\n");
      DEBUG_PRINTF("check for the block of C(%d,%d)\n", currentRowNumberofA,
                   currentColNumberofB);
      int BlockCexists = 0;

      if (C->blocksize1[currentColNumberofB] != B->blocksize1[currentColNumberofB]) {
        DEBUG_PRINTF("C->blocksize1[%d] is not consistent with B->blocksize1[%d]\n",
                     currentRowNumberofA, currentRowNumberofA);
        return 0;
      }
      for (int blockNumAA = A->index1_data[currentRowNumberofA];
           blockNumAA < A->index1_data[currentRowNumberofA + 1]; ++blockNumAA) {
        assert(blockNumAA < A->filled2);
        colNumberAA = A->index2_data[blockNumAA];

        for (int blockNumBB = SBM_index_by_column_B->index3_data[currentColNumberofB];
             blockNumBB < SBM_index_by_column_B->index3_data[currentColNumberofB + 1];
             ++blockNumBB) {
          rowNumberBB = SBM_index_by_column_B->index4_data[blockNumBB];

          if (rowNumberBB == colNumberAA) {
            BlockCexists = 1;
#ifdef DEBUG_MESSAGES
            int Cblocksize1 = B->blocksize1[currentColNumberofB];
            if (currentColNumberofB != 0)
              Cblocksize1 -= B->blocksize1[currentColNumberofB - 1];
#endif
            DEBUG_PRINTF("C block number is needed for %d %d of size %dX%d\n",
                         currentRowNumberofA, currentColNumberofB, Cblocksize0, Cblocksize1);

            /* search for the block */
            int C_blockNum = 0;
            int block_C_found = 0;
            /* find the correct blockNum is C */
            for (int blockNumCC = C->index1_data[currentRowNumberofA];
                 blockNumCC < C->index1_data[currentRowNumberofA + 1]; ++blockNumCC) {
              if (C->index2_data[blockNumCC] == currentColNumberofB) {
                C_blockNum = blockNumCC;
                block_C_found = 1;
                DEBUG_PRINTF(
                    "Block in C (number %d ) is found with corresponding row %d and col "
                    "%d\n",
                    C_blockNum, currentRowNumberofA, currentColNumberofB);
              }
            }
            if (!block_C_found) {
              DEBUG_PRINTF(
                  "Block in C (number %d ) is found with corresponding row %d and col %d\n",
                  C_blockNum, currentRowNumberofA, currentColNumberofB);
              return 0;
            }

            if (!C->block[C_blockNum]) {
              DEBUG_PRINTF("Block in C (number %d ) is found but not allocated\n", C_blockNum);
              return 0;
            }

            break;
          };
        }
        if (BlockCexists) break;
      }
    }
  }

  DEBUG_END("SBM_check_C_for_gemm(...)\n");
  return 1;
}
#endif

void SBM_gemm_without_allocation(double alpha, const SparseBlockStructuredMatrix* const A,
                                 const SparseBlockStructuredMatrix* const B, double beta,
                                 SparseBlockStructuredMatrix* C) {
  DEBUG_BEGIN("SBM_gemm_without_allocation\(...)\n");

  /*  Check the compatibility of the number and the sizes of blocks */
  assert(SBM_check_compatibility_for_multiply(A, B));

  struct SBM_index_by_column* B_index_by_column = SBM_index_by_column_new();
  SBM_index_by_column_compute(B, B_index_by_column);

  /*  Check the memory allocation in C */
  assert(SBM_check_C_for_gemm(A, B, C, B_index_by_column));

  int Bfilled3 = B_index_by_column->filled3;
  int* Bindex3_data = B_index_by_column->index3_data;
  /* int Bfilled4 =  B_index_by_column->filled4; */
  int* Bindex4_data = B_index_by_column->index4_data;
  int* blockMap = B_index_by_column->blockMap;

  int colNumberAA;
  int rowNumberBB;

  int C_blockNum = -1;
  for (int currentRowNumberofA = 0; currentRowNumberofA < A->filled1 - 1;
       ++currentRowNumberofA) {
    int Ablocksize0 = A->blocksize0[currentRowNumberofA];
    if (currentRowNumberofA != 0) Ablocksize0 -= A->blocksize0[currentRowNumberofA - 1];
    for (int currentColNumberofB = 0; currentColNumberofB < Bfilled3 - 1;
         ++currentColNumberofB) {
      DEBUG_PRINTF("\n computation of the block of C(%d,%d)\n", currentRowNumberofA,
                   currentColNumberofB);

      int Bblocksize1 = B->blocksize1[currentColNumberofB];
      if (currentColNumberofB != 0) Bblocksize1 -= B->blocksize1[currentColNumberofB - 1];
      int CblockPassed = 1;
      double local_beta = beta;
      for (int blockNumAA = A->index1_data[currentRowNumberofA];
           blockNumAA < A->index1_data[currentRowNumberofA + 1]; ++blockNumAA) {
        assert(blockNumAA < A->filled2);
        colNumberAA = A->index2_data[blockNumAA];
        DEBUG_PRINTF("blockNumAA = %d, colNumberAA = %d\n", blockNumAA, colNumberAA);

        for (int blockNumBB = Bindex3_data[currentColNumberofB];
             blockNumBB < Bindex3_data[currentColNumberofB + 1]; ++blockNumBB) {
          rowNumberBB = Bindex4_data[blockNumBB];
          DEBUG_PRINTF("blockNumBB = %d, rowNumberBB = %d\n", blockNumBB, rowNumberBB);
          DEBUG_PRINTF("blocMap[blockNumBB] = %d, rowNumberBB = %d\n", blockMap[blockNumBB],
                       rowNumberBB);

          if (rowNumberBB == colNumberAA) {
            /* search for the block */
            if (CblockPassed) {
              CblockPassed = 0;
              C_blockNum = -1;
              /* find the correct blockNum is C */
              for (int blockNumCC = C->index1_data[currentRowNumberofA];
                   blockNumCC < C->index1_data[currentRowNumberofA + 1]; ++blockNumCC) {
                if (C->index2_data[blockNumCC] == currentColNumberofB) {
                  C_blockNum = blockNumCC;
                  DEBUG_PRINTF(
                      "Block in C (number %d ) is found with corresponding row %d and col "
                      "%d\n",
                      C_blockNum, currentRowNumberofA, currentColNumberofB);
                }
              }
            }
            assert(C_blockNum >= 0);

            /*           printf("of size %dX%d\n",Ablocksize0,Bblocksize1  ); */

            int Ablocksize1 = A->blocksize1[colNumberAA];
            if (colNumberAA != 0) Ablocksize1 -= A->blocksize1[colNumberAA - 1];

            int Bblocksize0 = B->blocksize0[rowNumberBB];
            if (rowNumberBB != 0) Bblocksize0 -= B->blocksize0[rowNumberBB - 1];

            DEBUG_PRINTF(
                "Contribution of the product of blocks matrices A(%d,%d) (block number %d) "
                "and B(%d,%d) (block number %d) of  sizes %dX%d by %dX%d\n",
                currentRowNumberofA, colNumberAA, blockNumAA, rowNumberBB, currentColNumberofB,
                blockMap[blockNumBB], Ablocksize0, Ablocksize1, Bblocksize0, Bblocksize1);

            assert(Ablocksize1 == Bblocksize0);

            /*            printf("DGEMM call\n"); */
            blasint A_block_size0_blas = Ablocksize0;
            blasint A_block_size1_blas = Ablocksize1;
            blasint B_block_size0_blas = Bblocksize0;
            blasint B_block_size1_blas = Bblocksize1;

            cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, A_block_size0_blas,
                        B_block_size1_blas, A_block_size1_blas, alpha, A->block[blockNumAA],
                        A_block_size0_blas, B->block[blockMap[blockNumBB]], B_block_size0_blas,
                        local_beta, C->block[C_blockNum], A_block_size0_blas);
            local_beta = 1.0;
            DEBUG_EXPR(NM_dense_display(A->block[blockNumAA], Ablocksize0, Ablocksize1, 0););
            DEBUG_EXPR(NM_dense_display(B->block[blockMap[blockNumBB]], Bblocksize0,
                                        Bblocksize1, 0););
            DEBUG_EXPR(NM_dense_display(C->block[C_blockNum], Ablocksize0, Bblocksize1, 0););
          }
        }
      }
    }
  }

  SBM_index_by_column_free(B_index_by_column);

  DEBUG_END("SBM_gemm_without_allocation\(...)\n")
}
void SBM_row_prod(int sizeX, int sizeY, int currentRowNumber,
                  const SparseBlockStructuredMatrix* const A, const double* const x, double* y,
                  int init) {
  /*
     Product (Row of blocks of a SparseMat) - vector, y = rowA*x (init
     = 1 = true) or y += rowA*x (init = 0 = false)
  */

  assert(A);
  assert(x);
  assert(y);

  /* Checks sizes */
  assert((int)sizeX == A->blocksize1[A->blocknumber1 - 1]);

  /* Column (block) position of the current block*/
  int colNumber = 0;

  /* Check if currentRowNumber fits with A dimensions */
  assert(currentRowNumber <= A->blocknumber0);

  /* Get dim (rows) of the current block */
  int nbRows = (int)sizeY;

  /* if this is important, move it into a function --xhub */
  /*
    assert(
    {
      nbRows = A->blocksize0[currentRowNumber];
      if(currentRowNumber!=0)
        nbRows -= A->blocksize0[currentRowNumber-1];
      nbRows ==sizeY;
    }); */

  /* Set y to 0, if required */
  if (init == 1) cblas_dscal(sizeY, 0.0, y, 1);

  /* Loop over all non-null blocks
     Works whatever the ordering order of the block is, in A->block
     But it requires a set to 0 of all y components
  */

  for (int blockNum = A->index1_data[currentRowNumber];
       blockNum < A->index1_data[currentRowNumber + 1]; ++blockNum) {
    /* Get row/column position of the current block */
    colNumber = A->index2_data[blockNum];

    /* Get dim(columns) of the current block */
    int nbColumns = A->blocksize1[colNumber];
    if (colNumber != 0) nbColumns -= A->blocksize1[colNumber - 1];

    /* Get position in x of the sub-block multiplied by A sub-block */
    /* Position of the sub-block of x multiplied by the sub-block of A */
    int posInX = 0;
    if (colNumber != 0) posInX += A->blocksize0[colNumber - 1];
    /* Computes y[] += currentBlock*x[] */
    cblas_dgemv(CblasColMajor, CblasNoTrans, nbRows, nbColumns, 1.0, A->block[blockNum],
                nbRows, &x[posInX], 1, 1.0, y, 1);
  }
}
void SBM_row_prod_no_diag(int sizeX, int sizeY, int currentRowNumber,
                          const SparseBlockStructuredMatrix* const A, const double* const x,
                          double* y, int init) {
  /*
     If: A is a SparseBlockStructuredMatrix matrix, Aij a block at row
     i and column j (Warning: i and j are indices of block position,
     not scalar component positions)

     Then SBM_row_prod_no_diag computes y = sum for i not equal to j of
     Aij.xj over a row of blocks (or += if init = false)

     currentRowNumber represents the position (block number) of the
     required line of blocks in the matrix A.

  */

  /* Column (block) position of the current block*/
  int colNumber = 0;

  /* Number of rows/columns of the current block */
  int nbRows, nbColumns;

  /* Position of the sub-block of x multiplied by the sub-block of
   * A */
  int posInX = 0;

  /* Look for the first element of the wanted row */

  /* Assertions */
  assert(A);
  assert(x);
  assert(y);
  assert((int)sizeX == A->blocksize1[A->blocknumber1 - 1]);
  assert(currentRowNumber <= A->blocknumber0);

  /* Get dim (rows) of the current block */
  nbRows = (int)sizeY;

  /*  if this is important, move it into a function --xhub */
  /*   assert(
    {
      nbRows = A->blocksize0[currentRowNumber];
      if(currentRowNumber!=0)
        nbRows -= A->blocksize0[currentRowNumber-1];
      nbRows == sizeY ;
    });*/

  /* Set y to 0, if required */
  if (init == 1) cblas_dscal(sizeY, 0.0, y, 1);

  /* Loop over all non-null blocks. Works whatever the ordering order
     of the block is, in A->block, but it requires a set to 0 of all y
     components
  */
  for (int blockNum = A->index1_data[currentRowNumber];
       blockNum < A->index1_data[currentRowNumber + 1]; ++blockNum) {
    /* Get row/column position of the current block */
    colNumber = A->index2_data[blockNum];

    /* Computes product only for extra diagonal blocks */
    if (colNumber != currentRowNumber) {
      /* Get dim(columns) of the current block */
      nbColumns = A->blocksize1[colNumber];
      if (colNumber != 0) nbColumns -= A->blocksize1[colNumber - 1];

      /* Get position in x of the sub-block multiplied by A sub-block */
      posInX = 0;
      if (colNumber != 0) posInX += A->blocksize0[colNumber - 1];
      /* Computes y[] += currentBlock*x[] */
      cblas_dgemv(CblasColMajor, CblasNoTrans, nbRows, nbColumns, 1.0, A->block[blockNum],
                  nbRows, &x[posInX], 1, 1.0, y, 1);
    }
  }
}
/* static int op_counter_mul =0; */
/* static int op_counter_add = 0; */

void SBM_row_prod_no_diag_3x3(int sizeX, int sizeY, int currentRowNumber,
                              const SparseBlockStructuredMatrix* const A, double* const x,
                              double* y) {
  /*
     If: A is a SparseBlockStructuredMatrix matrix, Aij a block at row
     i and column j (Warning: i and j are indices of block position,
     not scalar component positions)

     Then SBM_row_prod_no_diag computes y = sum for i not equal to j of
     Aij.xj over a row of blocks (or += if init = false)

     currentRowNumber represents the position (block number) of the
     required line of blocks in the matrix A.
  */

  /* Number of columns of the current block */
  int nbColumns;

  /* Position of the sub-block of x multiplied by the sub-block of
   * A */
  int posInX = 0;

  /* Look for the first element of the wanted row */

  /* Assertions */
  assert(A);
  assert(x);
  assert(y);
  assert((int)sizeX == A->blocksize1[A->blocknumber1 - 1]);
  assert(currentRowNumber <= A->blocknumber0);

  /* Loop over all non-null blocks. Works whatever the ordering order
     of the block is, in A->block, but it requires a set to 0 of all y
     components
  */
  for (int blockNum = A->index1_data[currentRowNumber];
       blockNum < A->index1_data[currentRowNumber + 1]; ++blockNum) {
    /* Get row/column position of the current block */
    int colNumber = A->index2_data[blockNum];

    /* Computes product only for extra diagonal blocks */
    if (colNumber != currentRowNumber) {
      /* Get dim(columns) of the current block */
      nbColumns = A->blocksize1[colNumber];
      if (colNumber != 0) nbColumns -= A->blocksize1[colNumber - 1];

      /* Get position in x of the sub-block multiplied by A sub-block */
      posInX = 0;
      if (colNumber != 0) posInX += A->blocksize0[colNumber - 1];
      /* Computes y[] += currentBlock*x[] */
      /* cblas_dgemv(CblasColMajor,CblasNoTrans, nbRows, nbColumns, 1.0, A->block[blockNum],
       * nbRows, &x[posInX], 1, 1.0, y, 1); */
      assert((nbColumns == 3));
      (void)nbColumns;  // only used in assertions (NDEBUG)
      mvp3x3(A->block[blockNum], &x[posInX], y);
      /* op_counter_mul += 9 ; */
      /* op_counter_add += 9 ; */
    }
  }
  /* printf("op_counter_mul = %i\t", op_counter_mul); */
  /* printf("op_counter_add = %i\n", op_counter_add); */
}
void SBM_row_prod_no_diag_2x2(int sizeX, int sizeY, int currentRowNumber,
                              const SparseBlockStructuredMatrix* const A, double* const x,
                              double* y) {
  /*
     If: A is a SparseBlockStructuredMatrix matrix, Aij a block at row
     i and column j (Warning: i and j are indices of block position,
     not scalar component positions)

     Then SBM_row_prod_no_diag computes y = sum for i not equal to j of
     Aij.xj over a row of blocks (or += if init = false)

     currentRowNumber represents the position (block number) of the
     required line of blocks in the matrix A.
  */

  /* Number of columns of the current block */
  // int nbColumns;

  /* Position of the sub-block of x multiplied by the sub-block of
   * A */
  // int posInX = 0;

  /* Look for the first element of the wanted row */

  /* Assertions */
  // assert(A);
  // assert(x);
  // assert(y);
  // assert((int)sizeX == A->blocksize1[A->blocknumber1 - 1]);
  // assert(currentRowNumber <= A->blocknumber0);

  /* Loop over all non-null blocks. Works whatever the ordering order
     of the block is, in A->block, but it requires a set to 0 of all y
     components
  */
  for (int blockNum = A->index1_data[currentRowNumber];
       blockNum < A->index1_data[currentRowNumber + 1]; ++blockNum) {
    /* Get row/column position of the current block */
    int colNumber = A->index2_data[blockNum];

    /* Computes product only for extra diagonal blocks */
    if (colNumber != currentRowNumber) {
      /* Get dim(columns) of the current block */
      // nbColumns = A->blocksize1[colNumber];
      // if (colNumber != 0) nbColumns -= A->blocksize1[colNumber - 1];

      /* Get position in x of the sub-block multiplied by A sub-block */
      // posInX = 0;
      // if (colNumber != 0) posInX += A->blocksize0[colNumber - 1];
      /* Computes y[] += currentBlock*x[] */
      /* cblas_dgemv(CblasColMajor,CblasNoTrans, nbRows, nbColumns, 1.0, A->block[blockNum],
       * nbRows, &x[posInX], 1, 1.0, y, 1); */
      // assert((nbColumns == 2));
      mvp2x2(A->block[blockNum], &x[2 * colNumber], y);
    }
  }
}
void SBM_row_prod_no_diag_2x2_permut(int sizeX, int sizeY, int currentRowNumber,
                                     int ignoredCol,
                                     const SparseBlockStructuredMatrix* const A,
                                     double* const x, double* y) {
  for (int blockNum = A->index1_data[currentRowNumber];
       blockNum < A->index1_data[currentRowNumber + 1]; ++blockNum) {
    /* Get row/column position of the current block */
    int colNumber = A->index2_data[blockNum];

    /* Computes product only for extra diagonal blocks */
    if (colNumber != ignoredCol) {
      mvp2x2(A->block[blockNum], &x[2 * colNumber], y);
    }
  }
}
void SBM_row_prod_no_diag_1x1(int sizeX, int sizeY, int currentRowNumber,
                              const SparseBlockStructuredMatrix* const A, double* const x,
                              double* y) {
  /*
     If: A is a SparseBlockStructuredMatrix matrix, Aij a block at row
     i and column j (Warning: i and j are indices of block position,
     not scalar component positions)

     Then SBM_row_prod_no_diag computes y = sum for i not equal to j of
     Aij.xj over a row of blocks (or += if init = false)

     currentRowNumber represents the position (block number) of the
     required line of blocks in the matrix A.

  */

  /* Number of columns of the current block */
  int nbColumns;

  /* Look for the first element of the wanted row */

  /* Assertions */
  assert(A);
  assert(x);
  assert(y);
  assert((int)sizeX == A->blocksize1[A->blocknumber1 - 1]);
  assert(currentRowNumber <= A->blocknumber0);

  /* Loop over all non-null blocks. Works whatever the ordering order
     of the block is, in A->block, but it requires a set to 0 of all y
     components
  */
  for (int blockNum = A->index1_data[currentRowNumber];
       blockNum < A->index1_data[currentRowNumber + 1]; ++blockNum) {
    /* Get row/column position of the current block */
    int colNumber = A->index2_data[blockNum];

    /* Computes product only for extra diagonal blocks */
    if (colNumber != currentRowNumber) {
      /* Get dim(columns) of the current block */
      nbColumns = A->blocksize1[colNumber];
      if (colNumber != 0) nbColumns -= A->blocksize1[colNumber - 1];

      /* Get position in x of the sub-block multiplied by A sub-block */
      int posInX = 0;
      if (colNumber != 0) posInX += A->blocksize0[colNumber - 1];
      /* Computes y[] += currentBlock*x[] */
      /* cblas_dgemv(CblasColMajor,CblasNoTrans, nbRows, nbColumns, 1.0, A->block[blockNum],
       * nbRows, &x[posInX], 1, 1.0, y, 1); */
      assert((nbColumns == 1));
      (void)nbColumns;  // only used in assertions (NDEBUG)
      y[0] += A->block[blockNum][0] * x[posInX];
    }
  }
}

void SBM_write_in_file(const SparseBlockStructuredMatrix* const m, FILE* file) {
  DEBUG_PRINT("printInFileSBM\n");
  assert(m);
  assert(file);
  fprintf(file, "%d\n", m->nbblocks);
  if (m->nbblocks == 0) return;

  fprintf(file, "%d\n", m->blocknumber0);
  fprintf(file, "%d\n", m->blocknumber1);

  assert(m->blocksize0);
  assert(m->blocksize1);
  assert(m->index1_data);
  assert(m->index2_data);

  for (int i = 0; i < m->blocknumber0; i++) {
    fprintf(file, "%d\t", m->blocksize0[i]);
  }
  fprintf(file, "\n");
  for (int i = 0; i < m->blocknumber1; i++) {
    fprintf(file, "%d\t", m->blocksize1[i]);
  }
  fprintf(file, "\n");
  fprintf(file, "%li\n", (long int)m->filled1);
  fprintf(file, "%li\n", (long int)m->filled2);
  for (int i = 0; i < m->filled1; i++) {
    fprintf(file, "%li\t", (long int)m->index1_data[i]);
  }
  fprintf(file, "\n");
  for (int i = 0; i < m->filled2; i++) {
    fprintf(file, "%li\t", (long int)m->index2_data[i]);
  }
  fprintf(file, "\n");

  int currentRowNumber;
  int colNumber;
  int nbRows, nbColumns;
  for (currentRowNumber = 0; currentRowNumber < m->filled1 - 1; ++currentRowNumber) {
    DEBUG_PRINTF("currentRowNumber = %d\n", currentRowNumber);
    DEBUG_PRINTF(" m->index1_data[currentRowNumber] = %d\n", m->index1_data[currentRowNumber]);
    DEBUG_PRINTF(" m->index1_data[currentRowNumber+1] = %d\n",
                 m->index1_data[currentRowNumber + 1]);

    for (int blockNum = m->index1_data[currentRowNumber];
         blockNum < m->index1_data[currentRowNumber + 1]; ++blockNum) {
      assert(blockNum < m->filled2);
      colNumber = m->index2_data[blockNum];
      /* Get dim. of the current block */
      nbRows = m->blocksize0[currentRowNumber];

      if (currentRowNumber != 0) nbRows -= m->blocksize0[currentRowNumber - 1];

      nbColumns = m->blocksize1[colNumber];
      if (colNumber != 0) nbColumns -= m->blocksize1[colNumber - 1];
      // fprintf(file,"block[%d] of size %dX%d\n", blockNum, nbRows,nbColumns);
      fprintf(file, "%d\n", blockNum);
      DEBUG_PRINTF("nbRows * nbColumns = %d\n", (nbRows * nbColumns));
      assert(m->block[blockNum]);
      for (int i = 0; i < nbRows * nbColumns; i++) {
        DEBUG_PRINTF("i = %d, blockNum = %d,  m->block[%d][%d] = %g\n ", i, blockNum, blockNum,
                     i, m->block[blockNum][i]);
        fprintf(file, "%32.24e\n", m->block[blockNum][i]);
      }
    }
  }
}
void SBM_write_in_fileForScilab(const SparseBlockStructuredMatrix* const m, FILE* file) {
  assert(m);
  assert(file);
  fprintf(file, "nbblock = %d;\n", m->nbblocks);
  if (m->nbblocks == 0) return;

  fprintf(file, "blocknumber0 = %d;\n", m->blocknumber0);
  fprintf(file, "blocknumber1 = %d; \n", m->blocknumber1);

  assert(m->blocksize0);
  assert(m->blocksize1);
  assert(m->index1_data);
  assert(m->index2_data);

  fprintf(file, "blocksize0 = [ \t");
  for (int i = 0; i < m->blocknumber0; i++) {
    fprintf(file, "%d\t", m->blocksize0[i]);
  }
  fprintf(file, "];\n");
  fprintf(file, "blocksize1 = [ \t");
  for (int i = 0; i < m->blocknumber1; i++) {
    fprintf(file, "%d\t", m->blocksize1[i]);
  }
  fprintf(file, "];\n");
  fprintf(file, "filled1 = %li;\n", (long int)m->filled1);
  fprintf(file, "filled2 = %li;\n", (long int)m->filled2);

  fprintf(file, "index1_data = [ \t");
  for (int i = 0; i < m->filled1; i++) {
    fprintf(file, "%li\t", (long int)m->index1_data[i]);
  }
  fprintf(file, "];\n");
  fprintf(file, "index2_data = [ \t");
  for (int i = 0; i < m->filled2; i++) {
    fprintf(file, "%li\t", (long int)m->index2_data[i]);
  }
  fprintf(file, "];\n");

  int currentRowNumber;
  int colNumber;
  int nbRows, nbColumns;
  for (currentRowNumber = 0; currentRowNumber < m->filled1 - 1; ++currentRowNumber) {
    for (int blockNum = m->index1_data[currentRowNumber];
         blockNum < m->index1_data[currentRowNumber + 1]; ++blockNum) {
      assert(blockNum < m->filled2);
      colNumber = m->index2_data[blockNum];
      /* Get dim. of the current block */
      nbRows = m->blocksize0[currentRowNumber];

      if (currentRowNumber != 0) nbRows -= m->blocksize0[currentRowNumber - 1];

      nbColumns = m->blocksize1[colNumber];
      if (colNumber != 0) nbColumns -= m->blocksize1[colNumber - 1];
      // fprintf(file,"block[%d] of size %dX%d\n", blockNum, nbRows,nbColumns);
      fprintf(file, "block %d = [ \n", blockNum);

      for (int i = 0; i < nbRows; i++) {
        fprintf(file, "[");
        for (int j = 0; j < nbColumns; j++) {
          fprintf(file, "%32.24e\t ", m->block[blockNum][i + j * nbRows]);
        }
        fprintf(file, "];\n");
      }
      fprintf(file, "];\n");
      /*       for (int i=0;i<nbRows*nbColumns;i++) */
      /*       { */
      /*         fprintf(file,"%32le\n",m->block[blockNum][i]); */
      /*       } */
    }
  }

  fprintf(file, "// Dense version\n");
  int size0 = m->blocksize0[m->blocknumber0 - 1];
  int size1 = m->blocksize1[m->blocknumber1 - 1];
  double* denseMat = NV_alloc(size0 * size1);
  SBM_to_dense(m, denseMat);

  fprintf(file, "data= [");
  for (int i = 0; i < size0; i++) {
    fprintf(file, "[");
    for (int j = 0; j < size1; j++) {
      fprintf(file, "%32.24e,\t ", denseMat[i + j * size0]);
    }
    fprintf(file, "];\n");
  }
  fprintf(file, "]");
  free(denseMat);
}

void SBM_write_in_filename(const SparseBlockStructuredMatrix* const m, const char* filename) {}
SparseBlockStructuredMatrix* SBM_new_from_file(FILE* file) {
  SparseBlockStructuredMatrix* m = SBM_new();

  if (!file) return NULL;
  check_io(fscanf(file, "%d", &m->nbblocks));

  if (m->nbblocks == 0) return NULL;

  check_io(fscanf(file, "%d", &m->blocknumber0));
  check_io(fscanf(file, "%d", &m->blocknumber1));

  m->blocksize0 = NA_alloc(m->blocknumber0);
  m->blocksize1 = NA_alloc(m->blocknumber1);

  for (int i = 0; i < m->blocknumber0; i++) {
    check_io(fscanf(file, "%d", &m->blocksize0[i]));
  }
  for (int i = 0; i < m->blocknumber1; i++) {
    check_io(fscanf(file, "%d", &m->blocksize1[i]));
  }

  int filled1 = 0, filled2 = 0;
  check_io(fscanf(file, "%d", &filled1));
  m->filled1 = filled1;
  check_io(fscanf(file, "%d", &filled2));
  m->filled2 = filled2;
  m->index1_data = NA_alloc(m->filled1);
  m->index2_data = NA_alloc(m->filled2);

  int index1_dataCurrent = 0;
  for (int i = 0; i < m->filled1; i++) {
    check_io(fscanf(file, "%d", &index1_dataCurrent));
    m->index1_data[i] = index1_dataCurrent;
  }
  int index2_dataCurrent = 0;
  for (int i = 0; i < m->filled2; i++) {
    check_io(fscanf(file, "%d", &index2_dataCurrent));
    m->index2_data[i] = index2_dataCurrent;
  }
  m->block = (double**)malloc((size_t)m->nbblocks * sizeof(double*));
  int currentRowNumber;
  int colNumber;
  int nbRows, nbColumns;
  int blockk;
  for (currentRowNumber = 0; currentRowNumber < m->filled1 - 1; ++currentRowNumber) {
    for (int blockNum = m->index1_data[currentRowNumber];
         blockNum < m->index1_data[currentRowNumber + 1]; ++blockNum) {
      assert(blockNum < m->filled2);
      colNumber = m->index2_data[blockNum];
      /* Get dim. of the current block */
      nbRows = m->blocksize0[currentRowNumber];

      if (currentRowNumber != 0) nbRows -= m->blocksize0[currentRowNumber - 1];

      nbColumns = m->blocksize1[colNumber];
      if (colNumber != 0) nbColumns -= m->blocksize1[colNumber - 1];
      // fprintf(file,"block[%d] of size %dX%d\n", blockNum, nbRows,nbColumns);

      check_io(fscanf(file, "%d", &blockk));
      if (blockk != blockNum) {
        printf(
            "Numerics, SparseBlockStructuredMatrix SBM_read_from_file failed, problem in "
            "block "
            "numbering. \n");
      }
      m->block[blockNum] = NV_alloc(nbRows * nbColumns);
      for (int i = 0; i < nbRows * nbColumns; i++) {
        check_io(fscanf(file, "%32le\n", &(m->block[blockNum][i])));
      }
    }
  }
  return m;
}

void SBM_read_from_file(SparseBlockStructuredMatrix* const m, FILE* file) {
  assert(m);
  assert(file);
  check_io(fscanf(file, "%d", &m->nbblocks));

  if (m->nbblocks == 0) return;

  check_io(fscanf(file, "%d", &m->blocknumber0));
  check_io(fscanf(file, "%d", &m->blocknumber1));

  for (int i = 0; i < m->blocknumber0; i++) {
    check_io(fscanf(file, "%d", &m->blocksize0[i]));
  }
  for (int i = 0; i < m->blocknumber1; i++) {
    check_io(fscanf(file, "%d", &m->blocksize1[i]));
  }

  int filled1 = 0, filled2 = 0;
  check_io(fscanf(file, "%d", &filled1));
  m->filled1 = filled1;
  check_io(fscanf(file, "%d", &filled2));
  m->filled2 = filled2;

  int index1_dataCurrent = 0;
  for (int i = 0; i < m->filled1; i++) {
    check_io(fscanf(file, "%d", &index1_dataCurrent));
    m->index1_data[i] = index1_dataCurrent;
  }
  int index2_dataCurrent = 0;
  for (int i = 0; i < m->filled2; i++) {
    check_io(fscanf(file, "%d", &index2_dataCurrent));
    m->index2_data[i] = index2_dataCurrent;
  }
  int currentRowNumber;
  int colNumber;
  int nbRows, nbColumns;
  int blockk;
  for (currentRowNumber = 0; currentRowNumber < m->filled1 - 1; ++currentRowNumber) {
    for (int blockNum = m->index1_data[currentRowNumber];
         blockNum < m->index1_data[currentRowNumber + 1]; ++blockNum) {
      assert(blockNum < m->filled2);
      colNumber = m->index2_data[blockNum];
      /* Get dim. of the current block */
      nbRows = m->blocksize0[currentRowNumber];

      if (currentRowNumber != 0) nbRows -= m->blocksize0[currentRowNumber - 1];

      nbColumns = m->blocksize1[colNumber];
      if (colNumber != 0) nbColumns -= m->blocksize1[colNumber - 1];
      // fprintf(file,"block[%i] of size %dX%d\n", blockNum, nbRows,nbColumns);

      check_io(fscanf(file, "%d", &blockk));
      if (blockk != blockNum) {
        printf(
            "Numerics, SparseBlockStructuredMatrix SBM_read_from_file failed, problem in "
            "block "
            "numbering. \n");
      }

      for (int i = 0; i < nbRows * nbColumns; i++) {
        check_io(fscanf(file, "%32le\n", &(m->block[blockNum][i])));
      }
    }
  }
}
void SBM_read_from_filename(SparseBlockStructuredMatrix* const m, const char* filename) {}
void SBM_clear_pred(SparseBlockStructuredMatrixPred* blmatpred) {
  for (int i = 0; i < blmatpred->nbbldiag; i++) {
    free(blmatpred->indic[i]);
    free(blmatpred->indicop[i]);
    free(blmatpred->submatlcp[i]);
    free(blmatpred->submatlcpop[i]);
    free(blmatpred->ipiv[i]);
    free(blmatpred->subq[i]);
    free(blmatpred->bufz[i]);
    free(blmatpred->newz[i]);
    free(blmatpred->workspace[i]);
  }
  free(blmatpred->indic);
  free(blmatpred->indicop);
  free(blmatpred->submatlcp);
  free(blmatpred->submatlcpop);
  free(blmatpred->ipiv);
  free(blmatpred->sizesublcp);
  free(blmatpred->sizesublcpop);
  free(blmatpred->subq);
  free(blmatpred->bufz);
  free(blmatpred->newz);
  free(blmatpred->workspace);
}

int* SBM_compute_diagonal_block_indices(SparseBlockStructuredMatrix* const M) {
  if (!M) return NULL;
  if (M->diagonal_blocks) return M->diagonal_blocks;

  M->diagonal_blocks = NA_alloc(M->blocksize0[M->blocknumber0 - 1]);
  for (int currentRowNumber = 0; currentRowNumber < M->filled1 - 1; ++currentRowNumber) {
    for (int blockNum = M->index1_data[currentRowNumber];
         blockNum < M->index1_data[currentRowNumber + 1]; ++blockNum) {
      if (M->index2_data[blockNum] == currentRowNumber) {
        M->diagonal_blocks[currentRowNumber] = blockNum;
        break;
      }
      /* Warning: no check if the diagonal block does not exists */
    }
  }
  return M->diagonal_blocks;
}

int SBM_diagonal_block_index(SparseBlockStructuredMatrix* const M, int row) {
  SBM_compute_diagonal_block_indices(M);
  return M->diagonal_blocks[row];

  /* /\* Look for the first block of row number num *\/ */
  /* int pos; */
  /* int firstBlockOfRow = M->index1_data[row]; */

  /* /\* Look at the diagonal block *\/ */
  /* for (pos = (int)firstBlockOfRow; M->index2_data[pos] != row; ++pos, assert(pos <
   * M->filled2)); */

  /* return pos; */
}

bool SBM_entry(SparseBlockStructuredMatrix* M, int row_, int col_, double val) {
  assert(row_ >= 0 && col_ >= 0);
  const int row = (int)row_, col = (int)col_;
  DEBUG_BEGIN("SBM_entry(...)\n");
  DEBUG_PRINTF("row= %d, col =%d, val =%e\n", row, col, val);

  /* find the correct row number of blocks */
  int rowNumber = 0;
  while (M->blocksize0[rowNumber] <= row) {
    rowNumber++;
    if (rowNumber >= M->blocknumber0) {
      numerics_warning("SBM_entry", "The row number (%d) exceeds the size of the matrix",
                       rowNumber);
      DEBUG_END("SBM_entry(...)\n");
      return false;
    }
  }
  DEBUG_PRINTF("rowNumber= %d\n", rowNumber);

  int colNumber = 0;

  while (M->blocksize1[colNumber] <= col) {
    colNumber++;
    if (colNumber >= M->blocknumber1) {
      numerics_warning("SBM_entry", "The col number (%d) exceeds the size of the matrix",
                       colNumber);
      DEBUG_END("SBM_entry(...)\n");
      return false;
    }
  }
  DEBUG_PRINTF("colNumber= %d\n", colNumber);

  for (int blockNum = M->index1_data[rowNumber]; blockNum < M->index1_data[rowNumber + 1];
       ++blockNum) {
    assert(blockNum < M->filled2);
    if (colNumber == M->index2_data[blockNum]) {
      DEBUG_PRINTF("blockNum = %d\n", blockNum);
      /* Get dim. of the current block */
      int nbRows = M->blocksize0[rowNumber];
      int row_pos = row;
      if (rowNumber != 0) {
        nbRows -= M->blocksize0[rowNumber - 1];
        row_pos -= M->blocksize0[rowNumber - 1];
      }
      assert(nbRows > 0);
      assert(row_pos < nbRows);

      int nbColumns = M->blocksize1[colNumber];
      int col_pos = col;
      if (colNumber != 0) {
        nbColumns -= M->blocksize1[colNumber - 1];
        col_pos -= M->blocksize1[colNumber - 1];
      }
      assert(nbColumns > 0);
      assert(col_pos < nbColumns);
      (void)nbColumns;  // only used in assertions (NDEBUG)

      DEBUG_PRINTF("row_pos = %d, col_pos = %d \n", row_pos, col_pos);

      M->block[blockNum][row_pos + col_pos * nbRows] = val;
      DEBUG_END("SBM_entry(...)\n");
      SBM_inc_version(M);
      return true;
    }
  }
  numerics_warning("SBM_entry",
                   "null/non existing block for element to be inserted at pos (%d,%d)\n", row,
                   col);
  DEBUG_END("SBM_entry(...)\n");
  return 0;
}

double SBM_get_value(const SparseBlockStructuredMatrix* const M, int row_, int col_) {
  assert(row_ >= 0 && col_ >= 0);
  const int row = (int)row_, col = (int)col_;
  assert(row < M->blocksize0[M->blocknumber0 - 1]);
  assert(col < M->blocksize1[M->blocknumber1 - 1]);

  /*      Search the row of blocks and the column of blocks */
  int rowblocknumber = M->blocknumber0;
  int colblocknumber = M->blocknumber1;
  bool rowfound = false;
  bool colfound = false;
  int rowpos = 0;
  int colpos = 0;
  int colNumber;

  for (int i = 0; i < M->blocknumber0; i++) {
    if ((row < M->blocksize0[i])) {
      rowblocknumber = i;
      rowpos = row;
      if (i != 0) rowpos -= M->blocksize0[i - 1];
      rowfound = true;
      break;
    }
  }
  if (!rowfound) return 0.0;

  int blockNumber = 0;
  bool blockfound = false;
  for (int j = 0; j < M->blocknumber1; j++) {
    if ((col < M->blocksize1[j])) {
      colblocknumber = j;
      colpos = col;
      if (j != 0) colpos -= M->blocksize1[j - 1];
      colfound = true;

      blockfound = false;
      for (int blockNum = M->index1_data[rowblocknumber];
           blockNum < M->index1_data[rowblocknumber + 1]; ++blockNum) {
        assert(blockNum < M->filled2);

        colNumber = M->index2_data[blockNum];
        if (colblocknumber == colNumber) {
          blockNumber = blockNum;
          blockfound = true;
          break;
        }
      }
      break;
    }
  }

  if (!colfound || !blockfound) return 0.0;

  /* Number of rows/columns of the current block */

  int nbRows = M->blocksize0[rowblocknumber];
  if (rowblocknumber != 0) nbRows -= M->blocksize0[rowblocknumber - 1];
  int nbColumns = M->blocksize1[colblocknumber];
  if (colblocknumber != 0) nbColumns -= M->blocksize1[colblocknumber - 1];
  assert(rowpos < nbRows);
  assert(colpos < nbColumns);
  (void)nbColumns;  // only used in assertions (NDEBUG)

  return M->block[blockNumber][rowpos + colpos * nbRows];
}

// Test the SB matrix structure.
// Useful to avoid reallocation in SBM copy
static bool SBM_has_same_structure(const SparseBlockStructuredMatrix* const A,
                                   const SparseBlockStructuredMatrix* const B) {
  assert(A);
  assert(B);

  if (A->nbblocks != B->nbblocks) return false;
  if (A->blocknumber0 != B->blocknumber0) return false;
  if (A->blocknumber1 != B->blocknumber1) return false;
  if (A->filled1 != B->filled1) return false;
  if (A->filled2 != B->filled2) return false;

  if (memcmp(A->blocksize0, B->blocksize0, (size_t)A->blocknumber0 * sizeof(int)))
    return false;
  if (memcmp(A->blocksize1, B->blocksize1, (size_t)A->blocknumber1 * sizeof(int)))
    return false;
  if (memcmp(A->index1_data, B->index1_data, (size_t)A->filled1 * sizeof(int))) return false;
  if (memcmp(A->index2_data, B->index2_data, (size_t)A->filled2 * sizeof(int))) return false;

  return true;
}

void SBM_copy(const SparseBlockStructuredMatrix* const A, SparseBlockStructuredMatrix* B) {
  assert(A);
  assert(B);

  bool has_common_struct = SBM_has_same_structure(A, B);

  if (!has_common_struct)  // Then reallocation are required ...
  {
    for (int i = 0; i < B->nbblocks; ++i) free(B->block[i]);
    B->block = (double**)realloc(B->block, (size_t)A->nbblocks * sizeof(double*));
    B->nbblocks = A->nbblocks;

    if (B->blocknumber0 < A->blocknumber0) {
      B->blocksize0 = (int*)realloc(B->blocksize0, (size_t)A->blocknumber0 * sizeof(int));
    }
    B->blocknumber0 = A->blocknumber0;
    NA_memcpy(B->blocksize0, A->blocksize0, A->blocknumber0);

    if (B->blocknumber1 < A->blocknumber1) {
      B->blocksize1 = (int*)realloc(B->blocksize1, (size_t)A->blocknumber1 * sizeof(int));
    }
    B->blocknumber1 = A->blocknumber1;
    NA_memcpy(B->blocksize1, A->blocksize1, A->blocknumber1);

    if (B->filled1 < A->filled1) {
      B->index1_data = (int*)realloc(B->index1_data, (size_t)A->filled1 * sizeof(int));
    }
    B->filled1 = A->filled1;
    NA_memcpy(B->index1_data, A->index1_data, A->filled1);

    if (B->filled2 < A->filled2) {
      B->index2_data = (int*)realloc(B->index2_data, (size_t)A->filled2 * sizeof(int));
    }
    B->filled2 = A->filled2;
    NA_memcpy(B->index2_data, A->index2_data, A->filled2);

    if (B->diagonal_blocks) {
      free(B->diagonal_blocks);
      B->diagonal_blocks = NULL;
    }
    if (A->diagonal_blocks) {
      B->diagonal_blocks = NA_alloc(A->blocksize0[A->blocknumber0 - 1]);
    }
  }

  for (int currentRowNumber = 0; currentRowNumber < A->filled1 - 1; ++currentRowNumber) {
    int nbRows = A->blocksize0[currentRowNumber];
    if (currentRowNumber != 0) nbRows -= A->blocksize0[currentRowNumber - 1];

    for (int blockNum = A->index1_data[currentRowNumber];
         blockNum < A->index1_data[currentRowNumber + 1]; ++blockNum) {
      assert(blockNum < A->filled2);
      int colNumber = A->index2_data[blockNum];
      /* Get dim. of the current block */

      int nbColumns = A->blocksize1[colNumber];
      if (colNumber != 0) nbColumns -= A->blocksize1[colNumber - 1];

      if (!has_common_struct) {
        B->block[blockNum] = NV_alloc(nbRows * nbColumns);
      }
      NV_memcpy(B->block[blockNum], A->block[blockNum], nbRows * nbColumns);
    }
  }

  if (A->diagonal_blocks) {
    NA_memcpy(B->diagonal_blocks, A->diagonal_blocks, A->blocksize0[A->blocknumber0 - 1]);
  }
}

void SBM_copy_and_link(const SparseBlockStructuredMatrix* const A,
                       SparseBlockStructuredMatrix* B) {
  assert(A);
  assert(B);
  B->block = (double**)realloc(B->block, (size_t)A->nbblocks * sizeof(double*));
  // Rq: no test on nbblocks, we trust realloc to optimise the behavior, whatever B->nbblocks
  // is
  B->nbblocks = A->nbblocks;

  for (int n = 0; n < A->nbblocks; n++) B->block[n] = A->block[n];

  B->blocksize0 = (int*)realloc(B->blocksize0, (size_t)A->blocknumber0 * sizeof(int));
  B->blocknumber0 = A->blocknumber0;
  NA_memcpy(B->blocksize0, A->blocksize0, A->blocknumber0);

  B->blocksize1 = (int*)realloc(B->blocksize1, (size_t)A->blocknumber1 * sizeof(int));
  B->blocknumber1 = A->blocknumber1;
  NA_memcpy(B->blocksize1, A->blocksize1, A->blocknumber1);

  B->index1_data = (int*)realloc(B->index1_data, (size_t)A->filled1 * sizeof(int));
  B->filled1 = A->filled1;
  NA_memcpy(B->index1_data, A->index1_data, A->filled1);

  B->index2_data = (int*)realloc(B->index2_data, (size_t)A->filled2 * sizeof(int));
  B->filled2 = A->filled2;
  NA_memcpy(B->index2_data, A->index2_data, A->filled2);

  if (B->diagonal_blocks) {
    free(B->diagonal_blocks);
    B->diagonal_blocks = NULL;
  }
  if (A->diagonal_blocks) {
    B->diagonal_blocks = NA_alloc(A->blocksize0[A->blocknumber0 - 1]);
    NA_memcpy(B->diagonal_blocks, A->diagonal_blocks, A->blocksize0[A->blocknumber0 - 1]);
  }
}

int SBM_transpose(const SparseBlockStructuredMatrix* const A, SparseBlockStructuredMatrix* B) {
  CHECK_NULL(A);
  CHECK_NULL(B);
  B->nbblocks = A->nbblocks;
  B->blocknumber0 = A->blocknumber1;
  B->blocknumber1 = A->blocknumber0;
  B->blocksize0 = NA_alloc(B->blocknumber0);
  for (int i = 0; i < B->blocknumber0; i++) B->blocksize0[i] = A->blocksize1[i];
  B->blocksize1 = NA_alloc(B->blocknumber1);
  for (int i = 0; i < B->blocknumber1; i++) B->blocksize1[i] = A->blocksize0[i];

  B->filled1 = A->blocknumber1 + 1;

  B->filled2 = A->filled2;
  B->index1_data = NA_alloc(B->filled1);
  B->index2_data = NA_alloc(B->filled2);

  int* blockMap = NA_alloc(B->filled2);

  int blockNumB = 0;
  bool first_blockB = true;

  B->index1_data[0] = 0;
  for (int currentColNumberofA = 0; currentColNumberofA < A->blocknumber1;
       ++currentColNumberofA) {
    assert(currentColNumberofA + 1 < B->filled1);
    B->index1_data[currentColNumberofA + 1] = B->index1_data[currentColNumberofA];

    for (int currentRowNumberofA = 0; currentRowNumberofA < A->blocknumber0;
         ++currentRowNumberofA) {
      for (int blockNum = A->index1_data[currentRowNumberofA];
           blockNum < A->index1_data[currentRowNumberofA + 1]; ++blockNum) {
        assert(blockNum < B->filled2);
        int colNumberofA = A->index2_data[blockNum];

        if (colNumberofA == currentColNumberofA) {
          if (!first_blockB) blockNumB++;
          first_blockB = false;

          assert(blockNumB < B->nbblocks);
          B->index1_data[currentColNumberofA + 1]++;
          B->index2_data[blockNumB] = currentRowNumberofA;
          blockMap[blockNumB] = blockNum;
        }
      }
    }
  }

#ifdef VERBOSE_DEBUG
  printf("----------------- blockMap ---------------\n");
  for (int i = 0; i < B->filled2; i++) {
    printf("blockMap[%d] = %d\n", i, blockMap[i]);
  }
  printf("----------------- blockMap ---------------\n");
#endif

  B->block = (double**)malloc((size_t)B->nbblocks * sizeof(double*));

  for (int currentRowNumber = 0; currentRowNumber < B->filled1 - 1; ++currentRowNumber) {
    for (int blockNum = B->index1_data[currentRowNumber];
         blockNum < B->index1_data[currentRowNumber + 1]; ++blockNum) {
      assert(blockNum < B->filled2);
      int colNumber = B->index2_data[blockNum];

      /* Get dim. of the current block */
      int nbRows = B->blocksize0[currentRowNumber];
      if (currentRowNumber != 0) nbRows -= B->blocksize0[currentRowNumber - 1];
      int nbColumns = B->blocksize1[colNumber];
      if (colNumber != 0) nbColumns -= B->blocksize1[colNumber - 1];
      int lengthblock = nbRows * nbColumns;
      B->block[blockNum] = NV_alloc(lengthblock);

      for (int i = 0; i < nbRows; i++) {
        for (int j = 0; j < nbColumns; j++) {
          assert(i + j * nbRows < lengthblock);
          assert(j + i * nbColumns < lengthblock);
          B->block[blockNum][i + j * nbRows] = A->block[blockMap[blockNum]][j + i * nbColumns];
        }
      }
    }
  }
  free(blockMap);

  return 0;
}

int SBM_inverse_diagonal_block_matrix_in_place(const SparseBlockStructuredMatrix* M,
                                               int* ipiv) {
  for (int i = 0; i < M->filled1 - 1; i++) {
    int numberofblockperrow = M->index1_data[i + 1] - M->index1_data[i];
    if (numberofblockperrow != 1) {
      CHECK_ARG(
          0, "SparseBlockMatrix : SBM_inverse_diagonal_block_matrix: Not a diagonal block ");
    }
  }
  for (int i = 0; i < M->filled2; i++) {
    if (M->index2_data[i] != i) {
      CHECK_ARG(
          0, "SparseBlockMatrix : SBM_inverse_diagonal_block_matrix: Not a diagonal block ");
    }
  }

  int currentRowNumber;
  int colNumber;
  int nbRows, nbColumns;
  lapack_int infoDGETRF = 0;
  lapack_int infoDGETRI = 0;
  int info = 0;

  lapack_int* lapack_ipiv = (lapack_int*)ipiv;

  for (currentRowNumber = 0; currentRowNumber < M->filled1 - 1; ++currentRowNumber) {
    for (int blockNum = M->index1_data[currentRowNumber];
         blockNum < M->index1_data[currentRowNumber + 1]; ++blockNum) {
      assert(blockNum < M->filled2);
      colNumber = M->index2_data[blockNum];
      /* Get dim. of the current block */
      nbRows = M->blocksize0[currentRowNumber];
      if (currentRowNumber != 0) nbRows -= M->blocksize0[currentRowNumber - 1];
      nbColumns = M->blocksize1[colNumber];
      if (colNumber != 0) nbColumns -= M->blocksize1[colNumber - 1];

      assert(nbRows == nbColumns);

      DGETRF(nbRows, nbColumns, M->block[blockNum], nbRows, lapack_ipiv, &infoDGETRF);
      assert(!infoDGETRF);

      DGETRI(nbRows, M->block[blockNum], nbRows, lapack_ipiv, &infoDGETRI);
      assert(!infoDGETRI);
    }
  }
  if ((!infoDGETRF) || (!infoDGETRI)) info = 0;

  return info;
}

void SBM_to_dense(const SparseBlockStructuredMatrix* const A, double* denseMat) {
  assert(A);
  assert(A->blocksize0);
  assert(A->blocksize1);
  int n = A->blocksize0[A->blocknumber0 - 1];
  int m = A->blocksize1[A->blocknumber1 - 1];

  /*    denseMat = NV_alloc(n*m);  */
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < m; j++) {
      denseMat[i + j * n] = SBM_get_value(A, (int)i, (int)j);
    }
  }
}

int SBM_to_sparse_init_memory(const SparseBlockStructuredMatrix* const A,
                              CSparseMatrix* sparseMat) {
  DEBUG_BEGIN("SBM_to_sparse_init_memory(...)\n")
  CHECK_NULL(A);
  assert(A->blocksize0);
  assert(A->blocksize1);
  int n = A->blocksize0[A->blocknumber0 - 1];
  int m = A->blocksize1[A->blocknumber1 - 1];

  sparseMat->m = n;
  sparseMat->n = m;

  sparseMat->nz = -2; /* csr */
  sparseMat->nzmax = 0;
  sparseMat->p = (CS_INT*)malloc(csint_to_size_t(sparseMat->m + 1) * sizeof(CS_INT));

  /* Loop through row (block) positions */
  for (int currentRowNumber = 0; currentRowNumber < A->filled1 - 1; ++currentRowNumber) {
    for (int blockNum = A->index1_data[currentRowNumber];
         blockNum < A->index1_data[currentRowNumber + 1]; ++blockNum) {
      assert(blockNum < A->filled2);

      /* Column (block) position of the current block*/
      int colNumber = A->index2_data[blockNum];

      /* Get dim. of the current block */
      int nbRows = A->blocksize0[currentRowNumber];

      if (currentRowNumber != 0) nbRows -= A->blocksize0[currentRowNumber - 1];
      int nbColumns = A->blocksize1[colNumber];
      if (colNumber != 0) nbColumns -= A->blocksize1[colNumber - 1];

      sparseMat->nzmax += (nbColumns * nbRows);
    }
  }
  const size_t nzm = csint_to_size_t(sparseMat->nzmax);
  sparseMat->i = (CS_INT*)malloc(nzm * sizeof(CS_INT));
  sparseMat->x = NV_alloc(nzm);
  DEBUG_END("SBM_to_sparse_init_memory(...)\n")
  return 0;
}

sparse_matrix_iterator sparseMatrixBegin(const CSparseMatrix* const sparseMat) {
  if (sparseMat->nz >= 0) {
    sparse_matrix_iterator i = {0, -1, 0, 0, NAN, sparseMat};
    return i;
  } else if (sparseMat->nz == -1) {
    sparse_matrix_iterator i = {0, sparseMat->p[0], 0, 0, NAN, sparseMat};
    return i;
  } else if (sparseMat->nz == -2) {
    sparse_matrix_iterator i = {0, sparseMat->p[0], 0, 0, NAN, sparseMat};
    return i;
  }

  assert(0);
  sparse_matrix_iterator z = {0, 0, 0, 0, NAN, sparseMat};
  return z;
}

int sparseMatrixNext(sparse_matrix_iterator* it) {
  if (it->mat->nz >= 0) /* triplet */
  {
    assert(it->counter2 == -1);

    if (it->counter1 < it->mat->nz) {
      assert(it->counter1 >= 0);

      it->first = it->mat->i[it->counter1];
      it->second = it->mat->p[it->counter1];
      it->third = it->mat->x[it->counter1];

      it->counter1++;

      return 1;
    } else {
      return 0; /* stop */
    }
  } else if (it->mat->nz == -1) /* csc */
  {
    if (it->counter1 < it->mat->n) {
      if (it->counter2 < it->mat->p[it->counter1 + 1]) {
        /* next line */
        assert(it->counter2 >= 0);
        assert(it->counter2 < it->mat->nzmax);

        it->first = it->mat->i[it->counter2];
        it->second = it->counter1;
        it->third = it->mat->x[it->counter2];
        it->counter2++;
        return 1;
      } else {
        /* next column */
        it->counter1++;

        assert(it->counter1 >= 0);
        assert(it->counter1 < (it->mat->n + 1));
        it->counter2 = it->mat->p[it->counter1];

        DEBUG_PRINTF("it->counter1 = %i, it->counter2 = %i\n", (int)it->counter1,
                     (int)it->counter2);

        if (it->counter2 < it->mat->nzmax) {
          assert(it->counter2 >= 0);
          assert(it->counter2 < it->mat->nzmax);

          it->first = it->mat->i[it->counter2];
          it->second = it->counter1;
          it->third = it->mat->x[it->counter2];

          it->counter2++;
          return 1;
        } else {
          return 0; /* stop */
        }
      }
    }
    return 0;                   /* stop */
  } else if (it->mat->nz == -2) /* csr */
  {
    if (it->counter1 < it->mat->m) {
      if (it->counter2 < it->mat->p[it->counter1 + 1]) {
        /* next column */

        assert(it->counter2 >= 0);
        assert(it->counter2 < it->mat->nzmax);

        it->first = it->counter1;
        it->second = it->mat->i[it->counter2];
        it->third = it->mat->x[it->counter2];
        it->counter2++;
        return 1;
      } else {
        /* next line */
        it->counter1++;

        assert(it->counter1 >= 0);
        assert(it->counter1 < (it->mat->m + 1));

        it->counter2 = it->mat->p[it->counter1];

        DEBUG_PRINTF("it->counter1 = %i, it->counter2 = %i\n", (int)it->counter1,
                     (int)it->counter2);

        if (it->counter2 < it->mat->nzmax) {
          assert(it->counter2 >= 0);
          assert(it->counter2 < it->mat->nzmax);

          it->first = it->counter1;
          it->second = it->mat->i[it->counter2];
          it->third = it->mat->x[it->counter2];

          it->counter2++;
          return 1;
        } else {
          return 0; /* stop */
        }
      }
    } else {
      return 0; /* stop */
    }
  }

  assert(0);
  return 0;
}

void SBCM_null(SparseBlockCoordinateMatrix* MC) {
  assert(MC);
  *MC = (SparseBlockCoordinateMatrix){0};
}

SparseBlockCoordinateMatrix* SBCM_new(void) {
  SparseBlockCoordinateMatrix* MC =
      (SparseBlockCoordinateMatrix*)malloc(sizeof(SparseBlockCoordinateMatrix));
  SBCM_null(MC);
  return MC;
}

SparseBlockCoordinateMatrix* SBCM_new_3x3(size_t m, size_t n, size_t nbblocks, size_t* row,
                                          size_t* column, double* block) {
  SparseBlockCoordinateMatrix* MC = SBCM_new();
  MC->blocknumber0 = (int)m; /* block row */
  MC->blocknumber1 = (int)n; /* block column */
  MC->nbblocks = (int)nbblocks;
  MC->row = NA_alloc(nbblocks);
  MC->column = NA_alloc(nbblocks);
  for (int i = 0; i < MC->nbblocks; ++i) {
    MC->row[i] = (int)row[i] - 1;
  }
  for (int i = 0; i < MC->nbblocks; ++i) {
    MC->column[i] = (int)column[i] - 1;
  }
  MC->block = (double**)malloc(sizeof(double*) * nbblocks);
  MC->blocksize0 = NA_alloc(nbblocks);
  MC->blocksize1 = NA_alloc(nbblocks);
  for (int i = 0; i < MC->nbblocks; ++i) {
    MC->blocksize0[i] = 3 * (i + 1);
    MC->blocksize1[i] = 3 * (i + 1);
    MC->block[i] = &block[i * 9];
  }

  return MC;
}

void SBCM_clear_block(SparseBlockCoordinateMatrix* sbm, SBMFreeLevel level) {
  assert(sbm);
  if (sbm->block) {
    for (int i = 0; i < sbm->nbblocks; i++) {
      if (sbm->block[i]) {
        if (level & SBM_FREE_BLOCKS) {
          free(sbm->block[i]);
        }
        sbm->block[i] = NULL;
        // Warning: if not SBM_FREE_BLOCKS, we assume the memory of block[i] is
        // owned and handled elsewhere
      }
    }
    if (level & SBM_FREE_BLOCK_ARRAY) {
      free(sbm->block);
    }
  }
  sbm->block = NULL;
}

void SBCM_clear(SparseBlockCoordinateMatrix* sbm, SBMFreeLevel level) {
  if (!sbm) return;
  if (level & SBM_FREE_SIZES) {
    if (sbm->blocksize0 == sbm->blocksize1) {
      /* same pointer, free only once */
      if (sbm->blocksize0) free(sbm->blocksize0);
    } else {
      if (sbm->blocksize0) free(sbm->blocksize0);
      if (sbm->blocksize1) free(sbm->blocksize1);
    }
    sbm->blocksize0 = NULL;
    sbm->blocksize1 = NULL;
  }

  SBCM_clear_block(sbm, level);

  if (sbm->row) {
    free(sbm->row);
    sbm->row = NULL;
  }

  if (sbm->column) {
    free(sbm->column);
    sbm->column = NULL;
  }
  sbm->blocknumber0 = 0;
  sbm->blocknumber1 = 0;
  sbm->nbblocks = 0;
}

SparseBlockCoordinateMatrix* SBCM_free(SparseBlockCoordinateMatrix* sbm, SBMFreeLevel level) {
  if (!sbm) return NULL;

  SBCM_clear(sbm, level);
  if (level & SBM_FREE_SBM) {
    free(sbm);
  }
  return NULL;
}

/* quite obvious alg but in case of incomprehension see Nathan Bell coo_tocsr */
/* i.e coo.h file under scipy sparsetools */
SparseBlockStructuredMatrix* SBCM_to_SBM(SparseBlockCoordinateMatrix* MC) {
  SparseBlockStructuredMatrix* M = SBM_new();

  M->nbblocks = MC->nbblocks;
  M->filled2 = MC->nbblocks;
  M->blocknumber0 = MC->blocknumber0;
  M->blocknumber1 = MC->blocknumber1;
  M->blocksize0 = MC->blocksize0;
  M->blocksize1 = MC->blocksize1;

  M->index1_data = NA_calloc(M->blocknumber0 + 1);
  M->index2_data = NA_alloc(M->nbblocks);
  M->filled1 = 2;
  for (int i = 0; i < M->nbblocks; ++i) {
    M->index1_data[MC->row[i] + 1]++;
    M->filled1 = ((MC->row[i] + 2) > M->filled1) ? MC->row[i] + 2 : M->filled1;
  }

  for (int i = 1; i < M->blocknumber0 + 1; ++i) {
    M->index1_data[i] += M->index1_data[i - 1];
  }

  M->block = (double**)malloc(sizeof(double*) * (size_t)M->nbblocks);

  for (int i = 0; i < M->nbblocks; ++i) {
    int row = MC->row[i];
    int dest = M->index1_data[row];

    assert(dest < M->nbblocks);
    M->index2_data[dest] = MC->column[i];

    assert(dest < M->nbblocks);
    M->block[dest] = MC->block[i];

    assert(row < (M->blocknumber0 + 1));
    M->index1_data[row]++;
  }

  int last = 0;
  for (int i = 0; i <= M->blocknumber0; i++) {
    int temp = M->index1_data[i];
    M->index1_data[i] = last;
    last = temp;
  }

  return M;
}

int SBM_from_dense(int blocksize_, int n_, int m_, const double* const denseMat,
                   SparseBlockStructuredMatrix* A) {
  assert(blocksize_ >= 0 && n_ >= 0 && m_ >= 0);
  const int blocksize = (int)blocksize_, n = (int)n_, m = (int)m_;
  /* ********************************************* */
  /* First we count the number of non-empty blocks */
  /* ********************************************* */

  int R = blocksize;
  int C = blocksize;

  // Number of rows and columns of blocks
  int n_brow = m / R;  // m = nb of rows
  int n_bcol = n / C;  // n = nb of columns

  int n_blcks = 0;  // Number of non-empty blocks

  /* Array to know if there is a non-empty block at column bj */
  int* blocks = NA_calloc(n_bcol);

  // Index of last non empty line
  int last_nonempty_line = 0;

  /* Loop over rows of blocks */
  for (int bi = 0; bi < n_brow; bi++) {
    /* Loop over lines inside the blockline bi */
    for (int r = 0; r < R; r++) {
      int i = R * bi + r;  // global row index
      /* Go through row nb i */
      for (int j = 0; j < n; j++) {
        int bj = j / C;  // block index

        /* If it's the first time we see this block */
        if ((blocks[bj] != bi + 1) && (denseMat[i + m * j] != 0)) {
          blocks[bj] = bi + 1;      // mark it
          n_blcks++;                // one more block
          last_nonempty_line = bi;  // this block line is non empty
        }
      }
    }
  }

  free(blocks);

  /* **************************** */
  /* Now we define the SBM matrix */
  /* **************************** */

  /* Fill SparseBlockMatrix */
  A->blocknumber0 = n_brow;
  A->blocknumber1 = n_bcol;
  A->diagonal_blocks = NULL;

  A->blocksize0 = NA_alloc(A->blocknumber0);
  A->blocksize1 = NA_alloc(A->blocknumber1);

  for (int i = 0; i < A->blocknumber0; i++) {
    A->blocksize0[i] = (i + 1) * blocksize;
  }

  for (int i = 0; i < A->blocknumber1; i++) {
    A->blocksize1[i] = (i + 1) * blocksize;
  }

  /* Allocate array of blocks. Why not in a single contiguous blocksize * blocksize * nbblocks
   * array ? */
  A->nbblocks = n_blcks;
  if (!A->block) A->block = (double**)malloc((size_t)A->nbblocks * sizeof(double*));
  for (int i = 0; i < A->nbblocks; i++)
    A->block[i] = NV_calloc(blocksize * blocksize);  // all blocks are filled with 0

  /* 6: count non empty lines */
  A->filled1 = last_nonempty_line + 2;  // index (starting at 0) of last nonempty line + 2
  A->filled2 = A->nbblocks;             /* one of them should be deprecated! */

  if (!A->index1_data) A->index1_data = NA_alloc(A->filled1);
  if (!A->index2_data) A->index2_data = NA_alloc(A->filled2);

  A->index1_data[0] = 0;

  double** blocks_again = (double**)malloc((size_t)(n_bcol + 1) * sizeof(double*));
  for (int i = 0; i < n_bcol + 1; i++) blocks_again[i] = NULL;

  n_blcks = 0;

  for (int bi = 0; bi < n_brow; bi++) {
    for (int r = 0; r < R; r++) {
      int i = R * bi + r;            // row index
      for (int j = 0; j < n; j++) {  // go through row i
        int bj = j / C;
        int c = j % C;

        if (denseMat[i + m * j] != 0) {
          if (blocks_again[bj] == NULL) {
            blocks_again[bj] = A->block[n_blcks];
            A->index2_data[n_blcks] = bj;
            n_blcks++;
          }
          // printf("densemat[%d, %d] = %e, goes to block[%d][%d]\n", i, j, denseMat[i + m *
          // j],
          //       bj, r + c * C);
          *(blocks_again[bj] + r + c * C) += denseMat[i + m * j];
        }
      }
    }

    for (int j = 0; j < n; j++) {
      blocks_again[j / C] = NULL;
    }

    A->index1_data[bi + 1] = n_blcks;
  }

  free(blocks_again);

  return 0;
}

int SBM_from_csparse_2(int blocksize_, CSparseMatrix* sparseMat,
                       SparseBlockStructuredMatrix* A) {
  assert(blocksize_ >= 0);
  const int blocksize = (int)blocksize_;
  assert(sparseMat);
  assert(sparseMat->p);
  assert(sparseMat->i);
  assert(sparseMat->x);

  assert(csint_to_int(sparseMat->m) % blocksize == 0);
  assert(csint_to_int(sparseMat->n) % blocksize == 0);

  /* Convert CSparse to CSR format */
  CSparseMatrix* sparseMatcsr = NULL;
  int own_sparseMatcsr = 0;

  if (sparseMat->nz >= 0) {  // triplet
    sparseMatcsr = NM_triplet_to_csr(sparseMat);
    own_sparseMatcsr = 1;
  } else if (sparseMat->nz == -1) {  // csc
    sparseMatcsr = NM_csc_to_csr(sparseMat);
    own_sparseMatcsr = 1;
  } else if (sparseMat->nz == -2) {  // csr
    sparseMatcsr = sparseMat;
    own_sparseMatcsr = 0;
  } else {
    return numerics_error("SBM_from_csparse_2", "Unknown type for the input csparse matrix\n");
  }

  /* ********************************************* */
  /* First we count the number of non-empty blocks */
  /* ********************************************* */

  int R = blocksize;
  int C = blocksize;

  // Number of rows and columns of blocks
  int n_brow = csint_to_int(sparseMatcsr->m) / R;
  int n_bcol = csint_to_int(sparseMatcsr->n) / C;

  int n_blcks = 0;  // Number of non-empty blocks

  /* Array to know if there is a non-empty block at column bj */
  int* blocks = NA_calloc(n_bcol);

  // Index of last non empty line
  int last_nonempty_line = 0;

  /* TODO : COMPUTE INDEX OF LAST NON EMPTY LINE IN THUIS LOOP */

  /* Loop over rows of blocks */
  for (int bi = 0; bi < n_brow; bi++) {
    /* Loop over lines inside the blockline bi */
    for (int r = 0; r < R; r++) {
      int i = R * bi + r;  // global row index
      /* Go through row nb i */
      for (CS_INT jj = sparseMatcsr->p[i]; jj < sparseMatcsr->p[i + 1]; jj++) {
        int j = csint_to_int(sparseMatcsr->i[jj]);  // global column index
        int bj = j / C;                             // block index

        /* If it's the first time we see this block */
        if (blocks[bj] != bi + 1) {
          blocks[bj] = bi + 1;      // mark it
          n_blcks++;                // one more block
          last_nonempty_line = bi;  // this block line is non empty
          /* if ( sparseMatcsr->x[jj] != 0) {
            blocks[bj] = bi + 1;
            n_blcks++;
            last_nonempty_line = bi;
          } */
        }
      }
    }
  }

  // printf("Number of blocks: %d\n", n_blcks);

  free(blocks);

  /* **************************** */
  /* Now we define the SBM matrix */
  /* **************************** */

  /* Fill SparseBlockMatrix */
  A->blocknumber0 = n_brow;
  A->blocknumber1 = n_bcol;
  A->diagonal_blocks = NULL;

  A->blocksize0 = NA_alloc(A->blocknumber0);
  A->blocksize1 = NA_alloc(A->blocknumber1);

  for (int i = 0; i < A->blocknumber0; i++) {
    A->blocksize0[i] = (i + 1) * blocksize;
  }

  for (int i = 0; i < A->blocknumber1; i++) {
    A->blocksize1[i] = (i + 1) * blocksize;
  }

  /* Allocate array of blocks. Why not in a single contiguous blocksize * blocksize * nbblocks
   * array ? */
  A->nbblocks = n_blcks;
  if (!A->block) A->block = (double**)malloc((size_t)A->nbblocks * sizeof(double*));
  for (int i = 0; i < A->nbblocks; i++)
    A->block[i] = NV_calloc(blocksize * blocksize);  // all blocks are filled with 0

  /* 6: count non empty lines */
  A->filled1 = last_nonempty_line + 2;  // index (starting at 0) of last nonempty line + 2
  A->filled2 = A->nbblocks;             /* one of them should be deprecated! */

  if (!A->index1_data) A->index1_data = NA_alloc(A->filled1);
  if (!A->index2_data) A->index2_data = NA_alloc(A->filled2);

  A->index1_data[0] = 0;

  double** blocks_again = (double**)malloc((size_t)(n_bcol + 1) * sizeof(double*));
  for (int i = 0; i < n_bcol + 1; i++) blocks_again[i] = NULL;

  n_blcks = 0;

  for (int bi = 0; bi < n_brow; bi++) {
    for (int r = 0; r < R; r++) {
      int i = R * bi + r;  // row index
      for (CS_INT jj = sparseMatcsr->p[i]; jj < sparseMatcsr->p[i + 1];
           jj++) {                                  // go through row i
        int j = csint_to_int(sparseMatcsr->i[jj]);  // column index
        int bj = j / C;
        int c = j % C;

        if (blocks_again[bj] == NULL) {
          blocks_again[bj] = A->block[n_blcks];
          A->index2_data[n_blcks] = bj;
          n_blcks++;
        }

        *(blocks_again[bj] + r + c * C) += sparseMatcsr->x[jj];

        // printf("%d %d %d %d %f\n", i, j, bi, bj, sparseMatcsr->x[jj]);
      }
      // printf("\n");
    }

    for (CS_INT jj = sparseMatcsr->p[R * bi]; jj < sparseMatcsr->p[R * (bi + 1)]; jj++) {
      blocks_again[csint_to_int(sparseMatcsr->i[jj]) / C] = NULL;
    }

    A->index1_data[bi + 1] = n_blcks;
  }

  /* printf("A->index1_data = [");
  for (int i = 0; i < A->filled1; i++) printf(" %d ", A->index1_data[i]);
  printf("]\n");

  printf("A->index2_data = [");
  for (int i = 0; i < A->filled2; i++) printf(" %d ", A->index2_data[i]);
  printf("]\n");

  int count = 0;

  for (int rb = 0; rb < A->filled1 - 1; rb++) {
    printf("Block Line %d\n", rb);
    for (int j = A->index1_data[rb]; j < A->index1_data[rb + 1]; j++) {
      for (int i = 0; i < blocksize * blocksize; i++) {
        printf(" %f ", A->block[j][i]);
      }
      count++;
      printf("\n");
    }
  }

  printf("%d\n", count); */

  /* for (int b = 0; b < A->filled2; b++) {
    for (int i = 0; i < blocksize * blocksize; i++) {
        printf(" %f ", A->block[b][i]);
    }
    printf("\n");
  } */

  free(blocks_again);
  if (own_sparseMatcsr) cs_spfree(sparseMatcsr);

  return 0;
}

int SBM_from_csparse(int blocksize_, const CSparseMatrix* const sparseMat,
                     SparseBlockStructuredMatrix* A) {
  assert(blocksize_ >= 0);
  const int blocksize = (int)blocksize_;
  DEBUG_PRINT("SBM_from_csparse start\n");
  CHECK_NULL(sparseMat);
  assert(sparseMat->p);
  assert(sparseMat->i);
  assert(sparseMat->x);
  /* assert(sparseMat->nz == -2); */

  assert(csint_to_int(sparseMat->m) % blocksize == 0);
  assert(csint_to_int(sparseMat->n) % blocksize == 0);

  int bnrow = csint_to_int(sparseMat->m) / blocksize;
  int bncol = csint_to_int(sparseMat->n) / blocksize;
  DEBUG_PRINTF("SBM_from_csparse. bnrow =%d\n", bnrow);
  DEBUG_PRINTF("SBM_from_csparse. bncol =%d\n", bncol);
  A->blocknumber0 = bnrow;
  A->blocknumber1 = bncol;

  A->diagonal_blocks = NULL;

  //  assert(A->blocksize0 == NULL);
  A->blocksize0 = NA_alloc(A->blocknumber0);

  //  assert(A->blocksize1 == NULL);
  A->blocksize1 = NA_alloc(A->blocknumber1);

  for (int i = 0; i < A->blocknumber0; i++) {
    A->blocksize0[i] = (i + 1) * blocksize;
  }

  for (int i = 0; i < A->blocknumber1; i++) {
    A->blocksize1[i] = (i + 1) * blocksize;
  }

  /* we have to find non empty blocks */

  CS_INT blockindexmax = -1;
  CS_INT blocklinemax = -1;
  CS_INT* blockline;
  CS_INT* blocknum;

  /* 1: find blockindexmax (<= bnrow + bncol * bnrow) & blocklinemax */
  CS_INT bsize = blocksize;
  for (sparse_matrix_iterator it = sparseMatrixBegin(sparseMat); sparseMatrixNext(&it);) {
    CS_INT row = it.first;
    CS_INT col = it.second;

    DEBUG_PRINTF("it.first = %d, it.second = %d \n", row, col);
    DEBUG_PRINTF("it.third = %g,  \n", it.third);

    CS_INT brow = row / bsize;
    CS_INT bcol = col / bsize;
    CS_INT blockindex = brow * bncol + bcol;

    if ((fabs(it.third) > 0.0) && (blockindex > blockindexmax - 1)) {
      blockindexmax = blockindex + 1;
    };

    if ((fabs(it.third) > 0.0) && brow > (blocklinemax - 1)) {
      blocklinemax = brow + 1;
    }
  }
  DEBUG_PRINTF("SBM_from_csparse. blockindexmax =%i\n", blockindexmax);
  DEBUG_PRINTF("SBM_from_csparse. blocklinemax=%i\n", blocklinemax);

  // assert(blockindexmax <= bnrow + bncol * bnrow + 1);
  // assert(blocklinemax <= bnrow + 1);

  /* 2: allocate temporary memory for blocknumbers & blocklines */

  blocknum = (CS_INT*)malloc(csint_to_size_t(blockindexmax) * sizeof(CS_INT));
  blockline = (CS_INT*)malloc(csint_to_size_t(blocklinemax) * sizeof(CS_INT));
  for (int i = 0; i < blockindexmax; i++) {
    blocknum[i] = -1;
  }

  for (int i = 0; i < blocklinemax; i++) {
    blockline[i] = -1;
  }

  /* 3: flag non empty blocks & lines */
  for (sparse_matrix_iterator it = sparseMatrixBegin(sparseMat); sparseMatrixNext(&it);) {
    int row = csint_to_int(it.first);
    int col = csint_to_int(it.second);

    int brow = row / blocksize;
    int bcol = col / blocksize;

    int blockindex = brow * bncol + bcol;

    if (fabs(it.third) > 0.) {
      assert(blockindex < csint_to_int(blockindexmax));
      blocknum[blockindex] = -2;
      assert(brow < csint_to_int(blocklinemax));
      blockline[brow] = -2;
    }
  }

  /* 4: count non empty blocks */
  A->nbblocks = 0;
  for (int i = 0; i < blockindexmax; i++) {
    assert(blocknum[i] == -1 || blocknum[i] == -2);

    if (blocknum[i] == -2) {
      DEBUG_PRINTF("blocknum[%d] = %d\n", i, A->nbblocks);
      blocknum[i] = (A->nbblocks++);
    }
  }

  /* 5: allocate memory for contiguous blocks */
  assert(A->nbblocks > 0);

  if (!A->block) A->block = (double**)malloc((size_t)A->nbblocks * sizeof(double*));
  for (int i = 0; i < A->nbblocks; i++) {
    A->block[i] = NV_alloc(blocksize * blocksize);

    /* fill block with 0 */
    for (int birow = 0; birow < blocksize; ++birow) {
      for (int bicol = 0; bicol < blocksize; ++bicol) {
        A->block[i][birow + bicol * blocksize] = 0.;
      }
    }
  }

  A->filled2 = A->nbblocks; /* one of them should be deprecated! */

  /* 6: count non empty lines */
  A->filled1 = 1; /* A->filled1 = number of non empty lines + 1 */

  for (int i = 0; i < blocklinemax; i++) {
    assert(blockline[i] == -1 || blockline[i] == -2);

    if (blockline[i] == -2) {
      A->filled1++;
    }
  }
  DEBUG_PRINTF("A->filled1 =%d\n", A->filled1);
  DEBUG_PRINTF("A->filled2 =%d\n", A->filled2);
  /* 7: allocate memory for index data */

  if (!A->index1_data) A->index1_data = NA_alloc(A->filled1);

  if (!A->index2_data) A->index2_data = NA_alloc(A->filled2);

  for (int i = 0; i < A->filled1; i++) {
    A->index1_data[i] = csint_to_int(blockindexmax) + 1;
  }

  for (int i = 0; i < A->filled2; i++) {
    A->index2_data[i] = 0;
  }

  /* 8: fill index1_data & index2_data & copy values in contiguous
   * blocks */
  for (sparse_matrix_iterator it = sparseMatrixBegin(sparseMat); sparseMatrixNext(&it);) {
    CS_INT row = it.first;
    CS_INT col = it.second;

    assert(row < sparseMat->m);
    assert(col < sparseMat->n);

    int brow = csint_to_int(row) / blocksize;
    int bcol = csint_to_int(col) / blocksize;

    assert(brow < bnrow);
    assert(bcol < bncol);

    CS_INT blockindex = (brow * bncol + bcol);

    CS_INT birow = row % bsize; /* block inside row */
    CS_INT bicol = col % bsize; /* block inside column */

    A->index1_data[A->filled1 - 1] = A->filled2;

    if ((blockindex < blockindexmax) && (blocknum[blockindex] >= 0)) {
      /* this is an non empty block */

      /* index1_data[rowNumber]<= blockNumber */

      assert(brow < A->filled1);
      if (A->index1_data[brow] > csint_to_int(blocknum[blockindex])) {
        A->index1_data[brow] = csint_to_int(blocknum[blockindex]);
      }

      A->index2_data[blocknum[blockindex]] = bcol;

      assert(birow + bicol * bsize <= bsize * bsize);

      assert(blockindex < blockindexmax);
      assert(csint_to_int(blocknum[blockindex]) < A->nbblocks);
      assert(csint_to_int(blocknum[blockindex]) < A->filled2);

      DEBUG_PRINTF(
          "A->block[blocknum[blockindex=%ld]=%d][birow=%ld + bicol=%ld * blocksize=%d] = "
          "it.third=%g\n",
          blockindex, blocknum[blockindex], birow, bicol, blocksize, it.third);
      A->block[blocknum[blockindex]][csint_to_int(birow + bicol) * blocksize] = it.third;
    }
  }

  /* 9: free temp memory */
  free(blocknum);
  free(blockline);
  DEBUG_PRINT("SBM_from_csparse end\n");

  return 0;
}

int SBM_to_sparse(const SparseBlockStructuredMatrix* const A, CSparseMatrix* outSparseMat) {
  DEBUG_BEGIN("SBM_to_sparse(...)\n");
  CHECK_NULL(A);
  assert(A->blocksize0);
  assert(A->blocksize1);

  CHECK_NULL(outSparseMat);
  assert(outSparseMat->p);
  assert(outSparseMat->i);
  assert(outSparseMat->x);

  /* Row (block) position of the current block */
  int currentRowNumber;
  /* Column (block) position of the current block*/
  int colNumber;

  int nnz = 0;
  int isparserowstart;
  int isparsecolumnstart;
  outSparseMat->p[0] = 0; /* We assume that the first row is non empty */
  for (currentRowNumber = 0; currentRowNumber < A->filled1 - 1; ++currentRowNumber) {
    /* Get row dim. of the current block line*/
    int nbRows = A->blocksize0[currentRowNumber];

    int isparserowend = A->blocksize0[currentRowNumber];

    // Warning: we assume sorted blocksize0 (and blocksize1 later)
    if (currentRowNumber != 0) {
      nbRows -= A->blocksize0[currentRowNumber - 1];
      isparserowstart = A->blocksize0[currentRowNumber - 1];
    } else {
      isparserowstart = 0;
    }

    DEBUG_PRINTF("isparserowstart = %d\t", isparserowstart);
    DEBUG_PRINTF("isparserowend = %d\n", isparserowend);

    for (int isparserow = isparserowstart; isparserow < isparserowend; isparserow++) {
      outSparseMat->p[isparserow + 1] = outSparseMat->p[isparserow];

      for (int blockNum = A->index1_data[currentRowNumber];
           blockNum < A->index1_data[currentRowNumber + 1]; ++blockNum) {
        colNumber = A->index2_data[blockNum];

        int nbColumns = A->blocksize1[colNumber];
        int isparsecolumnend = A->blocksize1[colNumber];

        if (colNumber != 0) {
          nbColumns -= A->blocksize1[colNumber - 1];
          isparsecolumnstart = A->blocksize1[colNumber - 1];
        } else
          isparsecolumnstart = 0;

        outSparseMat->p[isparserow + 1] += (CS_INT)nbColumns;

        DEBUG_PRINTF("isparsecolumnstart = %d\t", isparsecolumnstart);
        DEBUG_PRINTF("isparsecolumnend = %d\n", isparsecolumnend);

        int rowintheblock = isparserow - isparserowstart;
        for (int isparsecolumn = isparsecolumnstart; isparsecolumn < isparsecolumnend;
             isparsecolumn++) {
          DEBUG_PRINTF("nnz = %d \t", nnz);
          DEBUG_PRINTF("isparserow = %d \t", isparserow);
          DEBUG_PRINTF("isparsecolumn = %d \t", isparsecolumn);

          outSparseMat->i[nnz] = isparsecolumn;

          int colintheblock = isparsecolumn;
          if (colNumber != 0) {
            colintheblock -= A->blocksize1[colNumber - 1];
          }
          assert(rowintheblock < nbRows);
          assert(colintheblock < nbColumns);

          DEBUG_PRINTF(" rowintheblock= %d \t", rowintheblock);
          DEBUG_PRINTF("colintheblock = %d \n", colintheblock);

          outSparseMat->x[nnz] = A->block[blockNum][colintheblock * nbRows + rowintheblock];
          nnz++;
        }
        DEBUG_PRINT("\n");
      }
    }
  }
  DEBUG_END("SBM_to_sparse(...)\n");
  return 0;
}

// #define SBM_DEBUG_SBM_row_to_dense
void SBM_row_to_dense(const SparseBlockStructuredMatrix* const A, int row, double* denseMat,
                      int rowPos, int rowNb) {
  assert(A);
  int BlockRowNb = 0;
  int ColNb = A->blocksize1[A->blocknumber1 - 1];
  if (row > 0)
    BlockRowNb = A->blocksize0[row] - A->blocksize0[row - 1];
  else
    BlockRowNb = A->blocksize0[row];
#ifdef SBM_DEBUG_SBM_row_to_dense
  printf("SBM_row_to_dense : copi block row %d, containing %d row and %d col.\n", row,
         BlockRowNb, ColNb);
#endif

  // zero memory
  for (int numRow = rowPos; numRow < rowPos + BlockRowNb; numRow++)
    for (int numCol = 0; numCol < ColNb; numCol++) denseMat[numRow + numCol * rowNb] = 0.0;

  // index1_data[rowNumber]<= blockNumber <index1_data[rowNumber+1]
  for (int numBlock = A->index1_data[row]; numBlock < A->index1_data[row + 1]; numBlock++) {
    double* beginBlock = A->block[numBlock];
    int colNumber = A->index2_data[numBlock];
    int indexColBegin = 0;
    if (colNumber) indexColBegin = A->blocksize1[colNumber - 1];
    int BlockColNb = A->blocksize1[colNumber] - indexColBegin;
    for (int i = 0; i < BlockRowNb; i++) {
      for (int j = 0; j < BlockColNb; j++) {
        denseMat[rowPos + i + (indexColBegin + j) * rowNb] = beginBlock[i + j * BlockRowNb];
      }
    }
  }
#ifdef SBM_DEBUG_SBM_row_to_dense
  printf("SBM_row_to_dense : res in file SBM_row_to_dense.txt.");
  FILE* titi = fopen("SBM_row_to_dense.txt", "w");
  SBM_write_in_fileForScilab(A, titi);
  fprintf(titi, "\n//Dense matrix of row block %d:\n", row);
  fprintf(titi, "denseRow = [ \t");
  for (int i = 0; i < BlockRowNb; i++) {
    fprintf(titi, "[");
    for (int j = 0; j < ColNb; j++) {
      fprintf(titi, "%32.24e\t  ", denseMat[rowPos + i + j * rowNb]);
    }
    fprintf(titi, "];\n");
  }
  fprintf(titi, "];\n");
  fclose(titi);
#endif
}
// #define SBM_DEBUG_SBM_ROW_PERM
void SBM_row_permutation(const int* const rowIndex, const SparseBlockStructuredMatrix* const A,
                         SparseBlockStructuredMatrix* C) {
#ifdef SBM_DEBUG_SBM_ROW_PERM
  FILE* titi = fopen("SBM_row_permutation_input.txt", "w");
  SBM_write_in_fileForScilab(A, titi);
  fclose(titi);
#endif
  int nbRow = A->blocknumber0;
  int nbCol = A->blocknumber1;
  C->nbblocks = A->nbblocks;
  C->block = (double**)malloc((size_t)A->nbblocks * sizeof(double*));
  C->blocknumber0 = A->blocknumber0;
  C->blocknumber1 = A->blocknumber1;
  C->blocksize0 = NA_alloc(nbRow);
  C->blocksize1 = NA_alloc(nbCol);
  C->filled1 = A->filled1;
  C->filled2 = A->filled2;
  C->index1_data = NA_alloc(C->filled1);
  C->index2_data = NA_alloc(C->filled2);
  /*Row permutation ==> same col size*/
  for (int i = 0; i < nbCol; i++) {
    C->blocksize1[i] = A->blocksize1[i];
  }

  int curNbBlockC = 0;
  C->index1_data[0] = 0;
  for (int rowC = 0; rowC < nbCol; rowC++) {
    int rowA = rowIndex[rowC];
    /*C->blocksize0[rowC+1]=C->blocksize0[rowC]+ number of row of the current block*/
    int nbRowInBlock = A->blocksize0[rowA];
    if (rowA) nbRowInBlock -= A->blocksize0[rowA - 1];
#ifdef SBM_DEBUG_SBM_ROW_PERM
    printf("SBM_row_permutation rowA=%d, rowC=%d\n", rowA, rowC);
#endif
    if (rowC)
      C->blocksize0[rowC] = C->blocksize0[rowC - 1] + nbRowInBlock;
    else
      C->blocksize0[rowC] = nbRowInBlock;
    int NbBlockCurRow = A->index1_data[rowA + 1] - A->index1_data[rowA];

    C->index1_data[rowC + 1] = C->index1_data[rowC] + NbBlockCurRow;
    for (int numBlockInRowA = A->index1_data[rowA]; numBlockInRowA < A->index1_data[rowA + 1];
         numBlockInRowA++) {
      C->index2_data[curNbBlockC] = A->index2_data[numBlockInRowA];
      C->block[curNbBlockC] = A->block[numBlockInRowA];  // Warning pointer equality, no copy!
      curNbBlockC++;
    }
  }
#ifdef SBM_DEBUG_SBM_ROW_PERM
  titi = fopen("SBM_row_permutation_output.txt", "w");
  SBM_write_in_fileForScilab(C, titi);
  fclose(titi);
#endif
}
// #define SBM_DEBUG_SBM_COL_PERM
void SBM_column_permutation(int* colIndex, SparseBlockStructuredMatrix* A,
                            SparseBlockStructuredMatrix* C) {
#ifdef SBM_DEBUG_SBM_COL_PERM
  FILE* titi = fopen("SBM_column_permutation_input.txt", "w");
  SBM_write_in_fileForScilab(A, titi);
  fclose(titi);
#endif
  SBM_copy_and_link(A, C);  // A and C share block pointers
  for (int n = 0; n < C->nbblocks; n++) {
    C->index2_data[n] = colIndex[C->index2_data[n]];
  }
  // int curColnb=0;
  int nbBlockCol = A->blocknumber1;
  for (int numCol = 0; numCol < nbBlockCol; numCol++) {
#ifdef SBM_DEBUG_SBM_COL_PERM
    printf("SBM_column_permutation colA=%d, colC=%d\n", numCol, colIndex[numCol]);
#endif
    int colInA = colIndex[numCol];
    int nbCol = A->blocksize1[colInA];
    if (colInA) nbCol -= A->blocksize1[colInA - 1];
    if (numCol)
      C->blocksize1[numCol] = C->blocksize1[numCol - 1] + nbCol;
    else
      C->blocksize1[numCol] = nbCol;
  }
#ifdef SBM_DEBUG_SBM_COL_PERM
  titi = fopen("SBM_column_permutation_output.txt", "w");
  SBM_write_in_fileForScilab(C, titi);
  fclose(titi);
#endif
}

void SBM_row_permutation_copy(int* rowIndex, SparseBlockStructuredMatrix* A,
                              SparseBlockStructuredMatrix* C) {
#ifdef SBM_DEBUG_SBM_ROW_PERM
  FILE* titi = fopen("SBM_row_permutation_input.txt", "w");
  SBM_write_in_fileForScilab(A, titi);
  fclose(titi);
#endif
  int nbRow = A->blocknumber0;
  int nbCol = A->blocknumber1;
  C->nbblocks = A->nbblocks;
  C->block = (double**)malloc((size_t)A->nbblocks * sizeof(double*));
  C->blocknumber0 = A->blocknumber0;
  C->blocknumber1 = A->blocknumber1;
  C->blocksize0 = NA_alloc(nbRow);
  C->blocksize1 = NA_alloc(nbCol);
  C->filled1 = A->filled1;
  C->filled2 = A->filled2;
  C->index1_data = NA_alloc(C->filled1);
  C->index2_data = NA_alloc(C->filled2);
  /*Row permutation ==> same col size*/
  for (int i = 0; i < nbCol; i++) {
    C->blocksize1[i] = A->blocksize1[i];
  }
  int curNbBlockC = 0;
  C->index1_data[0] = 0;
  for (int rowC = 0; rowC < nbCol; rowC++) {
    int rowA = rowIndex[rowC];
    /*C->blocksize0[rowC+1]=C->blocksize0[rowC]+ number of row of the current block*/
    int nbRowInBlock = A->blocksize0[rowA];
    if (rowA) nbRowInBlock -= A->blocksize0[rowA - 1];
#ifdef SBM_DEBUG_SBM_ROW_PERM
    printf("SBM_row_permutation rowA=%d, rowC=%d\n", rowA, rowC);
#endif
    if (rowC)
      C->blocksize0[rowC] = C->blocksize0[rowC - 1] + nbRowInBlock;
    else
      C->blocksize0[rowC] = nbRowInBlock;
    int NbBlockCurRow = A->index1_data[rowA + 1] - A->index1_data[rowA];

    C->index1_data[rowC + 1] = C->index1_data[rowC] + NbBlockCurRow;
    for (int numBlockInRowA = A->index1_data[rowA]; numBlockInRowA < A->index1_data[rowA + 1];
         numBlockInRowA++) {
      C->index2_data[curNbBlockC] = A->index2_data[numBlockInRowA];

      int colC = C->index2_data[curNbBlockC];
      int nbColInBlock = C->blocksize1[colC];
      if (colC) nbColInBlock -= C->blocksize1[colC - 1];
      // Copy block
      C->block[curNbBlockC] = NV_alloc(nbRowInBlock * nbColInBlock);
      NV_memcpy(C->block[curNbBlockC], A->block[numBlockInRowA], nbRowInBlock * nbColInBlock);
      curNbBlockC++;
    }
  }
#ifdef SBM_DEBUG_SBM_ROW_PERM
  titi = fopen("SBM_row_permutation_output.txt", "w");
  SBM_write_in_fileForScilab(C, titi);
  fclose(titi);
#endif
}
