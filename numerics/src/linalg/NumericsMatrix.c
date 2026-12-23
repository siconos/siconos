// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "NumericsMatrix.h"  // for NumericsMatrix, NumericsMatrixI...

#include <assert.h>  // for assert
#include <float.h>   // for DBL_EPSILON
#include <inttypes.h>
#include <math.h>    // for fabs, fmax, NAN
#include <stdint.h>  // for SIZE_MAX
#include <stdio.h>   // for printf, fprintf, size_t, fscanf
#include <stdlib.h>  // for exit, malloc, free, EXIT_FAILURE
#include <string.h>  // for memcpy, memset
#include <time.h>

#include "CSparseMatrix.h"   // for CSparseMatrix, CS_INT, cs_dl_sp...
#include "NM_conversions.h"  // for NM_csc_to_csr, NM_csc_to_triplet
#include "NM_types.h"
#include "NSSTools.h"
#include "NumericsArrays.h"
#include "NumericsFwd.h"              // for NumericsMatrix, NumericsSparseM...
#include "NumericsMatrix_internal.h"  // for NM_internalData_free
#include "NumericsSparseMatrix.h"     // for NumericsSparseMatrix, NSM_new
#include "SiconosBlas.h"              // for cblas_ddot, cblas_dgemv, CblasN...
#include "SiconosLapack.h"            // for lapack_int, DGESV, DGETRF, DGETRS, LA_NOTRANS
#include "SparseBlockMatrix.h"        // for SparseBlockStructuredMatrix
#include "graph.h"
#include "op3x3.h"
#include "safe_casts.h"
#ifdef SICONOS_HAS_MPI
#include "NM_MPI.h"  // for NM_MPI_copy
#endif
#ifdef WITH_MUMPS
#include "NM_MUMPS.h"  // for NM_MUMPS_copy
#endif

/* #define DEBUG_NOCOLOR */
/* #define DEBUG_STDOUT */
/* #define DEBUG_MESSAGES */
#include "NumericsVector.h"    // for NV_max
#include "numerics_errors.h"   // for CHECK_NULL, CHECK_MATRIX, etc.
#include "numerics_verbose.h"  // for numerics_error, numerics_printf...
#include "sanitizer.h"         // for cblas_dcopy_msan
#include "siconos_debug.h"     // for DEBUG_EXPR, DEBUG_BEGIN, DEBUG_...

#ifdef WITH_OPENSSL
#include <openssl/sha.h>
#endif

#ifdef WITH_MKL_SPBLAS
#include "MKL_common.h"
#include "NM_MKL_spblas.h"
#endif

#ifdef WITH_MA57
#include "NM_MA57.h"
#include "lbl.h"
#endif

#ifdef __cplusplus
#undef restrict
#include <sys/cdefs.h>  // for __restrict
#define restrict __restrict
#endif

static version_t NM_version(const NumericsMatrix* M, NM_types id) {
  switch (id) {
    case NM_DENSE: {
      return NDV_value(&(M->version));
    }
    case NM_SPARSE_BLOCK: {
      if (M->sparse_block) {
        return NDV_value(&(M->sparse_block->version));
      } else {
        return 0;
      }
    }
    case NM_SPARSE: {
      if (M->sparse) {
        return NSM_max_version(M->sparse);
      } else {
        return 0;
      }
    }
    default: {
      numerics_error_log("NM_version", "unknown id");
      return 0;
    }
  }
  assert(false);
}

static int NM_set_version(NumericsMatrix* M, NM_types id, version_t value) {
  switch (id) {
    case NM_DENSE: {
      NDV_set_value(&(M->version), value);
      break;
    }
    case NM_SPARSE_BLOCK: {
      NDV_set_value(&(M->sparse_block->version), value);
      break;
    }
    case NM_SPARSE: {
      return numerics_error("NM_set_version",
                            "cannot set version of sparse matrix, use NSM_set_version");
    }
    default:
      return numerics_error("NM_set_version", "unknown id");
  }
  return 0;
}

/* Returns the type which has the highest version between type1 and type2, for matrix M */
static NM_types nm_max(const NumericsMatrix* M, NM_types type1, NM_types type2) {
  return NM_version(M, type2) > NM_version(M, type1) ? type2 : type1;
}

// Returns sthe type of highest version in a given matrix
static NM_types NM_latest_id(const NumericsMatrix* M) {
  NM_types t = nm_max(M, nm_max(M, NM_DENSE, NM_SPARSE_BLOCK), NM_SPARSE);
  return t;
}

// Returns the version value of the type of highest version in a given matrix
static version_t NM_max_version(const NumericsMatrix* M) {
  return NM_version(M, NM_latest_id(M));
}

// Set version for M to a value greater than the current highest value
// and set if for type 'id'
static int NM_inc_version(NumericsMatrix* M, NM_types id) {
  version_t new_version = NM_max_version(M) + 1;

  switch (id) {
    case NM_DENSE:
    case NM_SPARSE_BLOCK: {
      NM_set_version(M, id, new_version);
      break;
    }
    case NM_SPARSE: {
      return numerics_error(
          "NM_inc_version",
          "cannot increment version of sparse matrix, use NSM_inc_version instead");
    }
    default:
      return numerics_error("NM_inc_version", "unknown storage");
  }
  return 0;
}

// Set storage type to the last updated version
int NM_version_sync(NumericsMatrix* M) {
  if (M->sparse) {
    NSM_version_sync(M->sparse);
  }

  if (NM_max_version(M) > 0) {
    M->storageType = NM_latest_id(M);

#ifndef NDEBUG
    switch (M->storageType) {
      case NM_DENSE: {
        assert(M->dense);
        break;
      }
      case NM_SPARSE_BLOCK: {
        assert(M->sparse_block);
        break;
      }
      case NM_SPARSE: {
        assert(M->sparse);
        switch (M->sparse->origin) {
          case NSM_TRIPLET: {
            assert(M->sparse->triplet);
            break;
          }
          case NSM_HALF_TRIPLET: {
            assert(M->sparse->half_triplet);
            break;
          }
          case NSM_CSC: {
            assert(M->sparse->csc);
            break;
          }
          case NSM_CSR: {
            assert(M->sparse->csr);
            break;
          }
          case NSM_UNKNOWN:
          default: {
            return numerics_error("NM_version_sync", "unknown matrix type");
          }
        }
      } break;
      case NM_UNKNOWN:
      default: {
        return numerics_error("NM_version_sync", "unknown matrix type");
      }
    }
    return 0;
#endif
  }
  return 0;
}

NumericsMatrix* NM_new(void) {
  DEBUG_BEGIN("NumericsMatrix* NM_new(void)\n");
  NumericsMatrix* M = (NumericsMatrix*)malloc(sizeof(NumericsMatrix));
  M->storageType = NM_UNKNOWN;
  M->size0 = 0;
  M->size1 = 0;
  NM_null(M);
  DEBUG_END("NumericsMatrix* NM_new(void)\n");
  return M;
}

NumericsMatrix* NM_eye(int size) {
  NumericsMatrix* M = NM_create(NM_SPARSE, size, size);
  /* version incremented in NSM_triplet_eye */
  M->sparse = NSM_free(M->sparse);
  M->sparse = NSM_triplet_eye(size);
  NM_version_sync(M);
  return M;
}

NumericsMatrix* NM_scalar(int size, double s) {
  NumericsMatrix* M = NM_create(NM_SPARSE, size, size);
  M->sparse = NSM_triplet_scalar(size, s);
  return M;
}

NumericsMatrix* NM_create(NM_types storageType, int size0, int size1) {
  /* Create the type-appropriate empty shell. For dense matrices no data buffer is
   * allocated (the caller must provide it); for sparse storage we still allocate the
   * wrapper since it holds no actual matrix values yet. */
  void* data = NULL;
  switch (storageType) {
    case NM_DENSE:
      data = NULL;
      break;
    case NM_SPARSE_BLOCK:
      data = SBM_new();
      break;
    case NM_SPARSE:
      data = NSM_new();
      break;
    default:
      numerics_error_log("NM_create", "storageType value %d not implemented yet !",
                         storageType);
      return NULL;
  }
  return NM_create_with_data(storageType, size0, size1, data);
}

static int NM_fill_internal(NumericsMatrix* M, NM_types storageType, int size0, int size1,
                            void* data) {
  assert(M);
  NM_null(M);
  M->storageType = storageType;
  M->size0 = size0;
  M->size1 = size1;

  if (data) {
    switch (storageType) {
      case NM_DENSE:
        M->dense = (double*)data;
        NM_inc_version(M, NM_DENSE);
        break;
      case NM_SPARSE_BLOCK:
        M->sparse_block = (SparseBlockStructuredMatrix*)data;
        NM_inc_version(M, NM_SPARSE_BLOCK);
        break;
      case NM_SPARSE:
        M->sparse = (NumericsSparseMatrix*)data;
        if (data) {
          if (M->sparse->origin == NSM_UNKNOWN) {
            if (M->sparse->triplet) {
              M->sparse->origin = NSM_TRIPLET;
              NSM_inc_version(M->sparse, NSM_TRIPLET);
            } else if (M->sparse->half_triplet) {
              M->sparse->origin = NSM_HALF_TRIPLET;
              NSM_inc_version(M->sparse, NSM_HALF_TRIPLET);
            } else if (M->sparse->csc) {
              M->sparse->origin = NSM_CSC;
              NSM_inc_version(M->sparse, NSM_CSC);
            } else if (M->sparse->csr) {
              M->sparse->origin = NSM_CSR;
              NSM_inc_version(M->sparse, NSM_CSR);
            }
          }
        }
        break;

      default:
        numerics_error_log("NM_fill_internal", "storageType value %d not implemented yet",
                           storageType);
        return NUMERICS_ERR_NOT_IMPLEMENTED;
    }
  }

  NM_version_sync(M);
  return NUMERICS_OK;
}

NumericsMatrix* NM_create_with_data(NM_types storageType, int size0, int size1, void* data) {
  NumericsMatrix* M = NM_new();

  if (NM_fill_internal(M, storageType, size0, size1, data) != NUMERICS_OK) {
    NM_free(M);
    return NULL;
  }

  return M;
}

NumericsMatrix* NM_new_SBM(int size0, int size1, SparseBlockStructuredMatrix* m1) {
  return NM_create_with_data(NM_SPARSE_BLOCK, size0, size1, (void*)m1);
}
NumericsMatrix* NM_duplicate(NumericsMatrix* mat) {
  NumericsMatrix* M = NM_new();

  void* data;
  int size0 = mat->size0;
  int size1 = mat->size1;

  switch (mat->storageType) {
    case NM_DENSE:
      data = NV_alloc((size_t)size0 * (size_t)size1);
      break;
    case NM_SPARSE_BLOCK:
      data = SBM_new();
      break;
    case NM_SPARSE:
      data = NSM_new();
      break;
    default:
      fprintf(stderr, "NM_duplicate :: storageType value %d not implemented yet !\n",
              mat->storageType);
      free(M);
      return NULL;
  }

  if (NM_fill_internal(M, mat->storageType, size0, size1, data) != NUMERICS_OK) {
    free(M);
    return NULL;
  }

  return M;
}

NumericsMatrix* NM_transpose(NumericsMatrix* A) {
  NumericsMatrix* Atrans;
  switch (A->storageType) {
    case NM_DENSE: {
      Atrans =
          NM_create_with_data(NM_DENSE, A->size1, A->size0, NV_alloc(A->size1 * A->size0));
      for (int i = 0; i < Atrans->size0; i++) {
        for (int j = 0; j < Atrans->size1; j++) {
          Atrans->dense[i + j * Atrans->size0] = A->dense[j + i * A->size0];
        }
      }
      break;
    }
    case NM_SPARSE_BLOCK: {
      Atrans = NM_create_with_data(NM_SPARSE_BLOCK, A->size1, A->size0, SBM_new());
      SBM_transpose(A->sparse_block, Atrans->sparse_block);
      break;
    }
    case NM_SPARSE: {
      assert(A->sparse);
      Atrans = NM_create(NM_SPARSE, A->size1, A->size0);
      NM_csc_alloc(Atrans, 0);
      Atrans->sparse->origin = NSM_CSC;
      // \todo should be a copy */
      CSparseMatrix_copy(NM_csc_trans(A), NM_csc(Atrans));
      // DEBUG_EXPR(NM_display(Atrans););
      break;
    }
    default: {
      numerics_error_log("NM_transpose", "Unsupported storage type %d, exiting!\n",
                         A->storageType);
      return NULL;
    }
  }
#ifdef SICONOS_HAS_MPI
  NM_MPI_copy(A, Atrans);
#endif

#ifdef WITH_MUMPS
  NM_MUMPS_copy(A, Atrans);
#endif

  NM_version_sync(Atrans);
  return Atrans;
}

void NM_null(NumericsMatrix* A) {
  A->storageType = NM_UNKNOWN;
  A->size0 = -1;
  A->size1 = -1;
  A->dense = NULL;
  A->sparse_block = NULL;
  A->sparse = NULL;
  A->internalData = NULL;
  NDV_reset(&(A->version));
  A->destructible = A; /* by default, the destructible matrix is itself */
}

void NM_clearDense(NumericsMatrix* A) {
  if (A->dense) {
    free(A->dense);
  }
  A->dense = NULL;
  NM_reset_version(A, NM_DENSE);
}

void NM_clearSparseBlock(NumericsMatrix* A) {
  A->sparse_block = SBM_free(A->sparse_block, SBM_FREE_ALL);
  /* no need to reset version! */
}

void NM_clearTriplet(NumericsMatrix* A) {
  if (A->sparse) {
    if (A->sparse->triplet) {
      cs_spfree(A->sparse->triplet);
    }
    A->sparse->triplet = NULL;
    NSM_reset_version(A->sparse, NSM_TRIPLET);
  }
}

void NM_clearHalfTriplet(NumericsMatrix* A) {
  if (A->sparse) {
    if (A->sparse->half_triplet) {
      cs_spfree(A->sparse->half_triplet);
      A->sparse->half_triplet = NULL;
    }
    NSM_reset_version(A->sparse, NSM_HALF_TRIPLET);
  }
}

void NM_clearCSC(NumericsMatrix* A) {
  if (A->sparse) {
    if (A->sparse->csc) {
      cs_spfree(A->sparse->csc);
    }
    A->sparse->csc = NULL;
    NSM_reset_version(A->sparse, NSM_CSC);
  }
}

void NM_clearCSCTranspose(NumericsMatrix* A) {
  if (A->sparse) {
    if (A->sparse->trans_csc) {
      cs_spfree(A->sparse->trans_csc);
    }
    A->sparse->trans_csc = NULL;
  }
  /* no version for csc transpose as it is a terminal format */
}

void NM_clearCSR(NumericsMatrix* A) {
  if (A->sparse) {
    if (A->sparse->csr) {
      cs_spfree(A->sparse->csr);
    }
    A->sparse->csr = NULL;
    NSM_reset_version(A->sparse, NSM_CSR);
  }
}

void NM_clearSparseStorage(NumericsMatrix* A) {
  if (A->sparse) {
    A->sparse->origin = NSM_UNKNOWN;
    if (A->sparse->linearSolverParams)
      A->sparse->linearSolverParams =
          NSM_linearSolverParams_free(A->sparse->linearSolverParams);
  }
  NM_clearTriplet(A);
  NM_clearHalfTriplet(A);
  NM_clearCSC(A);
  NM_clearCSCTranspose(A);
  NM_clearCSR(A);

  /* reset version done in NM_clear* */
}

void NM_clearSparse(NumericsMatrix* A) { A->sparse = NSM_free(A->sparse); }

void NM_clear(NumericsMatrix* m) {
  // assert(m && "NM_clear, m == NULL");
  if (!m) return;

  NM_clearDense(m);
  NM_clearSparseBlock(m);
  NM_clearSparse(m);

  NM_internalData_free(m);

  /* restore the destructible pointer */
  if (!NM_destructible(m)) {
    NM_free(m->destructible);
    m->destructible = m;
  }
}

NumericsMatrix* NM_free(NumericsMatrix* m) {
  if (!m) return NULL;
  NM_clear(m);
  free(m);
  return NULL;
}

NumericsMatrix* NM_free_not_dense(NumericsMatrix* m) {
  assert(m && "NM_free_not_dense, m == NULL");
  NM_clear_other_storages(m, NM_DENSE);
  free(m);
  return NULL;
}

NumericsMatrix* NM_free_not_SBM(NumericsMatrix* m) {
  assert(m && "NM_free_not_SBM, m == NULL");
  NM_clear_other_storages(m, NM_SPARSE_BLOCK);
  free(m);
  return NULL;
}

int NM_clear_other_storages(NumericsMatrix* M, NM_types storageType) {
  assert(M && "NM_clear, M == NULL");

  switch (storageType) {
    case NM_DENSE: {
      NM_clearSparseBlock(M);
      NM_clearSparse(M);
      break;
    }
    case NM_SPARSE_BLOCK: {
      NM_clearDense(M);
      NM_clearSparse(M);
      M->sparse_block = NULL;
      break;
    }
    case NM_SPARSE: {
      NM_clearDense(M);
      NM_clearSparseBlock(M);
      break;
    }
    default:
      return numerics_error("NM_clear_other_storages ", "unknown storageType %d for matrix\n",
                            M->storageType);
  }

  NM_internalData_free(M);
  /* restore the destructible pointer */
  if (!NM_destructible(M)) {
    NM_free(M->destructible);
    M->destructible = M;
  }

  NM_version_sync(M);
  return 0;
}

void NM_internalData_alloc(NumericsMatrix* M) {
  M->internalData = (NumericsMatrixInternalData*)malloc(sizeof(NumericsMatrixInternalData));
  M->internalData->iWork = NULL;
  M->internalData->iWorkSize = 0;
  M->internalData->dWork = NULL;
  M->internalData->dWorkSize = 0;
  M->internalData->isInversed = false;
  M->internalData->isLUfactorized = false;
  M->internalData->isCholeskyfactorized = false;
  M->internalData->isLDLTfactorized = false;
  M->internalData->sizeof_elt = 1;
#ifdef SICONOS_HAS_MPI
  M->internalData->mpi_comm = MPI_COMM_NULL;
#endif
#ifdef WITH_OPENSSL
  M->internalData->values_sha1_count = 0;
#endif
}

// Returns the version of a given sub-type of matrix M
// 0 if the type is not set
void NM_internalData_free(NumericsMatrix* m) {
  assert(m && "NM_internalData_free, m == NULL");
  if (m->internalData) {
    if (m->internalData->iWork) {
      assert(m->internalData->iWorkSize > 0);
      free(m->internalData->iWork);
    }
    m->internalData->iWork = NULL;
    if (m->internalData->dWork) {
      assert(m->internalData->dWorkSize > 0);
      free(m->internalData->dWork);
    }
    m->internalData->dWork = NULL;
    free(m->internalData);
    m->internalData = NULL;
  }
}
void NM_internalData_copy(const NumericsMatrix* const A, NumericsMatrix* B) {
  if (!A->internalData) /* no internal data in A */
  {
    if (B->internalData) {
      NM_internalData_free(B);
    }
  } else {
    if (!B->internalData) {
      NM_internalData_alloc(B);
    }

    /* iWorkSize is in bytes; sizeof_elt is the element size of the last NM_iWork call, which
       may not divide iWorkSize (the buffer is not shrunk): allocate iWorkSize bytes */
    B->internalData->sizeof_elt = A->internalData->sizeof_elt;

    if (A->internalData->iWork) {
      if (!B->internalData->iWork) {
        B->internalData->iWork = malloc(A->internalData->iWorkSize);
        B->internalData->iWorkSize = A->internalData->iWorkSize;
      } else {
        if (A->internalData->iWorkSize != B->internalData->iWorkSize) {
          B->internalData->iWorkSize = A->internalData->iWorkSize;
          B->internalData->iWork = realloc(B->internalData->iWork, A->internalData->iWorkSize);
        }
      }

      memcpy(B->internalData->iWork, A->internalData->iWork, A->internalData->iWorkSize);
    } else {
      free(B->internalData->iWork);
      B->internalData->iWork = NULL;
      B->internalData->iWorkSize = 0;
    }

    if (A->internalData->dWork) {
      if (!B->internalData->dWork) {
        B->internalData->dWork = NV_alloc(A->internalData->dWorkSize);
        B->internalData->dWorkSize = A->internalData->dWorkSize;
      } else {
        if (A->internalData->dWorkSize != B->internalData->dWorkSize) {
          B->internalData->dWorkSize = A->internalData->dWorkSize;
          B->internalData->dWork =
              realloc(B->internalData->dWork, A->internalData->dWorkSize * sizeof(double));
        }
      }

      for (unsigned i = 0; i < A->internalData->dWorkSize; i++)
        B->internalData->dWork[i] = A->internalData->dWork[i];
    } else {
      free(B->internalData->dWork);
      B->internalData->dWork = NULL;
      B->internalData->dWorkSize = 0;
    }
    /* The factorization flags describe factors held by the matrix. Dense factors are stored in
       place in the values (and ipiv in iWork), which are copied: the flags stay true. Sparse
       factors are stored in the linear solver data, which is not copied: the copy holds no
       factors. Copying the flags made a copy "LU factorized" without factors; after a Cholesky
       factorization of the copy, an LU solve used the Cholesky factors as LU factors (wrong v
       without any error: NM_preserve(M) of a problem whose M had been LU-factorized by a WR
       solver, then a Cholesky solve with NM_preserve(M) in GFC3D_IPM_SNM). isInversed means
       inverted in place in the values, also for NM_SPARSE_BLOCK: copied. */
    const bool factors_in_values = B->storageType == NM_DENSE;
    B->internalData->isLUfactorized = factors_in_values && A->internalData->isLUfactorized;
    B->internalData->isCholeskyfactorized =
        factors_in_values && A->internalData->isCholeskyfactorized;
    B->internalData->isLDLTfactorized = factors_in_values && A->internalData->isLDLTfactorized;
    B->internalData->isInversed = A->internalData->isInversed;
  }
}
NumericsMatrixInternalData* NM_internalData(NumericsMatrix* A) {
  if (!A->internalData) {
    NM_internalData_alloc(A);
  }
  NM_version_sync(A);
  return A->internalData;
}

void* NM_iWork(NumericsMatrix* A, size_t size, size_t sizeof_elt) {
  size_t bit_size = size * sizeof_elt;
  NM_internalData(A)->sizeof_elt = sizeof_elt;

  if (!NM_internalData(A)->iWork) {
    assert(A->internalData->iWorkSize == 0);
    A->internalData->iWork = malloc(bit_size);
    A->internalData->iWorkSize = bit_size;

  } else {
    assert(A->internalData);

    if (bit_size > A->internalData->iWorkSize) {
      A->internalData->iWork = realloc(A->internalData->iWork, bit_size);
      A->internalData->iWorkSize = bit_size;
    }
  }

  assert(A->internalData->iWork);
  assert(A->internalData->iWorkSize >= bit_size);

  return A->internalData->iWork;
}

double* NM_dWork(NumericsMatrix* A, int size) {
  if (!NM_internalData(A)->dWork) {
    assert(A->internalData);

    assert(A->internalData->dWorkSize == 0);
    A->internalData->dWork = NV_alloc(size);
    A->internalData->dWorkSize = (size_t)size;
  } else {
    assert(A->internalData);

    if ((size_t)size > A->internalData->dWorkSize) {
      A->internalData->dWork =
          (double*)realloc(A->internalData->dWork, (size_t)size * sizeof(double));
      A->internalData->dWorkSize = (size_t)size;
    }
  }

  assert(A->internalData->dWork);
  assert(A->internalData->dWorkSize >= (size_t)size);

  return A->internalData->dWork;
}

bool NM_destructible(const NumericsMatrix* A) { return A->destructible == A; }

RawNumericsMatrix* NM_preserve(NumericsMatrix* A) {
  if (NM_destructible(A)) {
    if (NM_LU_factorized(A) || NM_Cholesky_factorized(A) || NM_LDLT_factorized(A)) {
      numerics_warning("NM_preserve", "preservation is done on a factorized matrix!");
    }
    NumericsMatrix* B = NM_copy(A);

    A->destructible = B;
    assert(A->destructible->destructible == A->destructible);
  };
  return A;
}

RawNumericsMatrix* NM_unpreserve(NumericsMatrix* A) {
  if (A->destructible != A) {
    NM_free(A->destructible);
    A->destructible = A;
  }
  return A;
}

void NM_set_LU_factorized(NumericsMatrix* A, bool flag) {
  NM_internalData(A->destructible)->isLUfactorized = flag;
}

void NM_set_Cholesky_factorized(NumericsMatrix* A, bool flag) {
  NM_internalData(A->destructible)->isCholeskyfactorized = flag;
}

void NM_set_LDLT_factorized(NumericsMatrix* A, bool flag) {
  NM_internalData(A->destructible)->isLDLTfactorized = flag;
}

bool NM_LU_factorized(const NumericsMatrix* const A) {
  return NM_internalData(A->destructible)->isLUfactorized;
}
bool NM_Cholesky_factorized(const NumericsMatrix* const A) {
  return NM_internalData(A->destructible)->isCholeskyfactorized;
}
bool NM_LDLT_factorized(const NumericsMatrix* const A) {
  return NM_internalData(A->destructible)->isLDLTfactorized;
}

int NM_write_in_file(const NumericsMatrix* const m, FILE* file) {
  DEBUG_PRINT(
      "\n  ========== NM_write_in_file(const NumericsMatrix* const m, FILE* file) start\n");

  assert(m);

  fprintf(file, "%d\n", m->storageType);
  fprintf(file, "%d\n", m->size0);
  fprintf(file, "%d\n", m->size1);
  DEBUG_PRINTF("\n ========== storageType = %i\n", m->storageType);

  switch (m->storageType) {
    case NM_DENSE: {
      fprintf(file, "%i\t%i\n", m->size0, m->size1);
      for (int i = 0; i < m->size1 * m->size0; i++) {
        fprintf(file, "%32.24e ", m->dense[i]);
        if ((i + 1) % m->size1 == 0) fprintf(file, "\n");
      }
      break;
    }
    case NM_SPARSE_BLOCK: {
      assert(m->sparse_block);
      SBM_write_in_file(m->sparse_block, file);
      break;
    }
    case NM_SPARSE: {
      NSM_write_in_file(m->sparse, file);
      break;
    }
    default: {
      return numerics_error("NM_write_in_file", "unknown storage type %d", m->storageType);
    }
  }
  DEBUG_PRINT(
      "\n  ========== NM_write_in_file(const NumericsMatrix* const m, FILE* file) end\n");
  return NUMERICS_OK;
}
void NM_write_in_file_python(const NumericsMatrix* const m, FILE* file) {
  assert(m);
  fprintf(file, "storageType = %d ; \n", m->storageType);
  fprintf(file, "size0 = %d; \n", m->size0);
  fprintf(file, "size1 = %d; \n", m->size1);
  fprintf(file, "data= [");
  for (int i = 0; i < m->size0; i++) {
    fprintf(file, "[");
    for (int j = 0; j < m->size1; j++) {
      fprintf(file, "%32.24e,\t ", NM_get_value((NumericsMatrix*)m, i, j));
    }
    fprintf(file, "],\n");
  }
  fprintf(file, "]");
}

int NM_write_in_file_scilab(const NumericsMatrix* const m, FILE* file) {
  assert(m);
  fprintf(file, "storageType = %d ; \n", m->storageType);
  fprintf(file, "size0 = %d; \n", m->size0);
  fprintf(file, "size1 = %d; \n", m->size1);
  fprintf(file, "data= [");
  for (int i = 0; i < m->size0; i++) {
    fprintf(file, "[");
    for (int j = 0; j < m->size1; j++) {
      fprintf(file, "%32.24e,\t ", NM_get_value((NumericsMatrix*)m, i, j));
    }
    fprintf(file, "];\n");
  }
  fprintf(file, "]");
  return NUMERICS_OK;
}

int NM_write_in_filename(const NumericsMatrix* const m, const char* filename) {
  FILE* foutput = fopen(filename, "w");
  if (!foutput) {
    return numerics_error("NM_write_in_filename", "cannot open %s for writing", filename);
  }
  int info = NM_write_in_file(m, foutput);
  fclose(foutput);
  return info;
}

int NM_read_in_file(NumericsMatrix* const m, FILE* file) {
  assert(m);
  int tmp = 0;
  check_io(fscanf(file, "%d", &(tmp)));
  m->storageType = (NM_types)tmp;
  check_io(fscanf(file, "%d", &(m->size0)));
  check_io(fscanf(file, "%d", &(m->size1)));
  NM_types storageType = m->storageType;

  if (storageType == NM_DENSE) {
    check_io(fscanf(file, "%d\t%d\n", &(m->size0), &(m->size1)));

    for (int i = 0; i < m->size1 * m->size0; i++) {
      check_io(fscanf(file, "%le ", &(m->dense[i])));
    }
  } else if (storageType == NM_SPARSE_BLOCK) {
    SBM_read_from_file(m->sparse_block, file);
  } else if (storageType == NM_SPARSE) {
    NumericsMatrix* tmp = NM_new_from_file(file);
    if (!tmp) {
      return numerics_error("NM_read_in_file", "failed to read sparse matrix from file");
    }
    NM_clear(m);
    *m = *tmp;
    m->destructible = m;
    free(tmp);
  } else {
    return numerics_error("NM_read_in_file", "unknown matrix storage %d", storageType);
  }

  NM_version_sync(m);
  return NUMERICS_OK;
}

int NM_read_in_filename(NumericsMatrix* const m, const char* filename) {
  FILE* finput = fopen(filename, "r");
  if (finput == NULL) {
    return numerics_error("NM_read_in_filename", "cannot open %s for reading", filename);
  }
  int info = NM_read_in_file(m, finput);
  fclose(finput);
  NM_version_sync(m);
  return info;
}

NumericsMatrix* NM_new_from_file(FILE* file) {
  NumericsMatrix* m = NM_new();

  size_t size0;
  size_t size1;
  void* data = NULL;

  int tmp = 0;
  check_io(fscanf(file, "%d", &tmp));
  m->storageType = (NM_types)tmp;

  check_io(fscanf(file, "%zu", &size0));
  check_io(fscanf(file, "%zu", &size1));

  if (m->storageType == NM_DENSE) {
    check_io(fscanf(file, "%zu\t%zu\n", &size0, &size1));

    data = NV_alloc(size1 * size0);
    double* data_d = (double*)data;

    for (size_t i = 0; i < size1 * size0; ++i) {
      check_io(fscanf(file, "%le ", &(data_d[i])));
    }
  } else if (m->storageType == NM_SPARSE_BLOCK) {
    data = SBM_new_from_file(file);
  } else {
    data = NSM_new_from_file(file);
  }

  if (NM_fill_internal(m, m->storageType, (int)size0, (int)size1, data) != NUMERICS_OK) {
    NM_free(m);
    return NULL;
  }

  return m;
}

NumericsMatrix* NM_new_from_filename(const char* filename) {
  FILE* finput = fopen(filename, "r");
  if (finput == NULL) {
    puts("Error while opening file");
  } else {
    NumericsMatrix* A = NM_new_from_file(finput);
    fclose(finput);
    return A;
  }
  return NULL;
}

NumericsMatrix* NM_create_from_file(FILE* file) { return NM_new_from_file(file); }

NumericsMatrix* NM_create_from_filename(const char* filename) {
  FILE* finput = fopen(filename, "r");
  if (finput == NULL) {
    puts("Error while opening file");
  } else {
    NumericsMatrix* A = NM_create_from_file(finput);
    fclose(finput);
    return A;
  }
  return NULL;
}

int NM_read_in_file_scilab(NumericsMatrix* const M, FILE* file) {
  return numerics_error("NM_read_in_file_scilab", "not implemented");
}

int NM_dense_display_matlab(double* m, int nRow, int nCol, int lDim) {
  if (m) {
    int lin, col;
    if (lDim == 0) lDim = nRow;
    printf("Matrix of size\t%d\t x \t%d =\n[", nRow, nCol);
    if (nRow == 0) {
      printf("]\n");
    }
    if (nCol == 0) {
      printf("]\n");
    }

    for (lin = 0; lin < nRow; lin++) {
      for (col = 0; col < nCol; col++) {
        printf(" %.15e", m[lin + col * lDim]);
        if (col != nCol - 1) printf(",");
      }
      if (lin != nRow - 1)
        printf(";\n");
      else
        printf("]\n");
    }
  } else
    printf("Matrix : NULL\n");
  return NUMERICS_OK;
}

void NM_dense_display(double* m, int nRow, int nCol, int lDim) {
  if (m) {
    int lin, col;
    if (lDim == 0) lDim = nRow;
    printf("Matrix of size\t%d\t x \t%d =\n[", nRow, nCol);
    if (nRow == 0) {
      printf("]\n");
    }
    if (nCol == 0) {
      printf("]\n");
    }

    for (lin = 0; lin < nRow; lin++) {
      printf("[");
      for (col = 0; col < nCol; col++) {
        printf(" %.15e", m[lin + col * lDim]);
        if (col != nCol - 1) printf(",");
      }
      if (lin != nRow - 1)
        printf("],\n");
      else
        printf("]\t ]\n");
    }
  } else
    printf("Matrix : NULL\n");
}

void NM_vector_display(double* m, int nRow) {
  int lin;
  printf("vector of size\t%d\t =\n[", nRow);
  if (nRow == 0) {
    printf("]\n");
  }
  for (lin = 0; lin < nRow; lin++) {
    printf(" %.15e", m[lin]);
    if (lin != nRow - 1)
      printf(", ");
    else
      printf("]\n");
  }
}

void NM_display_storageType(const NumericsMatrix* const m) {
  assert(m);
  printf("========== Numerics Matrix\n");

  printf("========== size0 = %i, size1 = %i\n", m->size0, m->size1);

  switch (m->storageType) {
    case NM_DENSE: {
      printf("========== storageType = NM_DENSE\n");
      break;
    }
    case NM_SPARSE_BLOCK: {
      assert(m->sparse_block);
      printf("========== storageType =  NM_SPARSE_BLOCK\n");
      break;
    }
    case NM_SPARSE: {
      assert(m->sparse);
      printf("========== storageType = NM_SPARSE\n");
      switch (m->sparse->origin) {
        case NSM_TRIPLET: {
          printf("========== origin =  NSM_TRIPLET\n");
          break;
        }
        case NSM_CSC: {
          printf("========== origin =  NSM_CSC\n");
          break;
        }
        case NSM_CSR: {
          printf("========== origin =  NSM_CSR\n");
          break;
        }
        default: {
          fprintf(stderr, "NM_display ::  unknown origin %d for sparse matrix\n",
                  m->sparse->origin);
        }
      }

      printf("========== size0 = %i, size1 = %i\n", m->size0, m->size1);
      if (m->sparse->triplet) {
        printf("========== a matrix in format triplet is stored\n");
      }
      if (m->sparse->csc) {
        printf("========== a matrix in format csc is stored\n");
      }
      if (m->sparse->trans_csc) {
        printf("========== a matrix in format trans_csc is stored\n");
      }

      break;
    }
    default: {
      fprintf(stderr,
              "display_storageType for NumericsMatrix: matrix type %d not supported!\n",
              m->storageType);
    }
  }
}
void NM_display(const NumericsMatrix* const m) {
  assert(m);
  printf("========== Numerics Matrix\n");

  printf("========== size0 = %i, size1 = %i\n", m->size0, m->size1);

  switch (m->storageType) {
    case NM_DENSE: {
      printf("========== storageType = NM_DENSE\n");
      NM_dense_display(m->dense, m->size0, m->size1, m->size0);
      break;
    }
    case NM_SPARSE_BLOCK: {
      assert(m->sparse_block);
      printf("========== storageType =  NM_SPARSE_BLOCK\n");
      SBM_print(m->sparse_block);
      break;
    }
    case NM_SPARSE: {
      assert(m->sparse);
      printf("========== storageType = NM_SPARSE\n");
      switch (m->sparse->origin) {
        case NSM_TRIPLET: {
          printf("========== origin =  NSM_TRIPLET\n");
          break;
        }
        case NSM_HALF_TRIPLET: {
          printf("========== origin =  NSM_HALF_TRIPLET\n");
          break;
        }
        case NSM_CSC: {
          printf("========== origin =  NSM_CSC\n");
          break;
        }
        case NSM_CSR: {
          printf("========== origin =  NSM_CSR\n");
          break;
        }
        default: {
          fprintf(stderr, "NM_display ::  unknown origin %d for sparse matrix\n",
                  m->sparse->origin);
        }
      }

      int brief = 1;
      printf("========== size0 = %i, size1 = %i\n", m->size0, m->size1);
      if (m->sparse->triplet) {
        printf("========== a matrix in format triplet is stored\n");
        cs_print(m->sparse->triplet, brief);
      }
      if (m->sparse->csc) {
        printf("========== a matrix in format csc is stored\n");
        cs_print(m->sparse->csc, brief);
      }
      if (m->sparse->trans_csc) {
        printf("========== a matrix in format trans_csc is stored\n");
        cs_print(m->sparse->trans_csc, brief);
      }
      if (m->sparse->csr) {
        printf("========== a matrix in format csr is stored\n");
        CSparseMatrix_print(m->sparse->csr, brief);
      }

      /* else */
      /* { */
      /*   fprintf(stderr, "display for sparse matrix: no matrix found!\n"); */
      /* } */
      if (m->sparse->diag_indx) {
        printf("========== m->sparse->diag_indx = %p\n", (void*)m->sparse->diag_indx);
        for (int i = 0; i < m->size0; ++i)
          printf("diag_indices[%i] = %" PRCS_INT "\t ", i, m->sparse->diag_indx[i]);
      } else {
        printf("========== m->sparse->diag_indx --> NULL\n");
      }
      if (m->sparse->linearSolverParams) {
        printf("========== m->sparse->linearSolverParams = %p \n",
               (void*)m->sparse->linearSolverParams);
      } else {
        printf("========== m->sparse->linearSolverParams --> NULL\n");
      }

      break;
    }
    default: {
      fprintf(stderr, "display for NumericsMatrix: matrix type %d not supported!\n",
              m->storageType);
    }
  }

  if (m->internalData) {
    printf("========== internalData->iWorkSize = %lu\n", m->internalData->iWorkSize);
    printf("========== internalData->iWork = %p\n", m->internalData->iWork);

    printf("========== internalData->dWorkSize = %lu\n",
           (unsigned long)m->internalData->dWorkSize);
    printf("========== internalData->dWork = %p\n", (void*)m->internalData->dWork);
  } else {
    printf("========== internalData = NULL\n");
  }
  if (NM_destructible(m))
    printf("========== is destructible \n");
  else
    printf("========== is not destructible \n");
  if (NM_LU_factorized(m))
    printf("========== is LU factorized \n");
  else
    printf("========== is not LU factorized \n");
  if (NM_Cholesky_factorized(m))
    printf("========== is Cholesky factorized \n");
  else
    printf("========== is not Cholesky factorized \n");
  if (NM_LDLT_factorized(m))
    printf("========== is LDLT factorized \n");
  else
    printf("========== is not LDLT factorized \n");
}

int NM_display_row_by_row(const NumericsMatrix* const m) {
  assert(m);
  NM_types storageType = m->storageType;
  if (storageType == NM_DENSE) {
    printf("\n ========== Numerics Matrix of dim %dX%d\n", m->size0, m->size1);
    for (int lin = 0; lin < m->size0; lin++) {
      for (int col = 0; col < m->size1; col++) printf("%lf ", m->dense[lin + col * m->size1]);
      printf("\n");
    }
  } else if (storageType == NM_SPARSE_BLOCK)
    SBM_print(m->sparse_block);
  else {
    return numerics_error("NM_display_row_by_row", "unknown matrix storage %d", storageType);
  }
  return NUMERICS_OK;
}

double NM_get_value(const NumericsMatrix* const M, int i, int j) {
  if (!M) {
    fprintf(stderr, "NM_get_value: M is NULL\n");
    return NAN;
  }

  if ((i + 1 > M->size0) || (j + 1 > M->size1)) {
    fprintf(stderr, "NM_get_value :: out of range \n");
    return NAN;
  }
  switch (M->storageType) {
    case NM_DENSE: {
      assert(M->dense);
      return M->dense[i + j * M->size0];
    }
    case NM_SPARSE_BLOCK: {
      assert(M->sparse_block);
      return SBM_get_value(M->sparse_block, i, j);
    }
    case NM_SPARSE: {
      assert(M->sparse);
      switch (M->sparse->origin) {
        case NSM_TRIPLET: {
          assert(M->sparse->triplet);
          assert(i < M->sparse->triplet->m);
          assert(j < M->sparse->triplet->n);
          CS_INT* Mi = M->sparse->triplet->i;
          CS_INT* Mp = M->sparse->triplet->p;
          double* Mx = M->sparse->triplet->x;

          for (int idx = 0; idx < M->sparse->triplet->nz; idx++) {
            if (Mi[idx] == i && Mp[idx] == j) {
              return Mx[idx];
            }
          }
          return 0.0;
          break;
        }
        case NSM_HALF_TRIPLET: {
          assert(M->sparse->triplet);
          assert(i < M->sparse->triplet->m);
          assert(j < M->sparse->triplet->n);
          CS_INT* Mi = M->sparse->triplet->i;
          CS_INT* Mp = M->sparse->triplet->p;
          double* Mx = M->sparse->triplet->x;

          for (int idx = 0; idx < M->sparse->triplet->nz; idx++) {
            if ((Mi[idx] == i && Mp[idx] == j) || (Mi[idx] == j && Mp[idx] == i)) {
              return Mx[idx];
            }
          }
          return 0.0;
          break;
        }
        case NSM_CSC: {
          assert(M->sparse->csc);
          CS_INT* Mi = M->sparse->csc->i;
          CS_INT* Mp = M->sparse->csc->p;
          double* Mx = M->sparse->csc->x;

          for (CS_INT row = Mp[j]; row < Mp[j + 1]; row++) {
            if (i == Mi[row]) return Mx[row];
          }
          return 0.0;
          break;
        }
        case NSM_CSR: {
          assert(M->sparse->csr);
          CS_INT* Mi = M->sparse->csr->i;
          CS_INT* Mp = M->sparse->csr->p;
          double* Mx = M->sparse->csr->x;

          for (CS_INT col = Mp[i]; col < Mp[i + 1]; col++) {
            if (j == Mi[col]) return Mx[col];
          }
          return 0.0;
          break;
        }
        default: {
          fprintf(stderr, "NM_get_value ::  unknown origin %d for sparse matrix\n",
                  M->sparse->origin);
        }
      }
      break;
    }
    default:
      fprintf(stderr, "NM_get_value ::  unknown matrix storage = %d\n", M->storageType);
  }

  return 0.0;
}

int NM_entry(NumericsMatrix* M, int i, int j, double val) {
  switch (M->storageType) {
    case NM_DENSE: {
      // column major
      M->dense[i + j * M->size0] = val;
      break;
    }
    case NM_SPARSE_BLOCK: {
      CHECK_RETURN(SBM_entry(M->sparse_block, i, j, val));
      break;
    }
    case NM_SPARSE: {
      assert(M->sparse);
      switch (M->sparse->origin) {
        case NSM_TRIPLET: {
          assert(M->sparse->triplet);
          CHECK_RETURN(CSparseMatrix_entry(M->sparse->triplet, (CS_INT)i, (CS_INT)j, val));
          break;
        }
        case NSM_HALF_TRIPLET: {
          assert(M->sparse->half_triplet);
          CHECK_RETURN(
              CSparseMatrix_symmetric_entry(M->sparse->triplet, (CS_INT)i, (CS_INT)j, val));
          break;
        }
        case NSM_CSC: {
          assert(M->sparse->csc);
          CHECK_RETURN(CSparseMatrix_entry(NM_triplet(M), (CS_INT)i, (CS_INT)j, val));
          M->sparse->origin = NSM_TRIPLET;
          NM_clearCSC(M);
          NM_csc(M);
          M->sparse->origin = NSM_CSC;
          NM_clearTriplet(M);
          NM_clearHalfTriplet(M);
          break;
        }
        default: {
          return numerics_error("NM_entry", "unknown origin %d for sparse matrix\n",
                                M->sparse->origin);
        }
      }
      break;
    }
    default:
      return numerics_error("NM_entry  ", "unknown storageType %d for matrix\n",
                            M->storageType);
  }

  if (i > M->size0 - 1) {
    M->size0 = i + 1;
  }
  if (j > M->size1 - 1) {
    M->size1 = j + 1;
  }

  NM_version_sync(M);
  return 0;
}

int NM_zentry(NumericsMatrix* M, int i, int j, double val, double threshold) {
  int insertion = 0;
  switch (M->storageType) {
    case NM_DENSE: {
      // column major
      if (fabs(val) >= threshold) {
        M->dense[i + j * M->size0] = val;
        insertion = 1;
        NM_inc_version(M, NM_DENSE);
      }
      break;
    }
    case NM_SPARSE_BLOCK: {
      if (fabs(val) >= threshold) {
        /* version is incremented in SBM_zentry */
        CHECK_RETURN(SBM_entry(M->sparse_block, i, j, val));
        insertion = 1;
      }
      break;
    }
    case NM_SPARSE: {
      assert(M->sparse);
      switch (M->sparse->origin) {
        case NSM_TRIPLET: {
          assert(M->sparse->triplet);
          insertion =
              (int)(1 - CSparseMatrix_zentry(M->sparse->triplet, i, j, val, threshold));
          NSM_inc_version(M->sparse, NSM_TRIPLET);
          break;
        }
        case NSM_HALF_TRIPLET: {
          assert(M->sparse->half_triplet);
          insertion = (int)(1 - CSparseMatrix_symmetric_zentry(M->sparse->triplet, i, j, val,
                                                               threshold));
          NSM_inc_version(M->sparse, NSM_HALF_TRIPLET);
          break;
        }
        case NSM_CSC: {
          assert(M->sparse->csc);
          insertion = (int)(1 - CSparseMatrix_zentry(NM_triplet(M), i, j, val, threshold));
          NSM_inc_version(M->sparse, NSM_TRIPLET);

          M->sparse->origin = NSM_TRIPLET;
          NM_clearCSC(M);
          NM_csc(M);
          M->sparse->origin = NSM_CSC;
          NM_clearTriplet(M);
          NM_clearHalfTriplet(M);
          break;
        }
        default: {
          return numerics_error("NM_zentry", "unknown origin %d for sparse matrix\n",
                                M->sparse->origin);
        }
      }
      break;
    }
    default:
      return numerics_error("NM_zentry  ", "unknown storageType %d for matrix\n",
                            M->storageType);
  }
  if (insertion) {
    if (i > M->size0 - 1) {
      M->size0 = i + 1;
    }
    if (j > M->size1 - 1) {
      M->size1 = j + 1;
    }
  }

  NM_version_sync(M);
  return 0;
}

size_t NM_nnz(const NumericsMatrix* M) {
  switch (M->storageType) {
    case NM_DENSE: {
      return (size_t)(M->size0 * M->size1);
    }
    case NM_SPARSE_BLOCK: {
      return SBM_nnz(M->sparse_block);
    }
    case NM_SPARSE: {
      assert(M->sparse);
      return NSM_nnz(NSM_get_origin(M->sparse));
    }
    default:
      numerics_warning("NM_nnz", "Unsupported matrix type %d in %s", M->storageType, "NM_nnz");
      return SIZE_MAX;
  }
}

bool NM_equal(NumericsMatrix* A, NumericsMatrix* B) {
  return NM_compare(A, B, DBL_EPSILON * 2);
}

bool NM_compare(NumericsMatrix* A, NumericsMatrix* B, double tol) {
  DEBUG_BEGIN("NM_compare(NumericsMatrix* A, NumericsMatrix* B, double tol)\n");
  if (!A || !B) return false;
  if (A->size0 != B->size0) {
    return false;
  }
  if (A->size1 != B->size1) {
    return false;
  }
  double a, b;
  for (int i = 0; i < A->size0; i++) {
    for (int j = 0; j < A->size1; j++) {
      /* DEBUG_PRINTF("error %i %i = %e\n",i,j, fabs(NM_get_value(A, i, j) - NM_get_value(B, i,
       * j))); */
      a = NM_get_value(A, i, j);
      b = NM_get_value(B, i, j);
      if (fabs(a - b) >= tol || (isnan(a) && !isnan(b)) || (!isnan(a) && isnan(b))) {
        DEBUG_PRINTF("A(%i,%i) = %e\t, B(%i,%i) = %e\t,  error = %e\n", i, j, a, i, j, b,
                     fabs(a - b));

        printf("A(%i,%i) = %e\t, B(%i,%i) = %e\t,  error = %e\n", i, j, a, i, j, b,
               fabs(a - b));
        return false;
      }
    }
  }
  DEBUG_END("NM_compare(NumericsMatrix* A, NumericsMatrix* B, double tol)\n");
  return true;
}

void NM_assert(NM_types type, NumericsMatrix* M) {
#ifndef NDEBUG
  assert(M && "NM_assert :: the matrix is NULL");
  assert(M->storageType == type && "NM_assert :: the matrix has the wrong type");
  switch (type) {
    case NM_DENSE:
      assert(M->dense);
      break;
    case NM_SPARSE_BLOCK:
      assert(M->sparse_block);
      break;
    case NM_SPARSE:
      assert(M->sparse);
      break;
    default:
      assert(0 && "NM_assert :: unknown storageType");
  }
#endif
}

int NM_check(const NumericsMatrix* const A) {
  int info = 0;
  if (!A->sparse) return info;

  if (A->sparse->csc) info = CSparseMatrix_check_csc(A->sparse->csc);
  if (A->sparse->csr) info = info ? info : CSparseMatrix_check_csc(A->sparse->csr);
  if (A->sparse->triplet) info = info ? info : CSparseMatrix_check_triplet(A->sparse->triplet);
  return info;
}

int NM_isnan(NumericsMatrix* M) {
  switch (M->storageType) {
    case NM_DENSE:
      assert(M->dense);
      return NV_isnan(M->dense, M->size0 * M->size1);
    case NM_SPARSE: {
      assert(M->sparse);
      size_t nnz = NSM_nnz(NSM_get_origin(M->sparse));
      return NV_isnan(NM_csc(M)->x, (int)nnz);
    }
    default:
      numerics_warning("NM_isnan", "Unsupported matrix type %d in %s", M->storageType,
                       "NM_isnan");
      return 1;
  }
}

NumericsMatrix* NM_copy(const NumericsMatrix* A) {
  assert(A);
  NumericsMatrix* B = NM_create(A->storageType, A->size0, A->size1);
  if (B == NULL) {
    return NULL;
  }

  int sizeA = A->size0 * A->size1;
  switch (A->storageType) {
    case NM_DENSE: {
      B->dense = NV_alloc(sizeA);
      NV_copy(sizeA, A->dense, B->dense);

      NM_set_version(B, NM_DENSE, NM_version(A, NM_DENSE));
      break;
    }
    case NM_SPARSE_BLOCK: {
      SBM_free(B->sparse_block, SBM_FREE_ALL);
      B->sparse_block = SBM_new();
      SBM_copy(A->sparse_block, B->sparse_block);

      NM_set_version(B, NM_SPARSE_BLOCK, NM_version(A, NM_SPARSE_BLOCK));
      break;
    }
    case NM_SPARSE: {
      NumericsSparseMatrix* A_ = A->sparse;
      NumericsSparseMatrix* B_ = numericsSparseMatrix(B);

      /* version management done in NSM_copy */
      NSM_copy(A_, B_);
      break;
    }
    default:
      NM_free(B);
      numerics_error_log("NM_copy", "The type of the source matrix is unknown.");
      return NULL;
  }
  NM_internalData_copy(A, B);
#ifdef SICONOS_HAS_MPI
  NM_MPI_copy(A, B);
#endif
#ifdef WITH_MUMPS
  NM_MUMPS_copy(A, B);
#endif

  /* The returned matrix is always a fully owned, destructible copy. */
  NM_unpreserve(B);
  B->destructible = B;

  assert(NM_destructible(B));
  assert(NM_max_version(B) == NM_max_version(A));

  NM_version_sync(B);
  return B;
}

int NM_version_copy(const NumericsMatrix* const A, NumericsMatrix* B) {
  assert(A);
  assert(B);
  switch (A->storageType) {
    case NM_DENSE: {
      NM_set_version(B, NM_DENSE, NM_version(A, NM_DENSE));
      break;
    }
    case NM_SPARSE_BLOCK: {
      NM_set_version(B, NM_SPARSE_BLOCK, NM_version(A, NM_SPARSE_BLOCK));
      break;
    }
    case NM_SPARSE: {
      assert(A->sparse);
      assert(B->sparse);
      NSM_version_copy(A->sparse, B->sparse);
      break;
    }
    default: {
      return numerics_error("NM_version_copy", "unknown id");
    }
  }
  return 0;
}

NumericsMatrix* NM_copy_to_sparse(const NumericsMatrix* A, double threshold) {
  DEBUG_BEGIN("NM_copy_to_sparse(...)\n")
  assert(A);
  NumericsMatrix* B = NM_create(NM_SPARSE, A->size0, A->size1);
  if (B == NULL) {
    return NULL;
  }

  switch (A->storageType) {
    case NM_DENSE: {
      B->sparse->triplet = cs_spalloc(0, 0, 1, 1, 1);
      B->sparse->origin = NSM_TRIPLET;
      /* version set in NM_dense_to_sparse */
      NM_dense_to_sparse((NumericsMatrix*)A, B, threshold);
      break;
    }
    case NM_SPARSE_BLOCK: {
      // XXX this is suboptimal since the matrix A might have already been converted
      // to csc or triplet --xhub

      B->sparse_block = (SparseBlockStructuredMatrix*)A->sparse_block;
      B->storageType = NM_SPARSE_BLOCK;
      NM_triplet(B);
      B->sparse_block = NULL;
      B->storageType = NM_SPARSE;

      NSM_inc_version(B->sparse, NSM_TRIPLET);
      break;
    }
    case NM_SPARSE: {
      NM_free(B);
      B = NM_copy(A);
      break;
    }
    default: {
      NM_free(B);
      numerics_error_log("NM_copy_to_sparse", "Unsupported storage type %d", A->storageType);
      return NULL;
    }
  }
  DEBUG_END("NM_copy_to_sparse(...)\n")

  NM_version_sync(B);
  NM_version_sync((NumericsMatrix*)A);
  return B;
}

int NM_to_dense(NumericsMatrix* A, NumericsMatrix* B) {
  if (!B->dense) {
    B->dense = NV_calloc(A->size0 * A->size1);
  } else if (B->size0 != A->size0 || B->size0 != A->size0) {
    free(B->dense);
    B->dense = NV_calloc(A->size0 * A->size1);
  }

  assert(B->dense);

  B->size0 = A->size0;
  B->size1 = A->size1;
  B->storageType = NM_DENSE;

  unsigned long src_version;
  switch (A->storageType) {
    case NM_DENSE: {
      NV_copy(A->size0 * A->size1, A->dense, B->dense);
      src_version = NM_version(A, NM_DENSE);
      break;
    }
    case NM_SPARSE_BLOCK: {
      SBM_to_dense(A->sparse_block, B->dense);
      src_version = NM_version(A, NM_SPARSE_BLOCK);
      break;
    }
    case NM_SPARSE: {
      assert(A->sparse);
      NSM_to_dense(A->sparse, B->dense);
      assert(NSM_version(A->sparse, NSM_latest_id(A->sparse)) ==
             NSM_version(A->sparse, A->sparse->origin));
      src_version = NSM_version(A->sparse, A->sparse->origin);
      break;
    }
    default: {
      return numerics_error("NM_to_dense", "Unsupported storage type %d, exiting!\n",
                            A->storageType);
    }
  }
  /* invalidations */
  NM_clearSparse(B);
  NM_clearSparseBlock(B);

  if (A == B) {
    /* on the same matrix, the versions are the same */
    NM_set_version(B, NM_DENSE, src_version);
  } else {
    /* increment the version to the max */
    NM_inc_version(B, NM_DENSE);
  }

  NM_version_sync(A);
  return 0;
}

void NM_dense_to_sparse(NumericsMatrix* A, NumericsMatrix* B, double threshold) {
  assert(A->dense);
  assert(B->sparse->triplet);
  for (int i = 0; i < A->size0; ++i) {
    for (int j = 0; j < A->size1; ++j) {
      CHECK_RETURN(CSparseMatrix_zentry(B->sparse->triplet, i, j, A->dense[i + A->size0 * j],
                                        threshold));
    }
  }
  /* we update explicitely the size of B since it may be wrong if
     the last column if full of zero (for instance for a zero matrix)*/
  B->sparse->triplet->m = A->size0;
  B->sparse->triplet->n = A->size1;

  if (A == B) {
    /* on the same matrix, the versions are the same */
    NSM_set_version(B->sparse, NSM_TRIPLET, NM_version(A, NM_DENSE));
  } else {
    /* increment the version to the max */
    NSM_inc_version(B->sparse, NSM_TRIPLET);
  }
  NM_version_sync(A);
}
NumericsSparseMatrix* numericsSparseMatrix(NumericsMatrix* A) {
  if (!A->sparse) {
    A->sparse = NSM_new();
  }
  return A->sparse;
}

CSparseMatrix* NM_triplet(NumericsMatrix* A) {
  if (numericsSparseMatrix(A)->triplet &&
      (NM_max_version(A) > NSM_version(numericsSparseMatrix(A), NSM_TRIPLET))) {
    NM_clearTriplet(A);
  }

  assert(NM_version(A, A->storageType) == NM_max_version(A));

  if (!numericsSparseMatrix(A)->triplet)
  //    ||
  //     NSM_version(numericsSparseMatrix(A), NSM_TRIPLET) <
  //     NSM_max_version(numericsSparseMatrix(A)))
  {
    switch (A->storageType) {
      case NM_DENSE: {
        /* Invalidation of previously constructed csc storage. */
        /* If we want to avoid this -> rewrite cs_compress with reallocation. */
        NM_clearCSC(A);
        NM_clearCSR(A);
        NM_clearCSCTranspose(A);

        A->sparse->origin = NSM_TRIPLET;

        A->sparse->triplet = cs_spalloc(0, 0, 1, 1, 1);

        if (A->dense) {
          /* version set in NM_dense_to_sparse */
          NM_dense_to_sparse(A, A, DBL_EPSILON);
        } else if (A->size0 > 0 || A->size1 > 0) {
          numerics_error_log("NM_triplet", "dense matrix has no data");
          cs_spfree(A->sparse->triplet);
          A->sparse->triplet = NULL;
          return NULL;
        }
        break;
      }
      case NM_SPARSE_BLOCK: {
        /* Invalidation of previously constructed csc storage. */
        /* If we want to avoid this -> rewrite cs_compress with reallocation. */
        NM_clearCSC(A);
        NM_clearCSR(A);
        NM_clearCSCTranspose(A);

        A->sparse->origin = NSM_TRIPLET;

        A->sparse->triplet = cs_spalloc(0, 0, 1, 1, 1);

        assert(A->sparse_block);
        /* iteration on row, cr : current row */
        for (int cr = 0; cr < A->sparse_block->filled1 - 1; ++cr) {
          for (int bn = A->sparse_block->index1_data[cr];
               bn < A->sparse_block->index1_data[cr + 1]; ++bn) {
            /* cc : current column */
            int cc = A->sparse_block->index2_data[bn];
            int inbr = A->sparse_block->blocksize0[cr];
            int roffset = 0;
            int coffset = 0;
            if (cr != 0) {
              roffset = A->sparse_block->blocksize0[cr - 1];
              inbr -= roffset;
            }
            int inbc = A->sparse_block->blocksize1[cc];
            if (cc != 0) {
              coffset = A->sparse_block->blocksize1[cc - 1];
              inbc -= coffset;
            }
            for (int j = 0; j < inbc; ++j) {
              for (int i = 0; i < inbr; ++i) {
                CHECK_RETURN(CSparseMatrix_entry(A->sparse->triplet, (CS_INT)(i + roffset),
                                                 (CS_INT)(j + coffset),
                                                 A->sparse_block->block[bn][i + j * inbr]));
              }
            }
          }
        }
        NSM_set_version(A->sparse, NSM_TRIPLET, NM_version(A, NM_SPARSE_BLOCK));
        break;
      }
      case NM_SPARSE: {
        switch (A->sparse->origin) {
          case NSM_CSC: {
            assert(A->sparse->csc);
            A->sparse->triplet = NM_csc_to_triplet(A->sparse->csc);
            NSM_set_version(A->sparse, NSM_TRIPLET, NSM_version(A->sparse, NSM_CSC));
            break;
          }
          case NSM_CSR: {
            assert(A->sparse->csr);
            A->sparse->triplet = NM_csr_to_triplet(A->sparse->csr);
            NSM_set_version(A->sparse, NSM_TRIPLET, NSM_version(A->sparse, NSM_CSR));
            break;
          }
          default:
          case NSM_UNKNOWN: {
            NSM_UNKNOWN_ERR("NM_triplet", A->sparse->origin);
            return NULL;
          }
        }
        break;
        default: {
          numerics_error_log("NM_triplet", "unknown matrix type");
          return NULL;
        }
      }
    }
  }
  assert(A->sparse->triplet);

  NM_version_sync(A);

  assert(NM_max_version(A) == NSM_version(A->sparse, NSM_TRIPLET));
  return A->sparse->triplet;
}

CSparseMatrix* NM_half_triplet(NumericsMatrix* A) {
  if (!A) return NULL;
  assert(NM_version(A, A->storageType) == NM_max_version(A));

  if (numericsSparseMatrix(A)->half_triplet &&
      (NM_max_version(A) > NSM_version(numericsSparseMatrix(A), NSM_HALF_TRIPLET))) {
    NM_clearHalfTriplet(A);
  }

  if (!numericsSparseMatrix(A)->half_triplet) {
    switch (A->storageType) {
      case NM_DENSE: {
        /* Invalidation of previously constructed csc storage. */
        /* If we want to avoid this -> rewrite cs_compress with reallocation. */
        NM_clearCSC(A);
        NM_clearCSR(A);
        NM_clearCSCTranspose(A);

        A->sparse->origin = NSM_HALF_TRIPLET;

        A->sparse->half_triplet = cs_spalloc(0, 0, 1, 1, 1);

        numerics_error_log("NM_half_triplet", "conversion from dense is not implemented");
        cs_spfree(A->sparse->half_triplet);
        A->sparse->half_triplet = NULL;
        return NULL;
      }
      case NM_SPARSE_BLOCK: {
        /* Invalidation of previously constructed csc storage. */
        /* If we want to avoid this -> rewrite cs_compress with reallocation. */
        NM_clearCSC(A);
        NM_clearCSR(A);
        NM_clearCSCTranspose(A);

        A->sparse->origin = NSM_HALF_TRIPLET;

        A->sparse->half_triplet = cs_spalloc(0, 0, 1, 1, 1);

        assert(A->sparse_block);
        /* iteration on row, cr : current row */
        for (int cr = 0; cr < A->sparse_block->filled1 - 1; ++cr) {
          for (int bn = A->sparse_block->index1_data[cr];
               bn < A->sparse_block->index1_data[cr + 1]; ++bn) {
            /* cc : current column */
            int cc = A->sparse_block->index2_data[bn];
            int inbr = A->sparse_block->blocksize0[cr];
            int roffset = 0;
            int coffset = 0;
            if (cr != 0) {
              roffset = A->sparse_block->blocksize0[cr - 1];
              inbr -= roffset;
            }
            int inbc = A->sparse_block->blocksize1[cc];
            if (cc != 0) {
              coffset = A->sparse_block->blocksize1[cc - 1];
              inbc -= coffset;
            }
            for (int j = 0; j < inbc; ++j) {
              for (int i = 0; i < inbr; ++i) {
                CHECK_RETURN(CSparseMatrix_symmetric_entry(
                    A->sparse->half_triplet, (CS_INT)(i + roffset), (CS_INT)(j + coffset),
                    A->sparse_block->block[bn][i + j * inbr]));
              }
            }
          }
        }
        NSM_set_version(A->sparse, NSM_HALF_TRIPLET, NM_version(A, NM_SPARSE_BLOCK));
        break;
      }
      case NM_SPARSE: {
        switch (A->sparse->origin) {
          case NSM_TRIPLET: {
            A->sparse->half_triplet = NM_csc_to_half_triplet(NM_csc(A));
            NSM_set_version(A->sparse, NSM_HALF_TRIPLET, NSM_version(A->sparse, NSM_TRIPLET));

            break;
          }
          case NSM_CSC: {
            assert(A->sparse->csc);
            A->sparse->half_triplet = NM_csc_to_half_triplet(A->sparse->csc);
            NSM_set_version(A->sparse, NSM_HALF_TRIPLET, NSM_version(A->sparse, NSM_CSC));

            break;
          }
          case NSM_CSR: {
            numerics_error_log("NM_half_triplet", "conversion from CSR is not implemented");
            return NULL;
          }
          default:
          case NSM_UNKNOWN: {
            NSM_UNKNOWN_ERR("NM_half_triplet", (int)A->sparse->origin);
            return NULL;
          }
        }
        break;
        default: {
          numerics_error_log("NM_half_triplet", "unknown matrix type");
          return NULL;
        }
      }
    }
  }
  assert(A->sparse->half_triplet);
  NM_version_sync(A);
  return A->sparse->half_triplet;
}

CSparseMatrix* NM_csc(NumericsMatrix* A) {
  DEBUG_BEGIN("NM_csc(NumericsMatrix *A)\n");
  if (!A) return NULL;

  assert(NM_version(A, A->storageType) == NM_max_version(A));

  if (numericsSparseMatrix(A)->csc &&
      (NM_max_version(A) > NSM_version(numericsSparseMatrix(A), NSM_CSC))) {
    NM_clearCSC(A);
  }

  if (!numericsSparseMatrix(A)->csc) {
    assert(A->sparse);
    switch (A->sparse->origin) {
      case NSM_TRIPLET:
      case NSM_UNKNOWN: {
#ifdef WITH_UMFPACK
        // Fix issue https://github.com/siconos/siconos/issues/496
        CSparseMatrix* Atri = NM_triplet(A);
        if (Atri->m <= 0 || Atri->n <= 0) {
          /* umfpack_*_triplet_to_col rejects empty matrices (n_nonpositive) */
          A->sparse->csc = cs_compress(Atri);
          NSM_set_version(A->sparse, NSM_CSC, NSM_version(A->sparse, NSM_TRIPLET));
          break;
        }

        NM_csc_alloc(A, Atri->nz);

        CSparseMatrix* Acsc = A->sparse->csc;

        if (!Acsc) return NULL;

        CS_INT status =
            UMFPACK_FN(triplet_to_col)(Atri->m, Atri->n, Atri->nz, Atri->i, Atri->p, Atri->x,
                                       Acsc->p, Acsc->i, Acsc->x, NULL);

        if (status) {
          numerics_error("NM_csc", "umfpack_*_triplet_to_col: cannot get csc from triplet");
          return NULL;
        }
#else
        /*  triplet -> csc with allocation */
        A->sparse->csc = cs_compress(NM_triplet(A));
#endif
        NSM_set_version(A->sparse, NSM_CSC, NSM_version(A->sparse, NSM_TRIPLET));
        break;
      }
      case NSM_CSR: {
        A->sparse->csc = NM_csr_to_csc(NM_csr(A));
        NSM_set_version(A->sparse, NSM_CSC, NSM_version(A->sparse, NSM_CSR));
        break;
      }
      case NSM_HALF_TRIPLET: {
        numerics_error_log("NM_csc", "cannot get csc from half triplet");
        return NULL;
      }
      default: {
        NSM_UNKNOWN_ERR("NM_csc", A->sparse->origin);
        return NULL;
      }
    }

    assert(A->sparse->csc);
    NM_clearCSCTranspose(A);
  }

  assert(A->sparse->csc);
  assert(A->sparse->csc->m == A->size0 && "inconsistent size of csc storage");
  assert(A->sparse->csc->n == A->size1 && "inconsistent size of csc storage");

  DEBUG_END("NM_csc(NumericsMatrix *A)\n");

  assert(NSM_version(A->sparse, NSM_TRIPLET) <= NSM_version(A->sparse, NSM_CSC));

  assert(NSM_version(A->sparse, NSM_CSR) <= NSM_version(A->sparse, NSM_CSC));

  NM_version_sync(A);
  return A->sparse->csc;
}

CSparseMatrix* NM_csc_trans(NumericsMatrix* A) {
  if (!numericsSparseMatrix(A)->trans_csc) {
    assert(A->sparse);
    A->sparse->trans_csc = cs_transpose(NM_csc(A), 1); /* value = 1
                                                        * ->
                                                        * allocation */
  }

  // NM_version_sync(A);
  return A->sparse->trans_csc;
}

CSparseMatrix* NM_csr(NumericsMatrix* A) {
  if (!A) return NULL;
  assert(NM_version(A, A->storageType) == NM_max_version(A));

  if (numericsSparseMatrix(A)->csr &&
      (NM_max_version(A) > NSM_version(numericsSparseMatrix(A), NSM_CSR))) {
    printf("clear CSR\n");

    NM_clearCSR(A);
  }

  if (!numericsSparseMatrix(A)->csr) {
    assert(A->sparse);
    switch (A->sparse->origin) {
      case NSM_TRIPLET:
      case NSM_UNKNOWN: {
        /*  triplet -> csr with allocation */
        A->sparse->csr = NM_triplet_to_csr(NM_triplet(A));
        NSM_set_version(A->sparse, NSM_CSR, NSM_version(A->sparse, NSM_TRIPLET));
        break;
      }
        /* MB: there was a bug here */
        /*    case NSM_CSR:*/
      case NSM_CSC: {
        A->sparse->csr = NM_csc_to_csr(NM_csr(A));
        NSM_set_version(A->sparse, NSM_CSC, NSM_version(A->sparse, NSM_CSC));
        break;
      }
      case NSM_HALF_TRIPLET: {
        numerics_error_log("NM_csr", "cannot get csr from half triplet");
        return NULL;
      }
      default: {
        NSM_UNKNOWN_ERR("NM_csr", A->sparse->origin);
        return NULL;
      }
    }

    assert(A->sparse->csr);
  }

  assert(NSM_version(A->sparse, NSM_TRIPLET) <= NSM_version(A->sparse, NSM_CSR));

  assert(NSM_version(A->sparse, NSM_CSR) <= NSM_version(A->sparse, NSM_CSR));

  NM_version_sync(A);
  return A->sparse->csr;
}

/* Numerics Matrix wrapper  for y <- alpha A x + beta y */
void NM_csc_alloc(NumericsMatrix* A, CS_INT nzmax) {
  numericsSparseMatrix(A)->csc = cs_spalloc(A->size0, A->size1, nzmax, 1, 0);
}

void NM_csc_empty_alloc(NumericsMatrix* A, CS_INT nzmax) {
  NM_csc_alloc(A, nzmax);
  CS_INT* Ap = numericsSparseMatrix(A)->csc->p;
  for (int i = 0; i < A->size1 + 1; i++) Ap[i] = 0;
  // CS_INT* Ai = numericsSparseMatrix(A)->csc->i;
  // for (int i =0 ; i < nzmax ; i++)  Ai[i]= 0;
}

void NM_triplet_alloc(NumericsMatrix* A, CS_INT nzmax) {
  numericsSparseMatrix(A)->triplet = cs_spalloc(A->size0, A->size1, nzmax, 1, 1);
  numericsSparseMatrix(A)->origin = NSM_TRIPLET;
}

NumericsMatrix* NM_add(double alpha, NumericsMatrix* A, double beta, NumericsMatrix* B) {
  assert(A->size0 == B->size0 && "NM_add :: A->size0 != B->size0 ");
  assert(A->size1 == B->size1 && "NM_add :: A->size1 != B->size1 ");

  /* The storageType  for C inherits from A except for NM_SPARSE_BLOCK */
  NumericsMatrix* C;
  if (A->storageType == NM_DENSE) {
    C = NM_create_with_data(A->storageType, A->size0, A->size1,
                            NV_calloc((size_t)A->size0 * (size_t)A->size1));
  } else {
    C = NM_create(A->storageType, A->size0, A->size1);
  }

/* should we copy the whole internal data ? */
/*NM_internalData_copy(A, C);*/
#ifdef SICONOS_HAS_MPI
  NM_MPI_copy(A, C);
#endif
#ifdef WITH_MUMPS
  NM_MUMPS_copy(A, C);
#endif

  switch (A->storageType) {
    case NM_DENSE: {
      int nm = A->size0 * A->size1;
      NV_copy(nm, A->dense, C->dense);
      NV_scal(nm, alpha, C->dense);
      switch (B->storageType) {
        case NM_DENSE: {
          NV_axpy(nm, beta, B->dense, C->dense);
          NM_inc_version(C, NM_DENSE);
          break;
        }
        case NM_SPARSE_BLOCK:
        case NM_SPARSE: {
          NumericsMatrix* B_dense = NM_create(NM_DENSE, A->size0, A->size1);
          NM_to_dense(B, B_dense);
          /* MB: where is cleaned B_dense ? */
          NV_axpy(nm, beta, B_dense->dense, C->dense);
          NM_inc_version(C, NM_DENSE);
          break;
        }
        default: {
          numerics_error_log("NM_add", "Unsupported storage type %d, exiting!\n",
                             B->storageType);
          return NULL;
        }
      }
      break;
    }
    case NM_SPARSE_BLOCK:
    case NM_SPARSE: {
      CSparseMatrix* result = cs_add(NM_csc(A), NM_csc(B), alpha, beta);
      assert(result && "NM_add :: cs_add failed");
      NSM_fix_csc(result);
      NumericsSparseMatrix* C_nsm = numericsSparseMatrix(C);

      C_nsm->csc = result;
      C_nsm->origin = NSM_CSC;
      C->storageType = NM_SPARSE;

      NSM_set_version(C->sparse, NSM_CSC, NM_max_version(C));
      NSM_inc_version(C->sparse, NSM_CSC);
      break;
    }
    default: {
      numerics_error_log("NM_add:", "unsupported matrix storage %d", A->storageType);
      return NULL;
    }
  }

  NM_version_sync(C);
  return C;
}

int NM_scal(double alpha, NumericsMatrix* A) {
  switch (A->storageType) {
    case NM_DENSE: {
      int nm = A->size0 * A->size1;
      NV_scal(nm, alpha, A->dense);
      NM_inc_version(A, NM_DENSE);
      break;
    }
    case NM_SPARSE_BLOCK: {
      /* version incremented in SBM_scal */
      SBM_scal(alpha, A->sparse_block);
      break;
    }
    case NM_SPARSE: {
      CSparseMatrix_scal(alpha, NM_csc(A));
      NSM_inc_version(A->sparse, NSM_CSC);
      A->sparse->origin = NSM_CSC;
      /* Invalidations */
      NM_clearTriplet(A);
      NM_clearHalfTriplet(A);
      NM_clearCSCTranspose(A);
      NM_clearCSR(A);
      break;
    }
    default: {
      return numerics_error("NM_scal:", "unsupported matrix storage %d", A->storageType);
    }
  }

  NM_version_sync(A);
  return 0;
}

int NM_add_to_diag3(NumericsMatrix* M, double alpha) {
  size_t n = (size_t)M->size0;
  switch (M->storageType) {
    case NM_DENSE: {
      for (size_t indx = 0; indx < n * n; indx += n + 1) M->dense[indx] += alpha;
      NM_inc_version(M, NM_DENSE);
      break;
    }
    case NM_SPARSE_BLOCK: {
      for (int ic = 0; ic < M->size0 / 3; ++ic) {
        int diagPos = SBM_diagonal_block_index(M->sparse_block, ic);
        M->sparse_block->block[diagPos][0] += alpha;
        M->sparse_block->block[diagPos][4] += alpha;
        M->sparse_block->block[diagPos][8] += alpha;
      }
      NM_inc_version(M, NM_SPARSE_BLOCK);
      break;
    }
    case NM_SPARSE: {
      /* NSM_diag_indices modifies M->sparse->origin */
      CS_INT* diag_indices = NSM_diag_indices(M);

      DEBUG_EXPR(printf("diag_indices:\n"); for (size_t i = 0; i < n; ++i)
                     printf("diag_indices[%zu] = %li\t ", i, diag_indices[i]););

      /* assert (NM_version(M, M->sparse->origin) == */
      /*         NSM_version(M->sparse, NSM_latest_id(M->sparse))); */
      assert(NSM_version(M->sparse, M->sparse->origin) ==
             NSM_version(M->sparse, NSM_latest_id(M->sparse)));

      double* Mx = NSM_data(M->sparse);
      for (size_t i = 0; i < n; ++i) Mx[diag_indices[i]] += alpha;

      NSM_inc_version(M->sparse, M->sparse->origin);
      break;
    }
    default:
      return numerics_error("NM_add_to_diag3", "unsupported matrix storage %d",
                            M->storageType);
  }

  NM_version_sync(M);
  return NUMERICS_OK;
}
int NM_add_to_diag5(NumericsMatrix* M, double alpha) {
  size_t n = (size_t)M->size0;
  switch (M->storageType) {
    case NM_DENSE: {
      for (size_t indx = 0; indx < n * n; indx += n + 1) M->dense[indx] += alpha;
      break;
    }
    case NM_SPARSE_BLOCK: {
      for (int ic = 0; ic < M->size0 / 5; ++ic) {
        int diagPos = SBM_diagonal_block_index(M->sparse_block, ic);
        M->sparse_block->block[diagPos][0] += alpha;
        M->sparse_block->block[diagPos][6] += alpha;
        M->sparse_block->block[diagPos][12] += alpha;
        M->sparse_block->block[diagPos][18] += alpha;
        M->sparse_block->block[diagPos][24] += alpha;
      }
      break;
    }
    case NM_SPARSE: {
      CS_INT* diag_indices = NSM_diag_indices(M);

      DEBUG_EXPR(printf("diag_indices:\n"); for (size_t i = 0; i < n; ++i)
                     printf("diag_indices[%zu] = %li\t ", i, diag_indices[i]););

      double* Mx = NSM_data(M->sparse);
      for (size_t i = 0; i < n; ++i) Mx[diag_indices[i]] += alpha;

      break;
    }
    default:
      return numerics_error("NM_add_to_diag5", "unsupported matrix storage %d",
                            M->storageType);
  }

  NM_version_sync(M);
  return NUMERICS_OK;
}

int NM_extract_diag_block(NumericsMatrix* M, int block_row_nb, int start_row, int size,
                          double** Block) {
  NM_types storageType = M->storageType;
  switch (storageType) {
    case NM_DENSE: {
      double* Mptr = M->dense + (M->size0 + 1) * start_row;
      double* Bmat = *Block;
      /* The part of MM which corresponds to the current block is copied into MLocal */
      for (size_t i = 0; i < (size_t)size; ++i) {
        NV_memcpy(Bmat, Mptr, size);
        Mptr += M->size0;
        Bmat += size;
      }
      break;
    }
    case NM_SPARSE_BLOCK: {
      int diagPos = SBM_diagonal_block_index(M->sparse_block, block_row_nb);
      (*Block) = M->sparse_block->block[diagPos];
      break;
    }
    case NM_SPARSE: {
      NSM_extract_block(M, *Block, start_row, start_row, size, size);
      break;
    }
    default: {
      return numerics_error("NM_extract_diag_block", "unsupported matrix storage %d",
                            M->storageType);
    }
  }
  return NUMERICS_OK;
}
int NM_extract_diag_block3(NumericsMatrix* M, int block_row_nb, double** Block) {
  NM_types storageType = M->storageType;
  switch (storageType) {
    case NM_DENSE: {
      double* Mptr = M->dense + (M->size0 + 1) * (block_row_nb + block_row_nb + block_row_nb);
      double* Bmat = *Block;
      /* The part of MM which corresponds to the current block is copied into MLocal */
      Bmat[0] = Mptr[0];
      Bmat[1] = Mptr[1];
      Bmat[2] = Mptr[2];
      Mptr += M->size0;
      Bmat[3] = Mptr[0];
      Bmat[4] = Mptr[1];
      Bmat[5] = Mptr[2];
      Mptr += M->size0;
      Bmat[6] = Mptr[0];
      Bmat[7] = Mptr[1];
      Bmat[8] = Mptr[2];
      break;
    }
    case NM_SPARSE_BLOCK: {
      int diagPos = SBM_diagonal_block_index(M->sparse_block, block_row_nb);
      (*Block) = M->sparse_block->block[diagPos];
      break;
    }
    case NM_SPARSE: {
      int start_row = 3 * block_row_nb;
      NSM_extract_block(M, *Block, start_row, start_row, 3, 3);
      break;
    }
    default: {
      return numerics_error("NM_extract_diag_block3", "unsupported matrix storage %d",
                            M->storageType);
    }
  }
  return NUMERICS_OK;
}
int NM_extract_diag_block2(NumericsMatrix* M, int block_row_nb, double** Block) {
  NM_types storageType = M->storageType;
  switch (storageType) {
    case NM_DENSE: {
      double* Mptr = M->dense + (M->size0 + 1) * (block_row_nb + block_row_nb);
      double* Bmat = *Block;
      /* The part of MM which corresponds to the current block is copied into MLocal */
      Bmat[0] = Mptr[0];
      Bmat[1] = Mptr[1];
      Mptr += M->size0;
      Bmat[2] = Mptr[0];
      Bmat[3] = Mptr[1];
      break;
    }
    case NM_SPARSE_BLOCK: {
      int diagPos = SBM_diagonal_block_index(M->sparse_block, block_row_nb);
      (*Block) = M->sparse_block->block[diagPos];
      break;
    }
    case NM_SPARSE: {
      int start_row = 2 * block_row_nb;
      NSM_extract_block(M, *Block, start_row, start_row, 2, 2);
      break;
    }
    default: {
      return numerics_error("NM_extract_diag_block2", "unsupported matrix storage %d",
                            M->storageType);
    }
  }
  return NUMERICS_OK;
}

int NM_extract_diag_block5(NumericsMatrix* M, int block_row_nb, double** Block) {
  NM_types storageType = M->storageType;
  switch (storageType) {
    case NM_DENSE: {
      double* Mptr = M->dense + (M->size0 + 1) * (block_row_nb + block_row_nb + block_row_nb +
                                                  block_row_nb + block_row_nb);
      double* Bmat = *Block;
      /* The part of MM which corresponds to the current block is copied into MLocal */
      Bmat[0] = Mptr[0];
      Bmat[1] = Mptr[1];
      Bmat[2] = Mptr[2];
      Bmat[3] = Mptr[3];
      Bmat[4] = Mptr[4];
      Mptr += M->size0;
      Bmat[5] = Mptr[0];
      Bmat[6] = Mptr[1];
      Bmat[7] = Mptr[2];
      Bmat[8] = Mptr[3];
      Bmat[9] = Mptr[4];
      Mptr += M->size0;
      Bmat[10] = Mptr[0];
      Bmat[11] = Mptr[1];
      Bmat[12] = Mptr[2];
      Bmat[13] = Mptr[3];
      Bmat[14] = Mptr[4];
      Mptr += M->size0;
      Bmat[15] = Mptr[0];
      Bmat[16] = Mptr[1];
      Bmat[17] = Mptr[2];
      Bmat[18] = Mptr[3];
      Bmat[19] = Mptr[4];
      Mptr += M->size0;
      Bmat[20] = Mptr[0];
      Bmat[21] = Mptr[1];
      Bmat[22] = Mptr[2];
      Bmat[23] = Mptr[3];
      Bmat[24] = Mptr[4];
      break;
    }
    case NM_SPARSE_BLOCK: {
      assert(0); /* this has to be checked carefully */
      int diagPos = SBM_diagonal_block_index(M->sparse_block, block_row_nb);
      (*Block) = M->sparse_block->block[diagPos];
      break;
    }
    case NM_SPARSE: {
      int start_row = 5 * block_row_nb;
      NSM_extract_block(M, *Block, start_row, start_row, 5, 5);
      break;
    }
    default: {
      return numerics_error("NM_extract_diag_block5", "unsupported matrix storage %d",
                            M->storageType);
    }
  }
  return NUMERICS_OK;
}
int NM_copy_diag_block3(NumericsMatrix* M, int block_row_nb, double** Block) {
  NM_types storageType = M->storageType;
  switch (storageType) {
    case NM_DENSE: {
      double* Mptr = M->dense + (M->size0 + 1) * (block_row_nb + block_row_nb + block_row_nb);
      double* Bmat = *Block;
      /* The part of MM which corresponds to the current block is copied into MLocal */
      Bmat[0] = Mptr[0];
      Bmat[1] = Mptr[1];
      Bmat[2] = Mptr[2];
      Mptr += M->size0;
      Bmat[3] = Mptr[0];
      Bmat[4] = Mptr[1];
      Bmat[5] = Mptr[2];
      Mptr += M->size0;
      Bmat[6] = Mptr[0];
      Bmat[7] = Mptr[1];
      Bmat[8] = Mptr[2];
      break;
    }
    case NM_SPARSE_BLOCK: {
      int diagPos = SBM_diagonal_block_index(M->sparse_block, block_row_nb);
      double* Mptr = M->sparse_block->block[diagPos];
      double* Bmat = *Block;
      /* The part of MM which corresponds to the current block is copied into MLocal */
      Bmat[0] = Mptr[0];
      Bmat[1] = Mptr[1];
      Bmat[2] = Mptr[2];
      Bmat[3] = Mptr[3];
      Bmat[4] = Mptr[4];
      Bmat[5] = Mptr[5];
      Bmat[6] = Mptr[6];
      Bmat[7] = Mptr[7];
      Bmat[8] = Mptr[8];
      break;
    }
    case NM_SPARSE: {
      int start_row = 3 * block_row_nb;
      NSM_extract_block(M, *Block, start_row, start_row, 3, 3);
      break;
    }
    default: {
      return numerics_error("NM_copy_diag_block3", "unsupported matrix storage %d",
                            M->storageType);
    }
  }
  return NUMERICS_OK;
}

SparseBlockStructuredMatrix* NM_extract_diagonal_blocks(NumericsMatrix* M, int block_size) {
  if (!M) return NULL;
  NM_types storageType = M->storageType;

  if (M->size0 != M->size1) return NULL;
  if (M->size0 % block_size != 0) return NULL;

  SparseBlockStructuredMatrix* sbm = SBM_new();
  sbm->nbblocks = (M->size0 / block_size);

  switch (storageType) {
    /* case NM_DENSE: { */
    /*   break; */
    /* } */
    /* case NM_SPARSE_BLOCK: { */
    /*   break; */
    /* } */
    case NM_SPARSE: {
      sbm->block = NSM_extract_diagonal_blocks(M, block_size);
      break;
    }
    default: {
      numerics_error_log("NM_extract_diagonal_blocks",
                         "works only if M is of type NM_SPARSE.");
      return NULL;
    }
  }
  return sbm;
}
NumericsMatrix* NM_remove_diagonal_blocks(NumericsMatrix* M, int block_size) {
  if (!M) return NULL;
  NM_types storageType = M->storageType;

  if (M->size0 != M->size1) return NULL;
  if (M->size0 % block_size != 0) return NULL;

  NumericsMatrix* out = NULL;

  switch (storageType) {
    /* case NM_DENSE: { */
    /*   break; */
    /* } */
    /* case NM_SPARSE_BLOCK: { */
    /*   break; */
    /* } */
    case NM_SPARSE: {
      CSparseMatrix* out_cs = NSM_remove_diagonal_blocks(M, block_size);
      out = NM_create(NM_SPARSE, M->size0, M->size1);
      out->sparse->origin = NSM_TRIPLET;
      out->sparse->triplet = out_cs;
      break;
    }
    default: {
      numerics_error_log("NM_remove_diagonal_blocks", "unknown matrix storage %d",
                         storageType);
      return NULL;
    }
  }
  return out;
}
int NM_insert(NumericsMatrix* A, const NumericsMatrix* const B, const int start_i,
              const int start_j) {
  DEBUG_BEGIN("NM_insert\n");

  DEBUG_EXPR(NM_display_storageType(A););
  DEBUG_EXPR(NM_display_storageType(B););

  /* validation */
  assert(A->size0 >= B->size0);
  assert(A->size1 >= B->size1);

  int end_i = start_i + B->size0;
  int end_j = start_j + B->size1;
  assert(start_i <= end_i);
  assert(start_j <= end_j);
  assert(end_i <= A->size0);
  assert(end_j <= A->size1);

  /* trivial case when size(A) == size(B) */
  if (A->size0 == B->size0 && A->size1 == B->size1) {
    /* version managed in NM_copy */
    NumericsMatrix* B_copy = NM_copy(B);
    NM_clear(A);
    *A = *B_copy;
    A->destructible = A;
    free(B_copy);
    DEBUG_END("NM_insert\n");
    return 0;
  }
  /* DEBUG_PRINTF("NM_insert -- A->storageType = %i\n", A->storageType); */
  /* check the case when A is sparse block matrix */
  switch (A->storageType) {
    case NM_SPARSE: {
      switch (A->sparse->origin) {
        case NSM_TRIPLET: {
          break;
        }
        case NSM_CSC: {
          if (A->sparse->triplet) cs_spfree(A->sparse->triplet); /* stale copy */
          A->sparse->triplet = NM_csc_to_triplet(A->sparse->csc);
          NSM_set_version(A->sparse, NSM_TRIPLET, NSM_version(A->sparse, NSM_CSC));
          break;
        }
        case NSM_CSR: {
          if (A->sparse->triplet) cs_spfree(A->sparse->triplet); /* stale copy */
          A->sparse->triplet = NM_csr_to_triplet(A->sparse->csr);
          NSM_set_version(A->sparse, NSM_TRIPLET, NSM_version(A->sparse, NSM_CSR));

          break;
        }
        default: {
          return numerics_error("NM_insert", "unknown origin %d for matrix A\n",
                                A->sparse->origin);
        }
      }
      A->sparse->origin = NSM_TRIPLET;
      break;
    }
    case NM_DENSE: {
      break;
    }
    default: {
      return numerics_error("NM_insert", "unknown storageType %d for numerics matrix A\n",
                            A->storageType);
    }
  }
  /* DEBUG_PRINTF("NM_insert -- B->storageType = %i\n", B->storageType); */

  /* the entries of B are read in its origin storage: B is not modified */
  switch (B->storageType) {
    case NM_SPARSE: {
      const CSparseMatrix* Bs = NULL;
      switch (B->sparse->origin) {
        case NSM_TRIPLET:
          Bs = B->sparse->triplet;
          break;
        case NSM_CSC:
          Bs = B->sparse->csc;
          break;
        case NSM_CSR:
          Bs = B->sparse->csr;
          break;
        default: {
          return numerics_error("NM_insert", "unknown origin %d for matrix B\n",
                                B->sparse->origin);
        }
      }
      assert(Bs);
      const CS_INT* Bp = Bs->p;
      const CS_INT* Bi = Bs->i;
      const double* Bx = Bs->x;
      if (B->sparse->origin == NSM_TRIPLET) {
        /* entry k: row Bi[k], column Bp[k] */
        for (CS_INT k = 0; k < Bs->nz; k++)
          NM_entry(A, (int)Bi[k] + start_i, (int)Bp[k] + start_j, Bx[k]);
      } else {
        /* compressed: Bp indexes the columns (CSC) or the rows (CSR), Bi the other index */
        const int csc = (B->sparse->origin == NSM_CSC);
        const CS_INT outer = csc ? Bs->n : Bs->m;
        for (CS_INT o = 0; o < outer; o++)
          for (CS_INT k = Bp[o]; k < Bp[o + 1]; k++) {
            const int row = (int)(csc ? Bi[k] : o), col = (int)(csc ? o : Bi[k]);
            NM_entry(A, row + start_i, col + start_j, Bx[k]);
          }
      }
      break;
    }
    case NM_SPARSE_BLOCK:
    case NM_DENSE: {
      /* could be optimized */
      double val;
      for (int i = start_i; i < end_i; ++i) {
        for (int j = start_j; j < end_j; ++j) {
          val = NM_get_value(B, i - start_i, j - start_j);
          NM_entry(A, i, j, val);
        }
      }
      break;
    }
    default: {
      return numerics_error("NM_insert", "unknown storageType %d for numerics matrix B\n",
                            B->storageType);
    }
  }
  DEBUG_END("NM_insert\n");
  NM_version_sync(A);
  return 0;
}

void NM_update_size(NumericsMatrix* A) {
  switch (A->storageType) {
    case NM_DENSE: {
      /* Can't do anything here ...  */
      break;
    }
    case NM_SPARSE_BLOCK: {
      assert(A->sparse_block);
      assert(A->sparse_block->blocknumber0 > 0);
      assert(A->sparse_block->blocknumber1 > 0);
      A->size0 = (int)A->sparse_block->blocksize0[A->sparse_block->blocknumber0 - 1];
      A->size1 = (int)A->sparse_block->blocksize1[A->sparse_block->blocknumber1 - 1];
      DEBUG_PRINT("NM_update_size :: to be implemented for NM_SPARSE_BLOCK");
      break;
    }
    case NM_SPARSE: {
      assert(A->sparse);
      switch (A->sparse->origin) {
        case NSM_CSC: {
          A->size0 = (int)A->sparse->csc->m;
          A->size1 = (int)A->sparse->csc->n;
          break;
        }
        case NSM_CSR: {
          A->size0 = (int)A->sparse->csc->m;
          A->size1 = (int)A->sparse->csc->n;
          break;
        }
        case NSM_TRIPLET: {
          A->size0 = (int)A->sparse->triplet->m;
          A->size1 = (int)A->sparse->triplet->n;
          break;
        }
        case NSM_HALF_TRIPLET: {
          A->size0 = (int)A->sparse->half_triplet->m;
          A->size1 = (int)A->sparse->half_triplet->n;
          break;
        }
        default: {
          assert(0 &&
                 "NM_update_size :: sparse matrice but neither csc nor triplet are != NULL");
        }
      }
      break;
    }
    default:
      DEBUG_PRINT("NM_update_size :: default case");
  }
  NM_version_sync(A);
}

int NM_prod_mv_3x3(int sizeX, int sizeY, NumericsMatrix* A, double* const x, double* y) {
  assert(A);
  assert(x);
  assert(y);
  assert(A->size0 == sizeY);
  assert(A->size1 == sizeX);
  double alpha = 1;
  double beta = 1;

  NM_types storage = A->storageType;

  /* double* storage */

  assert(NM_version(A, A->storageType) == NM_version(A, NM_latest_id(A)));
  switch (storage) {
    case NM_DENSE:
      cblas_dgemv(CblasColMajor, CblasNoTrans, sizeY, sizeX, alpha, A->dense, sizeY, x, 1,
                  beta, y, 1);
      break;
    /* SparseBlock storage */
    case NM_SPARSE_BLOCK:
      SBM_gemv_3x3(sizeX, sizeY, A->sparse_block, x, y);
      break;
    /* coordinate */
    case NM_SPARSE:
      CSparseMatrix_aaxpby(alpha, NM_csc(A), x, beta, y);
      break;

    default:
      return numerics_error("NM_prod_mv_3x3", " vector prod(A,x,y) failed, unknown storage\n");
  }

  NM_version_sync(A);
  return 0;
}

void NM_gemv(const double alpha, NumericsMatrix* A, const double* x, const double beta,
             double* y) {
  assert(A);
  assert(x);
  assert(y);

  switch (A->storageType) {
    case NM_DENSE: {
      cblas_dgemv(CblasColMajor, CblasNoTrans, A->size0, A->size1, alpha, A->dense, A->size0,
                  x, 1, beta, y, 1);

      break;
    }

    case NM_SPARSE_BLOCK: {
      SBM_gemv(A->size1, A->size0, alpha, A->sparse_block, x, beta, y);

      break;
    }

    case NM_SPARSE: {
      assert(A->storageType == NM_SPARSE);
      CHECK_RETURN(CSparseMatrix_aaxpby(alpha, NM_csc(A), x, beta, y));
      break;
    }
    default: {
      assert(0 && "NM_gemv unknown storageType");
    }
  }
  NM_version_sync(A);
}

/* Numerics Matrix wrapper  for y <- alpha trans(A) x + beta y */
void NM_tgemv(const double alpha, NumericsMatrix* A, const double* x, const double beta,
              double* y) {
  switch (A->storageType) {
    case NM_DENSE: {
      cblas_dgemv(CblasColMajor, CblasTrans, A->size0, A->size1, alpha, A->dense, A->size0, x,
                  1, beta, y, 1);
      break;
    }
    case NM_SPARSE_BLOCK:
    case NM_SPARSE: {
      CHECK_RETURN(CSparseMatrix_aaxpby(alpha, NM_csc_trans(A), x, beta, y));
      break;
    }
    default: {
      assert(0 && "NM_tgemv unknown storageType");
    }
  }
  NM_version_sync(A);
}

/* Insert the submatrix B into the matrix A on the position defined in
 * (start_i, start_j) position.
 */
int NM_row_prod(int sizeX, int sizeY, int currentRowNumber, NumericsMatrix* A,
                const double* const x, double* y, int init) {
  assert(A);
  assert(x);
  assert(y);
  assert(A->size0 >= sizeY);
  assert(A->size1 == sizeX);

  NM_types storage = A->storageType;

  /* double* storage */
  if (storage == NM_DENSE) {
    int incx = A->size0, incy = 1;
    double* mat = A->dense;
    if (init == 0) /* y += subAx */
    {
      for (int row = 0; row < sizeY; row++)
        y[row] += cblas_ddot(sizeX, &mat[currentRowNumber + row], incx, x, incy);
    } else {
      for (int row = 0; row < sizeY; row++)
        y[row] = cblas_ddot(sizeX, &mat[currentRowNumber + row], incx, x, incy);
    }

  }
  /* SparseBlock storage */
  else if (storage == NM_SPARSE_BLOCK)
    SBM_row_prod(sizeX, sizeY, currentRowNumber, A->sparse_block, x, y, init);
  /* Sparse storage */
  else if (storage == NM_SPARSE) {
    if (init) {
      NV_memzero(y, sizeY);
    }

    CSparseMatrix* M;
    if (A->sparse->origin == NSM_CSR) {
      M = NM_csr(A);
    } else {
      M = NM_csc_trans(A);
    }

    CS_INT* Mp = M->p;
    CS_INT* Mi = M->i;
    double* Mx = M->x;

    for (int i = 0; i < sizeY; ++i) {
      for (CS_INT p = Mp[currentRowNumber + i]; p < Mp[currentRowNumber + i + 1]; ++p) {
        y[i] += Mx[p] * x[Mi[p]];
      }
    }
  } else {
    fprintf(stderr,
            "Numerics, NumericsMatrix, product matrix - vector NM_row_prod(A,x,y) failed, "
            "unknown storage\n");
    return numerics_error("NM_row_prod", "unsupported matrix storage %d", A->storageType);
  }

  NM_version_sync(A);
  return NUMERICS_OK;
}

int NM_row_prod_no_diag(int sizeX, int sizeY, int block_start, int row_start,
                        NumericsMatrix* A, double* restrict x, double* restrict y,
                        double* restrict xsave, bool init) {
  assert(A);
  assert(x);
  assert(y);
  assert(A->size0 >= sizeY);
  assert(A->size1 == sizeX);

  switch (A->storageType) {
    case NM_DENSE: {
      double* xSave;
      if (xsave)
        xSave = xsave;
      else
        xSave = NV_alloc(sizeY);

      NV_memcpy(xSave, &x[row_start], sizeY);
      NV_memzero(&x[row_start], sizeY);

      double* M = A->dense + row_start;
      int incx = A->size0;
      int incy = 1;
      if (init) {
        NV_memzero(y, sizeY);
      }
      for (int i = 0; i < sizeY; ++i) {
        y[i] += cblas_ddot(A->size0, M, incx, x, incy);
        ++M;
      }

      NV_memcpy(&x[row_start], xSave, sizeY);

      if (!xsave) {
        free(xSave);
      }

      break;
    }
    case NM_SPARSE_BLOCK: {
      SBM_row_prod_no_diag(sizeX, sizeY, block_start, A->sparse_block, x, y, init);
      break;
    }
    case NM_SPARSE: {
      double* xSave;
      if (xsave)
        xSave = xsave;
      else
        xSave = NV_alloc(sizeY);

      NV_memcpy(xSave, &x[row_start], sizeY);
      NV_memzero(&x[row_start], sizeY);

      if (init) {
        NV_memzero(y, sizeY);
      }

      CSparseMatrix* M;
      if (A->sparse->origin == NSM_CSR) {
        M = NM_csr(A);
      } else {
        M = NM_csc_trans(A);
      }

      CS_INT* Mp = M->p;
      CS_INT* Mi = M->i;
      double* Mx = M->x;

      for (int i = 0, j = row_start; i < sizeY; ++i, ++j) {
        for (CS_INT p = Mp[j]; p < Mp[j + 1]; ++p) {
          y[i] += Mx[p] * x[Mi[p]];
        }
      }

      NV_memcpy(&x[row_start], xSave, sizeY);

      if (!xsave) {
        free(xSave);
      }
      break;
    }
    default: {
      fprintf(
          stderr,
          "Numerics, NumericsMatrix, product matrix - vector NM_row_prod_no_diag(A,x,y)\n");
      return numerics_error("NM_row_prod_no_diag", "unsupported matrix storage %d",
                            A->storageType);
    }
  }

  NM_version_sync(A);
  return NUMERICS_OK;
}

int NM_row_prod_no_diag3(int sizeX, int block_start, int row_start, NumericsMatrix* A,
                         double* x, double* y, bool init) {
  assert(A);
  assert(x);
  assert(y);
  assert((size_t)A->size0 >= 3);
  assert(A->size1 == sizeX);

  switch (A->storageType) {
    case NM_DENSE: {
      if (init) {
        y[0] = 0.;
        y[1] = 0.;
        y[2] = 0.;
      }
      double* M = A->dense;
      assert(M);
      int incx = sizeX, incy = 1;
      int in = row_start, it = row_start + 1, is = row_start + 2;
      double rin = x[in];
      double rit = x[it];
      double ris = x[is];
      x[in] = 0.;
      x[it] = 0.;
      x[is] = 0.;
      y[0] += cblas_ddot((blasint)sizeX, &M[in], incx, x, incy);
      y[1] += cblas_ddot((blasint)sizeX, &M[it], incx, x, incy);
      y[2] += cblas_ddot((blasint)sizeX, &M[is], incx, x, incy);
      x[in] = rin;
      x[it] = rit;
      x[is] = ris;
      break;
    }
    case NM_SPARSE_BLOCK: {
      /* qLocal += rowMB * x
       * with rowMB the row of blocks of MGlobal which corresponds
       * to the current contact
       */
      SBM_row_prod_no_diag_3x3(sizeX, 3, block_start, A->sparse_block, x, y);
      break;
    }
    case NM_SPARSE: {
      if (init) {
        y[0] = 0.;
        y[1] = 0.;
        y[2] = 0.;
      }

      int in = row_start, it = row_start + 1, is = row_start + 2;
      double rin = x[in];
      double rit = x[it];
      double ris = x[is];
      x[in] = 0.;
      x[it] = 0.;
      x[is] = 0.;

      CSparseMatrix* M;
      if (A->sparse->origin == NSM_CSR) {
        M = NM_csr(A);
      } else {
        M = NM_csc_trans(A);
      }

      CS_INT* Mp = M->p;
      CS_INT* Mi = M->i;
      CS_ENTRY* Mx = M->x;
// #define OPTIMIZE_ROW_PROD_NO_DIAG3_FOR_SPARSE
#ifdef OPTIMIZE_ROW_PROD_NO_DIAG3_FOR_SPARSE
      // Try to optimize for 3x3 blocks
      // the idea is to optimize cache access by using continuous values in the x vector
      // the optimization is risky if one of the block is not dense.
      // since

      CS_INT j = row_start;
      CS_INT p = Mp[j];
      CS_INT p_1 = Mp[j + 1];
      CS_INT p_2 = Mp[j + 2];

      while (p < Mp[j + 1]) {
        y[0] += Mx[p] * x[Mi[p]] + Mx[p + 1] * x[Mi[p + 1]] + Mx[p + 2] * x[Mi[p + 2]];
        y[1] +=
            Mx[p_1] * x[Mi[p_1]] + Mx[p_1 + 1] * x[Mi[p_1 + 1]] + Mx[p_1 + 2] * x[Mi[p_1 + 2]];
        ;
        y[2] +=
            Mx[p_2] * x[Mi[p_2]] + Mx[p_2 + 1] * x[Mi[p_2 + 1]] + Mx[p_2 + 2] * x[Mi[p_2 + 2]];
        ;
        // printf("j = %i\t p = %i \t, i = %i % i %i \n", j, p, Mi[p], Mi[p_1], Mi[p_2]);
        p = p + 3;
        p_1 = p_1 + 3;
        p_2 = p_2 + 3;
      }

      /* // the following version is slower? */
      /* while (p < Mp[j + 1]) */
      /* 	{ */
      /* 	  CS_INT i0 = Mi[p]; */
      /* 	  CS_INT i1 = Mi[p+1]; */
      /* 	  CS_INT i2 = Mi[p+2]; */

      /* 	 y[0]+=  Mx[p] * x[i0] + Mx[p+1] * x[i1]+ Mx[p+2] * x[i2]; */
      /* 	 y[1]+=  Mx[p_1] * x[i0]+ Mx[p_1+1] * x[i1]+ Mx[p_1+2] * x[i2];; */
      /* 	 y[2]+=  Mx[p_2] * x[i0]+ Mx[p_2+1] * x[i1]+ Mx[p_2+2] * x[i2];; */
      /* 	 //printf("j = %i\t p = %i \t, i = %i % i %i \n", j, p, Mi[p], Mi[p_1],
       * Mi[p_2]); */
      /* 	 p = p+3; */
      /* 	 p_1 = p_1+3; */
      /* 	 p_2 = p_2+3; */
      /* 	} */
#else
      for (int i = 0, j = row_start; i < 3; ++i, ++j) {
        for (CS_INT p = Mp[j]; p < Mp[j + 1]; ++p) {
          y[i] += Mx[p] * x[Mi[p]];
        }
      }
#endif

      x[in] = rin;
      x[it] = rit;
      x[is] = ris;
      break;
    }
    default: {
      fprintf(stderr, "NM_row_prod_no_diag3 :: unknown matrix storage %d\n", A->storageType);
      return numerics_error("NM_row_prod_no_diag3", "unsupported matrix storage %d",
                            A->storageType);
    }
  }

  NM_version_sync(A);
  return NUMERICS_OK;
}

int NM_row_prod_no_diag3_parallel(int sizeX, int block_start, int row_start, NumericsMatrix* A,
                                  double* x, double* y, bool init) {
  assert(A);
  assert(x);
  assert(y);
  assert((size_t)A->size0 >= 3);
  assert(A->size1 == sizeX);

  switch (A->storageType) {
    case NM_DENSE: {
      if (init) {
        y[0] = 0.;
        y[1] = 0.;
        y[2] = 0.;
      }
      double* M = A->dense;
      assert(M);
      int incx = sizeX, incy = 1;
      int in = row_start, it = row_start + 1, is = row_start + 2;
      /* Before diagonal */
      // Maybe i can use cblas_dgemv() here
      y[0] += cblas_ddot(row_start, &M[in], incx, x, incy);
      y[1] += cblas_ddot(row_start, &M[it], incx, x, incy);
      y[2] += cblas_ddot(row_start, &M[is], incx, x, incy);
      /* After diagonal */
      y[0] += cblas_ddot(sizeX - row_start - 3, &M[in + (row_start + 3) * sizeX], incx,
                         &x[row_start + 3], incy);
      y[1] += cblas_ddot(sizeX - row_start - 3, &M[it + (row_start + 3) * sizeX], incx,
                         &x[row_start + 3], incy);
      y[2] += cblas_ddot(sizeX - row_start - 3, &M[is + (row_start + 3) * sizeX], incx,
                         &x[row_start + 3], incy);
      break;
    }
    case NM_SPARSE_BLOCK: {
      /* qLocal += rowMB * x
       * with rowMB the row of blocks of MGlobal which corresponds
       * to the current contact
       */
      SBM_row_prod_no_diag_3x3(sizeX, 3, block_start, A->sparse_block, x, y);
      break;
    }
    case NM_SPARSE: {
      if (init) {
        y[0] = 0.;
        y[1] = 0.;
        y[2] = 0.;
      }

      int64_t in = (int64_t)row_start, it = (int64_t)row_start + 1,
              is = (int64_t)row_start + 2;

      CSparseMatrix* M;
      if (A->sparse->origin == NSM_CSR) {
        M = NM_csr(A);
      } else {
        M = NM_csc_trans(A);
      }

      CS_INT* Mp = M->p;
      CS_INT* Mi = M->i;
      double* Mx = M->x;

      for (int i = 0, j = row_start; i < 3; ++i, ++j) {
        for (CS_INT p = Mp[j]; p < Mp[j + 1]; ++p) {
          if ((Mi[p] != in) && (Mi[p] != it) && (Mi[p] != is)) y[i] += Mx[p] * x[Mi[p]];
        }
      }
      break;
    }
    default: {
      return numerics_error("NM_row_prod_no_diag3_parallel", "unsupported matrix storage %d",
                            A->storageType);
    }
  }
  return NUMERICS_OK;
}

int NM_row_prod_no_diag2(int sizeX, int block_start, int row_start, NumericsMatrix* A,
                         double* x, double* y, bool init) {
  assert(A);
  assert(x);
  assert(y);
  assert((size_t)A->size0 >= 2);
  assert(A->size1 == sizeX);

  switch (A->storageType) {
    case NM_DENSE: {
      if (init) {
        y[0] = 0.;
        y[1] = 0.;
      }
      double* M = A->dense;
      assert(M);
      int incx = sizeX, incy = 1;
      int in = row_start, it = row_start + 1;
      double rin = x[in];
      double rit = x[it];
      x[in] = 0.;
      x[it] = 0.;
      y[0] += cblas_ddot((blasint)sizeX, &M[in], incx, x, incy);
      y[1] += cblas_ddot((blasint)sizeX, &M[it], incx, x, incy);
      x[in] = rin;
      x[it] = rit;
      break;
    }
    case NM_SPARSE_BLOCK: {
      /* qLocal += rowMB * x
       * with rowMB the row of blocks of MGlobal which corresponds
       * to the current contact
       */
      SBM_row_prod_no_diag_2x2(sizeX, 2, block_start, A->sparse_block, x, y);
      break;
    }
    case NM_SPARSE: {
      if (init) {
        y[0] = 0.;
        y[1] = 0.;
      }

      int in = row_start, it = row_start + 1;
      double rin = x[in];
      double rit = x[it];
      x[in] = 0.;
      x[it] = 0.;

      CSparseMatrix* M;
      if (A->sparse->origin == NSM_CSR) {
        M = NM_csr(A);
      } else {
        M = NM_csc_trans(A);
      }

      CS_INT* Mp = M->p;
      CS_INT* Mi = M->i;
      double* Mx = M->x;

      for (int i = 0, j = row_start; i < 2; ++i, ++j) {
        for (CS_INT p = Mp[j]; p < Mp[j + 1]; ++p) {
          y[i] += Mx[p] * x[Mi[p]];
        }
      }

      x[in] = rin;
      x[it] = rit;

      break;
    }
    default: {
      fprintf(stderr, "NM_row_prod_no_diag2 :: unknown matrix storage %d\n", A->storageType);
      return numerics_error("NM_row_prod_no_diag2", "unsupported matrix storage %d",
                            A->storageType);
    }
  }
  return NUMERICS_OK;
}

int NM_row_prod_no_diag2_parallel(int sizeX, int block_start, int row_start, NumericsMatrix* A,
                                  double* x, double* y, bool init) {
  assert(A);
  assert(x);
  assert(y);
  assert((size_t)A->size0 >= 2);
  assert(A->size1 == sizeX);

  switch (A->storageType) {
    case NM_DENSE: {
      if (init) {
        y[0] = 0.;
        y[1] = 0.;
      }
      double* M = A->dense;
      assert(M);
      int incx = sizeX, incy = 1;
      int in = row_start, it = row_start + 1;
      /* Before diagonal */
      // Maybe i can use cblas_dgemv() here
      y[0] += cblas_ddot(row_start, &M[in], incx, x, incy);
      y[1] += cblas_ddot(row_start, &M[it], incx, x, incy);
      /* After diagonal */
      y[0] += cblas_ddot(sizeX - row_start - 2, &M[in + (row_start + 2) * sizeX], incx,
                         &x[row_start + 2], incy);
      y[1] += cblas_ddot(sizeX - row_start - 2, &M[it + (row_start + 2) * sizeX], incx,
                         &x[row_start + 2], incy);
      break;
    }
    case NM_SPARSE_BLOCK: {
      /* qLocal += rowMB * x
       * with rowMB the row of blocks of MGlobal which corresponds
       * to the current contact
       */
      SBM_row_prod_no_diag_2x2(sizeX, 2, block_start, A->sparse_block, x, y);
      break;
    }
    case NM_SPARSE: {
      if (init) {
        y[0] = 0.;
        y[1] = 0.;
      }

      CSparseMatrix* M;
      if (A->sparse->origin == NSM_CSR) {
        M = NM_csr(A);
      } else {
        M = NM_csc_trans(A);
      }

      int64_t in = (int64_t)row_start, it = (int64_t)row_start + 1;

      CS_INT* Mp = M->p;
      CS_INT* Mi = M->i;
      double* Mx = M->x;

      for (int i = 0, j = row_start; i < 2; ++i, ++j) {
        for (CS_INT p = Mp[j]; p < Mp[j + 1]; ++p) {
          if ((Mi[p] != in) && (Mi[p] != it)) y[i] += Mx[p] * x[Mi[p]];
        }
      }
      break;
    }
    default: {
      return numerics_error("NM_row_prod_no_diag2_parallel", "unsupported matrix storage %d",
                            A->storageType);
    }
  }
  return NUMERICS_OK;
}

int NM_row_prod_no_diag1x1(int sizeX, int block_start, int row_start, NumericsMatrix* A,
                           double* x, double* y, bool init) {
  assert(A);
  assert(x);
  assert(y);
  assert((size_t)A->size0 >= 1);
  assert(A->size1 == sizeX);

  switch (A->storageType) {
    case NM_DENSE: {
      if (init) {
        y[0] = 0.;
      }
      double* M = A->dense;
      assert(M);
      int incx = sizeX, incy = 1;
      double xin = x[row_start];

      x[row_start] = 0.;
      y[0] += cblas_ddot((blasint)sizeX, &M[row_start], incx, x, incy);
      x[row_start] = xin;
      break;
    }
    case NM_SPARSE_BLOCK: {
      /* qLocal += rowMB * x
       * with rowMB the row of blocks of MGlobal which corresponds
       * to the current contact
       */
      SBM_row_prod_no_diag_1x1(sizeX, 1, block_start, A->sparse_block, x, y);
      break;
    }
    case NM_SPARSE: {
      if (init) {
        y[0] = 0.;
      }

      double rin = x[row_start];
      x[row_start] = 0.;

      CSparseMatrix* M;
      if (A->sparse->origin == NSM_CSR) {
        M = NM_csr(A);
      } else {
        M = NM_csc_trans(A);
      }

      CS_INT* Mp = M->p;
      CS_INT* Mi = M->i;
      double* Mx = M->x;

      for (CS_INT p = Mp[row_start]; p < Mp[row_start + 1]; ++p) {
        y[0] += Mx[p] * x[Mi[p]];
      }
      x[row_start] = rin;
      break;
    }
    default: {
      fprintf(stderr, "NM_row_prod_no_diag3 :: unknown matrix storage %d\n", A->storageType);
      return numerics_error("NM_row_prod_no_diag1x1", "unsupported matrix storage %d",
                            A->storageType);
    }
  }

  NM_version_sync(A);
  return NUMERICS_OK;
}

int NM_block_prod(int start_i, int start_j, int size_i, int size_j, NumericsMatrix* A,
                  const double* x, double* y, int init) {
  assert(A);
  assert(x);
  assert(y);

  switch (A->storageType) {
    case NM_DENSE: {
      int incx = A->size0, incy = 1;
      double* mat = A->dense;
      if (init == 0) {
        for (int row = 0; row < size_i; row++)
          y[row] += cblas_ddot(size_j, &mat[start_i + row + incx * start_j], incx, &x[start_j],
                               incy);
      } else {
        for (int row = 0; row < size_i; row++)
          y[row] = cblas_ddot(size_j, &mat[start_i + row + incx * start_j], incx, &x[start_j],
                              incy);
      }
      break;
    }
    case NM_SPARSE: {
      if (init) {
        for (int row = 0; row < size_i; row++) {
          y[row] = 0.;
        }
      }

      CSparseMatrix* S = NULL;
      if (A->storageType == NM_SPARSE) {
        if (A->sparse->origin == NSM_CSR) {
          S = NM_csr(A);
        } else {
          S = NM_csc_trans(A);
        }
      }

      CS_INT* Mp = S->p;
      CS_INT* Mi = S->i;
      double* Mx = S->x;

      for (int row = 0; row < size_i; row++) {
        for (CS_INT p = Mp[start_i + row]; p < Mp[start_i + row + 1]; ++p) {
          if ((start_j <= Mi[p]) && (Mi[p] < start_j + size_j)) {
            y[row] += Mx[p] * x[Mi[p]];
          }
        }
      }
      break;
    }
    case NM_SPARSE_BLOCK: {
      return numerics_error("NM_block_prod", "unsupported matrix storage %d", A->storageType);
    }
    default: {
      return numerics_error("NM_block_prod", "unsupported matrix storage %d", A->storageType);
    }
  }

  NM_version_sync(A);
  return NUMERICS_OK;
}

int NM_block_prod_no_diag_one_row(int local_row, int start_i, int size_i, NumericsMatrix* A,
                                  const double* x, double* left, double* right, int init) {
  assert(A);
  assert(x);
  assert(left);
  assert(right);

  int sizeX = size_i;

  switch (A->storageType) {
    case NM_DENSE: {
      int incx = A->size0, incy = 1;
      double* mat = A->dense;
      if (init) {
        right[local_row] = 0.;
        left[local_row] = 0.;
      }

      left[local_row] += cblas_ddot(local_row, &mat[start_i + local_row + incx * start_i],
                                    incx, &x[start_i], incy);
      right[local_row] += cblas_ddot(
          sizeX - local_row - 1, &mat[start_i + local_row + incx * (start_i + local_row + 1)],
          incx, &x[start_i + local_row + 1], incy);

      break;
    }
    case NM_SPARSE: {
      if (init) {
        right[local_row] = 0.;
        left[local_row] = 0.;
      }

      CSparseMatrix* S = NULL;
      if (A->storageType == NM_SPARSE) {
        if (A->sparse->origin == NSM_CSR) {
          S = NM_csr(A);
        } else {
          S = NM_csc_trans(A);
        }
      }

      CS_INT* Mp = S->p;
      CS_INT* Mi = S->i;
      double* Mx = S->x;

      for (CS_INT p = Mp[start_i + local_row]; p < Mp[start_i + local_row + 1]; ++p) {
        if ((start_i <= Mi[p]) && (Mi[p] < start_i + size_i)) {
          if (Mi[p] < start_i + local_row)
            left[local_row] += Mx[p] * x[Mi[p]];
          else if (Mi[p] > start_i + local_row)
            right[local_row] += Mx[p] * x[Mi[p]];
        }
      }

      break;
    }
    case NM_SPARSE_BLOCK: {
      return numerics_error("NM_block_prod_no_diag_one_row", "unsupported matrix storage %d",
                            A->storageType);
    }
    default: {
      return numerics_error("NM_block_prod_no_diag_one_row", "unsupported matrix storage %d",
                            A->storageType);
    }
  }

  NM_version_sync(A);
  return NUMERICS_OK;
}

int NM_row_prod_graph(int sizeX, int block, int row, int size_left, int col_start_right,
                      NumericsMatrix* A, size_t* permutation, const double* x, double* left,
                      double* right, bool init) {
  assert(A);
  assert(x);
  assert(left);
  assert(right);
  assert((size_t)A->size0 >= 1);
  assert(A->size1 == sizeX);

  switch (A->storageType) {
    case NM_DENSE: {
      if (init) {
        left[0] = 0.;
        right[0] = 0.;
      }
      double* M = A->dense;
      assert(M);
      int incx = sizeX;

      int col;

      for (int j = 0; j < sizeX; j++) {
        col = (int)permutation[j];
        if (col < size_left)
          left[0] += M[row + incx * j] * x[j];
        else if (col >= col_start_right)
          right[0] += M[row + incx * j] * x[j];
      }

      break;
    }
    case NM_SPARSE_BLOCK: {
      /* qLocal += rowMB * x
       * with rowMB the row of blocks of MGlobal which corresponds
       * to the current contact
       */

      /* NOT IMPLEMENTED */
      // SBM_row_prod_no_diag_1x1(sizeX, 1, block, A->sparse_block, x, y);
      break;
    }
    case NM_SPARSE: {
      if (init) {
        left[0] = 0.;
        right[0] = 0.;
      }

      CSparseMatrix* M;
      if (A->sparse->origin == NSM_CSR) {
        M = NM_csr(A);
      } else {
        M = NM_csc_trans(A);
      }

      CS_INT* Mp = M->p;
      CS_INT* Mi = M->i;
      double* Mx = M->x;

      int col;

      for (CS_INT p = Mp[row]; p < Mp[row + 1]; ++p) {
        col = (int)permutation[Mi[p]];
        if (col < size_left)
          left[0] += Mx[p] * x[Mi[p]];
        else if (col >= col_start_right)
          right[0] += Mx[p] * x[Mi[p]];
      }
      break;
    }
    default: {
      return numerics_error("NM_row_prod_graph", "unsupported matrix storage %d",
                            A->storageType);
    }
  }
  return NUMERICS_OK;

  // NM_version_sync(A);
}
void NM_get_invdiag(int n, int* info, NumericsMatrix* M, double* diag) {
  double diag_i = 0.0;
  switch (M->storageType) {
    case NM_DENSE: {
      assert(M->dense);
      for (int i = 0; i < n; ++i) {
        diag_i = M->dense[i + i * M->size0];
        if (fabs(diag_i) < DBL_EPSILON) {
          if (verbose > 0) {
            printf("Numerics::lcp_pgs, error: vanishing diagonal term \n");
            printf(" The problem cannot be solved with this method \n");
          }

          *info = 2;
          free(diag);
          return;
        } else {
          diag[i] = 1.0 / diag_i;
        }
      }
      break;
    }
    case NM_SPARSE: {
      assert(M->sparse);
      switch (M->sparse->origin) {
        case NSM_TRIPLET: {
          assert(M->sparse->triplet);
          CS_INT* Mi = M->sparse->triplet->i;
          CS_INT* Mp = M->sparse->triplet->p;
          double* Mx = M->sparse->triplet->x;

          /* k counts the number of non-zero diagonal terms
            assuming the triplet format has no redundancies */
          int k = 0;
          for (int idx = 0; idx < M->sparse->triplet->nz; idx++) {
            if (Mi[idx] == Mp[idx]) {
              diag_i = Mx[idx];
              if (fabs(diag_i) < DBL_EPSILON) {
                if (verbose > 0) {
                  printf("Numerics::lcp_pgs, error: vanishing diagonal term \n");
                  printf(" The problem cannot be solved with this method \n");
                }
                *info = 2;
                free(diag);
                return;
              } else {
                diag[Mi[idx]] = 1.0 / diag_i;
                k += 1;
              }
            }
          }
          /* If the diagonal has not been filled */
          if (k < n) {
            if (verbose > 0) {
              printf("Numerics::lcp_pgs, error: vanishing diagonal term \n");
              printf(" The problem cannot be solved with this method \n");
            }
            *info = 2;
            free(diag);
            return;
          }
          break;
        }
        case NSM_HALF_TRIPLET: {
          /* Not sure about this one */
          assert(M->sparse->triplet);
          CS_INT* Mi = M->sparse->triplet->i;
          CS_INT* Mp = M->sparse->triplet->p;
          double* Mx = M->sparse->triplet->x;

          /* Same as NSM_TRIPLET */
          int k = 0;
          for (int idx = 0; idx < M->sparse->triplet->nz; idx++) {
            if (Mi[idx] == Mp[idx]) {
              diag_i = Mx[idx];
              if (fabs(diag_i) < DBL_EPSILON) {
                if (verbose > 0) {
                  printf("Numerics::lcp_pgs, error: vanishing diagonal term \n");
                  printf(" The problem cannot be solved with this method \n");
                }

                *info = 2;
                free(diag);
                return;
              } else {
                diag[Mi[idx]] = 1.0 / diag_i;
                k += 1;
              }
            }
          }
          /* If the diagonal has not been filled */
          if (k < n) {
            if (verbose > 0) {
              printf("Numerics::lcp_pgs, error: vanishing diagonal term \n");
              printf(" The problem cannot be solved with this method \n");
            }
            *info = 2;
            free(diag);
            return;
          }
          break;
        }
        case NSM_CSC: {
          assert(M->sparse->csc);
          CS_INT* Mi = M->sparse->csc->i;
          CS_INT* Mp = M->sparse->csc->p;
          double* Mx = M->sparse->csc->x;

          /* Same as NSM_TRIPLET */
          int k = 0;
          for (int j = 0; j < n; j++) {
            for (CS_INT row = Mp[j]; row < Mp[j + 1]; row++) {
              if (j == Mi[row]) {
                diag_i = Mx[row];
                if (fabs(diag_i) < DBL_EPSILON) {
                  if (verbose > 0) {
                    printf("Numerics::lcp_pgs, error: vanishing diagonal term \n");
                    printf(" The problem cannot be solved with this method \n");
                  }

                  *info = 2;
                  free(diag);
                  return;
                } else {
                  diag[j] = 1.0 / diag_i;
                  k += 1;
                }
              }
            }
          }
          /* If the diagonal has not been filled */
          if (k < n) {
            if (verbose > 0) {
              printf("Numerics::lcp_pgs, error: vanishing diagonal term \n");
              printf(" The problem cannot be solved with this method \n");
            }
            *info = 2;
            free(diag);
            return;
          }
          break;
        }
        default: {
          fprintf(stderr, "NM_get_value ::  unknown origin %d for sparse matrix\n",
                  M->sparse->origin);
        }
      }
      break;
    }
    default:
      fprintf(stderr, "NM_get_value ::  unknown matrix storage = %d\n", M->storageType);
  }
}

NumericsMatrix* NM_multiply(NumericsMatrix* A, NumericsMatrix* B) {
  DEBUG_BEGIN("NM_multiply(...) \n")
  NM_types storageType;

  NumericsMatrix* C = NM_new();

  /* At the time of writing, we are able to transform anything into NM_SPARSE,
   * hence we use this format whenever possible */
  if (A->storageType == NM_SPARSE || B->storageType == NM_SPARSE ||
      C->storageType == NM_SPARSE) {
    storageType = NM_SPARSE;
  } else {
    storageType = A->storageType;
  }
  switch (storageType) {
    case NM_DENSE: {
      assert(A->dense);
      assert(B->dense);

      C->size0 = A->size0;
      C->size1 = B->size1;

      assert(!C->dense);
      C->dense = NV_alloc(C->size0 * C->size1);
      assert(C->dense);

      cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, A->size0, B->size1, B->size0, 1.0,
                  A->dense, A->size0, B->dense, B->size0, 0.0, C->dense, A->size0);
      NM_clearSparseBlock(C);
      NM_clearSparseStorage(C);
      C->storageType = storageType;
      break;
    }
    case NM_SPARSE_BLOCK: {
      assert(A->sparse_block);
      assert(B->sparse_block);

      /* New version taht follows the principle of sparse matrices in Csparse*/
      SparseBlockStructuredMatrix* C_SBM = SBM_multiply(A->sparse_block, B->sparse_block);
      NM_clearSparseBlock(C);
      NM_clearDense(C);
      NM_clearSparseStorage(C);
      C->sparse_block = C_SBM;
      C->size0 = A->size0;
      C->size1 = B->size1;
      C->storageType = storageType;
      break;
    }
    case NM_SPARSE: {
      /* We need to free the allocated data here, hence we have to save the
       * matrix pointer. Otherwise, we have a memleak */
#ifdef WITH_MKL_SPBLAS
      if (check_mkl_lib() && (fabs(beta - 1.) < 100 * DBL_EPSILON)) {
        if (!B->sparse) NM_triplet(B);
        NumericsSparseMatrix* result = NM_MKL_spblas_gemm(0, A->sparse, B->sparse);
        if (!result) {
          numerics_error_log("NM_gemm", "NM_MKL_spblas_gemm failed");
          return NUMERICS_ERR_LINEAR_SOLVER;
        }
        int size0 = C->size0;
        int size1 = C->size1;
        NM_free(C);
        C = NM_create_with_data(NM_SPARSE, size0, size1, result);
        NM_MKL_to_sparse_matrix(C);
        return NUMERICS_OK;
      }
#endif
      DEBUG_EXPR(NM_display(A));
      DEBUG_EXPR(NM_display(B));
      DEBUG_EXPR(cs_print((const cs*)NM_csc(A), 0););
      DEBUG_EXPR(cs_print((const cs*)NM_csc(B), 0););
      assert(A->size1 == B->size0 && "NM_gemm :: A->size1 != B->size0 ");
      CSparseMatrix* C_csc = cs_multiply(NM_csc(A), NM_csc(B));
      DEBUG_EXPR(cs_print((const cs*)C_csc, 0););
      assert(C_csc && "NM_gemm :: cs_multiply failed");
      NSM_fix_csc(C_csc);

      NM_clearDense(C);
      NM_clearSparseBlock(C);
      NM_clearSparseStorage(C);
      C->storageType = storageType;
      numericsSparseMatrix(C)->csc = C_csc;
      C->size0 = (int)C->sparse->csc->m;
      C->size1 = (int)C->sparse->csc->n;
      numericsSparseMatrix(C)->origin = NSM_CSC;
      break;
    }
    default: {
      assert(0 && "NM_multiply unknown storageType");
    }
  }

#ifdef SICONOS_HAS_MPI
  NM_MPI_copy(A, C);
#endif
#ifdef WITH_MUMPS
  NM_MUMPS_copy(A, C);
#endif

  if (B->storageType == NM_SPARSE) {
    /* anything * sparse -> sparse */
    NM_version_copy(B, C);
  } else {
    NM_version_copy(A, C);
  }
  if (C->storageType == NM_SPARSE) {
    /* The result data is CSC; make sure the CSC version is the latest one so
     * that origin stays consistent with the actual storage. */
    NSM_set_version(C->sparse, NSM_CSC, NSM_max_version(C->sparse) + 1);
    NM_version_sync(C);
  }
  NM_version_sync(A);

  return C;
  DEBUG_END("NM_multiply(...) \n")
}

int NM_gemm(const double alpha, NumericsMatrix* A, NumericsMatrix* B, const double beta,
            NumericsMatrix* C) {
  // Note FP: it would be better to have const A and B but the call to NM_csc
  // prevent this, just because of the change in version.
  NM_types storageType;

  /* At the time of writing, we are able to transform anything into NM_SPARSE,
   * hence we use this format whenever possible */
  if (A->storageType == NM_SPARSE || B->storageType == NM_SPARSE ||
      C->storageType == NM_SPARSE) {
    storageType = NM_SPARSE;
  } else {
    storageType = A->storageType;
  }
  switch (storageType) {
    case NM_DENSE: {
      assert(A->dense);
      assert(B->dense);
      assert(C->dense);
      cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, A->size0, B->size1, B->size0,
                  alpha, A->dense, A->size0, B->dense, B->size0, beta, C->dense, A->size0);

      NM_clearSparseBlock(C);
      NM_clearSparseStorage(C);
      C->storageType = storageType;
      break;
    }
    case NM_SPARSE_BLOCK: {
      assert(A->sparse_block);
      assert(B->sparse_block);
      assert(C->sparse_block);

      /* old version that cannot work for beta != 0.0*/
      /* SBM_alloc_for_gemm(A->sparse_block, B->sparse_block, C->sparse_block); */
      /* SBM_gemm(alpha, A->sparse_block, B->sparse_block, beta, C->sparse_block); */
      /* NM_clearDense(C); */
      /* NM_clearSparseStorage(C); */
      /* C->storageType=storageType; */

      /* New version that follows the principle of sparse matrices in Csparse*/
      SparseBlockStructuredMatrix* C_tmp = SBM_multiply(A->sparse_block, B->sparse_block);
      SparseBlockStructuredMatrix* result = SBM_add(C_tmp, C->sparse_block, alpha, beta);
      C_tmp = SBM_free(C_tmp, SBM_FREE_ALL);
      NM_clearSparseBlock(C);
      NM_clearDense(C);
      NM_clearSparseStorage(C);
      C->sparse_block = result;
      C->size0 = A->size0;
      C->size1 = B->size1;
      C->storageType = storageType;
      break;
    }
    case NM_SPARSE: {
      /* We need to free the allocated data here, hence we have to save the
       * matrix pointer. Otherwise, we have a memleak */
#ifdef WITH_MKL_SPBLAS
      if (check_mkl_lib() && (fabs(beta - 1.) < 100 * DBL_EPSILON)) {
        if (!B->sparse) NM_triplet(B);
        if (!C->sparse) NM_triplet(C);
        NumericsSparseMatrix* tmp_matrix = NM_MKL_spblas_gemm(0, A->sparse, B->sparse);
        if (!tmp_matrix) {
          numerics_error_log("NM_gemm", "NM_MKL_spblas_gemm failed");
          return NUMERICS_ERR_LINEAR_SOLVER;
        }
        NumericsSparseMatrix* result = NM_MKL_spblas_add(0, alpha, tmp_matrix, C->sparse);
        NSM_clear(tmp_matrix);
        int size0 = C->size0;
        int size1 = C->size1;
        NM_free(C);
        C = NM_create_with_data(NM_SPARSE, size0, size1, result);
        NM_MKL_to_sparse_matrix(C);
        return NUMERICS_OK;
      }
#endif
      DEBUG_EXPR(NM_display(A));
      DEBUG_EXPR(NM_display(B));
      DEBUG_EXPR(cs_print((const cs*)NM_csc(A), 0););
      DEBUG_EXPR(cs_print((const cs*)NM_csc(B), 0););
      assert(A->size1 == B->size0 && "NM_gemm :: A->size1 != B->size0 ");
      CSparseMatrix* tmp_matrix = cs_multiply(NM_csc(A), NM_csc(B));
      DEBUG_EXPR(cs_print((const cs*)tmp_matrix, 0););
      assert(tmp_matrix && "NM_gemm :: cs_multiply failed");
      NSM_fix_csc(tmp_matrix);

      CSparseMatrix* result = cs_add(tmp_matrix, NM_csc(C), alpha, beta);
      assert(result && "NM_gemm :: cs_add failed");
      NSM_fix_csc(result);

      cs_spfree(tmp_matrix);
      NM_clearDense(C);
      NM_clearSparseBlock(C);
      NM_clearSparseStorage(C);
      C->storageType = storageType;
      numericsSparseMatrix(C)->csc = result;
      C->size0 = (int)C->sparse->csc->m;
      C->size1 = (int)C->sparse->csc->n;
      numericsSparseMatrix(C)->origin = NSM_CSC;
      break;
    }
    default: {
      assert(0 && "NM_gemm unknown storageType");
    }
  }
#ifdef SICONOS_HAS_MPI
  NM_MPI_copy(A, C);
#endif
#ifdef WITH_MUMPS
  NM_MUMPS_copy(A, C);
#endif
  return NUMERICS_OK;
}

void NM_setSparseSolver(NumericsMatrix* A, NSM_linear_solver solver_id) {
  NSM_linearSolverParams(A)->solver = solver_id;
}

//  assert that a NumericsMatrix has the right structure given its type
/* A dense matrix factorizes its destructible copy in place (LAPACK). When the matrix is
 * preserved (NM_preserve: the copy differs from the matrix) and the copy already holds another
 * factorization or an in-place inverse, the values of the copy are no longer those of the
 * matrix: restore them before factorizing. Without it, an LU after a Cholesky (e.g.
 * GFC3D_IPM_SNM, whose starting point is a Cholesky solve with NM_preserve(M), followed by a
 * reduction of the same problem) factorized the Cholesky factor and the result was wrong
 * without any error. kind: the factorization requested (0 LU, 1 Cholesky, 2 LDLT). */
static void NM_dense_restore_preserved_copy(NumericsMatrix* Ao, int kind) {
  NumericsMatrix* A = Ao->destructible;
  if (A == Ao || A->storageType != NM_DENSE || Ao->storageType != NM_DENSE || !A->internalData)
    return;
  NumericsMatrixInternalData* d = A->internalData;
  const bool other = (kind != 0 && d->isLUfactorized) ||
                     (kind != 1 && d->isCholeskyfactorized) ||
                     (kind != 2 && d->isLDLTfactorized) || d->isInversed;
  if (!other) return;
  numerics_printf_verbose(2,
                          "NM_dense_restore_preserved_copy: the copy holds another "
                          "factorization, its values are restored");
  memcpy(A->dense, Ao->dense, (size_t)Ao->size0 * (size_t)Ao->size1 * sizeof(double));
  d->isLUfactorized = false;
  d->isCholeskyfactorized = false;
  d->isLDLTfactorized = false;
  d->isInversed = false;
}

/* Sparse storage: drop the factors of another kind of factorization (kind 0 LU, 1 Cholesky,
 * 2 LDL^T) kept in the solver data of A (the destructible part), before a factorization of
 * kind `kind` that is not done yet. The factors are stored apart from the values of a sparse
 * matrix, so freeing them is enough (NM_dense_restore_preserved_copy is the dense
 * counterpart). Example: NM_Cholesky_solve(NM_preserve(M)) in the error of the IPM solvers,
 * then NM_LU_solve(M) in the proximal stage of GFC3D_IPM_SNM_PROX (the LU overwrote the
 * Cholesky factors, a leak, and failed an assertion in debug builds). */
static void NM_sparse_drop_other_factorization(NumericsMatrix* A, int kind) {
  NSM_linear_solver_params* p = NSM_linearSolverParams(A);
  NumericsMatrixInternalData* d = NM_internalData(A);
  if (!p || !p->linear_solver_data) {
    /* no factors: a flag left set is stale, and would make a later solve of that kind use the
       factors computed now (an LU solve with Cholesky factors) */
    d->isLUfactorized = false;
    d->isCholeskyfactorized = false;
    d->isLDLTfactorized = false;
    return;
  }
  const bool same = (kind == 0 && d->isLUfactorized) ||
                    (kind == 1 && d->isCholeskyfactorized) ||
                    (kind == 2 && d->isLDLTfactorized);
  if (same) return;
  numerics_printf_verbose(2,
                          "NM_sparse_drop_other_factorization: factors of another kind freed");
  if (p->solver_free_hook) p->solver_free_hook(p);
  p->linear_solver_data = NULL;
  p->solver_free_hook = NULL;
  d->isLUfactorized = false;
  d->isCholeskyfactorized = false;
  d->isLDLTfactorized = false;
}

int NM_LU_factorize(NumericsMatrix* Ao) {
  DEBUG_BEGIN(" NM_LU_factorize(NumericsMatrix* Ao)\n");
  lapack_int info = 0;
  assert(Ao->destructible); /* by default Ao->destructible == Ao */
  NM_dense_restore_preserved_copy(Ao, 0);
  NumericsMatrix* A = Ao->destructible;

  /* The LU factorization flag may have been copied from another matrix without
   * the corresponding factor data (e.g. via NM_copy/NM_internalData_copy).
   * In that case the flag is inconsistent: reset it and recompute the factors. */
  if (NM_LU_factorized(Ao) &&
      (A->storageType == NM_SPARSE || A->storageType == NM_SPARSE_BLOCK)) {
    NSM_linear_solver_params* p = NSM_linearSolverParams(A);
    if (!p->linear_solver_data) {
      numerics_printf_verbose(
          2, "NM_LU_factorize: flag set but sparse factor data missing, resetting");
      NM_internalData(A)->isLUfactorized = false;
    }
  }

  if (!NM_LU_factorized(Ao)) {
    DEBUG_PRINT("NM_LU_factorize. The Factorization is performed\n");
#ifdef FACTORIZATION_DEBUG
    if (NM_internalData(Ao)->values_sha1_count > 0) {
      if (NM_check_values_sha1(Ao)) {
        numerics_warning("NM_LU_factorize",
                         "an attempt to  factorize this matrix has already been done");
        info = 1;
        return info;
      }
    }

    NM_set_values_sha1(Ao);
#endif

    switch (A->storageType) {
      case NM_DENSE: {
        assert(A->dense);

        numerics_printf_verbose(2, "NM_LU_factorize, using LAPACK (DGETRF)");

        lapack_int* ipiv = (lapack_int*)NM_iWork(A, (size_t)A->size0, sizeof(lapack_int));
        DEBUG_PRINTF("iwork are initialized with size %i and %i\n", A->size0 * A->size1,
                     A->size0);

        numerics_printf_verbose(2,
                                "NM_LU_factorize, we compute factors and keep them in place");
        DEBUG_PRINT("Start to call DGETRF for NM_DENSE storage\n");
        // cblas_dcopy_msan(A->size0*A->size1, A->dense, 1, wkspace, 1);
        DGETRF(A->size0, A->size1, A->dense, A->size0, ipiv, &info);
        DEBUG_PRINT("end of call DGETRF for NM_DENSE storage\n");
        if (info > 0) {
          fprintf(stderr,
                  "NM_LU_factorize: LU factorisation DGETRF failed. The %d-th diagonal "
                  "element is 0\n",
                  info);
        } else if (info < 0) {
          printf("info = %d\n", info);
          printf("A->dense = %p\n", (void*)A->dense);
          printf("A->size0 = %d\n", A->size0);
          printf("A->size1 = %d\n", A->size1);
          printf("A->storageType = %d\n", A->storageType);
          fprintf(stderr,
                  "NM_LU_factorize: LU factorisation DGETRF failed. The %d-th argument has an "
                  "illegal value, stopping\n",
                  -info);
        }
        if (info) {
          NM_internalData_free(A);
          assert(!NM_internalData(A)->isLUfactorized);
        }
      } break;
      case NM_SPARSE_BLOCK: /* sparse block -> triplet -> csc */
      case NM_SPARSE: {
        NM_sparse_drop_other_factorization(A, 0);
        NSM_linear_solver_params* p = NSM_linearSolverParams(A);
        assert(!NM_internalData(A)->isLUfactorized);
        switch (p->solver) {
          case NSM_CSPARSE:
            numerics_printf_verbose(2, "NM_LU_factorize, using CSparse");

            if (!p->linear_solver_data) {
              assert(!NSM_linear_solver_data(p));
              assert(!p->solver_free_hook);

              p->solver_free_hook = &NSM_clear_p;
            };

            CSparseMatrix_factors* cs_lu_A =
                (CSparseMatrix_factors*)malloc(sizeof(CSparseMatrix_factors));
            numerics_printf_verbose(2, "NM_LU_factorize, we compute factors and keep them");
            // DEBUG_EXPR(cs_print(NM_csc(A),0));
            info = !CSparseMatrix_lu_factorization(1, NM_csc(A), DBL_EPSILON, cs_lu_A);
            if (info) {
              numerics_printf_verbose(2, "NM_LU_factorize: csparse factorization failed.");
              free(cs_lu_A);
            } else {
              assert(!p->linear_solver_data);
              p->linear_solver_data = cs_lu_A;
            }
            break;
#ifdef WITH_SUPERLU
          case NSM_SUPERLU: {
            numerics_printf_verbose(2, "NM_LU_factorize, using SuperLU");
            if (p->linear_solver_data && p->solver_free_hook) {
              p->solver_free_hook(p); /* stale factors */
              p->linear_solver_data = NULL;
            }
            p->solver_free_hook = &NM_SuperLU_free;
            if (!NM_SuperLU_factorize(A)) {
              numerics_printf_verbose(2, "NM_LU_factorize: SuperLU factorization failed.");
              info = 1;
            }
            break;
          }
#endif /* WITH_SUPERLU */
#ifdef SICONOS_HAS_KLU
          case NSM_KLU: {
            numerics_printf_verbose(2, "NM_LU_factorize, using KLU");
            if (!NM_KLU_factorize(A)) {
              numerics_printf_verbose(2, "NM_LU_factorize: KLU factorization failed.");
              info = 1;
            }
            break;
          }
#endif /* SICONOS_HAS_KLU */
#ifdef WITH_UMFPACK
          case NSM_UMFPACK: {
            /* symbolic analysis and numeric factorization, kept in the linear solver data
             * (freed by NM_UMFPACK_free with the matrix) */
            numerics_printf_verbose(2, "NM_LU_factorize, using UMFPACK");
            /* NM_UMFPACK_factorize reuses existing data: drop stale factors */
            if (p->linear_solver_data) NM_UMFPACK_free(p);
            if (!p->solver_free_hook) p->solver_free_hook = &NM_UMFPACK_free;
            if (!NM_UMFPACK_factorize(A)) {
              numerics_printf_verbose(2, "NM_LU_factorize: UMFPACK factorization failed.");
              NM_UMFPACK_free(p);
              info = 1;
            }
            break;
          }
#endif /* WITH_UMFPACK */
#ifdef WITH_MUMPS
          case NSM_MUMPS: {
            if (verbose >= 2) {
              printf("NM_LU_factorize: using MUMPS\n");
            }
            p->parent_matrix = A;
            if (!NM_MUMPS_id(A)->job || (NM_MUMPS_id(A)->job == -2)) {
              /* the mumps instance is initialized (call with job=-1) */
              NM_MUMPS_set_control_params(A);
              NM_MUMPS(A, -1);
              NM_MUMPS_set_numerics_params(A, verbose); /* verbosity, ordering */
              NM_MUMPS_set_icntl(A, 24, 1);             // Null pivot row detection
              NM_MUMPS_set_cntl(A, 5, 1.e20);           // Fixation, recommended value
              /* workspace: 11 times the estimate (MUMPS default 20 %); with less, INFO(1) =
                 -9 (workspace too small) in NM_test and fc3d_TEST_IPM_SNM_COLLECTION_1 */
              NM_MUMPS_set_icntl(A, 14, 1000);
            }

            NM_MUMPS_set_matrix(A);

            NM_MUMPS(A, 4); /* analyzis,factorization */

            DMUMPS_STRUC_C* mumps_id = NM_MUMPS_id(A);

            info = mumps_id->info[0];

            /* MUMPS can return info codes with negative value */

            if (info) {
              numerics_warning("NM_LU_factorize", "MUMPS fails : info(1)=%d, info(2)=%d\n",
                               info, mumps_id->info[1]);
              if (verbose > 0) {
                fprintf(stderr, "NM_LU_factorize: MUMPS fails : info(1)=%d, info(2)=%d\n",
                        info, mumps_id->info[1]);
              }
            }

            /* we should not do that here */
            if (!p->solver_free_hook) {
              p->solver_free_hook = &NM_MUMPS_free;
            }
            break;
          }
#endif /* WITH_MUMPS */
          default: {
            numerics_printf_verbose(0, "NM_LU_factorize, Unknown solver in NM_SPARSE case.");
            info = 1;
          }
        }
        break;
      }
      default:
        assert(0 && "NM_LU_factors: unknown storageType");
    }

    if (!info) {
      NM_internalData(A)->isLUfactorized = true;
    } else {
      assert(NM_internalData(A)->isLUfactorized == false);
      /* Clean up partial/failed LU state so that another solver can be tried.
       * Only drop the hook if no linear_solver_data was produced, to avoid
       * destroying a previously valid factorization. */
      NSM_linear_solver_params* p = NSM_linearSolverParams(A);
      if (p->solver_free_hook && !p->linear_solver_data) {
        p->solver_free_hook = NULL;
      }
      if (p->dWork) {
        free(p->dWork);
        p->dWork = NULL;
        p->dWorkSize = 0;
      }
    }
  }

  assert(NM_LU_factorized(Ao) == NM_LU_factorized(A));
  DEBUG_END(" NM_LU_factorize(NumericsMatrix* Ao)\n");
  return info;
}

static int nm_lu_refactorize(NumericsMatrix* Ao, int check_growth) {
  NumericsMatrix* A = Ao->destructible;
  if (A->storageType != NM_SPARSE) {
    NM_set_LU_factorized(Ao, false);
    return NM_LU_factorize(Ao);
  }
  NSM_linear_solver_params* p = NSM_linearSolverParams(A);
  int done = 0; /* 1: refactorized with the kept data */
  if (p->linear_solver_data) {
    switch (p->solver) {
      case NSM_CSPARSE: {
        /* the symbolic analysis (ordering) is kept, the numeric factorization (with its
           partial pivoting) redone */
        CSparseMatrix_factors* f = (CSparseMatrix_factors*)p->linear_solver_data;
        if (f->S && p->solver_free_hook == &NSM_clear_p) {
          cs_nfree(f->N);
          f->N = cs_lu(NM_csc(A), f->S, DBL_EPSILON);
          done = f->N != NULL;
        }
        break;
      }
#ifdef SICONOS_HAS_KLU
      case NSM_KLU:
        done = !NM_KLU_refactorize_check(A, check_growth);
        break;
#endif
#ifdef WITH_UMFPACK
      case NSM_UMFPACK:
        done = !NM_UMFPACK_refactorize(A);
        break;
#endif
      default:
        break;
    }
  }
  if (done) {
    NM_internalData(A)->isLUfactorized = true;
    return 0;
  }
  /* no kept data (or a solver without refactorization, or a failure): full factorization */
  if (p->linear_solver_data && p->solver_free_hook) p->solver_free_hook(p);
  p->linear_solver_data = NULL;
  p->solver_free_hook = NULL;
  NM_internalData(A)->isLUfactorized = false;
  return NM_LU_factorize(Ao);
}

int NM_LU_refactorize(NumericsMatrix* Ao) { return nm_lu_refactorize(Ao, 1); }

int NM_LU_refactorize_unchecked(NumericsMatrix* Ao) { return nm_lu_refactorize(Ao, 0); }

int NM_LU_solve(NumericsMatrix* Ao, double* b, size_t nrhs) {
  lapack_int info = 1;

  /* factorization is done on destructible part only if
   * !A->internalData->isLUfactorized */
  info = NM_LU_factorize(Ao);
  if (info) {
    numerics_error_log("NM_LU_solve", "factorization failed, solve aborted.");
    return info;
  }

  /* get the destructible part of the matrix */
  NumericsMatrix* A = Ao->destructible;

  if (NM_LU_factorized(A)) {
    DEBUG_BEGIN("NM_LU_solve(...)\n");
    assert(A->size0 == A->size1);

    switch (A->storageType) {
      case NM_DENSE: {
        assert(A->dense);

        numerics_printf_verbose(2, "NM_LU_solve, using LAPACK");

        numerics_printf_verbose(2, "NM_LU_solve, factorization in-place");

        /* dgetrf is called in NM_LU_factorize */
        DEBUG_PRINT("Start to call DGETRS for NM_DENSE storage\n");

        numerics_printf_verbose(2, "NM_LU_solve, we solve with given factors");
        lapack_int* ipiv = (lapack_int*)NM_iWork(A, (size_t)A->size0, sizeof(lapack_int));

        DGETRS(LA_NOTRANS, A->size0, (lapack_int)nrhs, A->dense, A->size0, ipiv, b, A->size0,
               &info);

        DEBUG_PRINT("End of call DGETRS for NM_DENSE storage\n");

        if (info < 0) {
          numerics_printf_verbose(2,
                                  "NM_LU_solve: dense LU solve DGETRS failed. The %d-th "
                                  "argument has an illegal value\n",
                                  -info);
        }
        break;
      }

      case NM_SPARSE_BLOCK: /* sparse block -> triplet -> csc */
      case NM_SPARSE: {
        NSM_linear_solver_params* p = NSM_linearSolverParams(A);
        switch (p->solver) {
          case NSM_CSPARSE: {
            if (!p->dWork) {
              assert(!NSM_workspace(p));
              p->dWork = NV_alloc(A->size1);
              p->dWorkSize = A->size1;
            };

            numerics_printf_verbose(2, "NM_LU_solve, using CSparse");
            numerics_printf_verbose(2, "NM_LU_solve, we solve with given factors");
            for (size_t j = 0; j < nrhs; j++) {
              info = !CSparseMatrix_solve((CSparseMatrix_factors*)NSM_linear_solver_data(p),
                                          NSM_workspace(p), &b[j * (size_t)A->size1]);
            }
            if (info < 0) {
              numerics_printf_verbose(
                  2, "NM_LU_solve: Csparse solver failed with info = %i \n", info);
            } else
              numerics_printf_verbose(2, "NM_LU_solve: Csparse  with info = %i \n", info);
            break;
          }
#ifdef WITH_SUPERLU
          case NSM_SUPERLU: {
            numerics_printf_verbose(2, "NM_LU_solve, using SuperLU");
            info = NM_SuperLU_solve(A, b, nrhs, (NM_SuperLU_WS*)NSM_linear_solver_data(p));
            break;
          }
#endif /* WITH_SUPERLU */
#ifdef SICONOS_HAS_KLU
          case NSM_KLU: {
            numerics_printf_verbose(2, "NM_LU_solve, using KLU");
            info = NM_KLU_solve(A, b, nrhs);
            break;
          }
#endif /* SICONOS_HAS_KLU */
#ifdef WITH_UMFPACK
          case NSM_UMFPACK: {
            numerics_printf_verbose(2, "NM_LU_solve, using UMFPACK");
            NM_UMFPACK_WS* umfpack_ws = (NM_UMFPACK_WS*)NSM_linear_solver_data(p);
            CSparseMatrix* C = NM_csc(A);
            for (size_t j = 0; j < nrhs && !info; j++) {
              double* bj = &b[j * A->size1];
              info = (int)UMFPACK_FN(wsolve)(UMFPACK_A, C->p, C->i, C->x, umfpack_ws->x, bj,
                                             umfpack_ws->numeric, umfpack_ws->control,
                                             umfpack_ws->info, umfpack_ws->wi, umfpack_ws->wd);
              if (info)
                UMFPACK_FN(report_status)(umfpack_ws->control, (CS_INT)info);
              else
                NV_copy(C->n, umfpack_ws->x, bj);
            }
            break;
          }
#endif /* WITH_UMFPACK */
#ifdef WITH_MUMPS
          case NSM_MUMPS: {
            if (verbose >= 2) {
              printf("NM_LU_solve: using MUMPS\n");
            }
            p->parent_matrix = A;

            assert(NM_MUMPS_id(A)->job); /* this means that least a
                                          * factorization has already been
                                          * done */

            DMUMPS_STRUC_C* mumps_id = NM_MUMPS_id(A);

            NM_MUMPS_set_dense_rhs(A, nrhs, b);

            NM_MUMPS(A, 3); /* solve */
            info = mumps_id->info[0];

            /* MUMPS can return info codes with negative value */
            if (info) {
              if (verbose > 0) {
                fprintf(stderr, "NM_LU_solve: MUMPS fails : info(1)=%d, info(2)=%d\n", info,
                        mumps_id->info[1]);
              }
            }
            break;
          }
#endif /* WITH_MUMPS */
          default: {
            CHECK_ARG(0, "NM_LU_solve: unknown sparse linearsolver %d\n");
          } break;
        }
        break;
      }
      default:
        assert(0 && "NM_LU_solve unknown storageType");
    }

    /* WARNING: cs returns 0 (false) for failed and 1 (true) for ok
       CHECK_RETURN is ok for cs, but not for MUMPS and others */
    /* some time we cannot find a solution to a linear system, and its fine, for
     * instance with the minFBLSA. Therefore, we should not check here for
     * problems, but the calling function has to check the return code.*/
    //  CHECK_RETURN(info);
    DEBUG_END("NM_LU_solve(NumericsMatrix* A, double *b, unsigned keep)\n");
  }

  return info;
}
int NM_LU_solve_matrix_rhs(NumericsMatrix* Ao, NumericsMatrix* B) {
  lapack_int info = 1;

  /* factorization is done on destructible part only if
   * !A->internalData->isLUfactorized */
  info = NM_LU_factorize(Ao);
  if (info) {
    numerics_error_log("NM_LU_solve_matrix_rhs", "factorization failed, solve aborted.");
    return info;
  }

  /* get the destructible part of the matrix */
  NumericsMatrix* A = Ao->destructible;

  if (NM_LU_factorized(A)) {
    DEBUG_BEGIN("NM_LU_solve(...)\n");
    assert(A->size0 == A->size1);

    if (B->storageType == NM_DENSE) {
      assert(B->dense);
      info = NM_LU_solve(A, B->dense, (size_t)B->size1);
    } else if ((B->storageType == NM_SPARSE) || (B->storageType == NM_SPARSE_BLOCK)) {
      switch (A->storageType) {
        case NM_DENSE: {
          return numerics_error(
              "NM_LU_solve_matrix_rhs",
              "Solving Linear system with a dense matrix and a sparse matrix rhs is not "
              "implemented since it requires to copy the rhs into dense matrix.");
        }

        case NM_SPARSE_BLOCK: /* sparse block -> triplet -> csc */
        case NM_SPARSE: {
          NSM_linear_solver_params* p = NSM_linearSolverParams(A);
          switch (p->solver) {
            case NSM_CSPARSE: {
              numerics_printf_verbose(2, "NM_LU_solve_matrix_rhs, using CSparse");
              numerics_printf_verbose(2,
                                      "NM_LU_solve_matrix_rhs, we solve with given factors");

              if (!p->dWork) {
                assert(!NSM_workspace(p));
                p->dWork = NV_alloc(A->size1);
                p->dWorkSize = A->size1;
              };

              CSparseMatrix* X = cs_spalloc(NM_csc(B)->m, NM_csc(B)->n, NM_csc(B)->nzmax, 1,
                                            0); /* csc format */

              info = !CSparseMatrix_spsolve((CSparseMatrix_factors*)NSM_linear_solver_data(p),
                                            X, NM_csc(B));
              // Invalidation
              cs_spfree(X);
              B->sparse->origin = NSM_CSC;
              NM_clearCSR(B);
              NM_clearCSCTranspose(B);
              NM_clearTriplet(B);
              NM_clearHalfTriplet(B);

              break;
            }
#if defined(SICONOS_HAS_KLU) || defined(WITH_SUPERLU) || defined(WITH_UMFPACK)
#ifdef SICONOS_HAS_KLU
            case NSM_KLU:
#endif
#ifdef WITH_SUPERLU
            case NSM_SUPERLU:
#endif
#ifdef WITH_UMFPACK
            case NSM_UMFPACK:
#endif
            {
              /* KLU, SuperLU and UMFPACK (in numerics) have no sparse right-hand side:
               * solve on a dense copy of B; the solution is returned in the DENSE format
               * in B (as with MUMPS) */
              numerics_printf_verbose(2, "NM_LU_solve_matrix_rhs, dense right-hand side");
              NumericsMatrix* X = NM_create(NM_DENSE, B->size0, B->size1);
              NM_to_dense(B, X);
              info = NM_LU_solve(A, X->dense, (size_t)B->size1);
              NM_clear(B);
              B->storageType = NM_DENSE;
              B->size0 = X->size0;
              B->size1 = X->size1;
              B->dense = X->dense;
              X->dense = NULL;
              NM_free(X);
              break;
            }
#endif /* SICONOS_HAS_KLU || WITH_SUPERLU || WITH_UMFPACK */
#ifdef WITH_MUMPS
            case NSM_MUMPS: {
              numerics_printf_verbose(2, "NM_LU_solve: using MUMPS\n");

              assert(NM_MUMPS_id(A)->job); /* this means that at least a
                                            * factorization has already been
                                            * done */
              p->parent_matrix = A;

              DMUMPS_STRUC_C* mumps_id = NM_MUMPS_id(A);

              NM_MUMPS_set_sparse_rhs(A, B);

              NM_MUMPS(A, 3); /* solve */
              info = mumps_id->info[0];

              /* MUMPS can return info codes with negative value */
              if (info) {
                if (verbose > 0) {
                  fprintf(stderr, "NM_LU_solve: MUMPS fails : info(1)=%d, info(2)=%d\n", info,
                          mumps_id->info[1]);
                }
              }

              /* solution is returned in the DENSE format in the B matrix */
              NM_clear(B);
              B->storageType = NM_DENSE;
              B->size0 = A->size0;
              B->size1 = mumps_id->nrhs;
              B->dense = NV_alloc(A->size0 * mumps_id->nrhs);
              NV_memcpy(B->dense, mumps_id->rhs, A->size0 * mumps_id->nrhs);
              break;
            }
#endif /* WITH_MUMPS */
            default: {
              CHECK_ARG(0, "NM_LU_solve: unknown sparse linearsolver %d\n");
            } break;
          }
          break;
        }
        default:
          assert(0 && "NM_LU_solve unknown storageType");
      }

      /* WARNING: cs returns 0 (false) for failed and 1 (true) for ok
         CHECK_RETURN is ok for cs, but not for MUMPS and others */
      /* some time we cannot find a solution to a linear system, and its fine, for
       * instance with the minFBLSA. Therefore, we should not check here for
       * problems, but the calling function has to check the return code.*/
    }
  }
  DEBUG_END("NM_LU_solve(NumericsMatrix* A, double *b, unsigned keep)\n");
  return info;
}

int NM_LU_refine(NumericsMatrix* Ao, double* x, double tol, int max_iter, double* residu) {
  assert(Ao->size0 == Ao->size1);
  int vecsize = Ao->size0;
  int iteration = 0;

  NM_LU_factorize(Ao);
  /* get the destructible part of the matrix */
  NumericsMatrix* A = Ao->destructible;

  if (NM_LU_factorized(A)) {
    switch (A->storageType) {
      case NM_DENSE:
      case NM_SPARSE_BLOCK: /* sparse block -> triplet -> csc */
      case NM_SPARSE: {
        NSM_linear_solver_params* p = NSM_linearSolverParams(A);
        switch (p->LDLT_solver) {
#ifdef WITH_MUMPS
          case NSM_MUMPS: {
            double* b = NV_calloc(vecsize);
            NV_copy(vecsize, x, b);  // b  = rhs
            if (verbose >= 2) {
              printf("NM_LU_solve: using MUMPS\n");
            }

            assert(NM_MUMPS_id(A)->job); /* this means that least a
                                          * factorization has already been
                                          * done */
            p->parent_matrix = A;
            DMUMPS_STRUC_C* mumps_id = NM_MUMPS_id(A);

            NM_MUMPS_set_dense_rhs(A, 1, x);

            NM_MUMPS_set_icntl(A, 10, max_iter);  // mas number of refinement iteration
            NM_MUMPS_set_cntl(A, 2, tol);         // max number of refinement iteration
            NM_MUMPS(A, 3);                       /* solve */
            int info = mumps_id->info[0];
            NM_gemv(-1.0, A, x, 1.0, b);  // dx = b - Ax
            *residu = NV_nrm2(vecsize, b);
            /* MUMPS can return info codes with negative value */
            if (info) {
              numerics_warning("NM_LU_refine", "MUMPS fails : info(1)=%d, info(2)=%d\n", info,
                               mumps_id->info[1]);
              if (verbose > 0) {
                fprintf(stderr, "NM_LU_refine: MUMPS fails : info(1)=%d, info(2)=%d\n", info,
                        mumps_id->info[1]);
              }
            }
            break;
          }
#endif /* WITH_MUMPS */

            /* case NSM_UNKNOWN: */
          default: {
            double* b = NV_calloc(vecsize);
            double* dx = NV_calloc(vecsize);
            // double *x_origin = NV_calloc(vecsize);

            NV_copy(vecsize, x, b);   // b  = rhs
            NV_copy(vecsize, x, dx);  // dx = rhs
            iteration = 1;

            NM_LU_solve(A, x, 1);      // solve Ax = b
            if (NV_isnan(x, vecsize))  // return -1 if solution contains NaNs
            {
              free(b);
              b = NULL;
              free(dx);
              dx = NULL;
              // free(x_origin); x_origin = NULL;
              return -1;
            }
            // NV_copy(vecsize, x, x_origin);  // save solution

            NM_gemv(-1.0, A, x, 1.0, dx);  // dx = b - Ax
            *residu = NV_nrm2(vecsize, dx);
            printf(
                "-------------------------------------------------> NM_LU_refine: iteration "
                "= "
                "%i,\t residu = %e\n",
                iteration, *residu);
            while (*residu > tol && iteration < max_iter) {
              iteration++;
              NM_LU_solve(A, dx, 1);      // solve A(dx) = b - Ax
              if (NV_isnan(dx, vecsize))  // return -1 if solution contains NaNs
              {
                // NV_copy(vecsize, x_origin, x);  // get solution back
                free(b);
                b = NULL;
                free(dx);
                dx = NULL;
                // free(x_origin); x_origin = NULL;
                return -2;
              }

              NV_axpy(vecsize, 1.0, dx, x);  // Update sol x+ = x + dx
              NV_copy(vecsize, b, dx);
              NM_gemv(-1.0, A, x, 1.0, dx);  // dx   = b - Ax
              *residu = NV_nrm2(vecsize, dx);
              printf(
                  "-------------------------------------------------> NM_LU_refine: "
                  "iteration "
                  "= %i,\t residu = %e\n",
                  iteration, *residu);
            }
            free(b);
            b = NULL;
            free(dx);
            dx = NULL;
            break;
          }
          /* default: */
          /* 	{ */
          /* 	  fprintf(stderr, "NM_LU_refine: unknown sparse linear refiner %d\n",
             p->LDLT_solver); */
          /* 	  exit(EXIT_FAILURE); */
          /* 	} */
          break;
        }
        // if (iteration == max_iter) NV_copy(vecsize, x_origin, x);  // get
        // solution back
        break;
      }
      default:
        assert(0 && "NM_LU_refine unknown storageType");
    }
  }

  // free(x_origin); x_origin = NULL;
  return iteration;
}

int NM_LU_solve_refined(NumericsMatrix* P, NumericsMatrix* A, double* b, int max_iter,
                        double* relative_residual, int* iterations) {
  assert(P->size0 == P->size1 && A->size0 == A->size1 && P->size0 == A->size0);
  const int n = A->size0;
  *iterations = 0;
  const double norm_b = NV_nrm2(n, b);
  if (norm_b == 0.0) {
    *relative_residual = 0.0;
    return 0;
  }
  double* x = (double*)malloc((size_t)n * sizeof(double));
  double* r = (double*)malloc((size_t)n * sizeof(double));
  NV_copy(n, b, x);
  int info = NM_LU_solve(P, x, 1); /* x = P^{-1} b (P is factorized here) */
  double rel = INFINITY;
  if (!info) {
    *iterations = 1;
    for (int k = 0; k < max_iter; ++k) {
      NV_copy(n, b, r);
      NM_gemv(-1.0, A, x, 1.0, r); /* r = b - A x */
      const double rel_k = NV_nrm2(n, r) / norm_b;
      /* stop at round-off, or when the correction no longer halves the residual */
      if (!(rel_k < 0.5 * rel)) {
        rel = rel_k;
        break;
      }
      rel = rel_k;
      if (rel <= 10.0 * DBL_EPSILON) break;
      info = NM_LU_solve(P, r, 1); /* the factors of P are reused */
      if (info) break;
      NV_axpy(n, 1.0, r, x);
      ++*iterations;
    }
    NV_copy(n, x, b);
  }
  *relative_residual = rel;
  free(x);
  free(r);
  return info;
}

NumericsMatrix* NM_LU_inv(NumericsMatrix* A) {
  DEBUG_BEGIN("NM_LU_inv(NumericsMatrix* A, double *b, unsigned keep)\n");
  assert(A->size0 == A->size1);
  double* b = NV_alloc(A->size0);
  for (int i = 0; i < A->size0; ++i) {
    b[i] = 0.0;
  }

  NumericsMatrix* Atmp = NM_copy(A);

  NumericsMatrix* Ainv = NM_new();
  Ainv->size0 = A->size0;
  Ainv->size1 = A->size1;

  int info = -1;

  switch (A->storageType) {
    case NM_DENSE: {
      Ainv->storageType = NM_DENSE;
      Ainv->dense = NV_alloc(A->size0 * A->size1);
      for (int col_rhs = 0; col_rhs < A->size1; col_rhs++) {
        for (int i = 0; i < A->size0; ++i) {
          b[i] = 0.0;
        }
        b[col_rhs] = 1.0;
        DEBUG_EXPR(NV_display(b, A->size1););
        info = NM_LU_solve(Atmp, b, 1);
        DEBUG_EXPR(NV_display(b, A->size1););
        if (info) {
          numerics_warning("NM_LU_inv", "problem in NM_LU_solve");
        }
        for (int i = 0; i < A->size0; ++i) {
          Ainv->dense[i + col_rhs * A->size0] = b[i];
        }
      }
      break;
    }
    case NM_SPARSE_BLOCK: /* sparse block -> triplet -> csc */
    case NM_SPARSE: {
      Ainv->storageType = NM_SPARSE;
      NM_triplet_alloc(Ainv, A->size0);
      Ainv->sparse->origin = NSM_TRIPLET;

      for (int col_rhs = 0; col_rhs < A->size1; col_rhs++) {
        for (int i = 0; i < A->size0; ++i) {
          b[i] = 0.0;
        }
        b[col_rhs] = 1.0;
        DEBUG_EXPR(NV_display(b, A->size1););
        info = NM_LU_solve(Atmp, b, 1);
        if (info) {
          numerics_warning("NM_LU_inv", "problem in NM_LU_solve");
        }
        for (int i = 0; i < A->size0; ++i) {
          CHECK_RETURN(CSparseMatrix_entry(Ainv->sparse->triplet, i, col_rhs, b[i]));
        }
      }
      break;
    }
    default:
      assert(0 && "NM_LU_inv :  unknown storageType");
  }

  NM_free(Atmp);
  free(b);
  DEBUG_END("NM_LU_inv(NumericsMatrix* A, double *b, unsigned keep)\n");
  return Ainv;
}

int NM_gesv_expert(NumericsMatrix* A, double* b, unsigned keep) {
  DEBUG_BEGIN("NM_gesv_expert(NumericsMatrix* A, double *b, unsigned keep)\n");
  assert(A->size0 == A->size1);

  lapack_int info = 1;

  switch (A->storageType) {
    case NM_DENSE: {
      assert(A->dense);

      if (keep == NM_KEEP_FACTORS) {
        numerics_printf_verbose(2, "NM_gesv_expert, using LAPACK");
        // double* wkspace = NM_dWork(A, A->size0*A->size1);
        lapack_int* ipiv = (lapack_int*)NM_iWork(A, (size_t)A->size0, sizeof(lapack_int));
        DEBUG_PRINTF("iwork and dwork are initialized with size %i and %i\n",
                     A->size0 * A->size1, A->size0);

        if (!NM_internalData(A)->isLUfactorized) {
          numerics_printf_verbose(2, "NM_gesv_expert, we compute factors and keep them");
          DEBUG_PRINT("Start to call DGETRF for NM_DENSE storage\n");
          // cblas_dcopy_msan(A->size0*A->size1, A->dense, 1, wkspace, 1);
          DGETRF(A->size0, A->size1, A->dense, A->size0, ipiv, &info);
          DEBUG_PRINT("end of call DGETRF for NM_DENSE storage\n");
          if (info > 0) {
            if (verbose >= 2) {
              printf(
                  "NM_gesv: LU factorisation DGETRF failed. The %d-th diagonal element is 0\n",
                  info);
            }
          } else if (info < 0) {
            fprintf(stderr,
                    "NM_gesv: LU factorisation DGETRF failed. The %d-th argument has an "
                    "illegal value, stopping\n",
                    -info);
          } else {
            if (verbose >= 2) {
              printf("NM_gesv: LU factorisation DGETRF suceeded.\n");
            }
          }
          if (info) {
            NM_internalData_free(A);
            return info;
          }

          NM_internalData(A)->isLUfactorized = true;
        }
        DEBUG_PRINT("Start to call DGETRS for NM_DENSE storage\n");
        numerics_printf_verbose(2, "NM_gesv_expert, we solve with given factors");
        DGETRS(LA_NOTRANS, A->size0, 1, A->dense, A->size0, ipiv, b, A->size0, &info);
        DEBUG_PRINT("End of call DGETRS for NM_DENSE storage\n");
        if (info < 0) {
          if (verbose >= 2) {
            printf(
                "NM_gesv: dense LU solve DGETRS failed. The %d-th argument has an illegal "
                "value, stopping\n",
                -info);
          }
        }
      } else {
        double* mat;
        if (keep == NM_PRESERVE) {
          mat = NM_dWork(A, A->size0 * A->size1);
          cblas_dcopy_msan(A->size0 * A->size1, A->dense, 1, mat, 1);
        } else {
          mat = A->dense;
        }
        DGESV(A->size0, 1, mat, A->size0,
              (lapack_int*)NM_iWork(A, (size_t)A->size0, sizeof(lapack_int)), b, A->size0,
              &info);
      }
      break;
    }

    case NM_SPARSE_BLOCK: /* sparse block -> triplet -> csc */
    case NM_SPARSE: {
      NSM_linear_solver_params* p = NSM_linearSolverParams(A);
      switch (p->solver) {
        case NSM_CSPARSE:
          numerics_printf_verbose(2, "NM_gesv, using CSparse");

          if (keep == NM_KEEP_FACTORS) {
            if (!(p->dWork && p->linear_solver_data)) {
              assert(!NSM_workspace(p));
              assert(!NSM_linear_solver_data(p));
              assert(!p->solver_free_hook);

              p->solver_free_hook = &NSM_clear_p;
              p->dWork = NV_alloc(A->size1);
              p->dWorkSize = A->size1;
              CSparseMatrix_factors* cs_lu_A =
                  (CSparseMatrix_factors*)malloc(sizeof(CSparseMatrix_factors));
              numerics_printf_verbose(2, "NM_gesv_expert, we compute factors and keep them");
              CHECK_RETURN(CSparseMatrix_lu_factorization(1, NM_csc(A), DBL_EPSILON, cs_lu_A));
              p->linear_solver_data = cs_lu_A;
            }

            numerics_printf_verbose(2, "NM_gesv, we solve with given factors");
            info = !CSparseMatrix_solve((CSparseMatrix_factors*)NSM_linear_solver_data(p),
                                        NSM_workspace(p), b);
          } else {
            info = !cs_lusol(1, NM_csc(A), b, DBL_EPSILON);
          }
          break;

#ifdef SICONOS_HAS_KLU
        case NSM_KLU:
          numerics_printf_verbose(2, "NM_gesv, using KLU");
          if (keep == NM_KEEP_FACTORS) {
            if (!p->linear_solver_data) {
              numerics_printf_verbose(2, "NM_gesv_expert, we compute factors and keep them");
              if (!NM_KLU_factorize(A)) return 1;
            }
            info = NM_KLU_solve(A, b, 1);
          } else {
            info = NM_KLU_lusol(A, b); /* factors not kept, A unchanged */
          }
          break;
#endif

#ifdef WITH_MUMPS
        case NSM_MUMPS: {
          if (verbose >= 2) {
            printf("NM_gesv: using MUMPS\n");
          }
          p->parent_matrix = A;
          if (!NM_MUMPS_id(A)->job || (NM_MUMPS_id(A)->job == -2)) {
            /* the mumps instance is initialized (call with job=-1) */
            NM_MUMPS_set_control_params(A);
            NM_MUMPS(A, -1);
            NM_MUMPS_set_numerics_params(A, verbose); /* verbosity, ordering */
            NM_MUMPS_set_icntl(A, 24, 1);             // Null pivot row detection
            NM_MUMPS_set_cntl(A, 5, 1.e20);           // Fixation, recommended value
          }
          NM_MUMPS_set_matrix(A);
          NM_MUMPS_set_dense_rhs(A, 1, b);

          DMUMPS_STRUC_C* mumps_id = NM_MUMPS_id(A);

          if (keep != NM_KEEP_FACTORS || mumps_id->job == -1) {
            NM_MUMPS(A, 6); /* analyzis,factorization,solve*/
          } else {
            NM_MUMPS(A, 3); /* solve */
          }

          info = mumps_id->info[0];

          /* MUMPS can return info codes with negative value */
          if (info) {
            if (verbose > 0) {
              fprintf(stderr, "NM_gesv: MUMPS fails : info(1)=%d, info(2)=%d\n", info,
                      mumps_id->info[1]);
            }
          }
          /* if(keep != NM_KEEP_FACTORS) */
          /* { */
          /*   NM_MUMPS(A, -2); */
          /* } */
          if (!p->solver_free_hook) {
            p->solver_free_hook = &NM_MUMPS_free;
          }
          break;
        }
#endif /* WITH_MUMPS */

#ifdef WITH_UMFPACK
        case NSM_UMFPACK: {
          if (verbose >= 2) {
            printf("NM_gesv: using UMFPACK\n");
          }

          NM_UMFPACK_WS* umfpack_ws = NM_UMFPACK_factorize(A);

          if (!umfpack_ws) {
            if (verbose > 1)
              fprintf(stderr, "NM_gesv: cannot factorize the matrix with UMFPACK\n");

            NM_UMFPACK_free(p);
            return -1;
          }

          CSparseMatrix* C = NM_csc(A);
          info = (int)UMFPACK_FN(wsolve)(UMFPACK_A, C->p, C->i, C->x, umfpack_ws->x, b,
                                         umfpack_ws->numeric, umfpack_ws->control,
                                         umfpack_ws->info, umfpack_ws->wi, umfpack_ws->wd);

          if (info) {
            UMFPACK_FN(report_status)(umfpack_ws->control, (CS_INT)info);
          } else {
            NV_copy(C->n, umfpack_ws->x, b);
          }

          if (keep != NM_KEEP_FACTORS) {
            NM_UMFPACK_free(p);
          } else if (!p->solver_free_hook) {
            p->solver_free_hook = &NM_UMFPACK_free;
          }

          break;
        }

#endif /* WITH_UMFPACK */

#ifdef WITH_SUPERLU
        case NSM_SUPERLU: {
          if (verbose >= 2) {
            printf("NM_gesv: using SuperLU\n");
          }

          NM_SuperLU_WS* superlu_ws = NM_SuperLU_factorize(A);

          if (!superlu_ws) {
            if (verbose > 1)
              fprintf(stderr, "NM_gesv: cannot factorize the matrix with SuperLU\n");

            NM_SuperLU_free(p);
            return -1;
          }

          info = NM_SuperLU_solve(A, b, 1, superlu_ws);

          if (info) {
            fprintf(stderr, "NM_gesv: cannot solve the system with SuperLU\n");
            //        SuperLU_FN(report_status) (superlu_ws->control, (CS_INT)info);
          }

          if (keep != NM_KEEP_FACTORS) {
            NM_SuperLU_free(p);
          } else if (!p->solver_free_hook) {
            p->solver_free_hook = &NM_SuperLU_free;
          }

          break;
        }

#endif /* WITH_SUPERLU */

#ifdef WITH_SUPERLU_MT
        case NSM_SUPERLU_MT: {
          if (verbose >= 2) {
            printf("NM_gesv: using SuperLU_MT\n");
          }

          NM_SuperLU_MT_WS* superlu_mt_ws = NM_SuperLU_MT_factorize(A);

          if (!superlu_mt_ws) {
            if (verbose > 1)
              fprintf(stderr, "NM_gesv: cannot factorize the matrix with SuperLU_MT\n");

            NM_SuperLU_MT_free(p);
            return -1;
          }

          info = NM_SuperLU_MT_solve(A, b, superlu_mt_ws);

          if (info) {
            fprintf(stderr, "NM_gesv: cannot solve the system with SuperLU_MT\n");
            //        SuperLU_MT_FN(report_status) (superlu_ws->control, (CS_INT)info);
          }

          if (keep != NM_KEEP_FACTORS) {
            NM_SuperLU_MT_free(p);
          } else if (!p->solver_free_hook) {
            p->solver_free_hook = &NM_SuperLU_MT_free;
          }

          break;
        }

#endif /* WITH_SUPERLU_MT */

#ifdef WITH_MKL_PARDISO
        case NSM_MKL_PARDISO: {
          if (verbose >= 2) {
            printf("NM_gesv: using MKL_PARDISO\n");
          }

          NM_MKL_pardiso_WS* pardiso_ws = NM_MKL_pardiso_factorize(A);

          if (!pardiso_ws) {
            if (verbose > 1)
              fprintf(stderr, "NM_gesv: cannot factorize the matrix with MKL_PARDISO\n");

            NM_MKL_pardiso_free(p);
            return -1;
          }

          info = NM_MKL_pardiso_solve(A, b, pardiso_ws);

          if (keep != NM_KEEP_FACTORS) {
            NM_MKL_pardiso_free(p);
          } else if (!p->solver_free_hook) {
            p->solver_free_hook = &NM_MKL_pardiso_free;
          }

          break;
        }

#endif /* WITH_MKL_pardiso */
        default: {
          CHECK_ARG(0, "NM_gesv: unknown sparse linearsolver %d\n");
        }
      }
      break;
    }

    default:
      assert(0 && "NM_gesv unknown storageType");
  }

  /* some time we cannot find a solution to a linear system, and its fine, for
   * instance with the minFBLSA. Therefore, we should not check here for
   * problems, but the calling function has to check the return code.*/
  //  CHECK_RETURN(info);
  DEBUG_END("NM_gesv_expert(NumericsMatrix* A, double *b, unsigned keep)\n");
  return info;
}

int NM_posv_expert(NumericsMatrix* A, double* b, unsigned keep) {
  DEBUG_BEGIN("NM_posv_expert(NumericsMatrix* A, double *b, unsigned keep)\n");
  assert(A->size0 == A->size1);

  lapack_int info = 1;
  /* verbose=2; */
  switch (A->storageType) {
    case NM_DENSE: {
      assert(A->dense);

      if (keep == NM_KEEP_FACTORS) {
        numerics_printf_verbose(2, "NM_posv_expert, using LAPACK");
        // double* wkspace = NM_dWork(A, A->size0*A->size1);

        DEBUG_PRINTF("iwork and dwork are initialized with size %i and %i\n",
                     A->size0 * A->size1, A->size0);

        if (!NM_internalData(A)->isLUfactorized) {
          numerics_printf_verbose(2, "NM_posv_expert, we compute factors and keep them");
          DEBUG_PRINT("Start to call DPOTRF for NM_DENSE storage\n");
          // cblas_dcopy_msan(A->size0*A->size1, A->dense, 1, wkspace, 1);
          DPOTRF(LA_UP, A->size1, A->dense, A->size0, &info);
          DEBUG_PRINT("end of call DPOTRF for NM_DENSE storage\n");
          if (info > 0) {
            if (verbose >= 2) {
              printf(
                  "NM_posv: Cholesky factorisation DPOTRF failed. The %d-th diagonal element "
                  "is 0\n",
                  info);
            }
          } else if (info < 0) {
            fprintf(stderr,
                    "NM_posv: Cholesky factorisation DPOTRF failed. The %d-th argument has an "
                    "illegal value, stopping\n",
                    -info);
          }

          if (info) {
            NM_internalData_free(A);
            return info;
          }

          NM_internalData(A)->isLUfactorized = true;
        }
        DEBUG_PRINT("Start to call DPOTRS for NM_DENSE storage\n");
        numerics_printf_verbose(2, "NM_posv_expert, we solve with given factors");
        DEBUG_EXPR(NV_display(b, A->size0));
        DPOTRS(LA_UP, A->size0, 1, A->dense, A->size0, b, A->size0, &info);
        DEBUG_EXPR(NV_display(b, A->size0));
        DEBUG_EXPR(NM_display(A));
        DEBUG_PRINT("End of call DPOTRS for NM_DENSE storage\n");
        if (info < 0) {
          if (verbose >= 2) {
            printf(
                "NM_posv: dense LU solve DGETRS failed. The %d-th argument has an illegal "
                "value, stopping\n",
                -info);
          }
        }
      } else {
        double* mat;
        if (keep == NM_PRESERVE) {
          mat = NM_dWork(A, A->size0 * A->size1);
          cblas_dcopy_msan(A->size0 * A->size1, A->dense, 1, mat, 1);
        } else {
          mat = A->dense;
        }
        DPOSV(LA_UP, A->size0, 1, mat, A->size0, b, A->size0, &info);

        if (info > 0) {
          if (verbose >= 2) {
            printf("NM_posv: Cholesky solver DPOSV failed. The %d-th diagonal element is 0\n",
                   info);
          }
        } else if (info < 0) {
          fprintf(stderr,
                  "NM_posv: Cholesky solver DPOSV failed. The %d-th argument has an illegal "
                  "value, stopping\n",
                  -info);
        }
      }
      break;
    }

    case NM_SPARSE_BLOCK: /* sparse block -> triplet -> csc */
    case NM_SPARSE: {
      NSM_linear_solver_params* p = NSM_linearSolverParams(A);
      switch (p->solver) {
        case NSM_KLU: /* KLU, UMFPACK and SuperLU are LU only: CSparse */
        case NSM_UMFPACK:
        case NSM_SUPERLU:
        case NSM_CSPARSE:
          numerics_printf_verbose(2, "NM_posv, using CSparse cholsol");

          if (keep == NM_KEEP_FACTORS) {
            if (!(p->dWork && p->linear_solver_data)) {
              assert(!NSM_workspace(p));
              assert(!NSM_linear_solver_data(p));
              assert(!p->solver_free_hook);

              p->solver_free_hook = &NSM_clear_p;
              p->dWork = NV_alloc(A->size1);
              p->dWorkSize = A->size1;

              CSparseMatrix_factors* cs_chol_A =
                  (CSparseMatrix_factors*)malloc(sizeof(CSparseMatrix_factors));

              numerics_printf_verbose(2, "NM_posv_expert, we compute factors and keep them");
              CHECK_RETURN(CSparseMatrix_chol_factorization(1, NM_csc(A), cs_chol_A));

              p->linear_solver_data = cs_chol_A;
            }

            numerics_printf_verbose(2, "NM_posv, we solve with given factors");
            info = !CSparseMatrix_chol_solve((CSparseMatrix_factors*)NSM_linear_solver_data(p),
                                             NSM_workspace(p), b);
          } else {
            numerics_printf_verbose(2, "NM_posv");
            info = !cs_cholsol(1, NM_csc(A), b);
            if (info > 0) {
              numerics_printf("NM_posv: cs_cholsol failed. info = %i\n", info);
            }
            // DEBUG_EXPR(NV_display)
          }
          break;

#ifdef WITH_MUMPS
        case NSM_MUMPS: {
          if (verbose >= 2) {
            if (!NM_MUMPS_id(A)->job || (NM_MUMPS_id(A)->job == -2)) {
              printf("NM_posv: using MUMPS\n");
            }
          }
          p->parent_matrix = A;
          /* construction of lower triangular matrix */
          if (!NM_MUMPS_id(A)->job || (NM_MUMPS_id(A)->job == -2)) {
            /* the mumps instance is initialized (call with job=-1) */
            NM_MUMPS_set_control_params(A);
            NM_MUMPS_set_sym(A, 2); /* general symmetric */
            NM_MUMPS(A, -1);
            NM_MUMPS_set_numerics_params(A, verbose); /* verbosity, ordering */

            NM_MUMPS_set_icntl(A, 24, 1);    // Null pivot row detection
            NM_MUMPS_set_cntl(A, 5, 1.e20);  // Fixation, recommended value
          }

          NM_MUMPS_set_matrix(A);
          NM_MUMPS_set_dense_rhs(A, 1, b);

          DMUMPS_STRUC_C* mumps_id = NM_MUMPS_id(A);

          if (keep != NM_KEEP_FACTORS || mumps_id->job == -1) {
            NM_MUMPS(A, 6); /* analyzis,factorization,solve*/
          } else {
            NM_MUMPS(A, 3); /* solve */
          }

          info = mumps_id->info[0];

          /* MUMPS can return info codes with negative value */
          if (info) {
            if (verbose > 0) {
              fprintf(stderr, "NM_posv: MUMPS fails : info(1)=%d, info(2)=%d\n", info,
                      mumps_id->info[1]);
            }
          }
          if (keep != NM_KEEP_FACTORS) {
            NM_MUMPS(A, -2);
          }
          if (!p->solver_free_hook) {
            p->solver_free_hook = &NM_MUMPS_free;
          }
          break;
        }
#endif /* WITH_MUMPS */

        default: {
          CHECK_ARG(0, "NM_posv: unknown sparse linearsolver %d\n");
        }
      }
      break;
    }

    default:
      assert(0 && "NM_posv unknown storageType");
  }

  DEBUG_END("NM_posv_expert(NumericsMatrix* A, double *b, unsigned keep)\n");
  NM_version_sync(A);
  return info;
}

int NM_gesv_expert_multiple_rhs(NumericsMatrix* A, double* b, size_t n_rhs, unsigned keep) {
  assert(A->size0 == A->size1);
  int info = 0;
  for (size_t i = 0; i < n_rhs; ++i) {
    info = NM_gesv_expert(A, &b[(size_t)A->size0 * i], keep);
    if (info) break;
  }
  NM_version_sync(A);
  return info;
}

NumericsMatrix* NM_gesv_inv(NumericsMatrix* A) {
  DEBUG_BEGIN("NM_inv(NumericsMatrix* A, double *b, unsigned keep)\n");

  assert(A->size0 == A->size1);
  double* b = NV_alloc(A->size0);
  for (int i = 0; i < A->size0; ++i) {
    b[i] = 0.0;
  }

  NumericsMatrix* Atmp = NM_copy(A);

  NumericsMatrix* Ainv = NM_new();
  Ainv->size0 = A->size0;
  Ainv->size1 = A->size1;

  int info = -1;

  switch (A->storageType) {
    case NM_DENSE: {
      Ainv->storageType = NM_DENSE;
      Ainv->dense = NV_alloc(A->size0 * A->size1);
      for (int col_rhs = 0; col_rhs < A->size1; col_rhs++) {
        for (int i = 0; i < A->size0; ++i) {
          b[i] = 0.0;
        }
        b[col_rhs] = 1.0;
        DEBUG_EXPR(NV_display(b, A->size1););
        // info = NM_gesv_expert(Atmp, b, NM_PRESERVE);
        info = NM_gesv_expert(Atmp, b, NM_KEEP_FACTORS);
        DEBUG_EXPR(NV_display(b, A->size1););
        if (info) {
          numerics_warning("NM_inv", "problem in NM_gesv_expert");
        }
        for (int i = 0; i < A->size0; ++i) {
          Ainv->dense[i + col_rhs * A->size0] = b[i];
        }
      }
      break;
    }
    case NM_SPARSE_BLOCK: /* sparse block -> triplet -> csc */
    case NM_SPARSE: {
      Ainv->storageType = NM_SPARSE;
      NM_triplet_alloc(Ainv, A->size0);
      Ainv->sparse->origin = NSM_TRIPLET;

      for (int col_rhs = 0; col_rhs < A->size1; col_rhs++) {
        for (int i = 0; i < A->size0; ++i) {
          b[i] = 0.0;
        }
        b[col_rhs] = 1.0;
        DEBUG_EXPR(NV_display(b, A->size1););
        // info = NM_gesv_expert(Atmp, b, NM_PRESERVE);
        info = NM_gesv_expert(Atmp, b, NM_KEEP_FACTORS);
        if (info) {
          numerics_warning("NM_inv", "problem in NM_gesv_expert");
        }
        for (int i = 0; i < A->size0; ++i) {
          CHECK_RETURN(CSparseMatrix_entry(Ainv->sparse->triplet, i, col_rhs, b[i]));
        }
      }
      break;
    }
    default:
      assert(0 && "NM_inv :  unknown storageType");
  }

  NM_free(Atmp);
  free(b);
  DEBUG_END("NM_inv(NumericsMatrix* A, double *b, unsigned keep)\n");
  return Ainv;
}

int NM_Cholesky_factorize(NumericsMatrix* Ao) {
  DEBUG_BEGIN("int NM_Cholesky_factorize(NumericsMatrix* Ao) \n");
  lapack_int info = 0;
  assert(Ao->destructible); /* by default Ao->destructible == Ao */
  NM_dense_restore_preserved_copy(Ao, 1);
  NumericsMatrix* A = Ao->destructible;

  /* The Cholesky factorization flag may have been copied from another matrix
   * without the corresponding factor data (e.g. via NM_copy/NM_internalData_copy).
   * In that case the flag is inconsistent: reset it and recompute the factors. */
  if (NM_Cholesky_factorized(Ao) &&
      (A->storageType == NM_SPARSE || A->storageType == NM_SPARSE_BLOCK)) {
    NSM_linear_solver_params* p = NSM_linearSolverParams(A);
    if (!p->linear_solver_data) {
      numerics_printf_verbose(
          2, "NM_Cholesky_factorize: flag set but sparse factor data missing, resetting");
      NM_internalData(A)->isCholeskyfactorized = false;
    }
  }

  if (!NM_Cholesky_factorized(Ao)) {
#ifdef FACTORIZATION_DEBUG
    if (NM_internalData(Ao)->values_sha1_count > 0) {
      if (NM_check_values_sha1(Ao)) {
        return numerics_error("NM_Cholesky_factorize", "this matrix is already factorized");
      }
    }

    NM_set_values_sha1(Ao);
#endif

    switch (A->storageType) {
      case NM_DENSE: {
        assert(A->dense);

        numerics_printf_verbose(2, "NM_Cholesky_factorize, using LAPACK (POTRF)");

        DEBUG_PRINTF("iwork are initialized with size %i and %i\n", A->size0 * A->size1,
                     A->size0);

        numerics_printf_verbose(
            2, "NM_Cholesky_factorize, we compute factors and keep them in place");
        DEBUG_PRINT("Start to call DPOTRF for NM_DENSE storage\n");
        DPOTRF(LA_UP, A->size1, A->dense, A->size0, &info);
        DEBUG_PRINT("end of call DPOTRF for NM_DENSE storage\n");

        if (info > 0) {
          fprintf(stderr,
                  "NM_Cholesky_factorize: Cholesky factorisation DPOTRF failed. The %d-th "
                  "diagonal element is 0\n",
                  info);
        } else if (info < 0) {
          fprintf(stderr,
                  "NM_Cholesky_factorize: Cholesky factorisation DPOTRF failed. The %d-th "
                  "argument has an illegal value, stopping\n",
                  -info);
        }
        if (info) {
          NM_internalData_free(A);
          assert(!NM_internalData(A)->isCholeskyfactorized);
        }
      } break;
      case NM_SPARSE_BLOCK: /* sparse block -> triplet -> csc */
      case NM_SPARSE: {
        NM_sparse_drop_other_factorization(A, 1);
        NSM_linear_solver_params* p = NSM_linearSolverParams(A);
        assert(!NM_internalData(A)->isCholeskyfactorized);
        switch (p->solver) {
          case NSM_KLU: /* KLU, UMFPACK and SuperLU are LU only: CSparse */
          case NSM_UMFPACK:
          case NSM_SUPERLU:
          case NSM_CSPARSE:
            numerics_printf_verbose(
                2, "NM_Cholesky_factorize, using CSparse (chol_factorization)");

            if (!p->linear_solver_data) {
              assert(!NSM_linear_solver_data(p));

              if (!p->solver_free_hook) {
                p->solver_free_hook = &NSM_clear_p;
              }
              if (!p->dWork) {
                p->dWork = NV_alloc(A->size1);
                p->dWorkSize = A->size1;
              }
            };

            CSparseMatrix_factors* cs_chol_A =
                (CSparseMatrix_factors*)malloc(sizeof(CSparseMatrix_factors));

            info = !CSparseMatrix_chol_factorization(1, NM_csc(A), cs_chol_A);

            if (info) {
              numerics_printf_verbose(2,
                                      "NM_Cholesky_factorize: csparse factorization failed.");
              free(cs_chol_A);
            } else {
              assert(!p->linear_solver_data);
              p->linear_solver_data = cs_chol_A;
            }
            break;
#ifdef WITH_MUMPS
          case NSM_MUMPS: {
            if (verbose >= 2) {
              printf("NM_Cholesky_factorize: using MUMPS\n");
            }
            p->parent_matrix = A;
            if (!NM_MUMPS_id(A)->job || (NM_MUMPS_id(A)->job == -2)) {
              /* the mumps instance is initialized (call with job=-1) */
              NM_MUMPS_set_control_params(A);
              NM_MUMPS_set_sym(A, 1); /*  symmetric positive definite */
              NM_MUMPS(A, -1);
              NM_MUMPS_set_numerics_params(A, verbose); /* verbosity, ordering */
              /* NM_MUMPS_set_icntl(A, 24, 1); // Null pivot row detection */
              /* NM_MUMPS_set_cntl(A, 5, 1.e20); // Fixation, recommended value */
            }

            NM_MUMPS_set_matrix(A);

            NM_MUMPS(A, 4); /* analyzis,factorization */

            DMUMPS_STRUC_C* mumps_id = NM_MUMPS_id(A);

            info = mumps_id->info[0];

            /* MUMPS can return info codes with negative value */
            if (info) {
              if (verbose > 0) {
                fprintf(stderr,
                        "NM_Cholesky_factorize: MUMPS fails : info(1)=%d, info(2)=%d\n", info,
                        mumps_id->info[1]);
              }
            }

            /* we should not do that here */
            if (!p->solver_free_hook) {
              p->solver_free_hook = &NM_MUMPS_free;
            }
            break;
          }
#endif /* WITH_MUMPS */
          default: {
            numerics_printf_verbose(
                0, "NM_Cholesky_factorize, Unknown solver in NM_SPARSE case.");
            info = 1;
          }
        }
        break;
      }
      default:
        assert(0 && "NM_Cholesky_factors: unknown storageType");
    }

    if (!info) {
      NM_internalData(A)->isCholeskyfactorized = true;
    } else {
      assert(NM_internalData(A)->isCholeskyfactorized == false);
      /* Clean up partial/failed Cholesky state so that another solver (e.g. LU)
       * can be tried on the same matrix. We only drop the hook if no
       * linear_solver_data was produced: this avoids destroying a previously
       * valid LU/LDLT factorization that might still be attached to the matrix. */
      NSM_linear_solver_params* p = NSM_linearSolverParams(A);
      if (p->solver_free_hook && !p->linear_solver_data) {
        p->solver_free_hook = NULL;
      }
      if (p->dWork) {
        free(p->dWork);
        p->dWork = NULL;
        p->dWorkSize = 0;
      }
    }
  }

  assert(NM_Cholesky_factorized(Ao) == NM_Cholesky_factorized(A));
  DEBUG_END("int NM_Cholesky_factorize(NumericsMatrix* Ao) \n");
  NM_version_sync(Ao);
  return info;
}

int NM_Cholesky_solve(NumericsMatrix* Ao, double* b, size_t nrhs) {
  lapack_int info = 1;
  /* factorization is done on destructible part only if
   * !A->internalData->isLUfactorized */
  info = NM_Cholesky_factorize(Ao);
  if (info) {
    numerics_error_log("NM_Cholesky_solve", "factorization failed, solve aborted.");
    return info;
  }

  /* get the destructible part of the matrix */
  NumericsMatrix* A = Ao->destructible;

  if (NM_Cholesky_factorized(A)) {
    DEBUG_BEGIN("NM_Cholesky_solve(...)\n");
    assert(A->size0 == A->size1);

    switch (A->storageType) {
      case NM_DENSE: {
        assert(A->dense);

        numerics_printf_verbose(2, "NM_Cholesky_solve, using LAPACK (DPOTRS)");

        /* dpotrf is called in NM_Cholesky_factorize */
        DEBUG_PRINT("Start to call DPOTRS for NM_DENSE storage\n");

        numerics_printf_verbose(2, "NM_Cholesky_solve, we solve with given factors");
        DEBUG_PRINT("Start to call DPOTRS for NM_DENSE storage\n");
        DEBUG_EXPR(NV_display(b, A->size0));
        DPOTRS(LA_UP, A->size0, (lapack_int)nrhs, A->dense, A->size0, b, A->size0, &info);
        DEBUG_EXPR(NV_display(b, A->size0));
        DEBUG_PRINT("End of call DPOTRS for NM_DENSE storage\n");

        if (info < 0) {
          numerics_printf_verbose(2,
                                  "NM_Cholesky_solve: dense Cholesky solve DPOTRS failed. The "
                                  "%d-th argument has an illegal value\n",
                                  -info);
        }
        break;
      }

      case NM_SPARSE_BLOCK: /* sparse block -> triplet -> csc */
      case NM_SPARSE: {
        NSM_linear_solver_params* p = NSM_linearSolverParams(A);
        switch (p->solver) {
          case NSM_KLU: /* KLU, UMFPACK and SuperLU are LU only: CSparse */
          case NSM_UMFPACK:
          case NSM_SUPERLU:
          case NSM_CSPARSE: {
            numerics_printf_verbose(2, "NM_Cholesky_solve, using CSparse");

            numerics_printf_verbose(2, "NM_Cholesky_solve, we solve with given factors");
            for (size_t j = 0; j < nrhs; j++) {
              info =
                  !CSparseMatrix_chol_solve((CSparseMatrix_factors*)NSM_linear_solver_data(p),
                                            NSM_workspace(p), &b[j * (size_t)A->size1]);
            }
            break;
          }
#ifdef WITH_MUMPS
          case NSM_MUMPS: {
            if (verbose >= 2) {
              printf("NM_Cholesky_solve: using MUMPS\n");
            }

            assert(NM_MUMPS_id(A)->job); /* this means that least a
                                          * factorization has already been
                                          * done */
            p->parent_matrix = A;
            DMUMPS_STRUC_C* mumps_id = NM_MUMPS_id(A);

            NM_MUMPS_set_dense_rhs(A, nrhs, b);

            NM_MUMPS(A, 3); /* solve */
            info = mumps_id->info[0];

            /* MUMPS can return info codes with negative value */
            if (info) {
              if (verbose > 0) {
                fprintf(stderr, "NM_Cholesky_solve: MUMPS fails : info(1)=%d, info(2)=%d\n",
                        info, mumps_id->info[1]);
              }
            }
            break;
          }
#endif /* WITH_MUMPS */
          default: {
            CHECK_ARG(0, "NM_Cholesky_solve: unknown sparse linearsolver %d\n");
          } break;
        }
        break;
      }
      default:
        assert(0 && "NM_Cholesky_solve unknown storageType");
    }

    /* WARNING: cs returns 0 (false) for failed and 1 (true) for ok
       CHECK_RETURN is ok for cs, but not for MUMPS and others */
    /* some time we cannot find a solution to a linear system, and its fine, for
     * instance with the minFBLSA. Therefore, we should not check here for
     * problems, but the calling function has to check the return code.*/
    //  CHECK_RETURN(info);
    DEBUG_END("NM_Cholesky_solve(NumericsMatrix* A, double *b, unsigned keep)\n");
  }
  NM_version_sync(A);
  return info;
}

int NM_Cholesky_solve_matrix_rhs(NumericsMatrix* Ao, NumericsMatrix* B) {
  lapack_int info = 1;

  /* factorization is done on destructible part only if
   * !A->internalData->isCHOLESKYfactorized */
  info = NM_Cholesky_factorize(Ao);
  if (info) {
    numerics_error_log("NM_Cholesky_solve_matrix_rhs", "factorization failed, solve aborted.");
    return info;
  }

  /* get the destructible part of the matrix */
  NumericsMatrix* A = Ao->destructible;

  if (NM_Cholesky_factorized(A)) {
    DEBUG_BEGIN("NM_Cholesky_solve_matrix_rhs(NumericsMatrix* Ao, NumericsMatrix* B)\n");
    assert(A->size0 == A->size1);

    if (B->storageType == NM_DENSE) {
      assert(B->dense);
      info = NM_Cholesky_solve(A, B->dense, (size_t)B->size1);
    } else if ((B->storageType == NM_SPARSE) || (B->storageType == NM_SPARSE_BLOCK)) {
      switch (A->storageType) {
        case NM_DENSE: {
          return numerics_error(
              "NM_Cholesky_solve_matrix_rhs",
              "Solving Linear system with a dense matrix and a sparse matrix rhs is not "
              "implemented since it requires to copy the rhs into dense matrix.");
        }

        case NM_SPARSE_BLOCK: /* sparse block -> triplet -> csc */
        case NM_SPARSE: {
          NSM_linear_solver_params* p = NSM_linearSolverParams(A);
          switch (p->solver) {
            case NSM_KLU: /* KLU, UMFPACK and SuperLU are LU only: CSparse */
            case NSM_UMFPACK:
            case NSM_SUPERLU:
            case NSM_CSPARSE: {
              numerics_printf_verbose(2, "NM_Cholesky_solve_matrix_rhs, using CSparse");
              numerics_printf_verbose(
                  2, "NM_Cholesky_solve_matrix_rhs, we solve with given factors");

              if (!p->dWork) {
                assert(!NSM_workspace(p));
                p->dWork = NV_alloc(A->size1);
                p->dWorkSize = A->size1;
              };

              CSparseMatrix* X = cs_spalloc(NM_csc(B)->m, NM_csc(B)->n, NM_csc(B)->nzmax, 1,
                                            0); /* csc format */

              info = !CSparseMatrix_chol_spsolve(
                  (CSparseMatrix_factors*)NSM_linear_solver_data(p), X, NM_csc(B));
              // Invalidation
              cs_spfree(X);
              B->sparse->origin = NSM_CSC;
              NM_clearCSR(B);
              NM_clearCSCTranspose(B);
              NM_clearTriplet(B);
              NM_clearHalfTriplet(B);

              break;
            }
#ifdef WITH_MUMPS
            case NSM_MUMPS: {
              numerics_printf_verbose(2, "NM_Cholesky_solve: using MUMPS\n");

              assert(NM_MUMPS_id(A)->job); /* this means that at least a
                                            * factorization has already been
                                            * done */
              p->parent_matrix = A;
              DMUMPS_STRUC_C* mumps_id = NM_MUMPS_id(A);

              NM_MUMPS_set_sparse_rhs(A, B);

              NM_MUMPS(A, 3); /* solve */
              info = mumps_id->info[0];

              /* MUMPS can return info codes with negative value */
              if (info) {
                if (verbose > 0) {
                  fprintf(stderr, "NM_Cholesky_solve: MUMPS fails : info(1)=%d, info(2)=%d\n",
                          info, mumps_id->info[1]);
                }
              }

              /* solution is returned in the DENSE format in the B matrix */
              NM_clear(B);
              B->storageType = NM_DENSE;
              B->size0 = A->size0;
              B->size1 = mumps_id->nrhs;
              B->dense = NV_alloc(A->size0 * mumps_id->nrhs);
              NV_memcpy(B->dense, mumps_id->rhs, A->size0 * mumps_id->nrhs);
              break;
            }
#endif /* WITH_MUMPS */
            default: {
              CHECK_ARG(0, "NM_Cholesky_solve: unknown sparse linearsolver %d\n");
            } break;
          }
          break;
        }
        default:
          assert(0 && "NM_Cholesky_solve_matrix_rhs unknown storageType");
      }

      /* WARNING: cs returns 0 (false) for failed and 1 (true) for ok
         CHECK_RETURN is ok for cs, but not for MUMPS and others */
      /* some time we cannot find a solution to a linear system, and its fine, for
       * instance with the minFBLSA. Therefore, we should not check here for
       * problems, but the calling function has to check the return code.*/
    }
  }
  DEBUG_END("NM_Cholesky_solve_matrix_rhs(NumericsMatrix* Ao, NumericsMatrix* B)\n");
  NM_version_sync(Ao);
  return info;
}

/* frees the LDL^T factors (and their work vector) kept in p */
static void NM_LDLT_drop_factors(NSM_linear_solver_params* p) {
  if (p->linear_solver_data && p->solver_free_hook) p->solver_free_hook(p);
  p->linear_solver_data = NULL;
  p->solver_free_hook = NULL;
  if (p->dWork) {
    free(p->dWork);
    p->dWork = NULL;
    p->dWorkSize = 0;
  }
}

int NM_LDLT_refactorize(NumericsMatrix* Ao) {
  NumericsMatrix* A = Ao->destructible;
  if (A->storageType == NM_SPARSE) {
    NSM_linear_solver_params* p = NSM_linearSolverParams(A);
    if (p->linear_solver_data && p->dWork && p->LDLT_solver == NSM_CSPARSE &&
        p->solver_free_hook == &NSM_clear_p && NM_internalData(A)->isLDLTfactorized) {
      const CS_INT info = CSparseMatrix_ldlt_refactorization(
          NM_csc(A), (CSparseMatrix_factors*)p->linear_solver_data);
      if (info == 0) return 0;
      if (info > 0) {
        /* zero pivot: a new factorization of the same pattern would use the same ordering */
        NM_LDLT_drop_factors(p);
        NM_set_LDLT_factorized(Ao, false);
        return 1;
      }
    }
    /* no kept LDL^T factors, or another solver: new factorization */
    NM_LDLT_drop_factors(p);
  }
  NM_set_LDLT_factorized(Ao, false);
  return NM_LDLT_factorize(Ao);
}

int NM_LDLT_factorize(NumericsMatrix* Ao) {
  DEBUG_BEGIN("int NM_LDLT_factorize(NumericsMatrix* Ao) \n");
  lapack_int info = 0;
  assert(Ao->destructible); /* by default Ao->destructible == Ao */
  NM_dense_restore_preserved_copy(Ao, 2);
  NumericsMatrix* A = Ao->destructible;

  /* The LDL^T factorization flag may have been copied from another matrix
   * without the corresponding factor data (e.g. via NM_copy/NM_internalData_copy).
   * In that case the flag is inconsistent: reset it and recompute the factors. */
  if (NM_LDLT_factorized(Ao) &&
      (A->storageType == NM_SPARSE || A->storageType == NM_SPARSE_BLOCK)) {
    NSM_linear_solver_params* p = NSM_linearSolverParams(A);
    if (!p->linear_solver_data) {
      numerics_printf_verbose(
          2, "NM_LDLT_factorize: flag set but sparse factor data missing, resetting");
      NM_internalData(A)->isLDLTfactorized = false;
    }
  }

  if (!NM_LDLT_factorized(Ao)) {
#ifdef FACTORIZATION_DEBUG
    if (NM_internalData(Ao)->values_sha1_count > 0) {
      if (NM_check_values_sha1(Ao)) {
        return numerics_error("NM_LDLT_factorize", "this matrix is already factorized");
      }
    }

    NM_set_values_sha1(Ao);
#endif

    switch (A->storageType) {
      case NM_DENSE: {
        assert(A->dense);

        numerics_printf_verbose(2, "NM_LDLT_factorize, using LAPACK (SYTRF)");
        lapack_int* ipiv = (lapack_int*)NM_iWork(A, (size_t)A->size0, sizeof(lapack_int));
        DEBUG_PRINTF("iwork are initialized with size %i and %i\n", A->size0 * A->size1,
                     A->size0);

        numerics_printf_verbose(
            2, "NM_LDLT_factorize, we compute factors and keep them in place");
        DEBUG_PRINT("Start to call DSYTRF for NM_DENSE storage\n");
        DSYTRF(LA_UP, A->size1, A->dense, A->size0, ipiv, &info);
        DEBUG_PRINT("end of call DSYTRF for NM_DENSE storage\n");

        if (info > 0) {
          fprintf(stderr,
                  "NM_LDLT_factorize: LDLT factorisation DSYTRF failed. The %d-th diagonal "
                  "element is 0\n",
                  info);
        } else if (info < 0) {
          fprintf(stderr,
                  "NM_LDLT_factorize: LDLT factorisation DSYTRF failed. The %d-th argument "
                  "has an illegal value, stopping\n",
                  -info);
        }
        if (info) {
          NM_internalData_free(A);
          assert(!NM_internalData(A)->isLDLTfactorized);
        }
      } break;
      case NM_SPARSE_BLOCK: /* sparse block -> triplet -> csc */
      case NM_SPARSE: {
        NM_sparse_drop_other_factorization(A, 2);
        NSM_linear_solver_params* p = NSM_linearSolverParams(A);
        assert(!NM_internalData(A)->isLDLTfactorized);
        switch (p->LDLT_solver) {
          case NSM_CSPARSE: {
            numerics_printf_verbose(2, "NM_LDLT_factorize, using SuiteSparse (LDL )");

            if (!(p->dWork && p->linear_solver_data)) {
              assert(!NSM_workspace(p));
              assert(!NSM_linear_solver_data(p));
              assert(!p->solver_free_hook);

              p->solver_free_hook = &NSM_clear_p;
              p->dWork = NV_alloc(A->size1);
              p->dWorkSize = A->size1;
            };

            CSparseMatrix_factors* cs_ldlt_A =
                (CSparseMatrix_factors*)malloc(sizeof(CSparseMatrix_factors));

            info = !CSparseMatrix_ldlt_factorization(1, NM_csc(A), cs_ldlt_A);

            assert(!p->linear_solver_data);
            p->linear_solver_data = cs_ldlt_A;
            if (info) {
              numerics_printf_verbose(
                  2, "NM_LDLT_factorize: LDL (SuiteSparse) factorization failed.");
              /* incomplete factors (zero pivot): freed, so that a next call starts afresh */
              NM_LDLT_drop_factors(p);
            }
            break;
          }
#ifdef WITH_MA57
          case NSM_HSL: {
            int n = A->size0;
            CSparseMatrix* A_halftriplet = NM_half_triplet(A);
            CS_INT nz = A_halftriplet->nz;

            FILE* logfile = fopen("lbl.log", "w");
            int lblsolver = 1;  // MA27=0, MA57=1.

            // ... Initialize LBL data structure.
            LBL_Data* lbl = LBL_Initialize(nz, n, logfile, lblsolver);

            for (int i = 0; i < nz; i++) {
              lbl->irn[i] = A_halftriplet->i[i] + 1;
              lbl->jcn[i] = A_halftriplet->p[i] + 1;
            }

            p->linear_solver_data = lbl;

            if (!p->solver_free_hook) {
              p->solver_free_hook = &NM_MA57_free;
            }

            // Optionally, we may set some specific parameters (MA57 only).
            // LBL_set_int_parm(lbl, LBL_I_SCALING, 0);        // No scaling.
            // LBL_set_int_parm(lbl, LBL_I_PIV_NUMERICAL, 1);  // Do pivoting.
            // LBL_set_real_parm(lbl, LBL_D_PIV_THRESH, 0.5);  // Pivot threshold.

            // Analyze.
            info = LBL_Analyze(lbl, 0);  // iflag=0: automatic pivot choice.
            if (info) {
              fprintf(stderr, "NM_LDLT_factorize: LBL_Analyze Error return from Analyze: %d\n",
                      info);
            }

            // Factorize.
            info = LBL_Factorize(lbl, A_halftriplet->x);
            if (info) {
              fprintf(stderr,
                      "NM_LDLT_factorize: LBL_Factorize. Error return from Factorize: %d\n",
                      info);
            }
            // Close logging stream.
            // fclose(logfile); // the file is closed after LBL_Finalize

            break;
          }
#endif
#ifdef WITH_MUMPS
          case NSM_MUMPS: {
            if (verbose >= 2) {
              printf("NM_LDLT_factorize: using MUMPS\n");
            }
            p->parent_matrix = A;
            if (!NM_MUMPS_id(A)->job || (NM_MUMPS_id(A)->job == -2)) {
              /* the mumps instance is initialized (call with job=-1) */
              NM_MUMPS_set_control_params(A);
              NM_MUMPS_set_sym(A, 2); /*  general symmetric (LDLT)  */
              NM_MUMPS(A, -1);
              NM_MUMPS_set_numerics_params(A, verbose); /* verbosity, ordering */
              NM_MUMPS_set_icntl(A, 24, 1);             // Null pivot row detection
              NM_MUMPS_set_icntl(A, 14, 1000);  // workspace: 11 times the estimate (see LU)
              /* NM_MUMPS_set_cntl(A, 5, 1.e20); // Fixation, recommended value */
            }

            NM_MUMPS_set_matrix(A);

            NM_MUMPS(A, 4); /* analyzis,factorization */

            DMUMPS_STRUC_C* mumps_id = NM_MUMPS_id(A);

            info = mumps_id->info[0];

            /* MUMPS can return info codes with negative value */
            if (info) {
              numerics_warning("NM_LDLT_factorize", " MUMPS fails : info(1)=%d, info(2)=%d\n",
                               info, mumps_id->info[1]);

              if (verbose > 0) {
                fprintf(stderr, "NM_LDLT_factorize: MUMPS fails : info(1)=%d, info(2)=%d\n",
                        info, mumps_id->info[1]);
              }
            }

            /* we should not do that here */
            if (!p->solver_free_hook) {
              p->solver_free_hook = &NM_MUMPS_free;
            }
            break;
          }
#endif /* WITH_MUMPS */
          default: {
            numerics_printf_verbose(0, "NM_LDLT_factorize, Unknown solver in NM_SPARSE case.");
            info = 1;
          }
        }
        break;
      }
      default:
        assert(0 && "NM_LDLT_factors: unknown storageType");
    }

    if (!info) {
      NM_internalData(A)->isLDLTfactorized = true;
    } else {
      assert(NM_internalData(A)->isLDLTfactorized == false);
    }
  }

  assert(NM_LDLT_factorized(Ao) == NM_LDLT_factorized(A));
  DEBUG_END("int NM_LDLT_factorize(NumericsMatrix* Ao) \n");
  NM_version_sync(Ao);
  return info;
}

int NM_LDLT_solve(NumericsMatrix* Ao, double* b, size_t nrhs) {
  lapack_int info = 1;
  /* factorization is done on destructible part only if
   * !A->internalData->isLUfactorized */
  NM_LDLT_factorize(Ao);

  /* get the destructible part of the matrix */
  NumericsMatrix* A = Ao->destructible;

  if (NM_LDLT_factorized(A)) {
    DEBUG_BEGIN("NM_LDLT_solve(...)\n");
    assert(A->size0 == A->size1);

    switch (A->storageType) {
      case NM_DENSE: {
        assert(A->dense);

        numerics_printf_verbose(2, "NM_LDLT_solve, using LAPACK (DSYTRS)");

        /* dpotrf is called in NM_LDLT_factorize */
        DEBUG_PRINT("Start to call DSYTRS for NM_DENSE storage\n");

        numerics_printf_verbose(2, "NM_LDLT_solve, we solve with given factors");
        lapack_int* ipiv = (lapack_int*)NM_iWork(A, (size_t)A->size0, sizeof(lapack_int));

        DEBUG_PRINT("Start to call DSYTRS for NM_DENSE storage\n");
        DEBUG_EXPR(NV_display(b, A->size0));
        DSYTRS(LA_UP, A->size0, (lapack_int)nrhs, A->dense, A->size0, ipiv, b, A->size0,
               &info);
        DEBUG_EXPR(NV_display(b, A->size0));
        DEBUG_PRINT("End of call DSYTRS for NM_DENSE storage\n");

        if (info < 0) {
          numerics_printf_verbose(2,
                                  "NM_LDLT_solve: dense LDLT solve DPOTRS failed. The %d-th "
                                  "argument has an illegal value\n",
                                  -info);
        }
        break;
      }

      case NM_SPARSE_BLOCK: /* sparse block -> triplet -> csc */
      case NM_SPARSE: {
        NSM_linear_solver_params* p = NSM_linearSolverParams(A);
        switch (p->LDLT_solver) {
          case NSM_CSPARSE: {
            numerics_printf_verbose(2, "NM_LDLT_solve, using SuiteSparse");

            numerics_printf_verbose(2, "NM_LDLT_solve, we solve with given factors");
            for (size_t j = 0; j < nrhs; j++) {
              info =
                  !CSparseMatrix_ldlt_solve((CSparseMatrix_factors*)NSM_linear_solver_data(p),
                                            NSM_workspace(p), &b[j * (size_t)A->size1]);
            }
            break;
          }
#ifdef WITH_MA57
          case NSM_HSL: {
            LBL_Data* lbl = (LBL_Data*)p->linear_solver_data;
            // Solve.
            for (int irhs = 0; irhs < nrhs; irhs++) {
              info = LBL_Solve(lbl, &b[irhs * A->size1]);  // MA57 is able to accept multiple
                                                           // rhs but the C wrapper lbl not.
              if (info) {
                fprintf(stderr, "NM_LDLT_solve. LBL_Solve error return from Solve: %d\n",
                        info);
              }
            }
            break;
          }
#endif
#ifdef WITH_MUMPS
          case NSM_MUMPS: {
            if (verbose >= 2) {
              printf("NM_LDLT_solve: using MUMPS\n");
            }

            assert(NM_MUMPS_id(A)->job); /* this means that least a
                                          * factorization has already been
                                          * done */
            p->parent_matrix = A;
            DMUMPS_STRUC_C* mumps_id = NM_MUMPS_id(A);

            NM_MUMPS_set_dense_rhs(A, nrhs, b);

            NM_MUMPS(A, 3); /* solve */
            info = mumps_id->info[0];

            /* MUMPS can return info codes with negative value */
            if (info) {
              if (verbose > 0) {
                fprintf(stderr, "NM_LDLT_solve: MUMPS fails : info(1)=%d, info(2)=%d\n", info,
                        mumps_id->info[1]);
              }
            }
            break;
          }
#endif /* WITH_MUMPS */
          default: {
            CHECK_ARG(0, "NM_LDLT_solve: unknown sparse linearsolver %d\n");
          } break;
        }
        break;
      }
      default:
        assert(0 && "NM_LDLT_solve unknown storageType");
    }

    /* WARNING: cs returns 0 (false) for failed and 1 (true) for ok
       CHECK_RETURN is ok for cs, but not for MUMPS and others */
    /* some time we cannot find a solution to a linear system, and its fine, for
     * instance with the minFBLSA. Therefore, we should not check here for
     * problems, but the calling function has to check the return code.*/
    //  CHECK_RETURN(info);
    DEBUG_END("NM_LDLT_solve(NumericsMatrix* A, double *b, unsigned keep)\n");
  }
  NM_version_sync(A);
  return info;
}

int NM_LDLT_refine(NumericsMatrix* Ao, double* x, double* b, size_t nrhs, double tol,
                   int maxitref, int job) {
  lapack_int info = 1;
  /* factorization is done on destructible part only if
   * !A->internalData->isLUfactorized */

  NM_LDLT_factorize(Ao);

  /* get the destructible part of the matrix */
  NumericsMatrix* A = Ao->destructible;

  if (NM_LDLT_factorized(A)) {
    DEBUG_BEGIN("NM_LDLT_refine(...)\n");
    assert(A->size0 == A->size1);

    switch (A->storageType) {
      case NM_DENSE:
      case NM_SPARSE_BLOCK: /* sparse block -> triplet -> csc */
      case NM_SPARSE: {
        NSM_linear_solver_params* p = NSM_linearSolverParams(A);
        switch (p->LDLT_solver) {
#ifdef WITH_MA57
          case NSM_HSL: {
            LBL_Data* lbl = (LBL_Data*)p->linear_solver_data;
            // Solve.
            for (int irhs = 0; irhs < nrhs; irhs++) {
              info = LBL_Refine(lbl, &x[irhs * A->size1], &b[irhs * A->size1],
                                NM_half_triplet(A)->x, tol, maxitref, job);
              // MA57 is able to accept multiple rhs
              // but the C wrapper lbl not.
              if (info) {
                fprintf(stderr, "NM_LDLT_refine. LBL_Refine error return from Refine: %d\n",
                        info);
              }
            }
            break;
          }
#endif
#ifdef WITH_MUMPS
          case NSM_MUMPS: {
            if (verbose >= 2) {
              printf("NM_LDLT_solve: using MUMPS\n");
            }

            assert(NM_MUMPS_id(A)->job); /* this means that least a
                                          * factorization has already been
                                          * done */
            p->parent_matrix = A;
            DMUMPS_STRUC_C* mumps_id = NM_MUMPS_id(A);

            int vecsize = A->size0;
            NV_copy(vecsize, b, x);  // x  = b (rhs_save)

            NM_MUMPS_set_dense_rhs(A, nrhs, x);

            NM_MUMPS_set_icntl(A, 10, maxitref);  // mas number of refinement iteration
            NM_MUMPS_set_cntl(A, 2, tol);         // max number of refinement iteration

            NM_MUMPS(A, 3); /* solve */
            info = mumps_id->info[0];

            /* MUMPS can return info codes with negative value */
            if (info) {
              if (verbose > 0) {
                fprintf(stderr, "NM_LDLT_solve: MUMPS fails : info(1)=%d, info(2)=%d\n", info,
                        mumps_id->info[1]);
              }
            }
            break;
          }
#endif /* WITH_MUMPS */
          default: {
            CHECK_ARG(0, "NM_LDLT_refine: unknown sparse linear refiner %d\n");
          } break;
        }
        break;
      }
      default:
        assert(0 && "NM_LDLT_refine unknown storageType");
    }

    /* WARNING: cs returns 0 (false) for failed and 1 (true) for ok
       CHECK_RETURN is ok for cs, but not for MUMPS and others */
    /* some time we cannot find a solution to a linear system, and its fine, for
     * instance with the minFBLSA. Therefore, we should not check here for
     * problems, but the calling function has to check the return code.*/
    //  CHECK_RETURN(info);
    DEBUG_END("NM_LDLT_refine(NumericsMatrix* A, double *b, unsigned keep)\n");
  }

  return info;
}

/*
 * [in/out] x: rhs/solution
 * [out] no. of iterations
 * [out] -1 if solution of Ax=b contains NaNs
 * [out] -2 if solution of A(dx)=b-Ax contains NaNs
 */
int NM_inverse_diagonal_block_matrix_in_place(NumericsMatrix* A) {
  DEBUG_BEGIN("NM_inverse_diagonal_block_matrix_in_place(NumericsMatrix* A)\n");
  assert(A->size0 == A->size1);
  int info = -1;

  // get internal data (allocation if needed)
  NM_internalData(A);

  switch (A->storageType) {
    case NM_SPARSE_BLOCK: {
      // get internal data (allocation of needed)
      lapack_int* ipiv = (lapack_int*)NM_iWork(A, (size_t)A->size0, sizeof(lapack_int));
      assert(A->sparse_block);
      info = SBM_inverse_diagonal_block_matrix_in_place(A->sparse_block, ipiv);
      NM_internalData(A)->isInversed = true;
      break;
    }
    default:
      assert(0 && "NM_inverse_diagonal_block_matrix_in_place :  unknown storageType");
  }

  DEBUG_BEGIN("NM_inverse_diagonal_block_matrix_in_place(NumericsMatrix* A)\n");
  NM_version_sync(A);
  return info;
}

#define MAX(x, y) (((x) > (y)) ? (x) : (y))
#define MIN(x, y) (((x) < (y)) ? (x) : (y))
NumericsMatrix* NM_inverse_diagonal_block_matrix(NumericsMatrix* A, int block_number,
                                                 const size_t* blocksizes) {
  DEBUG_BEGIN("NM_inverse_diagonal_block_matrix(NumericsMatrix* A, int * blocksizes))\n");
  assert(A->size0 == A->size1);

  NumericsMatrix* A_inv = 0;
  // get internal data (allocation if needed)
  NM_internalData(A);

  switch (A->storageType) {
    case NM_SPARSE_BLOCK: {
      // get internal data (allocation if needed)

      A_inv = NM_copy(A);

      lapack_int* ipiv =
          (lapack_int*)NM_iWork(A_inv, to_size_t(A_inv->size0), sizeof(lapack_int));
      assert(A_inv->sparse_block);
      SBM_inverse_diagonal_block_matrix_in_place(A_inv->sparse_block, ipiv);
      NM_internalData(A_inv)->isInversed = true;
      break;
    }
    case NM_SPARSE: {
      // brute force implementation.
      // We assume that it is used for convenience
      // must be optimized for serious use.
      A_inv = NM_create(NM_SPARSE, A->size0, A->size1);
      NM_triplet_alloc(A_inv, A->size0);

      size_t block_size_max = blocksizes[0];
      size_t block_size_min = blocksizes[0];

      for (int b = 0; b < block_number; b++) {
        block_size_max = MAX(block_size_max, blocksizes[b]);
        block_size_min = MIN(block_size_min, blocksizes[b]);
      }

      /* When the matrix is diagonal */
      if ((block_size_max == 1) && (block_size_min == 1)) {
        CSparseMatrix* T = NM_triplet(A);
        CSparseMatrix* T_inv = NM_triplet(A_inv);
        CS_INT* Ti = T->i;
        CS_INT* Tp = T->p;
        CS_ENTRY* Tx = T->x;

        for (CS_INT indx = 0; indx < T->nz; ++indx) {
          CSparseMatrix_entry(T_inv, Ti[indx], Tp[indx], 1.0 / Tx[indx]);
        }
      }
      /* When the matrix is block 3x3 diagonal */
      else if ((block_size_max == 3) && (block_size_min == 3)) {
        int start_row = 0;
        for (int b = 0; b < block_number; b++) {
          NumericsMatrix* block_NM = NM_create_with_data(NM_DENSE, 3, 3, NV_calloc(9));

          double** block_adress = &block_NM->dense;

          CHECK_RETURN(NM_extract_diag_block(A, b, start_row, 3, block_adress) == NUMERICS_OK);

          inv_3x3_gepp(*block_adress);

          // NumericsMatrix* block_NM_inv =  NM_LU_inv(block_NM);

          NM_insert(A_inv, block_NM, start_row, start_row);

          NM_free(block_NM);
          // NM_free(block_NM_inv);

          start_row = start_row + 3;
        }
      } else {
        int start_row = 0;
        for (int b = 0; b < block_number; b++) {
          const int block_size = to_int(blocksizes[b]);

          NumericsMatrix* block_NM = NM_create_with_data(NM_DENSE, block_size, block_size,
                                                         NV_calloc(block_size * block_size));

          double** block_adress = &block_NM->dense;

          CHECK_RETURN(NM_extract_diag_block(A, b, start_row, block_size, block_adress) ==
                       NUMERICS_OK);

          NumericsMatrix* block_NM_inv = NM_LU_inv(block_NM);

          NM_insert(A_inv, block_NM_inv, start_row, start_row);

          NM_free(block_NM);
          NM_free(block_NM_inv);

          start_row = start_row + block_size;
        }
      }
      break;
    }

    default:
      assert(0 && "NM_inverse_diagonal_block_matrix :  unknown storageType");
  }

  DEBUG_BEGIN("NM_inverse_diagonal_block_matrix(NumericsMatrix* A, int * blocksizes))\n");
  return A_inv;
}

int NM_Linear_solver_finalize(NumericsMatrix* Ao) {
  /* factorization is done on destructible part only if
   * !A->internalData->isLUfactorized */
  lapack_int info = NM_LDLT_factorize(Ao);
  if (info) return info;

  /* get the destructible part of the matrix */
  NumericsMatrix* A = Ao->destructible;

  if (NM_LDLT_factorized(A)) {
    DEBUG_BEGIN("NM_Linear_solver__finalize(NumericsMatrix* A)\n");
    assert(A->size0 == A->size1);

    switch (A->storageType) {
      case NM_DENSE: {
        assert(A->dense);

        numerics_printf_verbose(2, "NM_Linear_solver__finalize. ");

        /* Do not know waht to do in that case for the moment */
        break;
      }

      case NM_SPARSE_BLOCK: /* sparse block -> triplet -> csc */
      case NM_SPARSE: {
        NSM_linear_solver_params* p = NSM_linearSolverParams(A);
        // p= NSM_linearSolverParams_free(p);
        if (p->solver_free_hook) {
          (*p->solver_free_hook)(p);
          p->solver_free_hook = NULL;
        }
        /*       switch (p->LDLT_solver) */
        /*       { */
        /*       case NSM_CSPARSE: */
        /*       { */
        /*         numerics_printf_verbose(2,"NM_Linear_solver__finalize. using SuiteSparse"
         * );
         */
        /* 	/\* Do not know waht to do in that case for the moment *\/ */
        /*         break; */
        /*       } */
        /* #ifdef WITH_MA57 */
        /*       case NSM_HSL: */
        /*       { */
        /*         LBL_Data * lbl = (LBL_Data *)p->linear_solver_data;	 */
        /*         // Solve. */

        /* 	LBL_Finalize(lbl); // MA57 is able to accept multiple rhs but the C wrapper lbl
         * not. */
        /* 	p->linear_solver_data=NULL; */
        /*         break; */
        /*       } */
        /* #endif */
        /* #ifdef WITH_MUMPS */
        /*       case NSM_MUMPS: */
        /*       { */
        /*         if(verbose >= 2) */
        /*         { */
        /*           printf("NM_LDLT_solve: using MUMPS\n"); */
        /*         } */

        /*         assert (NM_MUMPS_id(A)->job); /\* this means that least a */
        /*                                        * factorization has already been */
        /*                                        * done *\/ */

        /*         DMUMPS_STRUC_C* mumps_id = NM_MUMPS_id(A); */

        /*         NM_MUMPS(A, -2); /\* Finalize *\/ */
        /*         info = mumps_id->info[0]; */

        /*         /\* MUMPS can return info codes with negative value *\/ */
        /*         if(info) */
        /*         { */
        /*           if(verbose > 0) */
        /*           { */
        /*             fprintf(stderr,"NM_Linear_solver__finalize: MUMPS fails : info(1)=%d,
         * info(2)=%d\n", info, mumps_id->info[1]); */
        /*           } */
        /*         } */
        /*         break; */
        /*       } */
        /* #endif /\* WITH_MUMPS *\/ */
        /*       default: */
        /*       { */
        /*         fprintf(stderr, "NM_Linear_solver__finalize: unknown sparse linearsolver
         * %d\n", p->LDLT_solver); */
        /*         exit(EXIT_FAILURE); */
        /*       } */
        /*       break; */
        /*       } */
        break;
      }
      default:
        return numerics_error("NM_Linear_solver_finalize", "unknown storageType %d",
                              A->storageType);
    }

    /* WARNING: cs returns 0 (false) for failed and 1 (true) for ok
       CHECK_RETURN is ok for cs, but not for MUMPS and others */
    /* some time we cannot find a solution to a linear system, and its fine, for
     * instance with the minFBLSA. Therefore, we should not check here for
     * problems, but the calling function has to check the return code.*/
    //  CHECK_RETURN(info);
    DEBUG_END("NM_Linear_solver__finalizeNumericsMatrix* A)\n");
  }
  NM_version_sync(A);
  return info;
}

double NM_norm_1(NumericsMatrix* A) {
  if (!A) {
    fprintf(stderr, "NM_norm_1: A is NULL\n");
    return NAN;
  }

  switch (A->storageType) {
    case NM_DENSE: {
      assert(A->storageType == NM_DENSE);

      return cs_norm(NM_csc(A));
    }
    case NM_SPARSE_BLOCK: {
      assert(A->storageType == NM_SPARSE_BLOCK);

      return cs_norm(NM_csc(A));
    }
    case NM_SPARSE: {
      assert(A->storageType == NM_SPARSE);

      return cs_norm(NM_csc(A));
    }
    default: {
      assert(0 && "NM_norm unknown storageType");
    }
  }
  return NAN;
}

double NM_norm_inf(NumericsMatrix* A) {
  if (!A) {
    fprintf(stderr, "NM_norm_inf: A is NULL\n");
    return NAN;
  }
  CSparseMatrix* Acsct = cs_transpose(NM_csc(A), 1);
  double norm = cs_norm(Acsct);
  assert(norm >= 0);
  cs_spfree(Acsct);
  return norm;
}

int NM_is_symmetric(NumericsMatrix* A) {
  CHECK_NULL(A);

  NumericsMatrix* Atrans = NM_transpose(A);
  NumericsMatrix* AplusATrans = NM_add(1 / 2.0, A, -1 / 2.0, Atrans);
  double norm_inf = NM_norm_inf(AplusATrans);

  numerics_printf_verbose(2, "NM_is_symmetric : norm_inf : %12.3e\n", norm_inf);

  NM_free(Atrans);
  NM_free(AplusATrans);

  if (norm_inf <= DBL_EPSILON * 10) {
    return 1;
  }

  return 0;
}

double NM_symmetry_discrepancy(NumericsMatrix* A) {
  int n = A->size0;
  int m = A->size1;

  double d = 0.0;
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < m; j++) {
      d = fmax(d, fabs(NM_get_value(A, i, j) - NM_get_value(A, j, i)));
    }
  }
  return d;
}

double NM_iterated_power_method(NumericsMatrix* A, double tol, int itermax) {
  int n = A->size0;
  int m = A->size1;
  DEBUG_EXPR(FILE* foutput = fopen("toto.py", "w"); NM_write_in_file_python(A, foutput);
             fclose(foutput););

  double eig = 0.0, eig_old = 2 * tol;

  double* q = NV_alloc(n);
  double* z = NV_alloc(n);

  double* x1 = NV_alloc(n);
  double* z2 = NV_alloc(n);

  double* q2 = NV_alloc(n);

  srand((unsigned int)time(NULL));
  for (int i = 0; i < n; i++) {
    q[i] = (rand() / (double)RAND_MAX);
    DEBUG_PRINTF("q[%i] = %e \t", i, q[i]);
  }

  NV_copy(n, q, q2);

  double norm = NV_nrm2(n, q);
  NV_scal(m, 1.0 / norm, q);
  DEBUG_PRINT("\n");

  NM_gemv(1, A, q, 0.0, z);

  int k = 0;

  double criteria = 1.0;

  while ((criteria > tol) && k < itermax) {
    norm = NV_nrm2(n, z);
    NV_scal(m, 1.0 / norm, z);
    NV_copy(n, z, q);

    NM_gemv(1.0, A, q, 0.0, z);

    eig_old = eig;
    eig = NV_dot(n, q, z);

    NV_copy(n, q, x1);
    NM_tgemv(1.0, A, q2, 0.0, z2);
    double norm2 = NV_nrm2(n, z2);
    NV_scal(m, 1.0 / norm2, z2);
    NV_copy(n, z2, q2);

    double costheta = fabs(NV_dot(n, q2, x1));
    if (costheta <= 5e-02) {
      numerics_printf("NM_iterated_power_method. failed Multiple eigenvalue\n");
      break;
    }
    /*numerics_printf_verbose(1,"eig[%i] = %32.24e \t error = %e, costheta = %e \n",k, eig,
     * fabs(eig-eig_old)/eig_old, costheta );*/
    k++;
    if (fabs(eig_old) > DBL_EPSILON)
      criteria = fabs((eig - eig_old) / eig_old);
    else
      criteria = fabs((eig - eig_old));
  }

  free(q);
  free(z);
  free(x1);
  free(z2);
  free(q2);

  return eig;
}

int NM_max_by_columns(NumericsMatrix* A, double* max) {
  CHECK_NULL(A);
  CHECK_NULL(max);

  switch (A->storageType) {
    case NM_DENSE:
    case NM_SPARSE_BLOCK:
    case NM_SPARSE: {
      return CSparseMatrix_max_by_columns(NM_csc(A), max);
    }
    default: {
      assert(0 && "NM_max_by_columns unknown storageType");
    }
  }
  return 0;
}
int NM_max_by_rows(NumericsMatrix* A, double* max) {
  CHECK_NULL(A);
  CHECK_NULL(max);

  CSparseMatrix* Acsct = cs_transpose(NM_csc(A), 1);
  int info = CSparseMatrix_max_by_columns(Acsct, max);
  cs_spfree(Acsct);
  return info;
}
int NM_max_abs_by_columns(NumericsMatrix* A, double* max) {
  CHECK_NULL(A);
  CHECK_NULL(max);

  switch (A->storageType) {
    case NM_DENSE:
    case NM_SPARSE_BLOCK:
    case NM_SPARSE: {
      return CSparseMatrix_max_abs_by_columns(NM_csc(A), max);
    }
    default: {
      assert(0 && "NM_max_abs_by_columns unknown storageType");
    }
  }
  return 0;
}
int NM_max_abs_by_rows(NumericsMatrix* A, double* max) {
  CHECK_NULL(A);
  CHECK_NULL(max);

  CSparseMatrix* Acsct = cs_transpose(NM_csc(A), 1);
  int info = CSparseMatrix_max_abs_by_columns(Acsct, max);
  cs_spfree(Acsct);
  return info;
}

BalancingMatrices* NM_BalancingMatrices_new(NumericsMatrix* A) {
  BalancingMatrices* B = (BalancingMatrices*)malloc(sizeof(BalancingMatrices));
  B->size0 = A->size0;
  B->size1 = A->size1;
  B->D1 = NM_eye(B->size0);
  B->D2 = NM_eye(B->size1);
  B->A = NM_copy(A);
  return B;
}

BalancingMatrices* NM_BalancingMatrices_free(BalancingMatrices* B) {
  if (B->D1) NM_free(B->D1);
  if (B->D2) NM_free(B->D2);
  if (B->A) NM_free(B->A);
  free(B);
  return NULL;
}

int NM_compute_balancing_matrices(NumericsMatrix* A, double tol, int itermax,
                                  BalancingMatrices* B) {
  NumericsMatrix* D1_k = B->D1;
  NumericsMatrix* D2_k = B->D2;

  double* D1_k_x = D1_k->sparse->triplet->x;
  double* D2_k_x = D2_k->sparse->triplet->x;

  int size0 = B->size0;
  int size1 = B->size1;

  NumericsMatrix* D_R = NM_eye(size0);
  NumericsMatrix* D_C = NM_eye(size1);

  double* D_C_x = D_C->sparse->triplet->x;
  double* D_R_x = D_R->sparse->triplet->x;

  double* tmp = NV_alloc(size0 * size1);

  NumericsMatrix* D1_tmp = NM_eye(size0);
  NumericsMatrix* D2_tmp = NM_eye(size1);

  NumericsMatrix* A_k = B->A;
  NumericsMatrix* A_tmp = NM_copy(A);

  double error = tol + 1.0;
  int k = 0;
  NM_max_abs_by_columns(A_k, D_C_x);
  NM_max_abs_by_rows(A_k, D_R_x);

  while ((error > tol) && (k < itermax)) {
    numerics_printf_verbose(2, "NM_compute_balancing_matrices iteration : %i ", k);

    NM_clearCSC(D_C);
    NM_clearCSC(D_R);

    /* inverse balancing matrices */
    for (int i = 0; i < size0; i++) {
      D_R_x[i] = 1.0 / sqrt(D_R_x[i]);
    }
    for (int i = 0; i < size1; i++) {
      D_C_x[i] = 1.0 / sqrt(D_C_x[i]);
    }

    /* Update balancing matrix */
    /* NM_gemm(1.0, D1_k, D_R, 0.0, D1_tmp); */
    /* NM_copy(D1_tmp, D1_k); */

    /* NM_gemm(1.0, D2_k, D_C, 0.0, D2_tmp); */
    /* NM_copy(D2_tmp, D2_k); */

    for (int i = 0; i < size0; i++) {
      D1_k_x[i] = D1_k_x[i] * D_R_x[i];
    }
    for (int i = 0; i < size1; i++) {
      D2_k_x[i] = D2_k_x[i] * D_C_x[i];
    }

    /* NM_display(D1_k); */
    /* DEBUG_PRINTF("D1_k ");NV_display(NM_triplet(D1_k)->x, size); */
    /* DEBUG_PRINTF("D2_k ");NV_display(NM_triplet(D2_k)->x, size); */
    /* printf("\n\n\n\n"); */

    /* Compute new balanced matrix */
    CHECK_RETURN(NM_gemm(1.0, A_k, D_C, 0.0, A_tmp) == NUMERICS_OK);

    CHECK_RETURN(NM_gemm(1.0, D_R, A_tmp, 0.0, A_k) == NUMERICS_OK);

    /* printf("D1_k ");NV_display(NM_triplet(D1_k)->x, size0); */
    /* printf("D2_k ");NV_display(NM_triplet(D2_k)->x, size1); */

    /* DEBUG_PRINTF("inv D_R ");NV_display(D_R_x, size); */
    /* DEBUG_PRINTF("inv D_C ");NV_display(D_C_x, size); */
    /* Compute error */

    NM_max_abs_by_rows(A_k, D_R_x);
    NM_max_abs_by_columns(A_k, D_C_x);
    /* printf("D_R ");NV_display(D_R_x, size0);  */
    /* printf("D_C ");NV_display(D_C_x, size1); */

    for (int i = 0; i < size0; i++) {
      tmp[i] = (1.0 - D_R_x[i]);
    }
    error = fabs(NV_max(tmp, size0));

    for (int i = 0; i < size1; i++) {
      tmp[i] = (1.0 - D_C_x[i]);
    }
    error += fabs(NV_max(tmp, size1));

    // error = fabs(1.0-NV_max(D_C_x,size)) +
    //   fabs(1.0-NV_max(D_R_x,size));

    numerics_printf_verbose(2, "NM_compute_balancing_matrices error =%e", error);
    /* printf("D_R ");NV_display(D_R_x, size); */
    /* printf("D_C ");NV_display(D_C_x, size); */
    /* printf("\n\n\n\n"); */

    k = k + 1;
  }
  /* NM_clearCSC(D1_k); */
  /* NM_clearCSC(D2_k); */

  numerics_printf_verbose(1, "NM_compute_balancing_matrices final error =%e\n", error);
  free(tmp);
  NM_free(D_R);
  NM_free(D_C);
  NM_free(D1_tmp);
  NM_free(D2_tmp);
  NM_free(A_tmp);

  if (error > tol) {
    return 0;
  } else
    return 1;
}

#ifdef WITH_OPENSSL
void NM_compute_values_sha1(NumericsMatrix* A, unsigned char* digest) {
  switch (A->storageType) {
      /* ! A->dense fortran layout != A->sparse->triplet->x C layout */
    case NM_DENSE:
    case NM_SPARSE_BLOCK: {
      /* so triplet will be updated */
      NM_clearTriplet(A);
    }
    case NM_SPARSE: {
      SHA1((char*)NM_triplet(A)->x, NM_triplet(A)->nz * sizeof(double), digest);
      break;
    }
    default: {
      numerics_error("NM_compute_values_sha1", "Unsupported matrix type %d in %s",
                     A->storageType);
      return;
    }
  }
}

unsigned char* NM_values_sha1(NumericsMatrix* A) { return NM_internalData(A)->values_sha1; }

void NM_set_values_sha1(NumericsMatrix* A) {
  NM_compute_values_sha1(A, NM_values_sha1(A));
  NM_internalData(A)->values_sha1_count += 1;
}

void NM_clear_values_sha1(NumericsMatrix* A) { NM_internalData(A)->values_sha1_count = 0; }

bool NM_check_values_sha1(NumericsMatrix* A) {
  char current_digest[SHA_DIGEST_LENGTH];
  char* digest = NM_values_sha1(A);

  NM_compute_values_sha1(A, current_digest);

  if (memcmp(digest, current_digest, SHA_DIGEST_LENGTH) == 0) {
    return true;
  } else {
    return false;
  }
}

bool NM_equal_values_sha1(NumericsMatrix* A, NumericsMatrix* B) {
  if (memcmp(NM_values_sha1(A), NM_values_sha1(B), SHA_DIGEST_LENGTH) == 0) {
    return true;
  } else {
    return false;
  }
}

#endif

NumericsMatrix* NM_clear_zero(NumericsMatrix* A, const double tol) {
  /* Currently, this routine is only useful for type NM_SPARSE */
  NumericsMatrix* B = NM_create(NM_SPARSE, A->size0, A->size1);
  size_t B_nzmax = NM_nnz(A);
  NM_triplet_alloc(B, (CS_INT)B_nzmax);
  B->sparse->origin = NSM_TRIPLET;

  switch (B->storageType) {
    case NM_SPARSE: {
      CSparseMatrix* A_csc = NM_csc(A);

      CS_INT n, *Ap, *Ai;
      double* Ax;
      n = A_csc->n;
      Ap = A_csc->p;
      Ai = A_csc->i;
      Ax = A_csc->x;
      for (int j = 0; j < n; j++) {
        for (CS_INT p = Ap[j]; p < Ap[j + 1]; p++) {
          if (fabs(Ax[p]) >= tol) {
            cs_entry(NM_triplet(B), Ai[p], j, Ax[p]);
          }
        }
      }
      break;
    }

    default: {
      assert(0 && "NM_clear_zero supports only NM_SPARSE, or unknown storageType");
    }
  }

  return B;
}

int compareTriplets(const void* a, const void* b) {
  return ((struct Triplet*)a)->row_index - ((struct Triplet*)b)->row_index;
}

void sortTriplets(struct Triplet* triplets, size_t num_triplets) {
  qsort(triplets, num_triplets, sizeof(struct Triplet), compareTriplets);
}

// This function is to delete 3*n columns of matrix H related to an array of cones which
// needs to be deleted The 1st cone is 0 Not allocation and H should be stored as in CSC type
// after deletion
void NM_clear_cone_matrix_H(NumericsMatrix* H, int n_cones_to_clear, int* cones_to_clear) {
  // #include "CSparseMatrix.h"
  switch (H->storageType) {
    case NM_SPARSE: {
      assert(H->sparse);
      if (H->sparse->origin == NSM_CSC) {
        NM_triplet(H);
        H->sparse->origin = NSM_TRIPLET;
        NM_clearCSC(H);
      }

      if (H->sparse->origin == NSM_TRIPLET) {
        CSparseMatrix* H_triplet = H->sparse->triplet;
        int first = 0, last = (int)(H_triplet->nz - 1), stop = 0;
        cs_long_t *rows = H_triplet->i, *cols = H_triplet->p, target = -1;
        double* val = H_triplet->x;
        for (int i = 0; i < n_cones_to_clear; i++) {
          // printf("\nNM_clear_cone_matrix_H: cones_to_clear[%d] =
          // %d\n",i,cones_to_clear[i]);
          target = (cs_long_t)cones_to_clear[i] * 3;
          if (target > H_triplet->m) {
            n_cones_to_clear--;
            continue;
          }

          first = 0;
          stop = 0;
          while (first <= last && target < H_triplet->m && !stop) {
            if (rows[last] == target || rows[last] == target + 1 ||
                rows[last] == target + 2)  // Last row is to be deleted
            {
              last--;
            } else {
              for (int j = first; j < last; j++) {
                if (rows[j] == target || rows[j] == target + 1 ||
                    rows[j] == target + 2)  // Search is done
                {
                  // Swap this value with the last one
                  rows[j] = rows[last];
                  cols[j] = cols[last];
                  val[j] = val[last];
                  last--;
                  first = j + 1;
                  break;
                }
                if (j == last - 1) stop = 1;
              }
            }
          }
        }
        // Update nz of H
        H_triplet->nz = last + 1;

        // Reduce size of H
        H_triplet->m -= (CS_INT)(3 * n_cones_to_clear);

        // Sort row_index
        struct Triplet* triplets = malloc((size_t)H_triplet->nz * sizeof(struct Triplet));
        for (int k = 0; k < H_triplet->nz; k++) {
          triplets[k].row_index = (int)rows[k];
          triplets[k].col_index = (int)cols[k];
          triplets[k].value = val[k];
        }
        sortTriplets(triplets, (size_t)H_triplet->nz);

        for (int k = 0; k < H_triplet->nz; k++) {
          rows[k] = triplets[k].row_index;
          cols[k] = triplets[k].col_index;
          val[k] = triplets[k].value;
        }

        for (int i = 0; i < n_cones_to_clear; i++) {
          target = (CS_INT)(cones_to_clear[i] - i) * 3;
          if (target > H_triplet->m) continue;

          for (int j = 0; j <= last; j++) {
            if (rows[j] >= target) {
              rows[j] -= 3;
            }
          }
        }

        NM_csc(H);
        H->sparse->origin = NSM_CSC;
        H->size0 -= 3 * n_cones_to_clear;
      } else
        assert(0 &&
               "NM_clear_cone_matrix_H supports only NSM_TRIPLET and NSM_CSC, or unknown "
               "origin");

      break;
    }

    default: {
      assert(0 && "NM_clear_cone_matrix_H supports only NM_SPARSE, or unknown storageType");
    }
  }
}

struct HashSet* createHashSet(int capacity) {
  struct HashSet* set = (struct HashSet*)malloc(sizeof(struct HashSet));
  set->capacity = capacity;
  set->allElements = (int*)malloc((size_t)capacity * sizeof(int));
  for (int i = 0; i < capacity; i++) set->allElements[i] = -1;
  return set;
}

void addToHashSet(struct HashSet* set, int element, int index) {
  if (element < set->capacity) set->allElements[element] = index;
}

bool isInHashSet(struct HashSet* set, int element) {
  return element < set->capacity && set->allElements[element] >= 0;
}

void freeHashSet(struct HashSet* set) {
  free(set->allElements);
  free(set);
}

NumericsMatrix* NM_extract(NumericsMatrix* A, int n_rows, int* target_rows, int n_cols,
                           int* target_cols) {
  NumericsMatrix* Ac = NULL;
  switch (A->storageType) {
    case NM_SPARSE: {
      // Get triplet of A
      assert(A->sparse);
      NM_triplet(A);
      if (A->sparse->origin == NSM_CSC) NM_clearCSC(A);
      if (A->sparse->origin == NSM_CSR) NM_clearCSR(A);
      A->sparse->origin = NSM_TRIPLET;

      // Create HashSet for target
      struct HashSet* target_rows_HS = createHashSet((int)A->sparse->triplet->m);
      struct HashSet* target_cols_HS = createHashSet((int)A->sparse->triplet->n);
      for (int i = 0; i < n_rows; i++) addToHashSet(target_rows_HS, target_rows[i], i);
      for (int i = 0; i < n_cols; i++) addToHashSet(target_cols_HS, target_cols[i], i);

      // Create compressed matrix
      Ac = NM_create(NM_SPARSE, n_rows, n_cols);

      CSparseMatrix* A_triplet = A->sparse->triplet;
      CS_INT A_nz = A_triplet->nz, Ac_nz = 0;
      CSparseMatrix* Ac_triplet = cs_spalloc(n_rows, n_cols, A_nz, 1, 1);

      cs_long_t *A_rows = A_triplet->i, *A_cols = A_triplet->p;
      cs_long_t *Ac_rows = Ac_triplet->i, *Ac_cols = Ac_triplet->p;
      double* A_vals = A_triplet->x;
      double* Ac_vals = Ac_triplet->x;

      int index = 0;
      cs_long_t min_row = 100000, min_col = 100000;
      for (int i = 0; i < A_nz; i++) {
        if (isInHashSet(target_rows_HS, (int)A_rows[i]) &&
            isInHashSet(target_cols_HS, (int)A_cols[i])) {
          Ac_rows[index] = target_rows_HS->allElements[A_rows[i]];
          Ac_cols[index] = target_cols_HS->allElements[A_cols[i]];
          Ac_vals[index++] = A_vals[i];

          if (min_row > A_rows[i]) min_row = A_rows[i];
          if (min_col > A_cols[i]) min_col = A_cols[i];
          // printf("min_row = %lld, min_col = %lld\n", min_row, min_col);
        }
      }

      freeHashSet(target_rows_HS);
      freeHashSet(target_cols_HS);

      Ac_nz = index;
      if (Ac_nz == 0) return NULL;

      // printf("\nmin_row = %lld, min_col = %lld\n\n", min_row, min_col);

      // for (int i=0; i<Ac_nz; i++)
      // {
      //   // printf("\nAc_rows = %lld, min_col = %lld\n\n", min_row, min_col);
      //   Ac_rows[i] -= min_row;
      //   Ac_cols[i] -= min_col;
      // }

      // printf("Ac_rows ="); for (int i=0; i<Ac_nz; i++) printf(" %lld", Ac_rows[i]);
      // printf("\n\nAc_cols ="); for (int i=0; i<Ac_nz; i++) printf(" %lld", Ac_cols[i]);
      // // Create compressed matrix
      // CSparseMatrix *A_triplet = A->sparse->triplet;
      // cs_long_t *A_rows = A_triplet->i, *A_cols = A_triplet->p;
      // double *A_vals = A_triplet->x;
      // CS_INT A_nz = A_triplet->nz, Ac_nz = 0;
      // int out_of_size = 0;

      // Ac = NM_create(NM_SPARSE, n_rows, n_cols);
      // // printf("\nn_rows = %d, n_cols = %d, M_nz = %lld\nMc_nz =", n_rows, n_cols, A_nz);
      // // Count the number of non-zero elements in the target rows and columns
      // for (int i=0; i<n_rows; i++)
      //   for (int j=0; j<n_cols; j++)
      //     for (int k=0; k<A_nz; k++)
      //     {
      //       if (A_rows[k] == target_rows[i] && A_cols[k] == target_cols[j])
      //       {
      //         Ac_nz++;
      //         printf(" %lld", Ac_nz);
      //       }
      //     }

      // // printf("\nMc_nz all = %lld\n", Ac_nz);

      // if (Ac_nz == 0) return NULL;

      // // Create the compressed matrix
      // CSparseMatrix *Ac_triplet = cs_spalloc(n_rows, n_cols, Ac_nz, 1, 1);
      // cs_long_t *Ac_rows = Ac_triplet->i, *Ac_cols = Ac_triplet->p;
      // double *Ac_vals = Ac_triplet->x;
      // int index = 0;

      // for (int i=0; i<n_rows; i++)
      //   for (int j=0; j<n_cols; j++)
      //     for (int k=0; k<A_nz; k++)
      //       if (A_rows[k] == target_rows[i] && A_cols[k] == target_cols[j])
      //       {
      //         Ac_rows[index] = i;
      //         Ac_cols[index] = j;
      //         Ac_vals[index++] = A_vals[k];
      //       }

      Ac->sparse->triplet = Ac_triplet;
      Ac->sparse->origin = NSM_TRIPLET;
      Ac->sparse->triplet->nz = Ac_nz;
      break;
    }

    default: {
      assert(0 && "NM_extract supports only NM_SPARSE, or unknown storageType");
    }
  }

  if (Ac) {
    NM_csc(Ac);
    Ac->sparse->origin = NSM_CSC;
  }
  return Ac;
}
struct Graph* NM_create_adjacency_graph(NumericsMatrix* A) {
  struct Graph* graph = NULL;

  switch (A->storageType) {
    case NM_SPARSE: {
      CSparseMatrix* T = NM_triplet(A);
      CS_INT nb_row = T->m;
      CS_INT nb_col = T->n;
      CS_INT* Ti = T->i;
      CS_INT* Tp = T->p;

      int n_vertices = (int)max(nb_row, nb_col);
      graph = create_graph(n_vertices);

      for (CS_INT indx = 0; indx < T->nz; ++indx) {
        add_edge(graph, (int)Ti[indx], (int)Tp[indx]);
      }
      /* printGraph(graph); */
      break;
    }
    default: {
      assert(0 && "NM_create_adjacency_graph only NM_SPARSE, or unknown storageType");
    }
  }
  return graph;
}

struct connectedcomponent_node* NM_compute_connectedcomponents(NumericsMatrix* A) {
  struct connectedcomponent_node* connectedcomponents = NULL;

  switch (A->storageType) {
    case NM_SPARSE: {
      struct Graph* graph = NM_create_adjacency_graph(A);
      connectedcomponents = compute_connectedcomponents(graph);
      /* print_connectedcomponents(connectedcomponents); */
      free_graph(graph);
      break;
    }
    default: {
      assert(0 && "NM_compute_connectedcomponents only NM_SPARSE, or unknown storageType");
    }
  }
  return connectedcomponents;
}

int NM_is_small_diagonal_block_matrix(NumericsMatrix* A, size_t max_block,
                                      size_t* block_number, size_t** blocksizes) {
  if (!A || A->storageType != NM_SPARSE) return 0;
  const CSparseMatrix* Ac = NM_csc(A);
  if (!Ac) return 0;
  const CS_INT n = Ac->n;
  size_t nb = 0;
  size_t* sizes = (size_t*)malloc((size_t)(n > 0 ? n : 1) * sizeof(size_t));
  CS_INT start = 0, end = 0;
  for (CS_INT j = 0; j < n; j++) {
    if (j > end) end = j;
    for (CS_INT p = Ac->p[j]; p < Ac->p[j + 1]; p++) {
      const CS_INT i = Ac->i[p];
      if (i < start) { /* coupling with a previous block */
        free(sizes);
        return 0;
      }
      if (i > end) end = i;
    }
    if ((size_t)(end - start + 1) > max_block) {
      free(sizes);
      return 0;
    }
    if (j == end) { /* block [start, end] closed */
      sizes[nb++] = (size_t)(end - start + 1);
      start = end = j + 1;
    }
  }
  *block_number = nb;
  *blocksizes = sizes;
  return 1;
}

int NM_is_diagonal_block_matrix(NumericsMatrix* A, size_t* block_number, size_t** blocksizes) {
  CHECK_NULL(A);
  struct connectedcomponent_node* connectedcomponents = NM_compute_connectedcomponents(A);
  size_t n_component = len_connectedcomponents(connectedcomponents);

  int is_diagonal_block_matrix = 1;

  *block_number = 0;
  *blocksizes = (size_t*)malloc(n_component * sizeof(size_t));
  /* first index of each component: the components are not found in the order of their
   * indices, and the block sizes must be listed in that order */
  size_t* first = (size_t*)malloc(n_component * sizeof(size_t));

  struct connectedcomponent_node* temp = connectedcomponents;
  while (temp != NULL) {
    struct node* connectedcomponent = temp->connectedcomponent;
    size_t len = len_connectedcomponent(connectedcomponent);
    int* indices = NA_alloc(len);

    struct node* temp1 = connectedcomponent;
    int i = 0;
    while (temp1 != NULL) {
      indices[i] = temp1->vertex;
      temp1 = temp1->next;
      i++;
    }
    NA_sort_bubble(indices, (int)len);

    for (size_t k = 1; k < len; k++) {
      if (indices[k] != indices[k - 1] + 1) {
        is_diagonal_block_matrix = 0;
        break;
      }
    }
    if (is_diagonal_block_matrix) {
      first[*block_number] = (size_t)indices[0];
      (*blocksizes)[*block_number] = len;
      (*block_number)++;
    }
    free(indices);
    if (is_diagonal_block_matrix == 0) break;
    temp = temp->next;
  }

  if (is_diagonal_block_matrix) {
    /* sort the blocks by first index (insertion sort) */
    for (size_t k = 1; k < *block_number; k++) {
      size_t f = first[k], l = (*blocksizes)[k], j = k;
      for (; j > 0 && first[j - 1] > f; j--) {
        first[j] = first[j - 1];
        (*blocksizes)[j] = (*blocksizes)[j - 1];
      }
      first[j] = f;
      (*blocksizes)[j] = l;
    }
  } else {
    free(*blocksizes);
    *blocksizes = NULL;
    *block_number = 0;
  }
  free(first);

  connectedcomponents = free_connectedcomponents(connectedcomponents);

  return is_diagonal_block_matrix;
}
int NM_reset_version(NumericsMatrix* M, NM_types id) {
  switch (id) {
    case NM_DENSE: {
      NDV_reset(&(M->version));
      break;
    }
    case NM_SPARSE_BLOCK: {
      if (M->sparse_block) NDV_reset(&(M->sparse_block->version));
      break;
    }
    case NM_SPARSE: {
      if (M->sparse) {
        NSM_reset_versions(M->sparse);
      }
      break;
    }
    default:
      return numerics_error("NM_reset_version", "unknown id");
  }
  return 0;
}

void NM_reset_versions(NumericsMatrix* M) {
  NM_reset_version(M, NM_DENSE);
  NM_reset_version(M, NM_SPARSE_BLOCK);
  NM_reset_version(M, NM_SPARSE);
}

int NM_pcg_jacobi(NumericsMatrix* A, const double* b, double* x, double tol, int max_iter,
                  int* iter) {
  if (iter) *iter = 0;
  const int n = A->size0;
  double* w = NV_alloc(4 * (size_t)n);
  if (!w) return -1;
  double* dinv = w;
  double* r = w + n;
  double* p = w + 2 * n;
  double* Ap = w + 3 * n;
  if (A->storageType == NM_SPARSE && NM_csc(A)) {
    const CSparseMatrix* C = NM_csc(A);
    for (int i = 0; i < n; i++) dinv[i] = 0.0;
    for (CS_INT j = 0; j < C->n; j++)
      for (CS_INT k = C->p[j]; k < C->p[j + 1]; k++)
        if (C->i[k] == j) dinv[j] += C->x[k];
  } else
    for (int i = 0; i < n; i++) dinv[i] = NM_get_value(A, i, i);
  for (int i = 0; i < n; i++) {
    if (!(dinv[i] > 0.0)) {
      free(w);
      return -1;
    }
    dinv[i] = 1.0 / dinv[i];
  }
  const double nb = cblas_dnrm2(n, b, 1);
  double rz = 0.0;
  for (int i = 0; i < n; i++) {
    x[i] = 0.0;
    r[i] = b[i];
    p[i] = dinv[i] * r[i];
    rz += r[i] * p[i];
  }
  int info = (nb > 0.0) ? 1 : 0;
  for (int it = 0; it < max_iter && info == 1; it++) {
    NM_gemv(1.0, A, p, 0.0, Ap);
    const double pAp = cblas_ddot(n, p, 1, Ap, 1);
    if (!(pAp > 0.0)) {
      info = -1;
      break;
    }
    const double alpha = rz / pAp;
    cblas_daxpy(n, alpha, p, 1, x, 1);
    cblas_daxpy(n, -alpha, Ap, 1, r, 1);
    if (iter) *iter = it + 1;
    if (cblas_dnrm2(n, r, 1) <= tol * nb) {
      info = 0;
      break;
    }
    double rz_new = 0.0;
    for (int i = 0; i < n; i++) rz_new += r[i] * dinv[i] * r[i];
    const double beta = rz_new / rz;
    rz = rz_new;
    for (int i = 0; i < n; i++) p[i] = dinv[i] * r[i] + beta * p[i];
  }
  free(w);
  return info;
}
