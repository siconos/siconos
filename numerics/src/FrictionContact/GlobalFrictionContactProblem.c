// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "GlobalFrictionContactProblem.h"

#include <assert.h>  // for assert
#include <errno.h>   // for errno
#include <float.h>   // for DBL_EPSILON
#include <math.h>    // for sqrt, fmin
#include <stdlib.h>  // for free, malloc, exit, EXIT_FAILURE
#include <string.h>  // for memcpy

#include "FrictionContactProblem.h"
#include "NumericsMatrix.h"            // for NumericsMatrix, NM_display, NM_clear
#include "NumericsSparseMatrix.h"      // for NumericsMatrix, NM_display, NM_clear
#include "SiconosBlas.h"               // for cblas_dscal, cblas_dcopy
#include "SparseBlockMatrix.h"         // for SBM_gemv, SBM_free
#include "fc3d_compute_rho.h"          // for compute_rho_split_spectral_norm
#include "fc3d_local_problem_tools.h"  // for fc3d_local_problem_allocate
#include "io_tools.h"
#include "natural_map_error.h"  // for NATURAL_MAP_ERROR_RHO
#include "numerics_errors.h"
#include "numerics_verbose.h"  // for check_io
#include "safe_casts.h"
#include "sanitizer.h"  // for cblas_dcopy_msan
#include "siconos_debug.h"
#if defined(WITH_FCLIB)
#include "fclib_interface.h"
#endif

// #define OUTPUT_DEBUG 1
#ifdef OUTPUT_DEBUG
#include "NumericsVector.h"
#endif

GlobalFrictionContactProblem* globalFrictionContactProblem_new(void) {
  GlobalFrictionContactProblem* problem = malloc(sizeof(GlobalFrictionContactProblem));
  problem->M = NULL;
  problem->H = NULL;
  problem->q = NULL;
  problem->b = NULL;
  problem->mu = NULL;
  problem->M_inverse = NULL;
  problem->env = NULL;
  problem->name = NULL;
  problem->numberOfContacts = 0;
  problem->dimension = 0;
  return problem;
}

int globalFrictionContactProblem_printInFile(GlobalFrictionContactProblem* problem,
                                             FILE* file) {
  if (!problem) {
    CHECK_ARG(0, "Numerics, GlobalFrictionContactProblem printInFile failed, NULL input.\n");
  }
  int i;

  int d = problem->dimension;
  fprintf(file, "%d\n", d);
  int nc = problem->numberOfContacts;
  fprintf(file, "%d\n", nc);
  {
    int nm_info = NM_write_in_file(problem->M, file);
    if (nm_info != NUMERICS_OK) return nm_info;
  }
  {
    int nm_info = NM_write_in_file(problem->H, file);
    if (nm_info != NUMERICS_OK) return nm_info;
  }
  for (i = 0; i < problem->M->size1; i++) {
    fprintf(file, "%32.24e ", problem->q[i]);
  }
  fprintf(file, "\n");
  for (i = 0; i < problem->H->size1; i++) {
    fprintf(file, "%32.24e ", problem->b[i]);
  }
  fprintf(file, "\n");
  for (i = 0; i < nc; i++) {
    fprintf(file, "%32.24e ", problem->mu[i]);
  }
  fprintf(file, "\n");
  return 0;
}

GlobalFrictionContactProblem* globalFrictionContact_newFromFile(FILE* file) {
  GlobalFrictionContactProblem* problem = globalFrictionContactProblem_new();
  size_t nc = 0, d = 0;
  int info = check_io(fscanf(file, "%zu\n", &d));
  problem->dimension = to_int(d);
  info = check_io(fscanf(file, "%zu\n", &nc));
  problem->numberOfContacts = to_int(nc);
  problem->M = NM_new_from_file(file);

  problem->H = NM_new_from_file(file);

  problem->q = (double*)malloc(to_size_t(problem->M->size1) * sizeof(double));
  for (int i = 0; i < problem->M->size1; ++i) {
    info = check_io(fscanf(file, "%lf ", &(problem->q[i])));
  }
  problem->b = (double*)malloc(to_size_t(problem->H->size1) * sizeof(double));
  for (int i = 0; i < problem->H->size1; ++i) {
    info = check_io(fscanf(file, "%lf ", &(problem->b[i])));
  }

  problem->mu = (double*)malloc(nc * sizeof(double));
  for (size_t i = 0; i < nc; ++i) {
    info = check_io(fscanf(file, "%lf ", &(problem->mu[i])));
  }

  if (!info) {
    problem = NULL;
  }
  return problem;
}

GlobalFrictionContactProblem* globalFrictionContact_new_from_filename(const char* filename) {
  GlobalFrictionContactProblem* problem = NULL;
  int is_hdf5 = check_hdf5_file(filename);
  if (is_hdf5) {
#if defined(WITH_FCLIB)
    problem = globalFrictionContact_fclib_read(filename);
#else
    numerics_error_log(
        "GlobalFrictionContactProblem",
        "Try to read an hdf5 file, while fclib interface is not active. Recompile "
        "Siconos with fclib.",
        filename);
#endif
  } else {
    FILE* file = fopen(filename, "r");
    if (!file) {
      numerics_error_log("GlobalFrictionContactProblem", "Can not open file ", filename);
      return NULL;
    }

    problem = globalFrictionContact_newFromFile(file);
    fclose(file);
  }
  return problem;
}

int globalFrictionContactProblem_printInFilename(GlobalFrictionContactProblem* problem,
                                                 const char* filename) {
  int info = 0;
  FILE* file = fopen(filename, "w");

  if (!file) {
    return errno;
  }

  info = globalFrictionContactProblem_printInFile(problem, file);

  fclose(file);
  return info;
}

void globalFrictionContactProblem_free(GlobalFrictionContactProblem* problem) {
  if (problem->M) {
    NM_clear(problem->M);
    free(problem->M);
  }
  problem->M = NULL;

  if (problem->H) {
    NM_clear(problem->H);
    free(problem->H);
  }
  problem->H = NULL;

  if (problem->mu) {
    free(problem->mu);
  }
  problem->mu = NULL;

  if (problem->q) {
    free(problem->q);
  }
  problem->q = NULL;

  if (problem->b) {
    free(problem->b);
  }
  problem->b = NULL;

  if (problem->M_inverse) {
    NM_clear(problem->M_inverse);
    free(problem->M_inverse);
  }
  problem->M_inverse = NULL;

  if (problem->env)
    assert(0 &&
           "globalFrictionContactProblem_free :: problem->env != NULL, don't know what to do");

  free(problem);
}

void globalFrictionContactProblem_display(GlobalFrictionContactProblem* problem) {
  assert(problem);
  int i, n = problem->dimension * problem->numberOfContacts;
  printf("GlobalFrictionContact Display :\n-------------\n");
  printf("dimension :%d \n", problem->dimension);
  printf("numberOfContacts:%d \n", problem->numberOfContacts);
  int m = problem->M->size0;
  if (problem->M) {
    printf("M matrix:\n");
    NM_display(problem->M);
  } else
    printf("No M matrix:\n");
  if (problem->H) {
    printf("H matrix:\n");
    NM_display(problem->H);
  } else
    printf("No H matrix:\n");

  if (problem->q) {
    printf("q vector:\n");
    for (i = 0; i < m; i++) printf("q[ %i ] = %12.8e\n", i, problem->q[i]);
  } else
    printf("No q vector:\n");

  if (problem->b) {
    printf("b vector:\n");
    for (i = 0; i < n; i++) printf("b[ %i ] = %12.8e\n", i, problem->b[i]);
  } else
    printf("No q vector:\n");

  if (problem->mu) {
    printf("mu vector:\n");
    for (i = 0; i < problem->numberOfContacts; i++)
      printf("mu[ %i ] = %12.8e\n", i, problem->mu[i]);
  } else
    printf("No mu vector:\n");
  if (problem->M_inverse) {
    printf("M inverse matrix:\n");
    NM_display(problem->M_inverse);
  } else
    printf("No M inverse matrix:\n");
}

GlobalFrictionContactProblem* globalFrictionContact_copy(
    GlobalFrictionContactProblem* problem) {
  if (!problem) return NULL;

  size_t nc = to_size_t(problem->numberOfContacts);
  size_t n = to_size_t(problem->M->size0);
  size_t m = to_size_t(problem->dimension) * nc;
  GlobalFrictionContactProblem* new = globalFrictionContactProblem_new();
  new->dimension = problem->dimension;
  new->numberOfContacts = problem->numberOfContacts;
  new->M = NM_copy(problem->M);
  new->H = NM_copy(problem->H);
  new->q = (double*)malloc(n * sizeof(double));
  memcpy(new->q, problem->q, n * sizeof(double));
  new->b = (double*)malloc(m * sizeof(double));
  memcpy(new->b, problem->b, m * sizeof(double));
  new->mu = (double*)malloc(nc * sizeof(double));
  memcpy(new->mu, problem->mu, nc * sizeof(double));
  if (problem->M_inverse) {
    new->M_inverse = NM_copy(problem->M_inverse);
  }
  if (problem->name) new->name = problem->name;
  new->env = NULL;
  return new;
}

int globalFrictionContact_computeGlobalVelocity(GlobalFrictionContactProblem* problem,
                                                double* reaction, double* globalVelocity) {
  int info = -1;

  size_t n = to_size_t(problem->M->size0);
  size_t m = to_size_t(problem->H->size1);

  /* globalVelocity <- problem->q */
  cblas_dcopy(to_blasint(n), problem->q, 1, globalVelocity, 1);

  // We add the reaction part only if the problem has contacts
  if (m > 0) {
    /* globalVelocity <-  H*reaction + globalVelocity*/
    NM_gemv(1.0, problem->H, reaction, 1.0, globalVelocity);
    DEBUG_EXPR(NM_vector_display(reaction, m));
  }

  /* Compute globalVelocity <- M^(-1) globalVelocity*/
  // info = NM_gesv_expert(problem->M, globalVelocity, NM_PRESERVE);
  if (problem->M_inverse) {
    double alpha = 1.0;
    double beta2 = 0.0;
    double* vtmp = (double*)calloc(n, sizeof(double));
    cblas_dcopy_msan(to_blasint(n), globalVelocity, 1, vtmp, 1);
    NM_gemv(alpha, problem->M_inverse, vtmp, beta2, globalVelocity);
    free(vtmp);
  } else {
    info = NM_LU_solve(problem->M, globalVelocity, 1);
  }
  DEBUG_EXPR(NM_vector_display(globalVelocity, n));

  return info;
}

/* --------------------------------------------------------------------------
 * Diagonal approximation helpers for NSN warm-start rho estimation
 * -------------------------------------------------------------------------- */

/** Extract the diagonal of M and store its element-wise inverse in Dinv.
 *
 *  Only the diagonal of M is used, so off-diagonal entries are ignored.  For
 *  sparse-block storage a sparse copy is built first.  If a diagonal entry is
 *  (numerically) zero a fallback value of 1.0 is stored.
 */
static int globalFrictionContact_extract_diagonal_inverse(NumericsMatrix* M, double* Dinv) {
  const size_t n = to_size_t(M->size0);

  switch (M->storageType) {
    case NM_DENSE: {
      const double* Md = M->dense;
      for (size_t i = 0; i < n; ++i) {
        const double d = Md[i * n + i];
        Dinv[i] = (fabs(d) > DBL_EPSILON) ? 1.0 / d : 1.0;
      }
      return NUMERICS_OK;
    }
    case NM_SPARSE: {
      CSparseMatrix* csc = NM_csc(M);
      if (!csc) {
        return numerics_error("globalFrictionContact_extract_diagonal_inverse",
                              "unable to get CSC storage of M");
      }
      for (size_t i = 0; i < n; ++i) {
        double d = 0.0;
        for (CS_INT k = csc->p[i]; k < csc->p[i + 1]; ++k) {
          if ((size_t)csc->i[k] == i) {
            d = csc->x[k];
            break;
          }
        }
        Dinv[i] = (fabs(d) > DBL_EPSILON) ? 1.0 / d : 1.0;
      }
      return NUMERICS_OK;
    }
    case NM_SPARSE_BLOCK: {
      NumericsMatrix* M_sparse = NM_copy_to_sparse(M, DBL_EPSILON);
      if (!M_sparse) {
        return numerics_error("globalFrictionContact_extract_diagonal_inverse",
                              "unable to convert M to sparse storage");
      }
      const int info = globalFrictionContact_extract_diagonal_inverse(M_sparse, Dinv);
      NM_clear(M_sparse);
      free(M_sparse);
      return info;
    }
    default:
      return numerics_error("globalFrictionContact_extract_diagonal_inverse",
                            "unsupported matrix storage %d", M->storageType);
  }
}

/** Binary search for row in a sorted CSC column (rows[start..end-1]).
 *  Returns the index if found, -1 otherwise.
 */
static CS_INT globalFrictionContact_csc_find_row(const CS_INT* rows, CS_INT start, CS_INT end,
                                                 CS_INT row) {
  CS_INT lo = start;
  CS_INT hi = end - 1;
  while (lo <= hi) {
    const CS_INT mid = (lo + hi) / 2;
    const CS_INT r = rows[mid];
    if (r == row)
      return mid;
    else if (r < row)
      lo = mid + 1;
    else
      hi = mid - 1;
  }
  return -1;
}

const double* globalFrictionContact_compute_error_rho(GlobalFrictionContactProblem* problem,
                                                      int rho_mode, double* rho) {
  const int nc = problem->numberOfContacts;
  const int dim = problem->dimension;
  if (rho_mode == NATURAL_MAP_ERROR_RHO_ONE || nc <= 0) return NULL;
  const size_t n = to_size_t(problem->M->size0);

  double* Dinv = (double*)calloc(n, sizeof(double));
  double* x = (double*)calloc(n, sizeof(double));
  NumericsMatrix* H_copy = NULL;
  NumericsMatrix* H_work = problem->H;
  if (!Dinv || !x || globalFrictionContact_extract_diagonal_inverse(problem->M, Dinv)) {
    free(Dinv);
    free(x);
    return NULL;
  }
  if (H_work->storageType != NM_SPARSE) {
    H_copy = NM_copy_to_sparse(H_work, DBL_EPSILON);
    H_work = H_copy;
  }
  CSparseMatrix* csc = H_work ? NM_csc(H_work) : NULL;
  if (!csc) {
    free(Dinv);
    free(x);
    if (H_copy) {
      NM_clear(H_copy);
      free(H_copy);
    }
    return NULL;
  }
  /* W_cc[a][b] = sum_i H_ia H_ib / M_ii, columns a, b of contact c */
  for (int c = 0; c < nc; c++) {
    double n2 = 0.0;
    for (int b = 0; b < dim; b++) {
      const CS_INT jb = c * dim + b;
      for (CS_INT k = csc->p[jb]; k < csc->p[jb + 1]; k++)
        x[csc->i[k]] = csc->x[k] * Dinv[csc->i[k]];
      for (int a = 0; a < dim; a++) {
        const CS_INT ja = c * dim + a;
        double w = 0.0;
        for (CS_INT k = csc->p[ja]; k < csc->p[ja + 1]; k++) w += csc->x[k] * x[csc->i[k]];
        n2 += w * w;
      }
      for (CS_INT k = csc->p[jb]; k < csc->p[jb + 1]; k++) x[csc->i[k]] = 0.0;
    }
    rho[c] = (n2 > 0.0) ? 1.0 / sqrt(n2) : 1.0;
  }
  if (rho_mode == NATURAL_MAP_ERROR_RHO_GLOBAL) {
    double rmin = rho[0];
    for (int c = 1; c < nc; c++) rmin = fmin(rmin, rho[c]);
    for (int c = 0; c < nc; c++) rho[c] = rmin;
  }
  free(Dinv);
  free(x);
  if (H_copy) {
    NM_clear(H_copy);
    free(H_copy);
  }
  return rho;
}

const double* globalFrictionContact_compute_error_rho_cached(
    SolverOptions* options, GlobalFrictionContactProblem* problem, int rho_mode,
    double* work) {
  const int nc = problem->numberOfContacts;
  if (rho_mode == NATURAL_MAP_ERROR_RHO_ONE || nc <= 0) return NULL;
  const double* cached =
      natural_map_error_cache_lookup(options, problem->M, problem->H, nc, rho_mode);
  if (cached) return cached;
  const double* rho = globalFrictionContact_compute_error_rho(problem, rho_mode, work);
  return natural_map_error_cache_store(options, problem->M, problem->H, nc, rho_mode, rho);
}

int globalFrictionContact_compute_rho_from_diagonal_approximation(
    GlobalFrictionContactProblem* problem, double* rho) {
  assert(problem);
  assert(problem->M);
  assert(problem->H);
  assert(rho);

  const int dim = problem->dimension;
  if (dim != 2 && dim != 3) {
    return numerics_error("globalFrictionContact_compute_rho_from_diagonal_approximation",
                          "only 2D and 3D problems are supported");
  }

  const size_t n = to_size_t(problem->M->size0);
  const size_t m = to_size_t(problem->H->size1);
  const size_t nc = (size_t)problem->numberOfContacts;

  if (m != nc * (size_t)dim) {
    return numerics_error("globalFrictionContact_compute_rho_from_diagonal_approximation",
                          "inconsistent problem dimensions: H->size1=%zu, nc=%zu, dim=%d", m,
                          nc, dim);
  }

  /* Diagonal inverse of the global mass matrix. */
  double* Dinv = (double*)calloc(n, sizeof(double));
  int info = globalFrictionContact_extract_diagonal_inverse(problem->M, Dinv);
  if (info != NUMERICS_OK) {
    free(Dinv);
    return info;
  }

  /* Work on a CSC copy of H. */
  NumericsMatrix* H_work = problem->H;
  NumericsMatrix* H_copy = NULL;
  if (H_work->storageType != NM_SPARSE) {
    H_copy = NM_copy_to_sparse(H_work, DBL_EPSILON);
    if (!H_copy) {
      free(Dinv);
      return numerics_error("globalFrictionContact_compute_rho_from_diagonal_approximation",
                            "unable to convert H to sparse storage");
    }
    H_work = H_copy;
  }

  CSparseMatrix* csc = NM_csc(H_work);
  if (!csc) {
    free(Dinv);
    if (H_copy) {
      NM_clear(H_copy);
      free(H_copy);
    }
    return numerics_error("globalFrictionContact_compute_rho_from_diagonal_approximation",
                          "unable to get CSC storage of H");
  }

  FrictionContactProblem* local3d = NULL;
  if (dim == 3) {
    local3d = fc3d_local_problem_allocate(NM_DENSE);
    if (!local3d) {
      free(Dinv);
      if (H_copy) {
        NM_clear(H_copy);
        free(H_copy);
      }
      return numerics_error("globalFrictionContact_compute_rho_from_diagonal_approximation",
                            "unable to allocate 3D local problem");
    }
  }

  for (size_t c = 0; c < nc; ++c) {
    /* Build the dim x dim diagonal block W_{cc} = H_c^T D^{-1} H_c. */
    double block[3][3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};

    for (int l1 = 0; l1 < dim; ++l1) {
      const size_t col1 = c * (size_t)dim + (size_t)l1;
      const CS_INT s1 = csc->p[col1];
      const CS_INT e1 = csc->p[col1 + 1];
      for (int l2 = l1; l2 < dim; ++l2) {
        const size_t col2 = c * (size_t)dim + (size_t)l2;
        const CS_INT s2 = csc->p[col2];
        const CS_INT e2 = csc->p[col2 + 1];
        double sum = 0.0;
        for (CS_INT k = s1; k < e1; ++k) {
          const CS_INT row = csc->i[k];
          const CS_INT idx = globalFrictionContact_csc_find_row(csc->i, s2, e2, row);
          if (idx >= 0) {
            sum += csc->x[k] * Dinv[row] * csc->x[idx];
          }
        }
        block[l1][l2] = sum;
        block[l2][l1] = sum;
      }
    }

    if (dim == 2) {
      rho[c * 2 + 0] = (block[0][0] > DBL_EPSILON) ? 1.0 / block[0][0] : 1.0;
      rho[c * 2 + 1] = (block[1][1] > DBL_EPSILON) ? 1.0 / block[1][1] : 1.0;
    } else {
      /* Copy block into the 3x3 dense local matrix (column-major). */
      double* MLocal = local3d->M->dense;
      for (int j = 0; j < 3; ++j) {
        for (int i = 0; i < 3; ++i) {
          MLocal[i + j * 3] = block[i][j];
        }
      }
      if (MLocal[0] > DBL_EPSILON && MLocal[4] > DBL_EPSILON && MLocal[8] > DBL_EPSILON) {
        compute_rho_split_spectral_norm(local3d, &rho[c * 3]);
      } else {
        rho[c * 3 + 0] = 1.0;
        rho[c * 3 + 1] = 1.0;
        rho[c * 3 + 2] = 1.0;
      }
    }
  }

  if (local3d) frictionContactProblem_free(local3d);
  free(Dinv);
  if (H_copy) {
    NM_clear(H_copy);
    free(H_copy);
  }

  return NUMERICS_OK;
}

FrictionContactProblem* globalFrictionContact_reduce_to_FrictionContact(
    GlobalFrictionContactProblem* problem) {
  NumericsMatrix* M_orig = problem->M;
  NumericsMatrix* H_orig = problem->H;
  NumericsMatrix* M_sparse = NULL;
  NumericsMatrix* H_sparse = NULL;

  /* Mixed storage types are not handled directly: fall back to sparse copies of
   * both matrices. The original matrices are restored before returning so the
   * caller's problem is left unchanged. */
  if (H_orig->storageType != M_orig->storageType) {
    printf(" H->storageType (%i) != M->storageType (%i) : falling back to NM_SPARSE\n",
           H_orig->storageType, M_orig->storageType);
    M_sparse = NM_copy_to_sparse(M_orig, DBL_EPSILON);
    H_sparse = NM_copy_to_sparse(H_orig, DBL_EPSILON);
    problem->M = M_sparse;
    problem->H = H_sparse;
  }

  NumericsMatrix* M = problem->M;
  NumericsMatrix* H = problem->H;

  const size_t n = to_size_t(M->size0);
  const size_t m = to_size_t(H->size1);
  const blasint n_blas = to_blasint(n);
  const blasint m_blas = to_blasint(m);
  FrictionContactProblem* localproblem = frictionContactProblem_new();

  localproblem->numberOfContacts = problem->numberOfContacts;
  localproblem->dimension = problem->dimension;
  localproblem->mu = (double*)calloc(to_size_t(problem->numberOfContacts), sizeof(double));
  cblas_dcopy_msan(problem->numberOfContacts, problem->mu, 1, localproblem->mu, 1);
#ifdef OUTPUT_DEBUG
  FILE* fileout;
#endif
  if (M->storageType == NM_DENSE) {
    const size_t nm = n * m;

    double* Htmp = (double*)calloc(nm, sizeof(double));
    // compute W = H^T M^-1 H
    // Copy Htmp <- H
    cblas_dcopy_msan(to_blasint(nm), H->dense, 1, Htmp, 1);

    // Compute Htmp   <- M^-1 Htmp
#ifdef USE_LAPACK_DGETRS
    lapack_int* ipiv = (lapack_int*)NM_iWork(M, M->size0, sizeof(lapack_int));
    lapack_int infoDGETRF;
    lapack_int infoDGETRS;
    DGETRF(n, n, M->dense, n, ipiv, &infoDGETRF);
    assert(!infoDGETRF);
    NM_set_LU_factorized(M, true);
    DGETRS(LA_NOTRANS, n, m, M->dense, n, ipiv, Htmp, n, &infoDGETRS);
#else
    // NM_gesv_expert_multiple_rhs(M,Htmp,m,NM_KEEP_FACTORS);
    NM_LU_solve(M, Htmp, m);
#endif

    /* assert(!infoDGETRS); */
    /*      DGESV(n, m, M->dense, n, ipiv, Htmp, n, infoDGESV); */

    localproblem->M = NM_new();
    NumericsMatrix* Wnum = localproblem->M;
    Wnum->storageType = 0;
    Wnum->size0 = to_int(m);
    Wnum->size1 = to_int(m);
    Wnum->dense = (double*)calloc(m * m, sizeof(double));
    Wnum->sparse_block = NULL;
    Wnum->sparse = NULL;
    Wnum->internalData = NULL;
    // Compute W <-  H^T M^1 H

    assert(H->dense);
    if (!Htmp) {
      if (M_sparse) {
        problem->M = M_orig;
        problem->H = H_orig;
        NM_clear(M_sparse);
        free(M_sparse);
        NM_clear(H_sparse);
        free(H_sparse);
      }
      return NULL;
    }
    assert(Wnum->dense);

    cblas_dgemm(CblasColMajor, CblasTrans, CblasNoTrans, m_blas, m_blas, n_blas, 1.0, H->dense,
                n_blas, Htmp, n_blas, 0.0, Wnum->dense, m_blas);
    /*     DGEMM(CblasTrans,CblasNoTrans,m,m,n,1.0,H->dense,n,Htmp,n,0.0,Wnum->dense,m); */

    // compute localq = H^T M^(-1) q +b

    // Copy localq <- b
    localproblem->q = (double*)calloc(m, sizeof(double));
    cblas_dcopy_msan(m_blas, problem->b, 1, localproblem->q, 1);

    double* qtmp = (double*)calloc(n, sizeof(double));
    cblas_dcopy_msan(n_blas, problem->q, 1, qtmp, 1);

    // compute H^T M^(-1) q + b
#ifdef USE_LAPACK_DGETRS
    DGETRS(LA_NOTRANS, n, 1, M->dense, n, ipiv, qtmp, n, &infoDGETRS);
#else
    // NM_gesv_expert(M,qtmp,NM_KEEP_FACTORS);
    NM_LU_solve(M, qtmp, 1);
#endif

    cblas_dgemv(CblasColMajor, CblasTrans, n_blas, m_blas, 1.0, H->dense, n_blas, qtmp, 1, 1.0,
                localproblem->q, 1);

    DEBUG_EXPR(frictionContactProblem_display(localproblem););

    free(Htmp);
    free(qtmp);

  }

  else if (M->storageType == NM_SPARSE_BLOCK) {
    // compute W = H^T M^-1 H
    // compute MinvH   <- M^-1 H
    /* int infoMInv = 0; */
    /* infoMInv = NM_inverse_diagonal_block_matrix_in_place(M); */
    assert(!NM_inverse_diagonal_block_matrix_in_place(M));

    DEBUG_PRINT("M inverse :");
    DEBUG_EXPR(NM_display(M));

    NumericsMatrix* MinvH = NM_multiply(M, H);

    /* NumericsMatrix * MinvH= NM_create(NM_SPARSE_BLOCK, m, m); */
    /* double alpha = 1.0, beta = 0.0; */
    /* NM_gemm(alpha, M, H, beta, MinvH); */

    NumericsMatrix* Htrans = NM_create(NM_SPARSE_BLOCK, H->size1, H->size0);
    SBM_transpose(H->sparse_block, Htrans->sparse_block);

    /* localproblem->M = NM_create(NM_SPARSE_BLOCK, m, m ); */
    /* NumericsMatrix *W = localproblem->M; */
    /* NM_gemm(alpha, Htrans, MinvH, beta, W); */

    localproblem->M = NM_multiply(Htrans, MinvH);

#ifdef OUTPUT_DEBUG
    FILE* fileout;
    fileout = fopen("dataW.sci", "w");
    NM_write_in_file_scilab(localproblem->M, fileout);
    fclose(fileout);
#endif
    localproblem->q = (double*)calloc(m, sizeof(double));

    // Copy localq<- b
    cblas_dcopy_msan(m_blas, problem->b, 1, localproblem->q, 1);

    // compute H^T M^-1 q+ b
    double* qtmp = (double*)calloc(n, sizeof(double));
    double alpha = 1.0, beta = 1.0;
    double beta2 = 0.0;
    NM_gemv(alpha, M, problem->q, beta2, qtmp); /* Warning M contains Minv */
    NM_gemv(alpha, Htrans, qtmp, beta, localproblem->q);

    NM_clear(MinvH);
    NM_clear(Htrans);
    free(MinvH);
    free(Htrans);
    free(qtmp);
  }

  else if (M->storageType == NM_SPARSE) {
#ifdef OUTPUT_DEBUG
    fileout = fopen("dataM.py", "w");
    NM_write_in_file_python(M, fileout);
    fclose(fileout);
    fileout = fopen("dataH.py", "w");
    NM_write_in_file_python(H, fileout);
    fclose(fileout);
    fileout = fopen("dataq.py", "w");
    NV_write_in_file_python(problem->q, M->size0, fileout);
    fclose(fileout);
    fileout = fopen("datab.py", "w");
    NV_write_in_file_python(problem->b, H->size1, fileout);
    fclose(fileout);
#endif

    // Product M^-1 H
    DEBUG_EXPR(NM_display(H););

    NumericsMatrix* Minv;
    if (problem->M_inverse) {
      numerics_printf_verbose(1, "use the given inverse of the matrix M ...");
      Minv = problem->M_inverse;
    } else {
      size_t block_number;
      size_t* blocksizes = NULL;
      int is_diagonal_block_matrix =
          NM_is_diagonal_block_matrix(problem->M, &block_number, &blocksizes);

      if (is_diagonal_block_matrix) {
        numerics_printf_verbose(1, "the matrix is block diagonal\n");
        numerics_printf_verbose(1, "block_number = %zu\n", block_number);
        /* for (size_t k = 0; k < block_number; k++) */
        /*   printf("blocksize[%i] = %i\n", k , (blocksizes)[k]); */
        Minv = NM_inverse_diagonal_block_matrix(M, block_number, blocksizes);
        free(blocksizes);
        blocksizes = NULL;
      } else {
        numerics_printf_verbose(1, "the matrix is not block diagonal\n");
        numerics_printf_verbose(1, "inversion of the matrix M ...");
        Minv = NM_LU_inv(M);
      }
    }
    DEBUG_EXPR(NM_display(Minv););
    // printf("\nNSGS: M = \n"); NM_display(problem->M);
    // printf("\nNSGS: H = \n"); NM_display(problem->H);
    // printf("\nNSGS: Minv = \n"); NM_display(Minv);
    numerics_printf_verbose(1, "multiplication  H^T M^{-1} H ...");
    NumericsMatrix* MinvH = NM_multiply(Minv, H);

    DEBUG_EXPR(NM_display(MinvH););

    // Product H^T M^-1 H
    NM_csc_trans(H);

    NumericsMatrix* Htrans = NM_transpose(H);
    localproblem->M = NM_multiply(Htrans, MinvH);
    DEBUG_EXPR(NM_display(localproblem->M););

    NSM_fix_csc(NM_csc(localproblem->M));

#ifdef OUTPUT_DEBUG
    fileout = fopen("dataW.py", "w");
    NM_write_in_file_python(localproblem->M, fileout);
    fclose(fileout);
#endif

    /* compute localq <- H^T M^(-1) q + b */
    numerics_printf_verbose(1, "Compute localq = H^T M^(-1) q +b  ...");

    double* qtmp = (double*)calloc(n, sizeof(double));
    NM_gemv(1.0, Minv, problem->q, 0.0, qtmp); /* qtmp <- M^(-1) q  */
    localproblem->q = (double*)calloc(m, sizeof(double));
    cblas_dcopy_msan(m_blas, problem->b, 1, localproblem->q, 1); /*Copy localq <- b */
    NM_gemv(1.0, Htrans, qtmp, 1.0, localproblem->q); /* localq <- H^T qtmp + localq   */

#ifdef OUTPUT_DEBUG
    fileout = fopen("dataqloc.py", "w");
    NV_write_in_file_python(localproblem->q, H->size1, fileout);
    fclose(fileout);
#endif
    if (!problem->M_inverse) {
      NM_clear(Minv);
      free(Minv);
    }
    NM_clear(MinvH);
    free(MinvH);
    NM_clear(Htrans);
    free(Htrans);
    free(qtmp);

    DEBUG_EXPR(frictionContactProblem_display(localproblem););
    // getchar();
  } else {
    printf("globalFrictionContact_reduce_to_FrictionContact :: unknown matrix storage");
    exit(EXIT_FAILURE);
  }

  if (M_sparse) {
    problem->M = M_orig;
    problem->H = H_orig;
    NM_clear(M_sparse);
    free(M_sparse);
    NM_clear(H_sparse);
    free(H_sparse);
  }
  return localproblem;
}

/* Backward compatibility function name (deprecated) */
FrictionContactProblem* globalFrictionContact_reformulation_FrictionContact(
    GlobalFrictionContactProblem* problem) {
  return globalFrictionContact_reduce_to_FrictionContact(problem);
}
