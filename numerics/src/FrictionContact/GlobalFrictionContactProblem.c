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
#include "NumericsVector.h"            // for NV_alloc, NV_memcpy...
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
  int nc = 0, d = 0;
  int info = check_io(fscanf(file, "%d\n", &d));
  problem->dimension = d;
  info = check_io(fscanf(file, "%d\n", &nc));
  problem->numberOfContacts = nc;
  problem->M = NM_new_from_file(file);

  problem->H = NM_new_from_file(file);

  problem->q = NV_alloc(problem->M->size1);
  for (int i = 0; i < problem->M->size1; ++i) {
    info = check_io(fscanf(file, "%lf ", &(problem->q[i])));
  }
  problem->b = NV_alloc(problem->H->size1);
  for (int i = 0; i < problem->H->size1; ++i) {
    info = check_io(fscanf(file, "%lf ", &(problem->b[i])));
  }

  problem->mu = NV_alloc(nc);
  for (int i = 0; i < nc; ++i) {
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

  int nc = problem->numberOfContacts;
  int n = problem->M->size0;
  int m = problem->dimension * nc;
  GlobalFrictionContactProblem* new = globalFrictionContactProblem_new();
  new->dimension = problem->dimension;
  new->numberOfContacts = problem->numberOfContacts;
  new->M = NM_copy(problem->M);
  new->H = NM_copy(problem->H);
  new->q = NV_alloc(n);
  NV_memcpy(new->q, problem->q, n);
  new->b = NV_alloc(m);
  NV_memcpy(new->b, problem->b, m);
  new->mu = NV_alloc(nc);
  NV_memcpy(new->mu, problem->mu, nc);
  if (problem->M_inverse) {
    new->M_inverse = NM_copy(problem->M_inverse);
  }
  if (problem->name) new->name = problem->name;
  new->env = NULL;
  return new;
}

/* Factorization of M kept by the reduction for the computation of the global velocity. */
struct GlobalFrictionContactFactors {
  int n;
  css* S;              /* Cholesky: symbolic analysis (fill-reducing permutation) */
  csn* N;              /* Cholesky: P M P^T = L L^T, L = N->L */
  NumericsMatrix* Mlu; /* otherwise: LU-factorized sparse copy of M */
};

int globalFrictionContact_computeGlobalVelocity(GlobalFrictionContactProblem* problem,
                                                double* reaction, double* globalVelocity) {
  int info = -1;

  int n = problem->M->size0;
  int m = problem->H->size1;

  /* globalVelocity <- problem->q */
  NV_copy(n, problem->q, globalVelocity);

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
    double* vtmp = NV_calloc(n);
    cblas_dcopy_msan(n, globalVelocity, 1, vtmp, 1);
    NM_gemv(alpha, problem->M_inverse, vtmp, beta2, globalVelocity);
    free(vtmp);
  } else {
    info = NM_LU_solve(problem->M, globalVelocity, 1);
  }
  DEBUG_EXPR(NM_vector_display(globalVelocity, n));

  return info;
}

int globalFrictionContact_computeGlobalVelocity_with_factors(
    GlobalFrictionContactProblem* problem, GlobalFrictionContactFactors* factors,
    double* reaction, double* globalVelocity) {
  if (!factors)
    return globalFrictionContact_computeGlobalVelocity(problem, reaction, globalVelocity);
  const int n = problem->M->size0;
  NV_copy(n, problem->q, globalVelocity);
  if (problem->H->size1 > 0) NM_gemv(1.0, problem->H, reaction, 1.0, globalVelocity);
  if (factors->Mlu) return NM_LU_solve(factors->Mlu, globalVelocity, 1);
  /* v = P^T L^{-T} L^{-1} P rhs */
  double* x = NV_alloc(n);
  cs_ipvec(factors->S->pinv, globalVelocity, x, (CS_INT)n);
  cs_lsolve(factors->N->L, x);
  cs_ltsolve(factors->N->L, x);
  cs_pvec(factors->S->pinv, x, globalVelocity, (CS_INT)n);
  free(x);
  return 0;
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
  const int n = M->size0;

  switch (M->storageType) {
    case NM_DENSE: {
      const double* Md = M->dense;
      for (int i = 0; i < n; ++i) {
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
      for (int i = 0; i < n; ++i) {
        double d = 0.0;
        for (CS_INT k = csc->p[i]; k < csc->p[i + 1]; ++k) {
          if (csc->i[k] == i) {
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
  const int n = problem->M->size0;

  double* Dinv = NV_calloc(n);
  double* x = NV_calloc(n);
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

/* Reference vector H^T M^{-1} q of the error: it is only a scale, an approximate solve is
   enough. AUTO rule: the conjugate gradient (Jacobi preconditioner) when the Cholesky
   factorization of M is predicted expensive (sparse symmetric M with a large factor and a
   large fill-in: 3D finite elements), the exact direct solve otherwise (small problems, rigid
   bodies: block-diagonal M without fill-in). The iterations are capped at about the cost of
   the factorization, after which the direct solve is done. */
#define GFC_ERROR_REFERENCE_CG_TOL 1e-6     /* |q - M z| <= tol |q| */
#define GFC_ERROR_REFERENCE_CG_MIN_LNZ 1e6  /* nnz(L) */
#define GFC_ERROR_REFERENCE_CG_MIN_FILL 4.0 /* nnz(L) / nnz(tril(M)) */
#define GFC_ERROR_REFERENCE_CG_MIN_ITER 100
#define GFC_ERROR_REFERENCE_CG_MAX_ITER 5000

/* 0 if z = M^{-1} q was computed by the conjugate gradient, 1 if the direct solve must be
   used (rule not met or not converged) */
static int globalFrictionContact_compute_error_Hq_cg(NumericsMatrix* M, const double* q,
                                                     double* z) {
  if (M->storageType != NM_SPARSE) return 1;
  CSparseMatrix* A = NM_csc(M);
  if (!A || !CSparseMatrix_is_symmetric(A, 1e-12)) return 1;
  double lnz = 0.0, flops = 0.0;
  if (CSparseMatrix_chol_symbolic_cost(A, &lnz, &flops)) return 1;
  const double nnz_tril = 0.5 * ((double)A->p[A->n] + (double)A->n);
  const int use_cg = lnz >= GFC_ERROR_REFERENCE_CG_MIN_LNZ &&
                     lnz >= GFC_ERROR_REFERENCE_CG_MIN_FILL * nnz_tril;
  numerics_printf_verbose(2,
                          "globalFrictionContact_compute_error_Hq: n %d, nnz(tril(M)) %.3g, "
                          "nnz(L) %.3g (fill %.1f): %s",
                          A->n, nnz_tril, lnz, lnz / nnz_tril, use_cg ? "CG" : "direct");
  if (!use_cg) return 1;
  /* about the cost of the factorization: an iteration costs about 2 nnz(M) + 10 n */
  const double it_cost = 2.0 * (double)A->p[A->n] + 10.0 * (double)A->n;
  const int max_iter = (int)fmin(GFC_ERROR_REFERENCE_CG_MAX_ITER,
                                 fmax(GFC_ERROR_REFERENCE_CG_MIN_ITER, flops / it_cost));
  int iter = 0;
  const int info = NM_pcg_jacobi(M, q, z, GFC_ERROR_REFERENCE_CG_TOL, max_iter, &iter);
  numerics_printf_verbose(2, "globalFrictionContact_compute_error_Hq: CG %s in %d iterations",
                          info ? "failed" : "converged", iter);
  return info != 0;
}

int globalFrictionContact_compute_error_Hq(GlobalFrictionContactProblem* problem, double* Hq) {
  const int n = problem->M->size0;
  const int m = problem->H->size1;
  if (m == 0) return 0;
  double* z = NV_alloc(n);
  if (!z) return numerics_error("globalFrictionContact_compute_error_Hq", "bad alloc");
  int info = 0;
  if (problem->M_inverse) {
    NM_gemv(1.0, problem->M_inverse, problem->q, 0.0, z);
  } else if (NM_Cholesky_factorized(problem->M) || NM_LU_factorized(problem->M)) {
    /* the solver holds factors of M (NM_preserve + NM_Cholesky_solve or NM_LU_solve): solve
       with them, no factorization */
    cblas_dcopy_msan(n, problem->q, 1, z, 1);
    info = NM_Cholesky_factorized(problem->M) ? NM_Cholesky_solve(problem->M, z, 1)
                                              : NM_LU_solve(problem->M, z, 1);
  } else if (!globalFrictionContact_compute_error_Hq_cg(problem->M, problem->q, z)) {
    /* conjugate gradient (AUTO rule) */
  } else {
    /* factorization of a copy: the solver may hold a factorization or a preserved copy of M.
       Cholesky when M is symmetric (about 2 times cheaper than the LU on the FEM mass
       matrices; sparse Cholesky reads one triangle only, hence the test), LU otherwise or on
       failure */
    cblas_dcopy_msan(n, problem->q, 1, z, 1);
    NumericsMatrix* Mlu = NM_copy_to_sparse(problem->M, 0.0);
    info = 1;
    if (Mlu && CSparseMatrix_is_symmetric(NM_csc(Mlu), 1e-12)) {
      /* CSparse cs_chol: with MUMPS (default solver of a MUMPS build) the copy of an M already
         factorized by MUMPS is rejected ("Instance Error 1", test_gfc2d_nsn_rho_from_diagonal)
       */
      NSM_linear_solver_params* p = NSM_linearSolverParams(Mlu);
      if (p) p->solver = NSM_CSPARSE;
      info = NM_Cholesky_solve(Mlu, z, 1);
      for (int i = 0; i < n && !info; i++)
        if (!isfinite(z[i])) info = 1;
      if (info) {
        NM_free(Mlu);
        Mlu = NM_copy_to_sparse(problem->M, 0.0);
        cblas_dcopy_msan(n, problem->q, 1, z, 1);
      }
    }
    if (info) info = Mlu ? NM_LU_solve(Mlu, z, 1) : 1;
    if (Mlu) NM_free(Mlu);
  }
  for (int i = 0; i < n && !info; i++)
    if (!isfinite(z[i])) info = 1;
  if (!info) NM_tgemv(1.0, problem->H, z, 0.0, Hq);
  free(z);
  return info;
}

const double* globalFrictionContact_compute_error_Hq_cached(
    SolverOptions* options, GlobalFrictionContactProblem* problem, double* work) {
  const int m = problem->H->size1;
  if (m <= 0) return NULL;
  const double* cached =
      natural_map_error_cache_lookup_reference(options, problem->M, problem->H, problem->q, m);
  if (cached) return cached;
  if (globalFrictionContact_compute_error_Hq(problem, work)) return NULL;
  return natural_map_error_cache_store_reference(options, problem->M, problem->H, problem->q,
                                                 m, work);
}

/* rho of the contacts from diagonal blocks W_cc = H_c^T A H_c, with A = diag(Dinv) (Minv NULL)
 * or the sparse matrix Minv (exact inverse of a block-diagonal M) */
static int globalFrictionContact_compute_rho_from_blocks(GlobalFrictionContactProblem* problem,
                                                         const double* Dinv,
                                                         const CSparseMatrix* Minv,
                                                         double* rho) {
  const int dim = problem->dimension;
  const int n = problem->M->size0;
  const int nc = problem->numberOfContacts;

  /* Work on a CSC copy of H. */
  NumericsMatrix* H_work = problem->H;
  NumericsMatrix* H_copy = NULL;
  if (H_work->storageType != NM_SPARSE) {
    H_copy = NM_copy_to_sparse(H_work, DBL_EPSILON);
    if (!H_copy)
      return numerics_error("globalFrictionContact_compute_rho_from_blocks",
                            "unable to convert H to sparse storage");
    H_work = H_copy;
  }
  CSparseMatrix* csc = NM_csc(H_work);
  FrictionContactProblem* local3d = (dim == 3) ? fc3d_local_problem_allocate(NM_DENSE) : NULL;
  double* y = Minv ? NV_calloc(n) : NULL;
  if (!csc || (dim == 3 && !local3d) || (Minv && !y)) {
    if (local3d) frictionContactProblem_free(local3d);
    free(y);
    if (H_copy) {
      NM_clear(H_copy);
      free(H_copy);
    }
    return numerics_error("globalFrictionContact_compute_rho_from_blocks",
                          "unable to get CSC storage of H or to allocate");
  }

  for (int c = 0; c < nc; ++c) {
    /* the dim x dim diagonal block W_cc */
    double block[3][3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
    if (!Minv) {
      for (int l1 = 0; l1 < dim; ++l1) {
        const int col1 = c * dim + l1;
        const CS_INT s1 = csc->p[col1];
        const CS_INT e1 = csc->p[col1 + 1];
        for (int l2 = l1; l2 < dim; ++l2) {
          const int col2 = c * dim + l2;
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
    } else {
      /* y = Minv h_l2 (sparse columns), then block[l1][l2] = h_l1^T y (M may be non
       * symmetric) */
      for (int l2 = 0; l2 < dim; ++l2) {
        const int col2 = c * dim + l2;
        for (CS_INT k = csc->p[col2]; k < csc->p[col2 + 1]; ++k) {
          const CS_INT r = csc->i[k];
          for (CS_INT kk = Minv->p[r]; kk < Minv->p[r + 1]; ++kk)
            y[Minv->i[kk]] += Minv->x[kk] * csc->x[k];
        }
        for (int l1 = 0; l1 < dim; ++l1) {
          const int col1 = c * dim + l1;
          double sum = 0.0;
          for (CS_INT k = csc->p[col1]; k < csc->p[col1 + 1]; ++k)
            sum += csc->x[k] * y[csc->i[k]];
          block[l1][l2] = sum;
        }
        /* reset the entries of y that were touched */
        for (CS_INT k = csc->p[col2]; k < csc->p[col2 + 1]; ++k) {
          const CS_INT r = csc->i[k];
          for (CS_INT kk = Minv->p[r]; kk < Minv->p[r + 1]; ++kk) y[Minv->i[kk]] = 0.0;
        }
      }
    }

    if (dim == 2) {
      rho[c * 2 + 0] = (block[0][0] > DBL_EPSILON) ? 1.0 / block[0][0] : 1.0;
      rho[c * 2 + 1] = (block[1][1] > DBL_EPSILON) ? 1.0 / block[1][1] : 1.0;
    } else {
      /* Copy block into the 3x3 dense local matrix (column-major). */
      double* MLocal = local3d->M->dense;
      for (int jj = 0; jj < 3; ++jj) {
        for (int ii = 0; ii < 3; ++ii) {
          MLocal[ii + jj * 3] = block[ii][jj];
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
  free(y);
  if (H_copy) {
    NM_clear(H_copy);
    free(H_copy);
  }
  return NUMERICS_OK;
}

static int globalFrictionContact_check_rho_dimensions(GlobalFrictionContactProblem* problem,
                                                      const char* fn) {
  const int dim = problem->dimension;
  if (dim != 2 && dim != 3) return numerics_error(fn, "only 2D and 3D problems are supported");
  const int m = problem->H->size1;
  const int nc = problem->numberOfContacts;
  if (m != nc * dim)
    return numerics_error(fn, "inconsistent problem dimensions: H->size1=%zu, nc=%zu, dim=%d",
                          m, nc, dim);
  return NUMERICS_OK;
}

int globalFrictionContact_compute_rho_from_diagonal_approximation(
    GlobalFrictionContactProblem* problem, double* rho) {
  assert(problem);
  assert(problem->M);
  assert(problem->H);
  assert(rho);
  int info = globalFrictionContact_check_rho_dimensions(
      problem, "globalFrictionContact_compute_rho_from_diagonal_approximation");
  if (info != NUMERICS_OK) return info;

  /* Diagonal inverse of the global mass matrix. */
  double* Dinv = NV_calloc(problem->M->size0);
  info = globalFrictionContact_extract_diagonal_inverse(problem->M, Dinv);
  if (info == NUMERICS_OK)
    info = globalFrictionContact_compute_rho_from_blocks(problem, Dinv, NULL, rho);
  free(Dinv);
  return info;
}

int globalFrictionContact_compute_rho_from_diagonal_blocks(
    GlobalFrictionContactProblem* problem, double* rho, int* exact) {
  assert(problem);
  assert(problem->M);
  assert(problem->H);
  assert(rho);
  assert(exact);
  *exact = 0;
  int info = globalFrictionContact_check_rho_dimensions(
      problem, "globalFrictionContact_compute_rho_from_diagonal_blocks");
  if (info != NUMERICS_OK) return info;

  size_t block_number = 0;
  size_t* blocksizes = NULL;
  if (problem->M->storageType == NM_SPARSE &&
      NM_is_small_diagonal_block_matrix(problem->M, GLOBAL_FRICTION_RHO_MAX_BLOCK,
                                        &block_number, &blocksizes)) {
    NumericsMatrix* Minv =
        NM_inverse_diagonal_block_matrix(problem->M, (int)block_number, blocksizes);
    free(blocksizes);
    CSparseMatrix* Minv_csc = Minv ? NM_csc(Minv) : NULL;
    if (Minv_csc) {
      info = globalFrictionContact_compute_rho_from_blocks(problem, NULL, Minv_csc, rho);
      NM_free(Minv);
      if (info == NUMERICS_OK) {
        *exact = 1;
        return NUMERICS_OK;
      }
    } else if (Minv) {
      NM_free(Minv);
    }
  }
  return globalFrictionContact_compute_rho_from_diagonal_approximation(problem, rho);
}

/* Largest diagonal block of M inverted by blocks in the reduction (rigid bodies). Above it
 * (FEM: one connected component), W is formed by a sparse LU of M and solves. */
#define GFC_REDUCE_MAX_DIAGONAL_BLOCK 64

/* W formed by solves is stored dense when at least half of its entries are nonzero: dense
 * storage then takes less memory than CSC, and the NSN factorizes AW + B with LAPACK (40-50x
 * faster than the sparse LU on a full W). Below, NSGS sweeps are faster on the sparse rows. */
#define GFC_REDUCE_DENSE_FILL 0.5

/* Right-hand sides solved at once with the LU factors of M in gfc_reduce_by_solves. */
#define GFC_REDUCE_SOLVE_BATCH 48

void globalFrictionContact_factors_free(GlobalFrictionContactFactors* factors) {
  if (!factors) return;
  if (factors->S) cs_sfree(factors->S);
  if (factors->N) cs_nfree(factors->N);
  if (factors->Mlu) NM_free(factors->Mlu);
  free(factors);
}

/* M symmetric up to round-off: ||M - M^T||_inf <= 1e-12 ||M||_inf. */
static int gfc_is_symmetric(NumericsMatrix* M) {
  NumericsMatrix* Mt = NM_transpose(M);
  NumericsMatrix* D = NM_add(1.0, M, -1.0, Mt);
  const double d = NM_norm_inf(D), a = NM_norm_inf(M);
  NM_free(Mt);
  NM_free(D);
  return d <= 1e-12 * a;
}

/* W = H^T M^{-1} H and qloc = H^T M^{-1} q + b for a symmetric positive definite sparse M:
 * sparse Cholesky P M P^T = L L^T (CSparse, AMD ordering), then W = Y^T Y with
 * Y = L^{-1} P H. Each column of Y is one sparse triangular solve with the sparse column of
 * P H as right-hand side (cs_spsolve: only the reach of its nonzeros in the elimination
 * tree is visited), against two dense triangular solves per column for the LU. W is the
 * sparse product Y^T Y (NM_SPARSE, CSC, created by the caller). The factors are returned in
 * *factors. Returns 0 on success, nonzero when M is not symmetric or not positive definite
 * (nothing is then allocated). */
static int gfc_reduce_by_cholesky(NumericsMatrix* M, NumericsMatrix* H, const double* q,
                                  const double* b, NumericsMatrix* W, double* qloc,
                                  GlobalFrictionContactFactors** factors) {
  if (!gfc_is_symmetric(M)) return 1;
  const CSparseMatrix* Mc = NM_csc(M);
  const CS_INT n = Mc->n;
  const CS_INT m = H->size1;
  css* S = cs_schol(1, Mc);
  csn* N = S ? cs_chol(Mc, S) : NULL;
  if (!N) { /* not positive definite */
    if (S) cs_sfree(S);
    return 1;
  }
  const CSparseMatrix* L = N->L;

  /* P H, then Y = L^{-1} P H column by column */
  CSparseMatrix* PH = cs_permute(NM_csc(H), S->pinv, NULL, 1);
  CS_INT* xi = (CS_INT*)malloc((size_t)(2 * n) * sizeof(CS_INT));
  double* x = NV_calloc(n);
  CS_INT nzmax = 8 * (n > m ? n : m);
  CSparseMatrix* Y = cs_spalloc(n, m, nzmax, 1, 0);
  CS_INT nz = 0;
  int info = 0;
  for (CS_INT k = 0; k < m && !info; k++) {
    Y->p[k] = nz;
    const CS_INT top = cs_spsolve((CSparseMatrix*)L, PH, k, xi, x, NULL, 1);
    if (nz + (n - top) > nzmax) {
      nzmax = 2 * nzmax + (n - top);
      if (!cs_sprealloc(Y, nzmax)) info = 1;
    }
    for (CS_INT p = top; p < n && !info; p++) {
      Y->i[nz] = xi[p];
      Y->x[nz++] = x[xi[p]];
    }
  }
  Y->p[m] = nz;
  free(xi);
  cs_spfree(PH);

  if (!info) {
    /* qloc = b + Y^T (L^{-1} P q) */
    cs_ipvec(S->pinv, q, x, n);
    cs_lsolve((CSparseMatrix*)L, x);
    for (CS_INT i = 0; i < m; i++) {
      double sum = b[i];
      for (CS_INT p = Y->p[i]; p < Y->p[i + 1]; p++) sum += Y->x[p] * x[Y->i[p]];
      qloc[i] = sum;
    }
    CSparseMatrix* Yt = cs_transpose(Y, 1);
    CSparseMatrix* Wc = Yt ? cs_multiply(Yt, Y) : NULL;
    if (Yt) cs_spfree(Yt);
    if (Wc) {
      numericsSparseMatrix(W)->csc = Wc;
      W->sparse->origin = NSM_CSC;
    } else
      info = 1;
  }
  numerics_printf_verbose(1, "Cholesky reduction: nnz(L) = %ld, nnz(L^{-1} P H) = %ld",
                          (long)L->p[n], (long)nz);
  free(x);
  cs_spfree(Y);
  if (info) {
    cs_sfree(S);
    cs_nfree(N);
    return info;
  }
  if (factors) {
    *factors = (GlobalFrictionContactFactors*)calloc(1, sizeof(GlobalFrictionContactFactors));
    (*factors)->n = (int)n;
    (*factors)->S = S;
    (*factors)->N = N;
  } else {
    cs_sfree(S);
    cs_nfree(N);
  }
  return 0;
}

/* W = H^T M^{-1} H and qloc = H^T M^{-1} q + b for a sparse M, without M^{-1}: one sparse LU
 * of a copy of M, then the columns of H are solved by batches (m solves in all) and each batch
 * of columns of W is H^T times the solutions. Neither M^{-1} nor M^{-1} H is stored. The
 * entries of W that are exactly zero are dropped, except in the diagonal blocks (dim x dim) of
 * the contacts, which the local solvers read. W (NM_SPARSE, m x m, created by the caller) is
 * returned in triplet form, the factorized copy of M in *factors. Returns 0 on success. */
static int gfc_reduce_by_solves(NumericsMatrix* M, NumericsMatrix* H, const double* q,
                                const double* b, int dim, NumericsMatrix* W, double* qloc,
                                GlobalFrictionContactFactors** factors) {
  const int n = M->size0;
  const int m = H->size1;
  NumericsMatrix* Mlu = NM_copy_to_sparse(M, 0.0);
  int info = NM_LU_factorize(Mlu);
  if (info) {
    NM_free(Mlu);
    return info;
  }
  const CSparseMatrix* Hc = NM_csc(H);
  const CS_INT* Hp = Hc->p;
  const CS_INT* Hi = Hc->i;
  const double* Hx = Hc->x;

  /* qloc = H^T M^{-1} q + b */
  double* z = NV_calloc(n * GFC_REDUCE_SOLVE_BATCH);
  cblas_dcopy_msan(n, q, 1, z, 1);
  info = NM_LU_solve(Mlu, z, 1);
  for (int i = 0; i < m; i++) {
    double s = b[i];
    for (CS_INT p = Hp[i]; p < Hp[i + 1]; p++) s += Hx[p] * z[Hi[p]];
    qloc[i] = s;
  }

  NM_triplet_alloc(W, (CS_INT)(m > 0 ? m * dim : 1));
  W->sparse->origin = NSM_TRIPLET;
  for (int j0 = 0; j0 < m && !info; j0 += GFC_REDUCE_SOLVE_BATCH) {
    const int nrhs = (m - j0 < GFC_REDUCE_SOLVE_BATCH) ? m - j0 : GFC_REDUCE_SOLVE_BATCH;
    NV_memzero(z, n * nrhs);
    for (int k = 0; k < nrhs; k++)
      for (CS_INT p = Hp[j0 + k]; p < Hp[j0 + k + 1]; p++) z[k * n + Hi[p]] = Hx[p];
    info = NM_LU_solve(Mlu, z, (size_t)nrhs);
    for (int k = 0; k < nrhs && !info; k++) {
      const int j = j0 + k;
      const double* zj = z + k * n;
      for (int i = 0; i < m; i++) {
        double s = 0.0;
        for (CS_INT p = Hp[i]; p < Hp[i + 1]; p++) s += Hx[p] * zj[Hi[p]];
        if (s != 0.0 || i / dim == j / dim) NM_entry(W, i, j, s);
      }
    }
  }
  free(z);
  if (!info && factors) {
    *factors = (GlobalFrictionContactFactors*)calloc(1, sizeof(GlobalFrictionContactFactors));
    (*factors)->n = n;
    (*factors)->Mlu = Mlu;
  } else
    NM_free(Mlu);
  return info;
}

FrictionContactProblem* globalFrictionContact_reduce_to_FrictionContact(
    GlobalFrictionContactProblem* problem) {
  return globalFrictionContact_reduce_to_FrictionContact_with_factors(problem, NULL);
}

FrictionContactProblem* globalFrictionContact_reduce_to_FrictionContact_with_factors(
    GlobalFrictionContactProblem* problem, GlobalFrictionContactFactors** factors) {
  if (factors) *factors = NULL;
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

  const int n = M->size0;
  const int m = H->size1;
  const blasint n_blas = n;
  const blasint m_blas = m;
  FrictionContactProblem* localproblem = frictionContactProblem_new();

  localproblem->numberOfContacts = problem->numberOfContacts;
  localproblem->dimension = problem->dimension;
  localproblem->mu = NV_calloc(problem->numberOfContacts);
  cblas_dcopy_msan(problem->numberOfContacts, problem->mu, 1, localproblem->mu, 1);
#ifdef OUTPUT_DEBUG
  FILE* fileout;
#endif
  if (M->storageType == NM_DENSE) {
    const int nm = n * m;

    double* Htmp = NV_calloc(nm);
    // compute W = H^T M^-1 H
    // Copy Htmp <- H
    cblas_dcopy_msan(nm, H->dense, 1, Htmp, 1);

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
    /* preserved: the factorization must not replace the M of the problem (used afterwards
     * by globalFrictionContact_computeGlobalVelocity() and the error) */
    NM_LU_solve(NM_preserve(M), Htmp, (size_t)m);
#endif

    /* assert(!infoDGETRS); */
    /*      DGESV(n, m, M->dense, n, ipiv, Htmp, n, infoDGESV); */

    localproblem->M = NM_new();
    NumericsMatrix* Wnum = localproblem->M;
    Wnum->storageType = 0;
    Wnum->size0 = m;
    Wnum->size1 = m;
    Wnum->dense = NV_calloc(m * m);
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
    localproblem->q = NV_calloc(m);
    cblas_dcopy_msan(m_blas, problem->b, 1, localproblem->q, 1);

    double* qtmp = NV_calloc(n);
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
    /* Inverse of a copy: the inversion used to be done in place inside an assert, so that it
     * was skipped with NDEBUG (W = H^T M H) and changed the M of the problem otherwise. */
    NumericsMatrix* Minv = NM_copy(M);
    if (NM_inverse_diagonal_block_matrix_in_place(Minv)) {
      NM_free(Minv);
      frictionContactProblem_free(localproblem);
      if (M_sparse) {
        problem->M = M_orig;
        problem->H = H_orig;
        NM_free(M_sparse);
        NM_free(H_sparse);
      }
      numerics_error_log("globalFrictionContact_reduce_to_FrictionContact",
                         "inversion of the diagonal blocks of M failed");
      return NULL;
    }

    DEBUG_PRINT("M inverse :");
    DEBUG_EXPR(NM_display(Minv));

    NumericsMatrix* MinvH = NM_multiply(Minv, H);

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
    localproblem->q = NV_calloc(m);

    // Copy localq<- b
    cblas_dcopy_msan(m_blas, problem->b, 1, localproblem->q, 1);

    // compute H^T M^-1 q+ b
    double* qtmp = NV_calloc(n);
    double alpha = 1.0, beta = 1.0;
    double beta2 = 0.0;
    NM_gemv(alpha, Minv, problem->q, beta2, qtmp);
    NM_gemv(alpha, Htrans, qtmp, beta, localproblem->q);

    NM_free(Minv);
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

    NumericsMatrix* Minv = NULL;
    if (problem->M_inverse) {
      numerics_printf_verbose(1, "use the given inverse of the matrix M ...");
      Minv = problem->M_inverse;
    } else {
      /* Only small diagonal blocks (rigid bodies) are inverted. A connected matrix (FEM) is
       * one block of size n for NM_is_diagonal_block_matrix, which NM_inverse_diagonal_block_
       * matrix or NM_LU_inv would invert densely (n solves, n^2 memory). */
      size_t block_number;
      size_t* blocksizes = NULL;
      if (NM_is_small_diagonal_block_matrix(M, GFC_REDUCE_MAX_DIAGONAL_BLOCK, &block_number,
                                            &blocksizes)) {
        numerics_printf_verbose(1, "the matrix is block diagonal, %zu blocks\n", block_number);
        Minv = NM_inverse_diagonal_block_matrix(M, (int)block_number, blocksizes);
        free(blocksizes);
      }
    }

    if (Minv) {
      numerics_printf_verbose(1, "multiplication  H^T M^{-1} H ...");
      NumericsMatrix* MinvH = NM_multiply(Minv, H);
      DEBUG_EXPR(NM_display(MinvH););

      NumericsMatrix* Htrans = NM_transpose(H);
      localproblem->M = NM_multiply(Htrans, MinvH);

      /* localq <- H^T M^(-1) q + b */
      double* qtmp = NV_calloc(n);
      NM_gemv(1.0, Minv, problem->q, 0.0, qtmp);
      localproblem->q = NV_calloc(m);
      cblas_dcopy_msan(m_blas, problem->b, 1, localproblem->q, 1);
      NM_gemv(1.0, Htrans, qtmp, 1.0, localproblem->q);
      free(qtmp);

      if (!problem->M_inverse) NM_free(Minv);
      NM_free(MinvH);
      NM_free(Htrans);
    } else {
      localproblem->M = NM_create(NM_SPARSE, m, m);
      localproblem->q = NV_calloc(m);
      int info_reduce = gfc_reduce_by_cholesky(M, H, problem->q, problem->b, localproblem->M,
                                               localproblem->q, factors);
      if (!info_reduce)
        numerics_printf_verbose(1, "W = H^T M^{-1} H by sparse Cholesky of M");
      else {
        numerics_printf_verbose(1, "M not symmetric positive definite: W by sparse LU");
        info_reduce = gfc_reduce_by_solves(M, H, problem->q, problem->b, problem->dimension,
                                           localproblem->M, localproblem->q, factors);
      }
      if (info_reduce) {
        frictionContactProblem_free(localproblem);
        if (M_sparse) {
          problem->M = M_orig;
          problem->H = H_orig;
          NM_free(M_sparse);
          NM_free(H_sparse);
        }
        numerics_error_log("globalFrictionContact_reduce_to_FrictionContact",
                           "LU factorization of M or solve failed");
        return NULL;
      }
      /* W of an elastic body is full: dense storage, so that the solvers on W use dense
       * kernels (LAPACK LU of the Newton matrix AW + B in the NSN, dense rows in NSGS). */
      if ((double)NM_nnz(localproblem->M) >= GFC_REDUCE_DENSE_FILL * (double)m * (double)m) {
        NumericsMatrix* Wd = NM_create(NM_DENSE, m, m);
        NM_to_dense(localproblem->M, Wd);
        NM_free(localproblem->M);
        localproblem->M = Wd;
        numerics_printf_verbose(1, "W is stored as a dense matrix");
      }
    }
    DEBUG_EXPR(NM_display(localproblem->M););
    if (localproblem->M->storageType == NM_SPARSE) NSM_fix_csc(NM_csc(localproblem->M));

#ifdef OUTPUT_DEBUG
    fileout = fopen("dataW.py", "w");
    NM_write_in_file_python(localproblem->M, fileout);
    fclose(fileout);
    fileout = fopen("dataqloc.py", "w");
    NV_write_in_file_python(localproblem->q, H->size1, fileout);
    fclose(fileout);
#endif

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
