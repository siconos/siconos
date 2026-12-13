// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifdef WITH_MUMPS
#include "NM_MUMPS.h"

#include <string.h>  // for memcpy

#include "CSparseMatrix.h"
#include "NM_MPI.h"
#include "NumericsMatrix.h"
#include "NumericsMatrix_internal.h"
#include "NumericsSparseMatrix.h"
#include "NumericsVector.h"  // for NV_alloc, NV_memcpy...
#include "numerics_verbose.h"

/*#define DEBUG_MESSAGES*/
#include "numerics_errors.h"
#include "siconos_debug.h"

void NM_MUMPS_free(void* p) {
  NSM_linear_solver_params* params = (NSM_linear_solver_params*)p;

  /* we call MUMPS with job =-2 to release internal memory of MUMPS */
  /* To this aim, we need to have the matrix associated with the MUMPS process
     in the NSM_linear_solver_params */
  if (params->parent_matrix) NM_MUMPS(params->parent_matrix, -2);

  DMUMPS_STRUC_C* mumps_id;
  mumps_id = (DMUMPS_STRUC_C*)params->linear_solver_data;

  if (mumps_id->rhs && (mumps_id->ICNTL(20) > 0)) {
    /* a rhs has been allocated for sparse rhs calls */
    free(mumps_id->irhs_ptr);
    free(mumps_id->irhs_sparse);
    free(mumps_id->rhs);
    mumps_id->irhs_ptr = NULL;
    mumps_id->irhs_sparse = NULL;
    mumps_id->rhs = NULL;
  }
  free(params->linear_solver_data);
  params->linear_solver_data = NULL;
}

void NM_MUMPS_set_irn_jcn(NumericsMatrix* A) {
  /* MUMPS works on triplet format. */

  CSparseMatrix* triplet;
  if (NM_MUMPS_id(A)->sym) {
    triplet = NM_half_triplet(A);
  } else {
    triplet = NM_triplet(A);
  }
  CS_INT nz = triplet->nz;
  assert(nz > 0);

  /* TODO: do not allocate when sizeof(MUMPS_INT) == sizeof(CS_INT),
   * just do triplet->p[k]++*/
  MUMPS_INT* iWork = (MUMPS_INT*)NM_iWork(A, (size_t)(2 * nz) + 1, sizeof(MUMPS_INT));

  for (size_t k = 0; k < (size_t)nz; ++k) {
    iWork[k + nz] = (MUMPS_INT)(triplet->p[k]) + 1;
    iWork[k] = (MUMPS_INT)(triplet->i[k]) + 1;
  }

  iWork[2 * nz] = (MUMPS_INT)nz;

  NM_MUMPS_id(A)->irn = (MUMPS_INT*)NM_iWork(A, (size_t)(2 * nz) + 1, sizeof(MUMPS_INT));
  NM_MUMPS_id(A)->jcn =
      &((MUMPS_INT*)NM_iWork(A, (size_t)(2 * nz) + 1, sizeof(MUMPS_INT)))[nz];
}

DMUMPS_STRUC_C* NM_MUMPS_id(NumericsMatrix* A) {
  NSM_linear_solver_params* params = NSM_linearSolverParams(A);
  DMUMPS_STRUC_C* mumps_id;

  if (!params->linear_solver_data) {
    /* valgrind reports some conditional move on initialized data in MUMPS
     * --xhub */
    params->linear_solver_data = calloc(1, sizeof(DMUMPS_STRUC_C));
    mumps_id = (DMUMPS_STRUC_C*)params->linear_solver_data;
    mumps_id->job = 0;

    /* may be allocated in the sparse rhs case */
    mumps_id->irhs_ptr = NULL;
    mumps_id->irhs_sparse = NULL;
    mumps_id->rhs = NULL;
  }
  mumps_id = (DMUMPS_STRUC_C*)params->linear_solver_data;
  return mumps_id;
}

void NM_MUMPS_set_id(NumericsMatrix* A, DMUMPS_STRUC_C* id) {
  NSM_linearSolverParams(A)->linear_solver_data = id;
}

void NM_MUMPS(NumericsMatrix* A, int job) {
#ifdef SICONOS_HAS_MPI
  if (NM_MPI_rank(A) == 0) {
    NM_MUMPS_id(A)->job = job;
    /* we send the job number for listening processes */
    DEBUG_PRINTF("NM_MUMPS: %d sending job %d\n", NM_MPI_rank(A), job);
    CHECK_MPI(NM_MPI_comm(A), MPI_Bcast(&job, 1, MPI_INT, 0, NM_MPI_comm(A)));
    if (job) {
      dmumps_c(NM_MUMPS_id(A));
    }
  } else {
    int ijob = -1;
    /* Loop until the end of everything. Note: job = -2 is not the end
       of everything as some job = -1 may be done later. Here we have
       a convention: job = 0 (which is not part of MUMPS) means that
       we want all the processes to continue outside NM_MUMPS.
    */
    while (ijob) {
      /* I am a listening process, I will stop when ijob = 0 */
      DEBUG_PRINTF("NM_MUMPS: %d waiting for job specification from process 0\n",
                   NM_MPI_rank(A));
      CHECK_MPI(NM_MPI_comm(A), MPI_Bcast(&ijob, 1, MPI_INT, 0, NM_MPI_comm(A)));
      DEBUG_PRINTF("NM_MUMPS: %d receiving job %d\n", NM_MPI_rank(A), ijob);
      if (ijob) {
        NM_MUMPS_id(A)->job = ijob;
        dmumps_c(NM_MUMPS_id(A));
      }
    }
  }
#else
  /* job = 0 is the convention of numerics to release the listening processes (MPI): not a
     MUMPS job (MUMPS aborts on it) */
  if (job) {
    NM_MUMPS_id(A)->job = job;
    dmumps_c(NM_MUMPS_id(A));
  }
#endif
}

void NM_MUMPS_set_icntl(NumericsMatrix* A, unsigned int index, int val) {
  DMUMPS_STRUC_C* mumps_id = NM_MUMPS_id(A);
  mumps_id->ICNTL(index) = val;
}

int NM_MUMPS_icntl(NumericsMatrix* A, unsigned int index) {
  DMUMPS_STRUC_C* mumps_id = NM_MUMPS_id(A);
  return mumps_id->ICNTL(index);
}

void NM_MUMPS_set_cntl(NumericsMatrix* A, unsigned int index, double val) {
  DMUMPS_STRUC_C* mumps_id = NM_MUMPS_id(A);
  mumps_id->CNTL(index) = val;
}

double NM_MUMPS_cntl(NumericsMatrix* A, unsigned int index) {
  DMUMPS_STRUC_C* mumps_id = NM_MUMPS_id(A);
  return mumps_id->CNTL(index);
}

void NM_MUMPS_set_control_params(NumericsMatrix* A) {
  DMUMPS_STRUC_C* mumps_id = NM_MUMPS_id(A);
  mumps_id->par = 1; /* host (rank=0) is also involved in computations */
  mumps_id->sym = 0; /* unsymmetric */

#ifdef SICONOS_HAS_MPI
  if (NM_MPI_comm(A) == MPI_COMM_WORLD) {
    mumps_id->comm_fortran = (MUMPS_INT)USE_COMM_WORLD;
  } else {
    mumps_id->comm_fortran = (MUMPS_INT)MPI_Comm_c2f(NM_MPI_comm(A));
  }
#endif /* SICONOS_HAS_MPI */
}

void NM_MUMPS_set_verbosity(NumericsMatrix* A, unsigned int verbosity) {
  DMUMPS_STRUC_C* mumps_id = NM_MUMPS_id(A);
  if (verbosity == 0) {
    mumps_id->ICNTL(1) = -1;  // Error messages: none
    mumps_id->ICNTL(2) = -1;  // Diagnostics and warnings: none
    mumps_id->ICNTL(3) = -1;  // Global information: none
    mumps_id->ICNTL(4) = 0;
  } else if (verbosity == 1) {
    mumps_id->ICNTL(1) = 6;  // Error messages, standard output stream.
    mumps_id->ICNTL(2) = -1;
    mumps_id->ICNTL(3) = -1;
    mumps_id->ICNTL(4) = 1;  // errors only
  } else {
    mumps_id->ICNTL(1) = 6;  // Error messages, standard output stream.
    mumps_id->ICNTL(2) = 6;  // Diagnostics,    standard output stream.
    mumps_id->ICNTL(3) = 6;  // Global infos,   standard output stream.
    mumps_id->ICNTL(4) = 2;  // errors, warnings and main statistics
  }
}

/* orderings of ICNTL(7) honoured by the MUMPS library: -1 not probed yet, 0 no, 1 yes */
static int nm_mumps_ordering_available[8] = {-1, -1, -1, -1, -1, -1, -1, -1};

int NM_MUMPS_ordering_is_available(int ordering) {
  if (ordering < 0 || ordering > 7 || ordering == 1) return 0;
#ifdef SICONOS_HAS_MPI
  /* the probe would need all the processes of the communicator */
  return ordering == 0 || ordering == 2 || ordering == 6;
#else
  if (nm_mumps_ordering_available[ordering] < 0) {
    /* analysis of a small matrix (1D Laplacian) asking for this ordering: MUMPS falls back
       to another one when the library lacks it and reports in INFOG(7) the one it used */
    int n = 200;
    NumericsMatrix* T = NM_create(NM_SPARSE, n, n);
    NM_triplet_alloc(T, 3 * n);
    for (int i = 0; i < n; i++) {
      NM_entry(T, i, i, 2.0);
      if (i > 0) NM_entry(T, i, i - 1, -1.0);
      if (i < n - 1) NM_entry(T, i, i + 1, -1.0);
    }
    NSM_linear_solver_params* p = NSM_linearSolverParams(T);
    p->solver = NSM_MUMPS;
    NM_MUMPS_set_control_params(T);
    NM_MUMPS(T, -1);
    p->parent_matrix = T;
    p->solver_free_hook = &NM_MUMPS_free; /* job -2 and free, by NM_free */
    NM_MUMPS_set_verbosity(T, 0);
    NM_MUMPS_id(T)->ICNTL(7) = ordering;
    NM_MUMPS_set_matrix(T);
    NM_MUMPS(T, 1); /* analysis */
    DMUMPS_STRUC_C* id = NM_MUMPS_id(T);
    nm_mumps_ordering_available[ordering] = (id->info[0] >= 0 && id->infog[6] == ordering);
    NM_free(T);
  }
  return nm_mumps_ordering_available[ordering];
#endif
}

int NM_MUMPS_default_ordering(int n) {
  if (n >= NM_MUMPS_METIS_MIN_SIZE && NM_MUMPS_ordering_is_available(5)) return 5;
  return NM_MUMPS_ORDERING_DEFAULT;
}

void NM_MUMPS_set_numerics_params(NumericsMatrix* A, unsigned int verbosity) {
  NM_MUMPS_set_verbosity(A, verbosity);
  NM_MUMPS_id(A)->ICNTL(7) = NM_MUMPS_default_ordering((int)A->size0);
}

/* to be checked */
void NM_MUMPS_set_default_params(NumericsMatrix* A) {
  DMUMPS_STRUC_C* mumps_id = NM_MUMPS_id(A);

  mumps_id->ICNTL(24) = 1;  // Null pivot row detection see also CNTL(3) & CNTL(5)
  //      mumps_id->ICNTL(10) = -2; // One step of iterative refinment
  // ok for a cube on a plane & four contact points
  // computeAlartCurnierSTD != generated in this case...

  // mumps_id->CNTL(3) = ...;
  // mumps_id->CNTL(5) = ...;

  mumps_id->ICNTL(7) = NM_MUMPS_default_ordering((int)A->size0);
}

void NM_MUMPS_set_matrix(NumericsMatrix* A) {
  /* numerics matrices are not distributed */
  int rank = 0;
#ifdef SICONOS_HAS_MPI
  rank = NM_MPI_RANK(A);
#endif
  if (rank == 0) {
    DMUMPS_STRUC_C* mumps_id = NM_MUMPS_id(A);
    CSparseMatrix* triplet;
    if (mumps_id->sym) /* symmetry */
    {
      triplet = NM_half_triplet(A);
    } else {
      triplet = NM_triplet(A);
    }
    mumps_id->n = (MUMPS_INT)triplet->n;
    mumps_id->nz = (MUMPS_INT)triplet->nz;

    NM_MUMPS_set_irn_jcn(A);
    mumps_id->a = triplet->x;

    mumps_id->lrhs = A->size0;
  }
}

void NM_MUMPS_set_dense_rhs(NumericsMatrix* A, unsigned int nrhs, double* b) {
  /* numerics matrices are not distributed */
  int rank = 0;
#ifdef SICONOS_HAS_MPI
  rank = NM_MPI_RANK(A);
#endif

  if (rank == 0) {
    DMUMPS_STRUC_C* mumps_id = NM_MUMPS_id(A);
    mumps_id->nrhs = nrhs;

    mumps_id->rhs = b;
  }
}

void NM_MUMPS_set_sparse_rhs(NumericsMatrix* A, NumericsMatrix* B) {
  /* numerics matrices are not distributed */
  int rank = 0;
#ifdef SICONOS_HAS_MPI
  rank = NM_MPI_RANK(A);
#endif

  if (rank == 0) {
    DMUMPS_STRUC_C* mumps_id = NM_MUMPS_id(A);

    CSparseMatrix* csc;
    csc = NM_csc(B);

    mumps_id->ICNTL(20) = 1; /* decision of exploiting sparsity is done
                              * by mumps */
    mumps_id->ICNTL(21) = 0; /* centralized solution */

    mumps_id->nz_rhs = (MUMPS_INT)csc->nzmax; /* maximum number of entries */

    mumps_id->nrhs = (MUMPS_INT)B->size1;

    mumps_id->irhs_ptr = (MUMPS_INT*)malloc((mumps_id->nrhs + 1) * sizeof(MUMPS_INT));
    for (size_t k = 0; k < (size_t)mumps_id->nrhs + 1; ++k) {
      mumps_id->irhs_ptr[k] = (MUMPS_INT)(csc->p[k] + 1); /* pointers to the columns */
    }
    mumps_id->irhs_sparse = (MUMPS_INT*)malloc(mumps_id->nz_rhs * sizeof(MUMPS_INT));
    for (size_t k = 0; k < (size_t)mumps_id->nz_rhs; ++k) {
      mumps_id->irhs_sparse[k] = (MUMPS_INT)(csc->i[k] + 1); /* row indices */
    }

    mumps_id->rhs_sparse = csc->x; /* numerical values */

    mumps_id->rhs = NV_alloc(A->size0 * csc->n);
  }
}

void NM_MUMPS_extra_display(NumericsMatrix* A) {
  DMUMPS_STRUC_C* mumps_id = NM_MUMPS_id(A);

  if (mumps_id->ICNTL(11) == 2 || mumps_id->ICNTL(11) == 1) {
    printf("MUMPS : inf norm of A is %g\n", mumps_id->RINFOG(4));
    printf("MUMPS : inf norm of x is %g\n", mumps_id->RINFOG(5));
    printf("MUMPS : component wise scaled residual %g\n", mumps_id->RINFOG(6));
    printf("MUMPS : backward error estimate omega1 %g\n", mumps_id->RINFOG(7));
    printf("MUMPS : backward error estimate omega2 %g\n", mumps_id->RINFOG(8));
    printf("MUMPS : \n");
  }

  if (mumps_id->ICNTL(11) == 1) {
    printf("MUMPS : estimate for error in solution %g\n", mumps_id->RINFOG(10));
    printf("MUMPS : condition number 1 %g\n", mumps_id->RINFOG(10));
    printf("MUMPS : condition number 2 %g\n", mumps_id->RINFOG(11));
  }
}

void NM_MUMPS_set_par(NumericsMatrix* A, int par) { NM_MUMPS_id(A)->par = par; }

void NM_MUMPS_set_sym(NumericsMatrix* A, int sym) { NM_MUMPS_id(A)->sym = sym; }

void NM_MUMPS_copy(const NumericsMatrix* A, NumericsMatrix* B) {
  if (A->sparse && A->sparse->linearSolverParams &&
      A->sparse->linearSolverParams->solver == NSM_MUMPS &&
      A->sparse->linearSolverParams->linear_solver_data) {
    /* copy id of A into B */
    DMUMPS_STRUC_C* B_id = NM_MUMPS_id(B);
    memcpy(B_id, A->sparse->linearSolverParams->linear_solver_data, sizeof(DMUMPS_STRUC_C));
  }
}
#endif
