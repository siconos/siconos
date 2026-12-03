// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef NM_MUMPS_h
#define NM_MUMPS_h

#ifdef WITH_MUMPS
#if defined(__cplusplus)
extern "C" {
#endif

#include <dmumps_c.h>

#include "NumericsFwd.h"  // for NumericsMatrix

#ifndef MUMPS_INT
#define MUMPS_INT int
#endif

#define JOB_INIT -1
#define JOB_END -2
#define USE_COMM_WORLD -987654
#define ICNTL(I) icntl[(I) - 1]
#define CNTL(I) cntl[(I) - 1]
#define RINFOG(I) rinfog[(I) - 1]

void NM_MUMPS_set_irn_jcn(NumericsMatrix* A);

/** Get (and create if necessary) the config data for MUMPS.
 *
 *  \param A, the matrix to be factorized.
 */
DMUMPS_STRUC_C* NM_MUMPS_id(NumericsMatrix* A);

/** Set the config data for MUMPS.
 *
 *  \param A the matrix,
 *  \param id the config data,
 *  \return the DMUMPS_STRUC_C config.
 */
void NM_MUMPS_set_id(NumericsMatrix* A, DMUMPS_STRUC_C* id);

/** Set control parameters (mpi communicator, verbosity).
 *
 *  \param A, the matrix holding the MUMPS config.
 */
void NM_MUMPS_set_control_params(NumericsMatrix* A);

/** Set control of parallelism.
 *
 *  \param A, the matrix holding the MUMPS config,
 *  \param par, value of MUMPS par, see MUMPS documentation.
 */
void NM_MUMPS_set_par(NumericsMatrix* A, int par);

/** Set matrix symetry.
 *
 *  \param A, the matrix holding the MUMPS config,
 *  \param sym, value for matrix symmetry, see MUMPS documentation.
 */
void NM_MUMPS_set_sym(NumericsMatrix* A, int sym);

/** Set icntl control.
 *
 *  \param A, the matrix holding the MUMPS config,
 *  \param index, the fortran index in the icntl array,
 *  \param val, the new integer value.
 */
void NM_MUMPS_set_icntl(NumericsMatrix* A, unsigned int index, int val);

/** Return icntl value.
 *
 *  \param A, the matrix holding the MUMPS config,
 *  \param index, the FORTRAN index in the icntl array,
 *  \return the ICNTL(index) value.
 */
int NM_MUMPS_icntl(NumericsMatrix* A, unsigned int index);

/** Set cntl control.
 *
 *  \param A, the matrix holding the MUMPS config,
 *  \param index, the FORTRAN index in the cntl array,
 *  \param val the new double value.
 */
void NM_MUMPS_set_cntl(NumericsMatrix* A, unsigned int index, double val);

/** Return cntl value.
 *
 *  \param A, the matrix holding the MUMPS config,
 *  \param index, the FORTRAN index in the cntl array.
 *  \return the CNTL(index) value.
 */
double NM_MUMPS_cntl(NumericsMatrix* A, unsigned int index);

/** Set matrix before factorization.
 *
 *  \param A, the matrix holding the MUMPS config,
 *  \param nrhs, the number of right hand side.
 *  \param b, a pointer on double values of the right hand side.
 */
void NM_MUMPS_set_matrix(NumericsMatrix* A);

/** Set dense right hand side.
 *
 *  \param A, the matrix holding the MUMPS config,
 *  \param nrhs, the number of right hand side.
 *  \param b, a pointer on double values of the right hand side.
 */
void NM_MUMPS_set_dense_rhs(NumericsMatrix* A, unsigned int nrhs, double* b);

/** Set sparse right hand side.
 *
 *  \param A, the matrix holding the MUMPS config,
 *  \param B, the matrix holding the right hand side.
 *  B is converted to csc if not already stored in this
 *  representation.
 */
void NM_MUMPS_set_sparse_rhs(NumericsMatrix* A, NumericsMatrix* B);

/** Set MUMPS verbosity (ICNTL(1)-ICNTL(4)).
 *
 *  \param A, the matrix holding the MUMPS config,
 *  \param verbosity, 0: silent; 1: error messages only; 2 or more: errors, diagnostics and
 *  the statistics of each analysis, factorization and solve (several kB per call).
 */
void NM_MUMPS_set_verbosity(NumericsMatrix* A, unsigned int verbosity);

/** Default fill-reducing ordering of numerics for MUMPS (ICNTL(7)): AMF, built in every
 *  MUMPS, the fastest of AMD / AMF / QAMD on 2D and 3D Laplacians and on the gfc2d NSN test
 *  problems (docs/devel/SPARSE_LINEAR_SOLVERS.md, "MUMPS settings"). */
#define NM_MUMPS_ORDERING_DEFAULT 2

/** Size from which METIS (ICNTL(7) = 5) is used instead of NM_MUMPS_ORDERING_DEFAULT, when
 *  the MUMPS library has it (NM_MUMPS_ordering_is_available): 1.6 times faster than AMF on
 *  a 3D Laplacian of 216 000 unknowns, slower on smaller or 2D matrices. */
#define NM_MUMPS_METIS_MIN_SIZE 100000

/** Whether the MUMPS library honours an ordering (ICNTL(7)): probed once per process by the
 *  analysis of a small matrix asking for it (MUMPS falls back to another ordering when it
 *  was built without it and reports the one used in INFOG(7)). With MPI (no probe: it
 *  would need all the processes), only the built-in orderings AMD, AMF, QAMD are reported.
 *
 *  \param ordering value of ICNTL(7): 0 AMD, 2 AMF, 3 SCOTCH, 4 PORD, 5 METIS, 6 QAMD
 *  \return 1 if available, 0 otherwise
 */
int NM_MUMPS_ordering_is_available(int ordering);

/** Ordering chosen by numerics for a matrix of size n: METIS when available and
 *  n >= NM_MUMPS_METIS_MIN_SIZE, otherwise NM_MUMPS_ORDERING_DEFAULT (AMF). Change it per
 *  matrix with NM_MUMPS_set_icntl(A, 7, value) after the initialization of the instance.
 *
 *  \param n size of the matrix
 *  \return the value of ICNTL(7)
 */
int NM_MUMPS_default_ordering(int n);

/** Settings of numerics for a MUMPS instance, to call after its initialization (job -1):
 *  verbosity (NM_MUMPS_set_verbosity) and ordering (NM_MUMPS_default_ordering).
 *
 *  \param A, the matrix holding the MUMPS config,
 *  \param verbosity, see NM_MUMPS_set_verbosity (numerics verbose).
 */
void NM_MUMPS_set_numerics_params(NumericsMatrix* A, unsigned int verbosity);

/** Set some default parameters for the solve.
 *
 *  \param A the matrix holding the MUMPS config
 */
void NM_MUMPS_set_default_params(NumericsMatrix* A);

/** Display extra information about the solve
 *
 *  \param A the matrix holding the MUMPS config
 */
void NM_MUMPS_extra_display(NumericsMatrix* A);

/** call MUMPS. If several MPI process are running, only rank=0
 *  returns after sending the job to all the process, the others will
 *  wait for other job, until job=0.
 *
 *  \param A the matrix holding the MUMPS config
 *  \param job the int that specify the MUMPS job.  job=0 makes all process return.
 */
void NM_MUMPS(NumericsMatrix* A, int job);

/** Free the config data for MUMPS
 *
 *  \param param p a pointer on the linear solver parameters
 */
void NM_MUMPS_free(void* p);

/** copy MUMPS id if compiled WITH_MUMPS, otherwise do nothing.
 *
 *  \param A the source NumericsMatrix
 *  \param B the destination NumericsMatrix
 */
void NM_MUMPS_copy(const NumericsMatrix* A, NumericsMatrix* B);

#if defined(__cplusplus)
}
#endif
#endif /* WITH_MUMPS */

#endif
