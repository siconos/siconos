// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "NM_MUMPS.h"

#include "NM_MPI.h"
#include "NumericsMatrix.h"
#include "NumericsSparseMatrix.h"
#include "SiconosNumerics.h"
#define SIZE 3
#include <stdio.h>
#include <stdlib.h>
#ifdef SICONOS_HAS_MPI
#include <mpi.h>
#endif
#include <math.h>
int main(int argc, char* argv[]) {
  int rval = 0;
  double b[SIZE * 2];

#ifdef SICONOS_HAS_MPI
  MPI_Init(&argc, &argv);
#endif

  int rank;

#ifdef SICONOS_HAS_MPI
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
#else
  rank = 0;
#endif
  NumericsMatrix* M;

  /* unsymmetric test */
  M = NM_create(NM_SPARSE, 2, 2);

#ifdef SICONOS_HAS_MPI
  NM_MPI_set_comm(M, MPI_COMM_WORLD);
#endif
  NM_MUMPS_set_control_params(M);
  NM_triplet_alloc(M, 0);
  M->sparse->origin = NSM_TRIPLET;

  NM_MUMPS(M, -1);

#ifdef SICONOS_HAS_MPI
  if (rank == 0)
#endif
  {
    assert(rank == 0);
    NM_MUMPS_set_verbosity(M, 1);

    /*
      2*x - y = 1
      x   + y = 1
    */
    /* solution x: 2/3, y: 1/3 */

    NM_entry(M, 0, 0, 2.);
    NM_entry(M, 0, 1, -1.);
    NM_entry(M, 1, 0, 1.);
    NM_entry(M, 1, 1, 1.);

    /* solution x: 2/3, y: 1/3 */
    b[0] = 1.;
    b[1] = 1.;

    /* solution x: 1/3, y: -1/3 */
    b[2] = 1.;
    b[3] = 0.;

    NM_MUMPS_set_matrix(M);
    NM_MUMPS_set_dense_rhs(M, 2, b);
    NM_MUMPS(M, 6);
    NM_MUMPS(M, -2);
    NM_MUMPS(M, 0);

    for (unsigned int i = 0; i < 4; ++i) {
      printf("solution b[%u] = %g\n", i, b[i]);
    }

    rval |= (fabs(b[0] - 2. / 3.) > 1e-7);
    rval |= (fabs(b[1] - 1. / 3.) > 1e-7);

    rval |= (fabs(b[2] - 1. / 3.) > 1e-7);
    rval |= (fabs(b[3] + 1. / 3.) > 1e-7);
  }

  NM_clear(M);

  /* symmetric test */
  M = NM_create(NM_SPARSE, 3, 3);

#ifdef SICONOS_HAS_MPI
  NM_MPI_set_comm(M, MPI_COMM_WORLD);
#endif
  NM_MUMPS_set_control_params(M);
  NM_triplet_alloc(M, 0);
  M->sparse->origin = NSM_TRIPLET;
  NM_MUMPS_set_sym(M, 1);

  NM_MUMPS(M, -1);

#ifdef SICONOS_HAS_MPI
  if (rank == 0)
#endif
  {
    assert(rank == 0);
    NM_MUMPS_set_verbosity(M, 1);

    /*
      M=[[1, 0, 0],
         [0, 1, .5],
         [0, .5, 1]]

      b=[1, 1, 1]
    */

    NM_entry(M, 0, 0, 1.);
    NM_entry(M, 1, 1, 1.);
    NM_entry(M, 2, 1, 0.5);
    /*    NM_entry(M, 1, 2, 0.5);*/
    NM_entry(M, 2, 2, 1.);

    /*    NM_display(M);*/

    /* solution: [1, 2/3, 2/3] */
    b[0] = 1.;
    b[1] = 1.;
    b[2] = 1.;

    /* solution: [1, -2/3, 4/3] */
    b[3] = 1.;
    b[4] = 0.;
    b[5] = 1.;

    NM_MUMPS_set_matrix(M);
    NM_MUMPS_set_dense_rhs(M, 2, b);
    NM_MUMPS(M, 6);
    NM_MUMPS(M, -2);
    NM_MUMPS(M, 0);

    for (unsigned int i = 0; i < 6; ++i) {
      printf("solution b[%u] = %g\n", i, b[i]);
    }

    rval |= (fabs(b[0] - 1.) > 1e-7);
    rval |= (fabs(b[1] - 2. / 3.) > 1e-7);
    rval |= (fabs(b[2] - 2. / 3.) > 1e-7);

    rval |= (fabs(b[3] - 1) > 1e-7);
    rval |= (fabs(b[4] + 2. / 3.) > 1e-7);
    rval |= (fabs(b[5] - 4. / 3.) > 1e-7);
  }

  /* orderings honoured by this MUMPS (probe) and the ordering chosen by numerics */
  if (rank == 0) {
    const char* names[] = {"AMD", "", "AMF", "SCOTCH", "PORD", "METIS", "QAMD"};
    for (int o = 0; o <= 6; o++)
      if (o != 1)
        printf("MUMPS ordering %s: %s\n", names[o],
               NM_MUMPS_ordering_is_available(o) ? "available" : "not available");
    /* built in every MUMPS */
    if (!NM_MUMPS_ordering_is_available(0) || !NM_MUMPS_ordering_is_available(2) ||
        !NM_MUMPS_ordering_is_available(6))
      rval = 1;
    int small = NM_MUMPS_default_ordering(10);
    int large = NM_MUMPS_default_ordering(NM_MUMPS_METIS_MIN_SIZE);
    printf("ordering chosen: n = 10 -> %d, n = %d -> %d\n", small, NM_MUMPS_METIS_MIN_SIZE,
           large);
    if (small != NM_MUMPS_ORDERING_DEFAULT ||
        large != (NM_MUMPS_ordering_is_available(5) ? 5 : NM_MUMPS_ORDERING_DEFAULT))
      rval = 1;
  }

  NM_clear(M);
  free(M);

#ifdef SICONOS_HAS_MPI
  MPI_Finalize();
#endif

  return (rval);
}
