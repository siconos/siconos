// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include <stdlib.h>  // for malloc

#include "test_utils.h"  // for data_collection

const char** data_collection() {
  int n_data_1 = 150;

  const char** data_collection_1 = (const char**)malloc(n_data_1 * sizeof(const char*));
  int n_data = 0;
  data_collection_1[n_data++] = "./data/Box_Stacks-i0122-82-5.hdf5";
  data_collection_1[n_data++] = "./data/Spheres-i099-356-679.hdf5";
  /* LMA benchmark (FEM block on a plane, 3D, nx 16, 1 layer, case 1 of Table 1), from
   * siconos-tutorials friction_contact_solvers/lma_benchmark.c --fclib */
  data_collection_1[n_data++] = "./data/LMA_block-ndof-2178-nc-32-1.hdf5";
  data_collection_1[n_data++] = "---";
  return data_collection_1;
}
