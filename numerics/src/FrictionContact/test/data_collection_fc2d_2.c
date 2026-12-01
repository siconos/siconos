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
  data_collection_1[n_data++] = "./data/FrictionContactProblem00374.dat";
  data_collection_1[n_data++] = "./data/FrictionContactProblem00394.dat";

  /* ## test 2D sparse on 4 differents files */
  /* left out to keep the test under 1 s (LEMKE: ~0.6 s, 650-760 pivots; 00727 is in
     data_collection_fc2d_1.c) */
  /* data_collection_1[n_data++] = "./data/FrictionContactProblem00727.dat"; */
  data_collection_1[n_data++] = "./data/FrictionContactProblem00031.dat";
  data_collection_1[n_data++] = "./data/FrictionContactProblem00071.dat";
  /* left out to keep the test under 1 s (LEMKE: ~0.6 s, 650-760 pivots; 00727 is in
     data_collection_fc2d_1.c) */
  /* data_collection_1[n_data++] = "./data/FrictionContactProblem00237.dat"; */ /* 5 */

  data_collection_1[n_data++] = "./data/FC2D_SliderCrankLagrangian00000.dat";
  data_collection_1[n_data++] = "./data/FC2D_SliderCrankLagrangian00001.dat";
  data_collection_1[n_data++] = "---";

  return data_collection_1;
}
