// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include <stdlib.h>  // for malloc

#include "test_utils.h"  // for data_collection

/* Mixed problems dumped from the FEM example BlockOnRoughFloor (siconos-tutorials,
   mechanics/FEM/Plasticity/BlockOnRoughFloor, Plasticity::setProblemDump): elasto-plastic
   block between a rigid platen and a rough floor; FRICTION_2D (34 contacts) + DRUCKER_PRAGER
   with cohesion (256 T3 elements), 836 unknowns, non-symmetric sparse M. See
   test_block_on_rough_floor_solutions.c. */
const char** data_collection() {
  int n_data_max = 10;
  const char** data_collection_1 = (const char**)malloc(n_data_max * sizeof(const char*));
  int n_data = 0;
  /* mu = mu_top = 0.3, step 10: stick and slip on both faces, plastic zone spreading */
  data_collection_1[n_data++] = "./data/mixed_block_on_rough_floor_mu0.3_10.dat";
  /* mu = mu_top = 0, step 30: collapse load, free mechanism */
  data_collection_1[n_data++] = "./data/mixed_block_on_rough_floor_mu0_30.dat";
  /* mu = 0.3, mu_top = 10, step 20: sticking platen */
  data_collection_1[n_data++] = "./data/mixed_block_on_rough_floor_mutop10_20.dat";
  data_collection_1[n_data++] = "---";
  return data_collection_1;
}
