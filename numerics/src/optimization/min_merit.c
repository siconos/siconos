// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "min_merit.h"

#include <stdio.h>  // for NULL

#include "NumericsMatrix.h"  // for NumericsMatrix
#include "NumericsVector.h"
#include "SiconosBlas.h"  // for cblas_dcopy
#include "assert.h"       // for assert
#include "numerics_errors.h"

void F_min(int n1, int n2, double* restrict z, double* restrict F, double* restrict Fmin) {
  assert(z);
  assert(F);
  assert(Fmin);

  for (int i = 0; i < n1; ++i) {
    Fmin[i] = F[i];
  }
  for (int i = n1; i < n1 + n2; ++i) {
    Fmin[i] = z[i] <= F[i] ? z[i] : F[i];
  }
}

void Jac_F_min(int n1, int n2, double* restrict z, double* restrict F,
               NumericsMatrix* restrict nabla_F, NumericsMatrix* restrict H) {
  double* nabla_F_dense = nabla_F->dense;
  double* H_dense = H->dense;

  int n = n1 + n2;
  if (n1 > 0) {
    // printf("Jac_F_min: mixed case has to validated -- xhub\n");
    NV_copy(n * n, nabla_F_dense, H_dense);
  }
  // Facchinei--Pang p. 660 and 661
  // i \in alpha if F_i > z_i
  // i \in beta if F_i == z_i
  // i \in gamma if F_i < z_i
  // We made the choice here to have the trivial case z_i + d_i = 0 for alpha U
  // beta. See Facchinei--Pang for more details
  //
  // TODO implement sparse version where the trivial case can be fully exploited
  for (int i = n1; i < n; ++i) {
    if (z[i] <= F[i])  // i in beta U alpha
    {
      for (int j = 0; j < n; ++j) {
        H_dense[j * n + i] = 0.0;
      }
      H_dense[i * n + i] = 1.0;

    } else  // i in gamma
    {
      for (int j = 0; j < n; ++j) {
        H_dense[j * n + i] = nabla_F_dense[j * n + i];
      }
    }
  }
}
