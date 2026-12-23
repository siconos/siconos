// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/* The IPM solvers refuse frictionless contacts (gfc3d_ipm_refuse_frictionless): their
 * rescaling onto the self-dual second-order cone degenerates when mu = 0. Two particles (3
 * translations each, M = I) pushed onto a plane by q, one contact each (frame = canonical
 * basis, H = I, b = 0):
 * 1. mu = (0.3, 0.3): solved (info 0, error <= tol);
 * 2. mu = (0, 0) and 3. mu = (0.3, 0): refused, info 1, no iteration, without changing r.
 * For each IPM solver of the driver: IPM_FP, IPM_SNM, IPM_SNM_PROX, IPM_SNM_WR, IPM_ANM.
 */

#include <math.h>    // for isfinite
#include <stdio.h>   // for printf
#include <stdlib.h>  // for calloc

#include "FrictionContact_options.h"  // for the solver ids
#include "GlobalFrictionContactProblem.h"
#include "NonSmoothDrivers.h"  // for gfc3d_driver
#include "NumericsMatrix.h"
#include "SolverOptions.h"
#include "gfc3d_Solvers.h"
#include "numerics_verbose.h"

#define NC 2
#define ND (3 * NC)

static GlobalFrictionContactProblem* particles(double mu0, double mu1) {
  GlobalFrictionContactProblem* p = globalFrictionContactProblem_new();
  p->dimension = 3;
  p->numberOfContacts = NC;
  p->M = NM_create_with_data(NM_DENSE, ND, ND, calloc(ND * ND, sizeof(double)));
  p->H = NM_create_with_data(NM_DENSE, ND, ND, calloc(ND * ND, sizeof(double)));
  for (int i = 0; i < ND; i++) {
    p->M->dense[i + ND * i] = 1.0;
    p->H->dense[i + ND * i] = 1.0;
  }
  p->q = (double*)calloc(ND, sizeof(double));
  p->b = (double*)calloc(ND, sizeof(double));
  p->mu = (double*)calloc(NC, sizeof(double));
  for (int c = 0; c < NC; c++) {
    p->q[3 * c] = -1.0 - c;      /* pushed onto the plane */
    p->q[3 * c + 1] = 0.1;       /* tangential load inside the cone for mu = 0.3 */
    p->q[3 * c + 2] = -0.05 * c; /* (sticking) */
  }
  p->mu[0] = mu0;
  p->mu[1] = mu1;
  return p;
}

static int run(int solver_id, const char* name) {
  const double mus[3][2] = {{0.3, 0.3}, {0.0, 0.0}, {0.3, 0.0}};
  int fail = 0;
  for (int k = 0; k < 3; k++) {
    GlobalFrictionContactProblem* p = particles(mus[k][0], mus[k][1]);
    SolverOptions* options = solver_options_create(solver_id);
    options->dparam[SICONOS_DPARAM_TOL] = 1e-10;
    double r[ND], u[ND], v[ND];
    for (int i = 0; i < ND; i++) r[i] = u[i] = v[i] = 0.0;
    const int info = gfc3d_driver(p, r, u, v, options);
    const int iter = options->iparam[SICONOS_IPARAM_ITER_DONE];
    const double err = options->dparam[SICONOS_DPARAM_RESIDU];
    int ok;
    if (k == 0) {
      ok = info == 0 && err <= 1e-10;
    } else {
      ok = info == 1 && iter == 0 && !isfinite(err);
      for (int i = 0; i < ND; i++) ok &= r[i] == 0.0;
    }
    printf("%-22s mu = (%.1f, %.1f): info %d, %3d iterations, error %.1e %s\n", name,
           mus[k][0], mus[k][1], info, iter, err, ok ? "ok" : "FAILED");
    fail |= !ok;
    solver_options_delete(options);
    globalFrictionContactProblem_free(p);
  }
  return fail;
}

int main(void) {
  int fail = 0;
  fail |= run(SICONOS_GLOBAL_FRICTION_3D_IPM_FP, "GFC3D_IPM_FP");
  fail |= run(SICONOS_GLOBAL_FRICTION_3D_IPM_SNM, "GFC3D_IPM_SNM");
  fail |= run(SICONOS_GLOBAL_FRICTION_3D_IPM_SNM_PROX, "GFC3D_IPM_SNM_PROX");
  fail |= run(SICONOS_GLOBAL_FRICTION_3D_IPM_SNM_WR, "GFC3D_IPM_SNM_WR");
  fail |= run(SICONOS_GLOBAL_FRICTION_3D_IPM_ANM, "GFC3D_IPM_ANM");
  return fail;
}
