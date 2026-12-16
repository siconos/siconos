// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/* gfc3d_check_existence on small problems with a known margin eta (one sphere, translations
 * only, M = m I, contact frames (n, t1, t2) as columns of H; P = diag(1, mu, mu)):
 * 1. sphere on a plane, b = 0: v = e_z / sqrt(m), eta = 1 / sqrt(m) (strictly feasible);
 * 2. sphere between two parallel planes, b = 0: jammed, self-stress r_N = (1/2, 1/2);
 * 3. sphere in a wedge, normals tilted by theta = 60 degrees from the vertical, b = 0:
 *    eta = (cos theta - mu sin theta) / sqrt(m) when mu < cot theta (v vertical), jammed
 *    otherwise (the wall forces balance with friction within the cone);
 * 4. case 2 with open gaps b_N = (1, 1): strictly feasible with tau > 0 (v = 0): sigma =
 *    sqrt(2 / m), beta = |P b|^2 / sigma^2, tau = 1 / sqrt(beta), eta = tau = sigma / sqrt(2).
 * Checks: status, eta_lower <= eta <= eta_upper (up to 1e-8) with relative bracket 1e-6, and
 * for jammed problems a certificate r in K with |H r|_{M^-1} ~ 0, sum r_N = 1 and b^T r <= 0.
 */

#include <math.h>    // for fabs, sqrt
#include <stdio.h>   // for printf
#include <stdlib.h>  // for calloc

#include "GlobalFrictionContactProblem.h"
#include "NumericsMatrix.h"
#include "gfc3d_existence.h"

/* one sphere (3 translations, M = mass I, dense) with nc contacts given by their normals n;
 * t1 = normalized (e_y x n) (e_x x n if n is vertical), t2 = n x t1 */
static GlobalFrictionContactProblem* sphere_problem(int nc, const double (*normals)[3],
                                                    double mass, double mu, const double* b) {
  GlobalFrictionContactProblem* p = globalFrictionContactProblem_new();
  p->dimension = 3;
  p->numberOfContacts = nc;
  p->M = NM_create_with_data(NM_DENSE, 3, 3, calloc(9, sizeof(double)));
  for (int i = 0; i < 9; i++) p->M->dense[i] = (i % 4 == 0) ? mass : 0.0;
  p->H = NM_create_with_data(NM_DENSE, 3, 3 * nc, calloc((size_t)(9 * nc), sizeof(double)));
  for (int c = 0; c < nc; c++) {
    const double* n = normals[c];
    double t1[3];
    if (fabs(n[0]) + fabs(n[1]) < 1e-12) { /* e_x x n = (0, -n_z, n_y) */
      t1[0] = 0.0;
      t1[1] = -n[2];
      t1[2] = n[1];
    } else { /* e_y x n = (n_z, 0, -n_x) */
      t1[0] = n[2];
      t1[1] = 0.0;
      t1[2] = -n[0];
    }
    const double s = sqrt(t1[0] * t1[0] + t1[1] * t1[1] + t1[2] * t1[2]);
    for (int i = 0; i < 3; i++) t1[i] /= s;
    const double t2[3] = {n[1] * t1[2] - n[2] * t1[1], n[2] * t1[0] - n[0] * t1[2],
                          n[0] * t1[1] - n[1] * t1[0]};
    for (int i = 0; i < 3; i++) {
      p->H->dense[i + 3 * (3 * c)] = n[i];
      p->H->dense[i + 3 * (3 * c + 1)] = t1[i];
      p->H->dense[i + 3 * (3 * c + 2)] = t2[i];
    }
  }
  p->q = (double*)calloc(3, sizeof(double));
  p->b = (double*)calloc((size_t)(3 * nc), sizeof(double));
  if (b)
    for (int i = 0; i < 3 * nc; i++) p->b[i] = b[i];
  p->mu = (double*)malloc((size_t)nc * sizeof(double));
  for (int c = 0; c < nc; c++) p->mu[c] = mu;
  return p;
}

/* checks one case; eta < 0: jammed expected */
static int check(const char* name, GlobalFrictionContactProblem* p, double eta,
                 double tau_min) {
  gfc3d_existence_options options;
  gfc3d_existence_options_default(&options);
  gfc3d_existence_result res;
  int info = gfc3d_check_existence(p, &options, &res);
  int ok = (info == 0);
  printf(
      "%-34s status %d eta in [%.9e, %.9e] (expected %s%.9e) tau %.3e, %d iterations, "
      "certificate %.1e, b.r %.1e, support %d\n",
      name, res.status, res.eta_lower, res.eta_upper, eta < 0 ? "jammed, " : "",
      eta < 0 ? 0.0 : eta, res.tau, res.iterations, res.certificate_residual, res.b_dot_r,
      res.support);
  if (eta >= 0.0) {
    ok = ok && res.status == GFC3D_EXISTENCE_STRICTLY_FEASIBLE;
    /* 1e-8: sigma (power iteration, relative 1e-8) enters beta in case 4 */
    ok = ok && res.eta_lower <= eta * (1.0 + 1e-8) && eta <= res.eta_upper * (1.0 + 1e-8);
    ok = ok && res.eta_upper - res.eta_lower <= 1e-6 * res.eta_upper;
    ok = ok && res.tau >= tau_min;
  } else {
    ok = ok && res.status == GFC3D_EXISTENCE_JAMMED;
    /* certificate: r in K (original variables), sum r_N = 1, |H r|_{M^-1} small, b.r <= 0 */
    double sn = 0.0;
    for (int c = 0; c < p->numberOfContacts; c++) {
      const double* r = &res.r[3 * c];
      sn += r[0];
      ok = ok && r[0] * p->mu[c] >= sqrt(r[1] * r[1] + r[2] * r[2]) * (1.0 - 1e-12);
    }
    ok = ok && fabs(sn - 1.0) <= 1e-12 && res.certificate_residual <= 1e-8 &&
         res.b_dot_r <= 1e-12;
  }
  if (!ok) printf("  FAILED\n");
  gfc3d_existence_result_free(&res);
  globalFrictionContactProblem_free(p);
  return ok ? 0 : 1;
}

int main(void) {
  int failures = 0;
  const double up[1][3] = {{0.0, 0.0, 1.0}};
  const double walls[2][3] = {{0.0, 0.0, 1.0}, {0.0, 0.0, -1.0}};
  const double theta = M_PI / 3.0, s = sin(theta), c = cos(theta);
  const double wedge[2][3] = {{-s, 0.0, c}, {s, 0.0, c}};

  failures += check("1. sphere on a plane", sphere_problem(1, up, 4.0, 0.5, NULL), 0.5, 0.0);
  failures += check("2. sphere between two planes", sphere_problem(2, walls, 1.0, 0.5, NULL),
                    -1.0, 0.0);
  failures += check("3a. wedge, mu = 0.3 < cot(theta)",
                    sphere_problem(2, wedge, 2.0, 0.3, NULL), (c - 0.3 * s) / sqrt(2.0), 0.0);
  failures += check("3b. wedge, mu = 0.8 > cot(theta)",
                    sphere_problem(2, wedge, 2.0, 0.8, NULL), -1.0, 0.0);
  const double gaps[6] = {1.0, 0.0, 0.0, 1.0, 0.0, 0.0};
  /* m = 1, mu = 0.5: sigma = sqrt(2), |P b| = sqrt(2), beta = 1, tau = 1, eta = 1 */
  failures +=
      check("4. two planes, open gaps", sphere_problem(2, walls, 1.0, 0.5, gaps), 1.0, 0.5);
  printf("%d failure(s)\n", failures);
  return failures;
}
