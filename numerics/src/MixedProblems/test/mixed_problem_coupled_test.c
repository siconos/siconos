// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*
 * Coupled contact + plasticity problems with manufactured solutions. For each element a
 * state is chosen and (z_e, w_e) built from the definitions of the laws (independently of
 * the library), then q = w - M z for a coupled non-symmetric M (positive definite symmetric
 * part): the mixed NSGS and the global Newton must recover z.
 *  - friction 2D and 3D contacts: open (z = 0, w_N > 0), stick (z inside the cone, w = 0),
 *    slide (z = z_N (1, mu t), w = lambda (0, -t): w + mu |w_T| e_N = lambda (mu, -t) on the
 *    boundary of the dual cone);
 *  - Drucker-Prager with dilatancy and cohesion, Cartesian coordinates (Mandel): elastic
 *    (inside, w = 0) or plastic (sigma_c = (s, (eta s + c) t), w_c = lambda (eta - theta,
 *    -t)), z = P^T sigma_c, w = P^T w_c (P orthogonal);
 *  - Von Mises plane stress, Voigt coordinates: elastic or plastic (s on the plane stress
 *    yield surface, w = -lambda grad(f^2/2)(s)).
 * Dense and sparse M.
 */

#include "MixedProblems_nsn.h"
#include "mixed_test_tools.h"

static int failures = 0;

static void check(int ok, const char* what, double value) {
  printf("  %-66s %12.4e  %s\n", what, value, ok ? "ok" : "FAILURE");
  if (!ok) failures++;
}

static double uniform(void) { return 2. * rand() / RAND_MAX - 1.; }

enum { NF2 = 3, NF3 = 3, NDP = 4, NVM = 4 };
enum { N = 2 * NF2 + 3 * NF3 + 3 * NDP + 3 * NVM };
static const int R_F3 = 2 * NF2, R_DP = 2 * NF2 + 3 * NF3, R_VM = 2 * NF2 + 3 * NF3 + 3 * NDP;

typedef struct {
  double mu2[NF2], mu3[NF3], eta[NDP], theta[NDP], coh[NDP], sigma_y[NVM];
  double z[N], w[N];
} Manufactured;

/* Mandel: sigma_c = P s, P orthogonal: s = P^T sigma_c, w_s = P^T w_c */
static void mandel_from_cone(const double c[3], double s[3]) {
  const double h = M_SQRT1_2;
  s[0] = -h * c[0] + h * c[1];
  s[1] = -h * c[0] - h * c[1];
  s[2] = c[2];
}

static void manufacture(Manufactured* m) {
  srand(21);
  int state = 0; /* cycles through the states of the elements */
  for (int e = 0; e < NF2; e++, state++) {
    double* z = m->z + 2 * e;
    double* w = m->w + 2 * e;
    double mu = m->mu2[e] = 0.2 + 0.1 * e;
    double t = (e % 2) ? 1. : -1., zn = 0.5 + 0.3 * e, lambda = 0.4;
    switch (state % 3) {
      case 0: /* open */
        z[0] = z[1] = 0.;
        w[0] = 0.3, w[1] = 0.2 * uniform();
        break;
      case 1: /* stick */
        z[0] = zn, z[1] = 0.5 * mu * zn * t;
        w[0] = w[1] = 0.;
        break;
      default: /* slide */
        z[0] = zn, z[1] = mu * zn * t;
        w[0] = 0., w[1] = -lambda * t;
    }
  }
  for (int e = 0; e < NF3; e++, state++) {
    double* z = m->z + R_F3 + 3 * e;
    double* w = m->w + R_F3 + 3 * e;
    double mu = m->mu3[e] = 0.3;
    double phi = 1.0 + e, t[2] = {cos(phi), sin(phi)}, zn = 0.8, lambda = 0.5;
    switch (state % 3) {
      case 0:
        z[0] = z[1] = z[2] = 0.;
        w[0] = 0.4, w[1] = 0.1, w[2] = -0.2;
        break;
      case 1:
        z[0] = zn, z[1] = 0.3 * mu * zn * t[0], z[2] = 0.3 * mu * zn * t[1];
        w[0] = w[1] = w[2] = 0.;
        break;
      default:
        z[0] = zn, z[1] = mu * zn * t[0], z[2] = mu * zn * t[1];
        w[0] = 0., w[1] = -lambda * t[0], w[2] = -lambda * t[1];
    }
  }
  for (int e = 0; e < NDP; e++) {
    double eta = m->eta[e] = 0.4 + 0.05 * e, theta = m->theta[e] = 0.1 * (e % 2),
           c = m->coh[e] = 0.05 * e;
    double phi = 0.5 + e, t[2] = {cos(phi), sin(phi)}, s = 1.0 + 0.2 * e, lambda = 0.3;
    double sc[3], wc[3];
    if (e % 2 == 0) { /* elastic: strictly inside */
      sc[0] = s, sc[1] = 0.5 * (eta * s + c) * t[0], sc[2] = 0.5 * (eta * s + c) * t[1];
      wc[0] = wc[1] = wc[2] = 0.;
    } else { /* plastic */
      sc[0] = s, sc[1] = (eta * s + c) * t[0], sc[2] = (eta * s + c) * t[1];
      wc[0] = lambda * (eta - theta), wc[1] = -lambda * t[0], wc[2] = -lambda * t[1];
    }
    mandel_from_cone(sc, m->z + R_DP + 3 * e);
    mandel_from_cone(wc, m->w + R_DP + 3 * e);
  }
  for (int e = 0; e < NVM; e++) {
    double sy = m->sigma_y[e] = 1.0 + 0.5 * e;
    double* z = m->z + R_VM + 3 * e;
    double* w = m->w + R_VM + 3 * e;
    double targets[4][3] = {
        {1., 0., 0.}, {1., 1., 0.}, {0., 0., 1. / sqrt(3.)}, {0.3, -0.2, 0.1}};
    for (int i = 0; i < 3; i++) z[i] = sy * targets[e][i]; /* Voigt (sxx, syy, sxy) */
    double lambda = (e == 3) ? 0. : 0.5;                   /* the last one is elastic */
    w[0] = -lambda * (z[0] - 0.5 * z[1]);
    w[1] = -lambda * (z[1] - 0.5 * z[0]);
    w[2] = -lambda * 3. * z[2];
  }
}

static MixedProblem* coupled(Manufactured* m, NumericsMatrix* NM, double* q) {
  MixedProblem* problem = mixedProblem_new_with_data(4, NM, q);
  mixedProblem_set_block(problem, 0, 0, 2, NF2, MIXED_MODEL_FRICTION_2D);
  mixedProblem_set_friction2d_params(problem, 0, m->mu2);
  mixedProblem_set_block(problem, 1, R_F3, 3, NF3, MIXED_MODEL_FRICTION_3D);
  mixedProblem_set_friction3d_params(problem, 1, m->mu3);
  mixedProblem_set_block(problem, 2, R_DP, 3, NDP, MIXED_MODEL_DRUCKER_PRAGER);
  mixedProblem_set_druckerprager_params(problem, 2, m->eta, m->theta);
  mixedProblem_set_druckerprager_cohesion(problem, 2, m->coh);
  mixedProblem_set_stress_coordinates(problem, 2,
                                      PLASTICITY_STRESS_COORDINATES_CARTESIAN_MANDEL);
  mixedProblem_set_block(problem, 3, R_VM, 3, NVM, MIXED_MODEL_VON_MISES);
  mixedProblem_set_vonmises_params(problem, 3, m->sigma_y);
  mixedProblem_set_vonmises_hypothesis(problem, 3, PLASTICITY_VONMISES_PLANE_STRESS);
  mixedProblem_set_stress_coordinates(problem, 3,
                                      PLASTICITY_STRESS_COORDINATES_CARTESIAN_VOIGT);
  return problem;
}

static void test_manufactured(NM_types storage) {
  printf(
      "=== Friction 2D/3D + Drucker-Prager (Mandel, cohesion) + Von Mises plane stress "
      "(Voigt), %s M ===\n",
      storage == NM_SPARSE ? "sparse" : "dense");
  Manufactured m;
  manufacture(&m);
  double Md[N * N], q[N];
  for (int j = 0; j < N; j++)
    for (int i = 0; i < N; i++) Md[i + j * N] = 0.06 * uniform();
  for (int i = 0; i < N; i++) Md[i + i * N] += 1.5;
  for (int i = 0; i < N; i++) {
    q[i] = m.w[i];
    for (int j = 0; j < N; j++) q[i] -= Md[i + j * N] * m.z[j];
  }
  NumericsMatrix* D = NM_create_with_data(NM_DENSE, N, N, Md);
  NumericsMatrix* NM = (storage == NM_SPARSE) ? NM_copy_to_sparse(D, 0.) : NM_copy(D);
  D->dense = NULL;
  NM_free(D);
  MixedProblem* problem = coupled(&m, NM, q);

  for (int nsn = 0; nsn < 2; nsn++) {
    double z[N] = {0.}, w[N];
    SolverOptions* options = (SolverOptions*)malloc(sizeof(SolverOptions));
    if (nsn)
      mixedProblem_NSN_set_default_solver_options(problem, options);
    else
      mixedProblem_NSGS_set_default_solver_options(problem, options);
    options->dparam[SICONOS_MIXED_DPARAM_TOL] = 1e-13;
    int info = mixedProblem_driver(problem, z, w, options);
    printf("  %s: info = %d, iterations = %d, error = %.3e\n", nsn ? "Newton" : "NSGS  ", info,
           options->iparam[SICONOS_MIXED_IPARAM_ITER_DONE],
           options->dparam[SICONOS_MIXED_DPARAM_RESIDU]);
    solver_options_delete(options);
    check(info == 0, nsn ? "Newton converged" : "NSGS converged", 0.);
    double d = dist2(N, z, m.z) / norm2(N, m.z);
    check(d < 1e-10, "manufactured solution recovered (relative)", d);
    double dw = dist2(N, w, m.w) / norm2(N, m.w);
    check(dw < 1e-10, "manufactured w recovered (relative)", dw);
  }
  mixedProblem_free(problem);
  NM_free(NM);
  printf("\n");
}

int main(void) {
  test_manufactured(NM_DENSE);
  test_manufactured(NM_SPARSE);
  printf("%d check(s) FAILED\n", failures);
  return failures ? 1 : 0;
}
