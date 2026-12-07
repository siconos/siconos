// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*!\file MixedProblem_nsn.c
 * \brief Global semi-smooth Newton method for MixedProblem (SICONOS_MIXED_NSN), the
 * generalization of plasticity_2d_nsn (PLASTICITY_2D_NSN) to the blocks of a mixed problem.
 *
 * For each element e (dimension 2 or 3), with w = M z + q,
 *
 *   Phi_e(z) = z_e - P_{K_e}(z_e - rho_e v_e(w_e)),
 *
 * - friction 2D (dimension 2): K the 2D Coulomb cone ||z_T|| <= mu z_N, v = w + mu |w_T| e_N
 *   (De Saxce); computed as the Drucker-Prager cone embedded in R^3 (zero third component);
 * - friction 3D: the Drucker-Prager cone with eta = theta = mu;
 * - Drucker-Prager: K_eta with the dilatancy theta; cohesion c by the translated cone,
 *   P_{K - a e_N}(y) = P_K(y + a e_N) - a e_N, a = c/eta;
 * - Von Mises: cylinder or ball (plane stress blocks after the change of variables of
 *   mixedProblem_driver).
 * Rolling-friction blocks are not supported (use the NSGS).
 *
 * H = (I - J_P) + blockdiag(J_P R G) M (sparse, sparsity of M), Newton direction H d = -Phi
 * (sparse LU).
 *
 * Newton systems condensed on the velocities (SICONOS_MIXED_NSN_IPARAM_NEWTON_SYSTEM, default
 * when the problem has a Schur structure M = C - B_2 A^{-1} B_1, MixedProblem::schur, built by
 * globalMixedProblem_driver; as PLASTICITY_2D_NSN, see plasticity_2d_nsn.c): H d = -Phi is the
 * Schur complement on d of
 *
 *   [ A          B_1 ] [ u ]   [  0   ]
 *   [ J_P R G B_2  D ] [ d ] = [ -Phi ],   D = (I - J_P) + J_P R G C (blocks of the elements).
 *
 * The elements E whose block D_e is well conditioned (plasticity elements, open contacts:
 * D_e = I) are eliminated, d_e = -D_e^{-1}(Phi_e + J_e (B_2 u)_e); the frictional contacts
 * have C_e = 0, so D_e = I - J_P_e is singular when they stick (J_P = I) or slide: those
 * elements K are kept, and the Newton direction solves the bordered system
 *
 *   [ A - B_1E D_E^{-1} J_E B_2E   B_1K ] [ u   ]   [ B_1E D_E^{-1} Phi_E ]
 *   [ J_K B_2K                     D_K  ] [ d_K ] = [ -Phi_K              ],
 *
 * of the size of A plus the kept unknowns (a few rows per contact), instead of the LU of H
 * whose fill is that of the reduced FEM matrix. A singular system falls back to H.
 *
 * Fixed pattern (SICONOS_MIXED_NSN_IPARAM_NEWTON_FACTORIZATION, default REUSE,
 * plasticity_nsn_velocity_matrix.h, shared with PLASTICITY_2D_NSN): every frictional contact
 * (C_e = 0) is kept, open ones (D_e = I) included, the other elements are eliminated, so that
 * K keeps its pattern from one iteration to the next. It is filled in place (a dense block
 * per element at positions computed once), equilibrated (row and column scaling by powers of
 * two: the scales of the soil, of the contacts and of a rigid footing of mass 1e16 made KLU's
 * condition estimate fall below DBL_EPSILON and reject every refactorization), and
 * refactorized with the symbolic analysis of the previous iteration (KLU: its pivots too;
 * CSparse: pivot threshold MIXED_NSN_BORDERED_PIVOT_TOL). An eliminated D_e singular or ill
 * conditioned falls back to the variable bordered system below (NEW: only the contacts with
 * a singular D_e kept, built by sparse products and factorized at each iteration).
 *
 * Continuation on q (SICONOS_MIXED_NSN_IPARAM_CONTINUATION, default on, as PLASTICITY_2D_NSN,
 * nonsmooth_newton_continuation.h): when a first solve fails, the solutions of
 * q(t) = q_0 + t (q - q_0), q_0 = -M P_K(z_warm) (w = 0, also for the De Saxcé and
 * dilatancy terms), are followed from t = 0 to 1.
 * Globalization as in plasticity_2d_nsn (options SICONOS_MIXED_NSN_*, same values as
 * PLASTICITY_NSN_*): watchdog alternating
 * phases of full Newton steps and of a merit function (QP objective with projected arc search
 * when all the elements are associated, i.e. Von Mises, Drucker-Prager with theta = 0 or
 * friction with mu = 0, and M symmetric; 1/2 ||Phi||^2 with Armijo and Levenberg-Marquardt
 * fallback otherwise). Stopping test: mixedProblem_compute_error.
 */

#include "MixedProblem_nsn.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "CSparseMatrix.h"
#include "MixedProblem.h"
#include "MixedProblem_compute_error.h"
#include "MixedProblem_nsgs.h"
#include "MixedProblems_options.h"
#include "NumericsMatrix.h"
#include "NumericsSparseMatrix.h"
#include "Plasticity_options.h"
#include "SiconosBlas.h"
#include "SolverOptions.h"
#include "naming_conventions.h"
#include "nonsmooth_newton_continuation.h"
#include "nonsmooth_newton_levenberg_marquardt.h"
#include "numerics_errors.h"
#include "numerics_verbose.h"
#include "plasticity_2d_druckerprager.h"
#include "plasticity_2d_local_newton.h"
#include "plasticity_2d_vonmises.h"
#include "plasticity_nsn_velocity_matrix.h"  // for PlasticityVelocityMatrix
#include "projection_soc.h"
#include "solver_registry.h"  // for REGISTER_SOLVER

/* the options of SICONOS_MIXED_NSN are those of PLASTICITY_2D_NSN (MixedProblems_options.h) */
_Static_assert((int)SICONOS_MIXED_NSN_IPARAM_RHO_STRATEGY == (int)PLASTICITY_NSN_RHO_STRATEGY,
               "SICONOS_MIXED_NSN_IPARAM_RHO_STRATEGY");
_Static_assert((int)SICONOS_MIXED_NSN_IPARAM_LINESEARCH_MAX_ITER ==
                   (int)PLASTICITY_NSN_LINESEARCH_MAX_ITER,
               "SICONOS_MIXED_NSN_IPARAM_LINESEARCH_MAX_ITER");
_Static_assert((int)SICONOS_MIXED_NSN_IPARAM_NEWTON_SYSTEM ==
                   (int)PLASTICITY_NSN_NEWTON_SYSTEM,
               "SICONOS_MIXED_NSN_IPARAM_NEWTON_SYSTEM");
_Static_assert((int)SICONOS_MIXED_NSN_IPARAM_CONTINUATION == (int)PLASTICITY_NSN_CONTINUATION,
               "SICONOS_MIXED_NSN_IPARAM_CONTINUATION");
_Static_assert((int)SICONOS_MIXED_NSN_IPARAM_CONTINUATION_FIRST_MAX_ITER ==
                   (int)PLASTICITY_NSN_CONTINUATION_FIRST_MAX_ITER,
               "SICONOS_MIXED_NSN_IPARAM_CONTINUATION_FIRST_MAX_ITER");
_Static_assert((int)SICONOS_MIXED_NSN_IPARAM_NEWTON_FACTORIZATION ==
                   (int)PLASTICITY_NSN_NEWTON_FACTORIZATION,
               "SICONOS_MIXED_NSN_IPARAM_NEWTON_FACTORIZATION");
_Static_assert((int)SICONOS_MIXED_NSN_NEWTON_FACTORIZATION_REUSE ==
                   (int)PLASTICITY_NSN_NEWTON_FACTORIZATION_REUSE,
               "SICONOS_MIXED_NSN_NEWTON_FACTORIZATION_REUSE");
_Static_assert((int)SICONOS_MIXED_NSN_NEWTON_FACTORIZATION_NEW ==
                   (int)PLASTICITY_NSN_NEWTON_FACTORIZATION_NEW,
               "SICONOS_MIXED_NSN_NEWTON_FACTORIZATION_NEW");
_Static_assert((int)SICONOS_MIXED_NSN_IPARAM_LM_FALLBACK == (int)PLASTICITY_NSN_LM_FALLBACK,
               "SICONOS_MIXED_NSN_IPARAM_LM_FALLBACK");
_Static_assert((int)SICONOS_MIXED_NSN_IPARAM_GLOBALIZATION ==
                   (int)PLASTICITY_NSN_GLOBALIZATION,
               "SICONOS_MIXED_NSN_IPARAM_GLOBALIZATION");
_Static_assert((int)SICONOS_MIXED_NSN_DPARAM_CONTINUATION_MIN_INCREMENT ==
                   (int)PLASTICITY_NSN_CONTINUATION_MIN_INCREMENT,
               "SICONOS_MIXED_NSN_DPARAM_CONTINUATION_MIN_INCREMENT");
_Static_assert((int)SICONOS_MIXED_NSN_DPARAM_LM_COEF == (int)PLASTICITY_NSN_LM_COEF,
               "SICONOS_MIXED_NSN_DPARAM_LM_COEF");
_Static_assert((int)SICONOS_MIXED_NSN_DPARAM_RHO_FACTOR == (int)PLASTICITY_NSN_RHO_FACTOR,
               "SICONOS_MIXED_NSN_DPARAM_RHO_FACTOR");
_Static_assert((int)SICONOS_MIXED_NSN_RHO_STRATEGY_SPECTRAL_NORM ==
                   (int)PLASTICITY_NSN_FORMULATION_RHO_STRATEGY_SPECTRAL_NORM,
               "SICONOS_MIXED_NSN_RHO_STRATEGY_SPECTRAL_NORM");
_Static_assert((int)SICONOS_MIXED_NSN_RHO_STRATEGY_INVERSE_SPECTRAL_NORM ==
                   (int)PLASTICITY_NSN_FORMULATION_RHO_STRATEGY_INVERSE_SPECTRAL_NORM,
               "SICONOS_MIXED_NSN_RHO_STRATEGY_INVERSE_SPECTRAL_NORM");
_Static_assert((int)SICONOS_MIXED_NSN_NEWTON_SYSTEM_AUTO ==
                   (int)PLASTICITY_NSN_NEWTON_SYSTEM_AUTO,
               "SICONOS_MIXED_NSN_NEWTON_SYSTEM_AUTO");
_Static_assert((int)SICONOS_MIXED_NSN_NEWTON_SYSTEM_REDUCED ==
                   (int)PLASTICITY_NSN_NEWTON_SYSTEM_REDUCED,
               "SICONOS_MIXED_NSN_NEWTON_SYSTEM_REDUCED");
_Static_assert((int)SICONOS_MIXED_NSN_NEWTON_SYSTEM_VELOCITY ==
                   (int)PLASTICITY_NSN_NEWTON_SYSTEM_VELOCITY,
               "SICONOS_MIXED_NSN_NEWTON_SYSTEM_VELOCITY");
_Static_assert((int)SICONOS_MIXED_NSN_GLOBALIZATION_WATCHDOG ==
                   (int)PLASTICITY_NSN_GLOBALIZATION_WATCHDOG,
               "SICONOS_MIXED_NSN_GLOBALIZATION_WATCHDOG");
_Static_assert((int)SICONOS_MIXED_NSN_GLOBALIZATION_MERIT ==
                   (int)PLASTICITY_NSN_GLOBALIZATION_MERIT,
               "SICONOS_MIXED_NSN_GLOBALIZATION_MERIT");
_Static_assert((int)SICONOS_MIXED_NSN_GLOBALIZATION_NONE ==
                   (int)PLASTICITY_NSN_GLOBALIZATION_NONE,
               "SICONOS_MIXED_NSN_GLOBALIZATION_NONE");

typedef enum { ELEM_CONE, ELEM_VONMISES } ElementKind;

/* largest condition number (1-norm) of a block D_e eliminated in the Newton systems on the
   velocities; the elements above (sticking or sliding contacts: D_e singular) are kept in
   the bordered system. Plasticity elements: cond(D_e) <= 2e5 on the FEM footing. */
#define MIXED_NSN_ELIMINATION_MAX_COND 1e10

/* pivot threshold of the CSparse LU of the bordered system (NM_LU_solve uses DBL_EPSILON,
   i.e. any nonzero diagonal pivot: the tiny diagonal entries of the kept contacts gave
   directions with residuals ||H d + Phi|| of 1e-3 ||Phi||) */
#ifndef MIXED_NSN_BORDERED_PIVOT_TOL
#define MIXED_NSN_BORDERED_PIVOT_TOL 0.1
#endif

/* one element of the problem */
typedef struct {
  int row, dim;
  ElementKind kind;
  double eta, theta, shift; /* cone: slope, dilatancy, cohesion translation a = c/eta */
  double sigma_y;           /* Von Mises */
  int ball;                 /* Von Mises: 1 ball, 0 cylinder */
} Element;

typedef struct {
  MixedProblem* problem;
  NumericsMatrix* M; /* sparse copy (or problem->M if already sparse) */
  int n, ne;
  Element* el;
  double* rho; /* per element */
  double* w;   /* work: M z + q */
  int reuse;   /* SICONOS_MIXED_NSN_NEWTON_FACTORIZATION_REUSE */
  /* elements for the fixed pattern: first row, dimension, kept (frictional contacts:
     C_e = 0) in the bordered system; n_kept: number of kept unknowns */
  int *el_row, *el_dim, *el_kept, n_kept;
} NSNData;

/* projection of the 3-vector y on the yield set of an element (cone translated by -shift);
 * J (column-major 3x3, may be NULL): Jacobian of the projection */
static void element_project(const Element* el, double y[3], double* J) {
  if (el->kind == ELEM_CONE) {
    y[0] += el->shift;
    if (J) plasticity_2d_DruckerPrager_projection_jacobian(y, el->eta, J);
    soc_projection_3d(y, el->eta);
    y[0] -= el->shift;
  } else {
    if (J) plasticity_2d_vonMises_projection_jacobian(el->ball, y, el->sigma_y, J);
    if (el->ball)
      plasticity_2d_projectionOnVonMisesBall(y, el->sigma_y);
    else
      plasticity_2d_projectionOnVonMises(y, el->sigma_y);
  }
}

/* Phi(z); if JP, JPRG are not NULL, the blocks J_P_e and J_P_e rho_e G_e (column-major,
 * 9 values per element, the dim x dim part used); returns ||Phi|| */
static double nsn_natural_map(NSNData* d, const double* z, double* Phi, double* JP,
                              double* JPRG) {
  cblas_dcopy(d->n, d->problem->q, 1, d->w, 1);
  NM_gemv(1.0, d->M, (double*)z, 1.0, d->w);
  double norm2 = 0.0;
  for (int e = 0; e < d->ne; e++) {
    const Element* el = &d->el[e];
    int dim = el->dim;
    const double* s = &z[el->row];
    const double* w = &d->w[el->row];
    double rho = d->rho[e];
    /* embedded in R^3 (friction 2D: zero third component) */
    double s3[3] = {s[0], s[1], dim == 3 ? s[2] : 0.0};
    double w3[3] = {w[0], w[1], dim == 3 ? w[2] : 0.0};
    double G[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1}; /* dv/dw, column-major */
    double y[3], J[9];
    if (el->kind == ELEM_CONE) {
      double nwT = sqrt(w3[1] * w3[1] + w3[2] * w3[2]);
      y[0] = s3[0] - rho * (w3[0] + el->theta * nwT);
      y[1] = s3[1] - rho * w3[1];
      y[2] = s3[2] - rho * w3[2];
      if (nwT > 0.0) {
        G[3] = el->theta * w3[1] / nwT; /* row 0, column 1 */
        G[6] = el->theta * w3[2] / nwT; /* row 0, column 2 */
      }
    } else
      for (int i = 0; i < 3; i++) y[i] = s3[i] - rho * w3[i];
    double P[3] = {y[0], y[1], y[2]};
    element_project(el, P, JP ? J : NULL);
    for (int i = 0; i < dim; i++) {
      Phi[el->row + i] = s3[i] - P[i];
      norm2 += Phi[el->row + i] * Phi[el->row + i];
    }
    if (JP) {
      memcpy(&JP[9 * e], J, 9 * sizeof(double));
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) {
          double sum = 0.0;
          for (int k = 0; k < 3; k++) sum += J[i + 3 * k] * G[k + 3 * j];
          JPRG[9 * e + i + 3 * j] = rho * sum;
        }
    }
  }
  return sqrt(norm2);
}

/* H = (I - J_P) + blockdiag(J_P R G) M (new NM_SPARSE matrix) */
static NumericsMatrix* nsn_jacobian(NSNData* d, const double* JP, const double* JPRG) {
  int n = d->n;
  NumericsMatrix* A = NM_create(NM_SPARSE, n, n); /* I - J_P */
  NumericsMatrix* B = NM_create(NM_SPARSE, n, n); /* J_P R G */
  NM_triplet_alloc(A, 9 * d->ne);
  NM_triplet_alloc(B, 9 * d->ne);
  for (int e = 0; e < d->ne; e++) {
    const Element* el = &d->el[e];
    for (int i = 0; i < el->dim; i++)
      for (int j = 0; j < el->dim; j++) {
        double a = (i == j ? 1.0 : 0.0) - JP[9 * e + i + 3 * j];
        double b = JPRG[9 * e + i + 3 * j];
        if (a != 0.0) NM_zentry(A, el->row + i, el->row + j, a, 0.0);
        if (b != 0.0) NM_zentry(B, el->row + i, el->row + j, b, 0.0);
      }
  }
  NumericsMatrix* BM = NM_multiply(B, d->M);
  NumericsMatrix* H = NM_add(1.0, A, 1.0, BM);
  NM_free(A);
  NM_free(B);
  NM_free(BM);
  return H;
}

/* inverse of the dim x dim part of A (column-major 3x3 storage), Gauss-Jordan with partial
 * pivoting; *cond = ||A||_1 ||A^-1||_1. Returns 1 if a pivot vanishes. */
static int nsn_small_inverse(int dim, const double* A, double* Ainv, double* cond) {
  double a[3][6];
  double amax = 0.0, norm = 0.0;
  for (int j = 0; j < dim; j++) {
    double col = 0.0;
    for (int i = 0; i < dim; i++) {
      a[i][j] = A[i + 3 * j];
      a[i][dim + j] = (i == j) ? 1.0 : 0.0;
      col += fabs(a[i][j]);
      if (fabs(a[i][j]) > amax) amax = fabs(a[i][j]);
    }
    if (col > norm) norm = col;
  }
  if (!(amax > 0.0)) return 1;
  for (int k = 0; k < dim; k++) {
    int p = k;
    for (int i = k + 1; i < dim; i++)
      if (fabs(a[i][k]) > fabs(a[p][k])) p = i;
    if (!(fabs(a[p][k]) > DBL_EPSILON * amax)) return 1;
    if (p != k)
      for (int j = 0; j < 2 * dim; j++) {
        double t = a[k][j];
        a[k][j] = a[p][j];
        a[p][j] = t;
      }
    double piv = a[k][k];
    for (int j = 0; j < 2 * dim; j++) a[k][j] /= piv;
    for (int i = 0; i < dim; i++)
      if (i != k) {
        double f = a[i][k];
        for (int j = 0; j < 2 * dim; j++) a[i][j] -= f * a[k][j];
      }
  }
  double norm_inv = 0.0;
  for (int k = 0; k < 9; k++) Ainv[k] = 0.0;
  for (int j = 0; j < dim; j++) {
    double col = 0.0;
    for (int i = 0; i < dim; i++) {
      Ainv[i + 3 * j] = a[i][dim + j];
      col += fabs(a[i][dim + j]);
    }
    if (col > norm_inv) norm_inv = col;
  }
  *cond = norm * norm_inv;
  return !isfinite(*cond);
}

/* add alpha * A at (r0, c0) of the triplet matrix T */
static void nsn_add_block(NumericsMatrix* T, NumericsMatrix* A, int r0, int c0, double alpha) {
  if (!A) return;
  CSparseMatrix* a = NM_csc(A);
  for (CS_INT j = 0; j < a->n; j++)
    for (CS_INT p = a->p[j]; p < a->p[j + 1]; p++)
      if (a->x[p] != 0.0) NM_zentry(T, r0 + (int)a->i[p], c0 + (int)j, alpha * a->x[p], 0.0);
}

/* LU solve K x = b (b overwritten): CSparse with the pivot threshold
 * MIXED_NSN_BORDERED_PIVOT_TOL when it is the solver of K, NM_LU_solve otherwise (KLU keeps
 * a threshold and refactorizes on a large pivot growth, see NM_KLU.c). Returns 0 on
 * success. */
static int nsn_bordered_solve(NumericsMatrix* K, double* b) {
  if (NSM_linearSolverParams(K)->solver != NSM_CSPARSE) return NM_LU_solve(K, b, 1);
  CSparseMatrix_factors* f = (CSparseMatrix_factors*)calloc(1, sizeof(CSparseMatrix_factors));
  double tol = MIXED_NSN_BORDERED_PIVOT_TOL;
  int info = !CSparseMatrix_lu_factorization(1, NM_csc(K), tol, f);
  if (!info) {
    double* x = (double*)malloc((size_t)K->size0 * sizeof(double));
    info = !CSparseMatrix_solve(f, x, b);
    free(x);
  }
  CSparseMatrix_free_lu_factors(f);
  return info;
}

/* Newton direction condensed on the velocities (see the header of this file): dir solves
 * H dir = -Phi. The elements with a well-conditioned D_e are eliminated; the others (sticking
 * or sliding contacts: D_e = I - J_P_e singular) are kept in the bordered system. Returns 0 on
 * success (*n_kept: number of kept unknowns), 1 if the system is singular. */
static int nsn_velocity_direction(NSNData* d, const double* JP, const double* JPRG,
                                  const double* Phi, double* dir, int* n_kept) {
  PlasticitySchurStructure* s = d->problem->schur;
  int n = d->n, ne = d->ne, n_v = s->n_v;
  double* Dinv = (double*)calloc((size_t)(9 * (ne > 0 ? ne : 1)), sizeof(double));
  double* Dk = (double*)calloc((size_t)(9 * (ne > 0 ? ne : 1)), sizeof(double));
  int* pos = (int*)malloc((size_t)(ne > 0 ? ne : 1) * sizeof(int)); /* -1: eliminated */
  int mk = 0;
  for (int e = 0; e < ne; e++) {
    const Element* el = &d->el[e];
    double D[9], cond = INFINITY;
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < 3; j++) {
        double jc = 0.0;
        for (int k = 0; k < 3; k++) jc += JPRG[9 * e + i + 3 * k] * s->C[9 * e + k + 3 * j];
        D[i + 3 * j] = (i == j ? 1.0 : 0.0) - JP[9 * e + i + 3 * j] + jc;
      }
    if (!nsn_small_inverse(el->dim, D, &Dinv[9 * e], &cond) &&
        cond <= MIXED_NSN_ELIMINATION_MAX_COND)
      pos[e] = -1;
    else {
      pos[e] = mk;
      mk += el->dim;
      memcpy(&Dk[9 * e], D, 9 * sizeof(double));
    }
  }
  int m = n_v + mk;
  double* u = (double*)calloc((size_t)n, sizeof(double)); /* D^-1 Phi (eliminated) */
  double* rhs = (double*)calloc((size_t)(m > 0 ? m : 1), sizeof(double));
  NumericsMatrix* Z = NM_create(NM_SPARSE, n, n);               /* D^-1 J_P R G (eliminated) */
  NumericsMatrix* S = NM_create(NM_SPARSE, n, mk > 0 ? mk : 1); /* selection of the kept */
  NumericsMatrix* JS = NM_create(NM_SPARSE, mk > 0 ? mk : 1, n); /* J_P R G (kept rows) */
  NumericsMatrix* K = NM_create(NM_SPARSE, m, m);
  NM_triplet_alloc(Z, 9 * ne);
  NM_triplet_alloc(S, mk > 0 ? mk : 1);
  NM_triplet_alloc(JS, 9 * ne);
  NM_triplet_alloc(K, 9 * ne + n_v + 1); /* grows with the blocks added */
  for (int e = 0; e < ne; e++) {
    const Element* el = &d->el[e];
    int r = el->row, dim = el->dim;
    for (int i = 0; i < dim; i++) {
      if (pos[e] < 0) {
        double sum = 0.0;
        for (int j = 0; j < dim; j++) {
          double z = 0.0;
          for (int k = 0; k < dim; k++) z += Dinv[9 * e + i + 3 * k] * JPRG[9 * e + k + 3 * j];
          if (z != 0.0) NM_zentry(Z, r + i, r + j, z, 0.0);
          sum += Dinv[9 * e + i + 3 * j] * Phi[r + j];
        }
        u[r + i] = sum;
      } else {
        NM_zentry(S, r + i, pos[e] + i, 1.0, 0.0);
        rhs[n_v + pos[e] + i] = -Phi[r + i];
        for (int j = 0; j < dim; j++) {
          if (JPRG[9 * e + i + 3 * j] != 0.0)
            NM_zentry(JS, pos[e] + i, r + j, JPRG[9 * e + i + 3 * j], 0.0);
          if (Dk[9 * e + i + 3 * j] != 0.0)
            NM_zentry(K, n_v + pos[e] + i, n_v + pos[e] + j, Dk[9 * e + i + 3 * j], 0.0);
        }
      }
    }
  }
  /* [ A - B_1 Z B_2   B_1 S ] [u_r]   [ B_1 D^-1 Phi ]
     [ J_K B_2         D_K   ] [d_K] = [ -Phi_K       ] */
  if (n_v > 0) {
    NumericsMatrix* ZB2 = NM_multiply(Z, s->B2);
    NumericsMatrix* B1ZB2 = NM_multiply(s->B1, ZB2);
    NumericsMatrix* Kv = NM_add(1.0, s->A, -1.0, B1ZB2);
    /* blocks on disjoint positions: no duplicate triplet (CSparse's LU does not sum them) */
    nsn_add_block(K, Kv, 0, 0, 1.0);
    NM_free(Kv);
    NM_free(ZB2);
    NM_free(B1ZB2);
    if (mk > 0) {
      NumericsMatrix* B1S = NM_multiply(s->B1, S);
      NumericsMatrix* JB2 = NM_multiply(JS, s->B2);
      nsn_add_block(K, B1S, 0, n_v, 1.0);
      nsn_add_block(K, JB2, n_v, 0, 1.0);
      NM_free(B1S);
      NM_free(JB2);
    }
    NM_gemv(1.0, s->B1, u, 0.0, rhs);
  }
  int info = (m == 0) ? 0 : (mk > 0) ? nsn_bordered_solve(K, rhs) : NM_LU_solve(K, rhs, 1);
  for (int i = 0; i < m && !info; i++)
    if (!isfinite(rhs[i])) info = 1;
  if (!info) {
    /* eliminated: dir_e = -D_e^-1 (Phi_e + J_e (B_2 u_r)_e); kept: d_K */
    double* v = u; /* B_2 u_r */
    if (n_v > 0)
      NM_gemv(1.0, s->B2, rhs, 0.0, v);
    else
      for (int i = 0; i < n; i++) v[i] = 0.0;
    for (int e = 0; e < ne; e++) {
      const Element* el = &d->el[e];
      int r = el->row, dim = el->dim;
      if (pos[e] >= 0) {
        for (int i = 0; i < dim; i++) dir[r + i] = rhs[n_v + pos[e] + i];
        continue;
      }
      double t[3];
      for (int i = 0; i < dim; i++) {
        double sum = Phi[r + i];
        for (int j = 0; j < dim; j++) sum += JPRG[9 * e + i + 3 * j] * v[r + j];
        t[i] = sum;
      }
      for (int i = 0; i < dim; i++) {
        double sum = 0.0;
        for (int j = 0; j < dim; j++) sum += Dinv[9 * e + i + 3 * j] * t[j];
        dir[r + i] = -sum;
      }
    }
  }
  *n_kept = mk;
  NM_free(Z);
  NM_free(S);
  NM_free(JS);
  NM_free(K);
  free(Dinv);
  free(Dk);
  free(pos);
  free(u);
  free(rhs);
  return info;
}

/* Newton direction condensed on the velocities in a fixed pattern
 * (SICONOS_MIXED_NSN_NEWTON_FACTORIZATION_REUSE, plasticity_nsn_velocity_matrix.h): every
 * frictional contact (C_e = 0) is kept in the bordered system, whether it is open (D_e = I),
 * sticking or sliding, so that the system keeps its pattern; it is assembled in place and
 * refactorized with the symbolic analysis (and with KLU the pivots) of the previous
 * iteration. The other elements are eliminated. Returns 0 on success, 1 if the system is
 * singular, 2 if the fixed pattern does not apply (an eliminated D_e singular or ill
 * conditioned): the caller then uses nsn_velocity_direction. */
static int nsn_velocity_direction_fixed(NSNData* d, const double* JP, const double* JPRG,
                                        const double* Phi, double* dir, int* n_kept) {
  PlasticitySchurStructure* s = d->problem->schur;
  int n = d->n, ne = d->ne, n_v = s->n_v;
  if (n_v == 0) return 2;
  size_t ne9 = 9 * (size_t)(ne > 0 ? ne : 1);
  double* Dinv = (double*)calloc(ne9, sizeof(double));
  double* Z = (double*)calloc(ne9, sizeof(double));
  double* Dk = (double*)calloc(ne9, sizeof(double));
  int info = 0;
  for (int e = 0; e < ne && !info; e++) {
    int dim = d->el[e].dim;
    double D[9];
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < 3; j++) {
        double jc = 0.0;
        for (int k = 0; k < 3; k++) jc += JPRG[9 * e + i + 3 * k] * s->C[9 * e + k + 3 * j];
        D[i + 3 * j] = (i == j ? 1.0 : 0.0) - JP[9 * e + i + 3 * j] + jc;
      }
    if (d->el_kept[e]) {
      memcpy(&Dk[9 * e], D, 9 * sizeof(double));
      continue;
    }
    double cond = INFINITY;
    if (nsn_small_inverse(dim, D, &Dinv[9 * e], &cond) ||
        cond > MIXED_NSN_ELIMINATION_MAX_COND) {
      info = 2;
      break;
    }
    for (int i = 0; i < dim; i++)
      for (int j = 0; j < dim; j++) {
        double sum = 0.0;
        for (int k = 0; k < dim; k++) sum += Dinv[9 * e + i + 3 * k] * JPRG[9 * e + k + 3 * j];
        Z[9 * e + i + 3 * j] = sum;
      }
  }
  PlasticityVelocityMatrix* m = NULL;
  if (!info) {
    m = plasticity_velocity_matrix(s, ne, d->el_row, d->el_dim, d->el_kept,
                                   d->n_kept > 0 ? MIXED_NSN_BORDERED_PIVOT_TOL : DBL_EPSILON);
    if (!m) info = 2;
  }
  if (!info) {
    int size = plasticity_velocity_matrix_size(m);
    double* u = (double*)calloc((size_t)n, sizeof(double)); /* D^-1 Phi (eliminated) */
    double* rhs = (double*)calloc((size_t)size, sizeof(double));
    for (int e = 0; e < ne; e++) {
      int r = d->el[e].row, dim = d->el[e].dim;
      if (d->el_kept[e]) continue;
      for (int i = 0; i < dim; i++) {
        double sum = 0.0;
        for (int j = 0; j < dim; j++) sum += Dinv[9 * e + i + 3 * j] * Phi[r + j];
        u[r + i] = sum;
      }
    }
    /* [ A - B_1E Z_E B_2E   B_1K ] [u_v]   [ B_1 D^-1 Phi ]
       [ J_K B_2K            D_K  ] [d_K] = [ -Phi_K       ] */
    NM_gemv(1.0, s->B1, u, 0.0, rhs);
    for (int e = 0; e < ne; e++)
      if (d->el_kept[e]) {
        int p = plasticity_velocity_matrix_kept_position(m, e), r = d->el[e].row;
        for (int i = 0; i < d->el[e].dim; i++) rhs[p + i] = -Phi[r + i];
      }
    plasticity_velocity_matrix_fill(m, Z, JPRG, Dk);
    info = plasticity_velocity_matrix_solve(m, rhs);
    if (!info) {
      /* eliminated: dir_e = -D_e^-1 (Phi_e + J_e (B_2 u_v)_e); kept: d_K */
      double* v = u;
      NM_gemv(1.0, s->B2, rhs, 0.0, v);
      for (int e = 0; e < ne; e++) {
        int r = d->el[e].row, dim = d->el[e].dim;
        if (d->el_kept[e]) {
          int p = plasticity_velocity_matrix_kept_position(m, e);
          for (int i = 0; i < dim; i++) dir[r + i] = rhs[p + i];
          continue;
        }
        double t[3];
        for (int i = 0; i < dim; i++) {
          double sum = Phi[r + i];
          for (int j = 0; j < dim; j++) sum += JPRG[9 * e + i + 3 * j] * v[r + j];
          t[i] = sum;
        }
        for (int i = 0; i < dim; i++) {
          double sum = 0.0;
          for (int j = 0; j < dim; j++) sum += Dinv[9 * e + i + 3 * j] * t[j];
          dir[r + i] = -sum;
        }
      }
    }
    free(u);
    free(rhs);
  }
  *n_kept = d->n_kept;
  free(Dinv);
  free(Z);
  free(Dk);
  return info;
}

static double nsn_clock(void) {
  struct timespec t;
  clock_gettime(CLOCK_MONOTONIC, &t);
  return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec;
}

static void nsn_project(NSNData* d, double* x) {
  for (int e = 0; e < d->ne; e++) {
    const Element* el = &d->el[e];
    double* s = &x[el->row];
    double s3[3] = {s[0], s[1], el->dim == 3 ? s[2] : 0.0};
    element_project(el, s3, NULL);
    for (int i = 0; i < el->dim; i++) s[i] = s3[i];
  }
}

/* f = 1/2 z^T M z + q^T z (w = M z + q left in d->w) */
static double nsn_qp_objective(NSNData* d, const double* s) {
  cblas_dcopy(d->n, d->problem->q, 1, d->w, 1);
  NM_gemv(1.0, d->M, (double*)s, 1.0, d->w);
  double f = 0.0;
  for (int i = 0; i < d->n; i++) f += 0.5 * s[i] * (d->w[i] + d->problem->q[i]);
  return f;
}

/* Armijo search along the projected arc s(t) = P_K(s + t dir) (see plasticity_2d_nsn) */
static int nsn_arc_search(NSNData* d, const double* s, const double* dir, const double* w,
                          double f0, double armijo, int max_iter, double* s_t) {
  double t = 1.0;
  for (int k = 0; k < max_iter; k++, t *= 0.5) {
    for (int i = 0; i < d->n; i++) s_t[i] = s[i] + t * dir[i];
    nsn_project(d, s_t);
    double slope = 0.0;
    for (int i = 0; i < d->n; i++) slope += w[i] * (s_t[i] - s[i]);
    if (slope >= 0.0) continue;
    if (nsn_qp_objective(d, s_t) <= f0 + armijo * slope + 16.0 * DBL_EPSILON * fabs(f0))
      return 1;
  }
  return 0;
}

/* convex QP: all the elements associated (Von Mises, cones with theta = 0) and M symmetric */
static int nsn_is_qp(NSNData* d) {
  for (int e = 0; e < d->ne; e++)
    if (d->el[e].kind == ELEM_CONE && d->el[e].theta != 0.0) return 0;
  NumericsMatrix* Mt = NM_transpose(d->M);
  NumericsMatrix* D = NM_add(1.0, d->M, -1.0, Mt);
  double asym = NM_norm_inf(D), norm = NM_norm_inf(d->M);
  NM_free(Mt);
  NM_free(D);
  return asym <= 1e-12 * norm;
}

/* largest singular value of a dim x dim column-major matrix (dim = 2 or 3) */
static double spectral_norm(int dim, const double* A) {
  if (dim == 3) return plasticity_2d_local_spectral_norm(A);
  /* 2x2: sqrt of the largest eigenvalue of A^T A */
  double a = A[0] * A[0] + A[1] * A[1], b = A[0] * A[2] + A[1] * A[3],
         c = A[2] * A[2] + A[3] * A[3];
  return sqrt(0.5 * (a + c) + sqrt(0.25 * (a - c) * (a - c) + b * b));
}

/* rho_e: ||M_ee^{-1}||_2 (INVERSE_SPECTRAL_NORM, default) or 1/||M_ee||_2 (see
 * plasticity_2d_nsn) */
static double element_rho(int dim, const double* M, int strategy) {
  double n2 = spectral_norm(dim, M);
  double rho_max = (n2 > 0.0) ? 1.0 / n2 : 1.0;
  if (strategy == SICONOS_MIXED_NSN_RHO_STRATEGY_SPECTRAL_NORM) return rho_max;
  double inv[9];
  if (dim == 2) {
    double det = M[0] * M[3] - M[2] * M[1];
    if (!(fabs(det) > DBL_EPSILON * n2 * n2)) return rho_max;
    inv[0] = M[3] / det;
    inv[1] = -M[1] / det;
    inv[2] = -M[2] / det;
    inv[3] = M[0] / det;
    return spectral_norm(2, inv);
  }
  double det = M[0] * (M[4] * M[8] - M[7] * M[5]) - M[3] * (M[1] * M[8] - M[7] * M[2]) +
               M[6] * (M[1] * M[5] - M[4] * M[2]);
  if (!(fabs(det) > DBL_EPSILON * n2 * n2 * n2)) return rho_max;
  inv[0] = (M[4] * M[8] - M[7] * M[5]) / det;
  inv[3] = -(M[3] * M[8] - M[6] * M[5]) / det;
  inv[6] = (M[3] * M[7] - M[6] * M[4]) / det;
  inv[1] = -(M[1] * M[8] - M[7] * M[2]) / det;
  inv[4] = (M[0] * M[8] - M[6] * M[2]) / det;
  inv[7] = -(M[0] * M[7] - M[6] * M[1]) / det;
  inv[2] = (M[1] * M[5] - M[4] * M[2]) / det;
  inv[5] = -(M[0] * M[5] - M[3] * M[2]) / det;
  inv[8] = (M[0] * M[4] - M[3] * M[1]) / det;
  return spectral_norm(3, inv);
}

/* elements of the problem; returns 0, or 1 for an unsupported block */
static int nsn_elements(MixedProblem* problem, Element** el_out, int* ne_out) {
  int ne = 0;
  for (int b = 0; b < problem->num_blocks; b++) ne += problem->blocks[b].num_elements;
  Element* el = (Element*)calloc((size_t)(ne > 0 ? ne : 1), sizeof(Element));
  int k = 0;
  for (int b = 0; b < problem->num_blocks; b++) {
    MixedProblemBlock* block = &problem->blocks[b];
    for (int e = 0; e < block->num_elements; e++, k++) {
      Element* x = &el[k];
      x->row = block->start_index + block->dimension * e;
      x->dim = block->dimension;
      x->kind = ELEM_CONE;
      switch (block->model_type) {
        case MIXED_MODEL_FRICTION_2D:
          x->eta = x->theta = block->model.friction2d->mu[e];
          break;
        case MIXED_MODEL_FRICTION_3D:
          x->eta = x->theta = block->model.friction3d->mu[e];
          break;
        case MIXED_MODEL_DRUCKER_PRAGER: {
          x->eta = block->model.drucker_prager->eta[e];
          x->theta = block->model.drucker_prager->theta[e];
          const double* c = block->model.drucker_prager->cohesion;
          x->shift = (c && c[e] != 0.0) ? c[e] / x->eta : 0.0;
          break;
        }
        case MIXED_MODEL_VON_MISES:
          x->kind = ELEM_VONMISES;
          x->sigma_y = block->model.von_mises->sigma_y[e];
          x->ball = (block->model.von_mises->hypothesis == PLASTICITY_VONMISES_BALL);
          break;
        default:
          free(el);
          return 1;
      }
    }
  }
  *el_out = el;
  *ne_out = ne;
  return 0;
}

/* the Newton method itself (mixedProblem_NSN adds the continuation on q) */
static void nsn_solve(MixedProblem* problem, double* z, double* w, int* info,
                      SolverOptions* options) {
  *info = 1;
  int n = problem->total_dimension;
  if (mixedProblem_has_change_of_variables(problem)) {
    *info = numerics_error("mixedProblem_NSN",
                           "Cartesian stress coordinates or plane stress Von Mises: use "
                           "mixedProblem_driver, which performs the change of variables");
    return;
  }
  NSNData d;
  d.problem = problem;
  d.n = n;
  if (nsn_elements(problem, &d.el, &d.ne)) {
    *info = numerics_error("mixedProblem_NSN",
                           "rolling-friction blocks are not supported (use the NSGS)");
    return;
  }
  int ne = d.ne;
  d.M =
      (problem->M->storageType == NM_SPARSE) ? problem->M : NM_copy_to_sparse(problem->M, 0.0);
  d.rho = (double*)malloc((size_t)(ne > 0 ? ne : 1) * sizeof(double));
  d.w = (double*)malloc((size_t)n * sizeof(double));
  int rho_strategy = options->iparam[SICONOS_MIXED_NSN_IPARAM_RHO_STRATEGY];
  double rho_factor = options->dparam[SICONOS_MIXED_NSN_DPARAM_RHO_FACTOR] > 0.0
                          ? options->dparam[SICONOS_MIXED_NSN_DPARAM_RHO_FACTOR]
                          : 1.0;
  for (int e = 0; e < ne; e++) {
    double block[9];
    const double* B = mixedProblem_extract_diag_block(problem->M, e, (size_t)d.el[e].row,
                                                      d.el[e].dim, block);
    d.rho[e] = element_rho(d.el[e].dim, B, rho_strategy);
  }

  double* Phi = (double*)malloc((size_t)n * sizeof(double));
  double* Phi_t = (double*)malloc((size_t)n * sizeof(double));
  double* dir = (double*)malloc((size_t)n * sizeof(double));
  double* dir_newton = (double*)malloc((size_t)n * sizeof(double));
  double* z_t = (double*)malloc((size_t)n * sizeof(double));
  double* best_z = (double*)malloc((size_t)n * sizeof(double));
  double* JP = (double*)calloc((size_t)(9 * (ne > 0 ? ne : 1)), sizeof(double));
  double* JPRG = (double*)calloc((size_t)(9 * (ne > 0 ? ne : 1)), sizeof(double));

  int max_iter = SOLVER_MAX_ITER(options);
  double tolerance = SOLVER_TOL(options);
  int ls_max_iter = options->iparam[SICONOS_MIXED_NSN_IPARAM_LINESEARCH_MAX_ITER] > 0
                        ? options->iparam[SICONOS_MIXED_NSN_IPARAM_LINESEARCH_MAX_ITER]
                        : 30;
  int use_lm = options->iparam[SICONOS_MIXED_NSN_IPARAM_LM_FALLBACK];
  double lm_coef = options->dparam[SICONOS_MIXED_NSN_DPARAM_LM_COEF] > 0.0
                       ? options->dparam[SICONOS_MIXED_NSN_DPARAM_LM_COEF]
                       : 1.0;
  const double armijo = 1e-4;
  int globalization = options->iparam[SICONOS_MIXED_NSN_IPARAM_GLOBALIZATION];
  int full_step = (globalization != SICONOS_MIXED_NSN_GLOBALIZATION_MERIT);
  int qp_problem = nsn_is_qp(&d);
  int qp = 0;
  double best_error = INFINITY;
  memcpy(best_z, z, (size_t)n * sizeof(double));

  double error = INFINITY, previous_norm = INFINITY;
  int stalled = 0, iter = 0, n_lm = 0, n_gradient = 0, n_full = 0, no_progress = 0,
      n_error_steps = 0;
  /* watchdog (SICONOS_MIXED_NSN_GLOBALIZATION_WATCHDOG, docs/devel/PLASTICITY.md): phases of
     full steps and of merit steps. phase_best: best error among the iterates of the current
     full-step phase, its starting point excluded (a warm or cold start may have a small
     error far from the solution, the full steps first identify the active set);
     best_error / best_z: best iterate of all the phases, from which a merit phase starts. */
  int phase_start = 1, n_phase_full = 0, n_cycles = 0;
  double phase_best = INFINITY, merit_start_error = INFINITY;
  /* no-progress window of the phases, doubled at each return to the full steps (a restart of
     the deterministic full steps from the same iterate with the same window would repeat
     them) */
  int np_window = SICONOS_MIXED_NSN_WATCHDOG_NO_PROGRESS;
  /* factor c of rho of the current full-step phase:
     dparam[SICONOS_MIXED_NSN_DPARAM_RHO_FACTOR], then 1 after a full-step phase without
     convergence (watchdog) */
  double full_factor = rho_factor;
  if (full_step)
    for (int e = 0; e < ne; e++) d.rho[e] *= full_factor;
  if (!full_step && qp_problem) {
    qp = 1;
    nsn_project(&d, z);
  }
  /* linear system of the Newton steps */
  int newton_system = options->iparam[SICONOS_MIXED_NSN_IPARAM_NEWTON_SYSTEM];
  if (newton_system == SICONOS_MIXED_NSN_NEWTON_SYSTEM_VELOCITY && !problem->schur)
    numerics_warning("mixedProblem_NSN",
                     "Newton system condensed on the velocities asked without a Schur "
                     "structure (MixedProblem::schur): reduced system used");
  int velocity_system =
      problem->schur && newton_system != SICONOS_MIXED_NSN_NEWTON_SYSTEM_REDUCED;
  int n_velocity_failures = 0, max_kept = 0, n_fixed_failures = 0;
  d.reuse = options->iparam[SICONOS_MIXED_NSN_IPARAM_NEWTON_FACTORIZATION] ==
            SICONOS_MIXED_NSN_NEWTON_FACTORIZATION_REUSE;
  size_t ne1 = (size_t)(ne > 0 ? ne : 1);
  d.el_row = (int*)malloc(ne1 * sizeof(int));
  d.el_dim = (int*)malloc(ne1 * sizeof(int));
  d.el_kept = (int*)calloc(ne1, sizeof(int));
  d.n_kept = 0;
  for (int e = 0; e < ne; e++) {
    d.el_row[e] = d.el[e].row;
    d.el_dim[e] = d.el[e].dim;
    if (velocity_system) {
      int zero = 1;
      for (int k = 0; k < 9; k++)
        if (problem->schur->C[9 * e + k] != 0.0) zero = 0;
      d.el_kept[e] = zero;
      if (zero) d.n_kept += d.el[e].dim;
    }
  }
  double time_linear = 0.0;

  double normPhi = nsn_natural_map(&d, z, Phi, JP, JPRG);
  while (iter < max_iter) {
    mixedProblem_compute_error(problem, z, w, tolerance, options, &error);
    numerics_printf_verbose(1, "---- MIXED_NSN - iteration %d, |Phi| = %.3e, error = %.3e",
                            iter, normPhi, error);
    if (error <= tolerance) {
      *info = 0;
      break;
    }
    if (isfinite(error) && error < best_error) {
      best_error = error;
      memcpy(best_z, z, (size_t)n * sizeof(double));
    }
    if (!phase_start) {
      if (isfinite(error) && error < SICONOS_MIXED_NSN_WATCHDOG_PROGRESS * phase_best) {
        phase_best = error;
        no_progress = 0;
      } else
        no_progress++;
    }
    phase_start = 0;
    const int watchdog = (globalization == SICONOS_MIXED_NSN_GLOBALIZATION_WATCHDOG);
    /* full steps -> merit: the full steps may cycle between active sets (contacts coupled
     * with plasticity, mixed_problem_coupled_test) */
    if (full_step && watchdog &&
        (n_phase_full >= SICONOS_MIXED_NSN_WATCHDOG_ITERATIONS || no_progress >= np_window ||
         !isfinite(error))) {
      memcpy(z, best_z, (size_t)n * sizeof(double));
      if (full_factor > 1.0) {
        /* a large rho may make the full steps cycle (collapse, contacts): full steps again
           with c = 1 from the best iterate before the merit phase */
        for (int e = 0; e < ne; e++) d.rho[e] /= full_factor;
        full_factor = 1.0;
        normPhi = nsn_natural_map(&d, z, Phi, JP, JPRG);
        phase_start = 1;
        phase_best = INFINITY;
        no_progress = 0;
        n_phase_full = 0;
        numerics_printf_verbose(1, "---- MIXED_NSN - watchdog: full steps with rho factor 1");
        continue;
      }
      full_step = 0;
      for (int e = 0; e < ne; e++) d.rho[e] /= full_factor;
      if (qp_problem) {
        qp = 1;
        nsn_project(&d, z);
      }
      normPhi = nsn_natural_map(&d, z, Phi, JP, JPRG);
      previous_norm = INFINITY;
      stalled = 0;
      merit_start_error = best_error;
      phase_best = INFINITY;
      no_progress = 0;
      numerics_printf_verbose(1, "---- MIXED_NSN - watchdog: %s merit from the best iterate",
                              qp ? "QP objective" : "natural map");
      phase_start = 1; /* the error of the restored iterate is evaluated again */
      continue;
    }
    /* merit -> full steps: the merit phase has decreased the error enough, or it stalls (no
     * new best error for np_window steps: a stationary point of the merit function that does
     * not solve the problem); in that case the full steps restart from the best iterate */
    const int merit_decrease =
        isfinite(error) && error <= SICONOS_MIXED_NSN_WATCHDOG_DECREASE * merit_start_error;
    if (!full_step && watchdog && n_cycles < SICONOS_MIXED_NSN_WATCHDOG_MAX_CYCLES &&
        (merit_decrease || no_progress >= np_window)) {
      n_cycles++;
      full_step = 1;
      qp = 0;
      if (!merit_decrease) memcpy(z, best_z, (size_t)n * sizeof(double));
      np_window = 2 * np_window < SICONOS_MIXED_NSN_WATCHDOG_ITERATIONS
                      ? 2 * np_window
                      : SICONOS_MIXED_NSN_WATCHDOG_ITERATIONS;
      for (int e = 0; e < ne; e++) d.rho[e] *= full_factor;
      normPhi = nsn_natural_map(&d, z, Phi, JP, JPRG);
      phase_start = 1;
      phase_best = INFINITY;
      no_progress = 0;
      n_phase_full = 0;
      numerics_printf_verbose(1,
                              "---- MIXED_NSN - watchdog: back to full steps (%s, error %.3e)",
                              merit_decrease ? "decrease" : "merit stalled", error);
      continue;
    }
    iter++;

    /* Newton direction H d = -Phi, condensed on the velocities (Schur structure) or on z
       (sparse LU of H with the default solver, NSM_set_default_linear_solver); Levenberg-
       Marquardt when stalled / singular, with H */
    int lm_now = !qp && !full_step && use_lm &&
                 nonsmooth_newton_lm_is_stalled(normPhi, previous_norm, &stalled);
    int lu_info = 1;
    NumericsMatrix* H = NULL;
    double t_lin = nsn_clock();
    if (!lm_now) {
      if (velocity_system) {
        int kept = 0;
        lu_info = d.reuse ? nsn_velocity_direction_fixed(&d, JP, JPRG, Phi, dir, &kept) : 1;
        if (lu_info && d.reuse) n_fixed_failures++;
        if (lu_info) lu_info = nsn_velocity_direction(&d, JP, JPRG, Phi, dir, &kept);
        if (lu_info)
          n_velocity_failures++;
        else if (kept > max_kept)
          max_kept = kept;
      }
      if (!velocity_system || lu_info) {
        H = nsn_jacobian(&d, JP, JPRG);
        for (int i = 0; i < n; i++) dir[i] = -Phi[i];
        lu_info = NM_LU_solve(NM_preserve(H), dir, 1);
      }
      for (int i = 0; i < n && !lu_info; i++)
        if (!isfinite(dir[i])) lu_info = 1;
    }
    if (lm_now || (lu_info && use_lm)) {
      n_lm++;
      if (!H) H = nsn_jacobian(&d, JP, JPRG);
      for (int i = 0; i < n; i++) dir[i] = 0.0;
      lu_info = nonsmooth_newton_lm_direction(NM_unpreserve(H), Phi, lm_coef * normPhi, dir);
    }
    if (H) NM_free(H);
    time_linear += nsn_clock() - t_lin;

    int accepted = 0;
    if (full_step) {
      n_full++;
      n_phase_full++;
      if (lu_info) {
        if (globalization == SICONOS_MIXED_NSN_GLOBALIZATION_NONE) break;
        n_phase_full = SICONOS_MIXED_NSN_WATCHDOG_ITERATIONS;
        continue;
      }
      for (int i = 0; i < n; i++) z_t[i] = z[i] + dir[i];
    } else if (qp) {
      double f0 = nsn_qp_objective(&d, z);
      memcpy(Phi_t, d.w, (size_t)n * sizeof(double)); /* gradient at z */
      if (!lu_info) accepted = nsn_arc_search(&d, z, dir, Phi_t, f0, armijo, ls_max_iter, z_t);
      if (!accepted && !lu_info) memcpy(dir_newton, dir, (size_t)n * sizeof(double));
      if (!accepted) {
        n_gradient++;
        for (int e = 0; e < ne; e++)
          for (int i = 0; i < d.el[e].dim; i++)
            dir[d.el[e].row + i] = -d.rho[e] * Phi_t[d.el[e].row + i];
        accepted = nsn_arc_search(&d, z, dir, Phi_t, f0, armijo, 2 * ls_max_iter, z_t);
      }
      if (!accepted && !lu_info) {
        /* decrease of f below its round-off near the solution: full projected Newton step,
           kept if it decreases the error (as PLASTICITY_2D_NSN; Phi_t is a work vector) */
        for (int i = 0; i < n; i++) z_t[i] = z[i] + dir_newton[i];
        nsn_project(&d, z_t);
        double error_t = INFINITY;
        mixedProblem_compute_error(problem, z_t, Phi_t, tolerance, options, &error_t);
        accepted = isfinite(error_t) && error_t < error;
        if (accepted) {
          n_error_steps++;
          numerics_printf_verbose(
              1, "---- MIXED_NSN - no descent of f: full Newton step, error %.3e", error_t);
        }
      }
      if (!accepted) {
        numerics_printf_verbose(1, "---- MIXED_NSN - no descent step");
        break;
      }
    } else {
      if (lu_info) {
        numerics_printf_verbose(1, "---- MIXED_NSN - singular Newton system");
        break;
      }
      double psi = 0.5 * normPhi * normPhi, t = 1.0;
      for (int ls = 0; ls < ls_max_iter; ls++) {
        for (int i = 0; i < n; i++) z_t[i] = z[i] + t * dir[i];
        double normPhi_t = nsn_natural_map(&d, z_t, Phi_t, NULL, NULL);
        if (0.5 * normPhi_t * normPhi_t <= (1.0 - 2.0 * armijo * t) * psi) {
          accepted = 1;
          break;
        }
        t *= 0.5;
      }
    }
    memcpy(z, z_t, (size_t)n * sizeof(double));
    previous_norm = normPhi;
    normPhi = nsn_natural_map(&d, z, Phi, JP, JPRG);
  }
  /* no convergence: return the best iterate (all the phases) */
  if (*info && best_error < error) memcpy(z, best_z, (size_t)n * sizeof(double));
  mixedProblem_compute_error(problem, z, w, tolerance, options, &error); /* also w */
  *info = (error <= tolerance) ? 0 : 1;
  numerics_printf_verbose(
      1,
      "---- MIXED_NSN - end: info %d, %d iterations (%d full steps, %d "
      "Levenberg-Marquardt, %d projected gradient, %d accepted on the "
      "error), error = %.3e, Newton systems %s %.3f s (at most %d kept "
      "unknowns, %d fixed-pattern failures)%s",
      *info, iter, n_full, n_lm, n_gradient, n_error_steps, error,
      velocity_system ? "on the velocities" : "on z", time_linear, max_kept, n_fixed_failures,
      n_velocity_failures ? " (singular systems: reduced system used)" : "");
  options->iparam[SICONOS_MIXED_IPARAM_ITER_DONE] = iter;
  options->dparam[SICONOS_MIXED_DPARAM_RESIDU] = error;

  if (d.M != problem->M) NM_free(d.M);
  free(d.el);
  free(d.rho);
  free(d.w);
  free(d.el_row);
  free(d.el_dim);
  free(d.el_kept);
  free(Phi);
  free(Phi_t);
  free(dir);
  free(dir_newton);
  free(z_t);
  free(best_z);
  free(JP);
  free(JPRG);
}

/* nonsmooth_newton_continuation callbacks (d: the elements, for the projection) */
typedef struct {
  MixedProblem* problem;
  SolverOptions* options;
  NSNData d;
} NSNContinuation;

static int nsn_continuation_solve(void* data, double* q, double* z, double* w, int max_iter,
                                  int* iterations, double* error) {
  NSNContinuation* c = (NSNContinuation*)data;
  double* q_problem = c->problem->q;
  int max_iter_options = c->options->iparam[SICONOS_MIXED_IPARAM_MAX_ITER];
  c->problem->q = q;
  c->options->iparam[SICONOS_MIXED_IPARAM_MAX_ITER] = max_iter;
  int info = 1;
  nsn_solve(c->problem, z, w, &info, c->options);
  c->problem->q = q_problem;
  c->options->iparam[SICONOS_MIXED_IPARAM_MAX_ITER] = max_iter_options;
  *iterations = c->options->iparam[SICONOS_MIXED_IPARAM_ITER_DONE];
  *error = c->options->dparam[SICONOS_MIXED_DPARAM_RESIDU];
  return info;
}

static void nsn_continuation_project(void* data, double* z) {
  nsn_project(&((NSNContinuation*)data)->d, z);
}

void mixedProblem_NSN(MixedProblem* problem, double* z, double* w, int* info,
                      SolverOptions* options) {
  NSNContinuation c;
  c.problem = problem;
  c.options = options;
  c.d.problem = problem;
  c.d.n = problem->total_dimension;
  if (!options->iparam[SICONOS_MIXED_NSN_IPARAM_CONTINUATION] ||
      mixedProblem_has_change_of_variables(problem) ||
      nsn_elements(problem, &c.d.el, &c.d.ne)) {
    nsn_solve(problem, z, w, info, options); /* also the errors of the unsupported problems */
    return;
  }
  NonsmoothNewtonContinuationStats stats;
  double error = INFINITY;
  *info = nonsmooth_newton_continuation(
      problem->total_dimension, problem->M, problem->q, z, w, nsn_continuation_solve,
      nsn_continuation_project, &c,
      options->iparam[SICONOS_MIXED_NSN_IPARAM_CONTINUATION_FIRST_MAX_ITER],
      options->iparam[SICONOS_MIXED_IPARAM_MAX_ITER],
      options->dparam[SICONOS_MIXED_NSN_DPARAM_CONTINUATION_MIN_INCREMENT], &error, &stats);
  options->iparam[SICONOS_MIXED_IPARAM_ITER_DONE] = stats.iterations;
  options->dparam[SICONOS_MIXED_DPARAM_RESIDU] = error;
  free(c.d.el);
}

/* parameters of the Newton method (iparam, dparam allocated): the set_default of the
   registry (solver_options_create(SICONOS_MIXED_NSN)), also used by
   mixedProblem_NSN_set_default_solver_options */
void mixedProblem_NSN_set_default(SolverOptions* options) {
  /* common options of the mixed solvers (error, scaling), then those of the Newton method
   * (as plasticity_2d_nsn_set_default) */
  mixedProblem_NSGS_set_default(options);
  options->iparam[SICONOS_MIXED_IPARAM_MAX_ITER] = 100;
  options->dparam[SICONOS_MIXED_DPARAM_TOL] = 1e-10;
  options->iparam[SICONOS_MIXED_NSN_IPARAM_LINESEARCH_MAX_ITER] = 30;
  options->iparam[SICONOS_MIXED_NSN_IPARAM_LM_FALLBACK] = 1;
  options->iparam[SICONOS_MIXED_NSN_IPARAM_GLOBALIZATION] =
      SICONOS_MIXED_NSN_GLOBALIZATION_WATCHDOG;
  options->iparam[SICONOS_MIXED_NSN_IPARAM_RHO_STRATEGY] =
      SICONOS_MIXED_NSN_RHO_STRATEGY_INVERSE_SPECTRAL_NORM;
  /* factor of rho of the full steps: 1 (10 for PLASTICITY_2D_NSN). With contacts the full
     steps with factor 10 cycle between active sets (mixed_problem_coupled_test: 16
     iterations against 5; BlockOnRoughFloor, top edge bonded: 3x more iterations; at the
     collapse load they fail), see docs/devel/MIXED_PROBLEMS.md */
  options->dparam[SICONOS_MIXED_NSN_DPARAM_RHO_FACTOR] = 1.0;
  options->dparam[SICONOS_MIXED_NSN_DPARAM_LM_COEF] = 1.0;
  options->iparam[SICONOS_MIXED_NSN_IPARAM_NEWTON_SYSTEM] =
      SICONOS_MIXED_NSN_NEWTON_SYSTEM_AUTO;
  options->iparam[SICONOS_MIXED_NSN_IPARAM_CONTINUATION] = 1;
  options->iparam[SICONOS_MIXED_NSN_IPARAM_CONTINUATION_FIRST_MAX_ITER] =
      NONSMOOTH_NEWTON_CONTINUATION_FIRST_MAX_ITER;
  options->dparam[SICONOS_MIXED_NSN_DPARAM_CONTINUATION_MIN_INCREMENT] =
      NONSMOOTH_NEWTON_CONTINUATION_MIN_INCREMENT;
}

void mixedProblem_NSN_set_default_solver_options(MixedProblem* problem,
                                                 SolverOptions* options) {
  mixedProblem_NSGS_set_default_solver_options(problem, options);
  options->solverId = SICONOS_MIXED_NSN;
  mixedProblem_NSN_set_default(options);
}

/* solver registry: solver_options_create(SICONOS_MIXED_NSN) gives the default options (the
   mixed problems are solved by mixedProblem_driver) */
static int mixedProblem_NSN_solve_wrap(void* problem, double* z, double* w,
                                       SolverOptions* options) {
  return mixedProblem_driver((MixedProblem*)problem, z, w, options);
}

REGISTER_SOLVER(SICONOS_MIXED_NSN, "SICONOS_MIXED_NSN",
                "Global semi-smooth Newton on the natural map for MixedProblem", NULL,
                mixedProblem_NSN_solve_wrap, NULL, NULL, mixedProblem_NSN_set_default,
                100,   /* default_max_iter */
                1e-10, /* default_tol */
                0 /* is_local_solver */);
