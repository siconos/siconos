// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include <stdlib.h>  // for free, malloc, calloc

#include "LCP_Solvers.h"                   // for lcp_qp, linearComplementar...
#include "LinearComplementarityProblem.h"  // for LinearComplementarityProblem
#include "NumericsFwd.h"                   // for SolverOptions, LinearCompl...
#include "NumericsMatrix.h"                // for NumericsMatrix
#include "NumericsVector.h"                // for NV_alloc, NV_memcpy...
#include "QP_Solvers.h"                    // for ql0001_
#include "SolverOptions.h"                 // for SolverOptions, solver_opti...
#include "lcp_cst.h"
#include "numerics_verbose.h"
#include "sanitizer.h"  // for MSAN_INIT_VAR

void lcp_qp(LinearComplementarityProblem* problem, double* z, double* w, int* info,
            SolverOptions* options) {
#if !defined(HAVE_QL0001) || !defined(HAS_FORTRAN)
  /* ql0001 is compiled only with Fortran and WITH_NONFREE_EXTERNALS=ON (its license is
     not open source, externals/optim_misc/copyright). */
  (void)problem;
  (void)z;
  (void)w;
  (void)options;
  numerics_error_log("lcp_qp",
                     "ql0001 is not available (Siconos built without Fortran or with "
                     "WITH_NONFREE_EXTERNALS=OFF)");
  *info = 1;
  return;
#else
  /* size of the LCP */
  int n = problem->size;

  int i, j;

  int nmax;
  int m, me, mmax, mnn;

  double *Q, *A;
  double *p, *b, *xl, *xu;

  double* lambda;

  int lwar, liwar, iout, un;
  int* iwar;
  double* war;

  double tol = options->dparam[SICONOS_DPARAM_TOL] / 10.0;

  /*/ m :        total number of constraints.*/
  m = 0;
  /*/ me :       number of equality constraints.*/
  me = 0;
  /*/  mmax :     row dimension of a. mmax must be at least one and greater than m.*/
  mmax = m + 1;
  /*/n :        number of variables.
  //nmax :     row dimension of C. nmax must be greater or equal to n.*/
  nmax = n;
  /*/mnn :      must be equal to m + n + n. */
  mnn = m + n + n;

  for (i = 0; i < n; i++) {
    z[i] = 0.0;
    w[i] = 0.0;
  }

  /*/ Creation of objective function matrix Q and the the constant vector of the objective
  function p

  // Q= M;*/
  double* vec = problem->M->dense;
  Q = NV_alloc(nmax * nmax);
  for (j = 0; j < n; j++) {
    for (i = 0; i < n; i++) Q[j * nmax + i] = vec[j * n + i];
  }

  p = NV_alloc(nmax);
  for (i = 0; i < n; i++) p[i] = problem->q[i];

  /* / Creation of the data matrix of the linear constraints, A and  the constant data of the
   * linear constraints b*/
  A = NV_calloc(mmax * nmax);

  b = NV_calloc(mmax);

  /* Creation of the the lower and upper bounds for the variables.*/
  xu = NV_alloc(n);
  for (i = 0; i < n; i++) xu[i] = 1e32;
  xl = NV_calloc(n);

  /*  on return, lambda contains the lagrange multipliers.*/
  lambda = NV_alloc(mnn);
  MSAN_INIT_VAR(lambda, mnn);

  /* /   integer indicating the desired output unit number,*/
  iout = 6;

  /* /   output control.*/
  un = 1;

  /* / real working array. */
  lwar = 3 * nmax * nmax / 2 + 10 * nmax + 2 * mmax;
  war = NV_alloc(lwar);
  /* / integer working array. */
  liwar = n;
  iwar = (int*)malloc((size_t)liwar * sizeof(int));
  iwar[0] = 1;

  ql0001(&m, &me, &mmax, &n, &nmax, &mnn, Q, p, A, b, xl, xu, z, lambda, &iout, info, &un, war,
         &lwar, iwar, &liwar, &tol);
  /* /    printf("tol = %10.4e\n",*tol);
  //for (i=0;i<mnn;i++) printf("lambda[%i] = %g\n",i,lambda[i]);

  // getting the multiplier due to the lower bounds*/
  for (i = 0; i < n; i++) w[i] = lambda[m + i];

  /*/ memory freeing*/
  free(A);
  free(p);
  free(b);
  free(xu);
  free(xl);
  free(lambda);
  free(war);
  free(iwar);
  free(Q);
#endif
}

static void lcp_qp_set_default(SolverOptions* options) {
  /* No specific defaults needed */
  (void)options;
}

/* ===========================================================================
 * Solver Registration
 * ===========================================================================
 * This registers SICONOS_LCP_QP in the global solver registry.
 */

#include "numerics_errors.h"
#include "solver_registry.h"

static int lcp_qp_init_wrap(void* problem, SolverOptions* options) {
  (void)problem;
  lcp_qp_set_default(options);
  return NUMERICS_OK;
}

static int lcp_qp_solve_wrap(void* problem, double* z, double* w, SolverOptions* options) {
  int info = NUMERICS_OK;
  lcp_qp((LinearComplementarityProblem*)problem, z, w, &info, options);
  return info;
}

static void lcp_qp_free_wrap(void* problem, SolverOptions* options) {
  (void)problem;
  (void)options;
}

REGISTER_SOLVER(SICONOS_LCP_QP, "LCP_QP", "Quadratic Programming solver for LCP",
                lcp_qp_init_wrap, lcp_qp_solve_wrap, lcp_qp_free_wrap,
                NULL,               /* error function */
                lcp_qp_set_default, /* set_default */
                1000,               /* default_max_iter */
                1e-6,               /* default_tol */
                0 /* is_local_solver */);
