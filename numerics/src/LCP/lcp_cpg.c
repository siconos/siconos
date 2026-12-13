// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include <float.h>   // for DBL_EPSILON
#include <math.h>    // for fabs
#include <stdio.h>   // for printf
#include <stdlib.h>  // for free, malloc

#include "LCP_Solvers.h"                   // for lcp_compute_error, lcp_cpg
#include "LinearComplementarityProblem.h"  // for LinearComplementarityProblem
#include "NumericsFwd.h"                   // for SolverOptions, LinearCompl...
#include "NumericsMatrix.h"                // for NumericsMatrix
#include "NumericsVector.h"                // for NV_alloc, NV_memcpy...
#include "SiconosBlas.h"                   // for cblas_dcopy, cblas_ddot
#include "SolverOptions.h"                 // for SolverOptions, SICONOS_DPA...
#include "lcp_cst.h"                       // for SICONOS_LCP_CPG
#include "numerics_verbose.h"

/* Solver registration system */
#include "numerics_errors.h"
#include "solver_registry.h"

void lcp_cpg(LinearComplementarityProblem* problem, double* z, double* w, int* info,
             SolverOptions* options) {
  /* matrix M/vector q of the lcp */
  double* M = problem->M->dense;

  double* q = problem->q;

  /* size of the LCP */
  int n = problem->size;

  int incx, incy;
  int i, iter;
  int itermax = options->iparam[SICONOS_IPARAM_MAX_ITER];

  double err, a1, b1, qs;

  double alpha, beta, rp, pMp;
  double tol = options->dparam[SICONOS_DPARAM_TOL];

  int* status;
  double *zz, *pp, *rr, *ww, *Mp;

  *info = 1;
  incx = 1;

  /*output*/

  options->iparam[SICONOS_IPARAM_ITER_DONE] = 0;
  options->dparam[SICONOS_DPARAM_RESIDU] = 0.0;

  qs = NV_nrm2(n, q);

  /*printf( " Norm: %g \n", qs );*/

  /* Allocations */

  status = (int*)malloc((size_t)n * sizeof(int));

  ww = NV_alloc(n);
  rr = NV_alloc(n);
  pp = NV_alloc(n);
  zz = NV_alloc(n);

  Mp = NV_alloc(n);

  incx = 1;

  for (i = 0; i < n; ++i) {
    status[i] = 0;

    ww[i] = 0.;
    rr[i] = 0.;
    pp[i] = 0.;
    zz[i] = 0.;

    Mp[i] = 0.;
  }

  /* rr = -Wz + q */

  incx = 1;
  incy = 1;

  NV_copy(n, q, rr);

  a1 = -1.;
  b1 = -1.;

  cblas_dgemv(CblasColMajor, CblasNoTrans, n, n, a1, M, n, z, incx, b1, rr, incy);

  /* Initialization of gradients */
  /* rr -> p and rr -> w */

  NV_copy(n, rr, ww);
  NV_copy(n, rr, pp);

  iter = 0;
  err = 1.0;

  while ((iter < itermax) && (err > tol)) {
    ++iter;

    /* Compute initial pMp */

    incx = 1;
    incy = 1;

    NV_copy(n, pp, Mp);

    a1 = 1.0;
    b1 = 0.0;

    cblas_dgemv(CblasColMajor, CblasNoTrans, n, n, a1, M, n, Mp, incx, b1, w, incy);

    pMp = NV_dot(n, pp, w);

    if (fabs(pMp) < DBL_EPSILON) {
      if (verbose > 0) {
        printf(" Operation not conform at the iteration %d \n", iter);
        printf(" Alpha can be obtained with pWp = %10.4g  \n", pMp);
        printf(" The residue is : %g \n", err);
      }

      free(Mp);
      free(ww);
      free(rr);
      free(pp);
      free(zz);
      free(status);

      options->iparam[SICONOS_IPARAM_ITER_DONE] = iter;
      options->dparam[SICONOS_DPARAM_RESIDU] = err;
      *info = 3;
      return;
    }

    rp = NV_dot(n, pp, rr);

    alpha = rp / pMp;

    /*
     * Iterate prediction:
     * z' = z + alpha*p
     *
     */

    NV_axpy(n, alpha, pp, z);

    /* Iterate projection*/

    for (i = 0; i < n; ++i) {
      if (z[i] > 0.0) {
        status[i] = 1;
      } else {
        z[i] = 0.0;
        status[i] = 0;
      }
    }

    /* rr = -Wz + q */

    NV_copy(n, rr, w);
    NV_copy(n, q, rr);

    a1 = -1.;
    b1 = -1.;

    cblas_dgemv(CblasColMajor, CblasNoTrans, n, n, a1, M, n, z, incx, b1, rr, incy);

    /* Gradients projection
     * rr --> ww
     * pp --> zz
     */

    for (i = 0; i < n; ++i) {
      if (status[i]) {
        ww[i] = rr[i];
        zz[i] = pp[i];
      } else {
        if (rr[i] < 0) {
          ww[i] = 0.0;
          zz[i] = 0.0;
        } else {
          ww[i] = rr[i];
          if (pp[i] < 0)
            zz[i] = 0.0;
          else
            zz[i] = pp[i];
        }
      }
    }

    /*  beta = -w.Mp / pMp  */

    rp = NV_dot(n, ww, w);

    beta = -rp / pMp;

    NV_copy(n, ww, pp);
    NV_axpy(n, beta, zz, pp);

    /* **** Criterium convergence **** */

    NV_copy(n, rr, w);
    qs = -1.0;
    NV_scal(n, qs, w);

    lcp_compute_error(problem, z, w, tol, &err);
  }

  options->iparam[SICONOS_IPARAM_ITER_DONE] = iter;
  options->dparam[SICONOS_DPARAM_RESIDU] = err;

  NV_copy(n, rr, w);

  qs = -1.0;
  NV_scal(n, qs, w);

  *info = 1;
  if (verbose > 0) {
    if (err > tol) {
      printf(" No convergence of CPG after %d iterations\n", iter);
      printf(" The residue is : %g \n", err);
    } else {
      printf(" Convergence of CPG after %d iterations\n", iter);
      printf(" The residue is : %g \n", err);
      *info = 0;
    }
  } else if (err <= tol)
    *info = 0;

  free(Mp);
  free(status);

  free(ww);
  free(rr);
  free(pp);
  free(zz);
}

static void lcp_cpg_set_default(SolverOptions* options) {
  /* No specific defaults needed */
  (void)options;
}

/* ===========================================================================
 * Solver Registration
 * ===========================================================================
 * This registers SICONOS_LCP_CPG in the global solver registry.
 */

static int lcp_cpg_init_wrap(void* problem, SolverOptions* options) {
  (void)problem;
  lcp_cpg_set_default(options);
  return NUMERICS_OK;
}

static int lcp_cpg_solve_wrap(void* problem, double* z, double* w, SolverOptions* options) {
  int info = NUMERICS_OK;
  lcp_cpg((LinearComplementarityProblem*)problem, z, w, &info, options);
  return info;
}

static void lcp_cpg_free_wrap(void* problem, SolverOptions* options) {
  (void)problem;
  (void)options;
}

REGISTER_SOLVER(SICONOS_LCP_CPG, "LCP_CPG", "Conjugated Projected Gradient for LCP",
                lcp_cpg_init_wrap, lcp_cpg_solve_wrap, lcp_cpg_free_wrap,
                NULL,                /* error function */
                lcp_cpg_set_default, /* set_default */
                1000,                /* default_max_iter */
                1e-6,                /* default_tol */
                0);                  /* is_local_solver */
