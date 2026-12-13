// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include <assert.h>  // for assert
#include <float.h>   // for DBL_EPSILON
#include <stdio.h>   // for fprintf
#include <stdlib.h>  // for exit, EXIT_...

#include "NonSmoothDrivers.h"                             // for soclcp_driver
#include "NumericsFwd.h"                                  // for SolverOptions
#include "SOCLCP_Solvers.h"                               // for soclcp_VI_E...
#include "SOCLCP_cst.h"                                   // for SICONOS_SOC...
#include "SecondOrderConeLinearComplementarityProblem.h"  // for SecondOrder...
#include "SolverOptions.h"                                // for SolverOptions
#include "natural_map_error.h"                            // for natural_map_error_cache_begin
#include "numerics_errors.h"
#include "numerics_verbose.h"

static int soclcp_driver_body(SecondOrderConeLinearComplementarityProblem* problem, double* r,
                              double* v, SolverOptions* options) {
  /* Input validation using standardized macros */
  CHECK_NULL(problem);
  CHECK_NULL(r);
  CHECK_NULL(v);
  CHECK_OPTIONS(options);
  CHECK_NULL(problem->M);
  CHECK_NULL(problem->q);

  assert(options->isSet);

  if (verbose > 0) solver_options_print(options);

  /* Solver name */
  /*const char* const  name = options->solverName;*/

  int info = -1;

  /* Check for trivial case */
  info = soclcp_checkTrivialCase(problem, v, r, options);

  if (info == 0) return info;

  switch (options->solverId) {
    /* Non Smooth Gauss Seidel (NSGS) */
    case SICONOS_SOCLCP_NSGS: {
      numerics_printf(
          " ========================== Call NSGS solver for Second Order Cone LCP problem "
          "==========================\n");
      soclcp_nsgs(problem, r, v, &info, options);
      break;
    }
    /* case SICONOS_SOCLCP_NSGSV: */
    /* { */
    /*   numerics_printf(numerics_printf(" ========================== Call NSGSV solver for
     * Second Order Cone LCP problem ==========================\n"); */
    /*   soclcp_nsgs_v(problem, r , v , &info , options); */
    /*   break; */
    /* } */
    /* /\* Proximal point algorithm *\/ */
    /* case SICONOS_SOCLCP_PROX: */
    /* { */
    /*   numerics_printf(numerics_printf(" ========================== Call PROX (Proximal
     * Point) solver for Second Order Cone LCP problem ==========================\n"); */
    /*   soclcp_proximal(problem, r , v , &info , options); */
    /*   break; */
    /* } */
    /* /\* Tresca Fixed point algorithm *\/ */
    /* case SICONOS_SOCLCP_TFP: */
    /* { */
    /*   numerics_printf(" ========================== Call TFP (Tresca Fixed Point) solver for
     * Second Order Cone LCP problem ==========================\n"); */
    /*   soclcp_TrescaFixedPoint(problem, r , v , &info , options); */
    /*   break; */
    /* } */
    case SICONOS_SOCLCP_VI_FPP: {
      numerics_printf(
          " ========================== Call VI_FixedPointProjection (VI_FPP) solver for "
          "Second Order Cone LCP problem ==========================\n");
      soclcp_VI_FixedPointProjection(problem, r, v, &info, options);
      break;
    }
    /* VI Extra Gradient algorithm */
    case SICONOS_SOCLCP_VI_EG: {
      numerics_printf(
          " ========================== Call VI_ExtraGradient (VI_EG) solver for Second Order "
          "Cone LCP problem ==========================\n");
      soclcp_VI_ExtraGradient(problem, r, v, &info, options);
      break;
    }
    /* /\* Hyperplane Projection algorithm *\/ */
    /* case SICONOS_SOCLCP_HP: */
    /* { */
    /*   numerics_printf(" ========================== Call Hyperplane Projection (HP) solver
     * for Second Order Cone LCP problem ==========================\n"); */
    /*   soclcp_HyperplaneProjection(problem, r , v , &info , options); */
    /*   break; */
    /* } */
    /* /\* Alart Curnier in local coordinates *\/ */
    /* case SICONOS_SOCLCP_NSN_AC: */
    /* { */
    /*   numerics_printf(" ========================== Call Alart Curnier solver for Second
     * Order Cone LCP problem ==========================\n"); */
    /*   if (problem->M->dense) */
    /*   { */
    /*     soclcp_nonsmooth_Newton_AlartCurnier(problem, r , v , &info , options); */
    /*   } */
    /*   else */
    /*   { */
    /*     soclcp_nonsmooth_Newton_AlartCurnier(problem, r , v , &info , options); */
    /*   } */
    /*   break; */
    /* } */
    /* /\* Fischer Burmeister in local coordinates *\/ */
    /* case SICONOS_SOCLCP_NSN_FB: */
    /* { */
    /*   numerics_printf(" ========================== Call Fischer Burmeister solver for Second
     * Order Cone LCP problem ==========================\n"); */
    /*   soclcp_nonsmooth_Newton_FischerBurmeister(problem, r , v , &info , options); */
    /*   break; */
    /* } */
    /* case SICONOS_SOCLCP_QUARTIC_NU: */
    /* case SICONOS_SOCLCP_QUARTIC: */
    /* { */
    /*   numerics_printf(" ========================== Call Quartic solver for Second Order Cone
     * LCP problem ==========================\n"); */
    /*   soclcp_unitary_enumerative(problem, r , v , &info , options); */
    /*   break; */
    /* } */
    /* case SICONOS_SOCLCP_AlartCurnierNewton: */
    /* case SICONOS_SOCLCP_DampedAlartCurnierNewton: */
    /* { */
    /*   numerics_printf(" ========================== Call Quartic solver for Second Order Cone
     * LCP problem ==========================\n"); */
    /*   info =soclcp_Newton_solve(problem, r , options); */
    /*   break; */
    /* } */
    default: {
      CHECK_ARG(
          0,
          "Numerics, SecondOrderConeLinearComplementarity_driver failed. Unknown solver.\n");
    }
  }

  return info;
}

int soclcp_checkTrivialCase(SecondOrderConeLinearComplementarityProblem* problem, double* v,
                            double* r, SolverOptions* options) {
  /* Number of contacts */
  int nc = problem->nc;
  double* q = problem->q;

  int i = 0;
  /* Dimension of the problem */
  int n = problem->n;

  /* r=0 ?*/
  int normal = 0;
  for (i = 0; i < nc; i++) {
    normal = (int)problem->coneIndex[i];
    if (q[normal] < -DBL_EPSILON) return -1;
  }
  for (i = 0; i < n; ++i) {
    v[i] = q[i];
    r[i] = 0.;
  }
  options->iparam[2] = 0;
  options->iparam[4] = 0;
  options->dparam[SICONOS_IPARAM_ITER_DONE] = 0.0;
  options->dparam[3] = 0.0;
  if (verbose == 1)
    printf("SecondOrderConeLinearComplementarity driver, trivial solution r = 0, v = q.\n");
  return 0;
}

/* The driver call opens the cache of the error (rho computed once per solve, see
 * natural_map_error_cache_begin). */
int soclcp_driver(SecondOrderConeLinearComplementarityProblem* problem, double* r, double* v,
                  SolverOptions* options) {
  natural_map_error_cache_begin(options);
  int info = soclcp_driver_body(problem, r, v, options);
  natural_map_error_cache_end(options);
  return info;
}
