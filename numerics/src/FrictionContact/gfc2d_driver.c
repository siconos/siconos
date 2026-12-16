// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include <assert.h>  // for assert
#include <stdio.h>   // for NULL, fprintf, stderr

#include "GlobalFrictionContactProblem.h"  // for GlobalFrictionContactProblem
#include "NonSmoothDrivers.h"              // for gfc3d_driver
#include "NumericsFwd.h"                   // for SolverOptions, GlobalFrict...
#include "NumericsVector.h"
#include "SolverOptions.h"                        // for SolverOptions, solver_opti...
#include "fc2d_Solvers.h"                         // for fc2d_nsgs
#include "gfc2d_Solvers.h"                        // for gfc2d_nsgs_wr
#include "gfc2d_VI_ExtraGradient.h"               // for gfc2d_VI_ExtraGradient
#include "gfc2d_VI_FixedPointProjection.h"        // for gfc2d_VI_FixedPointProjection
#include "gfc2d_nonsmooth_Newton_AlartCurnier.h"  // for gfc2d_nonsmooth_Newton_AlartCurnier
#include "natural_map_error.h"                    // for natural_map_error_cache_begin
#include "numerics_errors.h"
#include "numerics_verbose.h"
#include "siconos_debug.h"  // for DEBUG_EXPR

#ifdef DEBUG_MESSAGES
#include "NumericsMatrix.h"
#include "NumericsVector.h"
#endif

// const char* const SICONOS_GLOBAL_FRICTION_3D_NSGS_WR_STR = "GFC3D_NSGS_WR";

/* static int gfc3d_balancing_check_drift(GlobalFrictionContactProblem* balanced_problem, */
/*                                        GlobalFrictionContactProblem* problem, */
/*                                        double *reaction, double *velocity, */
/*                                        double* globalVelocity,  SolverOptions* options) */
/* { */
/*   if(options->iparam[SICONOS_FRICTION_3D_IPARAM_RESCALING]>0) */
/*   { */
/*     size_t nc = problem->numberOfContacts; */
/*     size_t n = problem->M->size0; */
/*     size_t m = 3 * nc; */

/*     double norm_b = NV_nrm2(m, balanced_problem->b); */
/*     double norm_q = NV_nrm2(n, balanced_problem->q); */
/*     double error_balancing = 1e24; */
/*     double tolerance = options->dparam[SICONOS_DPARAM_TOL]; */
/*     gfc3d_compute_error(balanced_problem,  reaction, velocity, globalVelocity, */
/*                         tolerance, options, */
/*                         norm_q, norm_b,  &error_balancing); */

/*     /\* Come back to original variables *\/ */
/*     gfc3d_balancing_back_to_original_variables(balanced_problem, options, */
/*                                                reaction, velocity, globalVelocity); */

/*     norm_b = NV_nrm2(m, problem->b); */
/*     norm_q = NV_nrm2(n, problem->q); */
/*     double error =0.0; */
/*     gfc3d_compute_error(problem,  reaction, velocity, globalVelocity, */
/*                         tolerance, options, */
/*                         norm_q, norm_b,  &error); */

/*     numerics_printf_verbose(0,"error with balancing = %8.4e", error_balancing); */
/*     numerics_printf_verbose(0,"error with original = %8.4e", error); */
/*   } */
/*   //else continue */

/*   return 0; */

/* } */

#ifdef DUMP_PROBLEM
static int fccounter = 0;
#endif

#ifdef DUMP_PROBLEM_IF_INFO
static int fccounter = 0;
#endif

static int gfc2d_driver_body(GlobalFrictionContactProblem* problem, double* reaction,
                             double* velocity, double* globalVelocity,
                             SolverOptions* options) {
  assert(options->isSet);
  DEBUG_EXPR(NV_display(globalVelocity, problem->M->size0););

#ifdef DUMP_PROBLEM
  char fname[256];
  int ncc = problem->numberOfContacts;
  snprintf(fname, sizeof(fname), "gfc2d_granularflowonwall_%.5d_%.5d.dat", ncc, fccounter++);
  printf("Dump %s file\n", fname);

  FILE* foutput = fopen(fname, "w");
  globalFrictionContactProblem_printInFile(problem, foutput);
  fclose(foutput);
#endif

  //  verbose=1;

  if (verbose > 0) solver_options_print(options);

  /* Solver name */
  /*  const char* const  name = options->solverName;*/

  int info = -1;

  if (problem->dimension != 2)
    info = numerics_error(
        "gfc2d_driver",
        "Dimension of the problem : problem-> dimension is not compatible or is not set");

  /* if there is no contact, we compute directly the global velocity as M^{-1}q */
  int m = problem->H->size1;
  if (m == 0) {
    numerics_printf_verbose(
        1, "---- GFC2D - DRIVER . No contact case. Direct computation of global velocity");
    globalFrictionContact_computeGlobalVelocity(problem, reaction, globalVelocity);
    return 0;
  }

  /* Non Smooth Gauss Seidel (NSGS) */
  switch (options->solverId) {
    case SICONOS_GLOBAL_FRICTION_2D_NSN_AC: {
      gfc2d_nonsmooth_Newton_AlartCurnier(problem, reaction, velocity, globalVelocity, &info,
                                          options);
      break;
    }
    case SICONOS_GLOBAL_FRICTION_2D_VI_FPP: {
      gfc2d_VI_FixedPointProjection(problem, reaction, velocity, globalVelocity, &info,
                                    options);
      break;
    }
    case SICONOS_GLOBAL_FRICTION_2D_VI_EG: {
      gfc2d_VI_ExtraGradient(problem, reaction, velocity, globalVelocity, &info, options);
      break;
    }
    case SICONOS_GLOBAL_FRICTION_2D_NSGS_WR: {
      gfc2d_nsgs_wr(problem, reaction, velocity, globalVelocity, &info, options);
      break;
    }
    case SICONOS_FRICTION_2D_NSGS: {
      numerics_printf_verbose(
          1,
          " ========================== Call NSGS solver with reformulation into "
          "Friction-Contact 2D problem ==========================\n");
      // We compute only if the local problem has contacts
      DEBUG_PRINTF("Number of contacts = %i \n", problem->H->size1 / 3);
      if (problem->H->size1 > 0) {
        // Reformulation
        numerics_printf_verbose(
            1, "Reformulation info a reduced problem onto local variables ...\n");
        GlobalFrictionContactFactors* factors = NULL;
        FrictionContactProblem* localproblem =
            globalFrictionContact_reduce_to_FrictionContact_with_factors(problem, &factors);
        DEBUG_EXPR(frictionContactProblem_display(localproblem););

        // call solver for the local problem
        info = fc2d_driver(localproblem, reaction, velocity, options);

        globalFrictionContact_computeGlobalVelocity_with_factors(problem, factors, reaction,
                                                                 globalVelocity);

        /* /\* Number of contacts *\/ */
        /* int nc = problem->numberOfContacts; */
        /* /\* Dimension of the problem *\/ */
        /* int m = 3 * nc; */
        /* int n = problem->M->size0; */
        /* double norm_q = NV_nrm2(n, problem->q); */
        /* double norm_b = NV_nrm2(m, problem->b); */
        /* double error; */
        /* gfc3d_compute_error(problem,  reaction, velocity, globalVelocity,
         * options->dparam[SICONOS_DPARAM_TOL], options, norm_q, norm_b, &error); */

        frictionContactProblem_free(localproblem);
        globalFrictionContact_factors_free(factors);
      } else {
        globalFrictionContact_computeGlobalVelocity(problem, reaction, globalVelocity);
        info = 0;
      }

      break;
    }
    default: {
      CHECK_ARG(0, "Numerics, gfc3d_driver failed. Unknown solver %d.\n");
    }
  }

  return info;
}

/* int gfc3d_checkTrivialCaseGlobal(int n, double* q, double* velocity, double* reaction,
 * double * globalVelocity, SolverOptions* options) */
/* { */
/*   /\* norm of vector q *\/ */
/*   /\*   double qs = NV_nrm2(n, q); *\/ */
/*   /\*   int i; *\/ */
/*   int info = -1; */
/*   /\*   if( qs <= DBL_EPSILON )  *\/ */
/*   /\*     { *\/ */
/*   /\*       // q norm equal to zero (less than DBL_EPSILON) *\/ */
/*   /\*       // -> trivial solution: reaction = 0 and velocity = q *\/ */
/*   /\*       for( i = 0 ; i < n ; ++i ) *\/ */
/*   /\*  { *\/ */
/*   /\*    velocity[i] = q[i]; *\/ */
/*   /\*    reaction[i] = 0.; *\/ */
/*   /\*  } *\/ */
/*   /\*       iparam[2] = 0; *\/ */
/*   /\*       iparam[4]= 0; *\/ */
/*   /\*       dparam[1] = 0.0; *\/ */
/*   /\*       dparam[3] = 0.0; *\/ */
/*   /\*       info = 0; *\/ */
/*   /\*       if(iparam[1]>0) *\/ */
/*   /\*  printf("fc3d driver, norm(q) = 0, trivial solution reaction = 0, velocity = q.\n");
 * *\/ */
/*   /\*     } *\/ */
/*   return info; */
/* } */

/* The driver call opens the cache of the error (rho computed once per solve, see
 * natural_map_error_cache_begin). */
int gfc2d_driver(GlobalFrictionContactProblem* problem, double* reaction, double* velocity,
                 double* globalVelocity, SolverOptions* options) {
  natural_map_error_cache_begin(options);
  int info = gfc2d_driver_body(problem, reaction, velocity, globalVelocity, options);
  natural_map_error_cache_end(options);
  return info;
}
