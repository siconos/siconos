// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include <assert.h>  // for assert
#include <math.h>    // for fabs, sqrt, fmax, INFINITY
#include <stdio.h>   // for NULL, printf
#include <stdlib.h>  // for calloc, free, malloc
#include <time.h>

#include "FrictionContact_options.h"  // for SICONOS_FRICTION_3D_ADMM_I...
#include "NumericsFwd.h"              // for SolverOptions, GlobalFrict...
#include "NumericsMatrix.h"           // for NM_gemv, NumericsMatrix
#include "NumericsSparseMatrix.h"     // for NSM_TRIPLET ...
#include "SiconosBlas.h"              // for cblas_dcopy, cblas_dscal
#include "SolverOptions.h"            // for SolverOptions, solver_opti...
#include "float.h"                    // for DBL_EPSILON
#include "gfc3d_Solvers.h"            // for gfc3d_checkTrivialCaseGlobal
#include "gfc3d_balancing.h"
#include "gfc3d_compute_error.h"  // for gfc3d_compute_error
#include "gfc3d_ipm.h"
#include "numerics_errors.h"
#include "numerics_verbose.h"
#include "projection_soc.h"  // for soc_dual_projection_3d
#include "solver_registry.h"

/* #define DEBUG_NOCOLOR */
/* #define DEBUG_STDOUT */
/* #define DEBUG_MESSAGES */
#include "NumericsVector.h"
#include "siconos_debug.h"

typedef struct {
  double* reaction_hat;
  double* reaction_k;
  double* u_hat;
  double* u_k;
  double* u;
  double* b_full;
  double* u_old;
  double* sliding_direction;
  double* sliding_direction_old;
} Gfc3d_ADDM_data;

/** pointer to function used to call local solver */
typedef int (*LinearSolverPtr)(NumericsMatrix* M, double* b, size_t nrhs);

void gfc3d_ADMM_init(GlobalFrictionContactProblem* problem, SolverOptions* options) {
  size_t nc = (size_t)problem->numberOfContacts;
  size_t n = (size_t)problem->M->size0;
  size_t m = 3 * nc;
  if (!options->dWork || options->dWorkSize < m + n) {
    if (options->dWork) free(options->dWork);
    options->dWork = (double*)calloc(m + n, sizeof(double));
    options->dWorkSize = m + n;
  }
  if (options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_ACCELERATION] ==
          SICONOS_FRICTION_3D_ADMM_ACCELERATION ||
      options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_ACCELERATION] ==
          SICONOS_FRICTION_3D_ADMM_ACCELERATION_AND_RESTART ||
      options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_ACCELERATION] ==
          SICONOS_FRICTION_3D_ADMM_NO_ACCELERATION) /* Could be optimized */
  {
    options->solverData = (Gfc3d_ADDM_data*)malloc(sizeof(Gfc3d_ADDM_data));
    Gfc3d_ADDM_data* data = (Gfc3d_ADDM_data*)options->solverData;
    *data = (Gfc3d_ADDM_data){0};  // everybody to null

    data->reaction_hat = (double*)calloc(m, sizeof(double));
    data->reaction_k = (double*)calloc(m, sizeof(double));
    data->u_hat = (double*)calloc(m, sizeof(double));
    data->u_k = (double*)calloc(m, sizeof(double));
    data->u = (double*)calloc(m, sizeof(double));
    data->b_full = (double*)calloc(m, sizeof(double));
    if (options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_FULL_H] ==
        SICONOS_FRICTION_3D_ADMM_FULL_H_YES) {
      data->u_old = (double*)calloc(m, sizeof(double));
      data->sliding_direction = (double*)calloc(2 * nc, sizeof(double));
      data->sliding_direction_old = (double*)calloc(2 * nc, sizeof(double));
    }
  }
}
void gfc3d_ADMM_free(GlobalFrictionContactProblem* problem, SolverOptions* options) {
  if (options->solverData) {
    Gfc3d_ADDM_data* data = (Gfc3d_ADDM_data*)options->solverData;
    free(data->reaction_hat);
    data->reaction_hat = NULL;
    free(data->u_hat);
    data->u_hat = NULL;
    free(data->reaction_k);
    data->reaction_k = NULL;
    free(data->u_k);
    data->u_k = NULL;
    free(data->b_full);
    data->b_full = NULL;
    free(data->u);
    data->u = NULL;
    if (data->u_old) free(data->u_old);
    data->u_old = NULL;
    if (data->sliding_direction) free(data->sliding_direction);
    data->sliding_direction = NULL;
    if (data->sliding_direction_old) free(data->sliding_direction_old);
    data->sliding_direction_old = NULL;
    free(options->solverData);
  }
  options->solverData = NULL;
}

static double gfc3d_admm_select_rho(NumericsMatrix* M, NumericsMatrix* H, int* is_rho_variable,
                                    SolverOptions* restrict options) {
  double rho = 0.0;

  /* initial rho */
  if (options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_INITIAL_RHO] ==
      SICONOS_FRICTION_3D_ADMM_INITIAL_RHO_GIVEN) {
    rho = options->dparam[SICONOS_FRICTION_3D_ADMM_RHO];
  } else if (options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_INITIAL_RHO] ==
             SICONOS_FRICTION_3D_ADMM_INITIAL_RHO_NORM_INF) {
    double norm_1_M = NM_norm_1(M);
    double norm_1_H = NM_norm_1(H);
    if ((fabs(norm_1_H) > DBL_EPSILON) && (fabs(norm_1_M) > DBL_EPSILON))
      rho = norm_1_M / norm_1_H;
    else
      rho = options->dparam[SICONOS_FRICTION_3D_ADMM_RHO];
  } else if (options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_INITIAL_RHO] ==
             SICONOS_FRICTION_3D_ADMM_INITIAL_RHO_EIGENVALUES) {
    double lambda_max = NM_iterated_power_method(M, 1e-08, 100);
    double lambda_min = 1.0 / NM_iterated_power_method(NM_LU_inv(M), 1e-08, 100);

    numerics_printf_verbose(1, "---- GFC3D - ADMM - largest eigenvalue of M = %g ",
                            lambda_max);
    numerics_printf_verbose(1, "---- GFC3D - ADMM - smallest eigenvalue of M = %g ",
                            lambda_min);

    rho = sqrt(lambda_max * lambda_min);
  } else {
    numerics_error_log(
        "gfc3d_admm_select_rho",
        "options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_INITIAL_RHO] unknow value");
    return INFINITY;
  }

  /* rho adaptive from initial rho */
  if (options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_RHO_STRATEGY] ==
          SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY_RESIDUAL_BALANCING ||
      options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_RHO_STRATEGY] ==
          SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY_SCALED_RESIDUAL_BALANCING) {
    *is_rho_variable = 1;
  } else
    *is_rho_variable = 0;
  return rho;
}

static inline void compute_sliding_direction(int nc, double* u, double* sliding_direction,
                                             double* normUT_work) {
  NV_cone_tangential_norms_3d(u, nc, normUT_work);
  for (int contact = 0; contact < nc; contact++) {
    int pos = contact * 3;
    double normUT = normUT_work[contact];
    if (normUT > DBL_EPSILON) {
      sliding_direction[contact * 2] = u[pos + 1] / normUT;
      sliding_direction[contact * 2 + 1] = u[pos + 2] / normUT;
    } else {
      sliding_direction[contact * 2] = 0.0;
      sliding_direction[contact * 2 + 1] = 0.0;
    }
  }
}

static inline void gfc3d_admm_compute_full_b(int nc, double* u, double* mu, double* b,
                                             double* b_s, SolverOptions* options, int update_b,
                                             double* normUT_work)

{
  if (update_b) {
    cblas_dcopy(3 * nc, b, 1, b_s, 1);
    if (options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_UPDATE_S] ==
        SICONOS_FRICTION_3D_ADMM_UPDATE_S_YES) {
      NV_cone_tangential_norms_3d(u, nc, normUT_work);
      for (int contact = 0; contact < nc; ++contact) {
        int pos = contact * 3;
        b_s[pos] += mu[contact] * normUT_work[contact];
      }
    }
  }
}

static inline void gfc3d_admm_compute_full_h(int nc, double* u, double* mu, NumericsMatrix* H,
                                             NumericsMatrix* H_full, double* normUT_work) {
  NumericsMatrix* H_correction = NM_create(NM_SPARSE, 3 * nc, 3 * nc);
  NM_triplet_alloc(H_correction, 3 * nc);
  H_correction->sparse->origin = NSM_TRIPLET;

  NV_cone_tangential_norms_3d(u, nc, normUT_work);
  for (int contact = 0; contact < nc; contact++) {
    int pos = contact * 3;
    double normUT = normUT_work[contact];

    if (normUT > DBL_EPSILON) {
      NM_entry(H_correction, (size_t)pos, (size_t)(pos + 1),
               mu[contact] * u[pos + 1] / normUT);
      NM_entry(H_correction, (size_t)pos, (size_t)(pos + 2),
               mu[contact] * u[pos + 2] / normUT);
    } else {
      /* This really set entry to 0: note that with old NM_zentry
       there were a bug here as 0.0 was not added. NM_entry may be
       improved to remove entry from sparse matrices, but would it be
       more efficient? */
      NM_entry(H_correction, (size_t)pos, (size_t)(pos + 1), 0.0);
      NM_entry(H_correction, (size_t)pos, (size_t)(pos + 2), 0.0);
    }
    NM_entry(H_correction, (size_t)pos, (size_t)pos, 1.0);
    NM_entry(H_correction, (size_t)(pos + 1), (size_t)(pos + 1), 1.0);
    NM_entry(H_correction, (size_t)(pos + 2), (size_t)(pos + 2), 1.0);
  }
  DEBUG_EXPR(NM_display(H_correction););

  // DEBUG_EXPR(NM_display(H));
  CHECK_RETURN(NM_gemm(1.0, H, H_correction, 0.0, H_full) == NUMERICS_OK);
  NM_clear(H_correction);

  DEBUG_EXPR(NM_display(H_full));
  DEBUG_END("gfc3d_ADMM_compute_H_correction(...)\n");
  /* getchar();  */
}

static void gfc3d_print_problem_info(GlobalFrictionContactProblem* restrict problem,
                                     SolverOptions* restrict options) {
  NumericsMatrix* M = problem->M;
  NumericsMatrix* H = problem->H;
  size_t nc = (size_t)problem->numberOfContacts;
  size_t n = (size_t)problem->M->size0;
  size_t m = 3 * nc;
  double* q = problem->q;
  double* b = problem->b;
  double norm_q = cblas_dnrm2((blasint)n, q, 1);
  double norm_b = cblas_dnrm2((blasint)m, b, 1);

  if (options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_GET_PROBLEM_INFO] ==
      SICONOS_FRICTION_3D_ADMM_GET_PROBLEM_INFO_YES) {
    numerics_printf_verbose(1, "---- GFC3D - ADMM - Problem information");
    numerics_printf_verbose(1, "---- GFC3D - ADMM - 1-norm of M = %g norm of q = %g ",
                            NM_norm_1(M), norm_q);
    numerics_printf_verbose(1, "---- GFC3D - ADMM - inf-norm of M = %g ", NM_norm_inf(M));
    double eig_max = NM_iterated_power_method(M, 1e-08, 100);
    double eig_min = 1. / NM_iterated_power_method(NM_LU_inv(M), 1e-08, 100);
    numerics_printf_verbose(1, "---- GFC3D - ADMM - largest eigenvalue of M = %g ", eig_max);
    numerics_printf_verbose(1, "---- GFC3D - ADMM - smallest eigenvalue of M = %g ", eig_min);
    numerics_printf_verbose(1, "---- GFC3D - ADMM - conditioning of M = %g ",
                            eig_max / eig_min);

    numerics_printf_verbose(1, "---- GFC3D - ADMM - 1-norm of H = %g norm of b = %g ",
                            NM_norm_1(H), norm_b);
    numerics_printf_verbose(1, "---- GFC3D - ADMM - inf-norm of H = %g ", NM_norm_inf(H));
    numerics_printf_verbose(
        1, "---- GFC3D - ADMM - nnz M = %8zu density = %9.4f, size = (%zu, %zu)", NM_nnz(M),
        (double)NM_nnz(M) / 1.0 / (double)n / (double)n, n, n);
    numerics_printf_verbose(1, "---- GFC3D - ADMM - nnz H = %8zu density = %9.4f, mu = %.2e",
                            NM_nnz(H), (double)NM_nnz(H) / 1.0 / (double)n / (double)m,
                            problem->mu[0]);
    /* W = NM_create(NM_SPARSE,n,n); */
    /* NM_triplet_alloc(W, n); */
    /* W->sparse->origin = NSM_TRIPLET; */
    /* NM_gemm(1.0, H, Htrans, 0.0, W); */
    /* numerics_printf_verbose(1,"---- GFC3D - ADMM - 1-norm of HH^T = %g  ", NM_norm_1(W)); */
    /* numerics_printf_verbose(1,"---- GFC3D - ADMM - largest eigenvalue of HH^T = %g ",
     * NM_iterated_power_method(W, 1e-08, 100)); */
    /* numerics_printf_verbose(1,"---- GFC3D - ADMM - smallest eigenvalue of HH^T = %g ",
     * NM_iterated_power_method(NM_inv(W), 1e-08, 100)); */
    if (NM_is_symmetric(M)) {
      numerics_printf_verbose(1, "---- GFC3D - ADMM -  M is symmetric");
    } else {
      numerics_printf_verbose(1, "---- GFC3D - ADMM -  M is not symmetric");
    }
    // NM_clear(W);
  }
}

void gfc3d_ADMM(GlobalFrictionContactProblem* restrict problem_original,
                double* restrict reaction, double* restrict velocity,
                double* restrict globalVelocity, int* restrict info,
                SolverOptions* restrict options) {
  /* verbose=1; */

  int* iparam = options->iparam;
  double* dparam = options->dparam;
  size_t nc = (size_t)problem_original->numberOfContacts;
  size_t n = (size_t)problem_original->M->size0;
  size_t m = 3 * nc;

  /**************************************************************************/
  /* Balancing                        ***************************************/
  /**************************************************************************/

  GlobalFrictionContactProblem* problem = gfc3d_balancing_problem(problem_original, options);
  gfc3d_balancing_go_to_balanced_variables(problem, options, reaction, velocity,
                                           globalVelocity);
  GlobalFrictionContactProblem* original_problem = NULL;
  if (iparam[SICONOS_FRICTION_3D_IPARAM_RESCALING] > 0) {
    GlobalFrictionContactProblem_balancing_data* data =
        (GlobalFrictionContactProblem_balancing_data*)problem->env;
    original_problem = data->original_problem;
    assert(original_problem);
    original_problem->norm_b = cblas_dnrm2((blasint)m, original_problem->b, 1);
    original_problem->norm_q = cblas_dnrm2((blasint)n, original_problem->q, 1);
  }

  double* q = problem->q;
  double* b = problem->b;
  double* mu = problem->mu;

  NumericsMatrix* M_original = problem->M;
  NumericsMatrix* H_original = problem->H;

  /**************************************************************************/
  /* Change storage                        **********************************/
  /**************************************************************************/

  if (iparam[SICONOS_FRICTION_3D_IPARAM_SPARSE_STORAGE] ==
      SICONOS_FRICTION_3D_FORCED_SPARSE_STORAGE) {
    if (problem->M->storageType == NM_SPARSE_BLOCK) {
      DEBUG_PRINT("Force a copy to sparse storage type\n");
      problem->M = NM_copy_to_sparse(M_original, DBL_EPSILON);
    }

    if (problem->H->storageType == NM_SPARSE_BLOCK) {
      DEBUG_PRINT("Force a copy to sparse storage type\n");
      problem->H = NM_copy_to_sparse(H_original, DBL_EPSILON);
    }
  }

  /**************************************************************************/
  /***************** Strategies for dealing with symmetry *******************/
  /**************************************************************************/

  DEBUG_PRINT("Strategies for dealing with symmetry \n");

  options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_SYMMETRY] =
      SICONOS_FRICTION_3D_ADMM_SYMMETRIZE;
  options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_SYMMETRY] =
      SICONOS_FRICTION_3D_ADMM_FORCED_SYMMETRY;

  LinearSolverPtr linear_solver;
  NumericsMatrix* Msym = NULL;

  if (options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_SYMMETRY] ==
          SICONOS_FRICTION_3D_ADMM_CHECK_SYMMETRY ||
      options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_SYMMETRY] ==
          SICONOS_FRICTION_3D_ADMM_FORCED_ASYMMETRY) {
    *info = numerics_error("gfc3d_admm",
                           "iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_SYMMETRY] = %i is not "
                           "implemented\n only the forced symmetry is implemented",
                           options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_SYMMETRY]);
  } else if (options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_SYMMETRY] ==
             SICONOS_FRICTION_3D_ADMM_FORCED_SYMMETRY) {
    /* The symmetric version of the algorithm is used even if
     *  the system is not symmetric using the LU solver */
    if (verbose >= 1 && problem->M->size0 < 100) {
      if (!(NM_is_symmetric(problem->M))) {
        double d = NM_symmetry_discrepancy(problem->M);
        numerics_printf_verbose(1,
                                "gfc3d_admm ---- GFC3D - ADMM - M is not symmetric (%e) but "
                                "gfc3d_admm_symmetric  \nis called with LU solver",
                                d);
      }
    }
    linear_solver = &NM_LU_solve;
  } else if (options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_SYMMETRY] ==
             SICONOS_FRICTION_3D_ADMM_SYMMETRIZE) {
    /* The symmetric version of the algorithm is used and the matrix
     *is systematically symmetrized*/
    NumericsMatrix* MT = NM_transpose(problem->M);
    Msym = NM_add(1 / 2., problem->M, 1 / 2., MT);
    // NM_display(Msym);
    // getchar();
    problem->M = Msym;
    MT = NM_free(MT);
    linear_solver = &NM_Cholesky_solve;
  } else if (options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_SYMMETRY] ==
             SICONOS_FRICTION_3D_ADMM_ASSUME_SYMMETRY) {
    /* The symmetric version of the algorithm is used and we assume
     *  that the data are symmetric */
    linear_solver = &NM_Cholesky_solve;
  } else
    *info = numerics_error(
        "gfc3d_admm",
        "iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_SYMMETRY] = %i is not implemented",
        options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_SYMMETRY]);

  assert((int)problem->H->size1 == problem->numberOfContacts * problem->dimension);

  /**************************************************************************/
  /***************** Rescling cone    ******************* *******************/
  /**************************************************************************/

  /* /\* rescale problem on cone *\/ */
  double cone_scaling = 1.0;
  int rescaling_cone = 0;
  if (options->iparam[SICONOS_FRICTION_3D_IPARAM_RESCALING_CONE] ==
      SICONOS_FRICTION_3D_RESCALING_CONE_YES) {
    rescaling_cone = 1;
    cone_scaling = 0.1;
    numerics_printf_verbose(2, "The second order cone is rescaled such that mu = %f",
                            cone_scaling);
    NumericsMatrix* P = NM_create(NM_SPARSE, (int)m, (int)m);
    NM_triplet_alloc(P, (CS_INT)m);
    P->sparse->origin = NSM_TRIPLET;
    mu = (double*)malloc(nc * sizeof(double));
    b = (double*)malloc(m * sizeof(double));
    cblas_dcopy((blasint)m, problem->b, 1, b, 1);

    for (size_t contact = 0; contact < nc; ++contact) {
      int pos = (int)(contact * 3);
      NM_entry(P, (size_t)pos, (size_t)pos, cone_scaling / problem->mu[contact]);
      NM_entry(P, (size_t)(pos + 1), (size_t)(pos + 1), 1.0);
      NM_entry(P, (size_t)(pos + 2), (size_t)(pos + 2), 1.0);
      b[pos] = cone_scaling / problem->mu[contact] * b[pos];
      mu[contact] = cone_scaling;
    }
    P = NM_free(P);
    NumericsMatrix* Htrans = NM_transpose(problem->H);
    NumericsMatrix* H = NM_copy(problem->H);
    CHECK_RETURN(NM_gemm(1.0, P, Htrans, 0.0, Htrans) == NUMERICS_OK);
    CHECK_RETURN(NM_gemm(1.0, H, P, 0.0, H) == NUMERICS_OK);
    Htrans = NM_free(Htrans);
    H = NM_free(H);
  }

  /* storage for W = M + rho H H^T */

  NumericsMatrix* W = NM_create(NM_SPARSE, (int)n, (int)n);
  NM_triplet_alloc(W, (CS_INT)n);
  W->sparse->origin = NSM_TRIPLET;

  /* Maximum number of iterations */
  int itermax = iparam[SICONOS_IPARAM_MAX_ITER];
  /* Tolerance */
  double tolerance = dparam[SICONOS_DPARAM_TOL];

  /* Check for trivial case */
  *info = gfc3d_checkTrivialCaseGlobal((int)n, q, velocity, reaction, globalVelocity, options);

  /* Solver initialization continues below */

  double norm_q = cblas_dnrm2((blasint)n, q, 1);
  problem->norm_q = norm_q;
  double norm_b = cblas_dnrm2((blasint)m, b, 1);
  problem->norm_b = norm_b;

  int internal_allocation = 0;
  if (!(Gfc3d_ADDM_data*)options->solverData || !options->dWork ||
      options->dWorkSize != 2 * m + n) {
    gfc3d_ADMM_init(problem, options);
    internal_allocation = 1;
  }

  NumericsMatrix* H_full = NM_create(NM_SPARSE, (int)n, (int)m);
  NM_triplet_alloc(H_full, (CS_INT)n);
  H_full->sparse->origin = NSM_TRIPLET;

  // getchar();
  int is_rho_variable = 0;
  double rho = gfc3d_admm_select_rho(problem->M, problem->H, &is_rho_variable, options);
  if (rho <= DBL_EPSILON)
    *info =
        numerics_error("gfc3d_ADMM", "dparam[SICONOS_FRICTION_3D_ADMM_RHO] must be nonzero");

  double eta = dparam[SICONOS_FRICTION_3D_ADMM_RESTART_ETA];
  double br_tau = dparam[SICONOS_FRICTION_3D_ADMM_BALANCING_RESIDUAL_TAU];
  double br_phi = dparam[SICONOS_FRICTION_3D_ADMM_BALANCING_RESIDUAL_PHI];

  Gfc3d_ADDM_data* data = (Gfc3d_ADDM_data*)options->solverData;
  if (!data) *info = numerics_error("gfc3d_ADMM", "null options->solverData");

  double* normUT_work = (double*)malloc(nc * sizeof(double));

  double* v = globalVelocity;

  double* u = data->u;
  double* u_k = data->u_k;
  double* u_hat = data->u_hat;

  double* reaction_k = data->reaction_k;
  double* reaction_hat = data->reaction_hat;

  double* tmp_m = options->dWork;
  double* tmp_n = &options->dWork[m];

  cblas_dscal((blasint)m, 1.0 / rho, reaction, 1);

  cblas_dcopy((blasint)m, reaction, 1, reaction_k, 1);
  cblas_dcopy((blasint)m, u, 1, u_k, 1);

  cblas_dcopy((blasint)m, reaction, 1, reaction_hat, 1);
  cblas_dcopy((blasint)m, u, 1, u_hat, 1);

  double rho_k = 0.0, rho_ratio = 0.0;
  double e_k = INFINITY, e, alpha, r, s, residual, r_scaled, s_scaled;
  double norm_b_full = 0.0;
  double tau, tau_k = 1.0;

  rho_k = rho;
  int has_rho_changed = 1;

  int with_full_Jacobian = options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_FULL_H];
  int has_full_H_changed = 1;

  double* b_full = data->b_full;

  double* sliding_direction = data->sliding_direction;
  double* sliding_direction_old = data->sliding_direction_old;
  double* u_old = data->u_old;
  if (with_full_Jacobian) cblas_dcopy((blasint)m, u, 1, u_old, 1);

  NumericsMatrix* M = problem->M;
  NumericsMatrix* H = problem->H;
  NumericsMatrix* Htrans = NM_transpose(problem->H);

  int update_b = 1;  // this flag should be removed.

  ComputeErrorGlobalPtr computeError = NULL;

  if (options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_UPDATE_S] ==
      SICONOS_FRICTION_3D_ADMM_UPDATE_S_YES) {
    computeError = &gfc3d_compute_error;
  } else {
    computeError = &gfc3d_compute_error_convex;
  }

  /* double * normUT_old  = (double *) malloc(nc*sizeof(double)); */
  /* double * normUT_current  = (double *) malloc(nc*sizeof(double)); */
  /* double delta_normUT =0.0; */
  /* projection. loop through the contact points */
  /* for (int contact = 0 ; contact < nc ; ++contact) */
  /* { */
  /*   problem->mu[contact]=0.6; */
  /* } */

  gfc3d_print_problem_info(problem, options);

  int iter = 0;      /* Current iteration number */
  double error = 1.; /* Current error */
  int hasNotConverged = 1;
  assert(rho > 0);
  /**************************************************************************/
  /***********************************************  ADMM iterations *********/
  /**************************************************************************/
  numerics_printf_verbose(1,
                          "| iter | rho       | full (e)  | primal r. | eps_primal|  dual r.  "
                          "| eps_dual  |   error   | tolerance |");
  numerics_printf_verbose(1,
                          "-------------------------------------------------------------------"
                          "-------------------------------------");

  while ((iter < itermax) && (hasNotConverged > 0)) {
    ++iter;
    /********************/
    /*  0 - Compute b   */
    /********************/
    gfc3d_admm_compute_full_b((int)nc, u, mu, b, b_full, options, update_b, normUT_work);

    /********************/
    /*  1 - Compute v */
    /********************/
    if (with_full_Jacobian || has_rho_changed) {
      if (with_full_Jacobian) {
        /* for (int contact = 0 ; contact < nc ; ++contact) */
        /* { */
        /*   int pos = contact * 3; */
        /*   normUT_old[contact] = sqrt(u_old[pos + 1] * u_old[pos + 1] + u_old[pos + 2] *
         * u_old[pos + 2]); */
        /*   normUT_current[contact] = sqrt(u[pos + 1] * u[pos + 1] + u[pos + 2] * u[pos + 2]);
         */
        /* } */
        /* cblas_daxpy(nc, -1.0, normUT_current, 1, normUT_old, 1); */
        /* delta_normUT = cblas_dnrm2(nc, normUT_old, 1); */
        /* printf("delta_normUT = %8.4e\n", delta_normUT); */
        /* printf("normUT = %8.4e\n", cblas_dnrm2(nc, normUT_current, 1)); */

        /* test if we need to update H_full */
        compute_sliding_direction((int)nc, u, sliding_direction, normUT_work);
        compute_sliding_direction((int)nc, u_old, sliding_direction_old, normUT_work);
        cblas_daxpy((blasint)(2 * nc), -1.0, sliding_direction, 1, sliding_direction_old, 1);
        double delta_sliding_direction =
            cblas_dnrm2((blasint)(2 * nc), sliding_direction_old, 1);
        /* printf("delta_sliding_direction = %8.4e\n", delta_sliding_direction); */
        /* printf("norm_sliding_direction = %8.4e\n", cblas_dnrm2(2*nc, sliding_direction, 1));
         */

        double criteria = 0.0;
        if (cblas_dnrm2((blasint)(2 * nc), sliding_direction, 1) > DBL_EPSILON)
          criteria = fabs(delta_sliding_direction) /
                     cblas_dnrm2((blasint)(2 * nc), sliding_direction, 1);

        if (criteria > 1e-01) {
          /* printf("Recompute H_full\n"); */
          gfc3d_admm_compute_full_h((int)nc, u, mu, H, H_full, normUT_work);
          cblas_dcopy((blasint)(3 * nc), u, 1, u_old, 1);
          has_full_H_changed = 1;
        } else {
          has_full_H_changed = 0;
        }
        if (has_full_H_changed || has_rho_changed) {
          NM_free(W);
          W = NM_copy(M);
          NM_unpreserve(W);
          CHECK_RETURN(NM_gemm(rho, H_full, Htrans, 1.0, W) == NUMERICS_OK);
        }
      } else {
        NM_free(W);
        W = NM_copy(M);
        NM_unpreserve(W); /* if not unpreserve, the follwing operations are
                             not made on the destructible pointer */
        CHECK_RETURN(NM_gemm(rho, H, Htrans, 1.0, W) == NUMERICS_OK);
      }
      DEBUG_PRINT("M + rho H H^T: ");
      DEBUG_EXPR(NM_display(W));
    }

    /* compute the rhs */
    /* q --> v */
    cblas_dcopy((blasint)n, q, 1, v, 1);

    /* q +  rho H*( u -b + reaction_k) --> v */
    cblas_dcopy((blasint)m, u_hat, 1, tmp_m, 1);
    gfc3d_admm_compute_full_b((int)nc, u_hat, mu, b, b_full, options, update_b, normUT_work);
    cblas_daxpy((blasint)m, -1.0, b_full, 1, tmp_m, 1);
    if (with_full_Jacobian) {
      NM_gemv(rho, H_full, tmp_m, 1.0, v);
      NM_gemv(rho, H, reaction_hat, 1.0, v);
    } else {
      cblas_daxpy((blasint)m, 1.0, reaction_hat, 1, tmp_m, 1);
      NM_gemv(rho, H, tmp_m, 1.0, v);
    }

    /* Linear system solver */
    /* cblas_dcopy(n , w_k , 1 , v, 1); */
    if (with_full_Jacobian) {
      /* W destroyed */
      // NM_gesv_expert(W,v,NM_KEEP_FACTORS);
      NM_LU_solve(W, v, 1);
    } else {
      linear_solver(W, v, 1);
    }

    /********************/
    /*  2 - Compute u */
    /********************/

    /* H^T v_k - reaction_k + b */
    gfc3d_admm_compute_full_b((int)nc, u, mu, b, b_full, options, 0, normUT_work);

    cblas_dcopy((blasint)m, b_full, 1, u, 1);
    cblas_daxpy((blasint)m, -1.0, reaction_hat, 1, u, 1);
    NM_gemv(1.0, Htrans, v, 1.0, u);

    DEBUG_PRINT("before projection");
    DEBUG_EXPR(NV_display(u, m));

    /* projection. loop through the contact points */
    for (size_t contact = 0; contact < nc; ++contact) {
      int pos = (int)(contact * 3);
      soc_dual_projection_3d(&u[pos], mu[contact]);
    }

    double norm_u = cblas_dnrm2((blasint)m, u, 1);
    DEBUG_EXPR(NV_display(u, m));

    /*************************/
    /*  3 - Compute reaction */
    /*************************/

    /* - H^T v_k + u_k -b_full ->  reaction (We use reaction for storing the residual for a
     * while) */
    /* cblas_dscal(m, 0.0, reaction, 1);  */
    NM_gemv(-1.0, Htrans, v, 0.0, reaction);
    double norm_HTv = cblas_dnrm2((blasint)m, reaction, 1);

    gfc3d_admm_compute_full_b((int)nc, u, mu, b, b_full, options, 0, normUT_work);
    norm_b_full = cblas_dnrm2((blasint)m, b_full, 1);

    cblas_daxpy((blasint)m, -1.0, b_full, 1, reaction, 1);
    cblas_daxpy((blasint)m, 1.0, u, 1, reaction, 1);

    /* compute primal residual */
    r = cblas_dnrm2((blasint)m, reaction, 1); /* norm of the residual */

    /* compute the actual reaction */
    /* reaction_hat -  A v_k + u_k -b_full ->  reaction */
    cblas_daxpy((blasint)m, 1.0, reaction_hat, 1, reaction, 1);

    /* cblas_dscal(n, 0.0, tmp_n, 1); */
    NM_gemv(1.0 * rho, H, reaction, 0.0, tmp_n);
    double norm_rhoHr = cblas_dnrm2((blasint)n, tmp_n, 1);

    /*********************************/
    /*  3 - Acceleration and restart */
    /*********************************/

    DEBUG_EXPR(NV_display(u_hat, m));
    DEBUG_EXPR(NV_display(u, m));

    /* Compute dual residual */
    cblas_dcopy((blasint)m, u_hat, 1, tmp_m, 1);
    cblas_daxpy((blasint)m, -1.0, u, 1, tmp_m, 1);

    /* cblas_dscal(n, 0.0, tmp_n, 1); */
    double s_restart = rho * cblas_dnrm2((blasint)m, tmp_m, 1);

    NM_gemv(1.0 * rho, H, tmp_m, 0.0, tmp_n);
    s = cblas_dnrm2((blasint)n, tmp_n, 1);

    /* cblas_dcopy(m , u_k , 1 , tmp_m, 1); */
    /* cblas_daxpy(m, -1.0, u, 1, tmp_m , 1); */
    /* cblas_dscal(n, 0.0, tmp_n, 1); */
    /* NM_gemv(1.0*rho, H, tmp_m, 1.0, tmp_n); */
    /* double s_k = cblas_dnrm2(n , tmp_n , 1); */

    /*  Compute full residual for restart */
    e = r * r + s * s;
    e = r * r + s_restart * s_restart;

    DEBUG_PRINTF("residual e = %e \n", e);
    DEBUG_PRINTF("residual r = %e \n", r);
    DEBUG_PRINTF("residual s = %e \n", s);
    DEBUG_PRINTF("residual e_k = %e \n", e_k);
    /* DEBUG_PRINTF("residual s_k = %e \n", s_k); */
    DEBUG_PRINTF("eta  = %e \n", eta);
    if (options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_ACCELERATION] ==
            SICONOS_FRICTION_3D_ADMM_ACCELERATION ||
        options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_ACCELERATION] ==
            SICONOS_FRICTION_3D_ADMM_ACCELERATION_AND_RESTART) {
      if (e < eta * e_k) {
        tau = 0.5 * (1 + sqrt(1.0 + 4.0 * tau_k * tau_k));
        alpha = (tau_k - 1.0) / tau;

        cblas_dcopy((blasint)m, u, 1, u_hat, 1);
        cblas_dscal((blasint)m, 1 + alpha, u_hat, 1);
        cblas_daxpy((blasint)m, -alpha, u_k, 1, u_hat, 1);
        DEBUG_EXPR(NV_display(u_hat, m));

        cblas_dcopy((blasint)m, reaction, 1, reaction_hat, 1);
        cblas_dscal((blasint)m, 1 + alpha, reaction_hat, 1);
        cblas_daxpy((blasint)m, -alpha, reaction_k, 1, reaction_hat, 1);
        DEBUG_EXPR(NV_display(reaction_hat, m));
        DEBUG_PRINTF("Accelerate tau  = %e, \t tau_k  = %e \t alpha  = %e   \n", tau, tau_k,
                     alpha);
        numerics_printf_verbose(2, "Accelerate :tau  = %e, \t tau_k  = %e, \t alpha  = %e ",
                                tau, tau_k, alpha);
        tau_k = tau;
        e_k = e;
      } else {
        tau_k = 1.0;
        e_k = e_k / eta;
        /* e_k=e; */
        DEBUG_PRINTF("Restart tau_k  = %e \n", tau_k);
        numerics_printf_verbose(2, "Restart tau_k  = %e, e = %e\t, e_k = %e, e/e_k = %e\t",
                                tau_k, e, e_k, e / e_k);
        cblas_dcopy((blasint)m, reaction_k, 1, reaction_hat, 1);
        cblas_dcopy((blasint)m, u_k, 1, u_hat, 1);
      }
    } else if (options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_ACCELERATION] ==
               SICONOS_FRICTION_3D_ADMM_NO_ACCELERATION) {
      tau_k = 1.0;
      e_k = e_k / eta;
      numerics_printf_verbose(2, "No acceleration tau_k  = %e  \n", tau_k);
      cblas_dcopy((blasint)m, reaction_k, 1, reaction_hat, 1);
      cblas_dcopy((blasint)m, u_k, 1, u_hat, 1);
    } else {
      *info = numerics_error(
          "gfc3d_admm",
          " options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_ACCELERATION] value is "
          "not recognized");
    }

    rho_k = rho;
    /* numerics_printf_verbose(2, "gfc3d_admm. residuals : r  = %e, \t  s = %e \t s_k = %e", r,
     * s, s_k); */
    numerics_printf_verbose(2, "gfc3d_admm. residuals : r  = %e, \t  s = %e ", r, s);
    numerics_printf_verbose(2,
                            "gfc3d_admm. scaling   : norm_u  = %e, \t norm_HTv  = %e, \t "
                            "norm_b = %e, norm_b_full = %e, norm_rhoHr = %e\t",
                            norm_u, norm_HTv, norm_b, norm_b_full, norm_rhoHr);
    if (options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_RHO_STRATEGY] ==
        SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY_SCALED_RESIDUAL_BALANCING) {
      r_scaled = r / fmax(norm_u, (fmax(norm_HTv, norm_b_full)));
      s_scaled = s / (norm_rhoHr);
    } else {
      r_scaled = r;
      s_scaled = s;
    }
    numerics_printf_verbose(2,
                            "gfc3d_admm. scaled residuals : r_scaled  = %e, \t  s_scaled = %e",
                            r_scaled, s_scaled);

    if (is_rho_variable) {
      if (r_scaled > br_phi * s_scaled) {
        rho = br_tau * rho_k;
        has_rho_changed = 1;
      } else if (s_scaled > br_phi * r_scaled) {
        rho = rho_k / br_tau;
        has_rho_changed = 1;
      } else {
        /* keep the value of rho */
        has_rho_changed = 0;
      }
    } else {
      has_rho_changed = 0;
    }
    numerics_printf_verbose(2, "gfc3d_admm. rho = %5.2e\t, rho_k = %5.2e\t ", rho, rho_k);
    rho_ratio = rho_k / rho;

    DEBUG_PRINTF("rho =%e\t,rho_k =%e \n", rho, rho_k);

    cblas_dscal((blasint)m, rho_ratio, reaction, 1);
    cblas_dscal((blasint)m, rho_ratio, reaction_hat, 1);

    /* Next step */
    cblas_dcopy((blasint)m, reaction, 1, reaction_k, 1);
    cblas_dcopy((blasint)m, u, 1, u_k, 1);

    /*********************************/
    /*  4 - Stopping criterium       */
    /*********************************/

    int stopping_criterion = 0;

    /* old version */
    residual = sqrt(e);
    /* if (fabs(norm_q) > DBL_EPSILON) */
    /*   residual /= norm_q; */
    /* if (residual < tolerance) */
    /*   stopping_criterion =1; */
    /* printf("norm_b_full =%e, fmax(norm_u,(fmax(norm_HTv, norm_b_full)))=%e\n", norm_b_full,
     * fmax(norm_u,(fmax(norm_HTv, norm_b_full)))); */
    /* printf(" =%e, fmax(norm_u,(fmax(norm_HTv, norm_b_full)))=%e\n", norm_b_full,
     * fmax(norm_u,(fmax(norm_HTv, norm_b_full)))); */

    double scaling_error_primal =
        fmax(norm_u, (fmax(norm_HTv, norm_b_full))) + sqrt((double)m);
    double epsilon_primal = tolerance * scaling_error_primal;
    double scaling_error_dual = norm_rhoHr + sqrt((double)n);
    double epsilon_dual = tolerance * scaling_error_dual;

    if (r <= epsilon_primal && s <= epsilon_dual) stopping_criterion = 1;

    /* numerics_printf_verbose(1,"---- GFC3D - ADMM  - Iteration %i rho = %14.7e, full residual
     * (e) = %14.7e, tol = %14.7e", iter, rho, residual, tolerance); */
    /* numerics_printf_verbose(1,"---- GFC3D - ADMM  -                            primal
     * residual = %14.7e, epsilon_primal = %14.7e", r,  epsilon_primal); */
    /* numerics_printf_verbose(1,"---- GFC3D - ADMM  -                            dual residual
     * = %14.7e, epsilon_dual = %14.7e", s,  epsilon_dual); */
    numerics_printf_verbose(
        1, "|  %3i | %9.2e | %.3e | %.3e | %.3e | %.3e | %.3e | %.3e | %.3e |", iter, rho,
        residual, r, epsilon_primal, s, epsilon_primal, error, dparam[SICONOS_DPARAM_TOL]);

    int adapt_tolerance = 1;
    /* We check the full criterion at a given frequency */
    /* by forcing the stopping criterion at 1 but keeping the tolerance */
    if ((options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION_FREQUENCY] > 0) &&
        (iter % options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION_FREQUENCY] == 0)) {
      stopping_criterion = 1;
      adapt_tolerance = 0;
    }

    if (stopping_criterion) {
      /* check the full criterion */
      cblas_dscal((blasint)m, rho, reaction, 1);

      if (rescaling_cone) {
        for (size_t contact = 0; contact < nc; ++contact) {
          int pos = (int)(contact * 3);
          reaction[pos] = reaction[pos] * cone_scaling / problem->mu[contact];
        }
      }

      // double error_original=0.0;
      if (iparam[SICONOS_FRICTION_3D_IPARAM_RESCALING] > 0) {
        (*computeError)(problem, reaction, u, v, tolerance, options, norm_q, norm_b, &error);
        /* printf("############ error  = %g\n", error); */

        gfc3d_balancing_back_to_original_variables(problem, options, reaction, u, v);
        (*computeError)(original_problem, reaction, u, v, tolerance, options,
                        original_problem->norm_q, original_problem->norm_b, &error);
        // error_original = error;
        /* printf("############ error original = %g\n", error_original); */
      } else {
        (*computeError)(problem, reaction, u, v, tolerance, options, norm_q, norm_b, &error);
        /* printf("############ error  = %g\n", error); */
      }

      tmp_m = options->dWork; /* options->dWork may be reallocated by computeError */
      tmp_n = &options->dWork[m];

      numerics_printf_verbose(
          1, "---- GFC3D - ADMM  - Iteration %i rho = %14.7e \t full error = %14.7e", iter,
          rho, error);

      if (error < dparam[SICONOS_DPARAM_TOL]) {
        hasNotConverged = 0;
        numerics_printf_verbose(
            1, "---- GFC3D - ADMM  - Iteration %i rho = %14.7e \t full error = %14.7e", iter,
            rho, error);
      } else {
        numerics_printf_verbose(1,
                                "---- GFC3D - ADMM  - The tolerance on the  residual is not "
                                "sufficient to reach accuracy (error =  %14.7e)",
                                error);
        if (adapt_tolerance) {
          tolerance =
              tolerance *
              fmax(epsilon_dual / scaling_error_dual, epsilon_primal / scaling_error_primal) /
              error;
          numerics_printf_verbose(
              1, "---- GFC3D - ADMM  - We reduce the tolerance on the residual to %14.7e",
              tolerance);
        } else {
          numerics_printf_verbose(
              1, "---- GFC3D - ADMM  - We keep the tolerance on the residual to %14.7e",
              tolerance);
        }

        if (rescaling_cone) {
          for (size_t contact = 0; contact < nc; ++contact) {
            int pos = (int)(contact * 3);
            reaction[pos] = reaction[pos] * problem->mu[contact] / cone_scaling;
          }
        }
        cblas_dscal((blasint)m, 1.0 / rho, reaction, 1);

        if (rescaling_cone) {
          for (size_t contact = 0; contact < nc; ++contact) {
            int pos = (int)(contact * 3);
            reaction[pos] = reaction[pos] / problem->mu[contact];
          }
        }
        if (iparam[SICONOS_FRICTION_3D_IPARAM_RESCALING] > 0) {
          gfc3d_balancing_go_to_balanced_variables(problem, options, reaction, u, v);
        }
      }
      // getchar();
    }

    *info = hasNotConverged;
  }

  H_full = NM_free(H_full);

  if (iter == itermax) {
    cblas_dscal((blasint)m, rho, reaction, 1);
    if (iparam[SICONOS_FRICTION_3D_IPARAM_RESCALING] > 0) {
      gfc3d_balancing_back_to_original_variables(problem, options, reaction, u, v);
      (*computeError)(original_problem, reaction, u, v, tolerance, options,
                      original_problem->norm_q, original_problem->norm_b, &error);
    } else {
      (*computeError)(problem, reaction, u, v, tolerance, options, norm_q, norm_b, &error);
    }
    if (error < dparam[SICONOS_DPARAM_TOL]) {
      *info = 0;
    }
    numerics_printf_verbose(
        1, "---- GFC3D - ADMM  - Iteration %i rho = %14.7e \t full error = %14.7e", iter, rho,
        error);
  }

  cblas_dcopy((blasint)m, u, 1, velocity, 1);

  dparam[SICONOS_DPARAM_RESIDU] = error;
  iparam[SICONOS_IPARAM_ITER_DONE] = iter;

  /***** Free memory *****/
  problem = gfc3d_balancing_free(problem, options);
  W = NM_free(W);
  Htrans = NM_free(Htrans);
  free(normUT_work);

  if (options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_SYMMETRY] ==
      SICONOS_FRICTION_3D_ADMM_SYMMETRIZE) {
    Msym = NM_free(Msym);
  }

  if (internal_allocation) {
    gfc3d_ADMM_free(problem, options);
  }
}

void gfc3d_alternating_direction_method_of_multipliers_set_default(SolverOptions* options) {
  options->iparam[SICONOS_IPARAM_MAX_ITER] = 20000;

  options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION_FREQUENCY] = 50;

  options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_ACCELERATION] =
      SICONOS_FRICTION_3D_ADMM_ACCELERATION_AND_RESTART;
  options->iparam[SICONOS_FRICTION_3D_IPARAM_SPARSE_STORAGE] =
      SICONOS_FRICTION_3D_KEEP_STORAGE;

  options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_INITIAL_RHO] =
      SICONOS_FRICTION_3D_ADMM_INITIAL_RHO_GIVEN;
  /* SICONOS_FRICTION_3D_ADMM_INITIAL_RHO_NORM_INF; */
  /* SICONOS_FRICTION_3D_ADMM_INITIAL_RHO_EIGENVALUES; */

  options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_RHO_STRATEGY] =
      SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY_CONSTANT;
  // SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY_RESIDUAL_BALANCING;

  options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_GET_PROBLEM_INFO] =
      SICONOS_FRICTION_3D_ADMM_GET_PROBLEM_INFO_NO;

  options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_FULL_H] = SICONOS_FRICTION_3D_ADMM_FULL_H_NO;

  options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_UPDATE_S] =
      SICONOS_FRICTION_3D_ADMM_UPDATE_S_YES;

  options->dparam[SICONOS_DPARAM_TOL] = 1e-6;
  options->dparam[SICONOS_FRICTION_3D_ADMM_RHO] = 0.1;
  options->dparam[SICONOS_FRICTION_3D_ADMM_RESTART_ETA] = 0.999;
  options->dparam[SICONOS_FRICTION_3D_ADMM_BALANCING_RESIDUAL_TAU] = 2.0;
  options->dparam[SICONOS_FRICTION_3D_ADMM_BALANCING_RESIDUAL_PHI] = 10.0;

  options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_SYMMETRY] =
      SICONOS_FRICTION_3D_ADMM_FORCED_SYMMETRY;

  options->iparam[SICONOS_FRICTION_3D_IPARAM_RESCALING] = SICONOS_FRICTION_3D_RESCALING_NO;
  options->iparam[SICONOS_FRICTION_3D_IPARAM_RESCALING_CONE] =
      SICONOS_FRICTION_3D_RESCALING_CONE_NO;
  options->iparam[SICONOS_FRICTION_3D_ADMM_PRINTING_LIKE_IPM] =
      SICONOS_FRICTION_3D_ADMM_PRINTING_LIKE_IPM_TRUE;
}

/* ===========================================================================
 * Solver Registration
 * ===========================================================================
 * This registers SICONOS_GLOBAL_FRICTION_3D_ADMM in the global solver registry, enabling:
 * - Dynamic solver lookup by ID
 * - Runtime solver introspection
 * - Elimination of giant switch statements in drivers
 */

static int gfc3d_admm_init_wrap(void* problem, SolverOptions* options) {
  //  gfc3d_alternating_direction_method_of_multipliers_set_default(options);
  (void)problem;
  (void)options;

  return NUMERICS_OK;
}

static int gfc3d_admm_solve_wrap(void* problem, double* reaction, double* velocity,
                                 double* globalVelocity, SolverOptions* options) {
  int info = NUMERICS_OK;
  gfc3d_ADMM((GlobalFrictionContactProblem*)problem, reaction, velocity, globalVelocity, &info,
             options);
  return info;
}

static void gfc3d_admm_free_wrap(void* problem, SolverOptions* options) {
  /* Cleanup if needed */
  (void)problem;
  (void)options;
  gfc3d_ADMM_free((GlobalFrictionContactProblem*)problem, options);
}

REGISTER_SOLVER_3VAR(
    SICONOS_GLOBAL_FRICTION_3D_ADMM, "GFC3D_ADMM",
    "Alternating Direction Method of Multipliers for 3D Global Friction Contact",
    gfc3d_admm_init_wrap, gfc3d_admm_solve_wrap, gfc3d_admm_free_wrap,
    NULL, /* error function */
    gfc3d_alternating_direction_method_of_multipliers_set_default,
    20000, /* default_max_iter */
    1e-6,  /* default_tol */
    0 /* is_local_solver */);
