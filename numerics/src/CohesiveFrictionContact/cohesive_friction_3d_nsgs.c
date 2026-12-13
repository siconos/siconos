// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "cohesive_friction_3d_nsgs.h"

#include <assert.h>
#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "CohesiveFrictionContactProblem.h"
#include "CohesiveFrictionContact_options.h"
#include "FrictionContactProblem.h"
#include "FrictionContact_options.h"
#include "Friction_tools.h"
#include "NonSmoothGaussSeidel_options.h"
#include "NumericsArrays.h"
#include "NumericsMatrix.h"
#include "NumericsVector.h"
#include "SiconosBlas.h"
#include "SolverOptions.h"
#include "cohesive_friction_3d_compute_error.h"
#include "cohesive_friction_3d_local_problem_tools.h"
#include "cohesive_friction_3d_projection.h"
#include "fc3d_onecontact_nonsmooth_Newton_solvers.h"
#include "fc3d_projection.h"
#include "naming_conventions.h"
#include "natural_map_error.h"  // for natural_map_error_request_local_residual
#include "nsgs_generic.h"
#include "numerics_errors.h"
#include "numerics_verbose.h"
#include "op3x3.h"
#include "projection_ball.h"
#include "projection_soc.h"
#include "solver_registry.h"
#include "tolerance_manager.h"

/* #define DEBUG_NOCOLOR */
/* #define DEBUG_STDOUT */
/* #define DEBUG_MESSAGES */
#include "siconos_debug.h"

/** pointer to function used to update velocity and compute error */
typedef int (*CohesiveComputeErrorPtr)(CohesiveFrictionContactProblem*, double*, double*,
                                       double, SolverOptions*, double, double*);

static void perform_relaxation_3(double localreaction[3], double* oldreaction, double omega) {
  nsgs_relaxation(localreaction, oldreaction, 3, omega);
}

/* Projected over-relaxation: r <- P_K(omega r_new + (1 - omega) r_old), where K is the
 * friction cone for a contact and {-c_n} x disk(c_t) for a cohesive point.  The projection
 * is needed for omega > 1, since the extrapolated point may leave K. */
static void project_on_feasible_set(CohesiveFrictionContactProblem* problem,
                                    unsigned int contact, double r[3]) {
  unsigned int nc = (unsigned int)problem->numberOfContacts;
  if (contact < nc) {
    soc_projection_3d(r, problem->mu[contact]);
  } else {
    r[0] = -problem->c_n[contact - nc];
    ball_projection(&r[1], 2, problem->c_t[contact - nc]);
  }
}

static void perform_projected_relaxation(CohesiveFrictionContactProblem* problem,
                                         unsigned int contact, double localreaction[3],
                                         double* oldreaction, double omega) {
  nsgs_relaxation(localreaction, oldreaction, 3, omega);
  project_on_feasible_set(problem, contact, localreaction);
}

/* ===========================================================================
 * Anderson acceleration of the NSGS sweep (type II, Walker & Ni 2011)
 *
 * Let G be one NSGS sweep, x_k the reaction before the sweep, g_k = G(x_k) and
 * f_k = g_k - x_k.  With dF = [f_{i+1} - f_i], dG = [g_{i+1} - g_i] over the last m
 * sweeps, gamma = argmin ||f_k - dF gamma|| and
 *     x_{k+1} = P_K(g_k - dG gamma),
 * where P_K is the blockwise projection on the feasible set.  The history is
 * cleared when ||f_k|| > safeguard * ||f_{k-1}|| or the least-squares system is
 * singular.
 * =========================================================================== */
typedef struct {
  int m;       /* memory depth */
  int n;       /* problem size */
  int count;   /* number of stored columns */
  int head;    /* next column to overwrite */
  int has_old; /* f_old / g_old are valid */
  double reg;  /* relative Tikhonov regularization */
  double safeguard;
  double norm_f_old;
  double* dF;    /* n x m */
  double* dG;    /* n x m */
  double* f_old; /* n */
  double* g_old; /* n */
  double* f;     /* n */
  double* H;     /* m x m */
  double* gamma; /* m */
  int restarts;
} CohesiveAndersonState;

static CohesiveAndersonState* cohesive_anderson_new(int m, int n, double reg,
                                                    double safeguard) {
  CohesiveAndersonState* st = (CohesiveAndersonState*)calloc(1, sizeof(CohesiveAndersonState));
  st->m = m;
  st->n = n;
  st->reg = reg;
  st->safeguard = safeguard;
  st->dF = (double*)calloc((size_t)n * (size_t)m, sizeof(double));
  st->dG = (double*)calloc((size_t)n * (size_t)m, sizeof(double));
  st->f_old = (double*)calloc((size_t)n, sizeof(double));
  st->g_old = (double*)calloc((size_t)n, sizeof(double));
  st->f = (double*)calloc((size_t)n, sizeof(double));
  st->H = (double*)calloc((size_t)m * (size_t)m, sizeof(double));
  st->gamma = (double*)calloc((size_t)m, sizeof(double));
  return st;
}

static void cohesive_anderson_free(CohesiveAndersonState* st) {
  if (!st) return;
  free(st->dF);
  free(st->dG);
  free(st->f_old);
  free(st->g_old);
  free(st->f);
  free(st->H);
  free(st->gamma);
  free(st);
}

/* Solve the k x k SPD system H gamma = gamma (in place) by Cholesky.
 * Returns 0 on success, 1 if H is not numerically positive definite. */
static int cohesive_anderson_cholesky_solve(int k, double* H, double* x) {
  for (int j = 0; j < k; ++j) {
    double d = H[j + j * k];
    for (int l = 0; l < j; ++l) d -= H[j + l * k] * H[j + l * k];
    if (!(d > 0.0)) return 1;
    d = sqrt(d);
    H[j + j * k] = d;
    for (int i = j + 1; i < k; ++i) {
      double v = H[i + j * k];
      for (int l = 0; l < j; ++l) v -= H[i + l * k] * H[j + l * k];
      H[i + j * k] = v / d;
    }
  }
  for (int i = 0; i < k; ++i) { /* L y = b */
    double v = x[i];
    for (int l = 0; l < i; ++l) v -= H[i + l * k] * x[l];
    x[i] = v / H[i + i * k];
  }
  for (int i = k - 1; i >= 0; --i) { /* L^T x = y */
    double v = x[i];
    for (int l = i + 1; l < k; ++l) v -= H[l + i * k] * x[l];
    x[i] = v / H[i + i * k];
  }
  return 0;
}

/* x: reaction before the sweep, g: reaction after the sweep (overwritten by the
 * accelerated iterate, before projection). Returns 1 if an extrapolation was applied. */
static int cohesive_anderson_step(CohesiveAndersonState* st, const double* x, double* g) {
  const int n = st->n;
  double norm_f2 = 0.0;
  for (int i = 0; i < n; ++i) {
    st->f[i] = g[i] - x[i];
    norm_f2 += st->f[i] * st->f[i];
  }
  const double norm_f = sqrt(norm_f2);

  if (st->has_old && norm_f > st->safeguard * st->norm_f_old) {
    /* residual increased: restart from the plain sweep */
    st->count = 0;
    st->head = 0;
    st->restarts++;
  } else if (st->has_old) {
    double* dFc = st->dF + (size_t)st->head * (size_t)n;
    double* dGc = st->dG + (size_t)st->head * (size_t)n;
    for (int i = 0; i < n; ++i) {
      dFc[i] = st->f[i] - st->f_old[i];
      dGc[i] = g[i] - st->g_old[i];
    }
    st->head = (st->head + 1) % st->m;
    if (st->count < st->m) st->count++;
  }
  memcpy(st->f_old, st->f, (size_t)n * sizeof(double));
  memcpy(st->g_old, g, (size_t)n * sizeof(double));
  st->norm_f_old = norm_f;
  st->has_old = 1;

  const int k = st->count;
  if (k == 0) return 0;

  /* Normal equations (dF^T dF + lambda I) gamma = dF^T f */
  double diag_max = 0.0;
  for (int a = 0; a < k; ++a) {
    const double* Fa = st->dF + (size_t)a * (size_t)n;
    for (int b = 0; b <= a; ++b) {
      const double* Fb = st->dF + (size_t)b * (size_t)n;
      double s = 0.0;
      for (int i = 0; i < n; ++i) s += Fa[i] * Fb[i];
      st->H[a + b * k] = s;
      st->H[b + a * k] = s;
    }
    double s = 0.0;
    for (int i = 0; i < n; ++i) s += Fa[i] * st->f[i];
    st->gamma[a] = s;
    if (st->H[a + a * k] > diag_max) diag_max = st->H[a + a * k];
  }
  if (!(diag_max > 0.0)) return 0;
  const double lambda = st->reg * diag_max;
  for (int a = 0; a < k; ++a) st->H[a + a * k] += lambda;

  if (cohesive_anderson_cholesky_solve(k, st->H, st->gamma)) {
    st->count = 0;
    st->head = 0;
    st->restarts++;
    return 0;
  }
  for (int a = 0; a < k; ++a) {
    const double* Ga = st->dG + (size_t)a * (size_t)n;
    const double ga = st->gamma[a];
    for (int i = 0; i < n; ++i) g[i] -= ga * Ga[i];
  }
  return 1;
}

static double light_error_squared_3(double localreaction[3], double* oldreaction) {
  return nsgs_light_error_squared(localreaction, oldreaction, 3);
}

static double squared_norm_3(double localreaction[3]) {
  return nsgs_squared_norm(localreaction, 3);
}

static double calculate_light_error(double light_error_sum, unsigned int nc, double* reaction,
                                    double* norm_r) {
  double error = sqrt(light_error_sum);
  *norm_r = cblas_dnrm2((blasint)(nc * 3), reaction, 1);
  if (fabs(*norm_r) > DBL_EPSILON) error /= (*norm_r);
  return error;
}

static void accept_local_reaction_unconditionally(unsigned int contact, double* reaction,
                                                  double localreaction[3]) {
  memcpy(&reaction[contact * 3], localreaction, sizeof(double) * 3);
}

static void stats_iteration_callback(CohesiveFrictionContactProblem* problem,
                                     SolverOptions* options, double* reaction,
                                     double* velocity, double error) {
  if (options->callback) {
    options->callback->collectStatsIteration(options->callback->env,
                                             (size_t)(problem->numberOfContacts * 3), reaction,
                                             velocity, error, NULL);
  }
}

static void cohesive_fc3d_nsgs_update(int contact, CohesiveFrictionContactProblem* problem,
                                      CohesiveFrictionContactProblem* localproblem,
                                      double* reaction, SolverOptions* options) {
  /* Build a local problem for a specific contact
     reaction corresponds to the global vector (size n) of the global problem.
  */
  /* Call the update function which depends on the storage for MGlobal/MBGlobal */
  /* Build a local problem for a specific contact
     reaction corresponds to the global vector (size n) of the global problem.
  */

  /* The part of MGlobal which corresponds to the current block is copied into MLocal */
  cohesive_friction_3d_local_problem_fill_M(problem, localproblem, contact);

  /****  Computation of qLocal = qBlock + sum over a row of blocks in MGlobal of the products
     MLocal.reactionBlock, excluding the block corresponding to the current contact. ****/
  cohesive_friction_3d_local_problem_compute_q(problem, localproblem, reaction, contact);

  /* Friction coefficient for current block*/

  int nc = problem->numberOfContacts;
  if (contact < nc) {
    localproblem->dimension = problem->dimension;
    localproblem->numberOfContacts = 1;
    localproblem->numberOfCohesivePoints = 0;
    localproblem->mu[0] = problem->mu[contact];
    localproblem->c_n[0] = 0.0;
    localproblem->c_t[0] = 0.0;
  } else {
    localproblem->dimension = problem->dimension;
    localproblem->numberOfContacts = 0;
    localproblem->numberOfCohesivePoints = 1;
    localproblem->mu[0] = 0.0;
    localproblem->c_n[0] = problem->c_n[contact - nc];
    localproblem->c_t[0] = problem->c_t[contact - nc];
  }
}

static int cohesive_fc3d_nsgs_initialize_local_solver(
    struct CohesiveLocalProblemFunctionToolkit* local_function_toolkit,
    CohesiveFrictionContactProblem* problem, FrictionContactProblem* localproblem_contact,
    CohesiveFrictionContactProblem* localproblem_cohesion, SolverOptions* options) {
  SolverOptions* local_opts_contact = options->internalSolvers[0];
  SolverOptions* local_opts_cohesion = options->internalSolvers[1];

  if (problem->dimension == 3) {
    local_function_toolkit->copy_local_reaction = cpy3;
    local_function_toolkit->perform_relaxation = &perform_relaxation_3;
    local_function_toolkit->light_error_squared = &light_error_squared_3;
    local_function_toolkit->squared_norm = &squared_norm_3;
  }

  /** Create a Frictioncontactproblem for the initialization of contact local problem*/
  FrictionContactProblem* fc3d_problem = frictionContactProblem_new();
  fc3d_problem->numberOfContacts = problem->numberOfContacts;
  fc3d_problem->M = problem->M;

  /** Connect to local solver */
  switch (local_opts_contact->solverId) {
    /* Projection */
    case SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnCone: {
      local_function_toolkit->local_solver_contact = &fc3d_projectionOnCone_solve;
      local_function_toolkit->update_local_problem = &cohesive_fc3d_nsgs_update;
      local_function_toolkit->free_local_solver_contact = &fc3d_projection_free;
      fc3d_projection_initialize(fc3d_problem);
      break;
    }
    case SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnConeWithLocalIteration: {
      local_function_toolkit->local_solver_contact =
          &fc3d_projectionOnConeWithLocalIteration_solve;
      local_function_toolkit->update_local_problem = &cohesive_fc3d_nsgs_update;
      local_function_toolkit->free_local_solver_contact =
          &fc3d_projectionOnConeWithLocalIteration_free;
      fc3d_projectionOnConeWithLocalIteration_initialize(fc3d_problem, local_opts_contact);
      break;
    }

    /* Newton solver (Alart-Curnier) */
    case SICONOS_FRICTION_3D_ONECONTACT_NSN: {
      local_function_toolkit->local_solver_contact =
          &fc3d_onecontact_nonsmooth_Newton_solvers_solve;
      local_function_toolkit->update_local_problem = &cohesive_fc3d_nsgs_update;
      local_function_toolkit->free_local_solver_contact =
          &fc3d_onecontact_nonsmooth_Newton_solvers_free;
      fc3d_onecontact_nonsmooth_Newton_solvers_initialize(fc3d_problem, local_opts_contact);
      break;
    }
    case SICONOS_FRICTION_3D_ONECONTACT_NSN_GP: {
      local_function_toolkit->local_solver_contact =
          &fc3d_onecontact_nonsmooth_Newton_solvers_solve;
      local_function_toolkit->update_local_problem = &cohesive_fc3d_nsgs_update;
      local_function_toolkit->free_local_solver_contact =
          &fc3d_onecontact_nonsmooth_Newton_solvers_free;
      fc3d_onecontact_nonsmooth_Newton_solvers_initialize(fc3d_problem, local_opts_contact);
      break;
    }
    case SICONOS_FRICTION_3D_ONECONTACT_NSN_GP_HYBRID: {
      local_function_toolkit->local_solver_contact =
          &fc3d_onecontact_nonsmooth_Newton_solvers_solve;
      local_function_toolkit->update_local_problem = &cohesive_fc3d_nsgs_update;
      local_function_toolkit->free_local_solver_contact =
          &fc3d_onecontact_nonsmooth_Newton_solvers_free;
      fc3d_onecontact_nonsmooth_Newton_solvers_initialize(fc3d_problem, local_opts_contact);
      break;
    }

    default: {
      fc3d_problem->M = NULL;
      frictionContactProblem_free(fc3d_problem);
      return numerics_error(
          "cohesive_fc3d_nsgs_initialize_local_solver_contact",
          "Numerics, cohesive_fc3d_nsgs failed. Unknown internal solver : %s.\n",
          solver_options_id_to_name(local_opts_contact->solverId));
    }
  }
  /* the wrapper was only needed by the initialization of the contact local solver (none of
   * the initializers above keeps it); M belongs to the problem */
  fc3d_problem->M = NULL;
  frictionContactProblem_free(fc3d_problem);

  /** Connect to local solver */
  switch (local_opts_cohesion->solverId) {
    /* Projection */
    case SICONOS_COHESIVE_FRICTION_3D_PROJECTION: {
      local_function_toolkit->local_solver_cohesion = &cohesive_friction_3d_projection_solve;
      local_function_toolkit->update_local_problem = &cohesive_fc3d_nsgs_update;
      local_function_toolkit->free_local_solver_cohesion =
          &cohesive_friction_3d_projection_free;
      cohesive_friction_3d_projection_initialize(problem, local_opts_cohesion);
      break;
    }
    default: {
      return numerics_error(
          "cohesive_fc3d_nsgs_initialize_local_solver",
          "Numerics, cohesive_fc3d_nsgs failed. Unknown internal solver : %s.\n",
          solver_options_id_to_name(local_opts_contact->solverId));
    }
  }

  return 0;
}
static unsigned int* alloc_shuffled_contacts(CohesiveFrictionContactProblem* problem,
                                             SolverOptions* options) {
  unsigned int* scontacts = 0;
  unsigned int nc = (unsigned int)problem->numberOfContacts;
  unsigned int ncoh = (unsigned int)problem->numberOfCohesivePoints;
  if (options->iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE] ==
          SICONOS_FRICTION_3D_NSGS_SHUFFLE_TRUE ||
      options->iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE] ==
          SICONOS_FRICTION_3D_NSGS_SHUFFLE_TRUE_EACH_LOOP) {
    if (options->iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE_SEED] > 0) {
      srand((unsigned int)options->iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE_SEED]);
    } else
      srand(1);
    scontacts = (unsigned int*)malloc((nc + ncoh) * sizeof(unsigned int));
    for (unsigned int i = 0; i < (nc + ncoh); ++i) {
      scontacts[i] = i;
    }
    uint_shuffle(scontacts, (nc + ncoh));
  }
  return scontacts;
}
static unsigned int* alloc_freezing_contacts(CohesiveFrictionContactProblem* problem,
                                             SolverOptions* options) {
  unsigned int* fcontacts = 0;
  unsigned int nc = (unsigned int)problem->numberOfContacts;
  unsigned int ncoh = (unsigned int)problem->numberOfCohesivePoints;
  if (options->iparam[SICONOS_FRICTION_3D_NSGS_FREEZING_CONTACT] > 0) {
    fcontacts = (unsigned int*)malloc((nc + ncoh) * sizeof(unsigned int));
    for (unsigned int i = 0; i < (nc + ncoh); ++i) {
      fcontacts[i] = 0;
    }
  }
  return fcontacts;
}

/** Compliance applied to the local problems (see SICONOS_COHESIVE_FRICTION_COMPLIANCE) */
typedef struct {
  int strategy;
  double epsilon;
  double M[9]; /* compliant copy of the current diagonal block */
} CohesiveCompliance;

static int compliance_applies(const CohesiveCompliance* c, unsigned int contact,
                              unsigned int nc) {
  if (!c || c->strategy == SICONOS_COHESIVE_FRICTION_COMPLIANCE_NO || c->epsilon == 0.0)
    return 0;
  if (c->strategy == SICONOS_COHESIVE_FRICTION_COMPLIANCE_ALL) return 1;
  return contact >= nc;
}

static int solve_local_reaction(
    struct CohesiveLocalProblemFunctionToolkit* localProblemFunctionToolkit,
    unsigned int contact, CohesiveFrictionContactProblem* problem,
    CohesiveFrictionContactProblem* localproblem, FrictionContactProblem* localproblem_contact,
    double* reaction, SolverOptions* local_opts_contact, SolverOptions* local_opts_cohesion,
    double localreaction[3], CohesiveCompliance* compliance) {
  (*localProblemFunctionToolkit->update_local_problem)((int)contact, problem, localproblem,
                                                       reaction, local_opts_contact);

  /* Swap in a compliant copy of the diagonal block: the block of the problem (or the
   * diagonal blocks extracted from it) is never modified. */
  double* M_block = localproblem->M->dense;
  const int use_compliance =
      compliance_applies(compliance, contact, (unsigned int)problem->numberOfContacts);
  if (use_compliance) {
    memcpy(compliance->M, M_block, 9 * sizeof(double));
    compliance->M[0] += compliance->epsilon;
    compliance->M[4] += compliance->epsilon;
    compliance->M[8] += compliance->epsilon;
    localproblem->M->dense = compliance->M;
  }
  int info = 0;

  localProblemFunctionToolkit->copy_local_reaction(
      &(reaction[contact * (unsigned int)problem->dimension]), localreaction);
  if (contact < (unsigned int)problem->numberOfContacts) {
    local_opts_contact->iparam[SICONOS_FRICTION_3D_CURRENT_CONTACT_NUMBER] = (int)contact;
    localproblem_contact->numberOfContacts = 1;
    localproblem_contact->dimension = 3;  // just for display
    localproblem_contact->M = localproblem->M;
    localproblem_contact->q = localproblem->q;
    localproblem_contact->mu = localproblem->mu;

    info = (*localProblemFunctionToolkit->local_solver_contact)(
        localproblem_contact, localreaction, local_opts_contact);
  } else {
    local_opts_cohesion->iparam[SICONOS_COHESIVE_FRICTION_IPARAM_CURRENT_CONTACT_NUMBER] =
        (int)(contact - (unsigned int)problem->numberOfContacts);
    info = (*localProblemFunctionToolkit->local_solver_cohesion)(localproblem, localreaction,
                                                                 local_opts_cohesion);
  }
  if (use_compliance) localproblem->M->dense = M_block;
  return info;
}

#if 0
static int file_exists(const char* fname) {
  FILE* file;
  if ((file = fopen(fname, "r"))) {
    fclose(file);
    return 1;
  }
  return 0;
}
#endif

static void accept_local_reaction_filtered(int dimension, SolverOptions* local_opts,
                                           unsigned int contact, unsigned int iter,
                                           double* reaction, double localreaction[3]) {
  if (isnan(SOLVER_RESIDUAL(local_opts)) || isinf(SOLVER_RESIDUAL(local_opts)) ||
      SOLVER_RESIDUAL(local_opts) > 1.0) {
    DEBUG_EXPR(frictionContactProblem_display(localproblem));

    DEBUG_PRINTF(
        "Discard local reaction for contact %i at iteration %i "
        "with local_error = %e\n",
        contact, iter, SOLVER_RESIDUAL(local_opts));

    numerics_printf(
        "Discard local reaction for contact %i at iteration %i "
        "with local_error = %e",
        contact, iter, SOLVER_RESIDUAL(local_opts));
  } else
    memcpy(&reaction[contact * (unsigned int)dimension], localreaction,
           sizeof(double) * (size_t)dimension);
}

static double calculate_full_error_final(CohesiveFrictionContactProblem* problem,
                                         SolverOptions* options,
                                         CohesiveComputeErrorPtr computeError,
                                         double* reaction, double* velocity, double tolerance,
                                         double norm_q) {
  double absolute_error;
  (*computeError)(problem, reaction, velocity, tolerance, options, norm_q, &absolute_error);

  if (verbose > 0) {
    if (absolute_error > SOLVER_TOL(options)) {
      numerics_printf(
          "------- FC3D - NSGS - Warning absolute "
          "Residual = %14.7e is larger than required precision = %14.7e",
          absolute_error, SOLVER_TOL(options));
    } else {
      numerics_printf(
          "------- FC3D - NSGS - absolute "
          "Residual = %14.7e is smaller than required precision = %14.7e",
          absolute_error, SOLVER_TOL(options));
    }
  }
  return absolute_error;
}
/** Check convergence with full error verification and tolerance adaptation
 *
 * This function checks if the NSGS solver has converged by:
 * 1. Checking if incremental error is below working tolerance
 * 2. If yes, computing full error and checking against user tolerance
 * 3. Adapting tolerance if incremental converged but full didn't
 *
 * \param[in] problem Friction contact problem
 * \param[in] options Solver options
 * \param[in] computeError Function to compute full error
 * \param[in] reaction Current reaction vector
 * \param[in] velocity Current velocity vector
 * \param[in,out] tm Tolerance manager (handles adaptation)
 * \param[in] norm_q Norm of q vector
 * \param[in] incr_error Incremental error
 * \param[in] iter Current iteration
 * \return 0 if converged, 1 if not converged
 */
static int check_convergence_with_adaptation(CohesiveFrictionContactProblem* problem,
                                             SolverOptions* options,
                                             CohesiveComputeErrorPtr computeError,
                                             double* reaction, double* velocity,
                                             ToleranceManager* tm, double norm_q,
                                             double incr_error, double* full_error, int iter) {
  /* Check if incremental error is below working tolerance */
  if (incr_error >= tm->working_tolerance) {
    /* numerics_printf( */
    /*     "--------------- FC3D - NSGS - Iteration %i " */
    /*     "Residual = %14.7e > %7.3e", */
    /*     iter, incr_error, tm->working_tolerance); */
    return 1; /* Not converged */
  }

  /* Incremental error converged - check full error */
  /* numerics_printf( */
  /*     "--------------- FC3D - NSGS - Iteration %i " */
  /*     "Residual = %14.7e < %7.3e", */
  /*     iter, incr_error, tm->working_tolerance); */

  *full_error = calculate_full_error_final(problem, options, computeError, reaction, velocity,
                                           SOLVER_TOL(options), norm_q);

  /* Use tolerance manager to handle adaptation logic */
  SolverOptions* local_opts =
      (options->numberOfInternalSolvers > 0) ? options->internalSolvers[0] : NULL;
  int converged =
      tolerance_manager_check_convergence(tm, local_opts, *full_error, incr_error, verbose);

  if (converged == 0) {
    numerics_printf(
        "------- FC3D - NSGS - The incremental precision is sufficient to reach accuracy "
        "to %e",
        tm->working_tolerance);
  }

  return converged;
}

/* Deprecated: Use check_convergence_with_adaptation() with ToleranceManager */
static int determine_convergence_with_full_final(CohesiveFrictionContactProblem* problem,
                                                 SolverOptions* options,
                                                 CohesiveComputeErrorPtr computeError,
                                                 double* reaction, double* velocity,
                                                 double* tolerance, double norm_q,
                                                 double error, double* full_error, int iter) {
  /* Create temporary tolerance manager for backward compatibility */
  ToleranceManager tm;
  SolverOptions* local_opts =
      (options->numberOfInternalSolvers > 0) ? options->internalSolvers[0] : NULL;
  tolerance_manager_init(&tm, SOLVER_TOL(options), local_opts);
  tm.working_tolerance = *tolerance;

  int result =
      check_convergence_with_adaptation(problem, options, computeError, reaction, velocity,
                                        &tm, norm_q, error, full_error, iter);

  /* Sync back the adapted tolerance */
  *tolerance = tm.working_tolerance;

  return result;
}
static double calculate_full_error_adaptive_interval(CohesiveFrictionContactProblem* problem,
                                                     CohesiveComputeErrorPtr computeError,
                                                     SolverOptions* options, int iter,
                                                     double* reaction, double* velocity,
                                                     double tolerance, double norm_q) {
  double error = 1e+24;
  if (options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION_FREQUENCY] > 0) {
    if (iter % options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION_FREQUENCY] == 0) {
      (*computeError)(problem, reaction, velocity, tolerance, options, norm_q, &error);
      if (error > tolerance && options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
                                   SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_ADAPTIVE)
        options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION_FREQUENCY] *= 2;
    }
    numerics_printf(
        "--------------- FC3D - NSGS - Iteration %i "
        "options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION_FREQUENCY] = %i, "
        "options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] = % i",
        iter, options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION_FREQUENCY],
        options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION]);
  } else
    (*computeError)(problem, reaction, velocity, tolerance, options, norm_q, &error);

  return error;
}

/* ===========================================================================
 * Main NSGS Solver
 * =========================================================================== */

int cohesive_friction_3d_nsgs(CohesiveFrictionContactProblem* problem, double* reaction,
                              double* velocity, SolverOptions* options) {
  DEBUG_BEGIN("cohesive_friction_3d_nsgs(...)\n");

  if (!problem || !reaction || !velocity || !options) {
    return numerics_error("cohesive_friction_3d_nsgs", "NULL pointer argument");
  }

  /* Projected over-relaxation (omega = 1: plain NSGS) */
  const int relaxation =
      (options->iparam[SICONOS_NSGS_RELAXATION] == SICONOS_NSGS_RELAXATION_TRUE);
  const double omega = options->dparam[SICONOS_NSGS_RELAXATION_VALUE];
  if (relaxation && !(omega > 0.0 && omega < 2.0)) {
    return numerics_error("cohesive_friction_3d_nsgs",
                          "relaxation parameter omega = %g must be in (0, 2)", omega);
  }
  const int anderson_memory =
      options->iparam[SICONOS_COHESIVE_FRICTION_IPARAM_ANDERSON_MEMORY];

  CohesiveCompliance compliance;
  compliance.strategy = options->iparam[SICONOS_COHESIVE_FRICTION_IPARAM_COMPLIANCE];
  compliance.epsilon = options->dparam[SICONOS_COHESIVE_FRICTION_DPARAM_COMPLIANCE];
  if (compliance.strategy < SICONOS_COHESIVE_FRICTION_COMPLIANCE_NO ||
      compliance.strategy > SICONOS_COHESIVE_FRICTION_COMPLIANCE_ALL) {
    return numerics_error("cohesive_friction_3d_nsgs", "unknown compliance strategy %d",
                          compliance.strategy);
  }
  if (compliance.strategy != SICONOS_COHESIVE_FRICTION_COMPLIANCE_NO &&
      !(compliance.epsilon >= 0.0)) {
    return numerics_error("cohesive_friction_3d_nsgs", "compliance epsilon = %g must be >= 0",
                          compliance.epsilon);
  }
  if (anderson_memory < 0) {
    return numerics_error("cohesive_friction_3d_nsgs",
                          "Anderson memory depth = %d must be >= 0", anderson_memory);
  }

  /* cohesiveFrictionContact_display(problem); */

  /* Number of contacts */
  unsigned int nc = (unsigned int)problem->numberOfContacts;
  unsigned int ncoh = (unsigned int)problem->numberOfCohesivePoints;

  /* Maximum number of iterations */
  int itermax = SOLVER_MAX_ITER(options);

  /* Tolerance setup with unified tolerance manager */
  double norm_q = cblas_dnrm2((blasint)((nc + ncoh) * 3), problem->q, 1);

  double norm_r[] = {1e24};
  if (options->numberOfInternalSolvers < 2) {
    return numerics_error("cohesive_friction_3d_nsgs",
                          "The NSGS method needs options for the internal solvers, "
                          "options[0].numberOfInternalSolvers should be >= 2");
  }

  /* Get local solver options - use consistent naming */
  SolverOptions* local_opts_contact = options->internalSolvers[0];
  SolverOptions* local_opts_cohesion = options->internalSolvers[1];
  /* the local solvers compute their residual only if the filter reads it */
  const int filter_local_solution = options->iparam[SICONOS_NSGS_FILTER_LOCAL_SOLUTION] ==
                                    SICONOS_NSGS_FILTER_LOCAL_SOLUTION_TRUE;
  natural_map_error_request_local_residual(local_opts_contact, filter_local_solution);
  natural_map_error_request_local_residual(local_opts_cohesion, filter_local_solution);

  /* Initialize tolerance manager for unified tolerance handling */
  ToleranceManager tol_manager;
  tolerance_manager_init(&tol_manager, SOLVER_TOL(options), local_opts_contact);

  /* Working tolerance (may be adapted during iterations) */
  double tolerance = tol_manager.working_tolerance;

  CohesiveComputeErrorPtr computeError = NULL;
  computeError = &cohesive_friction_3d_compute_error;

  struct CohesiveLocalProblemFunctionToolkit* localProblemFunctionToolkit =
      cohesiveLocalProblemFunctionToolkit_new();

  /* localProblemFunctionToolkit_display(localProblemFunctionToolkit); */

  FrictionContactProblem* localproblem_contact;

  CohesiveFrictionContactProblem* localproblem_cohesion;

  double localreaction[3];

  /*****  NSGS Iterations *****/
  int iter = 0; /* Current iteration number */

  double incr_error = INFINITY; /* Current error */
  double full_error = INFINITY; /* Current error */
  int hasNotConverged = 1;
  unsigned int contact; /* Number of the current row of blocks in M */
  unsigned int* scontacts = NULL;
  unsigned int* freeze_contacts = NULL;
  int frozen_contact = 0;

  SparseBlockStructuredMatrix* matrix1 = problem->M->sparse_block;
  if (problem->M->storageType == NM_SPARSE) {
    if (problem->M->sparse_block) {
      printf("Warning matrix 1 different from NULL");
    }

    problem->M->sparse_block =
        NM_extract_diagonal_blocks(problem->M, (size_t)problem->dimension);
  }

  /*****  Initialize various solver options *****/

  localproblem_cohesion = cohesive_friction_3d_local_problem_allocate(problem->M->storageType);
  localproblem_contact = frictionContactProblem_new();  // wrap onto the local_problem_cohesion
                                                        // to call friction contact solver

  cohesive_fc3d_nsgs_initialize_local_solver(localProblemFunctionToolkit, problem,
                                             localproblem_contact, localproblem_cohesion,
                                             options);

  /* localProblemFunctionToolkit_display(localProblemFunctionToolkit); */
  scontacts = alloc_shuffled_contacts(problem, options);
  freeze_contacts = alloc_freezing_contacts(problem, options);

  /*****  Check solver options *****/
  if (!(options->iparam[SICONOS_NSGS_SHUFFLE] == SICONOS_NSGS_SHUFFLE_FALSE ||
        options->iparam[SICONOS_NSGS_SHUFFLE] == SICONOS_NSGS_SHUFFLE_TRUE ||
        options->iparam[SICONOS_NSGS_SHUFFLE] == SICONOS_NSGS_SHUFFLE_EACH_LOOP)) {
    return numerics_error("cohesive_fc3d_nsgs",
                          "options->iparam[SICONOS_NSGS_SHUFFLE] must be equal to "
                          "SICONOS_NSGS_SHUFFLE_FALSE (0), "
                          "SICONOS_NSGS_SHUFFLE_TRUE (1) or "
                          "SICONOS_NSGS_SHUFFLE_TRUE_EACH_LOOP (2)");
  }

  if (!(options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
            SICONOS_NSGS_ERROR_EVALUATION_FULL ||
        options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
            SICONOS_NSGS_ERROR_EVALUATION_LIGHT_WITH_FULL_FINAL ||
        options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
            SICONOS_NSGS_ERROR_EVALUATION_LIGHT ||
        options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
            SICONOS_NSGS_ERROR_EVALUATION_ADAPTIVE)) {
    return numerics_error(
        "cohesive_fc3d_nsgs",
        "options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] must be equal to "
        "SICONOS_NSGS_ERROR_EVALUATION_FULL (0), "
        "SICONOS_NSGS_ERROR_EVALUATION_LIGHT_WITH_FULL_FINAL (1), "
        "SICONOS_NSGS_ERROR_EVALUATION_LIGHT (2) or "
        "SICONOS_NSGS_ERROR_EVALUATION_ADAPTIVE (3)");
  }
  // FILE *iterates = NULL;
  /*****  NSGS Iterations *****/

  double* light_error_2 = light_error_2 = calloc(nc + ncoh, sizeof(double));

  CohesiveAndersonState* anderson = NULL;
  double* reaction_before_sweep = NULL;
  if (anderson_memory > 0) {
    double reg = options->dparam[SICONOS_COHESIVE_FRICTION_DPARAM_ANDERSON_REGULARIZATION];
    double safeguard = options->dparam[SICONOS_COHESIVE_FRICTION_DPARAM_ANDERSON_SAFEGUARD];
    anderson =
        cohesive_anderson_new(anderson_memory, (int)(3 * (nc + ncoh)), reg > 0.0 ? reg : 1e-10,
                              safeguard > 0.0 ? safeguard : 1.0);
    reaction_before_sweep = (double*)malloc(3 * (nc + ncoh) * sizeof(double));
  }

  // verbose=1;
  while ((iter < itermax) && (hasNotConverged > 0)) {
    ++iter;
    double light_error_sum = 0.0;
    if (anderson) memcpy(reaction_before_sweep, reaction, 3 * (nc + ncoh) * sizeof(double));

    // fc3d_set_internalsolver_tolerance(nc, options, local_opts_contact, incr_error);

    unsigned int number_of_freezed_contact = 0;

    if (options->iparam[SICONOS_NSGS_FREEZING_CONTACT] > 0) {
      for (unsigned int i = 0; i < nc; ++i) {
        if (freeze_contacts[i] > 0) number_of_freezed_contact++;
      }

      if (number_of_freezed_contact >= nc - 1) {
        numerics_printf_verbose(1, "number of freezed contact is too large : %i\n",
                                number_of_freezed_contact);
        for (unsigned int c = 0; c < nc; ++c) freeze_contacts[c] = 0;
      }
    }

    for (unsigned int i = 0; i < nc + ncoh; ++i) {
      if (options->iparam[SICONOS_NSGS_SHUFFLE] == SICONOS_NSGS_SHUFFLE_TRUE ||
          options->iparam[SICONOS_NSGS_SHUFFLE] == SICONOS_NSGS_SHUFFLE_EACH_LOOP) {
        if (options->iparam[SICONOS_NSGS_SHUFFLE] == SICONOS_NSGS_SHUFFLE_EACH_LOOP)
          uint_shuffle(scontacts, nc);
        contact = scontacts[i];
      } else
        contact = i;

      /* if (options->iparam[SICONOS_NSGS_FREEZING_CONTACT] > 0) { */
      /*   if (freeze_contacts[contact] > 0) { */
      /*     /\* we skip freeze contacts *\/ */
      /*     freeze_contacts[contact] -= 1; */
      /*     light_error_sum += light_error_2[contact]; */
      /*     continue; */
      /*   } */
      /* } */

      solve_local_reaction(localProblemFunctionToolkit, contact, problem,
                           localproblem_cohesion, localproblem_contact, reaction,
                           local_opts_contact, local_opts_cohesion, localreaction,
                           &compliance);

      if (relaxation)
        perform_projected_relaxation(problem, contact, localreaction, &reaction[contact * 3],
                                     omega);

      light_error_2[contact] = localProblemFunctionToolkit->light_error_squared(
          localreaction, &reaction[contact * 3]);

      light_error_sum += light_error_2[contact];

      /* int test =100; */
      /* if (contact == test) */
      /* { */
      /*   printf("reaction[%i] = %16.8e\t",3*contact-1,reaction[3*contact]); */
      /*   printf("localreaction[%i] = %16.8e\n",2,localreaction[0]); */
      /* } */

      /* if (options->iparam[SICONOS_NSGS_FREEZING_CONTACT] > 0) { */
      /*   double squared_norm_localreaction = */
      /*       localProblemFunctionToolkit->squared_norm(localreaction); */
      /*   int relative_convergence_criteria = */
      /*       light_error_2[contact] <= tmp_criteria1 * squared_norm_localreaction; */
      /*   int small_reaction_criteria = squared_norm_localreaction <= tmp_criteria2; */

      /*   if ((relative_convergence_criteria || small_reaction_criteria) && iter >= 10) */
      /*   /\* if ((light_error_2 *squared_norm(localreaction) <=
       * tolerance*tolerance/(nc*nc*10) */
      /*    *\/ */
      /*   /\*      || squared_norm(localreaction) <=  (*norm_r* *norm_r/(nc*nc*1000))) *\/ */
      /*   /\*     && iter >=10) *\/ */
      /*   { */
      /*     /\* we  freeze the contact for n iterations*\/ */

      /*     freeze_contacts[contact] = options->iparam[SICONOS_NSGS_FREEZING_CONTACT]; */

      /*     DEBUG_EXPR( */
      /*         NV_display(localreaction, 3); NV_display(&reaction[contact * 3], 3); */
      /*         printf("light_error_2 = %e\n", light_error_2[contact]); */
      /*         printf("tmp_criteria1 = %e\n", tmp_criteria1); */
      /*         printf("tmp_criteria2 = %e\n", tmp_criteria2); */
      /*         printf("first criteria relative_convergence_criteria : light_error_2 <= " */
      /*                "tmp_criteria1 * squared_norm_localreaction ==> %e <= %e, bool =%i\n",
       */
      /*                light_error_2[contact], tmp_criteria1 * squared_norm_localreaction, */
      /*                relative_convergence_criteria); */
      /*         printf("second criteria :  squared_norm_localreaction <= tmp_criteria2 ==> %e
       * " */
      /*                "<= %e, bool =%i \n", */
      /*                squared_norm_localreaction, tmp_criteria2, small_reaction_criteria); */
      /*         printf("Contact % i is freezed for %i steps\n", contact, */
      /*                options->iparam[SICONOS_NSGS_FREEZING_CONTACT]);); */
      /*   } */
      /* } */

      if (options->iparam[SICONOS_NSGS_FILTER_LOCAL_SOLUTION] ==
          SICONOS_NSGS_FILTER_LOCAL_SOLUTION_TRUE)
        accept_local_reaction_filtered(localproblem_contact->dimension, local_opts_contact,
                                       contact, (unsigned int)iter, reaction, localreaction);
      else
        accept_local_reaction_unconditionally(contact, reaction, localreaction);
    }

    if (anderson && cohesive_anderson_step(anderson, reaction_before_sweep, reaction)) {
      for (unsigned int c = 0; c < nc + ncoh; ++c)
        project_on_feasible_set(problem, c, &reaction[3 * c]);
    }

    if (options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
        SICONOS_NSGS_ERROR_EVALUATION_LIGHT) {
      incr_error = calculate_light_error(light_error_sum, nc + ncoh, reaction, norm_r);
      hasNotConverged = nsgs_determine_convergence(incr_error, tolerance, iter, options);
    } else if (options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
               SICONOS_NSGS_ERROR_EVALUATION_LIGHT_WITH_FULL_FINAL) {
      incr_error = calculate_light_error(light_error_sum, nc + ncoh, reaction, norm_r);
      hasNotConverged = determine_convergence_with_full_final(
          problem, options, computeError, reaction, velocity, &tolerance, norm_q, incr_error,
          &full_error, iter);

      if (!(tolerance > 0.0)) {
        numerics_warning("cohesive_friction_3d_nsgs", "tolerance has to be positive!!");
        numerics_warning("cohesive_friction_3d_nsgs", "we stop the iterations");
        break;
      }

    } else if (options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
               SICONOS_NSGS_ERROR_EVALUATION_FULL) {
      full_error = calculate_full_error_adaptive_interval(
          problem, computeError, options, iter, reaction, velocity, tolerance, norm_q);
      incr_error = calculate_light_error(light_error_sum, nc + ncoh, reaction, norm_r);
      hasNotConverged = nsgs_determine_convergence(full_error, tolerance, iter, options);
    }

    stats_iteration_callback(problem, options, reaction, velocity, incr_error);
    if (verbose > 0) {
      frozen_contact = 0;
      /* if (options->iparam[SICONOS_NSGS_FREEZING_CONTACT] > 0) { */
      /*   for (unsigned int i = 0; i < nc; ++i) { */
      /*     if (freeze_contacts[i] > 0) { */
      /*       frozen_contact++; */
      /*     } */
      /*   } */
      /* } */
    }
    nsgs_print_iteration_stats(iter, incr_error, full_error, tolerance, SOLVER_TOL(options),
                               frozen_contact, hasNotConverged, verbose);
  }
  free(light_error_2);
  if (anderson) {
    numerics_printf_verbose(1, "---- Cohesive NSGS - Anderson(m = %d): %d restarts",
                            anderson->m, anderson->restarts);
    cohesive_anderson_free(anderson);
    free(reaction_before_sweep);
  }

  /* Full criterium */
  if (options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
      SICONOS_NSGS_ERROR_EVALUATION_LIGHT_WITH_FULL_FINAL) {
    full_error = calculate_full_error_final(problem, options, computeError, reaction, velocity,
                                            tolerance, norm_q);

    hasNotConverged =
        nsgs_determine_convergence(full_error, SOLVER_TOL(options), iter, options);
  }
  /* if (iter == itermax) */
  /*   {             */
  /*     char fname[256];           */
  /*     fccounter++; */
  /*     snprintf(fname, sizeof(fname), "problem_%i_%i.dat", nc,itermax); */
  /*     FILE * file = fopen(fname, "w"); */
  /*     frictionContactProblem_printInFile(problem, file); */
  /*     fclose(file); */
  /*   }  */

  /** return parameter values */
  /* SOLVER_TOL(options) = tolerance; */
  SET_SOLVER_RESIDUAL(options, full_error);
  SET_SOLVER_ITER_DONE(options, iter);

  /* Restore original local solver tolerance */
  tolerance_manager_restore_local(&tol_manager, local_opts_contact);

  /** Free memory **/
  if (problem->M->storageType == NM_SPARSE) {
    SBM_free(problem->M->sparse_block, SBM_FREE_ALL);
    problem->M->sparse_block = matrix1;
  }
  localProblemFunctionToolkit->free_local_solver_contact(localproblem_contact,
                                                         local_opts_contact);
  localProblemFunctionToolkit->free_local_solver_cohesion(localproblem_cohesion,
                                                          local_opts_contact);

  cohesive_friction_3d_local_problem_free(localproblem_cohesion, problem);

  localproblem_contact->M = NULL;
  localproblem_contact->q = NULL;
  localproblem_contact->mu = NULL;
  frictionContactProblem_free(localproblem_contact);
  free(localProblemFunctionToolkit);
  free(freeze_contacts);
  free(scontacts);
  // getchar();
  DEBUG_PRINTF("Final iteration: %d, error: %e\n", iter, error);
  DEBUG_END("cohesive_friction_3d_nsgs(...)\n");
  // getchar();
  /* hasNotConverged has been evaluated against the user tolerance SOLVER_TOL(options)
   * (the working tolerance may have been adapted during the iterations). */
  if (hasNotConverged == 0) return NUMERICS_OK;
  return (iter == itermax) ? NUMERICS_ERR_MAX_ITER : NUMERICS_ERR_DIVERGENCE;
}

/* ===========================================================================
 * Solver Registration
 * =========================================================================== */

static int cohesive_friction_3d_nsgs_init_wrap(void* problem, SolverOptions* options) {
  (void)problem;
  if (!options) return NUMERICS_ERR_NULL_POINTER;

  return NUMERICS_OK;
}

static int cohesive_friction_3d_nsgs_solve_wrap(void* problem, double* reaction,
                                                double* velocity, SolverOptions* options) {
  return cohesive_friction_3d_nsgs((CohesiveFrictionContactProblem*)problem, reaction,
                                   velocity, options);
}

static void cohesive_friction_3d_nsgs_free_wrap(void* problem, SolverOptions* options) {
  (void)problem;
  (void)options;
  // Nothing to free specifically for NSGS
}

static void cohesive_friction_3d_nsgs_set_default(SolverOptions* options) {
  if (!options) return;

  options->iparam[SICONOS_NSGS_ERROR_EVALUATION_TYPE] =
      SICONOS_NSGS_ERROR_EVALUATION_LIGHT_WITH_FULL_FINAL;
  options->iparam[SICONOS_NSGS_INTERNAL_ERROR_STRATEGY_GIVEN_VALUE] =
      SICONOS_NSGS_INTERNAL_ERROR_STRATEGY_GIVEN_VALUE;

  options->iparam[SICONOS_NSGS_SHUFFLE] = SICONOS_NSGS_SHUFFLE_FALSE;
  options->iparam[SICONOS_NSGS_SHUFFLE_SEED] = 0;
  options->iparam[SICONOS_NSGS_FREEZING_CONTACT] = 0;
  options->iparam[SICONOS_NSGS_FILTER_LOCAL_SOLUTION] =
      SICONOS_NSGS_FILTER_LOCAL_SOLUTION_FALSE;
  options->iparam[SICONOS_NSGS_RELAXATION] = SICONOS_NSGS_RELAXATION_FALSE;
  options->iparam[SICONOS_NSGS_ERROR_EVALUATION_FREQUENCY] = 0;

  SOLVER_TOL(options) = 1e-4;

  options->dparam[SICONOS_NSGS_INTERNAL_ERROR_RATIO] = 10.0;
  options->dparam[SICONOS_NSGS_RELAXATION_VALUE] = 1.0;
  options->iparam[SICONOS_COHESIVE_FRICTION_IPARAM_ANDERSON_MEMORY] = 0;
  options->dparam[SICONOS_COHESIVE_FRICTION_DPARAM_ANDERSON_REGULARIZATION] = 1e-10;
  options->dparam[SICONOS_COHESIVE_FRICTION_DPARAM_ANDERSON_SAFEGUARD] = 1.0;
  options->iparam[SICONOS_COHESIVE_FRICTION_IPARAM_COMPLIANCE] =
      SICONOS_COHESIVE_FRICTION_COMPLIANCE_NO;
  options->dparam[SICONOS_COHESIVE_FRICTION_DPARAM_COMPLIANCE] = 0.0;
  // Internal solver - allocate if needed
  if (options->numberOfInternalSolvers == 0) {
    options->numberOfInternalSolvers = 2;
    options->internalSolvers = calloc(2, sizeof(SolverOptions*));
  }
  assert(options->numberOfInternalSolvers == 2);
  options->internalSolvers[0] =
      solver_options_create(SICONOS_FRICTION_3D_ONECONTACT_NSN_GP_HYBRID);

  // to be changed for the cohesion solver.
  options->internalSolvers[1] = solver_options_create(SICONOS_COHESIVE_FRICTION_3D_PROJECTION);
}

/* Register the solver in the solver registry */
REGISTER_SOLVER(SICONOS_COHESIVE_FRICTION_3D_NSGS, "COHESIVE_FRICTION_3D_NSGS",
                "Non-smooth Gauss-Seidel for 3D Cohesive Friction Contact",
                cohesive_friction_3d_nsgs_init_wrap, cohesive_friction_3d_nsgs_solve_wrap,
                cohesive_friction_3d_nsgs_free_wrap,
                NULL, /* error function - use compute_error_velocity */
                cohesive_friction_3d_nsgs_set_default, 1000, /* default max iter */
                1e-4,                                        /* default tolerance */
                false /* not a local solver */);
