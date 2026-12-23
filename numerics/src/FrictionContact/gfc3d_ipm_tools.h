// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef GFC3D_IPM_TOOLS_H
#define GFC3D_IPM_TOOLS_H

/*!\file gfc3d_ipm_tools.h
 * \brief Tools of the interior point methods (gfc3d_ipm_tools.c), shared by GFC3D_IPM_FP,
 * GFC3D_IPM_SNM, FC3D_IPM_SNM, the WR solvers and the rolling IPM.
 */

#include "JordanAlgebra.h"   // for float_type
#include "NumericsMatrix.h"  // IWYU pragma: keep

typedef struct {
  double* globalVelocity;
  double* reaction;
  double* velocity;
} IPM_starting_point;

typedef struct {
  double* t_globalVelocity;
  double* t_reaction;
  double* t_velocity;
} IPM_tmp_point;

typedef struct {
  NumericsMatrix* mat;
  NumericsMatrix* inv_mat;
} IPM_change_of_variable;

typedef struct {
  double alpha_primal;  // primal step length
  double alpha_dual;    // dual step length
  double sigma;         // centering parameter
  double barr_param;    // barrier parameter
} IPM_internal_params;

typedef struct {
  /* initial interior points */
  IPM_tmp_point* tmp_point;

  /* initial interior points */
  IPM_starting_point* starting_point;

  /* change of variable matrix */
  IPM_change_of_variable* P_mu;

  /* initial internal solver parameters */
  IPM_internal_params* internal_params;

  double** tmp_vault_nd;
  double** tmp_vault_m;

  /* If Cholesky failed once on M, remember to use LU for subsequent solves. */
  int cholesky_failed;
} Gfc3d_IPM_init_data;

#define MIN_RELATIVE_SCALING sqrt(DBL_EPSILON)
#define STANDARD 0
#define NORM_2 1
#define NORM_INF 2
#define NORM_2_INF 3
#define ON_DUAL_CONE 1
#define NOT_ON_DUAL_CONE 0

/* Returns the step length for variables update in IPM [1, p. 29] */
/* \param x is the initial point to update. */
/* \param dx is the Newton step. */
/* \param vecSize is the size of the vectors x and dx. */
/* \param varsCount is the count of variables concatenated into vector x. */
/* \param gamma is the safety parameter. */
/* \return scalar, the step length */
/* \cite 1. K.C. Toh, R.H. Tutuncu, M.J. Todd, */
/*          On the implementation and usage of SDPT3 - a Matlab software package */
/*          for semidefinite-quadratic-linear programming, version 4.0 */
/*          Draft, 17 July 2006 */

double getNewtonStepLength(const double* const x, const double* const dx, const int vecSize,
                           const int varsCount, const double gamma);

/* Returns array of step-lengths to the boundary reduced by a factor gamma. Computed in
 * float_type.
 */
double* array_getStepLength(const double* const x, const double* const dx, const int vecSize,
                            const int varsCount, const double gamma);

/* Returns the maximum step-length to the boundary reduced by a factor gamma. Computed in
 * float_type.
 */
double getStepLength(const double* const x, const double* const dx, const int vecSize,
                     const int varsCount, const double gamma);

/* Returns the maximum step-length to the boundary reduced by a factor gamma. Computed in
 * float_type.
 */
double getStepLength(const double* const x, const double* const dx, const int vecSize,
                     const int varsCount, const double gamma);

/**
 * Returns the primal constraint vector for global fricprob ( velocity - H @ globalVelocity - w
 * ) \param velocity is the vector of relative velocities. \param H is the constraint matrix.
 * \param globalVelocity is the vector of generalized velocities.
 * \param w is the constraint vector.
 * \param out is the result velocity - H x globalVelocity - w vector.
 * \param rnorm is the relative norm of out = |out|/max{|velocity|, |H x globalVelocity|, |w|}
 * \param type is the norm type used: NORM_2 = L-2, NORM_INF = L-inf
 */

void primalResidual_s(const double* velocity, NumericsMatrix* H, const double* globalVelocity,
                      const double* w, const double* s, double* out, double* rnorm,
                      const double tol);
void primalResidual(const double* velocity, NumericsMatrix* H, const double* globalVelocity,
                    const double* w, double* out, double* rnorm, const double tol);
void primalResidual_type(const double* velocity, NumericsMatrix* H,
                         const double* globalVelocity, const double* w, double* out,
                         double* rnorm, const double tol, const int type);
void primalResidual_s_type(const double* velocity, NumericsMatrix* H,
                           const double* globalVelocity, const double* w, const double* s,
                           double* out, double* rnorm, const double tol, const int type);

/**
 * Returns the dual constraint vector for global fricprob ( M @ globalVelocity + f - H @
 * reaction )
 * \param M is the mass matrix.
 * \param globalVelocity is the vector of generalized velocities.
 * \param H is the constraint matrix.
 * \param reaction is the vector of reaction forces at each contact point.
 * \param f is the constraint vector (vector of internal and external forces).
 * \param out os the result M x globalVelocity + f - H' x reaction vector.
 * \param rnorm is the relative 2-norm of out = |out| / max{|M x globalVelocity|, |f|, |H' x
 * r|}
 * \param type is the norm type used: NORM_2 = L-2, NORM_INF = L-inf
 */
void dualResidual(NumericsMatrix* M, const double* globalVelocity, NumericsMatrix* H,
                  const double* reaction, const double* f, double* out, double* rnorm,
                  const double tol);
void dualResidual_type(NumericsMatrix* M, const double* globalVelocity, NumericsMatrix* H,
                       const double* reaction, const double* f, double* out, double* rnorm,
                       const double tol, const int type);

/** Find a norm of vertor depending on:
 *  type = NORM_2   = L-2 ( sqrt(sum(vec^2)) )
 *  type = NORM_INF = L-inf ( max(abs(vec)) )
 *  note: only use CBLAS routines. Extensibility to other types
    \param vec is the vector
    \param vecSize the size of the vector vec
 */
double NV_norm_type(const int vecSize, const double* const vec, const int type);

/**
 * Returns the scalar product of 2 vectors depending on:
 * type = STANDARD  : <x,y>_2     = sum_i ( xi * yi )
 * type = NORM_INF  : <x,y>_inf   = max_i ( xi * yi )
 * type = NORM_2_INF: <x,y>_2_inf = max_i norm_2 ( xi o yi )
 *
 */
double xdoty_type(const int varsCount, const int vecSize, const double* x, const double* y,
                  const int type);

/**
 * Returns the Inf-norm of primal residual vecor ( velocity - H @ globalVelocity - w )
 * \param velocity is the vector of relative velocities.
 * \param H is the constraint matrix.
 * \param globalVelocity is the vector of generalized velocities.
 * \param w is the constraint vector.
 */
/* double primalResidualNorm(const double * velocity, NumericsMatrix * H, */
/*                                  const double * globalVelocity, const double * w); */

/**
 * Returns the Inf-norm of the dual residual vector ( M @ globalVelocity + f - H @ reaction )
 * \param M is the mass matrix.
 * \param globalVelocity is the vector of generalized velocities.
 * \param H is the constraint matrix.
 * \param reaction is the vector of reaction forces at each contact point.
 * \param f is the constraint vector (vector of internal and external forces).
 */
/* double dualResidualNorm(NumericsMatrix * M, const double * globalVelocity, */
/*                                NumericsMatrix * H, const double * reaction, const double *
 * f); */

/**
 * Returns the Inf-norm of the cemplementarity residual vector ( velocity o reaction )
 * \param velocity is the vector of relative velocities at each contact point.
 * \param reaction is the vector of reaction forces at each contact point.
 * \param vecSize is the size of reaction and velocity vector.
 * \param varsCount is a count of variables concatenated into vectors reaction and velocity.
 */
double complemResidualNorm(const double* const velocity, const double* const reaction,
                           const int vecSize, const int varsCount);

/* Returns the type-norm of the complementarity residual vector = type-norm of the Jordan
 *product velocity o reaction
 *\param type is the norm type used: NORM_2 = L-2, NORM_INF = L-inf, NORM_2_INF = L-inf conic =
 *max {ui o ri}
 */
double complemResidualNorm_type(const double* const velocity, const double* const reaction,
                                const int vecSize, const int varsCount, const int type);

/* Returns the 2-norm of the complementarity residual vector = 2-norm of the Jordan product
 * (Qp*velocity) o (Qp_inv * reaction)  */
/* This computation is done with the formula "F" */
double complemResidualNorm_p_F(NumericsMatrix* Qp, NumericsMatrix* Qpinv,
                               const double* const velocity, const double* const reaction,
                               const int vecSize, const int varsCount);

double complemResidualNorm_p(const double* const velocity, const double* const reaction,
                             const int vecSize, const int varsCount);

/* computation of the duality gap  */
double dualGap(NumericsMatrix* M, const double* f, const double* w,
               const double* globalVelocity, const double* reaction, const int nd,
               const int m);

/* computation of the relative gap  */
double relGap(NumericsMatrix* M, const double* f, const double* w,
              const double* globalVelocity, const double* reaction, const int nd, const int m,
              const double gapVal);

/* Establish an array of calculation errors  */
void setErrorArray(double* error, const double pinfeas, const double dinfeas,
                   const double dualgap, const double complem, const double complem_p,
                   const double projerr);

/* Return the 2-norm of the difference between two vectors */
double norm2VecDiff(const double* vec1, const double* vec2, const int vecSize);

int gfc3d_compute_error_r(GlobalFrictionContactProblem* problem, double* reaction,
                          double* velocity, double* globalVelocity, double tolerance,
                          SolverOptions* options, double norm_q, double norm_b,
                          double* restrict error);

double projectionError(const double* velocity, const double* reaction, const int nc,
                       const double tol);
double projectionError_norm_infinity_conic(const double* velocity, const double* reaction,
                                           const int nc);
double projectionError_dual_norm_infinity_conic(const double* velocity, const double* reaction,
                                                const int nc);
double projectionError_relative_norm_infinity_conic(const double* velocity,
                                                    const double* reaction, const int nc);
/*
 * Velocity u is re-computed by vector r
 * on_dual_cone = 0: Error projection on cone K = max{ | ri - Pi_K (ri - ui) |_2 }, i = 1,...,n
 * on_dual_cone = 1: Error projection on dual cone K* = max{ | ui - Pi_K* (ui - ri) |_2 }, i =
 * 1,...,n
 */
double projectionError_based_reaction_norm_infinity_conic(NumericsMatrix* H, NumericsMatrix* M,
                                                          const double* f, const double* w,
                                                          const double* reaction,
                                                          const int varsCount,
                                                          const int on_dual_cone,
                                                          Gfc3d_IPM_init_data* data);

/* Routine is to read matrix-block in hdf5 file
 * type = 0 : return number of blocks (blk_index is neglected)
 * = 1: contact indices, = 2: body indices (in this case, the 1st element is the size of
 * vector) = 3: rank of block-matrix Hc (blk_index is neglected)
 */
int* read_fricprob_block(const char* path, int type, int blk_index);

/* Return the classification BNRT of the input: u and r
 * these vectors belong to Lorentz cones
 */
void classify_BNRT(const double* velocity, const double* reaction, const int vecSize,
                   const int varsCount, int* nB, int* nN, int* nR, int* nT);

/* Return the classification BNRT of the input: orignal u (uN;uT) and r (rN; rT)
 * We need first a change of velocity : u_tilde = (uN + mu*|uT|; mu*uT)
 * these u_tilde and r belong to friction cones
 */
void classify_BNRT_velocity_original(const double* mu, const double* velocity,
                                     const double* reaction, const int vecSize,
                                     const int varsCount, int* nB, int* nN, int* nR, int* nT);

/* Return the classification BNRT of the input: modified u (uN + mu*|uT|; uT) and r (rN; rT)
 * these u and r belong to friction cones
 */
void classify_BNRT_velocity_modified(const double* mu, const double* velocity,
                                     const double* reaction, const int vecSize,
                                     const int varsCount, int* nB, int* nN, int* nR, int* nT);

void classify_indices_R(const double* velocity, const double* reaction, const int vecSize,
                        const int varsCount, int* nR, int* setR);

void printBlockVec(double* vec, int vecSize, int sizeBlock, int cl);

/* Stopping test of the IPM solvers on the original problem (GFC3D_IPM_FP, GFC3D_IPM_SNM;
 * docs/devel/GLOBAL_FRICTION_CONTACT.md#ipm-stopping): the IPM test (absolute residuals of the
 * scaled problem) is a necessary condition; info = 0 only when gfc3d_compute_error <= tol.
 * When the IPM test is met but not the error, the IPM tolerance is divided by 10, down to
 * GFC3D_IPM_MIN_INTERNAL_TOL, and the error is computed at each iteration; stall when it has
 * not decreased by the factor GFC3D_IPM_STALL_DECREASE in GFC3D_IPM_STALL_ITERATIONS.
 * GFC3D_IPM_SNM computes the error at each iteration from the start, GFC3D_IPM_FP near the
 * convergence of its IPM (GFC3D_IPM_ERROR_GATE); both stop as soon as it is <= tol.
 * GFC3D_IPM_SNM also stalls before the IPM test is met
 * (GFC3D_IPM_STALL_ITERATIONS_BEFORE_TEST), GFC3D_IPM_FP does not (its error may stay flat
 * while its IPM still converges).
 */
#define GFC3D_IPM_MIN_INTERNAL_TOL 1e-16
#define GFC3D_IPM_STALL_DECREASE 0.9
#define GFC3D_IPM_STALL_ITERATIONS 20
/* GFC3D_IPM_SNM: stall window before the IPM test is met (an IPM that jams far from the
 * solution, e.g. FCLIB Chute) */
#define GFC3D_IPM_STALL_ITERATIONS_BEFORE_TEST 50
/* GFC3D_IPM_FP: the error of the original problem is computed only
 * when the IPM residual totalresidual_Jor is <= GFC3D_IPM_ERROR_GATE * tol, and every
 * GFC3D_IPM_ERROR_PERIOD iterations (for the best point returned on a stall). On 101 FCLIB
 * problems (tol 1e-8 and 1e-4) the IPM residual is at most 187 tol at the iteration where the
 * error first falls below tol: same iterates and stopping iterations, half of the evaluations
 * skipped at tol 1e-8 (9 % at 1e-4), FP 1.12 times faster at 1e-8. The best point returned on
 * a stall may differ (it is chosen among the evaluated iterations,
 * docs/devel/GLOBAL_FRICTION_CONTACT.md#ipm-stopping). */
#define GFC3D_IPM_ERROR_GATE 1e3
#define GFC3D_IPM_ERROR_PERIOD 10

/** Options of the stopping test on the original problem: the natural-map parameters of the
 *  error copied from the solver options (iparam 24-26, 30, dparam 5, 30), in separate options
 *  because gfc3d_compute_error uses options->dWork, which holds data of the IPMs. The cache of
 *  the error (rho, H^T M^-1 q) is opened on them, with the values already in the cache of
 *  the solver options (natural_map_error_cache_copy()).
 *  \param options the solver options
 *  \return the options (free with gfc3d_ipm_error_options_free()), NULL on failure */
SolverOptions* gfc3d_ipm_error_options_new(const SolverOptions* options);

/** Free the options of gfc3d_ipm_error_options_new() (closes the cache), after copying the
 *  values of their cache to the cache of the solver options (used by gfc3d_ipm_polish()).
 *  \param error_options the options, may be NULL
 *  \param options the solver options, may be NULL */
void gfc3d_ipm_error_options_free(SolverOptions* error_options, SolverOptions* options);

/** Frictionless contacts are not handled by the IPM solvers (yet): their rescaling P_mu =
 *  diag(1, mu, mu) onto the self-dual second-order cone degenerates when mu = 0 (the cone
 *  becomes the half-line of r_N). When a friction coefficient is not positive (mu <= 0, or
 *  NaN), an error is logged, *info is set to 1, options->iparam[SICONOS_IPARAM_ITER_DONE] to 0
 *  and options->dparam[SICONOS_DPARAM_RESIDU] to INFINITY.
 *
 *  \param mu the friction coefficients, size nc
 *  \param nc the number of contacts
 *  \param solver the name of the solver, for the message
 *  \param info the info of the solver (set to 1 when the problem is refused)
 *  \param options the options of the solver (may be NULL)
 *  \return 1 if the problem is refused (a friction coefficient is not positive), 0 otherwise
 */
int gfc3d_ipm_refuse_frictionless(const double* mu, int nc, const char* solver, int* info,
                                  SolverOptions* options);

/** gfc3d_compute_error of an IPM iterate on the original problem: reaction P_mu r (back from
 *  the friction-coefficient scaling), the user's M if the IPM replaced problem->M (M_original,
 *  may be NULL), u = H^T v + b.
 *  \return the error, INFINITY if it cannot be computed */
double gfc3d_ipm_original_error(GlobalFrictionContactProblem* problem,
                                NumericsMatrix* M_original, NumericsMatrix* P_mu,
                                const double* reaction, double* globalVelocity, int nd,
                                double tol, SolverOptions* error_options, double norm_q,
                                double norm_b, double* r_work, double* u_work);

/** Default maximum number of iterations of the polishing NSN (internalSolvers[0]) */
#define GFC3D_IPM_POLISH_MAX_ITER 10

/** Set the polishing options of an IPM (in its set_default): iparam
 *  SICONOS_FRICTION_3D_IPM_IPARAM_POLISH = YES and internalSolvers[0] = GFC3D_NSN_AC with
 *  GFC3D_IPM_POLISH_MAX_ITER iterations.
 *  \param options the IPM options */
void gfc3d_ipm_polish_set_default(SolverOptions* options);

/** Polishing after an IPM (SICONOS_FRICTION_3D_IPM_POLISH,
 * docs/devel/GLOBAL_FRICTION_CONTACT.md#ipm-stopping). Called at the very end of the IPM, when
 * the problem holds the user's data again and the point is in the original variables (u = H^T
 * v + b), with dparam[SICONOS_DPARAM_RESIDU] the error of the original problem. If this error
 * is above tol (and finite), internalSolvers[0] (GFC3D_NSN_AC) starts from (reaction,
 * velocity, globalVelocity) on copies, with tol and the natural-map error parameters of the
 * IPM; its point replaces the IPM point only if its gfc3d_compute_error is smaller. Sets
 * dparam[SICONOS_DPARAM_RESIDU], *info (0 iff error <= tol) and
 * iparam[SICONOS_FRICTION_3D_IPM_IPARAM_POLISH_ITER_DONE].
 *  \param problem the problem (the user's data)
 *  \param[in,out] reaction, velocity, globalVelocity the point of the IPM, then the result
 *  \param[in,out] info the info of the IPM, then 0 iff the returned error is <= tol
 *  \param options the IPM options */
void gfc3d_ipm_polish(GlobalFrictionContactProblem* problem, double* reaction,
                      double* velocity, double* globalVelocity, int* info,
                      SolverOptions* options);

/** largest diagonal block of M on rigid bodies (gfc3d_rigid_bodies_mass) */
#define GFC3D_RIGID_BODY_MAX_BLOCK 12

/** M of rigid bodies: block diagonal with contiguous blocks of size at most
 *  GFC3D_RIGID_BODY_MAX_BLOCK (3 or 6 dofs per body), see NM_is_small_diagonal_block_matrix
 *  \param M the matrix M (NM_SPARSE; other storages return 0)
 *  \return 1 if M is the mass matrix of rigid bodies, 0 otherwise
 */
int gfc3d_rigid_bodies_mass(NumericsMatrix* M);

/** Mesh-like (finite element) pattern of a global problem, for the choice of the sparse
 *  factorization of the IPM Newton matrices
 * (SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_AUTO,
 * docs/devel/GLOBAL_FRICTION_CONTACT.md#ipm-linear-systems) and the rho strategies of
 * GFC3D_ADMM: the contacts add few entries to M, nnz(M + B^T B) <= 2 nnz(M), and M is not the
 * mass matrix of rigid bodies (gfc3d_rigid_bodies_mass). True on the FEM meshes (same
 * pattern); false on rigid bodies, where M is (block) diagonal and B^T B couples the bodies in
 * contact (7 to 20 nnz(M)), except when few bodies are in contact (Chute steps with 2 of 18
 * bodies touching passed the nnz test before 2026-12-14: the sqrt rule of ADMM then diverged).
 *  \param M the matrix M (NM_SPARSE, size m x m)
 *  \param B the contact matrix (NM_SPARSE, size nd x m: H^T of the problem, or Qp H)
 *  \return 1 if mesh-like, 0 otherwise (also if a matrix is not NM_SPARSE)
 */
int gfc3d_ipm_mesh_like(NumericsMatrix* M, NumericsMatrix* B);

/** MUMPS chosen for the Newton matrix:
 * iparam[SICONOS_FRICTION_3D_IPM_IPARAM_NEWTON_FACTORIZATION] is MUMPS, or AUTO on a mesh-like
 * problem (gfc3d_ipm_mesh_like), and numerics is built with MUMPS
 *  \param options the IPM options
 *  \param M the matrix M
 *  \param B the contact matrix (nd x m)
 *  \return 1 if MUMPS is to be used
 */
int gfc3d_ipm_use_mumps(SolverOptions* options, NumericsMatrix* M, NumericsMatrix* B);

#endif /* GFC3D_IPM_TOOLS_H */
