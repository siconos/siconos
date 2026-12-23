// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/* Tools of the interior point methods of the friction-contact problems (step length,
 * residuals, gaps, projection errors, BNRT classification, init/free of the IPM data), shared
 * by GFC3D_IPM_FP (gfc3d_ipm_fp.c), GFC3D_IPM_SNM, FC3D_IPM_SNM, the WR solvers and the
 * rolling IPM. */

#include <assert.h>
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

#include "CSparseMatrix.h"
#include "FrictionContactProblem.h"
#include "FrictionContact_options.h"
#include "JordanAlgebra.h"
#include "NumericsMatrix.h"
#include "NumericsSparseMatrix.h"
#include "NumericsVector.h"
#include "SiconosBlas.h"
#include "SolverOptions.h"
#include "float.h"
#include "gfc3d_Solvers.h"
#include "numerics_errors.h"
#include "numerics_verbose.h"
#include "projection_soc.h"
#include "safe_casts.h"

/* #define DEBUG_MESSAGES */
/* #define DEBUG_STDOUT */
#include <time.h>

#include "gfc3d_compute_error.h"
#include "gfc3d_ipm_tools.h"
#include "natural_map_error.h"
#include "siconos_debug.h"

/* ------------------------- Helper functions implementation ------------------------------ */

/* Returns the maximum step-length to the boundary reduced by a factor gamma. Computed in
 * float_type.
 */
double getStepLength(const double* const x, const double* const dx, const int vecSize,
                     const int varsCount, const double gamma) {
  int dimension = vecSize / varsCount;
  int pos;
  float_type aL, bL, cL, dL, alphaL;
  double min_alpha;

  min_alpha = 1e20;  // 1.0;

  for (int i = 0; i < varsCount; ++i) {
    pos = i * dimension;
    aL = dnrm2l(dimension - 1, dx + pos + 1);
    aL = (dx[pos] - aL) * (dx[pos] + aL);
    bL = x[pos] * dx[pos];
    for (int k = 1; k < dimension; bL -= x[pos + k] * dx[pos + k], k++);
    cL = dnrm2l(dimension - 1, x + pos + 1);
    cL = (x[pos] - cL) * (x[pos] + cL);
    dL = bL * bL - aL * cL;
    if (aL < 0 || (bL < 0 && dL > 0))
      if (bL > 0)
        alphaL = -(bL + ft_sqrt(dL)) / aL;
      else
        alphaL = cL / (-bL + ft_sqrt(dL));
    else if ((ft_fabs(aL) == 0.0) && (bL < 0))
      alphaL = -cL / bL / 2;
    else
      alphaL = DBL_MAX;

    min_alpha = (double)((alphaL < min_alpha) ? alphaL : min_alpha);
  }
  min_alpha = gamma * min_alpha;
  min_alpha = ((min_alpha < 1.0) ? min_alpha : 1.0);
  return min_alpha;
}

/* Returns the primal constraint vector for global fricprob: out = velocity - H x
 * globalVelocity - w */
/* and the relative 2-norm of this vector: |out|/max{|velocity|, |H x globalVelocity|, |w|} */
void primalResidual(const double* velocity, NumericsMatrix* H, const double* globalVelocity,
                    const double* w, double* out, double* rnorm, const double tol) {
  int nd = H->size0;
  double rn;

  /* The memory for the result vectors should be allocated using calloc
   * since H is a sparse matrix. In other case the behaviour will be undefined.*/
  //  double *Hv = NV_calloc(nd);
  // double *u_minus_Hv = NV_calloc(nd);

  NM_gemv(-1.0, H, globalVelocity, 0.0, out);
  rn = NV_nrm2(nd, out);
  NV_axpy(nd, 1.0, velocity, out);
  NV_axpy(nd, -1.0, w, out);
  rn = fmax(rn, NV_nrm2(nd, velocity));
  rn = fmax(rn, NV_nrm2(nd, w));
  *rnorm = (rn > tol ? NV_nrm2(nd, out) / rn : NV_nrm2(nd, out));

  /* *rnorm = NV_nrm2(nd, out);  */
  // printf("rn = %e, tol = %e\n", rn, tol);
}

void primalResidual_type(const double* velocity, NumericsMatrix* H,
                         const double* globalVelocity, const double* w, double* out,
                         double* rnorm, const double tol, const int type) {
  int nd = H->size0;
  double rn;

  /* The memory for the result vectors should be allocated using calloc
   * since H is a sparse matrix. In other case the behaviour will be undefined.*/
  //  double *Hv = NV_calloc(nd);
  // double *u_minus_Hv = NV_calloc(nd);

  NM_gemv(-1.0, H, globalVelocity, 0.0, out);
  rn = NV_norm_type(nd, out, type);
  NV_axpy(nd, 1.0, velocity, out);
  NV_axpy(nd, -1.0, w, out);
  rn = fmax(rn, NV_norm_type(nd, velocity, type));
  rn = fmax(rn, NV_norm_type(nd, w, type));
  *rnorm = (rn > tol ? NV_norm_type(nd, out, type) : NV_norm_type(nd, out, type));
}

/* Returns the dual constraint vector for global fricprob ( M*globalVelocity - f - H'*reaction
 * ) */
void dualResidual(NumericsMatrix* M, const double* globalVelocity, NumericsMatrix* H,
                  const double* reaction, const double* f, double* out, double* rnorm,
                  const double tol) {
  int m = H->size1;
  double* HTr = NV_calloc(m);
  double rn;

  NM_gemv(1.0, M, globalVelocity, 0.0, out);
  rn = NV_nrm2(m, out);
  NV_axpy(m, -1.0, f, out);
  NM_tgemv(1.0, H, reaction, 0.0, HTr);
  NV_axpy(m, -1.0, HTr, out);
  rn = fmax(rn, NV_nrm2(m, f));
  rn = fmax(rn, NV_nrm2(m, HTr));
  *rnorm = (rn > tol ? NV_nrm2(m, out) / rn : NV_nrm2(m, out));
  /* *rnorm = NV_nrm2(m, out); */
  free(HTr);
}

void dualResidual_type(NumericsMatrix* M, const double* globalVelocity, NumericsMatrix* H,
                       const double* reaction, const double* f, double* out, double* rnorm,
                       const double tol, const int type) {
  int m = H->size1;
  double* HTr = NV_calloc(m);
  double rn;

  NM_gemv(1.0, M, globalVelocity, 0.0, out);
  rn = NV_norm_type(m, out, type);
  NV_axpy(m, -1.0, f, out);
  NM_tgemv(1.0, H, reaction, 0.0, HTr);
  NV_axpy(m, -1.0, HTr, out);
  rn = fmax(rn, NV_norm_type(m, f, type));
  rn = fmax(rn, NV_norm_type(m, HTr, type));
  *rnorm = (rn > tol ? NV_norm_type(m, out, type) : NV_norm_type(m, out, type));
  free(HTr);
}

double NV_norm_type(const int vecSize, const double* const vec, const int type) {
  double norm = -1;

  if (type == NORM_2)  // L-2 norm
  {
    norm = NV_nrm2(vecSize, vec);
  }

  else if (type == NORM_INF)  // L-inf norm
  {
    int maxIndex = NV_iamax(vecSize, vec);
    norm = fabs(vec[maxIndex]);
  }

  else {
    fprintf(stderr, "NV_norm_type: type = %d is undefined.\n", type);
    return -1;
  }

  return norm;
}

double xdoty_type(const int varsCount, const int vecSize, const double* x, const double* y,
                  const int type) {
  double xdoty = -1;

  if (type == NORM_2)
    xdoty = NV_dot(vecSize, x, y);

  else if (type == NORM_INF)
    for (int i = 0; i < varsCount; i++) {
      xdoty = fmax(xdoty, fabs(NV_dot(3, x + i * 3, y + i * 3)));
    }

  else if (type == NORM_2_INF) {
    double* xioyi = NV_calloc(3);
    for (int i = 0; i < varsCount; i++) {
      JA_prod(x + i * 3, y + i * 3, 3, 1, xioyi);
      xdoty = fmax(xdoty, NV_nrm2(3, xioyi));
    }
    free(xioyi);
  }

  else {
    fprintf(stderr, "xdoty_type: type = %d is undefined.\n", type);
    return -1;
  }

  return xdoty;
}

/* Returns the 2-norm of the complementarity residual vector = 2-norm of the Jordan product
 * velocity o reaction  */
double complemResidualNorm(const double* const velocity, const double* const reaction,
                           const int vecSize, const int varsCount) {
  double* resid = NV_calloc(vecSize);
  JA_prod(velocity, reaction, vecSize, varsCount, resid);
  double norm2 = NV_nrm2(vecSize, resid);
  free(resid);
  return norm2;
}

/* Returns the type-norm of the complementarity residual vector = type-norm of the Jordan
 * product velocity o reaction  */
double complemResidualNorm_type(const double* const velocity, const double* const reaction,
                                const int vecSize, const int varsCount, const int type) {
  double* resid = NULL;
  double norm = -1;
  int d = vecSize / varsCount;

  if (type == NORM_2) {
    resid = NV_calloc(vecSize);
    JA_prod(velocity, reaction, vecSize, varsCount, resid);
    norm = NV_nrm2(vecSize, resid);
  }

  else if (type == NORM_2_INF) {
    resid = NV_calloc(d);

    for (int i = 0; i < vecSize; i += d) {
      JA_prod(velocity + i, reaction + i, d, 1, resid);
      norm = fmax(norm, NV_nrm2(d, resid));
    }
  }

  else {
    numerics_error_log("complemResidualNorm_type", "unknown norm type");
    return NAN;
  }

  if (resid) free(resid);
  return norm;
}

/* Returns the 2-norm of the complementarity residual vector = 2-norm of the Jordan product
 * (Qp*velocity) o (Qp_inv * reaction)  */
double complemResidualNorm_p(const double* const velocity, const double* const reaction,
                             const int vecSize, const int varsCount) {
  double* resid = NV_calloc(vecSize);
  double* u_p = NV_calloc(vecSize);
  double* r_p = NV_calloc(vecSize);
  double* a = NV_calloc(vecSize);
  double* b = NV_calloc(vecSize);

  Qx05y(velocity, reaction, vecSize, varsCount, a);
  Jsqrtinv(a, vecSize, varsCount, b);
  Qx05y(velocity, b, vecSize, varsCount, a);

  Qx50y(a, velocity, vecSize, varsCount, u_p);
  Qx05y(a, reaction, vecSize, varsCount, r_p);
  JA_prod(u_p, r_p, vecSize, varsCount, resid);

  double norm2 = NV_nrm2(vecSize, resid);

  free(resid);
  free(u_p);
  free(r_p);
  free(a);
  free(b);

  return norm2;
}

/* Returns the 2-norm of the complementarity residual vector = 2-norm of the Jordan product
 * (Qp*velocity) o (Qp_inv * reaction)  */
/* This computation is done with the formula "F" */
double complemResidualNorm_p_F(NumericsMatrix* Qp, NumericsMatrix* Qpinv,
                               const double* const velocity, const double* const reaction,
                               const int vecSize, const int varsCount) {
  double* resid = NV_calloc(vecSize);
  double* u_p = NV_calloc(vecSize);
  double* r_p = NV_calloc(vecSize);

  NM_gemv(1.0, Qp, velocity, 0.0, u_p);
  NM_gemv(1.0, Qpinv, reaction, 0.0, r_p);
  JA_prod(u_p, r_p, vecSize, varsCount, resid);
  double norm2 = NV_nrm2(vecSize, resid);
  free(resid);
  free(u_p);
  free(r_p);
  return norm2;
}

/* computation of the duality gap  */
/* dualgap = gapVal / (1 + (abs(primal value) + abs(dual value))/2) */
double dualGap(NumericsMatrix* M, const double* f, const double* w,
               const double* globalVelocity, const double* reaction, const int nd,
               const int m) {
  double* Mv = NV_calloc(m);
  double vMv, pval, dval;

  NM_gemv(0.5, M, globalVelocity, 0.0, Mv);
  vMv = NV_dot(m, globalVelocity, Mv);
  free(Mv);
  pval = vMv - NV_dot(m, f, globalVelocity);
  dval = -vMv - NV_dot(nd, w, reaction);
  return (pval - dval) / (1 + (fabs(pval) + fabs(dval)) / 2);
}

/* Rel gap = gapVal / (1 + abs(primal value) + abs(dual value)) */
double relGap(NumericsMatrix* M, const double* f, const double* w,
              const double* globalVelocity, const double* reaction, const int nd, const int m,
              const double gapVal) {
  double* Mv = NV_calloc(m);
  double vMv, pval, dval;

  NM_gemv(0.5, M, globalVelocity, 0.0, Mv);
  vMv = NV_dot(m, globalVelocity, Mv);
  free(Mv);
  pval = vMv - NV_dot(m, f, globalVelocity);
  dval = -vMv - NV_dot(nd, w, reaction);
  return gapVal / (1 + fabs(pval) + fabs(dval));
}

/* Computation of the projection error |r - proj(r-u)|/max{|r|, |u|} */
double projectionError(const double* velocity, const double* reaction, const int nc,
                       const double tol) {
  double worktmp[3];
  double out = 0.0;
  double norm_u, norm_r, relative_scaling;

  for (int ic = 0; ic < nc; ic++) {
    worktmp[0] = reaction[3 * ic] - velocity[3 * ic];
    worktmp[1] = reaction[3 * ic + 1] - velocity[3 * ic + 1];
    worktmp[2] = reaction[3 * ic + 2] - velocity[3 * ic + 2];
    soc_projection_3d(worktmp, 1.0);
    worktmp[0] = reaction[3 * ic] - worktmp[0];
    worktmp[1] = reaction[3 * ic + 1] - worktmp[1];
    worktmp[2] = reaction[3 * ic + 2] - worktmp[2];
    out += worktmp[0] * worktmp[0] + worktmp[1] * worktmp[1] + worktmp[2] * worktmp[2];
  }
  out = sqrt(out);
  norm_u = NV_nrm2((3 * nc), velocity);
  norm_r = NV_nrm2((3 * nc), reaction);
  relative_scaling = fmax(norm_u, norm_r);
  relative_scaling = 1.;
  // if(relative_scaling > tol)
  if (relative_scaling > DBL_EPSILON) out = out / relative_scaling;
  return out;
}

/* Computation of the projection error |r - proj(r-u)|_inf */
double projectionError_norm_infinity_conic(const double* velocity, const double* reaction,
                                           const int nc) {
  double worktmp[3];
  double out = -1.0;

  for (int ic = 0; ic < nc; ic++) {
    worktmp[0] = reaction[3 * ic] - velocity[3 * ic];
    worktmp[1] = reaction[3 * ic + 1] - velocity[3 * ic + 1];
    worktmp[2] = reaction[3 * ic + 2] - velocity[3 * ic + 2];
    soc_projection_3d(worktmp, 1.0);
    worktmp[0] = reaction[3 * ic] - worktmp[0];
    worktmp[1] = reaction[3 * ic + 1] - worktmp[1];
    worktmp[2] = reaction[3 * ic + 2] - worktmp[2];
    out =
        fmax(out, worktmp[0] * worktmp[0] + worktmp[1] * worktmp[1] + worktmp[2] * worktmp[2]);
  }

  return sqrt(out);
}

/* Computation of the projection error max { |ri - proj(ri-ui)| / max { |ri|, |ui| } } */
double projectionError_relative_norm_infinity_conic(const double* velocity,
                                                    const double* reaction, const int nc) {
  double worktmp[3];
  double out = -1.0;
  double nr = -1.0, nu = -1.0, error;
  int idx = 0;

  for (int ic = 0; ic < nc; ic++) {
    idx = 3 * ic;

    nr = NV_nrm2(3, reaction + idx);
    nu = NV_nrm2(3, velocity + idx);

    worktmp[0] = reaction[idx] - velocity[idx];
    worktmp[1] = reaction[idx + 1] - velocity[idx + 1];
    worktmp[2] = reaction[idx + 2] - velocity[idx + 2];
    soc_projection_3d(worktmp, 1.0);
    worktmp[0] = reaction[idx] - worktmp[0];
    worktmp[1] = reaction[idx + 1] - worktmp[1];
    worktmp[2] = reaction[idx + 2] - worktmp[2];

    error = NV_nrm2(3, worktmp) / fmax(nr, nu);

    out = fmax(out, error);
  }

  return out;
}

/* Computation of the projection error on dual cone |u - proj(u-r)|_inf */
double projectionError_dual_norm_infinity_conic(const double* velocity, const double* reaction,
                                                const int nc) {
  double worktmp[3];
  double out = 0.0;

  for (int ic = 0; ic < nc; ic++) {
    worktmp[0] = velocity[3 * ic] - reaction[3 * ic];
    worktmp[1] = velocity[3 * ic + 1] - reaction[3 * ic + 1];
    worktmp[2] = velocity[3 * ic + 2] - reaction[3 * ic + 2];
    soc_dual_projection_3d(worktmp, 1.0);
    worktmp[0] = velocity[3 * ic] - worktmp[0];
    worktmp[1] = velocity[3 * ic + 1] - worktmp[1];
    worktmp[2] = velocity[3 * ic + 2] - worktmp[2];
    out =
        fmax(out, worktmp[0] * worktmp[0] + worktmp[1] * worktmp[1] + worktmp[2] * worktmp[2]);
  }

  return sqrt(out);
}

/* Computation of the projection error with recomputation of u and v */
double projectionError_based_reaction_norm_infinity_conic(NumericsMatrix* H, NumericsMatrix* M,
                                                          const double* f, const double* w,
                                                          const double* reaction,
                                                          const int varsCount,
                                                          const int on_dual_cone,
                                                          Gfc3d_IPM_init_data* data) {
  int m = M->size0;
  int d = 3;
  int nd = varsCount * d;

  double* globalVelocity = NV_calloc(m);
  double* velocity = NV_calloc(nd);

  // Re-compute v = M\(H'*r+f)
  NV_copy(m, f, globalVelocity);
  NM_tgemv(1.0, H, reaction, 1.0, globalVelocity);
  if (!data->cholesky_failed) {
    int info_cholesky = NM_Cholesky_solve(NM_preserve(M), globalVelocity, 1);
    if (info_cholesky) {
      data->cholesky_failed = 1;
      numerics_error_log("projectionError_based_reaction_norm_infinity_conic",
                         "NM_Cholesky_solve failed, we switch to LU");
      int info_lu = NM_LU_solve(NM_preserve(M), globalVelocity, 1);
      if (info_lu) {
        numerics_error_log("projectionError_based_reaction_norm_infinity_conic",
                           "NM_LU_solve failed");
      }
    }
  } else {
    numerics_printf_verbose(2,
                            "projectionError_based_reaction_norm_infinity_conic: using LU "
                            "after previous Cholesky failure");
    int info_lu = NM_LU_solve(NM_preserve(M), globalVelocity, 1);
    if (info_lu) {
      numerics_error_log("projectionError_based_reaction_norm_infinity_conic",
                         "NM_LU_solve failed");
    }
  }
  // Re-compute u = Hv + w + phi(Hv + w)
  NV_copy(nd, w, velocity);
  NM_gemv(1, H, globalVelocity, 1.0, velocity);
  for (int i = 0; i < nd; i += d) {
    velocity[i] += NV_nrm2(2, velocity + i + 1);
  }

  double out = -1;

  if (on_dual_cone) {
    out = projectionError_dual_norm_infinity_conic(velocity, reaction, varsCount);
  } else {
    out = projectionError_norm_infinity_conic(velocity, reaction, varsCount);
  }

  free(globalVelocity);
  free(velocity);

  return out;
}

void setErrorArray(double* error, const double pinfeas, const double dinfeas,
                   const double udotr, const double dualgap, const double complem,
                   const double projerr) {
  error[0] = pinfeas;
  error[1] = dinfeas;
  error[2] = udotr;
  error[3] = dualgap;
  error[4] = complem;
  error[5] = projerr;
}

/* Return the 2-norm of the difference between two vectors */
double norm2VecDiff(const double* vec1, const double* vec2, const int vecSize) {
  double* vecDiff;
  double nvd;
  vecDiff = NV_calloc(vecSize);
  NV_copy(vecSize, vec1, vecDiff);
  NV_axpy(vecSize, -1.0, vec2, vecDiff);
  nvd = NV_nrm2(vecSize, vecDiff);
  free(vecDiff);
  return nvd;
}

void classify_BNRT(const double* velocity, const double* reaction, const int vecSize,
                   const int varsCount, int* nB, int* nN, int* nR, int* nT) {
  int d = vecSize / varsCount;
  if (d != 3) {
    assert(0);
  }

  FrictionContactProblem_count_contact_statuses_3d_bnrt(velocity, reaction, (size_t)varsCount,
                                                        nB, nN, nR, nT);
}

/* Return the classification BNRT of the input: orignal u (uN;uT) and r (rN; rT)
 * We need first a change of velocity : u_tilde = (uN + mu*|uT|; mu*uT)
 * these u_tilde and r belong to friction cones
 */
void classify_BNRT_velocity_original(const double* mu, const double* velocity,
                                     const double* reaction, const int vecSize,
                                     const int varsCount, int* nB, int* nN, int* nR, int* nT) {
  int d = vecSize / varsCount;
  if (d != 3) {
    assert(0);
  }

  double* velocity_no_mu = NV_calloc(vecSize);  // = (uN + mu*|uT|; mu*uT)
  double* reaction_no_mu = NV_calloc(vecSize);  // = (rN          ; rT/mu)

  for (int i = 0; i < vecSize; i += d) {
    velocity_no_mu[i] = velocity[i] + mu[i / d] * NV_nrm2(2, velocity + i + 1);
    velocity_no_mu[i + 1] = mu[i / d] * velocity[i + 1];
    velocity_no_mu[i + 2] = mu[i / d] * velocity[i + 2];

    reaction_no_mu[i] = reaction[i];
    reaction_no_mu[i + 1] = reaction[i + 1] / mu[i / d];
    reaction_no_mu[i + 2] = reaction[i + 2] / mu[i / d];
  }

  classify_BNRT(velocity_no_mu, reaction_no_mu, vecSize, varsCount, nB, nN, nR, nT);

  free(velocity_no_mu);
  free(reaction_no_mu);
}

/* Return the classification BNRT of the input: modified u (uN + mu*|uT|; uT) and r (rN; rT)
 * We need first a change of velocity : u_tilde = (uN + mu*|uT|; mu*uT)
 * these u_tilde and r belong to friction cones
 */
void classify_BNRT_velocity_modified(const double* mu, const double* velocity,
                                     const double* reaction, const int vecSize,
                                     const int varsCount, int* nB, int* nN, int* nR, int* nT) {
  int d = vecSize / varsCount;
  if (d != 3) {
    assert(0);
  }

  double* velocity_no_mu = NV_calloc(vecSize);  // = (uN + mu*|uT|; mu*uT)
  double* reaction_no_mu = NV_calloc(vecSize);  // = (rN          ; rT/mu)

  for (int i = 0; i < vecSize; i += d) {
    velocity_no_mu[i] = velocity[i];
    velocity_no_mu[i + 1] = mu[i / d] * velocity[i + 1];
    velocity_no_mu[i + 2] = mu[i / d] * velocity[i + 2];

    reaction_no_mu[i] = reaction[i];
    reaction_no_mu[i + 1] = reaction[i + 1] / mu[i / d];
    reaction_no_mu[i + 2] = reaction[i + 2] / mu[i / d];
  }

  classify_BNRT(velocity_no_mu, reaction_no_mu, vecSize, varsCount, nB, nN, nR, nT);

  free(velocity_no_mu);
  free(reaction_no_mu);
}

// By defaut, array setR is set to 0. If a cone is classified in R, the corresponding index in
// setR is set to 1.
void classify_indices_R(const double* velocity, const double* reaction, const int vecSize,
                        const int varsCount, int* nR, int* setR) {
  // Note that setR must be allocated varsCount memory space
  // Reset setR
  for (int i = 0; i < varsCount; i++) {
    setR[i] = 0;
  }
  *nR = 0;

  int d = vecSize / varsCount;
  if (d != 3) {
    assert(0);
  }

  for (int i = 0; i < varsCount; i++) {
    int status = FrictionContactProblem_compute_contact_status_3d_bnrt(&velocity[3 * i],
                                                                       &reaction[3 * i]);
    if (status == SICONOS_FRICTION_CONTACT_STATUS_R) {
      setR[i] = 1;
      (*nR)++;
    }
  }

  // for (int i = 0; i < varsCount; i++)
  // {
  //   printf("classify_indices_R: setR[%d] = %d\n", i, setR[i]);
  // }
}

// cl: classify
void printBlockVec(double* vec, int vecSize, int sizeBlock, int cl) {
  if (cl > 0) {
    for (int i = 0; i < vecSize; i++) {
      if (i % sizeBlock == 0) printf("\n%4i-%4i: ", i, i + sizeBlock - 1);
      printf(" %.8e,", vec[i]);
      if ((i + 1) % sizeBlock == 0)
        printf("\t\t x0 - |xb| = %.2e",
               vec[((i + 1) / sizeBlock - 1) * sizeBlock] -
                   NV_nrm2(sizeBlock - 1, vec + ((i + 1) / sizeBlock - 1) * sizeBlock + 1));
    }
  }

  else {
    for (int i = 0; i < vecSize; i++) {
      if (i % sizeBlock == 0) printf("\n%4d-%4d: ", i, i + sizeBlock - 1);
      printf(" %.15e", vec[i]);
    }
  }
  return;
}

/* --------------------------- Interior-point method implementation
 * ------------------------------ */
/*
 * Implementation contains the following functions:
 *  - gfc3d_IPM_init - initialize solver (allocate memory)
 *  - gfc3d_IPM_free - deallocate memory
 *  - gfc3d_IPM_setDefaultSolverOptions - setup default solver parameters
 *  - gfc3d_IPM - optimization method
 */
void gfc3d_IPM_init(GlobalFrictionContactProblem* problem, SolverOptions* options,
                    size_t work_size) {
  int m = problem->M->size0;
  int nd = problem->H->size1;
  int d = problem->dimension;

  if (!options->dWork || options->dWorkSize < work_size) {
    double* p = (double*)realloc(options->dWork, work_size * sizeof(double));
    if (!p) {
      numerics_error_log("gfc3d init", "bad alloc");
    }
    options->dWork = p;
    options->dWorkSize = work_size;
  }

  /* ------------- initialize starting point ------------- */
  options->solverData = (Gfc3d_IPM_init_data*)malloc(sizeof(Gfc3d_IPM_init_data));
  Gfc3d_IPM_init_data* data = (Gfc3d_IPM_init_data*)options->solverData;

  /* --------- allocate memory for tmp point ----------- */
  data->tmp_point = (IPM_tmp_point*)malloc(sizeof(IPM_tmp_point));
  data->tmp_point->t_globalVelocity = NV_calloc(m);
  data->tmp_point->t_velocity = NV_calloc(nd);
  data->tmp_point->t_reaction = NV_calloc(nd);

  /* 1. v */
  data->starting_point = (IPM_starting_point*)malloc(sizeof(IPM_starting_point));
  data->starting_point->globalVelocity = NV_calloc(m);
  for (int i = 0; i < m; ++i) data->starting_point->globalVelocity[i] = 0.01;

  /* 2. u */
  data->starting_point->velocity = NV_calloc(nd);
  for (int i = 0; i < nd; ++i) {
    data->starting_point->velocity[i] = 0.01;
    if (i % d == 0) data->starting_point->velocity[i] = 0.1;
  }

  /* 3. r */
  data->starting_point->reaction = NV_calloc(nd);
  for (int i = 0; i < nd; ++i) {
    data->starting_point->reaction[i] = 0.01;                 // 0.0351;
    if (i % d == 0) data->starting_point->reaction[i] = 0.1;  // 0.2056;
  }

  /* ------ initialize the change of variable matrix P_mu ------- */
  data->P_mu = (IPM_change_of_variable*)malloc(sizeof(IPM_change_of_variable));
  data->P_mu->mat = NM_create(NM_SPARSE, nd, nd);
  NM_triplet_alloc(data->P_mu->mat, (CS_INT)nd);
  data->P_mu->mat->sparse->origin = NSM_TRIPLET;
  for (int i = 0; i < nd; ++i)
    if (i % d == 0) /* NM_entry(data->P_mu->mat, i, i, 1. / problem->mu[(int)(i/d)]); */
      NM_entry(data->P_mu->mat, i, i, 1.);
    else
      /* NM_entry(data->P_mu->mat, i, i, 1.); */
      NM_entry(data->P_mu->mat, i, i, problem->mu[i / d]);

  /* ------ initialize the inverse P_mu_inv of the change of variable matrix P_mu ------- */
  data->P_mu->inv_mat = NM_create(NM_SPARSE, nd, nd);
  NM_triplet_alloc(data->P_mu->inv_mat, (CS_INT)nd);
  data->P_mu->inv_mat->sparse->origin = NSM_TRIPLET;
  for (int i = 0; i < nd; ++i)
    if (i % d == 0) /* NM_entry(data->P_mu->inv_mat, i, i, problem->mu[(int)(i/d)]); */
      NM_entry(data->P_mu->inv_mat, i, i, 1.);
    else
      /* NM_entry(data->P_mu->inv_mat, i, i, 1.); */
      NM_entry(data->P_mu->inv_mat, i, i, 1.0 / problem->mu[i / d]);
  /* ------ initial parameters initialization ---------- */
  data->internal_params = (IPM_internal_params*)malloc(sizeof(IPM_internal_params));
  data->internal_params->alpha_primal = 1.0;
  data->internal_params->alpha_dual = 1.0;
  data->internal_params->sigma = 0.1;
  data->internal_params->barr_param = 1.0;

  /* ----- temporary vaults initialization ------- */
  data->tmp_vault_nd = (double**)malloc(17 * sizeof(double*));
  for (int i = 0; i < 17; ++i) data->tmp_vault_nd[i] = NV_calloc(nd);

  data->tmp_vault_m = (double**)malloc(2 * sizeof(double*));
  for (int i = 0; i < 2; ++i) data->tmp_vault_m[i] = NV_calloc(m);
}

// /* check the solution of the linear system A*x = b  */
// /* return |A*x[p:p+n-1]-b|/|b[p:p+n-1]|            */
// static double relative_error_linear_system_solution(NumericsMatrix* const A, const double*
// x,
//                                                     const double* b, int b_size, int p,
//                                                     int n) {
//   double out;
//   double norm_b = NV_nrm2(n, b + p);
//   double* rhs = (double*)calloc(b_size, sizeof(double));
//   NV_copy(b_size, b, rhs);
//   NM_gemv(1.0, A, x, -1.0, rhs);
//   out = NV_nrm2(n, rhs + p);
//   printf("out=%9.2e\n", out);
//   out = out / norm_b;
//   free(rhs);
//   return out;
// }

void gfc3d_IPM_free(GlobalFrictionContactProblem* problem, SolverOptions* options) {
  if (options->solverData) {
    Gfc3d_IPM_init_data* data = (Gfc3d_IPM_init_data*)options->solverData;

    if (data->starting_point) {
      free(data->starting_point->globalVelocity);
      data->starting_point->globalVelocity = NULL;

      free(data->starting_point->velocity);
      data->starting_point->velocity = NULL;

      free(data->starting_point->reaction);
      data->starting_point->reaction = NULL;

      free(data->starting_point);
    }
    data->starting_point = NULL;

    if (data->P_mu) {
      data->P_mu->mat = NM_free(data->P_mu->mat);

      data->P_mu->inv_mat = NM_free(data->P_mu->inv_mat);

      free(data->P_mu);
    }
    data->P_mu = NULL;

    if (data->tmp_vault_nd) {
      for (int i = 0; i < 17; ++i) free(data->tmp_vault_nd[i]);
      free(data->tmp_vault_nd);
    }
    data->tmp_vault_nd = NULL;

    if (data->tmp_vault_m) {
      for (int i = 0; i < 2; ++i) free(data->tmp_vault_m[i]);
      free(data->tmp_vault_m);
    }
    data->tmp_vault_m = NULL;

    if (data->tmp_point) {
      free(data->tmp_point->t_globalVelocity);
      data->tmp_point->t_globalVelocity = NULL;

      free(data->tmp_point->t_velocity);
      data->tmp_point->t_velocity = NULL;

      free(data->tmp_point->t_reaction);
      data->tmp_point->t_reaction = NULL;

      free(data->tmp_point);
    }
    data->tmp_point = NULL;

    if (data->internal_params) free(data->internal_params);
    data->internal_params = NULL;

    free(options->solverData);
  }
  options->solverData = NULL;
}

SolverOptions* gfc3d_ipm_error_options_new(const SolverOptions* options) {
  SolverOptions* e = solver_options_create(SICONOS_GLOBAL_FRICTION_3D_NSN_AC);
  if (!e) return NULL;
  const int ip[] = {NATURAL_MAP_ERROR_IPARAM_NORM, NATURAL_MAP_ERROR_IPARAM_SCOPE,
                    NATURAL_MAP_ERROR_IPARAM_REDUCTION, NATURAL_MAP_ERROR_IPARAM_RHO};
  const int dp[] = {NATURAL_MAP_ERROR_DPARAM_ALPHA, NATURAL_MAP_ERROR_DPARAM_SAFEGUARD};
  for (size_t k = 0; k < sizeof(ip) / sizeof(ip[0]); k++)
    if ((size_t)ip[k] < options->iSize && (size_t)ip[k] < e->iSize)
      e->iparam[ip[k]] = options->iparam[ip[k]];
  for (size_t k = 0; k < sizeof(dp) / sizeof(dp[0]); k++)
    if ((size_t)dp[k] < options->dSize && (size_t)dp[k] < e->dSize)
      e->dparam[dp[k]] = options->dparam[dp[k]];
  natural_map_error_cache_begin(e); /* rho and H^T M^-1 q computed once */
  natural_map_error_cache_copy(e, options);
  return e;
}

void gfc3d_ipm_error_options_free(SolverOptions* error_options, SolverOptions* options) {
  if (!error_options) return;
  natural_map_error_cache_copy(options, error_options);
  natural_map_error_cache_end(error_options);
  solver_options_delete(error_options);
}

double gfc3d_ipm_original_error(GlobalFrictionContactProblem* problem,
                                NumericsMatrix* M_original, NumericsMatrix* P_mu,
                                const double* reaction, double* globalVelocity, int nd,
                                double tol, SolverOptions* error_options, double norm_q,
                                double norm_b, double* r_work, double* u_work) {
  if (!error_options) return INFINITY;
  NM_gemv(1.0, P_mu, (double*)reaction, 0.0, r_work);
  NumericsMatrix* M_loop = problem->M;
  if (M_original) problem->M = M_original;
  double error = INFINITY;
  gfc3d_compute_error(problem, r_work, u_work, globalVelocity, tol, error_options, norm_q,
                      norm_b, &error);
  problem->M = M_loop;
  for (int k = 0; k < nd; k++) u_work[k] = 0.0;
  return isfinite(error) ? error : INFINITY;
}

int gfc3d_ipm_refuse_frictionless(const double* mu, int nc, const char* solver, int* info,
                                  SolverOptions* options) {
  int count = 0;
  for (int c = 0; c < nc; c++)
    if (!(mu[c] > 0.0)) count++;
  if (!count) return 0;
  numerics_error_log(solver,
                     "%d of the %d contacts have a friction coefficient mu <= 0: frictionless "
                     "contacts are not handled by the IPM solvers (their rescaling onto the "
                     "second-order cone degenerates when mu = 0)",
                     count, nc);
  if (info) *info = 1;
  if (options) {
    options->iparam[SICONOS_IPARAM_ITER_DONE] = 0;
    options->dparam[SICONOS_DPARAM_RESIDU] = INFINITY;
  }
  return 1;
}

void gfc3d_ipm_polish_set_default(SolverOptions* options) {
  options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_POLISH] = SICONOS_FRICTION_3D_IPM_POLISH_YES;
  options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_POLISH_ITER_DONE] = 0;
  if (options->numberOfInternalSolvers == 0) {
    options->numberOfInternalSolvers = 1;
    options->internalSolvers = (SolverOptions**)calloc(1, sizeof(SolverOptions*));
  } else if (options->internalSolvers[0]) {
    solver_options_delete(options->internalSolvers[0]);
  }
  options->internalSolvers[0] = solver_options_create(SICONOS_GLOBAL_FRICTION_3D_NSN_AC);
  if (options->internalSolvers[0])
    options->internalSolvers[0]->iparam[SICONOS_IPARAM_MAX_ITER] = GFC3D_IPM_POLISH_MAX_ITER;
}

void gfc3d_ipm_polish(GlobalFrictionContactProblem* problem, double* reaction,
                      double* velocity, double* globalVelocity, int* info,
                      SolverOptions* options) {
  options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_POLISH_ITER_DONE] = 0;
  const double tol = options->dparam[SICONOS_DPARAM_TOL];
  const double ipm_error = options->dparam[SICONOS_DPARAM_RESIDU];
  if (options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_POLISH] !=
          SICONOS_FRICTION_3D_IPM_POLISH_YES ||
      !(ipm_error > tol) || !isfinite(ipm_error) || options->numberOfInternalSolvers < 1 ||
      !options->internalSolvers[0])
    return;

  const int nd = problem->numberOfContacts * problem->dimension;
  const int m = problem->M->size0;
  double* r = NV_alloc(2 * nd + m);
  if (!r) return;
  double* u = r + nd;
  double* v = u + nd;
  NV_copy(nd, reaction, r);
  NV_copy(nd, velocity, u);
  NV_copy(m, globalVelocity, v);

  /* the same tolerance and natural-map error as the IPM */
  SolverOptions* nsn = options->internalSolvers[0];
  nsn->dparam[SICONOS_DPARAM_TOL] = tol;
  const int ip[] = {NATURAL_MAP_ERROR_IPARAM_NORM, NATURAL_MAP_ERROR_IPARAM_SCOPE,
                    NATURAL_MAP_ERROR_IPARAM_REDUCTION, NATURAL_MAP_ERROR_IPARAM_RHO};
  const int dp[] = {NATURAL_MAP_ERROR_DPARAM_ALPHA, NATURAL_MAP_ERROR_DPARAM_SAFEGUARD};
  for (size_t k = 0; k < sizeof(ip) / sizeof(ip[0]); k++)
    if ((size_t)ip[k] < options->iSize && (size_t)ip[k] < nsn->iSize)
      nsn->iparam[ip[k]] = options->iparam[ip[k]];
  for (size_t k = 0; k < sizeof(dp) / sizeof(dp[0]); k++)
    if ((size_t)dp[k] < options->dSize && (size_t)dp[k] < nsn->dSize)
      nsn->dparam[dp[k]] = options->dparam[dp[k]];

  int nsn_info = 1;
  /* the NSN is called directly, not through gfc3d_driver: open its cache of the error, with
     the values of the IPM, else each NSN iteration factorizes M for H^T M^{-1} q */
  natural_map_error_cache_begin(nsn);
  natural_map_error_cache_copy(nsn, options);
  gfc3d_nonsmooth_Newton_AlartCurnier(problem, r, u, v, &nsn_info, nsn);
  natural_map_error_cache_copy(options, nsn);
  natural_map_error_cache_end(nsn);
  options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_POLISH_ITER_DONE] =
      nsn->iparam[SICONOS_IPARAM_ITER_DONE];

  /* error of the NSN point, computed as the one of the IPM point (u = H^T v + b) */
  double nsn_error = INFINITY;
  SolverOptions* error_options = gfc3d_ipm_error_options_new(options);
  if (error_options) {
    NV_copy(nd, problem->b, u);
    NM_tgemv(1.0, problem->H, v, 1.0, u);
    gfc3d_compute_error(problem, r, u, v, tol, error_options, NV_nrm2(m, problem->q),
                        NV_nrm2(nd, problem->b), &nsn_error);
    gfc3d_ipm_error_options_free(error_options, options);
    NV_copy(nd, problem->b, u);
    NM_tgemv(1.0, problem->H, v, 1.0, u);
  }
  const int keep = isfinite(nsn_error) && nsn_error < ipm_error;
  numerics_printf_verbose(1,
                          "gfc3d_ipm_polish: %d iterations of GFC3D_NSN_AC, error %.2e -> "
                          "%.2e (%s)",
                          options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_POLISH_ITER_DONE],
                          ipm_error, nsn_error, keep ? "kept" : "IPM point kept");
  if (keep) {
    NV_copy(nd, r, reaction);
    NV_copy(nd, u, velocity);
    NV_copy(m, v, globalVelocity);
    options->dparam[SICONOS_DPARAM_RESIDU] = nsn_error;
    *info = nsn_error <= tol ? 0 : 1;
  }
  free(r);
}

int gfc3d_rigid_bodies_mass(NumericsMatrix* M) {
  size_t nb = 0, *sizes = NULL;
  const int rigid =
      NM_is_small_diagonal_block_matrix(M, GFC3D_RIGID_BODY_MAX_BLOCK, &nb, &sizes);
  free(sizes);
  return rigid;
}

int gfc3d_ipm_mesh_like(NumericsMatrix* M, NumericsMatrix* B) {
  if (!M || !B || M->storageType != NM_SPARSE || B->storageType != NM_SPARSE) return 0;
  CSparseMatrix* Mc = NM_csc(M);
  CSparseMatrix* Bc = NM_csc(B);
  if (!Mc || !Bc) return 0;
  CSparseMatrix* Bt = cs_transpose(Bc, 0);
  CSparseMatrix* BtB = Bt ? cs_multiply(Bt, Bc) : NULL;
  CSparseMatrix* K = BtB ? cs_add(Mc, BtB, 1.0, 1.0) : NULL;
  const int mesh = K && K->p[K->n] <= 2 * Mc->p[Mc->n] && !gfc3d_rigid_bodies_mass(M);
  if (Bt) cs_spfree(Bt);
  if (BtB) cs_spfree(BtB);
  if (K) {
    numerics_printf_verbose(1, "gfc3d_ipm: nnz(M + B^T B) %ld, nnz(M) %ld: %s",
                            (long)K->p[K->n], (long)Mc->p[Mc->n],
                            mesh ? "mesh-like" : "rigid bodies");
    cs_spfree(K);
  }
  return mesh;
}

int gfc3d_ipm_use_mumps(SolverOptions* options, NumericsMatrix* M, NumericsMatrix* B) {
  const int mode = options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_NEWTON_FACTORIZATION];
  if (mode != SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_MUMPS &&
      mode != SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_AUTO)
    return 0;
  if (!NSM_linear_solver_is_available(NSM_MUMPS)) return 0;
  return mode == SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_MUMPS ||
         gfc3d_ipm_mesh_like(M, B);
}
