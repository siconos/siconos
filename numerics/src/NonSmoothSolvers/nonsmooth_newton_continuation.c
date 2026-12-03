// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "nonsmooth_newton_continuation.h"

#include <stdlib.h>
#include <string.h>

#include "NumericsMatrix.h"
#include "numerics_verbose.h"

int nonsmooth_newton_continuation(int n, NumericsMatrix* M, double* q, double* z, double* w,
                                  nonsmooth_newton_continuation_solve solve,
                                  nonsmooth_newton_continuation_project project, void* data,
                                  int first_max_iter, int max_iter, double min_increment,
                                  double* error, NonsmoothNewtonContinuationStats* stats) {
  NonsmoothNewtonContinuationStats st = {0, 0, 0.0, 0, 0};
  if (first_max_iter <= 0 || first_max_iter > max_iter) first_max_iter = max_iter;
  if (!(min_increment > 0.0)) min_increment = NONSMOOTH_NEWTON_CONTINUATION_MIN_INCREMENT;
  size_t size = (size_t)(n > 0 ? n : 1) * sizeof(double);
  double* z_warm = (double*)malloc(size);
  memcpy(z_warm, z, (size_t)n * sizeof(double));

  /* 1. first solve */
  int iterations = 0;
  int info = solve(data, q, z, w, first_max_iter, &iterations, error);
  st.iterations += iterations;
  if (info == 0) {
    if (stats) *stats = st;
    free(z_warm);
    return 0;
  }

  /* 2. continuation from z_0 = P_K(z_warm), q_0 = -M z_0 */
  st.used = 1;
  int first_info = info;
  double first_error = *error;
  double* z_first = (double*)malloc(size);
  double* w_first = (double*)malloc(size);
  memcpy(z_first, z, (size_t)n * sizeof(double));
  memcpy(w_first, w, (size_t)n * sizeof(double));
  double* z_t = (double*)malloc(size); /* solution for q(t) */
  double* q0 = (double*)calloc((size_t)(n > 0 ? n : 1), sizeof(double));
  double* q_t = (double*)malloc(size);
  memcpy(z_t, z_warm, (size_t)n * sizeof(double));
  project(data, z_t);
  NM_gemv(-1.0, M, z_t, 0.0, q0);
  double t = 0.0, dt = 0.5;
  while (t < 1.0 && dt >= min_increment) {
    if (t + dt >= 1.0) dt = 1.0 - t; /* a failure then halves the remaining increment */
    double t1 = (dt == 1.0 - t) ? 1.0 : t + dt;
    double* q_solve = q;
    if (t1 < 1.0) {
      for (int i = 0; i < n; i++) q_t[i] = q0[i] + t1 * (q[i] - q0[i]);
      q_solve = q_t;
    }
    memcpy(z, z_t, (size_t)n * sizeof(double));
    /* the solve of the given problem (t = 1) gets max_iter iterations: a problem that needs
       more than first_max_iter iterations is solved here, not by the last solve */
    info =
        solve(data, q_solve, z, w, t1 == 1.0 ? max_iter : first_max_iter, &iterations, error);
    st.iterations += iterations;
    st.solves++;
    numerics_printf_verbose(1,
                            "---- continuation on q: t = %g -> %g, info %d, %d iterations, "
                            "error %.3e",
                            t, t1, info, iterations, *error);
    if (info == 0) {
      t = t1;
      memcpy(z_t, z, (size_t)n * sizeof(double));
      dt *= 2.0;
    } else {
      st.failed++;
      dt *= 0.5;
    }
  }
  st.t = t;

  /* 3. the continuation failed: last solve from the warm start (behaviour without it) */
  if (t < 1.0) {
    if (first_max_iter < max_iter) {
      memcpy(z, z_warm, (size_t)n * sizeof(double));
      info = solve(data, q, z, w, max_iter, &iterations, error);
      st.iterations += iterations;
    } else { /* the first solve had max_iter iterations: its result */
      memcpy(z, z_first, (size_t)n * sizeof(double));
      memcpy(w, w_first, (size_t)n * sizeof(double));
      *error = first_error;
      info = first_info;
    }
  }
  numerics_printf_verbose(1,
                          "---- continuation on q: %s at t = %g, %d solves (%d failed), %d "
                          "iterations in total",
                          info == 0 ? "solved" : "failed", t, st.solves, st.failed,
                          st.iterations);
  if (stats) *stats = st;
  free(z_warm);
  free(z_first);
  free(w_first);
  free(z_t);
  free(q0);
  free(q_t);
  return info;
}
