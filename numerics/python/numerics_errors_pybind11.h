// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef NUMERICS_ERRORS_PB11_H
#define NUMERICS_ERRORS_PB11_H

/* Message of the info code returned by a numerics solver, for the python exceptions.

   The solvers do not all use the NumericsError codes (numerics_errors.h):
   - info > 0: legacy solver-specific code, almost always "not converged" (maximum number of
     iterations, stalled line search ...);
   - info = -1: the drivers start with info = -1 and some solvers leave it unchanged when they
     stop without converging; it is also NUMERICS_ERR_NULL_POINTER, which CHECK_NULL reports
     on stderr;
   - info <= -2: a NumericsError code.
   Reading every code as a NumericsError gave "Null pointer" or "Unknown error" for a plain
   non-convergence. */

#include <string>

#include "numerics_errors.h"

inline std::string numerics_info_message(int info) {
  const std::string code = " (info = " + std::to_string(info) + ")";
  if (info > 0)
    return "not converged or failed" + code +
           ", solver-specific code; the error reached is in dparam[SICONOS_DPARAM_RESIDU]";
  if (info == NUMERICS_ERR_NULL_POINTER)
    return "not converged or failed" + code +
           "; the error reached is in dparam[SICONOS_DPARAM_RESIDU] (a null pointer would "
           "have been reported on stderr)";
  const std::string s = numerics_error_string((NumericsError)info);
  if (s == "Unknown error" && info != NUMERICS_ERR_UNKNOWN) return "failed" + code;
  return s + code;
}

/* "Numerics error in <operation>: <message of info>" */
inline std::string numerics_info_error(int info, const char* operation) {
  return std::string("Numerics error in ") + operation + ": " + numerics_info_message(info);
}

#endif
