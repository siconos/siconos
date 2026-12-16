// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*!\file fclib_interface.h
 * \brief interface to fclib
 */

#ifndef FCLIB_INTERFACE_H
#define FCLIB_INTERFACE_H

#if defined(WITH_FCLIB)
#include "NumericsFwd.h"  // for FrictionContactProblem, GlobalFrictionCon...

typedef struct fclib_local fclib_local;
typedef struct fclib_global fclib_global;
typedef struct fclib_global_rolling fclib_global_rolling;
typedef struct fclib_solution fclib_solution;

#if defined(__cplusplus)
extern "C" {
#endif

FrictionContactProblem* from_fclib_local(const fclib_local* fclib_problem);

FrictionContactProblem* from_fclib_local_sparse(const fclib_local* fclib_problem);

FrictionContactProblem* frictionContact_fclib_read(const char* path);

int frictionContact_fclib_write_csr(FrictionContactProblem* problem, char* title,
                                    char* description, char* mathInfo, const char* path,
                                    int ndof);

int frictionContact_fclib_write(FrictionContactProblem* problem, const char* title,
                                const char* description, const char* mathInfo,
                                const char* path, int ndof);

int frictionContact_fclib_write_guess(double* reaction, double* velocity, const char* path);

GlobalFrictionContactProblem* from_fclib_global(const fclib_global* fclib_problem);

GlobalFrictionContactProblem* globalFrictionContact_fclib_read(const char* path);

int globalFrictionContact_fclib_write(GlobalFrictionContactProblem* problem, char* title,
                                      char* description, char* mathInfo, const char* path);

/** Write the solution of a global friction-contact problem in the FCLIB file \a path, which
 *  must already hold the problem (globalFrictionContact_fclib_write): group /solution with
 *  v (size n), u and r (size m). FCLIB refuses to overwrite an existing solution.
 *  \param[in] globalVelocity v (size n, number of rows of M)
 *  \param[in] velocity u (size m, number of columns of H)
 *  \param[in] reaction r (size m)
 *  \param[in] path the FCLIB (hdf5) file
 *  \return 1 on success, 0 on failure (FCLIB convention)
 */
int globalFrictionContact_fclib_write_solution(double* globalVelocity, double* velocity,
                                               double* reaction, const char* path);

/** Write one initial guess (v, u, r) of a global friction-contact problem in the FCLIB file
 *  \a path, which must already hold the problem: group /guesses/1, number_of_guesses = 1.
 *  FCLIB refuses to overwrite existing guesses.
 *  \return 1 on success, 0 on failure (FCLIB convention)
 */
int globalFrictionContact_fclib_write_guess(double* globalVelocity, double* velocity,
                                            double* reaction, const char* path);

/** Read the solution stored in the FCLIB file \a path of a global friction-contact problem.
 *  \param[in] path the FCLIB (hdf5) file
 *  \param[out] globalVelocity v (size n, allocated by the caller), not written if NULL
 *  \param[out] velocity u (size m), not written if NULL
 *  \param[out] reaction r (size m), not written if NULL
 *  \return 1 if the file holds a solution, 0 otherwise (without HDF5 support in siconos,
 *  FCLIB exits if the file holds no solution)
 */
int globalFrictionContact_fclib_read_solution(const char* path, double* globalVelocity,
                                              double* velocity, double* reaction);

GlobalRollingFrictionContactProblem* from_fclib_global_rolling(
    const fclib_global_rolling* fclib_problem);

GlobalRollingFrictionContactProblem* globalRollingFrictionContact_fclib_read(const char* path);

int globalRollingFrictionContact_fclib_write(GlobalRollingFrictionContactProblem* problem,
                                             char* title, char* description, char* mathInfo,
                                             const char* path);
#if defined(__cplusplus)
}
#endif
#endif

#endif
