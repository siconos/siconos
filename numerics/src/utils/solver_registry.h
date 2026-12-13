// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*!\file solver_registry.h
 * \brief Solver registration system for dynamic solver dispatch
 *
 * This is a simplified table-based registration system that works
 * reliably across platforms.
 */

#ifndef SOLVER_REGISTRY_H
#define SOLVER_REGISTRY_H

#include <stdbool.h>

#include "SolverOptions.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef int solver_id_t;

typedef int (*SolverInitFunc)(void* problem, SolverOptions* options);
typedef int (*SolverSolveFunc)(void* problem, double* var1, double* var2,
                               SolverOptions* options);
typedef int (*SolverSolveFunc3)(void* problem, double* var1, double* var2, double* var3,
                                SolverOptions* options);
typedef void (*SolverFreeFunc)(void* problem, SolverOptions* options);
typedef double (*SolverErrorFunc)(void* problem, double* reaction, double* velocity,
                                  double* work);
typedef void (*SolverSetDefaultFunc)(SolverOptions* options);

typedef struct {
  solver_id_t id;
  const char* name;
  const char* description;
  SolverInitFunc init;
  union {
    SolverSolveFunc solve;
    SolverSolveFunc3 solve3; /* For solvers with 3 double* parameters (e.g., GFC3D) */
  };
  SolverFreeFunc free;
  SolverErrorFunc error;
  SolverSetDefaultFunc set_default; /* Called during options creation (no problem needed) */
  int default_max_iter;
  double default_tol;
  bool is_local_solver;
  bool has_3var; /* 1 if solver uses solve3 (3 double* params), 0 if uses solve (2 double*
                   params) */
} SolverEntry;

/* Maximum number of solvers that can be registered */
#define SOLVER_REGISTRY_MAX 256

/* Registration function - called by solvers to register themselves */
int solver_registry_register(const SolverEntry* entry);

/* Standard solver registration (2 double* parameters: reaction, velocity) */
#define REGISTER_SOLVER(solver_id, name_str, desc_str, init_fn, solve_fn, free_fn, err_fn,   \
                        set_default_fn, max_iter_val, tol_val, local_val)                    \
  /** automatic registering of the solver in the registry thanks to the attribute */         \
  /** used: means that code must be emitted for the function even if it appears */           \
  /* that the function is not referenced. Avoid unexpected behavior for some comp options */ \
  static int _solver_reg_##solver_id(void) __attribute__((constructor, used));               \
  static int _solver_reg_##solver_id(void) {                                                 \
    static const SolverEntry entry = {.id = solver_id,                                       \
                                      .name = name_str,                                      \
                                      .description = desc_str,                               \
                                      .init = init_fn,                                       \
                                      .solve = solve_fn,                                     \
                                      .free = free_fn,                                       \
                                      .error = err_fn,                                       \
                                      .set_default = set_default_fn,                         \
                                      .default_max_iter = max_iter_val,                      \
                                      .default_tol = tol_val,                                \
                                      .is_local_solver = local_val,                          \
                                      .has_3var = false};                                    \
    return solver_registry_register(&entry);                                                 \
  }                                                                                          \
  /* a declaration, so that the call is written with a ';' (valid ISO C) */                  \
  extern int _solver_reg_semicolon_##solver_id

/* Solver registration with 3 double* parameters (e.g., GFC3D: reaction, velocity,
 * globalVelocity) */
#define REGISTER_SOLVER_3VAR(solver_id, name_str, desc_str, init_fn, solve_fn, free_fn,      \
                             err_fn, set_default_fn, max_iter_val, tol_val, local_val)       \
  /** automatic registering of the solver in the registry thanks to the attribute */         \
  /** used: means that code must be emitted for the function even if it appears */           \
  /* that the function is not referenced. Avoid unexpected behavior for some comp options */ \
  static int _solver_reg_##solver_id(void) __attribute__((constructor, used));               \
  static int _solver_reg_##solver_id(void) {                                                 \
    static const SolverEntry entry = {.id = solver_id,                                       \
                                      .name = name_str,                                      \
                                      .description = desc_str,                               \
                                      .init = init_fn,                                       \
                                      .solve3 = solve_fn,                                    \
                                      .free = free_fn,                                       \
                                      .error = err_fn,                                       \
                                      .set_default = set_default_fn,                         \
                                      .default_max_iter = max_iter_val,                      \
                                      .default_tol = tol_val,                                \
                                      .is_local_solver = local_val,                          \
                                      .has_3var = true};                                     \
    return solver_registry_register(&entry);                                                 \
  }                                                                                          \
  /* a declaration, so that the call is written with a ';' (valid ISO C) */                  \
  extern int _solver_reg_semicolon_##solver_id

/* Registry lookup functions */
const SolverEntry* solver_registry_lookup(solver_id_t id);
const SolverEntry* solver_registry_lookup_by_name(const char* name);
const SolverEntry** solver_registry_get_all(size_t* count);
size_t solver_registry_count(void);
int solver_registry_exists(solver_id_t id);
void solver_registry_print(void);

#ifdef __cplusplus
}
#endif

#endif /* SOLVER_REGISTRY_H */
