// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/* Compiled into every test executable of Siconos (new_test in cmake/tools4tests.cmake).

   The default scope of the natural-map errors is per vector for the users
   (natural_map_error_set_default_scope() in
   numerics/src/tools/convex_sets/natural_map_error.h). The tests check the solvers with the
   stricter error per block (contact, element): this constructor sets it before main, so that
   every SolverOptions created by a test and every error computed without options is per block.
   The python tests do the same in the common conftest.py (python/conftest.py.in). */

void natural_map_error_set_default_scope(int scope);

/* NATURAL_MAP_ERROR_SCOPE_PER_BLOCK */
static void siconos_tests_natural_map_error_scope(void) {
  natural_map_error_set_default_scope(0);
}

#if defined(_MSC_VER)
#pragma section(".CRT$XCU", read)
__declspec(allocate(".CRT$XCU")) static void (*siconos_tests_natural_map_error_scope_init)(
    void) = siconos_tests_natural_map_error_scope;
#else
__attribute__((constructor)) static void siconos_tests_natural_map_error_scope_init(void) {
  siconos_tests_natural_map_error_scope();
}
#endif
