// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef MIXEDPROBLEM_TEST_UTILS_H
#define MIXEDPROBLEM_TEST_UTILS_H

#include "test_utils.h"  // for TestCase

#if defined(__cplusplus)
extern "C" {
#endif

/** Solves the MixedProblem of the data file of a TestCase (text file of
    mixedProblem_printInFile) with its options, from z = 0, by mixedProblem_driver.
    \return 0 if the solver succeeded (info = 0, finite z and w)
*/
int mixedProblem_test_function(TestCase*);

/** Creates a test collection (a 'list' of tests, each test being a TestCase, i.e. options +
    input data); implemented for each collection (see e.g. test_nsn_1.c).

    \param n_data number of data files
    \param data_collection 'list' of data files
    \param[out] number_of_tests number of tests
    \return an array of tests, to be executed with run_test_collection
*/
TestCase* build_test_collection(int n_data, const char** data_collection,
                                int* number_of_tests);

#if defined(__cplusplus)
}
#endif

#endif
