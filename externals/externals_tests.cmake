# SPDX-FileCopyrightText: INRIA
#
# SPDX-License-Identifier: Apache-2.0
#
# Siconos is a program dedicated to modeling, simulation and control
# of non smooth dynamical systems.

include(tools4tests)

if(WITH_TESTING)

  add_custom_target(externals-tests echo "Start externals tests")
  
  if(HAS_FORTRAN)
  if(WITH_MA57)
      begin_tests(lbl/example)
      new_test(NAME test_ma57 SOURCES example.c)
      configure_file(${CMAKE_CURRENT_SOURCE_DIR}/${SOURCE_DIR}/lbl/example/mat.txt ${CMAKE_CURRENT_BINARY_DIR}/${SOURCE_DIR}/lbl/example/mat.txt COPYONLY)
    endif()
  endif()
  

endif()
