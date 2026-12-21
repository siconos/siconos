# SPDX-FileCopyrightText: INRIA
#
# SPDX-License-Identifier: Apache-2.0
#
# Siconos is a program dedicated to modeling, simulation and control
# of non smooth dynamical systems.

# - Fclib -
# Provides the target fclib::fclib and sets FCLIB_LOCATION (for the summary).
#
# - If an installed fclib (>= 3.1.0) is found (standard paths, CMAKE_PREFIX_PATH
#   or fclib_ROOT given on the cmake command line), use it.
# - Else download it with FetchContent and build it as a part of siconos.
if(WITH_FCLIB)
  find_package(fclib 3.1.0 CONFIG)

  if(fclib_FOUND)
    if(TARGET fclib::fclib)
      # Current fclib config.
    elseif(TARGET FCLIB::fclib)
      # fclib installed before the namespace was renamed (FCLIB:: -> fclib::).
      message(WARNING "fclib found in ${fclib_DIR} exports the old target name "
        "FCLIB::fclib; using it. Reinstall fclib to get rid of this warning.")
      add_library(fclib::fclib ALIAS FCLIB::fclib)
    elseif(TARGET fclib)
      add_library(fclib::fclib ALIAS fclib)
    else()
      message(FATAL_ERROR "fclib found in ${fclib_DIR} defines no usable target "
        "(neither fclib::fclib, FCLIB::fclib nor fclib). Reinstall fclib, point "
        "to another one with -Dfclib_ROOT=<prefix>, or let siconos download it "
        "with -DCMAKE_DISABLE_FIND_PACKAGE_fclib=ON.")
    endif()
    set(FCLIB_LOCATION "${fclib_DIR}")

  else()
    message(STATUS "  fclib will be downloaded from github repository and installed as a siconos component")
    include(FetchContent)
    FetchContent_Declare(fclib
      GIT_REPOSITORY    https://github.com/FrictionalContactLibrary/fclib.git
      GIT_TAG           origin/master
      GIT_SHALLOW       TRUE
      UPDATE_DISCONNECTED TRUE # Do not update git repo at each run
      )
    # FetchContent builds fclib with add_subdirectory: its options are set
    # through normal variables (CMAKE_ARGS would be ignored).
    # Siconos does not use fclib merit functions.
    set(FCLIB_WITH_MERIT_FUNCTIONS OFF)
    set(_siconos_with_tests "${WITH_TESTS}")
    set(WITH_TESTS ${WITH_TESTING})
    FetchContent_MakeAvailable(fclib)
    set(WITH_TESTS "${_siconos_with_tests}")
    unset(_siconos_with_tests)

    if(NOT TARGET fclib::fclib)
      add_library(fclib::fclib ALIAS fclib)
    endif()
    # Silence warnings in fclib sources only (not in targets linked to it): the library and
    # its own tests (built with WITH_TESTING), compiled as C++ when fclib has WITH_CXX.
    foreach(_fclib_target IN ITEMS fclib fctest1 fctest_merit)
      if(TARGET ${_fclib_target})
        target_compile_options(${_fclib_target} PRIVATE
          $<$<COMPILE_LANG_AND_ID:C,GNU,Clang,AppleClang>:-w>
          $<$<COMPILE_LANG_AND_ID:CXX,GNU,Clang,AppleClang>:-w>)
      endif()
    endforeach()
    unset(_fclib_target)
    set(FCLIB_LOCATION "${fclib_SOURCE_DIR} (downloaded)")
  endif()
endif()
