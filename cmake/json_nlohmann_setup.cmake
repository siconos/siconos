# SPDX-FileCopyrightText: INRIA
#
# SPDX-License-Identifier: Apache-2.0
#
#[=======================================================================[.rst:
# Siconos is a program dedicated to modeling, simulation and control
# of non smooth dynamical systems.

nlohmann/json (https://github.com/nlohmann/json), header-only JSON library for C++.

Required: included by public kernel headers (``kernel/src/algebra/io.hpp``) and by
the cable FEM sources of mechanics. Provides the target ``nlohmann_json::nlohmann_json``.

- If an installed nlohmann_json (>= 3.2) is found (standard paths, CMAKE_PREFIX_PATH,
  or ``nlohmann_json_ROOT=<prefix>`` on the cmake command line), use it.
- Else download the release tarball with FetchContent and install it with Siconos
  (headers and CMake config in CMAKE_INSTALL_PREFIX), so that the installed
  siconos-config.cmake finds it. ``-DFETCHCONTENT_FULLY_DISCONNECTED=ON`` forbids the
  download (packagers: put nlohmann_json in the dependencies);
  ``-DCMAKE_DISABLE_FIND_PACKAGE_nlohmann_json=ON`` forces it.

Sets
- SICONOS_JSON_MIN_VERSION (minimal version, required by the installed siconos-config.cmake)
- SICONOS_JSON_HINT (where siconos-config.cmake looks for nlohmann_json first)
#]=======================================================================]

include_guard(GLOBAL)

set(SICONOS_JSON_MIN_VERSION 3.2 CACHE INTERNAL "Minimal nlohmann_json version.")

find_package(nlohmann_json ${SICONOS_JSON_MIN_VERSION} CONFIG QUIET)

if(nlohmann_json_FOUND)
  message(STATUS "Found nlohmann_json ${nlohmann_json_VERSION} in ${nlohmann_json_DIR}.")
  set(SICONOS_JSON_HINT ${nlohmann_json_DIR} CACHE INTERNAL "Where siconos-config looks for nlohmann_json.")
else()
  message(STATUS "nlohmann_json not found: it will be downloaded and installed as a part of siconos "
    "(install it, or give -Dnlohmann_json_ROOT=<prefix>, to avoid this).")
  include(FetchContent)
  # nlohmann's own options (normal variables, honored by option() with CMP0077).
  set(JSON_Install ON)      # install headers and nlohmann_jsonConfig.cmake with siconos
  set(JSON_BuildTests OFF)
  FetchContent_Declare(json
    URL      https://github.com/nlohmann/json/releases/download/v3.12.0/json.tar.xz
    URL_HASH SHA256=42f6e95cad6ec532fd372391373363b62a14af6d771056dbfc86160e6dfff7aa
    DOWNLOAD_EXTRACT_TIMESTAMP TRUE
    )
  FetchContent_MakeAvailable(json)
  set(SICONOS_JSON_HINT ${CMAKE_INSTALL_PREFIX} CACHE INTERNAL "Where siconos-config looks for nlohmann_json.")
endif()
