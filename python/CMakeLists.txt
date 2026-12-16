# SPDX-FileCopyrightText: INRIA
#
# SPDX-License-Identifier: Apache-2.0
#
# Siconos is a program dedicated to modeling, simulation and control
# of non smooth dynamical systems.

if(NOT WITH_PYB11_WRAPPER)
  return()
endif()

message(" ---- Start set up for Siconos Python package ... ----")

# ------------- Tests -------------
if(WITH_TESTING)
  # About tox: https://tox.wiki/en/latest/
  # See tox.ini and pyproject.toml files.
  # What for? We can run the test suite with "tox ./wrap in the build dir."
  configure_file(tox.ini.in tox.ini)
  configure_file(conftest.py.in conftest.py) # to set data dir or other useful pytest fixtures.
  configure_file(requirements4tests.txt requirements4tests.txt)

endif()

# ====== Generates python files required for build/install process ======

# -- setuptools config --
# doc: https://packaging.python.org/en/latest/tutorials/packaging-projects/
# Required files: setup.cfg, MANIFEST.in, pyproject.toml.

configure_file(setup.cfg.in setup.cfg)

configure_file(pyproject.toml pyproject.toml)
# Some python tools and functions, used to configure the project, called by cmake.
configure_file(utils.py siconos/utils.py COPYONLY)
configure_file(plot_config.py siconos/plot_config.py COPYONLY)

if(EXISTS  ${CMAKE_CURRENT_SOURCE_DIR}/MANIFEST.in)
  configure_file(MANIFEST.in MANIFEST.in)
endif()

# packaging
configure_file(${CMAKE_SOURCE_DIR}/COPYING LICENSE)
configure_file(${CMAKE_SOURCE_DIR}/README.md README.md)

# -- siconos package --
message(STATUS "Generate __init__.py file ...")

configure_file(__init__.py.in ${CMAKE_CURRENT_BINARY_DIR}/siconos/__init__.py)

# siconos.git_version: the git commit of the sources, refreshed at each build (not at configure
# time only: the build of a new commit does not reconfigure)
add_custom_target(siconos_git_version ALL
  COMMAND ${CMAKE_COMMAND} -DSOURCE_DIR=${CMAKE_SOURCE_DIR}
  -DOUTPUT=${CMAKE_CURRENT_BINARY_DIR}/siconos/_git_version.py
  -P ${CMAKE_SOURCE_DIR}/cmake/siconos_git_version.cmake
  COMMENT "siconos.git_version")

# ====== Create a Target to clean sources (remove .pyc files) and build dir ======
# The .pyc files are searched when the target runs, not at configure time,
# and without crossing a mount: a recursive glob of the source tree follows
# everything that lives in it, e.g. a bind mount of the tree inside itself,
# and never ends.
add_custom_target(pyclean COMMAND find ${CMAKE_SOURCE_DIR} -xdev -name "*.pyc" -delete
  COMMAND make clean
  COMMAND rm -rf ${CMAKE_BINARY_DIR}/build
  COMMENT "Clean sources and build.")
