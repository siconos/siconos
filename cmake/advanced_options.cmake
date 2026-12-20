# SPDX-FileCopyrightText: INRIA
#
# SPDX-License-Identifier: Apache-2.0
#
# Siconos is a program dedicated to modeling, simulation and control
# of non smooth dynamical systems.

# =========================================================
# Advanced options used by cmake to configure Siconos
#
# The default values are sufficient for most applications.
#
# Thus, the following options are mostly for
# developers or advanced users and so hidden here.
#
# They could be easyly updated by using
#
# cmake -DOPTION_NAME=NEW_VALUE ...
#
# =========================================================
include(CMakeDependentOption)

option(WITH_SERIALIZATION "Compilation of serialization functions" OFF)
option(WITH_GENERATION "Generation of serialization functions with doxygen XML" OFF)

# --- Build/compiling options ---
option(WITH_CXX "Enable CXX compiler for numerics" ON)
# Fortran: no Siconos source needs it. The Fortran integrators LsodarOSI (odepack) and
# Hem5OSI (Hairer) were removed (event-driven integrator: CvodeOSI, SUNDIALS) and n2qn1 is
# compiled from its C translation (externals/optim_misc/qnb.c).
option(WITH_FORTRAN "Enable the Fortran compiler (not needed by Siconos)" OFF)
# SUNDIALS (CVODE, BSD-3-Clause, >= 6.0): event-driven integrator CvodeOSI, also used by the
# zero-order hold (MatrixIntegrator) and the control simulations.
option(WITH_SUNDIALS "SUNDIALS (CVODE) for the event-driven integrator CvodeOSI" ON)
# n2qn1 (externals/optim_misc/qnb.c, C translation of qnb.f; distance computations of
# mechanics/occ and mechanisms) is not open source (unknown license): OFF by default and for
# packages (conda-forge, Linux distributions). See externals/README.md.
option(WITH_NONFREE_EXTERNALS "Compile externals/optim_misc (n2qn1), whose license is not open source" OFF)

option(FORCE_SKIP_RPATH "Do not build shared libraries with rpath. Useful only for packaging" OFF)
option(NO_RUNTIME_BUILD_DEP "Do not check for runtime dependencies. Useful only for packaging" OFF)
option(WITH_UNSTABLE_TEST "Enable this to include all 'unstable' test. Default=OFF" OFF)
option(BUILD_SHARED_LIBS "Building of shared libraries" ON)
option(WITH_SYSTEM_INFO "Verbose mode to get some system/arch details." OFF)
option(WITH_TIMERS "Enable timers (numerics, details: timers_interf.h)" OFF)
option(DUMP_PROBLEM "Friction contact specific dump option (numerics)" OFF)
option(WITH_OPENSSL "Enable OpenSSL support for SHA1 matrix hashing (numerics)" OFF)
option(WITH_FACTORISATION_DEBUG "Enable Debug for NumericsMatrix" OFF)
option(SICONOS_IPM_EXTENDED_PRECISION "Interior point solvers (Jordan algebra, step lengths): long double instead of double (numerics, details: JordanAlgebra.h)" ON)

# --- Documentation setup ---
cmake_dependent_option(WITH_DOXYGEN_WARNINGS "Explore doxygen warnings if doc is ON" ON "WITH_DOCUMENTATION" OFF)

# --- List of external libraries/dependencies to be searched (or not) ---
option(WITH_MA57 "Compilation with the MA57 solver (License HSL)" OFF)
option(WITH_FREECAD "Use FreeCAD" OFF)
option(WITH_RENDERER "Install OCC renderer" OFF)
option(WITH_XML "Enable xml files i/o" OFF)


# installation mode
option(SICONOS_SYSTEM_WIDE_INSTALL "Install in default path (/usr/local ...), requires root's privileges - Use this with care!" OFF)
option(SICONOS_CUSTOM_INSTALL "Advance user custom install - Use this with care!" OFF)
cmake_dependent_option(ISOLATED_INSTALL "Install everything (including python packages) in a specific user-defined (with SICONOS_CUSTOM_INSTALL var) place" OFF "SICONOS_CUSTOM_INSTALL" OFF)

# If OFF, headers from libraries in externals will not be installed.
option(INSTALL_EXTERNAL_HEADERS
  "Whether or not headers for external libraries should be installed" OFF)

# If ON, internal headers will not be installed.
option(INSTALL_INTERNAL_HEADERS
  "Whether or not headers for internal definitions should be installed" OFF)

option(SICONOS_SPARSE "Use sparse matrices as default." OFF)
