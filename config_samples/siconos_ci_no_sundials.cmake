# SPDX-FileCopyrightText: INRIA
#
# SPDX-License-Identifier: Apache-2.0
#
# CI: the default CI options (siconos_ci_default.cmake) without SUNDIALS, for systems whose
# SUNDIALS is older than 6.0 (Ubuntu 22.04): no event-driven integrator (CvodeOSI), no
# zero-order hold and no control simulations.
include(${CMAKE_SOURCE_DIR}/config_samples/siconos_ci_default.cmake)
option(WITH_SUNDIALS "SUNDIALS (CVODE) for the event-driven integrator CvodeOSI" OFF)
