#!/usr/bin/env @Python_EXECUTABLE@

# SPDX-FileCopyrightText: INRIA
#
# SPDX-License-Identifier: Apache-2.0
#
# Siconos is a program dedicated to modeling, simulation and control
# of non smooth dynamical systems.

"""
Description: run siconos.numerics friction-contact solvers on FCLIB problems, store the
results in HDF5 and draw performance profiles (siconos.io.fclib_bench).

    siconos_fclib_bench run --library fclib-library --class Global/siconos/LMA_block \
        --preset gfc3d --tol 1e-8 --timeout 300 -o bench.h5
    siconos_fclib_bench summary bench.h5
    siconos_fclib_bench profile bench.h5 --per-class -o profile.png
"""

import sys

from siconos.io.fclib_bench import main

if __name__ == "__main__":
    sys.exit(main())
