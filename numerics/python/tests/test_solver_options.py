# SPDX-FileCopyrightText: INRIA
#
# SPDX-License-Identifier: Apache-2.0
#
# Siconos is a program dedicated to modeling, simulation and control
# of non smooth dynamical systems.

import pytest
import siconos.numerics as sn
from siconos.numerics import params as pnames
from siconos.numerics import solver_ids


def test_solver_options_create():
    sid = solver_ids.SICONOS_FRICTION_3D_NSGS
    # sn.numerics_set_verbose(2)
    so = sn.SolverOptions(sid)
    so.iparam[pnames.SICONOS_IPARAM_MAX_ITER] = 1000
    print("Iparams: ", so.iparam)
    print(so)
    print("name: ", so.name)
    so.print()
    assert so.iparam[pnames.SICONOS_IPARAM_MAX_ITER] == 1000
    assert so.solverId == solver_ids.SICONOS_FRICTION_3D_NSGS
    assert so.dparam[pnames.SICONOS_DPARAM_TOL] == 1.0e-4
    assert so.name == "FC3D_NSGS"
    so2 = so.get_internal_solver(0)
    print(f"Internal solver name: {so2.name} - Internal solver id: {so2.solverId}")
    assert so2.name == "ONECONE_NSN_GP_HYBRID"
    so.update_internal(0, 553)
    print("update ...")
    so2 = so.get_internal_solver(0)
    print(f"Internal solver name: {so2.name} - Internal solver id: {so2.solverId}")
    assert so2.name == "OC_PROJ_LI"


if __name__ == "__main__":
    test_solver_options_create()
    print("All tests passed!")


def test_default_linear_solver():
    """Default sparse linear solver of the new matrices: by enum or by name, refused when not
    built, restored."""
    initial = sn.default_linear_solver()
    assert sn.linear_solver_is_available(initial)
    assert sn.linear_solver_is_available(sn.SparseLinearSolver.CSPARSE)
    for solver in sn.SparseLinearSolver.__members__.values():
        if solver == sn.SparseLinearSolver.HSL or not sn.linear_solver_is_available(
            solver
        ):
            with pytest.raises(ValueError):
                sn.set_default_linear_solver(solver)
        else:
            sn.set_default_linear_solver(solver)
            assert sn.default_linear_solver() == solver
    sn.set_default_linear_solver("CSparse")
    assert sn.default_linear_solver() == sn.SparseLinearSolver.CSPARSE
    with pytest.raises(ValueError):
        sn.set_default_linear_solver("unknown")
    sn.set_default_linear_solver(initial)
