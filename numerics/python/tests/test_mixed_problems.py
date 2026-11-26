# SPDX-FileCopyrightText: INRIA
#
# SPDX-License-Identifier: Apache-2.0
#
# Siconos is a program dedicated to modeling, simulation and control
# of non smooth dynamical systems.
"""Mixed problems (numerics/src/MixedProblems, docs/devel/MIXED_PROBLEMS.md).

Friction 2D + Von Mises plane stress (Voigt) + Drucker-Prager with cohesion (Mandel),
non-symmetric M: NSGS and global Newton (MIXED_NSN) give the same solution; layout of M;
scaling of the error; text files.
"""

import numpy as np
import pytest
import siconos.numerics as sn

sn.numerics_set_verbose(0)

COORDS = sn.PlasticityStressCoordinates
HYP = sn.PlasticityVonMisesHypothesis
TOL = 0  # SICONOS_MIXED_DPARAM_TOL


def coupled_problem(M, q):
    """blocks: friction 2D (2 contacts), Von Mises (3 elements), Drucker-Prager (2)"""
    problem = sn.MixedProblem_new_with_data(3, M, q)
    sn.MixedProblem_set_block(problem, 0, 0, 2, 2, sn.MixedModelType.FRICTION_2D)
    sn.MixedProblem_set_friction2d_params(problem, 0, np.array([0.3, 0.5]))
    sn.MixedProblem_set_block(problem, 1, 4, 3, 3, sn.MixedModelType.VON_MISES)
    sn.MixedProblem_set_vonmises_params(problem, 1, np.array([0.4, 0.6, 0.5]))
    sn.MixedProblem_set_vonmises_hypothesis(problem, 1, HYP.PLANE_STRESS)
    sn.MixedProblem_set_stress_coordinates(problem, 1, COORDS.CARTESIAN_VOIGT)
    sn.MixedProblem_set_block(problem, 2, 13, 3, 2, sn.MixedModelType.DRUCKER_PRAGER)
    sn.MixedProblem_set_druckerprager_params(
        problem, 2, np.array([0.4, 0.5]), np.array([0.1, 0.0])
    )
    sn.MixedProblem_set_druckerprager_cohesion(problem, 2, np.array([0.05, 0.1]))
    sn.MixedProblem_set_stress_coordinates(problem, 2, COORDS.CARTESIAN_MANDEL)
    return problem


def data(seed=9):
    rng = np.random.default_rng(seed)
    n = 19
    M = 0.08 * rng.uniform(-1, 1, (n, n)) + 1.5 * np.eye(n)
    q = 2.0 * rng.uniform(-1, 1, n)
    q[0], q[2] = -1.0, -0.8  # contacts closed
    return M, q


def solve(problem, solver_id, tol=1e-13):
    n = problem.total_dimension
    z, w = np.zeros(n), np.zeros(n)
    options = sn.MixedProblem_solver_options(problem, solver_id)
    options.dparam[TOL] = tol
    info = sn.MixedProblem_driver(problem, z, w, options)
    return info, z, w


def test_layout_of_M():
    """M is used as given (row i of the numpy array = row i of M), C or Fortran order."""
    M, q = data()
    z = np.random.default_rng(1).uniform(-1, 1, q.size)
    for Mi in (M, np.asfortranarray(M)):
        problem = coupled_problem(Mi, q)
        w = np.zeros(q.size)
        sn.MixedProblem_compute_error(problem, z.copy(), w, 1e-12)
        assert np.allclose(w, M @ z + q, rtol=0, atol=1e-14)


def test_nsgs_and_newton():
    M, q = data()
    problem = coupled_problem(M, q)
    info_gs, z_gs, _ = solve(problem, sn.SICONOS_MIXED_NSGS)
    info_nsn, z, w = solve(problem, sn.SICONOS_MIXED_NSN)
    assert info_gs == 0 and info_nsn == 0
    assert np.linalg.norm(z - z_gs) < 1e-10 * (1 + np.linalg.norm(z_gs))
    assert np.allclose(w, M @ z + q, rtol=0, atol=1e-12)
    # plane stress yield condition on the Von Mises elements (Voigt: sxx, syy, sxy)
    for e, sigma_y in enumerate((0.4, 0.6, 0.5)):
        sxx, syy, sxy = z[4 + 3 * e : 7 + 3 * e]
        assert np.sqrt(sxx**2 + syy**2 - sxx * syy + 3 * sxy**2) <= sigma_y * (
            1 + 1e-10
        )


def test_default_options():
    M, q = data()
    problem = coupled_problem(M, q)
    z, w = np.zeros(q.size), np.zeros(q.size)
    assert sn.MixedProblem_driver(problem, z, w) == 0


def test_error_units():
    """With rho_e = 1/||M_ee||_F the error does not depend on the units of w."""
    M, q = data()
    z = np.random.default_rng(2).uniform(2, 4, q.size)
    errors = []
    for kappa in (1.0, 1e-6):
        problem = coupled_problem(kappa * M, kappa * q)
        _, e = sn.MixedProblem_compute_error(problem, z.copy(), np.zeros(q.size), 1e-12)
        errors.append(e)
    assert abs(errors[1] / errors[0] - 1.0) < 1e-10


def test_file_round_trip(tmp_path):
    M, q = data()
    problem = coupled_problem(M, q)
    name = str(tmp_path / "mixed.dat")
    assert sn.MixedProblem_printInFilename(problem, name) == 0
    read = sn.MixedProblem_new_from_filename(name)
    assert read.owns_data == 1 and read.total_dimension == problem.total_dimension
    _, z1, _ = solve(problem, sn.SICONOS_MIXED_NSN)
    _, z2, _ = solve(read, sn.SICONOS_MIXED_NSN)
    assert np.array_equal(z1, z2)


def test_invalid_arguments():
    M, q = data()
    with pytest.raises(ValueError):
        sn.MixedProblem_new_with_data(3, M[:, :-1], q)
    problem = coupled_problem(M, q)
    with pytest.raises(ValueError):
        sn.MixedProblem_set_friction2d_params(problem, 0, np.array([0.3]))
    with pytest.raises(ValueError):
        sn.MixedProblem_driver(problem, np.zeros(3), np.zeros(3))
    with pytest.raises(RuntimeError):
        sn.MixedProblem_new_from_filename("does_not_exist.dat")


if __name__ == "__main__":
    pytest.main([__file__, "-v"])
