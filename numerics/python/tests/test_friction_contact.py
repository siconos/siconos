# SPDX-FileCopyrightText: INRIA
#
# SPDX-License-Identifier: Apache-2.0
#
# Siconos is a program dedicated to modeling, simulation and control
# of non smooth dynamical systems.

import os

import numpy as np
import pytest
import scipy.sparse as sp
import siconos.numerics as sn


def create_fcpb(dim, nc):
    mFC = np.zeros((dim, dim), dtype=np.float64, order="F")
    qFC = np.zeros(dim, dtype=np.float64)
    diag = np.ones(dim, dtype=np.float64)
    np.fill_diagonal(mFC, diag)

    qFC[:9] = [-1, 1, 3, -1, 1, 3, -1, 1, 3]
    mu = np.ones(nc, dtype=np.float64)
    problem = sn.FrictionContactProblem(3, nc, mFC, qFC, mu)
    problem.M()[1, 1] = 18
    mFC[3, 3] = 12
    assert mFC[1, 1] == 18
    assert problem.M()[3, 3] == 12
    assert np.allclose(mFC, problem.M())
    assert np.allclose(qFC, problem.q())
    assert np.may_share_memory(mFC, problem.M())
    assert np.may_share_memory(qFC, problem.q())
    assert np.allclose(problem.mu(), mu)
    return problem


def create_fcpb2(dim, nc):
    qFC = np.ones(dim, dtype=np.float64)
    mu = np.ones(nc, dtype=np.float64)
    return sn.FrictionContactProblem(
        3, nc, np.ones((dim, dim), dtype=np.float64, order="F"), qFC, mu
    )


def create_fcpb_sparse(dim, nc):

    data = np.array(
        [1.0, 0.5, -0.2, 1.0, 0.5, -0.2, 1.0, 0.5, -0.2, 1.0, 0.5, -0.2, 1.0, 0.5, 1.0],
        dtype=np.float64,
    )
    indices = np.array([0, 1, 2, 1, 2, 3, 2, 3, 4, 3, 4, 5, 4, 5, 5], dtype=np.int64)
    indptr = np.array([0, 3, 6, 9, 12, 14, 15], dtype=np.int64)
    mFC = sp.csc_matrix((data, indices, indptr), shape=(6, 6), dtype=np.float64)
    qFC = np.ones(dim, dtype=np.float64)
    mu = np.ones(nc, dtype=np.float64)
    problem = sn.FrictionContactProblem(3, nc, mFC, qFC, mu)
    # Some prints to tests access and memory corruption
    print(problem.M())
    print("shape :", mFC.shape)
    print("indices :", mFC.indices)
    print("content :", mFC.data)
    print("indptr :", mFC.indptr)
    print(problem.M())
    problem.M()[1, 1] = 18
    mFC[3, 3] = 12
    assert mFC[1, 1] == 18
    assert problem.M()[3, 3] == 12
    assert np.shares_memory(mFC.data, problem.M().data)
    assert np.may_share_memory(qFC, problem.q())
    assert np.allclose(problem.mu(), mu)
    return problem


def test_friction_contact_build():

    nc = 3
    dim = 3 * nc
    problem = create_fcpb(dim, nc)
    #    problem.mu() = [0.3, 0.2, 0.3]
    assert problem.q().size == dim
    assert problem.M().shape == (dim, dim)
    print(problem.M())  # just to check if it's still alive
    print(problem.q())  # just to check if it's still alive
    del problem

    pb2 = create_fcpb2(dim, nc)
    assert pb2.q().size == dim
    assert pb2.M().shape == (dim, dim)
    print(pb2.M())  # just to check if it's still alive
    print(pb2.q())  # just to check if it's still alive
    del pb2


def test_friction_contact_sparse_build():

    nc = 2
    dim = 3 * nc
    problem = create_fcpb_sparse(dim, nc)
    # problem.mu() = [0.3, 0.2, 0.3]
    assert problem.q().size == dim
    assert problem.M().shape == (dim, dim)
    print(problem.M())  # just to check if it's still alive
    print(problem.q())  # just to check if it's still alive
    del problem


def test_compute_rho():
    nc = 2
    dim = 3 * nc

    # Dense problem with non-trivial diagonal blocks
    M = np.eye(dim, dtype=np.float64, order="F")
    M[1, 1] = 4.0
    M[2, 2] = 9.0
    M[4, 4] = 2.0
    M[5, 5] = 5.0
    q = np.zeros(dim, dtype=np.float64)
    mu = np.ones(nc, dtype=np.float64)
    problem = sn.FrictionContactProblem(3, nc, M, q, mu)

    rho_strat = sn.params.SICONOS_FRICTION_3D_NSN_RHO_STRATEGY_enum

    # Constant strategy
    rho_const = problem.compute_rho(
        rho_strat.SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_CONSTANT, 0.5
    )
    assert rho_const.shape == (nc, 3)
    assert np.allclose(rho_const, 0.5)

    # Split spectral norm strategy
    rho_split = problem.compute_rho(
        rho_strat.SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_SPLIT_SPECTRAL_NORM
    )
    assert rho_split.shape == (nc, 3)
    assert np.allclose(rho_split[:, 0], 1.0)
    assert rho_split[0, 1] > 0.0
    assert rho_split[0, 2] > 0.0

    # Split spectral norm cond strategy
    rho_split_cond = problem.compute_rho(
        rho_strat.SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_SPLIT_SPECTRAL_NORM_COND
    )
    assert rho_split_cond.shape == (nc, 3)
    assert np.allclose(rho_split_cond[:, 0], 1.0)
    assert rho_split_cond[0, 1] > 0.0
    assert rho_split_cond[0, 2] > 0.0

    # Spectral norm strategy
    rho_spec = problem.compute_rho(
        rho_strat.SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_SPECTRAL_NORM
    )
    assert rho_spec.shape == (nc, 3)
    assert np.allclose(rho_spec[:, 0], 1.0)

    # Sparse problem
    data = np.array(
        [
            1.0,
            1.0,
            1.0,
            1.0,
            4.0,
            1.0,
            1.0,
            9.0,
            1.0,
            1.0,
            1.0,
            1.0,
            1.0,
            2.0,
            1.0,
            1.0,
            5.0,
            1.0,
        ],
        dtype=np.float64,
    )
    indices = np.array(
        [0, 1, 2, 0, 1, 2, 0, 1, 2, 3, 4, 5, 3, 4, 5, 3, 4, 5],
        dtype=np.int64,
    )
    indptr = np.array([0, 3, 6, 9, 12, 15, 18], dtype=np.int64)
    M_sparse = sp.csc_matrix(
        (data, indices, indptr), shape=(dim, dim), dtype=np.float64
    )
    problem_sparse = sn.FrictionContactProblem(3, nc, M_sparse, q, mu)
    rho_sparse = problem_sparse.compute_rho(
        rho_strat.SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_SPLIT_SPECTRAL_NORM
    )
    assert rho_sparse.shape == (nc, 3)
    assert np.allclose(rho_sparse[:, 0], 1.0)
    assert rho_sparse[0, 1] > 0.0
    assert rho_sparse[0, 2] > 0.0


def create_rfcpb(dim, nc):
    mFC = np.zeros((dim, dim), dtype=np.float64, order="F")
    qFC = np.zeros(dim, dtype=np.float64)
    diag = np.ones(10, dtype=np.float64)
    np.fill_diagonal(mFC, diag)

    qFC[...] = [-1, 1, 3, -1, 1, 3, -1, 1, 3, -1]
    mu = np.ones(nc, dtype=np.float64)
    mu_r = 2.0 * np.ones(nc, dtype=np.float64)
    problem = sn.RollingFrictionContactProblem(5, nc, mFC, qFC, mu, mu_r)

    # problem.mu() = [0.3, 0.2]
    assert problem.q().size == 10
    problem.M()[1, 1] = 18
    mFC[3, 3] = 12
    assert problem.M().shape == (10, 10)
    assert mFC[1, 1] == 18
    assert problem.M()[3, 3] == 12
    assert np.allclose(mFC, problem.M())
    assert np.allclose(qFC, problem.q())
    assert np.allclose(problem.mu(), mu)
    assert np.allclose(problem.mu_r(), mu_r)
    return problem


def create_rfcpb_sparse(dim, nc):

    nnz = 15
    mFC = sp.random(dim, dim, density=nnz / (dim * dim), format="csc", dtype=np.float64)
    qFC = np.ones(dim, dtype=np.float64)
    mu = np.ones(nc, dtype=np.float64)
    mu_r = 2 * np.ones(nc, dtype=np.float64)

    problem = sn.RollingFrictionContactProblem(5, nc, mFC, qFC, mu, mu_r)
    # Some prints to tests access and memory corruption
    print(problem.M())
    print("shape :", mFC.shape)
    print("indices :", mFC.indices)
    print("content :", mFC.data)
    print("indptr :", mFC.indptr)
    print(problem.M())
    problem.M().data[1] = 18
    mFC.data[2] = 12
    assert np.allclose(problem.M().data, mFC.data)
    assert np.shares_memory(mFC.data, problem.M().data)
    assert np.may_share_memory(qFC, problem.q())
    assert np.allclose(problem.mu(), mu)
    assert np.allclose(problem.mu_r(), mu_r)
    return problem


def test_rolling_friction_contact_build():

    nc = 2
    dim = 5 * nc
    pb = create_rfcpb(dim, nc)
    print(pb.M())  # just to check if it's still alive
    print(pb.q())  # just to check if it's still alive
    del pb


def test_rolling_friction_contact_sparse_build():

    nc = 2
    dim = 5 * nc
    pb = create_rfcpb_sparse(dim, nc)
    print(pb.M())  # just to check if it's still alive
    print(pb.q())  # just to check if it's still alive
    del pb


def create_gfcpb(dim, nc, n):
    mFC = np.zeros((n, n), dtype=np.float64, order="F")
    qFC = np.zeros(n, dtype=np.float64)
    diag = np.ones(n, dtype=np.float64)
    np.fill_diagonal(mFC, diag)
    mFC[0, 4] = 17

    H = np.zeros((n, dim), dtype=np.float64, order="F")
    H[0, 0] = 1
    H[1, 2] = 6
    H[3, 2] = 8

    qFC[...] = [-1, 1, 3, -1, 1, 3, -1]

    mu = np.ones(nc, dtype=np.float64)

    problem = sn.GlobalFrictionContactProblem(3, nc, mFC, H, qFC, mu)

    problem.M()[1, 1] = 4
    problem.H()[1, 1] = 8
    H[0, 2] = 199
    assert np.allclose(mFC, problem.M())
    assert np.allclose(H, problem.H())
    assert np.allclose(qFC, problem.q())
    assert np.allclose(problem.mu(), mu)
    return problem


def create_gfcpb_sparse(dim, nc, n):
    nnz = 15
    mFC = sp.random(n, n, density=nnz / (dim * dim), format="csc", dtype=np.float64)
    qFC = np.ones(n, dtype=np.float64)

    H = sp.random(n, dim, density=nnz / (dim * dim), format="csc", dtype=np.float64)
    mu = np.ones(nc, dtype=np.float64)
    problem = sn.GlobalFrictionContactProblem(3, nc, mFC, H, qFC, mu)
    # Some prints to tests access and memory corruption
    print("shape :", mFC.shape)
    print("indices :", mFC.indices)
    print("content :", mFC.data)
    print("indptr :", mFC.indptr)
    print(problem.M())
    problem.M().data[1] = 18
    mFC.data[2] = 12
    assert np.allclose(problem.M().data, mFC.data)
    assert np.shares_memory(mFC.data, problem.M().data)
    assert np.may_share_memory(qFC, problem.q())
    assert np.allclose(problem.mu(), mu)

    return problem


def test_global_friction_contact_build():
    nc = 3
    dim = 3 * nc
    n = 7
    problem = create_gfcpb(dim, nc, n)
    print(problem.M())  # just to check if it's still alive
    print(problem.q())  # just to check if it's still alive
    del problem


def test_global_friction_contact_sparse_build():
    nc = 3
    dim = 3 * nc
    n = 7
    problem = create_gfcpb_sparse(dim, nc, n)
    print(problem.M())  # just to check if it's still alive
    print(problem.q())  # just to check if it's still alive
    del problem


def create_grfcpb(dim, nc, n):
    mFC = np.zeros((n, n), dtype=np.float64, order="F")
    qFC = np.zeros(n, dtype=np.float64)
    diag = np.ones(n, dtype=np.float64)
    np.fill_diagonal(mFC, diag)
    mFC[0, 4] = 17

    H = np.zeros((n, dim), dtype=np.float64, order="F")
    H[0, 0] = 1
    H[1, 2] = 6
    H[3, 2] = 8

    qFC[...] = [-1, 1, 3, -1, 1, 3, -1]
    mu = np.ones(nc, dtype=np.float64)
    mu_r = 2 * np.ones(nc, dtype=np.float64)

    problem = sn.GlobalRollingFrictionContactProblem(5, nc, mFC, H, qFC, mu, mu_r)

    problem.M()[1, 1] = 4
    problem.H()[1, 1] = 8
    H[0, 2] = 199
    assert np.allclose(mFC, problem.M())
    assert np.allclose(H, problem.H())
    assert np.allclose(qFC, problem.q())
    assert np.allclose(problem.mu(), mu)
    assert np.allclose(problem.mu_r(), mu_r)

    return problem


def create_grfcpb_sparse(dim, nc, n):
    nnz = 15
    mFC = sp.random(n, n, density=nnz / (dim * dim), format="csc", dtype=np.float64)
    qFC = np.ones(n, dtype=np.float64)

    H = sp.random(n, dim, density=nnz / (dim * dim), format="csc", dtype=np.float64)
    mu = np.ones(nc, dtype=np.float64)
    mur = 2.0 * np.ones(nc, dtype=np.float64)
    problem = sn.GlobalRollingFrictionContactProblem(5, nc, mFC, H, qFC, mu, mur)
    # Some prints to tests access and memory corruption
    print("shape :", mFC.shape)
    print("indices :", mFC.indices)
    print("content :", mFC.data)
    print("indptr :", mFC.indptr)
    print(problem.M())
    problem.M().data[1] = 18
    mFC.data[2] = 12
    assert np.allclose(problem.M().data, mFC.data)
    assert np.shares_memory(mFC.data, problem.M().data)
    assert np.may_share_memory(qFC, problem.q())
    assert np.allclose(problem.mu(), mu)
    assert np.allclose(problem.mu_r(), mur)
    return problem


def test_global_rolling_friction_contact_build():

    nc = 2
    dim = 5 * nc
    n = 7
    problem = create_grfcpb(dim, nc, n)
    print(problem.M())  # just to check if it's still alive
    print(problem.H())  # just to check if it's still alive
    print(problem.q())  # just to check if it's still alive
    del problem


def test_global_rolling_friction_contact_sparse_build():
    nc = 2
    dim = 5 * nc
    n = 7
    problem = create_grfcpb_sparse(dim, nc, n)
    print(problem.M())  # just to check if it's still alive
    print(problem.q())  # just to check if it's still alive
    del problem


def test_global_friction_contact_solve_with_rho():
    n = 3
    nc = 1
    dim = 3 * nc

    # Simple one-contact problem: M = H = I, so it reduces to a local FC3D.
    M = np.eye(n, dtype=np.float64, order="F")
    H = np.eye(n, dim, dtype=np.float64, order="F")
    q = np.array([-1.0, 0.0, 0.0], dtype=np.float64)
    b = np.zeros(n, dtype=np.float64)
    mu = np.array([0.3], dtype=np.float64)

    problem = sn.GlobalFrictionContactProblem(3, nc, M, H, q, mu, b)

    reaction = np.zeros(dim, dtype=np.float64)
    velocity = np.zeros(dim, dtype=np.float64)
    global_velocity = np.zeros(n, dtype=np.float64)

    options = sn.SolverOptions(sn.solver_ids.SICONOS_GLOBAL_FRICTION_3D_NSN_AC)
    options.iparam[
        sn.params.SICONOS_FRICTION_3D_NSN_IPARAM_enum.SICONOS_FRICTION_3D_NSN_FORMULATION
    ] = sn.params.SICONOS_FRICTION_3D_NSN_FORMULATION_enum.SICONOS_FRICTION_3D_NSN_FORMULATION_ALARTCURNIER_STD
    options.dparam[
        sn.params.SICONOS_FRICTION_3D_NSN_DPARAM_enum.SICONOS_FRICTION_3D_NSN_RHO
    ] = 1.0
    options.iparam[sn.params.SICONOS_IPARAM_enum.SICONOS_IPARAM_MAX_ITER] = 100
    options.dparam[sn.params.SICONOS_DPARAM_enum.SICONOS_DPARAM_TOL] = 1e-4

    # Solve with constant rho
    info = problem.solve(reaction, velocity, global_velocity, options)
    assert info == 0
    assert np.isclose(reaction[0], 1.0)

    # Common error (gfc3d_compute_error, default options of GFC3D_NSN_AC)
    assert problem.compute_error(reaction, velocity, global_velocity, 1e-4) <= 1e-4
    assert problem.compute_error(0 * reaction, velocity, global_velocity, 1e-4) > 1e-1
    with pytest.raises(RuntimeError):
        problem.compute_error(reaction, velocity, np.zeros(n + 1), 1e-4)

    # The same problem in local form (M v = q + H r: W = H^T M^-1 H = I, q_local = H^T M^-1 q)
    local = sn.FrictionContactProblem(3, nc, np.eye(dim, order="F"), q.copy(), mu)
    r_local, u_local = np.zeros(dim), np.zeros(dim)
    local_options = sn.SolverOptions(sn.solver_ids.SICONOS_FRICTION_3D_NSGS)
    local_options.dparam[sn.params.SICONOS_DPARAM_enum.SICONOS_DPARAM_TOL] = 1e-10
    assert local.solve(r_local, u_local, local_options) == 0
    assert np.allclose(r_local, reaction)
    assert local.compute_error(r_local, u_local, 1e-10) <= 1e-10
    assert local.compute_error(np.zeros(dim), np.zeros(dim), 1e-10) > 1e-1

    # Global and reduced errors of the same point coincide when M v = q + H r and
    # u = H^T v + b (same natural maps, reference |W r| + |q_W|, and rho for a diagonal M, where
    # the approximation H_i^T diag(M)^-1 H_i of the global rho is exact), here on two coupled
    # contacts, one lightly loaded
    rng = np.random.default_rng(0)
    n2, nc2 = 6, 2
    M2 = np.asfortranarray(np.diag(rng.uniform(1.0, 10.0, n2)))
    H2 = np.asfortranarray(rng.standard_normal((n2, 3 * nc2)))
    q2, b2, mu2 = (
        rng.standard_normal(n2),
        rng.standard_normal(3 * nc2),
        np.array([0.3, 0.5]),
    )
    r2 = np.array([1.0, 0.2, -0.1, 1e-6, 1e-7, 0.0])
    v2 = np.linalg.solve(M2, q2 + H2 @ r2)
    u2 = H2.T @ v2 + b2
    W2 = H2.T @ np.linalg.solve(M2, H2)
    qW2 = H2.T @ np.linalg.solve(M2, q2) + b2
    e_global = sn.GlobalFrictionContactProblem(
        3, nc2, M2, H2, q2, mu2, b2
    ).compute_error(r2, u2.copy(), v2, 1.0)
    e_reduced = sn.FrictionContactProblem(
        3, nc2, np.asfortranarray(W2), qW2, mu2
    ).compute_error(r2, u2.copy(), 1.0)
    assert e_reduced > 1e-3
    assert np.isclose(e_global, e_reduced, rtol=1e-10)

    # Solve with user-provided rho
    reaction[:] = 0.0
    velocity[:] = 0.0
    global_velocity[:] = 0.0
    rho = np.array([0.5, 0.5, 0.5], dtype=np.float64)
    info = problem.solve(reaction, velocity, global_velocity, options, rho=rho)
    assert info == 0
    assert np.isclose(reaction[0], 1.0)

    # Wrong size must raise
    with pytest.raises(RuntimeError):
        problem.solve(
            reaction, velocity, global_velocity, options, rho=np.ones(dim + 1)
        )


def test_gfc_rho_from_diagonal_enums():
    p = sn.params
    assert (
        int(
            p.SICONOS_FRICTION_2D_NSN_WARM_START_enum.SICONOS_FRICTION_2D_NSN_WARM_START_AUTO
        )
        == 2
    )
    assert (
        int(
            p.SICONOS_FRICTION_2D_NSN_WARM_START_enum.SICONOS_FRICTION_2D_NSN_WARM_START_RHO_FROM_DIAGONAL
        )
        == 3
    )
    assert (
        int(
            p.SICONOS_FRICTION_3D_NSN_WARM_START_enum.SICONOS_FRICTION_3D_NSN_WARM_START_RHO_FROM_DIAGONAL
        )
        == 3
    )
    assert (
        int(p.SICONOS_FRICTION_2D_NSN_IPARAM_enum.SICONOS_FRICTION_2D_NSN_FORMULATION)
        == 23
    )


@pytest.mark.parametrize("dim", [2, 3])
def test_gfc_compute_rho_from_diagonal_approximation(dim):
    nc = 2
    m = dim * nc
    n = m
    # Non-diagonal M: only its diagonal enters the approximation.
    M = np.diag(np.arange(2.0, 2.0 + n)).astype(np.float64, order="F")
    M[0, 1] = M[1, 0] = 0.1
    H = np.eye(n, m, dtype=np.float64, order="F")
    q = np.zeros(n, dtype=np.float64)
    mu = np.full(nc, 0.3, dtype=np.float64)
    problem = sn.GlobalFrictionContactProblem(dim, nc, M, H, q, mu)

    rho = problem.compute_rho_from_diagonal_approximation()
    assert rho.shape == (m,)
    assert np.all(rho > 0.0)
    if dim == 2:
        # W_diag = H^T D^{-1} H = D^{-1}, so rho = 1 / W_diag = diag(M).
        assert np.allclose(rho, np.diag(M))


def test_gfc2d_nsn_rho_from_diagonal_solve():
    nc = 1
    n = m = 2
    M = np.diag([2.0, 4.0]).astype(np.float64, order="F")
    H = np.eye(n, m, dtype=np.float64, order="F")
    q = np.array([-1.0, 0.0], dtype=np.float64)
    b = np.zeros(m, dtype=np.float64)
    mu = np.array([0.3], dtype=np.float64)
    problem = sn.GlobalFrictionContactProblem(2, nc, M, H, q, mu, b)

    assert np.allclose(problem.compute_rho_from_diagonal_approximation(), [2.0, 4.0])

    p = sn.params
    options = sn.SolverOptions(sn.solver_ids.SICONOS_GLOBAL_FRICTION_2D_NSN_AC)
    options.iparam[p.SICONOS_IPARAM_enum.SICONOS_IPARAM_MAX_ITER] = 100
    options.dparam[p.SICONOS_DPARAM_enum.SICONOS_DPARAM_TOL] = 1e-10
    options.iparam[
        p.SICONOS_FRICTION_2D_NSN_IPARAM_enum.SICONOS_FRICTION_2D_NSN_WARM_START_STRATEGY
    ] = p.SICONOS_FRICTION_2D_NSN_WARM_START_enum.SICONOS_FRICTION_2D_NSN_WARM_START_RHO_FROM_DIAGONAL

    reaction = np.zeros(m, dtype=np.float64)
    velocity = np.zeros(m, dtype=np.float64)
    global_velocity = np.zeros(n, dtype=np.float64)
    info = problem.solve(reaction, velocity, global_velocity, options)
    assert info == 0
    assert np.allclose(reaction, [1.0, 0.0], atol=1e-8)
    assert np.allclose(velocity, [0.0, 0.0], atol=1e-8)
    assert problem.compute_error(reaction, velocity, global_velocity, 1e-10) <= 1e-10


# ---------------------------------------------------------------------------------------
# Global problem read from a data file, rebuilt with M and H in several formats
# (connection between scipy / numpy and NumericsMatrix)
# ---------------------------------------------------------------------------------------

GFC3D_DATA_FILE = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "data", "GFC3D_TwoRods1.dat"
)


def _to_dense(A):
    return A.toarray() if sp.issparse(A) else np.asarray(A)


def _csr_unsorted(A):
    """CSR with the column indices of each row in decreasing order"""
    A = sp.csr_matrix(A)
    for i in range(A.shape[0]):
        s, e = A.indptr[i], A.indptr[i + 1]
        A.indices[s:e] = A.indices[s:e][::-1].copy()
        A.data[s:e] = A.data[s:e][::-1].copy()
    A.has_sorted_indices = False
    return A


def _csr_duplicates(A):
    """CSR where each entry is stored twice, as two halves (summed by scipy)"""
    C = sp.coo_matrix(A)
    rows = np.concatenate([C.row, C.row])
    cols = np.concatenate([C.col, C.col])
    vals = np.concatenate([0.5 * C.data, 0.5 * C.data])
    # (csr_matrix((data, (i, j))) would sum the duplicates: built from the raw arrays)
    order = np.lexsort((cols, rows))
    indptr = np.concatenate([[0], np.cumsum(np.bincount(rows, minlength=A.shape[0]))])
    D = sp.csr_matrix((vals[order], cols[order], indptr), shape=A.shape)
    D.has_canonical_format = False
    return D


def _csr_int64(A):
    A = sp.csr_matrix(A)
    A.indices = A.indices.astype(np.int64)
    A.indptr = A.indptr.astype(np.int64)
    return A


MATRIX_FORMATS = {
    "csc": sp.csc_matrix,
    "csr": sp.csr_matrix,
    "coo": sp.coo_matrix,
    "bsr": sp.bsr_matrix,
    "csr_array": sp.csr_array,
    "csr_unsorted": _csr_unsorted,
    "csr_duplicates": _csr_duplicates,
    "csr_int64": _csr_int64,
    "dense": lambda A: np.ascontiguousarray(_to_dense(A)),
    "dense_fortran": lambda A: np.asfortranarray(_to_dense(A)),
}


def _solve_gfc3d(problem, n, m):
    options = sn.SolverOptions(sn.solver_ids.SICONOS_GLOBAL_FRICTION_3D_NSN_AC)
    options.dparam[sn.params.SICONOS_DPARAM_TOL] = 1e-12
    r, u, v = np.zeros(m), np.zeros(m), np.zeros(n)
    info = problem.solve(r, u, v, options)
    return info, r, u, v


@pytest.fixture(scope="module")
def gfc3d_from_file():
    """M, H (dense), q, mu, b of the data file and the solution of its problem"""
    problem = sn.GlobalFrictionContactProblem.from_file(GFC3D_DATA_FILE)
    M, H = _to_dense(problem.M()), _to_dense(problem.H())
    n, m = H.shape
    data = {
        "M": M,
        "H": H,
        "q": np.array(problem.q()),
        "mu": np.array(problem.mu()),
        "b": np.array(problem.b()),
        "nc": m // 3,
    }
    info, r, u, v = _solve_gfc3d(problem, n, m)
    assert info == 0
    assert np.linalg.norm(r) > 0.0
    data.update(r=r, u=u, v=v)
    return data


def _check_gfc3d_solution(data, r, u, v):
    """(r, u, v) is the solution of the file's problem, checked with numpy"""
    M, H, q, b = data["M"], data["H"], data["q"], data["b"]
    scale = np.linalg.norm(q) + np.linalg.norm(H @ data["r"])
    assert np.linalg.norm(M @ v - H @ r - q) <= 1e-10 * scale
    assert np.linalg.norm(u - H.T @ v - b) <= 1e-10 * (np.linalg.norm(u) + 1e-300)
    np.testing.assert_allclose(
        r, data["r"], rtol=0, atol=1e-8 * np.linalg.norm(data["r"])
    )
    np.testing.assert_allclose(
        v, data["v"], rtol=0, atol=1e-8 * np.linalg.norm(data["v"])
    )


@pytest.mark.parametrize("fmt", MATRIX_FORMATS)
def test_gfc3d_from_file_matrix_formats(fmt, gfc3d_from_file):
    """The problem of the data file, with M and H given in one format: the problem stores
    exactly these matrices (a CSR H was read as the CSC of its transpose, with a wrong
    pattern), its solution is the one of the dense problem, and the matrices passed are not
    modified."""
    data = gfc3d_from_file
    M_in, H_in = MATRIX_FORMATS[fmt](data["M"]), MATRIX_FORMATS[fmt](data["H"])
    M_copy, H_copy = (A.copy() for A in (M_in, H_in))
    problem = sn.GlobalFrictionContactProblem(
        dimension=3,
        number_of_contacts=data["nc"],
        M=M_in,
        H=H_in,
        q=data["q"],
        mu=data["mu"],
        b=data["b"],
    )
    np.testing.assert_array_equal(_to_dense(problem.M()), data["M"])
    np.testing.assert_array_equal(_to_dense(problem.H()), data["H"])
    info, r, u, v = _solve_gfc3d(problem, *data["H"].shape)
    assert info == 0
    _check_gfc3d_solution(data, r, u, v)
    for A_in, A_copy in ((M_in, M_copy), (H_in, H_copy)):
        if sp.issparse(A_in) and A_in.format in ("csr", "csc", "bsr"):
            np.testing.assert_array_equal(A_in.indices, A_copy.indices)
            np.testing.assert_array_equal(A_in.indptr, A_copy.indptr)
            np.testing.assert_array_equal(A_in.data, A_copy.data)
        else:
            np.testing.assert_array_equal(_to_dense(A_in), _to_dense(A_copy))


def test_gfc3d_nonsymmetric_sparse_roundtrip():
    """A nonsymmetric M and a rectangular H given in CSR or COO are stored as they are (not
    transposed), and a canonical CSC matrix is shared without copy."""
    rng = np.random.default_rng(1)
    n, nc = 7, 2
    M = sp.random(n, n, density=0.5, format="csr", random_state=rng) + 10.0 * sp.eye(n)
    H = sp.random(n, 3 * nc, density=0.5, format="csr", random_state=rng)
    q, mu = np.ones(n), 0.3 * np.ones(nc)
    for fmt in ("csr", "coo"):
        problem = sn.GlobalFrictionContactProblem(
            3, nc, M.asformat(fmt), H.asformat(fmt), q, mu
        )
        np.testing.assert_array_equal(_to_dense(problem.M()), M.toarray())
        np.testing.assert_array_equal(_to_dense(problem.H()), H.toarray())
    M_csc = sp.csc_matrix(M)
    problem = sn.GlobalFrictionContactProblem(3, nc, M_csc, sp.csc_matrix(H), q, mu)
    assert np.shares_memory(M_csc.data, problem.M().data)


def test_gfc3d_from_file_vectors(gfc3d_from_file):
    """q, mu, b given as strided views, float32 arrays or lists are read as their values (the
    C structures read them through their data pointer, without strides)."""
    data = gfc3d_from_file
    q2 = np.zeros(2 * data["q"].size)
    q2[::2] = data["q"]
    problem = sn.GlobalFrictionContactProblem(
        dimension=3,
        number_of_contacts=data["nc"],
        M=sp.csr_matrix(data["M"]),
        H=sp.csr_matrix(data["H"]),
        q=q2[::2],
        mu=data["mu"].astype(np.float32),
        b=list(data["b"]),
    )
    np.testing.assert_array_equal(problem.q(), data["q"])
    info, r, u, v = _solve_gfc3d(problem, *data["H"].shape)
    assert info == 0
    _check_gfc3d_solution(data, r, u, v)


def test_gfc3d_invalid_arguments(gfc3d_from_file):
    """Wrong shapes, types and output arrays raise an error (they were accepted: asserts only,
    removed in release builds; output arrays converted to temporary copies or written past
    their end)."""
    data = gfc3d_from_file
    M, H, q, mu, b, nc = (data[k] for k in ("M", "H", "q", "mu", "b", "nc"))
    n, m = H.shape
    bad_builds = (
        {"H": sp.csr_matrix(H.T)},  # transposed H
        {"H": H[:-1]},  # rows of H != size of M
        {"M": M[:, :-1]},  # M not square
        {"q": q[:-1]},
        {"mu": mu[:-1]},
        {"b": b[:-1]},
        {"M": M.tolist()},  # not a numpy array nor a scipy matrix
    )
    for bad in bad_builds:
        args = {
            "dimension": 3,
            "number_of_contacts": nc,
            "M": M,
            "H": H,
            "q": q,
            "mu": mu,
            "b": b,
        }
        args.update(bad)
        with pytest.raises(RuntimeError):
            sn.GlobalFrictionContactProblem(**args)

    problem = sn.GlobalFrictionContactProblem(3, nc, M, H, q, mu, b)
    options = sn.SolverOptions(sn.solver_ids.SICONOS_GLOBAL_FRICTION_3D_NSN_AC)
    bad_outputs = (
        (
            np.zeros(m, dtype=np.float32),
            np.zeros(m),
            np.zeros(n),
        ),  # results would be lost
        (np.zeros(m - 1), np.zeros(m), np.zeros(n)),  # too short
        (np.zeros(m), np.zeros(m), np.zeros(2 * n)[::2]),  # not contiguous
    )
    for r, u, v in bad_outputs:
        with pytest.raises(RuntimeError):
            problem.solve(r, u, v, options)
