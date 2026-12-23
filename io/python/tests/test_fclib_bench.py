# SPDX-FileCopyrightText: INRIA
#
# SPDX-License-Identifier: Apache-2.0
#
# Siconos is a program dedicated to modeling, simulation and control
# of non smooth dynamical systems.

"""siconos.io.fclib_bench: FCLIB reading, runs in worker processes, resume, profiles."""

import math

import h5py
import numpy as np
import pytest
import scipy.sparse as sp

fb = pytest.importorskip("siconos.io.fclib_bench")


def write_matrix(group, A, fmt):
    """FCLIB matrix: triplet (nz >= 0), CSC (nz = -1) or CSR (nz = -2)."""
    m, n = A.shape
    if fmt == "triplet":
        C = sp.coo_matrix(A)
        i, p, x, nz = C.row, C.col, C.data, C.nnz
    elif fmt == "csc":
        C = sp.csc_matrix(A)
        i, p, x, nz = C.indices, C.indptr, C.data, -1
    else:
        C = sp.csr_matrix(A)
        i, p, x, nz = C.indices, C.indptr, C.data, -2
    for key, val in (("m", m), ("n", n), ("nz", nz), ("nzmax", len(x))):
        group[key] = np.array([val], dtype=np.int32)
    group["i"] = np.asarray(i, dtype=np.int32)
    group["p"] = np.asarray(p, dtype=np.int32)
    group["x"] = np.asarray(x, dtype=np.float64)


def global_problem(path, nc, seed, mfmt="triplet", hfmt="csc"):
    """A body per contact (M = diag), pushed against the plane: M v = f + H r."""
    rng = np.random.default_rng(seed)
    n = 3 * nc
    M = np.diag(rng.uniform(1.0, 3.0, n))
    H = np.eye(n)
    f = rng.uniform(-1.0, 1.0, n)
    f[0::3] = -rng.uniform(0.5, 2.0, nc)  # normal load towards the plane
    with h5py.File(path, "w") as h5:
        g = h5.create_group("fclib_global")
        g["spacedim"] = np.array([3], dtype=np.int32)
        write_matrix(g.create_group("M"), M, mfmt)
        write_matrix(g.create_group("H"), H, hfmt)
        v = g.create_group("vectors")
        v["f"], v["w"], v["mu"] = f, np.zeros(n), np.full(nc, 0.5)
        info = g.create_group("info")
        info["title"] = "test"


def local_problem(path, nc, seed):
    rng = np.random.default_rng(seed)
    n = 3 * nc
    W = np.diag(rng.uniform(1.0, 3.0, n))
    q = rng.uniform(-1.0, 1.0, n)
    q[0::3] = -rng.uniform(0.5, 2.0, nc)
    with h5py.File(path, "w") as h5:
        g = h5.create_group("fclib_local")
        g["spacedim"] = np.array([3], dtype=np.int32)
        write_matrix(g.create_group("W"), W, "csr")
        v = g.create_group("vectors")
        v["q"], v["mu"] = q, np.full(nc, 0.5)


@pytest.fixture
def library(tmp_path):
    root = tmp_path / "lib"
    (root / "Global" / "A").mkdir(parents=True)
    (root / "Local" / "B").mkdir(parents=True)
    for k, (nc, mfmt, hfmt) in enumerate(
        [(1, "triplet", "csc"), (3, "csc", "csr"), (5, "csr", "triplet")]
    ):
        global_problem(root / "Global" / "A" / f"A-{k}.hdf5", nc, k, mfmt, hfmt)
    for k in range(2):
        local_problem(root / "Local" / "B" / f"B-{k}.hdf5", 2 + k, 10 + k)
    return root


def test_read_problem(library):
    path = str(library / "Global" / "A" / "A-1.hdf5")
    info, problem, guess, solution = fb.read_problem(path)
    assert info["kind"] == "global" and info["dim"] == 3
    assert info["nc"] == 3 and info["n"] == 9 and info["nnz"] == 18
    assert guess is None and solution is None
    assert problem.numberOfContacts == 3
    info, problem, _, _ = fb.read_problem(str(library / "Local" / "B" / "B-1.hdf5"))
    assert info["kind"] == "local" and info["nc"] == 3
    # the data read once gives a new problem per run (as in the workers): same records
    info, data, _, _ = fb.read_problem_data(path)
    spec = fb.load_specs(["GFC3D_NSGS_WR"])[0]
    first = fb.solve_problem(fb.build_problem(info, data), info, spec, 1e-8)
    problem = fb.build_problem(info, data)
    assert problem is not fb.build_problem(info, data)
    second = fb.solve_problem(problem, info, spec, 1e-8)
    for key in ("status", "error", "iterations"):
        assert first[key] == second[key]


def test_specs(tmp_path):
    specs = fb.load_specs(
        ["GFC3D_NSGS", {"solver": "FC3D_NSGS", "label": "nsgs", "iparam": {"0": 50}}]
    )
    assert [s["kind"] for s in specs] == ["global", "local"]
    assert specs[1]["label"] == "nsgs"
    options = fb.make_options(specs[1], 1e-6)
    assert options.iparam[0] == 50
    # no global maximum of iterations: each solver keeps its own default
    sn = pytest.importorskip("siconos.numerics")
    for spec in fb.load_specs(presets=["gfc3d"]):
        assert (
            fb.make_options(spec, 1e-6).iparam[0]
            == sn.SolverOptions(spec["id"]).iparam[0]
        )
    (more,) = fb.load_specs(
        [
            {
                "solver": "GFC3D_NSGS",
                "label": "NSGS_5000",
                "iparam": {"SICONOS_IPARAM_MAX_ITER": 5000},
            }
        ]
    )
    assert fb.make_options(more, 1e-6).iparam[0] == 5000
    # the same solver twice is run once
    assert len(fb.load_specs(["GFC3D_NSGS", "GFC3D_NSGS"])) == 1
    with pytest.raises(ValueError):
        fb.solver_id("NOT_A_SOLVER")

    # a solver with other options is another solver, with its own label
    with pytest.raises(ValueError):
        fb.load_specs([{"solver": "GFC3D_NSGS", "iparam": {"0": 50}}])
    with pytest.raises(ValueError):
        fb.load_specs(
            [{"solver": "GFC3D_NSGS", "label": "GFC3D_NSGS", "iparam": {"0": 5}}]
        )
    with pytest.raises(ValueError):  # the name of another solver
        fb.load_specs(
            [{"solver": "GFC3D_NSGS", "label": "GFC3D_ADMM", "iparam": {"0": 5}}]
        )
    with pytest.raises(ValueError):  # two different solvers with one label
        fb.load_specs(
            [
                {"solver": "GFC3D_NSGS", "label": "A", "iparam": {"0": 5}},
                {"solver": "GFC3D_NSGS", "label": "A", "iparam": {"0": 6}},
            ]
        )

    # built-in variants, by name; parameters by index or by name give the same definition
    (regul,) = fb.load_specs(["GFC3D_NSN_AC_REGUL"])
    assert regul["name"] == "GFC3D_NSN_AC" and regul["label"] == "GFC3D_NSN_AC_REGUL"
    assert fb.make_options(regul, 1e-8).iparam[22] == 1
    by_index = fb.normalize_spec(
        {
            "solver": "GFC3D_NSN_AC",
            "label": "x",
            "iparam": {"22": 1},
            "dparam": {"4": 1e-6},
        }
    )
    assert by_index["definition"] == regul["definition"]

    # variants of a JSON file can be named on the command line
    path = tmp_path / "specs.json"
    path.write_text(
        '[{"solver": "GFC3D_NSGS", "label": "NSGS_50", "iparam": {"0": 50}}]'
    )
    specs = fb.load_specs(["NSGS_50", "GFC3D_ADMM_RB"], [str(path)])
    assert [s["label"] for s in specs] == ["NSGS_50", "GFC3D_ADMM_RB"]


def test_run_resume_profile(library, tmp_path):
    out = str(tmp_path / "bench.h5")
    specs = fb.load_specs(["GFC3D_NSN_AC", "GFC3D_NSGS", "FC3D_NSGS"])
    classes = ["Global/A", "Local/B"]
    logs = []
    count = fb.run_benchmark(
        out, str(library), classes, specs, tol=1e-8, timeout=60, jobs=2, log=logs.append
    )
    # global solvers on the 3 global problems, the local one on the 2 local problems
    assert count == 3 * 2 + 2
    settings, solvers, problems, records = fb.load_results(out)
    assert settings["tol"] == 1e-8
    assert set(solvers) == {"GFC3D_NSN_AC", "GFC3D_NSGS", "FC3D_NSGS"}
    assert len(problems) == 5 and len(records) == 8
    for rec in records.values():
        assert rec["status"] == "solved", rec
        assert rec["error"] <= 1e-8 and rec["time"] >= 0

    # resume: nothing to rerun; other settings are refused
    assert (
        fb.run_benchmark(out, str(library), classes, specs, tol=1e-8, timeout=60) == 0
    )
    with pytest.raises(ValueError):
        fb.run_benchmark(out, str(library), classes, specs, tol=1e-6, timeout=60)

    # a label is one solver: other options under the same label are refused (or force)
    variant = [{"solver": "GFC3D_NSGS", "label": "NSGS_V", "iparam": {"0": 500}}]
    other = [{"solver": "GFC3D_NSGS", "label": "NSGS_V", "iparam": {"0": 400}}]
    run = {"tol": 1e-8, "timeout": 60, "log": lambda *a: None}
    assert (
        fb.run_benchmark(out, str(library), ["Global/A"], fb.load_specs(variant), **run)
        == 3
    )
    with pytest.raises(ValueError):
        fb.run_benchmark(out, str(library), ["Global/A"], fb.load_specs(other), **run)
    assert (
        fb.run_benchmark(
            out, str(library), ["Global/A"], fb.load_specs(other), force=True, **run
        )
        == 3
    )
    # a run stopped by the maximum number of iterations: failed, marked by at_max_iter
    # (summary column, list --status maxiter), also for the records of files written
    # before max_iter was stored per run (the maximum stored with the solver)
    one = [{"solver": "GFC3D_ADMM", "label": "ADMM_1", "iparam": {"0": 1}}]
    assert (
        fb.run_benchmark(out, str(library), ["Global/A"], fb.load_specs(one), **run)
        == 3
    )
    import h5py

    for old in (False, True):
        if old:
            with h5py.File(out, "r+") as h5:
                h5["results/ADMM_1"].visititems(
                    lambda name, obj: (
                        obj.attrs.__delitem__("max_iter")
                        if "max_iter" in obj.attrs
                        else None
                    )
                )
        _, _, problems_1, records_1 = fb.load_results(out)
        one_runs = [r for (lbl, _), r in records_1.items() if lbl == "ADMM_1"]
        assert [r["status"] for r in one_runs] == ["failed"] * 3, one_runs
        assert all(fb.at_max_iter(r) for r in one_runs)
        lines = fb.list_runs(problems_1, records_1, statuses=["maxiter"])
        assert len(lines) == 1 + 3 and all("1*" in ln for ln in lines[1:])
        keys_1, _ = fb.select(problems_1, records_1, ["Global/A"], ["ADMM_1"])
        assert fb.summary(records_1, keys_1, ["ADMM_1"])[1].split()[3:5] == ["3", "3"]
    _, solvers, problems, records = fb.load_results(out)
    assert '"0": 400' in solvers["NSGS_V"]["definition"]

    keys, labels = fb.select(
        problems, records, ["Global/A"], ["GFC3D_NSGS", "GFC3D_NSN_AC"]
    )
    assert len(keys) == 3 and labels == ["GFC3D_NSGS", "GFC3D_NSN_AC"]
    tau, rho = fb.performance_profile(
        fb.measure_table(records, keys, labels, "iterations")
    )
    assert np.all(rho[:, -1] == 1.0)
    lines = fb.summary(records, keys, labels)
    assert len(lines) == 3
    # list: one line per run (header + 8 + 3 NSGS_V runs), filters
    lines = fb.list_runs(problems, records)
    assert len(lines) == 1 + len(records)
    lines = fb.list_runs(problems, records, ["Local/B"])
    assert len(lines) == 1 + 2 and all("FC3D_NSGS" in ln for ln in lines[1:])
    lines = fb.list_runs(
        problems, records, labels=["GFC3D_NSN_AC"], statuses=["solved"]
    )
    assert len(lines) == 1 + 3
    assert len(fb.list_runs(problems, records, statuses=["timeout"])) == 1
    fb.main(["list", out, "--class", "Global/A", "--status", "solved"])
    pytest.importorskip("matplotlib")
    fb.plot_profile(tau, rho, labels, str(tmp_path / "profile.png"), title="test")
    fb.plot_profile(
        tau,
        rho,
        labels,
        str(tmp_path / "profile_cb.png"),
        title="test",
        colorblind=True,
    )
    assert (tmp_path / "profile_cb.png").stat().st_size > 0
    assert (tmp_path / "profile.png").stat().st_size > 0


def test_analyze_correlate(library, tmp_path):
    """analyze (existence, structure) of the global problems, resumed; correlate a run."""
    out = str(tmp_path / "analysis.h5")
    logs = []
    fb.analyze(out, str(library), ["Global/A"], log=logs.append)
    assert len(logs) == 3
    recs = fb.load_analysis(out)
    assert len(recs) == 3
    for rec in recs.values():
        # one body per contact, H = I: every contact separates (v = e_z per body)
        assert rec["error"] == "" and rec["status"] == "strictly_feasible", rec
        assert (
            0 < rec["eta_rel_lower"] <= rec["eta_rel_upper"] <= 1.0 + 1e-6
        )  # sigma: 1e-8
        assert rec["redundancy"] == 0 and rec["redundancy_N"] == 0
        assert rec["support_fraction"] == 1.0 and rec["M_asymmetry"] == 0.0
    logs.clear()
    fb.analyze(out, str(library), ["Global/A"], log=logs.append)  # resumed
    assert not logs
    bench = str(tmp_path / "bench.h5")
    fb.run_benchmark(
        bench,
        str(library),
        ["Global/A"],
        fb.load_specs(["GFC3D_NSN_AC"]),
        tol=1e-8,
        timeout=60,
        log=lambda *a: None,
    )
    lines = fb.correlate(recs, bench)
    assert any(">= 1e-02" in line and "100%" in line for line in lines), lines


def test_timeout(library, tmp_path):
    """A run longer than the limit is stopped and recorded; the benchmark goes on."""
    out = str(tmp_path / "timeout.h5")
    specs = fb.load_specs(
        [{"solver": "GFC3D_NSGS", "label": "NSGS_FOREVER", "iparam": {"0": 10**9}}]
    )
    count = fb.run_benchmark(
        out,
        str(library),
        ["Global/A"],
        specs,
        tol=1e-300,  # never reached: NSGS sweeps until it is stopped
        timeout=0.5,
        log=lambda *a: None,
    )
    assert count == 3
    _, _, _, records = fb.load_results(out)
    assert {r["status"] for r in records.values()} == {"timeout"}


def test_performance_profile():
    inf = math.inf
    t = np.array([[1.0, 2.0], [2.0, 1.0], [1.0, inf], [inf, inf], [3.0, 3.0]])
    tau, rho = fb.performance_profile(t)
    assert np.allclose(tau, [1.0, 2.0])
    # ratios: solver 0 [1, 2, 1, inf, 1], solver 1 [2, 1, inf, inf, 1]
    assert np.allclose(rho[0], [3 / 5, 4 / 5])
    assert np.allclose(rho[1], [2 / 5, 3 / 5])
