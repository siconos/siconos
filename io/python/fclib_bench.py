# SPDX-FileCopyrightText: INRIA
#
# SPDX-License-Identifier: Apache-2.0
#
# Siconos is a program dedicated to modeling, simulation and control
# of non smooth dynamical systems.

"""Benchmark of the friction-contact solvers of siconos.numerics on FCLIB problems.

Runs s solvers on the problems of p classes (directories of an FCLIB library), stores one
record per (solver, problem) in an HDF5 file, and draws Dolan-More performance profiles.

- Problems: FCLIB global (``fclib_global``: M, H, f, w, mu) and local (``fclib_local``: W, q,
  mu) files, read with h5py; a global solver only runs on global problems of its dimension,
  a local solver on local ones.
- Runs: each run is made in a worker process (spawn), with a time limit; a worker that
  exceeds it or crashes is replaced, and the benchmark goes on. The BLAS run on one thread.
- Solved: after each run the error is recomputed by the same function for every solver
  (``compute_error`` of the problem, with the default options of GFC3D_NSN_AC, FC3D_NSN_AC
  ...); a run is solved when this error is <= the tolerance.
- Profiles: r_ps = t_ps / min_s t_ps, infinite when s did not solve p;
  rho_s(tau) = #{p : r_ps <= tau} / n_p (Dolan, More, Math. Program. 91, 2002).

- Analysis (``analyze``, ``correlate``): existence condition of each global 3D problem
  (gfc3d_check_existence: margin, self-stress certificate), structure and scaling measures,
  and the solved runs of a benchmark against them.

See docs/devel/FCLIB_BENCHMARK.md.
"""

import datetime
import itertools
import json
import math
import multiprocessing
import os
import socket
import sys
import time
import traceback

import numpy as np

STATUSES = ("solved", "failed", "timeout", "crash", "error")
# diagnostic of the failed runs, not a status: the maximum number of iterations of the
# solver was reached (column of summary, filter list --status maxiter)
MAXITER = "maxiter"

# ---------------------------------------------------------------------------------------
# Solvers
# ---------------------------------------------------------------------------------------

PRESETS = {
    "gfc3d": [
        {"solver": "GFC3D_NSN_AC"},
        {"solver": "GFC3D_NSN_AC_WR"},
        {"solver": "GFC3D_NSGS_WR"},
        {"solver": "GFC3D_NSGS"},
        {"solver": "GFC3D_ADMM"},
        {"solver": "GFC3D_IPM_SNM"},
        {"solver": "GFC3D_IPM_FP"},
        {"solver": "GFC3D_IPM_ANM"},
        {"solver": "GFC3D_APGD_WR"},
    ],
    "fc3d": [
        {"solver": "FC3D_NSGS"},
        {"solver": "FC3D_NSN_AC"},
        {"solver": "FC3D_ADMM"},
        {"solver": "FC3D_PROX"},
        {"solver": "FC3D_VI_FPP"},
    ],
}


# Named variants: a solver with options other than its defaults is another solver, with its
# own name (label). --solver NAME accepts these names; JSON files add more (load_specs).
VARIANTS = {
    "GFC3D_NSN_AC_REGUL": {
        "solver": "GFC3D_NSN_AC",
        "description": "regularization YES (J + 1e-6 I, every block), as the FCLIB NSN tests",
        "iparam": {
            "SICONOS_FRICTION_3D_NSN_REGULARIZATION": (
                "SICONOS_FRICTION_3D_NSN_REGULARIZATION_YES"
            )
        },
        "dparam": {"SICONOS_FRICTION_3D_NSN_REGUL": 1e-6},
    },
    "GFC3D_NSN_AC_REGNO": {
        "solver": "GFC3D_NSN_AC",
        "description": "no regularization of the Newton matrix (plain LU)",
        "iparam": {
            "SICONOS_FRICTION_3D_NSN_REGULARIZATION": (
                "SICONOS_FRICTION_3D_NSN_REGULARIZATION_NO"
            )
        },
    },
    "GFC3D_ADMM_RB": {
        "solver": "GFC3D_ADMM",
        "description": "rho by residual balancing",
        "iparam": {
            "SICONOS_FRICTION_3D_ADMM_IPARAM_RHO_STRATEGY": (
                "SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY_RESIDUAL_BALANCING"
            )
        },
    },
    "FC3D_ADMM_RB": {
        "solver": "FC3D_ADMM",
        "description": "rho by residual balancing",
        "iparam": {
            "SICONOS_FRICTION_3D_ADMM_IPARAM_RHO_STRATEGY": (
                "SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY_RESIDUAL_BALANCING"
            )
        },
    },
}


def _numerics():
    import siconos.numerics as sn

    return sn


def solver_names():
    """{solver name (e.g. GFC3D_NSN_AC): id} of the registered friction-contact solvers."""
    sn = _numerics()
    table = {}
    for key in dir(sn.solver_ids):
        if not key.startswith("SICONOS_"):
            continue
        sid = int(getattr(sn.solver_ids, key))
        name = sn.solver_options_id_to_name(sid)
        if name:
            table[name] = sid
    return table


def solver_id(solver):
    """Id of a solver given by id, by name (GFC3D_NSN_AC) or by constant name."""
    if isinstance(solver, (int, np.integer)):
        return int(solver)
    sn = _numerics()
    for key in (solver, "SICONOS_" + solver):
        if hasattr(sn.solver_ids, key):
            return int(getattr(sn.solver_ids, key))
    table = solver_names()
    if solver in table:
        return table[solver]
    raise ValueError(f"unknown solver {solver!r}")


def param_index(key):
    """Index of iparam/dparam given as an integer or a constant name of siconos.numerics."""
    if isinstance(key, (int, np.integer)):
        return int(key)
    if isinstance(key, str) and key.lstrip("-").isdigit():
        return int(key)
    sn = _numerics()
    for module in (sn.params, sn):
        if hasattr(module, key):
            return int(getattr(module, key))
    raise ValueError(f"unknown parameter {key!r}")


def param_value(value):
    """A parameter value, possibly given as a constant name of siconos.numerics."""
    if isinstance(value, str):
        return param_index(value)
    return value


def _canonical_params(params, cast):
    return {str(param_index(k)): cast(param_value(v)) for k, v in params.items()}


def definition(spec):
    """What makes a solver: its id and its options (indices and values resolved), as a
    canonical JSON string. Two specs with the same definition are the same solver."""
    d = {
        "id": spec["id"],
        "iparam": _canonical_params(spec["iparam"], int),
        "dparam": _canonical_params(spec["dparam"], float),
        "internal": [
            {
                "id": solver_id(x["solver"]) if "solver" in x else None,
                "iparam": _canonical_params(x.get("iparam", {}), int),
                "dparam": _canonical_params(x.get("dparam", {}), float),
            }
            for x in spec["internal"]
        ],
    }
    return json.dumps(d, sort_keys=True)


def normalize_spec(spec, variants=None):
    """A solver spec {label, solver, id, name, kind, dim, iparam, dparam, internal,
    description, definition}.

    spec is a solver name or id, a variant name (VARIANTS or variants), or a dict. A solver
    with options other than its defaults is another solver: it needs a label that is not the
    name of a registered solver."""
    variants = VARIANTS if variants is None else variants
    if isinstance(spec, str) and spec in variants:
        spec = dict(variants[spec], label=spec)
    elif isinstance(spec, (str, int, np.integer)):
        spec = {"solver": spec}
    spec = dict(spec)
    sid = solver_id(spec["solver"])
    name = _numerics().solver_options_id_to_name(sid)
    spec["id"] = sid
    spec["name"] = name
    spec.setdefault("iparam", {})
    spec.setdefault("dparam", {})
    spec.setdefault("internal", [])
    spec.setdefault("description", "")
    modified = bool(spec["iparam"] or spec["dparam"] or spec["internal"])
    label = str(spec.get("label", name)).replace("/", "_")
    if modified and label == name:
        raise ValueError(
            f"{name} with options other than its defaults is another solver: "
            f"give it its own label (e.g. {name}_<variant>)"
        )
    if label != name and label in solver_names():
        raise ValueError(f"label {label!r} is the name of another solver")
    spec["label"] = label
    spec["kind"] = "global" if name.startswith("G") else "local"
    spec["dim"] = 2 if "2D" in name.split("_")[0] else 3
    spec["definition"] = definition(spec)
    return spec


def load_specs(solvers=(), spec_files=(), presets=()):
    """Solver specs from names, JSON files and presets.

    A JSON file holds a list of specs (dicts with 'solver', optional 'label', 'iparam',
    'dparam', 'internal', 'description'); every spec of a file is run, and its label can also
    be given to --solver. Names in solvers and presets are solver names or variant names
    (VARIANTS, or the labels of the files)."""
    variants = dict(VARIANTS)
    from_files = []
    for path in spec_files:
        with open(path) as f:
            entries = json.load(f)
        for entry in entries:
            if "label" in entry:
                variants[entry["label"]] = {
                    k: v for k, v in entry.items() if k != "label"
                }
        from_files += entries
    specs = []
    for preset in presets:
        specs += PRESETS[preset]
    specs += from_files
    specs += list(solvers)
    specs = [normalize_spec(s, variants) for s in specs]
    unique = []
    for spec in specs:  # the same solver named twice (e.g. a file and --solver): once
        same = [u for u in unique if u["label"] == spec["label"]]
        if same and same[0]["definition"] == spec["definition"]:
            continue
        if same:
            raise ValueError(f"two different solvers are labelled {spec['label']!r}")
        unique.append(spec)
    return unique


def _apply_params(options, iparam, dparam):
    for k, v in iparam.items():
        options.iparam[param_index(k)] = int(param_value(v))
    for k, v in dparam.items():
        options.dparam[param_index(k)] = float(param_value(v))


# iparam of the scope of the natural-map error (NATURAL_MAP_ERROR_IPARAM_SCOPE in
# natural_map_error.h, same index for every solver) and its values
ERROR_SCOPE_IPARAM = 25
ERROR_SCOPES = {"contact": 0, "vector": 1}


def _set_error_scope(options, scope):
    """Scope of the error of options and of its internal solvers, recursively."""
    options.iparam[ERROR_SCOPE_IPARAM] = ERROR_SCOPES[scope]
    for k in range(options.number_of_internal_solvers):
        _set_error_scope(options.get_internal_solver(k), scope)


def make_options(spec, tol, error_scope="vector"):
    """SolverOptions of a spec: the defaults of the solver (its own maximum number of
    iterations), the tolerance of the benchmark, the scope of the error (per vector by
    default; set in the solver and its internal solvers in both cases, since the default of
    numerics is per vector for the users and per contact in the tests), then the spec overrides (a variant changes the iterations with iparam
    SICONOS_IPARAM_MAX_ITER)."""
    sn = _numerics()
    options = sn.SolverOptions(spec["id"])
    options.dparam[int(sn.params.SICONOS_DPARAM_TOL)] = tol
    _apply_params(options, spec["iparam"], spec["dparam"])
    for k, internal in enumerate(spec["internal"]):
        if "solver" in internal:
            options.update_internal(k, solver_id(internal["solver"]))
        sub = options.get_internal_solver(k)
        _apply_params(sub, internal.get("iparam", {}), internal.get("dparam", {}))
    _set_error_scope(options, error_scope)
    return options


# ---------------------------------------------------------------------------------------
# Problems
# ---------------------------------------------------------------------------------------


def _fclib_matrix(group):
    """scipy CSC matrix of an FCLIB matrix group (triplet nz >= 0, CSC nz = -1, CSR -2)."""
    import scipy.sparse as sp

    m, n, nz = int(group["m"][0]), int(group["n"][0]), int(group["nz"][0])
    i, p, x = group["i"][:], group["p"][:], group["x"][:]
    if nz >= 0:
        return sp.coo_matrix((x[:nz], (i[:nz], p[:nz])), shape=(m, n)).tocsc()
    if nz == -1:
        return sp.csc_matrix((x, i, p), shape=(m, n))
    if nz == -2:
        return sp.csr_matrix((x, i, p), shape=(m, n)).tocsc()
    raise ValueError(f"unknown FCLIB matrix format nz = {nz}")


def _nnz(group):
    nz = int(group["nz"][0])
    return nz if nz >= 0 else int(group["p"][-1])


def problem_info(path):
    """Size of an FCLIB problem, without reading its matrices."""
    import h5py

    with h5py.File(path, "r") as f:
        if "fclib_global" in f:
            g = f["fclib_global"]
            dim = int(g["spacedim"][0])
            n = int(g["M"]["m"][0])
            nc = int(g["H"]["n"][0]) // dim
            nnz = _nnz(g["M"]) + _nnz(g["H"])
            kind = "global"
        elif "fclib_local" in f:
            g = f["fclib_local"]
            dim = int(g["spacedim"][0])
            n = int(g["W"]["m"][0])
            nc = n // dim
            nnz = _nnz(g["W"])
            kind = "local"
        else:
            raise ValueError(f"{path}: neither fclib_global nor fclib_local")
        title = ""
        if "info" in g and "title" in g["info"]:
            title = g["info"]["title"][()]
            title = title.decode() if isinstance(title, bytes) else str(title)
        return {
            "kind": kind,
            "dim": dim,
            "n": n,
            "nc": nc,
            "nnz": nnz,
            "has_guess": "guesses" in f,
            "has_solution": "solution" in f,
            "title": title,
        }


def read_problem_data(path):
    """(info, data, guess or None, solution or None) of an FCLIB file, without building the
    siconos problem: data holds the matrices (scipy CSC) and vectors, for build_problem().

    guess and solution are dicts with the vectors stored in the file (v, u, r)."""
    import h5py

    info = problem_info(path)
    with h5py.File(path, "r") as f:
        if info["kind"] == "global":
            g = f["fclib_global"]
            vec = g["vectors"]
            b = vec["w"][:] if "w" in vec else np.zeros(info["dim"] * info["nc"])
            data = {
                "M": _fclib_matrix(g["M"]),
                "H": _fclib_matrix(g["H"]),
                "q": np.ascontiguousarray(vec["f"][:]),
                "mu": np.ascontiguousarray(vec["mu"][:]),
                "b": np.ascontiguousarray(b),
            }
        else:
            g = f["fclib_local"]
            vec = g["vectors"]
            data = {
                "W": _fclib_matrix(g["W"]),
                "q": np.ascontiguousarray(vec["q"][:]),
                "mu": np.ascontiguousarray(vec["mu"][:]),
            }

        def vectors(group):
            return {k: group[k][:] for k in ("v", "u", "r") if k in group}

        guess = (
            vectors(f["guesses"]["1"])
            if "guesses" in f and "1" in f["guesses"]
            else None
        )
        solution = vectors(f["solution"]) if "solution" in f else None
    return info, data, guess, solution


def build_problem(info, data):
    """A new siconos problem from read_problem_data(). The matrices and vectors are copied
    into the problem: each run of the bench gets a fresh problem, so that no state left by a
    solver in the problem (factors of M, internal data) reaches the next run."""
    sn = _numerics()
    if info["kind"] == "global":
        return sn.GlobalFrictionContactProblem(
            info["dim"],
            info["nc"],
            data["M"],
            data["H"],
            data["q"].copy(),
            data["mu"].copy(),
            data["b"].copy(),
        )
    return sn.FrictionContactProblem(
        info["dim"], info["nc"], data["W"], data["q"].copy(), data["mu"].copy()
    )


def read_problem(path):
    """(info, siconos problem, guess or None, solution or None) of an FCLIB file.

    guess and solution are dicts with the vectors stored in the file (v, u, r)."""
    info, data, guess, solution = read_problem_data(path)
    return info, build_problem(info, data), guess, solution


def discover(library, classes, pattern="*.hdf5", max_problems=None):
    """[(class, path)] of the FCLIB files of each class (a directory, relative to library),
    sorted by size; max_problems keeps an evenly spaced subsample of each class."""
    import glob

    found = []
    for cls in classes:
        cls = cls.strip("/")
        files = glob.glob(os.path.join(library, cls, pattern))
        files.sort(key=lambda p: (os.path.getsize(p), p))
        if max_problems and len(files) > max_problems:
            keep = np.unique(
                np.linspace(0, len(files) - 1, max_problems).round().astype(int)
            )
            files = [files[k] for k in keep]
        found += [(cls, p) for p in files]
    return found


def compatible(spec, info):
    return spec["kind"] == info["kind"] and spec["dim"] == info["dim"]


# ---------------------------------------------------------------------------------------
# One run (in a worker process)
# ---------------------------------------------------------------------------------------


def solve_problem(
    problem, info, spec, tol, start="zero", guess=None, error_scope="vector"
):
    """Solve with a spec; the record of the run (status, error, time ...). The error that
    decides 'solved' has the scope error_scope, as the solver's stopping test."""
    sn = _numerics()
    dim, nc = info["dim"], info["nc"]
    m = dim * nc
    r, u = np.zeros(m), np.zeros(m)
    v = np.zeros(info["n"]) if info["kind"] == "global" else None
    if start == "guess" and guess:
        r[:] = guess.get("r", r)
        u[:] = guess.get("u", u)
        if v is not None:
            v[:] = guess.get("v", v)
    options = make_options(spec, tol, error_scope)
    max_iter = int(options.iparam[int(sn.params.SICONOS_IPARAM_MAX_ITER)])
    message = ""
    solver_info = 0
    t0, c0 = time.perf_counter(), time.process_time()
    try:
        if v is not None:
            problem.solve(r, u, v, options)
        else:
            problem.solve(r, u, options)
    except RuntimeError as e:
        solver_info = 1
        message = str(e)
    elapsed, cpu = time.perf_counter() - t0, time.process_time() - c0
    iterations = int(options.iparam[int(sn.params.SICONOS_IPARAM_ITER_DONE)])
    residual = float(options.dparam[int(sn.params.SICONOS_DPARAM_RESIDU)])
    # the defaults of compute_error (options of the reference solver), with the scope (set
    # in both cases: the default scope of numerics is per vector, per block in the tests)
    reference = {
        ("global", 3): "SICONOS_GLOBAL_FRICTION_3D_NSN_AC",
        ("global", 2): "SICONOS_GLOBAL_FRICTION_2D_NSN_AC",
        ("local", 3): "SICONOS_FRICTION_3D_NSN_AC",
        ("local", 2): "SICONOS_FRICTION_2D_NSGS",
    }[("global" if v is not None else "local", dim)]
    error_options = sn.SolverOptions(int(getattr(sn.solver_ids, reference)))
    _set_error_scope(error_options, error_scope)
    try:
        if v is not None:
            error = float(problem.compute_error(r, u, v, tol, error_options))
        else:
            error = float(problem.compute_error(r, u, tol, error_options))
    except Exception as e:  # noqa: BLE001
        error = math.inf
        message += f" | compute_error: {e}"
    if not math.isfinite(error):
        error = math.inf
    status = "solved" if error <= tol else "failed"
    return {
        "status": status,
        "solver_info": solver_info,
        "error": error,
        "solver_residual": residual,
        "iterations": iterations,
        "max_iter": max_iter,
        "time": elapsed,
        "cpu_time": cpu,
        "message": message.strip(" |"),
    }


def at_max_iter(record):
    """True for a failed run whose iteration count reached the maximum of the solver (the
    counters of some solvers end at max_iter + 1): its maximum may be too small."""
    max_iter = int(record.get("max_iter", -1))
    return (
        record.get("status") == "failed"
        and max_iter > 0
        and int(record.get("iterations", -1)) >= max_iter
    )


def _worker(conn):
    """Worker loop: receive (path, spec, tol, start, error_scope), answer 'ready' once the
    problem is read, then the record.

    The data of the last file is cached (consecutive runs on one problem), the siconos problem
    is built anew for each run: a solver may leave state in the problem (e.g. factors of M
    with their flags), and the result of a run must not depend on the runs before it in the
    same worker (it did: GFC3D_APGD_WR after NSGS_WR and IPM_SNM on one problem object)."""
    sn = _numerics()
    sn.numerics_set_verbose(0)
    cache = {}
    while True:
        task = conn.recv()
        if task is None:
            return
        path, spec, tol, start, error_scope = task
        try:
            if path not in cache:
                cache.clear()
                cache[path] = read_problem_data(path)
            info, data, guess, _ = cache[path]
            problem = build_problem(info, data)
            conn.send(("ready", None))
            record = solve_problem(problem, info, spec, tol, start, guess, error_scope)
        except Exception:  # noqa: BLE001
            record = {"status": "error", "message": traceback.format_exc(limit=3)}
            cache.clear()
        conn.send(("done", record))


class _Worker:
    def __init__(self, ctx):
        self.conn, child = ctx.Pipe()
        self.process = ctx.Process(target=_worker, args=(child,), daemon=True)
        self.process.start()
        child.close()
        self.task = None
        self.started = None
        self.ready = False

    def submit(self, key, task):
        self.task = key
        self.started = time.perf_counter()
        self.ready = False
        self.conn.send(task)

    def kill(self):
        self.process.kill()
        self.process.join()
        self.conn.close()

    def stop(self):
        try:
            self.conn.send(None)
        except OSError:
            pass
        self.process.join(5)
        if self.process.is_alive():
            self.kill()


def _single_thread_env():
    for var in (
        "VECLIB_MAXIMUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "OMP_NUM_THREADS",
        "MKL_NUM_THREADS",
    ):
        os.environ.setdefault(var, "1")


# ---------------------------------------------------------------------------------------
# Benchmark (parent process: the only writer of the result file)
# ---------------------------------------------------------------------------------------


def _now():
    return (
        datetime.datetime.now(datetime.timezone.utc)
        .astimezone()
        .isoformat(timespec="seconds")
    )


def _attrs(group, record):
    for k, v in record.items():
        if v is None:
            continue
        if isinstance(v, (dict, list)):
            v = json.dumps(v)
        group.attrs[k] = v


def _result_key(label, cls, path):
    return f"results/{label}/{cls}/{os.path.basename(path)}"


def _write_header(h5, specs, problems, settings):
    import siconos

    if "settings" not in h5.attrs:
        h5.attrs["settings"] = json.dumps(settings)
    h5.attrs["siconos_version"] = str(getattr(siconos, "version", ""))
    h5.attrs["siconos_git"] = str(getattr(siconos, "git_version", ""))
    h5.attrs["host"] = socket.gethostname()
    h5.attrs["updated"] = _now()
    for spec in specs:
        g = h5.require_group(f"solvers/{spec['label']}")
        _attrs(
            g,
            {
                k: spec[k]
                for k in (
                    "solver",
                    "id",
                    "name",
                    "kind",
                    "dim",
                    "iparam",
                    "dparam",
                    "description",
                    "definition",
                )
            }
            | {
                "internal": spec["internal"],
                "max_iter": int(
                    make_options(spec, 1.0).iparam[
                        int(_numerics().params.SICONOS_IPARAM_MAX_ITER)
                    ]
                ),
            },
        )
    for cls, path, info in problems:
        g = h5.require_group(f"problems/{cls}/{os.path.basename(path)}")
        if "path" not in g.attrs:
            _attrs(g, {"path": os.path.abspath(path), "class": cls} | info)


def run_benchmark(
    output,
    library,
    classes,
    specs,
    tol=1e-8,
    timeout=600.0,
    jobs=1,
    start="zero",
    pattern="*.hdf5",
    max_problems=None,
    force=False,
    error_scope="vector",
    log=print,
):
    """Run every compatible (solver, problem) pair; records go to the HDF5 file output.

    Records already in the file are kept (resume) unless force. The settings (tol,
    timeout, start, error scope) of an existing file must be the same."""
    import h5py

    _single_thread_env()
    settings = {"tol": tol, "timeout": timeout, "start": start}
    if error_scope != "contact":  # files written before the option: per contact
        settings["error_scope"] = error_scope
    files = discover(library, classes, pattern, max_problems)
    problems = [(cls, p, problem_info(p)) for cls, p in files]
    with h5py.File(output, "a") as h5:
        if (
            "settings" in h5.attrs
            and json.loads(h5.attrs["settings"]) != settings
            and not force
        ):
            raise ValueError(
                f"{output} was run with {h5.attrs['settings']}, not {settings}: "
                "use another file or force"
            )
        if force and "settings" in h5.attrs:
            h5.attrs["settings"] = json.dumps(settings)
        for spec in specs:  # a label is one solver: its definition cannot change
            g = h5.get(f"solvers/{spec['label']}")
            if g is None or "definition" not in g.attrs:
                continue
            if g.attrs["definition"] != spec["definition"]:
                if not force:
                    raise ValueError(
                        f"{output}: solver {spec['label']!r} was run with other options "
                        f"({g.attrs['definition']}): give the new options another label, "
                        "or force (its results are removed)"
                    )
                if f"results/{spec['label']}" in h5:
                    del h5[f"results/{spec['label']}"]
        _write_header(h5, specs, problems, settings)
        done = set()
        h5.visititems(
            lambda name, obj: done.add(name) if "status" in obj.attrs else None
        )
    tasks = []
    for cls, path, info in problems:  # problem-major: a worker reads each problem once
        for spec in specs:
            if not compatible(spec, info):
                continue
            key = _result_key(spec["label"], cls, path)
            if key in done and not force:
                continue
            tasks.append((key, (path, spec, tol, start, error_scope), info))
    log(
        f"{len(problems)} problems, {len(specs)} solvers: {len(tasks)} runs "
        f"({len(done)} already done), {jobs} job(s), timeout {timeout} s"
    )
    if not tasks:
        return 0

    import siconos

    siconos_git = str(getattr(siconos, "git_version", ""))  # also stored in each record
    ctx = multiprocessing.get_context("spawn")
    workers = [_Worker(ctx) for _ in range(max(1, jobs))]
    pending = list(reversed(tasks))
    count = 0
    infos = {key: info for key, _, info in tasks}

    def store(key, record):
        nonlocal count
        count += 1
        with h5py.File(output, "a") as h5:
            g = h5.require_group(key)
            g.attrs.clear()
            _attrs(
                g,
                record | {"date": _now(), "siconos_git": siconos_git},
            )
        label = key.split("/")[1]
        name = os.path.basename(key)
        if "error" in record:
            detail = f"err {record['error']:.1e} it {record['iterations']} {record['time']:.3f} s"
        else:
            lines = (record.get("message") or "").strip().splitlines()
            detail = lines[-1] if lines else ""
        log(
            f"[{count}/{len(tasks)}] {label:20s} {name:45s} {record['status']:8s} {detail}"
        )

    try:
        while pending or any(w.task for w in workers):
            for k, w in enumerate(workers):
                if w.task is None and pending:
                    key, task, _ = pending.pop()
                    w.submit(key, task)
                if w.task is None:
                    continue
                while w.conn.poll():
                    try:
                        what, record = w.conn.recv()
                    except (EOFError, OSError):
                        break
                    if what == "ready":
                        w.ready = True
                        w.started = (
                            time.perf_counter()
                        )  # the time limit excludes reading
                    else:
                        store(w.task, record)
                        w.task = None
                        break
                if w.task is None:
                    continue
                if not w.process.is_alive():
                    store(
                        w.task,
                        {
                            "status": "crash",
                            "message": f"worker exit code {w.process.exitcode}",
                            "n": infos[w.task]["n"],
                        },
                    )
                    w.conn.close()
                    workers[k] = _Worker(ctx)
                elif w.ready and time.perf_counter() - w.started > timeout:
                    store(w.task, {"status": "timeout", "time": timeout, "message": ""})
                    w.kill()
                    workers[k] = _Worker(ctx)
            time.sleep(0.01)
    finally:
        for w in workers:
            if w.task is not None:
                w.kill()
            else:
                w.stop()
    return count


# ---------------------------------------------------------------------------------------
# Results, summary and profiles
# ---------------------------------------------------------------------------------------


def load_results(path):
    """(settings, {label: spec attrs}, {problem key: info}, {(label, problem key): record}).

    A problem key is '<class>/<file>'."""
    import h5py

    solvers, problems, records = {}, {}, {}
    with h5py.File(path, "r") as h5:
        settings = json.loads(h5.attrs.get("settings", "{}"))
        for label, g in h5.get("solvers", {}).items():
            solvers[label] = dict(g.attrs)

        def visit_problems(name, obj):
            if "path" in obj.attrs:
                problems[name] = dict(obj.attrs)

        if "problems" in h5:
            h5["problems"].visititems(visit_problems)
        for label, g in h5.get("results", {}).items():

            def visit(name, obj, label=label):
                if "status" in obj.attrs:
                    records[(label, name)] = {
                        k: (v.decode() if isinstance(v, bytes) else v)
                        for k, v in obj.attrs.items()
                    }

            g.visititems(visit)
    # runs written before max_iter was stored per run: the maximum stored with the solver
    for (label, _), rec in records.items():
        if "max_iter" not in rec and "max_iter" in solvers.get(label, {}):
            rec["max_iter"] = int(solvers[label]["max_iter"])
    return settings, solvers, problems, records


def select(problems, records, classes=None, labels=None):
    """(problem keys, labels) of the classes and solvers, restricted to the problems that
    every selected solver ran. By default, the solvers are those that ran at least one
    problem of the classes (a local solver does not run the global problems)."""
    keys = sorted(problems)
    if classes:
        classes = [c.strip("/") for c in classes]
        keys = [k for k in keys if any(k.startswith(c + "/") for c in classes)]
    selected = set(keys)
    ran = sorted({lbl for lbl, k in records if k in selected})
    labels = [lbl for lbl in labels if lbl in ran] if labels else ran
    keys = [k for k in keys if all((lbl, k) in records for lbl in labels)]
    return keys, labels


def measure_table(records, keys, labels, measure="time"):
    """Array (problems, solvers) of the measure, inf when the run is not solved."""
    floor = {"time": 1e-6, "cpu_time": 1e-6, "iterations": 1}.get(measure, 0)
    t = np.full((len(keys), len(labels)), np.inf)
    for i, k in enumerate(keys):
        for j, lbl in enumerate(labels):
            rec = records[(lbl, k)]
            if rec.get("status") == "solved":
                t[i, j] = max(float(rec[measure]), floor)
    return t


def performance_profile(t):
    """Dolan-More profile of the array t (problems, solvers), inf = not solved.

    Returns (tau, rho): tau the sorted breakpoints (>= 1), rho[j, k] the fraction of the
    problems that solver j solves within tau[k] times the best solver. Problems solved by no
    solver count as failures for all."""
    t = np.asarray(t, dtype=float)
    best = np.min(t, axis=1)
    ratio = np.full_like(t, np.inf)
    ok = np.isfinite(best)
    ratio[ok] = t[ok] / best[ok, None]
    finite = ratio[np.isfinite(ratio)]
    tau = np.unique(np.concatenate(([1.0], finite)))
    rho = np.array(
        [[np.mean(ratio[:, j] <= x) for x in tau] for j in range(t.shape[1])]
    ).reshape(t.shape[1], len(tau))
    return tau, rho


# Okabe & Ito (2008) palette, distinguishable with the common color-vision deficiencies;
# with one marker per curve the curves stay distinct in grayscale.
COLORBLIND_COLORS = (
    "#0072B2",  # blue
    "#E69F00",  # orange
    "#009E73",  # bluish green
    "#D55E00",  # vermillion
    "#CC79A7",  # reddish purple
    "#56B4E9",  # sky blue
    "#F0E442",  # yellow
    "#000000",  # black
)
COLORBLIND_MARKERS = ("o", "s", "^", "D", "v", "P", "X", "*")


def _curve_style(j, colorblind):
    """Matplotlib keywords of curve j."""
    if not colorblind:
        return {"lw": 1.6}
    return {
        "lw": 1.8,
        "color": COLORBLIND_COLORS[j % len(COLORBLIND_COLORS)],
        "marker": COLORBLIND_MARKERS[j % len(COLORBLIND_MARKERS)],
        "markersize": 4,
        "markevery": 0.1,
    }


def plot_profile(
    tau, rho, labels, output, title="", tau_max=None, xlabel=None, colorblind=False
):
    """Step plot of rho_s(tau) against log2(tau). colorblind: Okabe-Ito colors and one
    marker per solver (solid lines)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    if tau_max is None:
        tau_max = max(2.0, float(tau[-1]) * 1.2)
    x = np.log2(np.append(tau, tau_max))
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for j, lbl in enumerate(labels):
        ax.step(
            x,
            np.append(rho[j], rho[j][-1]),
            where="post",
            label=lbl,
            **_curve_style(j, colorblind),
        )
    ax.set_xlim(0, math.log2(tau_max))
    ax.set_ylim(0, 1.02)
    ax.set_xlabel(xlabel or r"$\log_2(\tau)$")
    ax.set_ylabel(r"$\rho_s(\tau)$: fraction of the problems")
    ax.grid(alpha=0.3)
    ax.legend(loc="lower right", fontsize="small")
    if title:
        ax.set_title(title, fontsize="medium")
    fig.tight_layout()
    fig.savefig(output, dpi=150)
    plt.close(fig)


def summary(records, keys, labels):
    """Lines of a text table: per solver, counts of each status, among the failed runs
    those that reached the maximum number of iterations of the solver (maxit), median time
    and iterations on the solved problems."""
    header = (
        f"{'solver':22s} {'problems':>8s} {'solved':>7s} {'failed':>7s} {'(maxit)':>7s} "
        f"{'timeout':>7s} "
        f"{'crash':>6s} {'error':>6s} {'med. time':>10s} {'med. it':>8s}"
    )
    lines = [header]
    for lbl in labels:
        recs = [records[(lbl, k)] for k in keys]
        count = {s: sum(r["status"] == s for r in recs) for s in STATUSES}
        count[MAXITER] = sum(at_max_iter(r) for r in recs)
        solved = [r for r in recs if r["status"] == "solved"]
        med_t = np.median([r["time"] for r in solved]) if solved else math.nan
        med_i = np.median([r["iterations"] for r in solved]) if solved else math.nan
        lines.append(
            f"{lbl:22s} {len(recs):8d} {count['solved']:7d} {count['failed']:7d} "
            f"{count['maxiter']:7d} {count['timeout']:7d} {count['crash']:6d} {count['error']:6d} "
            f"{med_t:10.3g} {med_i:8.3g}"
        )
    return lines


def list_runs(problems, records, classes=None, labels=None, statuses=None):
    """Lines of a text table: one per stored run (solver, problem) of the classes, solvers
    and statuses (all by default; maxiter: the failed runs that reached the maximum number
    of iterations, marked * in the column max_it), sorted by problem then solver. Unlike summary, the
    problems are not restricted to those that every solver ran."""
    if classes:
        classes = [c.strip("/") for c in classes]
    rows = []
    for (lbl, k), r in records.items():
        if classes and not any(k.startswith(c + "/") for c in classes):
            continue
        if labels and lbl not in labels:
            continue
        if statuses and not (
            r["status"] in statuses or (MAXITER in statuses and at_max_iter(r))
        ):
            continue
        rows.append((k, lbl, r))
    rows.sort(key=lambda x: (x[0], x[1]))
    width = max([len(k) for k, _, _ in rows] + [7])
    lwidth = max([len(lbl) for _, lbl, _ in rows] + [6])
    header = (
        f"{'problem':{width}s} {'nc':>6s} {'solver':{lwidth}s} {'status':8s} "
        f"{'iter':>7s} {'max_it':>8s} {'error':>9s} {'time':>9s}  message"
    )
    lines = [header]
    for k, lbl, r in rows:
        nc = problems.get(k, {}).get("nc", -1)
        it = r.get("iterations", -1)
        # maximum of the solver, * when a failed run reached it
        mx = f"{int(r.get('max_iter', -1)):7d}{'*' if at_max_iter(r) else ' '}"
        err, t = r.get("error", math.nan), r.get("time", math.nan)
        msg = str(r.get("message", "") or "")
        lines.append(
            f"{k:{width}s} {int(nc):6d} {lbl:{lwidth}s} {r['status']:8s} {int(it):7d} "
            f"{mx} {float(err):9.2e} {float(t):9.3g}  {msg[:60]}"
        )
    return lines


# ---------------------------------------------------------------------------------------
# Command line
# ---------------------------------------------------------------------------------------


# ---------------------------------------------------------------------------------------
# Analysis of the problems: existence condition, structure, scaling
# ---------------------------------------------------------------------------------------

ETA_BINS = (0.0, 1e-8, 1e-6, 1e-4, 1e-2, math.inf)


def analyze_problem(path, rank_max=2.5e7, existence_tol=1e-8):
    """Measures of an FCLIB global 3D problem (dict of scalars):

    - existence (gfc3d_check_existence, docs/devel/GLOBAL_FRICTION_CONTACT.md#existence): status, margin
      eta_rel = eta / sigma with its bracket, tau, certificate support (number and fraction
      of contacts), its residual |H r|_{M^-1} / sigma, b.r, iterations, time;
    - structure: n, nc, 3 nc / n, nnz of M and H, mesh-like (nnz(M + H H^T) <= 2 nnz(M)),
      numerical ranks of W = H^T M^-1 H and of its normal part W_NN (dense eigenvalues, when
      n * 3 nc <= rank_max), redundancy 3 nc - rank(W) and nc - rank(W_NN);
    - scaling: relative asymmetry of M, spread of diag(M), min / max / geometric mean of
      |W_cc|_F (W ~ H^T diag(M)^-1 H, per contact), mu range, |b|, |q|."""
    import scipy.sparse as sp
    import scipy.sparse.linalg as spla

    info, problem, _, _ = read_problem(path)
    if info["kind"] != "global" or info["dim"] != 3:
        raise ValueError("analyze: global 3D problems only")
    import h5py

    with h5py.File(path, "r") as f:
        g = f["fclib_global"]
        M = _fclib_matrix(g["M"])
        H = _fclib_matrix(g["H"])
        vec = g["vectors"]
        q = vec["f"][:]
        mu = vec["mu"][:]
        b = vec["w"][:] if "w" in vec else np.zeros(H.shape[1])
    n, m = H.shape
    nc = m // 3
    out = {
        "n": n,
        "nc": nc,
        "contact_ratio": m / n,
        "nnz_M": int(M.nnz),
        "nnz_H": int(H.nnz),
        "mesh_like": int((M + H @ H.T).nnz <= 2 * M.nnz),
        "mu_min": float(mu.min()) if nc else 0.0,
        "mu_max": float(mu.max()) if nc else 0.0,
        "norm_b": float(np.linalg.norm(b)),
        "norm_q": float(np.linalg.norm(q)),
    }
    d = M.diagonal()
    out["diag_M_spread"] = float(d.max() / d.min()) if d.min() > 0 else math.inf
    # |W_cc|_F with W ~ H^T diag(M)^-1 H
    Hd = sp.diags(1.0 / np.where(d > 0, d, 1.0)) @ H
    wcc = np.empty(nc)
    Ht = H.T.tocsr()
    Hdt = Hd.T.tocsr()
    for c in range(nc):
        block = (Ht[3 * c : 3 * c + 3] @ Hdt[3 * c : 3 * c + 3].T).toarray()
        wcc[c] = np.linalg.norm(block)
    if nc:
        out["Wcc_min"] = float(wcc.min())
        out["Wcc_max"] = float(wcc.max())
        out["Wcc_geomean"] = float(np.exp(np.mean(np.log(np.maximum(wcc, 1e-300)))))

    t0 = time.time()
    ex = problem.check_existence(tol=existence_tol)
    out["existence_time"] = time.time() - t0
    for k in (
        "info",
        "status",
        "eta_rel",
        "eta_lower",
        "eta_upper",
        "sigma",
        "tau",
        "iterations",
        "certificate_residual",
        "b_dot_r",
        "support",
        "M_asymmetry",
    ):
        out[k if k not in ("info", "iterations") else f"existence_{k}"] = ex[k]
    out["eta_rel_lower"] = ex["eta_lower"] / ex["sigma"] if ex["sigma"] > 0 else 0.0
    out["eta_rel_upper"] = (
        ex["eta_upper"] / ex["sigma"] if ex["sigma"] > 0 else math.inf
    )
    out["support_fraction"] = ex["support"] / nc if nc else 0.0

    # numerical ranks of W and W_NN (dense, symmetric part of M)
    if 0 < n * m <= rank_max:
        Ms = ((M + M.T) / 2).tocsc()
        try:
            X = spla.splu(Ms).solve(H.toarray())
            W = H.T @ X
            W = (W + W.T) / 2
            ev = np.linalg.eigvalsh(W)
            tol = max(m, n) * np.finfo(float).eps * max(ev.max(), 0.0)
            out["rank_W"] = int((ev > tol).sum())
            evn = np.linalg.eigvalsh(W[0::3, 0::3])
            tol = max(nc, n) * np.finfo(float).eps * max(evn.max(), 0.0)
            out["rank_WNN"] = int((evn > tol).sum())
            out["redundancy"] = m - out["rank_W"]
            out["redundancy_N"] = nc - out["rank_WNN"]
            out["cond_W"] = (
                float(ev.max() / ev[ev > tol].min()) if (ev > tol).any() else 0.0
            )
        except RuntimeError:  # M singular
            pass
    return out


def analyze(
    output,
    library,
    classes,
    pattern="*.hdf5",
    max_problems=None,
    force=False,
    rank_max=2.5e7,
    log=print,
):
    """analyze_problem on every global 3D problem of the classes; one record per problem in
    the HDF5 file output (group analysis/<class>/<file>, resumed unless force)."""
    import h5py

    files = discover(library, classes, pattern, max_problems)
    with h5py.File(output, "a") as h5:
        for cls, path in files:
            key = f"analysis/{cls}/{os.path.basename(path)}"
            if key in h5 and not force:
                continue
            info = problem_info(path)
            if info["kind"] != "global" or info["dim"] != 3:
                continue
            t0 = time.time()
            try:
                rec = analyze_problem(path, rank_max=rank_max)
                rec["error"] = ""
            except Exception as ex:  # noqa: BLE001 - one bad file must not stop the run
                rec = {"error": f"{type(ex).__name__}: {ex}"}
            rec["path"] = path
            rec["class"] = cls
            rec["time"] = time.time() - t0
            if key in h5:
                del h5[key]
            _attrs(h5.require_group(key), rec)
            h5.flush()
            log(analysis_line(f"{cls}/{os.path.basename(path)}", rec))


def analysis_line(name, rec):
    if rec.get("error"):
        return f"{name}: {rec['error']}"
    red = rec.get("redundancy")
    red = f"{red:6d}" if red is not None else "     -"
    return (
        f"{name:70s} nc {rec['nc']:6d} 3nc/n {rec['contact_ratio']:5.2f} "
        f"{'mesh ' if rec['mesh_like'] else 'rigid'} {rec['status']:17s} "
        f"eta_rel [{rec['eta_rel_lower']:.2e}, {rec['eta_rel_upper']:.2e}] "
        f"tau {rec['tau']:.1e} support {rec['support_fraction']:5.1%} red {red} "
        f"|Wcc| {rec.get('Wcc_min', 0):.1e}..{rec.get('Wcc_max', 0):.1e} "
        f"asym {rec['M_asymmetry']:.0e} {rec['time']:.1f}s"
    )


def load_analysis(path):
    """{'<class>/<file>': record} of an analysis file."""
    import h5py

    out = {}
    with h5py.File(path, "r") as h5:

        def visit(name, obj):
            if "path" in obj.attrs:
                out[name] = {
                    k: (v.decode() if isinstance(v, bytes) else v)
                    for k, v in obj.attrs.items()
                }

        if "analysis" in h5:
            h5["analysis"].visititems(visit)
    return out


def _eta_bin(rec):
    if rec.get("status") in ("jammed", "undecided"):
        return rec["status"]
    eta = rec.get("eta_rel_lower", 0.0)
    for lo, hi in itertools.pairwise(ETA_BINS):
        if lo <= eta < hi:
            return f"[{lo:.0e}, {hi:.0e})" if hi < math.inf else f">= {lo:.0e}"
    return "undecided"


def correlate(analysis, results, labels=None, classes=None):
    """Lines of a table: solved / run per solver against the existence margin, the
    redundancy and the structure of the problems (joined on the file names)."""
    _, _, problems, records = load_results(results)
    keys, lbls = select(problems, records, classes, labels)
    by_name = {os.path.basename(k): rec for k, rec in analysis.items()}
    groups = {}
    for k in keys:
        rec = by_name.get(os.path.basename(k))
        if rec is None or rec.get("error"):
            continue
        red = rec.get("redundancy")
        tags = [
            ("existence margin", _eta_bin(rec)),
            ("structure", "mesh-like" if rec.get("mesh_like") else "rigid bodies"),
            (
                "redundancy",
                "unknown" if red is None else ("none" if red == 0 else "redundant"),
            ),
        ]
        for tag in tags:
            groups.setdefault(tag, []).append(k)
    if not groups:
        return ["no analyzed problem among the results"]
    width = max(12, *(len(lbl) for lbl in lbls))
    lines = [
        f"{'':28s} {'problems':>8s} " + " ".join(f"{lbl:>{width}s}" for lbl in lbls)
    ]
    for kind in ("existence margin", "structure", "redundancy"):
        lines.append(kind)
        for (knd, value), ks in sorted(groups.items()):
            if knd != kind:
                continue
            cells = []
            for lbl in lbls:
                solved = sum(records[(lbl, k)].get("status") == "solved" for k in ks)
                cells.append(f"{solved:>{width - 6}d} {solved / len(ks):5.0%}")
            lines.append(f"  {value:26s} {len(ks):8d} " + " ".join(cells))
    return lines


def _parser():
    import argparse

    p = argparse.ArgumentParser(
        prog="siconos_fclib_bench",
        description="Run siconos.numerics friction-contact solvers on FCLIB problems, "
        "store the results in HDF5, draw performance profiles.",
    )
    sub = p.add_subparsers(dest="command", required=True)

    r = sub.add_parser("run", help="run solvers on classes of problems")
    r.add_argument("--library", default=".", help="root of the FCLIB library")
    r.add_argument(
        "--class",
        dest="classes",
        action="append",
        required=True,
        help="directory of problems, relative to the library (repeat)",
    )
    r.add_argument(
        "--solver",
        action="append",
        default=[],
        help="solver name, id or variant name (VARIANTS or a label of --solvers files); repeat",
    )
    r.add_argument(
        "--solvers",
        action="append",
        default=[],
        help="JSON file of solver specs (all run); a spec with options needs its own label",
    )
    r.add_argument("--preset", action="append", default=[], choices=sorted(PRESETS))
    r.add_argument("--tol", type=float, default=1e-8)
    r.add_argument("--timeout", type=float, default=600.0, help="seconds per run")
    r.add_argument(
        "--jobs", type=int, default=1, help="runs at once (1 for clean timings)"
    )
    r.add_argument("--start", choices=("zero", "guess"), default="zero")
    r.add_argument("--pattern", default="*.hdf5")
    r.add_argument(
        "--max-problems", type=int, default=None, help="per class, evenly spaced"
    )
    r.add_argument("--force", action="store_true", help="rerun the runs already stored")
    r.add_argument(
        "--error-scope",
        choices=sorted(ERROR_SCOPES),
        default="vector",
        help="natural-map error per vector (default) or per contact, in the solvers and "
        "in the test of 'solved' (a file run per contact is resumed with "
        "--error-scope contact)",
    )
    r.add_argument("-o", "--output", default="fclib_bench.h5")

    for name, helptext in (
        ("profile", "draw performance profiles"),
        ("summary", "table"),
        ("list", "one line per run"),
    ):
        q = sub.add_parser(name, help=helptext)
        q.add_argument("results", help="HDF5 file written by run")
        q.add_argument("--class", dest="classes", action="append", default=None)
        q.add_argument("--solvers", default=None, help="comma-separated labels")
        if name == "list":
            q.add_argument(
                "--status",
                dest="statuses",
                action="append",
                choices=(*STATUSES, MAXITER),
                default=None,
                help="only the runs of this status (repeat); maxiter: the failed runs that "
                "reached the maximum number of iterations of the solver",
            )
        if name == "profile":
            q.add_argument(
                "--measure", choices=("time", "cpu_time", "iterations"), default="time"
            )
            q.add_argument(
                "--per-class", action="store_true", help="one figure per class"
            )
            q.add_argument("--tau-max", type=float, default=None)
            q.add_argument(
                "--colorblind",
                action="store_true",
                help="colorblind-safe palette (Okabe-Ito) and markers",
            )
            q.add_argument("-o", "--output", default="profile.png")
    a = sub.add_parser(
        "analyze",
        help="existence condition, structure and scaling of the global 3D problems",
    )
    a.add_argument("--library", default=".", help="root of the FCLIB library")
    a.add_argument("--class", dest="classes", action="append", required=True)
    a.add_argument("--pattern", default="*.hdf5")
    a.add_argument("--max-problems", type=int, default=None)
    a.add_argument(
        "--force", action="store_true", help="redo the problems already stored"
    )
    a.add_argument(
        "--rank-max",
        type=float,
        default=2.5e7,
        help="ranks of W by dense eigenvalues when n * 3 nc <= this",
    )
    a.add_argument("-o", "--output", default="fclib_analysis.h5")
    c = sub.add_parser(
        "correlate", help="solved runs against the analysis of the problems (table)"
    )
    c.add_argument("analysis", help="HDF5 file written by analyze")
    c.add_argument("results", help="HDF5 file written by run")
    c.add_argument("--class", dest="classes", action="append", default=None)
    c.add_argument("--solvers", default=None, help="comma-separated labels")
    sub.add_parser("solvers", help="list the friction-contact solver names")
    return p


def main(argv=None):
    args = _parser().parse_args(argv)
    if args.command == "solvers":
        for name, sid in sorted(solver_names().items(), key=lambda x: x[1]):
            if "FC" in name.split("_")[0] or "FRICTION" in name:
                print(f"{sid:6d} {name}")
        print("variants (another solver: a solver with other options):")
        for label, v in VARIANTS.items():
            print(f"       {label:24s} {v['solver']}: {v.get('description', '')}")
        print("presets (default options of each solver, its own maximum iterations):")
        it = int(_numerics().params.SICONOS_IPARAM_MAX_ITER)
        for preset, entries in PRESETS.items():
            names = [
                f"{s['label']} ({make_options(s, 1.0).iparam[it]} it)"
                for s in (normalize_spec(e) for e in entries)
            ]
            print(f"       {preset}: {', '.join(names)}")
        return 0
    if args.command == "run":
        specs = load_specs(args.solver, args.solvers, args.preset)
        if not specs:
            raise SystemExit("no solver: use --solver, --solvers or --preset")
        run_benchmark(
            args.output,
            args.library,
            args.classes,
            specs,
            tol=args.tol,
            timeout=args.timeout,
            jobs=args.jobs,
            start=args.start,
            pattern=args.pattern,
            max_problems=args.max_problems,
            force=args.force,
            error_scope=args.error_scope,
        )
        return 0

    if args.command == "analyze":
        analyze(
            args.output,
            args.library,
            args.classes,
            pattern=args.pattern,
            max_problems=args.max_problems,
            force=args.force,
            rank_max=args.rank_max,
        )
        return 0
    if args.command == "correlate":
        labels = args.solvers.split(",") if args.solvers else None
        lines = correlate(
            load_analysis(args.analysis), args.results, labels, args.classes
        )
        print("\n".join(lines))
        return 0
    settings, _, problems, records = load_results(args.results)
    labels = args.solvers.split(",") if args.solvers else None
    if args.command == "list":
        print(
            "\n".join(list_runs(problems, records, args.classes, labels, args.statuses))
        )
        return 0
    groups = [args.classes]
    if args.command == "profile" and args.per_class:
        groups = [[c] for c in sorted({problems[k]["class"] for k in problems})]
        groups = [g for g in groups if not args.classes or g[0] in args.classes]
    for group in groups:
        keys, lbls = select(problems, records, group, labels)
        name = ", ".join(group) if group else "all classes"
        if not keys:
            print(f"{name}: no problem run by every selected solver")
            continue
        if args.command == "summary":
            print(
                f"{name}: {len(keys)} problems, tol {settings.get('tol')}, "
                f"error per {settings.get('error_scope', 'contact')}"
            )
            print("\n".join(summary(records, keys, lbls)))
            continue
        tau, rho = performance_profile(measure_table(records, keys, lbls, args.measure))
        output = args.output
        if args.per_class:
            root, ext = os.path.splitext(args.output)
            output = f"{root}_{group[0].replace('/', '_')}{ext or '.png'}"
        title = (
            f"{name}: {len(keys)} problems, {args.measure}, tol {settings.get('tol')}, "
            f"timeout {settings.get('timeout')} s"
        )
        plot_profile(
            tau,
            rho,
            lbls,
            output,
            title=title,
            tau_max=args.tau_max,
            colorblind=args.colorblind,
        )
        print(f"wrote {output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
