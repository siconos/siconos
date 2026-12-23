# Benchmark of the friction-contact solvers on FCLIB (`siconos_fclib_bench`)

`siconos.io.fclib_bench` (command `siconos_fclib_bench`, installed with io) runs s solvers
of `siconos.numerics` on the problems of p classes of an FCLIB library (for example the
fclib-library repository), stores one record per (solver, problem) in an HDF5 file and draws
Dolan–Moré performance profiles. It replaces the old `faf` scripts (SWIG bindings).

## Usage

```bash
siconos_fclib_bench solvers                       # names of the friction-contact solvers
siconos_fclib_bench run --library fclib-library \
    --class Global/siconos/LMA_block --class Global/siconos/Capsules \
    --preset gfc3d --tol 1e-8 --timeout 600 -o bench.h5
siconos_fclib_bench summary bench.h5 [--class ...] [--solvers a,b]
siconos_fclib_bench list bench.h5 [--class ...] [--solvers a,b] [--status failed --status maxiter --status timeout]
siconos_fclib_bench profile bench.h5 [--measure time|cpu_time|iterations] [--per-class] [--colorblind] -o profile.png
siconos_fclib_bench analyze --library fclib-library --class Global/siconos/Chute [--rank-max 2.5e7] -o analysis.h5
siconos_fclib_bench correlate analysis.h5 bench.h5 [--class ...] [--solvers a,b]
```

- A **class** is a directory of FCLIB files, relative to `--library`. `--max-problems N`
  keeps N files per class, evenly spaced in size; `--pattern` filters the file names.
- **Solvers**: `--solver NAME` (e.g. `GFC3D_NSN_AC`, or an id), `--preset gfc3d|fc3d`, or
  `--solvers specs.json`, a list of specs:

  ```json
  [{"label": "NSN_AC_regul", "solver": "GFC3D_NSN_AC",
    "iparam": {"SICONOS_FRICTION_3D_NSN_REGULARIZATION": "SICONOS_FRICTION_3D_NSN_REGULARIZATION_YES"},
    "dparam": {"SICONOS_FRICTION_3D_NSN_REGUL": 1e-6}},
   {"solver": "GFC3D_NSGS_WR", "internal": [{"solver": "FC3D_NSGS", "iparam": {"0": 100}}]}]
  ```

  Indices and values may be integers or names of `siconos.numerics.params` constants. The
  options are those of `SolverOptions(id)`, then `--tol`, then the spec. There is no global
  maximum of iterations: the solvers need very different numbers (a few Newton iterations,
  thousands of NSGS sweeps), so each runs with its own default (the presets keep them,
  `siconos_fclib_bench solvers` prints them), and a variant changes it with
  `"iparam": {"SICONOS_IPARAM_MAX_ITER": N}`; the value used is stored as `max_iter` in
  `/solvers/<label>`. A
  global solver (`GFC*`) runs only on the global problems of its dimension, a local solver
  on the local ones.
- **Variants.** A solver with options other than its defaults is another solver, with its
  own name: a spec with `iparam`, `dparam` or `internal` needs a `label`, which cannot be
  the name of a registered solver. Built-in variants (`VARIANTS`, listed by
  `siconos_fclib_bench solvers`): `GFC3D_NSN_AC_REGUL` (regularization YES, 1e-6, as the
  FCLIB NSN tests), `GFC3D_NSN_AC_REGNO` (plain LU), `GFC3D_ADMM_RB`, `FC3D_ADMM_RB` (rho by
  residual balancing). `--solver NAME` accepts these names and the labels of the
  `--solvers` files. A solver is identified by its `definition` (id and options, indices
  and values resolved, stored in `/solvers/<label>`): the same solver given twice runs once,
  two different solvers with one label are refused, and a results file refuses a label run
  before with other options (`--force` removes its old results and reruns it).
- `--start zero|guess`: initial point (zero, or the first guess stored in the file).

## Runs

Each run is made in a worker process (multiprocessing, spawn). The worker reads the problem
(not timed), answers "ready", solves, and sends the record; the parent is the only writer of
the result file. The worker keeps the data of the last file read (`read_problem_data`) for
the following runs on the same problem, but builds a new siconos problem for each run
(`build_problem`): no state left in the problem by a solver reaches the next one (see
[Runs before 2026-12-23](#contaminated-runs)). A run that exceeds `--timeout` (counted from "ready") is stopped and
recorded as `timeout`; a worker that dies (segfault, abort) gives `crash`. In both cases the
worker is replaced and the benchmark goes on. The BLAS of the workers run on one thread
(`VECLIB_MAXIMUM_THREADS`, `OPENBLAS_NUM_THREADS`, `OMP_NUM_THREADS`, `MKL_NUM_THREADS`
set to 1 unless already set). Use `--jobs 1` (default) for timings; `--jobs N` runs N at once
(faster, noisier timings).

**Solved.** The solvers do not measure their error in the same way (the `_WR` solvers stop on
the error of the reduced problem, ADMM on primal/dual residuals ...). After each run the error
is recomputed by the same function for every solver: `compute_error` of the problem
(`gfc3d_compute_error`, `gfc2d_compute_error`, `fc3d_compute_error`, `fc2d_compute_error`)
with the default options of `GFC3D_NSN_AC`, `GFC2D_NSN_AC`, `FC3D_NSN_AC`, `FC2D_NSGS`
(natural-map error, `NATURAL_MAP_ERROR.md`); for a global problem the local velocity is
recomputed as Hᵀv + b. A run is `solved` when this error is ≤ `--tol`, otherwise `failed`
(whatever the solver returned; `solver_info` keeps it). Diagnostic of the failed runs: a
failed run whose iteration count reached the maximum of the solver (`SICONOS_IPARAM_MAX_ITER`
of its options, stored per run and with the solver as `max_iter`; files written before use
the latter) may have too small a maximum. `summary` counts them in the column `(maxit)` (a
part of `failed`), `list` prints the maximum in the column `max_it`, marked `*` for them, and
`list --status maxiter` selects them. For example, on the LMA block at
tol 1e-8, `GFC3D_NSN_AC_WR` returns 0 on five problems but the global error of three of them
is 6e-8 to 2e-7.

**Error scope** (`--error-scope vector|contact`, 2026-12-10; default of the benchmark per
vector since 2026-12-10, also the default of numerics for the users since 2026-12-11; both
values are set explicitly, as the tests change the default to per contact). Per contact
(`NATURAL_MAP_ERROR_SCOPE_PER_BLOCK`) each contact is compared with
its own force and velocity: one nearly unloaded stick contact can then decide `solved`
(Capsules nc-80 with GFC3D_IPM_ANM at 1e-8: one contact with r_n = 9e-8 of max 1.1, absolute
residual 5e-11, relative 6e-4 in an approximate recomputation; the next two about 1e-8). `--error-scope vector` (default) sets
`NATURAL_MAP_ERROR_SCOPE_PER_VECTOR` (iparam 25) both in
the options of the solver and of its internal solvers (their stopping tests) and in the
options of `compute_error` that decide `solved`: the residual is then compared with the norms
of the whole reaction and velocity vectors, so lightly loaded contacts weigh little. The scope
is stored in the settings of the file (absent for per contact, as in the files written before):
a file run per contact is resumed with `--error-scope contact` (the settings must match).
See `GLOBAL_FRICTION_CONTACT.md#ipm-anm` for why the two differ by up to 1e3 on Chute.

The scope does not act on every solver in the same way:
- NSGS (`GFC3D_NSGS`, `GFC3D_NSGS_WR`, fc3d NSGS; default `LIGHT_WITH_FULL_FINAL`) computes the
  full error, with the scope, only when the incremental error ‖Δr‖/‖r‖ of a sweep falls below
  the working tolerance (`check_convergence_with_adaptation` in `fc3d_nsgs.c`,
  `tolerance_manager_check_convergence`). It converges if the full error is ≤ tol; otherwise
  it tightens the working tolerance (or the local tolerance when the increment is at round-off)
  and goes on. So per vector cannot stop NSGS earlier than the increment allows; per contact
  can keep it going longer. On Spheres-ndof-12000-nc-633-1790 the full error passes at the
  first check in both scopes: 75 / 104 / 133 sweeps at tol 1e-4 / 1e-5 / 1e-6, full error 8.9e-5 /
  8.3e-6 / 8.1e-7 per contact and 1.0e-5 / 1.0e-6 / 9.7e-8 per vector. The errors of NSGS in a
  per-vector benchmark therefore lie well below tol.
- ADMM and the Newton solvers test the error at each iteration and stop earlier per vector
  (ADMM on the same problem: 46 iterations per vector, 67 per contact).
- GFC3D_IPM_FP also requires its own IPM residuals below tol and stops well below the
  natural-map tolerance (median 1.4e-6 at tol 1e-4 per vector on Spheres).

`summary` gives, per solver, the counts of each status and the median time and iterations on the
problems run by every selected solver. `list` prints one line per stored run (problem, number of
contacts, solver, status, iterations, error, time, start of the message), sorted by problem then
solver, for every problem of the classes; `--status` (repeatable) keeps only those statuses.

## Results file

| path                              | attributes                                                                                                                                              |
| `/`                               | `settings` (JSON: tol, timeout, start), `siconos_version`, `siconos_git`, `host`, `updated`                                                                   |
| `/solvers/<label>`                | `solver`, `id`, `name`, `kind`, `dim`, `iparam`, `dparam`, `internal` (JSON), `description`, `definition`, `max_iter`                                               |
| `/problems/<class>/<file>`        | `path`, `class`, `kind`, `dim`, `n`, `nc`, `nnz`, `title`, `has_guess`, `has_solution`                                                                  |
| `/results/<label>/<class>/<file>` | `status` (solved, failed, timeout, crash, error), `max_iter`, `error`, `solver_info`, `solver_residual`, `iterations`, `time` (wall), `cpu_time`, `message`, `date`, `siconos_git` |

`siconos_git` is `siconos.git_version`, the commit the installed siconos was built from:
"<sha> <commit date> [<branch>] <subject>", with " + <n> modified files" when tracked files
differed from it at build time (written at each build by `cmake/siconos_git_version.cmake`;
empty when the sources are not a git work tree). It is stored at the root (last run) and in
each record, since a resumed file may mix versions.

`run` on an existing file resumes: the stored records are skipped (`--force` reruns them).
The settings of a file are fixed: a run with other settings is refused.

## Performance profiles

For a measure t (wall time, CPU time or iterations) and the problems run by every selected
solver, r_ps = t_ps / min_s t_ps, with r_ps = ∞ when s did not solve p, and

    ρ_s(τ) = #{p : r_ps ≤ τ} / n_p,

plotted against log₂ τ (E. D. Dolan, J. J. Moré, Benchmarking optimization software with
performance profiles, Math. Program. 91, 201–213, 2002). ρ_s(1) is the fraction of problems
on which s is the fastest, ρ_s(∞) the fraction it solves. Problems that no solver solves count
as failures for all. Times are floored at 1 µs and iterations at 1.

`--colorblind` (`plot_profile(..., colorblind=True)`): the Okabe–Ito palette (M. Okabe, K. Ito,
Color Universal Design, 2008; distinguishable with the common color-vision deficiencies) with
one marker per solver on solid lines, so that the curves stay distinct in grayscale.

<a id="reduced-library"></a>

## Reduced `Global/siconos` classes (2026-12-22)

A full run of the `gfc3d` preset on `Global/siconos` (1106 problems, 2 tolerances, 120 s
timeout) took about a day on the workstation. Each class now holds at most 50 problems
(1106 → 387; 1.5 GB → 786 MB), chosen so that the performance profiles of the subset match
those of the full class.

| class | before | after |
|---|---|---|
| BoxStacks, LMA_block, Spheres1mmScaled | 16, 25, 46 | unchanged |
| Capsules, KaplasTower, Spheres | 200 | 50 |
| Chute | 175 | 50 |
| PrimitiveSoup | 190 | 50 |
| Spheres1mm | 54 | 50 |

**Selection.** The ratio r_ps = t_ps / min_s t_ps of a problem does not depend on the other
problems of the set, so the profile of a subset Q is the mean over Q of the 0/1 rows
[r_ps ≤ τ_k]. Each problem gets these rows for the 9 solvers of `test_global_v3`
(the `gfc3d` preset), both tolerances (1e−4, 1e−8), time and iterations, on 40 values of τ
(log-spaced from 1 to the largest finite ratio) plus τ = ∞ (solved), and 9 rows
[nc ≤ decile_k] for the problem sizes. The subset of 50 minimizes
max |mean_Q − mean_P| + 0.1 · mean |mean_Q − mean_P| by steepest-descent swaps from 30
stratified random starts. The problems cited in `GLOBAL_FRICTION_CONTACT.md` are always kept
(Chute 3278 and 5111, KaplasTower nc 494 and 810, Spheres nc 3045, Spheres1mm 2873-1 and
4547-1617). Scripts and lists: `/scratch/vincent/claude/fclib_reduce/` on the workstation
(`select_subset.py`, `validate_subset.py`, `sel_v3.json`, plots).

**Validation.** The distance is the maximum over the solvers and τ of |ρ_s^Q(τ) − ρ_s^P(τ)|,
on the exact breakpoints. Random subsets of 50 give a median of 0.12–0.15 (Chute 1e−8: 0.075).

| class | v3, time 1e−4 / 1e−8 | v3, iterations | v4, time 1e−4 / 1e−8 | v4, iterations | v3 against v4, full class (time) |
|---|---|---|---|---|---|
| Capsules | 0.080 / 0.070 | 0.085 / 0.055 | 0.105 / 0.085 | 0.085 / 0.055 | 0.490 / 0.105 |
| Chute | 0.063 / 0.034 | 0.069 / 0.043 | not finished | | |
| KaplasTower | 0.075 / 0.060 | 0.085 / 0.075 | 0.120 / 0.055 | 0.085 / 0.075 | 0.165 / 0.065 |
| PrimitiveSoup | 0.066 / 0.044 | 0.077 / 0.058 | 0.103 / 0.066 | 0.077 / 0.059 | 0.089 / 0.058 |
| Spheres | 0.065 / 0.065 | 0.070 / 0.065 | 0.115 / not finished | 0.070 / – | |
| Spheres1mm | 0.019 / 0.010 | 0.021 / 0.010 | 0.029 / 0.010 | 0.021 / 0.010 | 0.185 / 0.037 |

- `test_global_v4` is an independent check: another run (new timings), a newer build, and
  one more solver (`GFC3D_NSN_PPA`). The iteration profiles hold. The time profiles move by
  up to 0.12 at 1e−4, less than a second run of the *full* class moves them (last column:
  v3 against v4 on their 9 common solvers, mostly solvers trading first place near τ = 1).
  On the worst case (KaplasTower 1e−4, time, v4), the solvers keep their order at every τ.
- Median nc within 7 % (Capsules 184 → 196, Chute 3278 → 3442, KaplasTower
  437 → 406, PrimitiveSoup 1634 → 1678, Spheres 2256 → 2151).
- Results stored before the reduction (`test_global_v1`–`v4`) contain the removed problems:
  compare them with a new run on the kept problems only.
- `numerics/src/FrictionContact/test/data_collection_gfc3d_fclib_full.c` still lists the
  1027 problems of the full classes; its tests are commented out in `numerics_tests.cmake`.
- The `GFC3D_APGD_WR` rows of the selection come from `test_global_v3`, whose
  `GFC3D_APGD_WR` results are wrong on many problems ([below](#contaminated-runs)): the
  subset matches profiles of that solver that were wrong. The other 8 solvers are not
  concerned.

<a id="contaminated-runs"></a>
### Runs before 2026-12-23: results that depend on the previous runs

Until 2026-12-23 the worker reused one siconos problem object for all the runs on a file.
With `--jobs 1` (`test_global_v1`–`v5`) the solvers of the preset ran one after the other on
the same object, in the order of the preset; with `--jobs 16` (`test_global_v6`) a
problem's consecutive runs were mostly spread over different workers. A
solver could thus see the state left by the previous ones, through a bug of
`NM_internalData_copy` (fixed the same day): the copy made by `NM_preserve` carried the
factorization flags of a sparse matrix without its factors.

- `GFC3D_NSGS_WR` or `GFC3D_NSN_AC_WR` LU-factorizes M of the problem (recovery of v);
- `GFC3D_IPM_SNM` solves with `NM_preserve(M)` and Cholesky: the copy is "LU factorized"
  (copied flag) and now holds Cholesky factors;
- `GFC3D_APGD_WR` recovers v by an LU solve with M: the Cholesky factors are used as LU
  factors. Same reactions and iterations as on a fresh problem, wrong v, error ≈ 1 →
  `failed` (Chrono Jenga nc 172: 1.01 instead of 9.97e−5).

`GFC3D_APGD_WR` solves 172 more problems at 1e−4 and 79 more at 1e−8 in `test_global_v6`
than in `v5` (Chrono Stack, Wall, Emitter: 28/30 instead of 0/30), although `v6` lost runs
to timeouts (96 runs at once on 52 cores). Its results in `v1`–`v5` are not
usable. No other solver of the preset gained more than one problem from `v5` to `v6`, so the
others were not visibly concerned. With the fix, each solver on a fresh problem gives the
same status, error and iterations as after all the others on one object (6 problems: Jenga,
BoxStacks, KaplasTower, LMA_block, FEA_Stack, Spheres; 10 solvers, 1e−4 and 1e−8); the test
`test_NM_LU_solve_after_preserved_Cholesky` (`NM_test`) covers the copy.

## Analysis of the problems (`analyze`, `correlate`)

`analyze` measures each global 3D problem of the classes (`analyze_problem`), one record per
problem in `analysis/<class>/<file>` of its HDF5 file (resumed; `--force` redoes them):

- existence condition (`GlobalFrictionContactProblem.check_existence`, `GLOBAL_FRICTION_CONTACT.md#existence`):
  status (`strictly_feasible`, `jammed`, `undecided`), relative margin bracket
  `eta_rel_lower` ≤ η/σ ≤ `eta_rel_upper`, τ, `support` / `support_fraction` of the
  certificate (the jammed cluster), `certificate_residual`, `b_dot_r`, iterations, time;
- structure: n, nc, `contact_ratio` = 3 nc / n, nnz of M and H, `mesh_like`
  (nnz(M + H Hᵀ) ≤ 2 nnz(M), the switch of the ADMM defaults), and, when n · 3 nc ≤
  `--rank-max` (2.5e7: the dense M⁻¹ H takes 200 MB), the numerical ranks of W = Hᵀ M⁻¹ H
  and of its normal part W_NN (dense eigenvalues, threshold max(m, n) ε λ_max), `redundancy`
  = 3 nc − rank W, `redundancy_N` = nc − rank W_NN, `cond_W` (on the range);
- scaling: `M_asymmetry`, `diag_M_spread` (max/min of diag M), `Wcc_min/max/geomean`
  (‖W_cc‖_F with W ≈ Hᵀ diag(M)⁻¹ H), μ range, ‖b‖, ‖q‖.

`correlate analysis.h5 bench.h5` joins the records by file name and prints, per solver, the
solved runs / problems by margin bin (jammed, [0, 1e-8), …, ≥ 1e-2), by structure
(mesh-like / rigid bodies) and by redundancy.

## Generating problems (`setProblemDump`)

`GlobalFrictionContact::setProblemDump(prefix, min_iterations, probability, title,
description, math_info, seed)` (C++, python, Siconos built with `WITH_FCLIB`) writes the
problems solved by `compute` in `prefix-ndof-<n>-nc-<nc>-<count>.hdf5`: the problem (M, H, q,
b, mu, M stored `NM_SPARSE`), the guess (the warm start given to the solver) and the solution
(v, u, r). A problem is written when the solver did at least `min_iterations` iterations and
a pseudo-random draw (splitmix64, `seed`) is below `probability`. `mechanics_run` uses it
when `friction_contact_trace_params` is given with `osi=MoreauJeanGOSI`
(`GlobalFrictionContactTrace`: `dump_itermax` → min_iterations, `dump_probability`; the
FCLIB description ends with `Siconos <version>, git <siconos.git_version>`). It
replaces the python override of `compute`, which the pybind11 bindings never call, and the
removed SWIG module `siconos.fclib` (the old trace also stored zero reactions: `solution.z`).
The local and rolling traces (`FrictionContactTrace`, `GlobalRollingFrictionContactTrace`)
are still python overrides: they dump nothing.

## Tests

`io/python/tests/test_fclib_bench.py`: small FCLIB files written with h5py (the three matrix
formats, global and local), runs in two workers, resume, refused settings, timeout, and the
profile on a hand-made table; `test_analyze_correlate` analyzes the global problems (strictly
feasible, no redundancy), the resume, and a correlation table. `numerics/python/tests/test_friction_contact.py` checks the
`compute_error` bindings. The `crash` path (a worker that dies) is not tested.
