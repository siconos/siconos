# Siconos 2026-12-1 Release Notes

**Release Date:** December 2026
**Tag:** `2026-12-1` (version number `2026.12.1` in the `VERSION` file)

Bug-fix release of 2026-12, for the packages (conda-forge): the sources of
`externals/optim_misc` (`ql0001.f`, `qnb.f`), whose licenses are not open source, can be left
out of the build.

## Changes since 2026-12

- CMake option `WITH_NONFREE_EXTERNALS` (ON by default when Fortran is enabled): compiles
  `ql0001` (used by the `LCP_QP` and `LCP_NSQP` solvers) and `n2qn1` (distance computations of
  the OpenCASCADE parts of mechanics and mechanisms). Their licenses are not open source
  (academic use only for `ql0001`, unknown for `n2qn1`, see
  `externals/optim_misc/copyright`). With `WITH_NONFREE_EXTERNALS=OFF`, as in the conda
  package, `LCP_QP` and `LCP_NSQP` return an error and `n2qn1` does nothing.
- `lcp_qp`, `lcp_nsqp`: without `ql0001`, the error is reported with `info = 1` (`info` was
  left unset and the work arrays leaked).
- conda recipe (`ci_gitlab/conda`): built with `WITH_NONFREE_EXTERNALS=OFF`; licenses of the
  bundled externals declared (Apache-2.0, BSD-3-Clause, MIT, BSL-1.0).

---

# Siconos 2026-12

**Tag:** `2026-12` (version number `2026.12` in the `VERSION` file)
**Previous Release:** 2026-11 (November 2026,
[docs/devel/releases/RELEASE_2026-11.md](docs/devel/releases/RELEASE_2026-11.md))
**Commits:** about 120 since 2026-11

---

## Overview

Siconos 2026-12 follows 2026-11 with new solvers for the global friction-contact problems
(FEM meshes and large granular systems), sparse linear solvers chosen at run time, FEM
plasticity with frictional contacts solved by a global semi-smooth Newton method, and
`int` indices throughout numerics. The kernel no longer uses `boost::ublas`.

It is also the first release with a conda package: the recipe is in `ci_gitlab/conda`
(rattler-build, conda-forge dependencies), and `nlohmann_json` is now a required dependency
(found, otherwise downloaded and installed with Siconos).

---

## Highlights

### Numerics: global friction contact
Documentation in `docs/devel/GLOBAL_FRICTION_CONTACT.md`.
- `GFC3D_NSGS`: nonsmooth Gauss-Seidel updating the velocities, without assembling
  W = Hᵀ M⁻¹ H (same iterates as `GFC3D_NSGS_WR`); the WR reduction of FEM matrices uses a
  sparse Cholesky factorization of M, reused for the global velocity.
- Global nonsmooth Newton (`GFC3D_NSN_AC`, `GFC2D_NSN_AC`): scaled ρ by default,
  Levenberg-Marquardt fallback with Marquardt scaling, regularized zero diagonal of the
  contact block with refined solves, proximal term on the reactions by default.
- Interior point methods: `GFC3D_IPM_FP` (formerly `GFC3D_IPM`) and `GFC3D_IPM_SNM` stop on
  the error of the original problem; new `GFC3D_IPM_SNM_PROX` and `GFC3D_IPM_ANM`
  (continuation of the central path by the asymptotic numerical method); Newton matrices
  with a fixed pattern (KLU refactorization, CHOLMOD Schur complement, MUMPS on meshes);
  extended precision option `SICONOS_IPM_EXTENDED_PRECISION`.
- `GFC3D_ADMM`: residual balancing, initial ρ from the Delassus matrix, cache of the
  factorizations, Anderson acceleration, spectral ρ.
- `gfc3d_check_existence`: existence condition of a global friction-contact problem (margin,
  rigorous bracket, self-stress certificate), also in Python
  (`problem.check_existence()`).
- FCLIB: solution and initial guess I/O of global problems (C and Python); the LMA block
  benchmark in the test collections.

### Numerics: errors and solvers
Documentation in `docs/devel/NATURAL_MAP_ERROR.md`.
- One scaled natural-map error for all the problems (LCP, relay, friction, rolling,
  cohesive, SOCLCP, plasticity, mixed problems): invariant under the scale of the data,
  relative safeguard, reference of the reduced problem for the global problems; per vector
  for the users, per block in the tests.
- Local solvers report the error of the local problem (global definition restricted to the
  block); FC3D projection with 2 local iterations by default; NSGS default local solver
  `ONECONE_NSN_GP`.
- `int` indices in numerics (`NM_`, `NV_`, `SBM_`, `NSM_` functions, sparse block
  matrices), BLAS level 1 helpers `NV_copy`, `NV_axpy`, `NV_dot`, ...; numerics builds
  without warnings with `-Wconversion -Wsign-conversion -pedantic` (GCC).

### Sparse linear solvers
Documentation in `docs/devel/SPARSE_LINEAR_SOLVERS.md`.
- KLU (`NSM_KLU`), SuperLU 7, UMFPACK and MUMPS in `NM_LU_factorize` / `NM_LU_solve`;
  `NM_LU_refactorize` reuses the symbolic analysis and the pivot sequence; CHOLMOD Cholesky
  (simplicial).
- Default solver chosen at run time: `NSM_set_default_linear_solver` (C),
  `set_default_linear_solver` (Python) or the environment variable
  `SICONOS_SPARSE_LINEAR_SOLVER` (`csparse`, `klu`, `umfpack`, `superlu`, ...); CSparse
  remains the default.
- MUMPS: ordering chosen at run time (METIS for large matrices when available, else AMF).

### Mechanics and plasticity
Documentation in `docs/devel/FEM_PLASTICITY_SCHEME.md`, `docs/devel/PLASTICITY.md` and
`docs/devel/MIXED_PROBLEMS.md`.
- `GlobalPlasticityProblem` and `GlobalMixedProblem` (plasticity + frictional contacts):
  the FEM step is given to numerics, which condenses it; global semi-smooth Newton
  `SICONOS_MIXED_NSN`; Newton matrices on the velocities in a fixed pattern, factorization
  reused across iterations and steps; continuation when the Newton iteration fails.
- FEM contacts: node / rigid edge relation `NodeRigidEdge2DR` and
  `RigidEdgeContactDetection`; warm start of the stresses per interaction.
- `StressLinearTIR` stored as (offset, 3x3 block); interaction-graph edges built only when a
  one-step problem needs them.

### Kernel
- No more `boost::ublas`: `OSNSMatrix` builds the sparse block CSR arrays of numerics
  directly from the index set (about 100 times faster fill on 3000 contacts);
  `BlockCSRMatrix` removed; Boost is used for its header-only graph and serialization
  libraries.
- `GlobalFrictionContact`: FCLIB problem dump (`setProblemDump`), `b()` accessor.

### IO and Python
- `siconos_fclib_bench`: runs solvers on FCLIB problem classes, HDF5 results, performance
  profiles, `analyze` and `correlate` subcommands (`docs/devel/FCLIB_BENCHMARK.md`).
- `mechanics_run`: `GlobalFrictionContactTrace`; Siconos version and git commit in the FCLIB
  descriptions (`siconos.git_version`).

### Build and packaging
- conda recipe (`ci_gitlab/conda`, rattler-build) and GitLab job `conda:package`; recipe
  submitted to conda-forge.
- `nlohmann_json` required: found, otherwise downloaded (v3.12.0) and installed with
  Siconos; the installed `siconos-config.cmake` looks for it there.
- The installed `siconos-config.cmake` no longer forces the compilers of the build
  (relocated installs); the `siconos` command uses them only if they exist, and
  `--generator` works on every platform (e.g. `siconos --generator Ninja driver.cpp`).
- GitHub Actions: Ubuntu 24.04 release build submitted to CDash.

---

## Breaking Changes Since 2026-11

1. Numerics: sizes and indices are `int` (were `size_t` or `unsigned` in the `NM_`, `NV_`,
   `SBM_`, `NSM_` functions and the sparse block matrix fields); `uint_shuffle`/`uint_swap`
   replaced by `int_shuffle`/`int_swap`.
2. Numerics errors: stopping tests are stricter on lightly loaded contacts (relative
   natural-map error); reduction values of the error scaling renumbered (`MIXED = 0`, the
   default, `MEAN = 1`, `MAX = 2`: set them by name); `OPTIONS_PARAM_SIZE = 32`.
3. Numerics solvers: `GFC3D_IPM` renamed `GFC3D_IPM_FP`; new default iteration counts
   (`FC3D_NSGS`, `GFC3D_NSGS`, `GFC3D_NSGS_WR`: 10000; global NSN: 1000); proximal term on by
   default in `GFC3D_NSN_AC`.
4. Kernel: `BlockCSRMatrix` removed (`OSNSMatrix` owns the CSR arrays).
5. CMake: `WITH_JSON` and `WITH_JSON_INSTALL` removed (`nlohmann_json` is required);
   externals `numeric_bindings` and `boost_contribs` removed; version `2026.12` (CMake
   package `siconos-2026.12`).

---

## Known Issues

- **siconos-tutorials**: the Python control examples and the Jupyter notebooks are not
  updated to the pybind11 bindings (see the 2026-11 notes).
- `mechanisms`: no Python bindings (MBTB/CADMBTB); the OCC examples using C plugins loaded
  by name (`occ_watch_escapement`, `occ_slider_crank`) cannot run.
- io serialization (`WITH_SERIALIZATION=ON`) configures but does not build: the generated
  headers predate the namespaces.
- `EventDriven`: the default tolerance (`DEFAULT_TOL_ED ≈ 2.2e-12`, absolute) is close to
  round-off; examples near Zeno accumulation set `setToleranceED(1e-8)`.
- Mass-weighted projection (`_useMassNormalization`) in the projected schemes is
  inconsistent.
- FEM plasticity: the relaxation option of NSGS is wrong for plasticity; the non-global
  `fem::MoreauJeanOSI` path is untested.
- macOS conda builds need an SDK older than Xcode 27's (`CONDA_BUILD_SYSROOT`): with libc++
  22, `<float.h>` after `<math.h>` no longer defines `DBL_EPSILON` in C++ (Bullet headers).
- `lp_solve` 5.5 leaks on macOS (`realloc(p, 0)` in `LUSOL_free`).

---

## Testing

- conda package (`ci_gitlab/conda`): built and tested (Python imports, a friction-contact
  solve, C++ programs built with `find_package(siconos)` and with the `siconos` command) on
  macOS arm64 and Linux x86_64 (conda-forge compilers, Python 3.12).
- Linux x86_64 (GCC): numerics, kernel and the other components build without warnings in
  devmode (`-Wconversion -Wsign-conversion -pedantic`).
- To be completed before tagging: ctest results of this tag on macOS arm64 and Linux
  x86_64, siconos-tutorials 2026-12.

---

## Contributors

Vincent Acary, Maurice Brémond (vKernel), and the Siconos development team at INRIA. The
interior point methods follow the work of Vincent Acary, Paul Armand and Hoang-Minh Nguyen. See [AUTHORS](AUTHORS) and [credits.md](credits.md).

---

## Download & Installation

```bash
git clone https://gricad-gitlab.univ-grenoble-alpes.fr/nonsmooth/siconos.git
cd siconos
git checkout 2026-12-1

cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j$(nproc)
cmake --install build
```

Use the `2026-12` tag of siconos-tutorials with this release (2026-12-1 changes no API).

---

## Documentation & Support

- **Documentation**: https://nonsmooth.gricad-pages.univ-grenoble-alpes.fr/siconos
- **Tutorials**: https://nonsmooth.gricad-pages.univ-grenoble-alpes.fr/siconos-tutorials
- **Issue Tracker**: https://gricad-gitlab.univ-grenoble-alpes.fr/nonsmooth/siconos/-/issues
- **Homepage**: http://siconos.org

---

**License**: Apache License 2.0
**Copyright**: INRIA
