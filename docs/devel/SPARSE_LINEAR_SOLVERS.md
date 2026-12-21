# Sparse linear solvers of numerics

The sparse matrices of numerics (`NM_SPARSE`) carry the id of their linear solver,
`NSM_linearSolverParams(A)->solver` (`NSM_linear_solver`, `NumericsSparseMatrix.h`), used
by `NM_LU_factorize`, `NM_LU_solve`, `NM_LU_solve_matrix_rhs`, `NM_gesv_expert`, the
Cholesky / posv and LDLT functions.

`NM_LU_refactorize(A)` (2026-12-06) factorizes again a matrix whose values have changed but
not its compressed-column pattern (explicit zeros included), with what the solver kept of
the previous factorization: the symbolic analysis (CSparse, UMFPACK), and the pivot sequence
with KLU (`klu_refactor`, new pivots when the pivot growth or the condition estimate shows
them unstable). The other solvers, or without a previous factorization, factorize from
scratch. Used by `PLASTICITY_2D_NSN` for its Newton matrix on the velocities
(`docs/devel/PLASTICITY.md`).

| id | library | license | build | LU | Cholesky, LDLT |
|---|---|---|---|---|---|
| `NSM_CSPARSE` | CXSparse | LGPL-2.1+ | always | `cs_lu` | CSparse |
| `NSM_KLU` | KLU (SuiteSparse) | LGPL-2.1+ | found with SuiteSparse (`SICONOS_HAS_KLU`) | yes | CSparse |
| `NSM_UMFPACK` | UMFPACK (SuiteSparse) | GPL-2.0+ | `WITH_UMFPACK` (OFF) | yes | CSparse |
| `NSM_SUPERLU` | SuperLU 7 | BSD | `WITH_SUPERLU` | yes | CSparse |
| `NSM_MUMPS`, `NSM_MKL_PARDISO`, `NSM_SUPERLU_MT` | | | `WITH_*` | yes | (their own) |

CHOLMOD (SuiteSparse, found with it: `SICONOS_HAS_CHOLMOD`) is not an `NSM_*` solver: the
internal `NM_CHOLMOD_*` functions (`linalg/optional/NM_CHOLMOD.c`, simplicial only, LGPL
modules Core/Cholesky/Partition; the GPL Supernodal module is not called) factorize the Schur
complement of `GFC3D_IPM_FP` (`GLOBAL_FRICTION_CONTACT.md#ipm-linear-systems`).

KLU, UMFPACK and SuperLU are LU only: the Cholesky / posv functions and LDLT use CSparse for
them, and `NM_LU_solve_matrix_rhs` solves on a dense copy of the right-hand sides (returned
dense, as with MUMPS).

## Default solver

The solver of a new matrix is the default solver (`NSM_default_linear_solver`), chosen in
this order:

1. `NSM_set_default_linear_solver(NSM_KLU)` (C), `sn.set_default_linear_solver("klu")` or
   `sn.set_default_linear_solver(sn.SparseLinearSolver.KLU)` (Python); refused (1,
   `ValueError`) for a solver not built in numerics (`NSM_linear_solver_is_available`,
   `sn.linear_solver_is_available`);
2. the environment variable `SICONOS_SPARSE_LINEAR_SOLVER` (`csparse`, `klu`, `umfpack`,
   `superlu`, `superlu_mt`, `mumps`, `mkl_pardiso`, case ignored), read at the first call:
   no change to the programs;
3. at compile time: MUMPS, SuperLU, SuperLU_MT or MKL PARDISO if built, CSparse otherwise.

It applies to the matrices created afterwards. The solver of one matrix can still be set
directly: `NSM_linearSolverParams(A)->solver = NSM_KLU`.

## Measurements (macOS arm64)

LU (analysis + factorization) of the Jacobians of the FEM plasticity semi-smooth Newton
(n = 8 700, pattern of the footing): CSparse 269 ms, KLU 143 ms, SuperLU 77 ms, UMFPACK
47 ms. On the whole footing run (2 900 T3, Newton systems on the stresses), KLU is 2 times
faster than CSparse and UMFPACK 4 times; SuperLU is not faster than KLU (9 000 T3: 339 s vs
281 s).

## KLU pivoting

KLU's default partial pivoting threshold (0.001) let the growth factor blow up on the
saddle-point Jacobians of the global friction solvers (GFC2D_NSN_AC, cable demo: relative
residuals 1e2 to 4e5 with status OK). `NM_KLU.c` keeps 0.001 and refactorizes with 1.0
when `klu_rgrowth < 1e-10` or `klu_rcond < DBL_EPSILON` (unstable factorizations: rgrowth
2e-22; stable ones >= 2e-6; rcond alone missed a case at 3.3e-16). A threshold 0.1
everywhere also fixes the cable but makes the FEM plasticity Jacobians 3.6 times longer to
factorize.

### Refactorization checked by the caller's residuals (2026-12-21)

The same test after `klu_refactor` has two costs. The pivot growth is a pass over the
entries of A and U, about 10 % of a refactorization. And when it is just below its threshold
the new pivots (chosen with 0.001) may leave the fill-reducing order: on a PrimitiveSoup
problem (`GFC3D_IPM_SNM`, J of 248 000 entries, rcond 6e-16, rgrowth 7e-11 at iteration 79)
L + U grew from 0.78 to 5.3 million entries and each of the 36 following refactorizations
from 0.012 s to 0.41 s (18 s instead of 2.9 s), although the old pivots gave the same iterates
to the bit after iterative refinement.

`NM_LU_refactorize_unchecked(A)` (KLU: `NM_KLU_refactorize_check(A, 0)`) skips the pivot
growth test and keeps the condition estimate (O(n)), for callers that check the residuals of
their solves. `GFC3D_IPM_SNM` uses it when its solves are refined (iparam `REFINEMENT` =
YES, the default): after the refinement, a normwise backward error
`|J x - b| / (|J|_1 |x| + |b|)` above 1e-8 (|J|_1 computed only when the residual exceeds
1e-8 |b|) drops the factorization and factorizes again (new pivots, with the growth test).
On 4245 solves of 40 rigid-body FCLIB problems the backward error stays below 8e-12 (median
3e-16) and the fallback never triggers; same iterates on the 40 problems, median speed-up
1.05 (1.02 to 6.2). The other callers (`NM_LU_refactorize`: NSN, plasticity, IPM_ANM) keep
the test.

## MUMPS settings (2026-12-03)

Set by numerics on each MUMPS instance after its initialization
(`NM_MUMPS_set_numerics_params`, `src/linalg/optional/NM_MUMPS.{h,c}`):

- **Ordering** `ICNTL(7)` = `NM_MUMPS_default_ordering(n)`, in all the MUMPS paths (LU,
  gesv, posv, Cholesky, LDLT): METIS when the MUMPS library has it and
  n >= `NM_MUMPS_METIS_MIN_SIZE` (100 000), otherwise AMF (`NM_MUMPS_ORDERING_DEFAULT`,
  built in every MUMPS). Whether an ordering is in the library is probed once per process
  (`NM_MUMPS_ordering_is_available`: analysis of a 1D Laplacian of 200 unknowns asking for
  it, MUMPS reports in INFOG(7) the ordering it used, falling back when it lacks it; with
  MPI no probe, only AMD/AMF/QAMD reported). Change it per matrix with
  `NM_MUMPS_set_icntl(A, 7, ...)` after the initialization of the instance. Before, numerics
  asked for SCOTCH (3) in LU, Cholesky and LDLT and kept MUMPS's automatic choice (7)
  elsewhere.

  Measurements (macOS arm64, one thread: `OMP_NUM_THREADS=1`, see below).
  `gfc2d_TEST_NSN_COLLECTION_1` (2 008 factorizations, n <= 9 000, same iterations and
  results whatever the ordering; CSparse 0.8 s, the analysis is redone at each
  factorization):

  | MUMPS | AMD | AMF | QAMD | METIS | automatic | SCOTCH | PORD |
  |---|---|---|---|---|---|---|---|
  | 4.9.2 (no METIS / SCOTCH) | 7.2 s | 7.1 s | 7.1 s | - | 274 s (PORD) | 279 s (PORD) | 286 s |
  | 5.8.2 (conda-forge `mumps-seq`) | 10.6 s | 10.7 s | 10.7 s | 19.1 s | 18.9 s (METIS) | 106 s | 238 s |

  One LU solve of Laplacians (`NM_LU_solve`, MUMPS 5.8.2):

  | matrix | AMD | AMF | QAMD | METIS | automatic | SCOTCH |
  |---|---|---|---|---|---|---|
  | 2D, n = 90 000 | 0.18 | 0.11 | 0.17 | 0.35 | 0.35 | 0.41 |
  | 2D, n = 1 000 000 | 7.9 | 5.3 | 7.9 | 8.4 | 8.5 | 10.5 |
  | 3D, n = 27 000 | 0.33 | 0.25 | 0.33 | 0.31 | 0.31 | 0.42 |
  | 3D, n = 216 000 | 30.6 | 18.8 | 30.7 | 11.8 | 11.9 | 14.2 |

  AMF is the best built-in ordering; METIS wins only on large 3D matrices, SCOTCH never
  beats METIS, MUMPS's automatic choice takes METIS whenever it is there (2 times slower on
  the small gfc2d problems). The conda MUMPS 5.8.2 is multithreaded (OpenMP, OpenBLAS): with
  the default threads the gfc2d test takes 27 s instead of 10.6 s (small matrices).
- **Verbosity** from numerics `verbose`: 0 silent, 1 MUMPS error messages only, >= 2 errors,
  diagnostics and statistics (several kB per call). Before, `verbose = 1` printed the full
  statistics of each call (MBs in the gfc2d test).
- **Workspace** `ICNTL(14)` = 1000 (11 times the estimate) kept in `NM_LU_factorize` and
  `NM_LDLT_factorize`: with the MUMPS default (20 %) `NM_test` and
  `fc3d_TEST_IPM_SNM_COLLECTION_1` fail with INFO(1) = -9 (workspace too small).

`WITH_MUMPS` without MPI needs `src/linalg/optional` in the include directories (fixed
2026-12-03; the build failed before, also on main). With this MUMPS,
`fc3d_TEST_NSN_COLLECTION_1` fails (10 Capsules cases of `FC3D_NSN_AC_NEW`, which uses MUMPS
whenever it is built), as on main: the expectations of `test_nsn_1.c` were written for
another MUMPS.

`NM_MUMPS(A, 0)` (numerics convention: release the listening MPI processes) called MUMPS
with job 0 in sequential builds: MUMPS aborted ("Instance Error 1") through the MPI stub,
which exits with status 0, so `NM_MUMPS_test` passed while aborting before its checks
(themselves ineffective: `rval << ...`). Job 0 is now skipped without MPI too, and the
checks fixed (2026-12-03).
