# Sparse linear solvers of numerics

The sparse matrices of numerics (`NM_SPARSE`) carry the id of their linear solver,
`NSM_linearSolverParams(A)->solver` (`NSM_linear_solver`, `NumericsSparseMatrix.h`), used
by `NM_LU_factorize`, `NM_LU_solve`, `NM_LU_solve_matrix_rhs`, `NM_gesv_expert`, the
Cholesky / posv and LDLT functions.

| id | library | license | build | LU | Cholesky, LDLT |
|---|---|---|---|---|---|
| `NSM_CSPARSE` | CXSparse | LGPL-2.1+ | always | `cs_lu` | CSparse |
| `NSM_KLU` | KLU (SuiteSparse) | LGPL-2.1+ | found with SuiteSparse (`SICONOS_HAS_KLU`) | yes | CSparse |
| `NSM_UMFPACK` | UMFPACK (SuiteSparse) | GPL-2.0+ | `WITH_UMFPACK` (OFF) | yes | CSparse |
| `NSM_SUPERLU` | SuperLU 7 | BSD | `WITH_SUPERLU` | yes | CSparse |
| `NSM_MUMPS`, `NSM_MKL_PARDISO`, `NSM_SUPERLU_MT` | | | `WITH_*` | yes | (their own) |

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

## MUMPS settings (2026-12-03)

Set by numerics on each MUMPS instance after its initialization
(`NM_MUMPS_set_numerics_params`, `src/linalg/optional/NM_MUMPS.{h,c}`):

- **Ordering** `ICNTL(7)` = `NM_MUMPS_DEFAULT_ORDERING` = 0 (AMD), in all the MUMPS paths
  (LU, gesv, posv, Cholesky, LDLT). It was 3 (SCOTCH) in LU, Cholesky and LDLT, and the
  MUMPS default (7, automatic) elsewhere. A MUMPS built without SCOTCH and METIS (e.g. the
  conda `mumps-seq` used for the test, sequential, Accelerate) falls back to PORD, which
  took 98 % of the time: `gfc2d_TEST_NSN_COLLECTION_1` (2 008 factorizations, n up to
  9 000) 279 s with SCOTCH requested, 286 s PORD, 274 s automatic, 7.1-7.2 s with AMD, AMF
  or QAMD (same iterations and results; CSparse 0.8 s: the analysis is redone at each
  factorization). Change it per matrix with `NM_MUMPS_set_icntl(A, 7, ...)`.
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
