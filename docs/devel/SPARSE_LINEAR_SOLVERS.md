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
