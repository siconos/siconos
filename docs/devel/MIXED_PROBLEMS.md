# MixedProblems

Solvers: NSGS (`SICONOS_MIXED_NSGS`, `mixedProblem_NSGS`) and global semi-smooth Newton
(`SICONOS_MIXED_NSN`, `mixedProblem_NSN`), called through `mixedProblem_driver`.

`numerics/src/MixedProblems` solves problems that mix several nonsmooth models in one
linear system

    w = M z + q,   z = (z_b) blocks,   each block b = n_b elements of dimension d_b,

with, for each element e of a block,

| model (`MixedModelType`) | d | condition on (z_e, w_e) |
|---|---|---|
| `FRICTION_2D` | 2 | K_mu ∋ z_e ⊥ w_e + mu \|w_T\| e_N ∈ K_mu^* (Coulomb, De Saxcé) |
| `FRICTION_3D` | 3 | same, 3D cone |
| `ROLLING_FRICTION_2D` | 3 | rolling-friction cone (mu, mu_r) |
| `ROLLING_FRICTION_3D` | 5 | rolling-friction cone (mu, mu_r) |
| `DRUCKER_PRAGER` (Mohr–Coulomb) | 3 | K_eta ∋ z_e ⊥ w_e + theta \|w_T\| e_N ∈ K_eta^*, K_eta = {\|z_T\| <= eta z_N} |
| `VON_MISES` | 3 | z_e = P_C(z_e − w_e), C the plane strain cylinder {\|z_T\| <= sqrt(2/3) sigma_y} (default), the plane stress ellipsoid or a ball (see `PLASTICITY.md`) |

The conventions are those of the single-model solvers (fc2d, fc3d, rolling_friction,
plasticity_2d); in particular the Drucker–Prager block is the `plasticity_2d` cone problem
with the dilatancy coefficient theta.

## Construction, ownership, files and Python

* `mixedProblem_new_with_data(num_blocks, M, q)`, then for each block
  `mixedProblem_set_block` and the parameter setters (`_set_friction2d_params`, ...,
  `_set_druckerprager_cohesion`, `_set_vonmises_hypothesis`, `_set_stress_coordinates`).
* **Ownership:** M, q and the parameter arrays belong to the caller unless
  `MixedProblem::owns_data` = 1. In that case `mixedProblem_free` frees them; problems read
  from a file and problems created from Python own their data. Setting the parameters of a
  block again frees the previous model (and, when owned, its arrays).
* **Text files:** `mixedProblem_printInFile[name]` and
  `mixedProblem_newFromFile` / `_new_from_filename`. The format is `MIXED_PROBLEM 1`
  (`MixedProblem_io.c`): the blocks (model, rows, coordinates, Von Mises hypothesis,
  cohesion flag), M (`NM_write_in_file`), q and the parameters, written with `%.17g`, so the
  round trip is exact. Test `mixed_problem_io_test`.
* **Python** (`mixed_problems_pybind11.cpp`, test `numerics/python/tests/test_mixed_problems.py`):
  * `MixedProblem_new_with_data(nb, M, q)`: copies M (converted to column-major storage) and
    q; the problem owns its data;
  * the setters copy the arrays and check their sizes;
  * `MixedProblem_solver_options(problem, SICONOS_MIXED_NSGS | SICONOS_MIXED_NSN)`;
  * `MixedProblem_driver(problem, z, w, options=None)`, with z and w modified in place;
  * `MixedProblem_compute_error(problem, z, w, tol, options=None)`;
  * `MixedProblem_new_from_filename`, `MixedProblem_printInFilename`;
  * the problem is freed by `mixedProblem_free`.
* **Fixed on 2026-11-27:**
  * the Python binding copied M from C-ordered arrays, so a non-symmetric M was transposed;
  * the problem was released with `delete` although it is allocated with `malloc`;
  * the parameter copies leaked;
  * the default options left `iSize` / `dSize` at 0, so Python saw empty `iparam` / `dparam`.

## Stress coordinates and Von Mises hypothesis

The plasticity blocks (Drucker–Prager, Von Mises) may be given in Cartesian stress
coordinates, Mandel or Voigt notation (`mixedProblem_set_stress_coordinates`, field
`MixedProblemBlock::stress_coordinates`; cone coordinates by default). The strain rates are
then in the dual coordinates. A Von Mises block may be in plane stress
(`mixedProblem_set_vonmises_hypothesis`, field `Mixed_VonMises_model::hypothesis`; plane
strain by default). These are the options of the Plasticity problems, with the same
meaning; see `PLASTICITY.md`, "Cartesian stress coordinates" and "Plane stress: the ball
model".

`mixedProblem_driver` rewrites the problem once in the variables of the solvers
(`MixedProblem_change_of_variables.c`):

* on each element of these blocks, s_e = T y_e, with T = P^{-1} D
  (`mixedProblem_block_change_of_variables`, from `plasticity_2d_change_of_variables`):
  * P is the Cartesian → cone map;
  * D is the plane stress scaling, which maps the ellipsoid to a ball;
* T = I on the friction blocks and on the plasticity blocks in cone coordinates;
* M_y = T^T M T and q_y = T^T q; the warm start is mapped as y = T^{-1} z;
* the storage of M is kept: dense and sparse-block M (blocks aligned with the elements) are
  transformed in place on a copy, NM_SPARSE through products with a block-diagonal T;
* the blocks of the transformed problem are in cone coordinates, and the plane stress Von
  Mises blocks become balls (`PLASTICITY_VONMISES_BALL`);
* the solution is mapped back: z = T y, w = T^{-T} w_y.

`mixedProblem_NSGS` called directly on such a problem returns an error.
`mixedProblem_compute_error` accepts the problem in its own coordinates: the residual of
each transformed element is computed on (T^{-1} z_e, T^T w_e).

## Iteration (`mixedProblem_NSGS`)

One iteration is a Gauss–Seidel sweep over the blocks, in their order.

* **Friction 2D/3D, Drucker–Prager, Von Mises blocks**: sweep over the elements of the block,
  directly on the global M (dense, sparse or sparse-block). For element e (rows r..r+d−1):

      M_ee z_e + q_e + sum_{f != e} M_ef z_f

  with the z_f already updated (previous elements of the block and previous blocks).
  M_ee is obtained with `NM_extract_diag_block{2,3,5}` when r = d·(element number) (all
  previous elements of the same dimension), otherwise with the generic
  `NM_extract_diag_block`; the coupling with `NM_row_prod_no_diag{1x1,2,3}` /
  `NM_row_prod_no_diag`. The local solver of block b is chosen by
  `options->internalSolvers[b]` (optional; `numberOfInternalSolvers` = number of blocks,
  NULL entries for the defaults):

  | block | local solver ids | default |
  |---|---|---|
  | friction 2D | (none) | `fc2d_nsgs_local_solve`, exact enumeration of the 2D cases |
  | friction 3D | `PLASTICITY_2D_ONECONE_DRUCKERPRAGER_NSN`, `..._DRUCKERPRAGER_RETURN_MAPPING`, `SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnCone` (one step, rho = 1/M_ee(0,0)) | Newton |
  | Drucker–Prager | `PLASTICITY_2D_ONECONE_DRUCKERPRAGER_NSN`, `..._DRUCKERPRAGER_RETURN_MAPPING`, `PLASTICITY_2D_ONECONE_ProjectionOnCone` (one step) | Newton |
  | Von Mises | `PLASTICITY_2D_ONECONE_VONMISES_RETURN_MAPPING`, `..._VONMISES_FP`, `..._VONMISES_NSN`, `PLASTICITY_2D_ONECONE_ProjectionOnCone` (one step) | return mapping |

  * **Friction 3D:** the De Saxcé form of Coulomb friction,
    r ∈ K_mu ⊥ u + mu ||u_T|| e_N ∈ K_mu*, is the Drucker–Prager cone problem with
    eta = theta = mu. Its blocks therefore use the Drucker–Prager one-cone solvers
    (`plasticity_2d_DruckerPrager_semismooth_newton` / `_return_mapping`); before
    2026-11-27, only one projection step was done.
  * **Drucker–Prager:** before 2026-11-27, one projection step.
  * **Von Mises:** the solvers work on the cylinder, or on the ball for the plane stress
    blocks after the change of variables.
  * **Options:** the options of the Newton and fixed point (tolerance, line search, rho)
    are those of the Plasticity local solvers.

* **Rolling-friction blocks**: the block problem (dense diagonal block of M, q plus the
  coupling with the other blocks) is solved by `rolling_friction_{2,3}d_nsgs`.

With a sparse-block M, the SBM must have one diagonal block per element (block row number =
global element number, counted over the blocks in order); a rolling block must then have a
single contact (the coupling removes one SBM block).

The initial guess is the input z (warm start, e.g. the previous time step; before
2026-11-26 z was always reset to 0). Set z = 0 for a cold start.

## Global semi-smooth Newton (`mixedProblem_NSN`, `SICONOS_MIXED_NSN`)

The generalization of `PLASTICITY_2D_NSN` (`PLASTICITY.md`) to the blocks of a mixed problem
(`MixedProblem_NSN.c`). For each element e (dimension 2 or 3), with w = M z + q:

    Phi_e(z) = z_e − P_{K_e}(z_e − rho_e v_e(w_e))

* friction 2D: the 2D Coulomb cone, with v = w + mu |w_T| e_N. It is computed as the
  Drucker–Prager cone embedded in R³ (zero third component; the projection Jacobian is
  restricted to 2×2);
* friction 3D: the Drucker–Prager cone with eta = theta = mu (De Saxcé form);
* Drucker–Prager: K_eta with the dilatancy theta. The cohesion is handled by the translated
  cone, P_{K − a e_N}(y) = P_K(y + a e_N) − a e_N with a = c/eta, so M is not modified;
* Von Mises: cylinder or ball (plane stress blocks after the change of variables);
* rolling friction: not supported (use the NSGS).

The generalized Jacobian is H = (I − J_P) + blockdiag(J_P R G) M, a sparse matrix with the
sparsity of M, and the Newton direction is computed by a sparse LU. The globalization and
the options are those of `PLASTICITY_2D_NSN` (`PLASTICITY_NSN_*`):

* rho_e = 10 ||M_ee^{-1}||_2 for the full steps;
* full Newton steps, with rho multiplied by `PLASTICITY_NSN_RHO_FACTOR` (10). A watchdog
  goes back to the best iterate and switches to the merit function after 50 full steps, or
  after `MIXED_NSN_NO_PROGRESS` = 10 full steps without a new best error. With contacts
  coupled to plasticity (`mixed_problem_coupled_test`), the full steps with factor 10 cycle
  between active sets: 54 iterations before the no-progress test, 15 after it. With factor 1
  they converge in 5. On the FEM plasticity problems factor 10 stays the best (footing: 12
  iterations, against 15 with factor 1), so the default is kept;
* then a merit function: the QP objective when all the elements are associated (Von Mises,
  Drucker–Prager with theta = 0, friction with mu = 0) and M is symmetric; 1/2 ||Phi||²
  with Armijo and a Levenberg–Marquardt fallback otherwise.
  With the QP objective, when neither the Newton arc nor the projected gradient arc
  decreases f (round-off of f near the solution), the full projected Newton step is taken
  if it decreases `mixedProblem_compute_error` (2026-12-01, see `PLASTICITY.md`, "Full
  Newton step on the error").

The stopping test is `mixedProblem_compute_error`. Defaults
(`mixedProblem_NSN_set_default_solver_options`): 100 iterations, tolerance 1e-10.

`mixed_problem_nsn_test`:

| problem | Newton | reference | difference |
|---|---|---|---|
| friction 3D + friction 2D + Drucker–Prager + Von Mises, dense and sparse M | 5 iterations | mixed NSGS: 10 sweeps | ~6e-16 |
| friction 2D + Von Mises plane stress (Voigt) + Drucker–Prager with cohesion (Mandel) | 5 iterations | mixed NSGS: 9 sweeps | 4e-14 |
| FEM strip with a hole (Von Mises plane stress, 60 elements) | 6 iterations | `PLASTICITY_2D_NSN`: 7 | 1e-11 |
| FEM footing (Drucker–Prager with cohesion, 639 elements) | 12 iterations, 0.2 s | `PLASTICITY_2D_NSN`: 12 | 1e-12 |

## Stopping test and error

`iparam[SICONOS_MIXED_IPARAM_ERROR_EVALUATION]`:

* `LIGHT`: |z_k − z_{k−1}| / |z_k| < tol;
* `LIGHT_WITH_FULL_FINAL` (default): once the light error is below tol, the full error must
  also be below tol (otherwise the iterations go on);
* `FULL`: full error every `ERROR_EVALUATION_FREQUENCY` iterations.

The full error (`mixedProblem_compute_error`) is the scaled natural-map error shared by the
friction and plasticity problems (`NATURAL_MAP_ERROR.md`), on the product of the sets K_e of
the blocks:

    F_e = r_e − P_{K_e}(r_e − rho_e v_e),   rho_e = 1/||M_ee||_F,

* r_e = z_e (+ c/eta e_N for a Drucker–Prager cohesion), v_e the modified rate
  (w + mu ||w_T|| e_N for friction, w + theta ||w_T|| e_N for Drucker–Prager,
  w + mu ||w_T|| + mu_r ||w_R|| for rolling friction, w for Von Mises);
* K_e: cone (friction, Drucker–Prager), rolling cone, Von Mises cylinder (plane strain) or
  ball (plane stress in the scaled variables);
* the scale of each block combines ||r_e|| and ||rho_e v_e|| (reference |Mz| + |q| for v),
  with a safeguard relative to the problem (see `NATURAL_MAP_ERROR.md`);
* the transformed plasticity blocks (Cartesian coordinates, plane stress) are measured in
  the variables of the solvers: r_e = T^{-1} z_e, v_e = T^T w_e, reference
  |T^T Mz| + |T^T q|, rho_e = 1/||T^T M_ee T||_F (not cached).

z and w have different units in a mixed problem (forces and velocities, stresses and
strain rates). With rho_e, the error does not depend on the units of w; it is relative to
each block. Both are checked by `test_error_scaling` in `mixed_problem_friction_test`, and
the error equals `plasticity_2d_compute_error` on a single plasticity block
(`mixed_problem_plasticity_coordinates_test`).

Options: `iparam[SICONOS_MIXED_IPARAM_SCALING_NORM / _SCOPE / _REDUCTION / _RHO]`, aliases
of `NATURAL_MAP_ERROR_IPARAM_*` (24, 25, 26, 30), values `NATURAL_MAP_ERROR_*`:

| option | values |
|---|---|
| norm | `EUCLIDEAN` (default); `NO`: absolute error |
| scope | per block (default), whole vector |
| reduction | `MIXED` (default), `MEAN`, `MAX` |
| rho | `BLOCK` (default, per element), `ONE`, `GLOBAL` (min_e rho_e) |

Before 2026-11-27 the error was sqrt(sum_e ||F_e(rho = 1)||²) / ||q||. On compliance
problems (footing: ||sigma|| ~ 5e3, ||w|| < 4e-4) it mostly measured w.

`info` is 0 if the stopping test is satisfied, 1 when the maximum number of iterations is
reached; on exit w = M z + q.

## Fixes (2026-11-23)

* The coupling with the other blocks was subtracted from q instead of added.
* The diagonal blocks and the local w used row-major indexing (transposed products for a
  non-symmetric M).
* Blocks with several elements only solved the first element (Drucker–Prager, Von Mises,
  friction 3D) or used wrong offsets (friction 2D).
* `info` was always 0 and the error used for Drucker–Prager / Von Mises was |w|.
* Rolling-friction local problems had dimension 2/3 instead of 3/5; the 2D local solver
  options were missing (NULL) and the 3D ones leaked.
* The whole diagonal block of each block was copied (dense) at each iteration; the element
  sweep now works on the global M.

## Known problems

* Rolling-friction blocks: only the NSGS (block solved by the rolling-friction NSGS); not in
  the global Newton, and no change of variables or scaling specific to them (their error
  uses w scaled by rho_e).
* With a sparse-block M, the SBM must have one diagonal block per element.
* The parameter arrays of a problem that does not own its data must outlive it.

## Tests (`numerics/src/MixedProblems/test`)

* `mixed_problem_simple_test`: M = I, friction 2D, Von Mises.
* `mixed_problem_coupled_test`: manufactured solutions of a coupled problem, built from the
  definitions of the laws: friction 2D/3D contacts (open, stick, slide), Drucker-Prager
  (Mandel coordinates, dilatancy, cohesion; elastic or plastic) and plane stress Von Mises
  (Voigt coordinates; uniaxial, equibiaxial, pure shear, elastic). It uses a non-symmetric M,
  dense and sparse, and checks that NSGS and Newton recover z and w (relative 1e-10).
* `mixed_problem_io_test`: write / read of a problem with all the models (dense and sparse
  M), same solution.
* `mixed_problem_nsn_test`: global Newton vs NSGS and vs `PLASTICITY_2D_NSN` (see above).
* `mixed_problem_mohr_coulomb_test`: analytic solutions (M = I, theta = 0 and theta = eta),
  coupled non-symmetric cones (one block per cone / one block), footing problem of the
  Plasticity tests (100 cones), friction 2D + Mohr–Coulomb.
* `mixed_problem_friction_test`: friction 2D/3D blocks with several contacts (one block vs
  one block per contact), dense vs sparse M, blocks of different dimensions, rolling
  friction 2D/3D, warm start.
* `mixed_problem_plasticity_coordinates_test`:
  * one plasticity block (Von Mises plane stress in Voigt and Mandel, Von Mises plane
    strain in Mandel, Drucker–Prager with dilatancy and cohesion in Mandel and Voigt), with
    dense, sparse-block and sparse M: same stress and strain rate as `plasticity_2d_driver`
    (~1e-14) and `mixedProblem_compute_error` in the coordinates of the problem;
  * friction 2D + Von Mises plane stress (Voigt) + Drucker–Prager (Mandel), non-symmetric
    M: natural-map residual written again in the test from the definitions of the
    coordinates, plane stress yield condition, dense vs sparse M, warm start in Cartesian
    coordinates.
