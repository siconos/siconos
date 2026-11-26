# MixedProblems: NSGS solver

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

## Stopping test and error

`iparam[SICONOS_MIXED_IPARAM_ERROR_EVALUATION]`:

* `LIGHT`: |z_k − z_{k−1}| / |z_k| < tol;
* `LIGHT_WITH_FULL_FINAL` (default): once the light error is below tol, the full error must
  also be below tol (otherwise the iterations go on);
* `FULL`: full error every `ERROR_EVALUATION_FREQUENCY` iterations.

The full error (`mixedProblem_compute_error`) is

    sqrt( sum_e |z_e − P_{K_e}(z_e − (w_e + correction_e))|^2 ) / |q|

with the unitary error functions of the single-model solvers (`fc2d_`, `fc3d_`,
`rolling_friction_{2,3}d_`, `plasticity_2d_unitary_compute_and_add_error`) and
z_e − P_C(z_e − w_e) for Von Mises. `info` is 0 if the stopping test is satisfied, 1 when
the maximum number of iterations is reached; on exit w = M z + q.

The natural map uses rho = 1: when M is badly scaled with respect to z (e.g. a compliance
matrix ~1e−7 and stresses ~1e4, footing problem of the Plasticity tests), the error mostly
measures w. The tests (`test/mixed_test_tools.h`) check the solutions with
rho = 1 / max_i M_ii.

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

* The Plasticity NSGS used to ignore the user tolerance (reset to 1e-4 by its registry
  `init`); fixed, see `PLASTICITY.md`. The footing problem of the Plasticity tests
  is still compared only through residuals in `mixed_problem_mohr_coulomb_test`.

## Tests (`numerics/src/MixedProblems/test`)

* `mixed_problem_simple_test`: M = I, friction 2D, Von Mises.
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
