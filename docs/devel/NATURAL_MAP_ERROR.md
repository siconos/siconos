# Projections on convex sets and the natural-map error

Code: `numerics/src/tools/convex_sets/`. Theory of the scaled error on second-order cones:
`docs/devel/Error_SOC_natural_map.tex`.

## 1. Why

Most problems of numerics are complementarity problems over a product of closed convex sets
`K = K_0 x ... x K_{m-1}`:

| problem                         | set of one block                         | dual variable v (before rho)            |
|---------------------------------|------------------------------------------|-----------------------------------------|
| LCP                             | orthant R+                               | w = Mz + q                              |
| Relay                           | box [lb, ub]                             | w                                       |
| FC2D / FC3D, GFC2D / GFC3D      | friction cone K_mu (2D, 3D)              | u + mu ‖u_T‖ e_N (De Saxcé)             |
| Tresca                          | R+ x B(0, R)                             | u                                       |
| Rolling friction (2D, 3D)       | rolling cone (dim 3, 5)                  | u + (mu ‖u_T‖ + mu_r ‖u_R‖) e_N         |
| Plasticity Drucker-Prager       | cone K_eta (cone coordinates)            | w + theta ‖w_T‖ e_N (dilatancy)         |
| Plasticity Von Mises (plane strain) | cylinder R x B(0, sqrt(2/3) sigma_y) | w                                       |
| Plasticity Von Mises (plane stress) | ball B(0, sigma_y) (scaled variables) | D w                                    |
| MixedProblem                    | product of the above                     | per block                               |

Their errors are all built on the natural map `F(r, v) = r - P_K(r - v)` and a scaling. Before
this refactoring each problem had its own copies of the projection (2D cone written twice in
fc2d, 3D cone inlined in fc3d, Von Mises cylinder and ball in Plasticity, box in Relay), of the
norm/reduction dispatch (fc2d, fc3d, plasticity: three identical 4 x 3 switches, plus two
per-cone variants) and of the per-cone / per-vector loops. They now differ only by the set `K`
and by the computation of `v`, which stays in each problem.

## 2. Layout

| file                         | content                                                               |
|------------------------------|-----------------------------------------------------------------------|
| `projection_orthant.{h,c}`   | `orthant_projection`, `box_projection`, diagonal Jacobians            |
| `projection_ball.{h,c}`      | `ball_projection`, `cylinder_projection` (R x B), `positive_cylinder_projection` (R+ x B), Jacobians |
| `projection_soc.{h,c}`       | `soc_projection_2d/_3d`, `soc_projection` (any dim), `soc_dual_projection_3d`, `soc_projection_jacobian_3d`, `soc_projection_3d_stack` |
| `projection_rolling_cone.{h,c}` | `rolling_cone_projection` (5D), `rolling_cone_2d_projection`, `rolling_cone_projection_jacobian` |
| `convex_set.{h,c}`           | `ConvexSet` (type, block dim, number of blocks, per-block parameters p1, p2), `convex_set_project_block` (inline dispatch), `convex_set_projection_jacobian_block`, `convex_set_natural_map(_block)` |
| `natural_map_error.{h,c}`    | scaling options (norms, scopes, reductions), `natural_map_error_norm/_scale`, `natural_map_error` and the accumulate/finalize API for products of sets |

Renamed (no compatibility headers; nothing outside numerics used them):

| old (`linalg/`)                           | new (`tools/convex_sets/`)                    |
|-------------------------------------------|-----------------------------------------------|
| `projectionOnCone(r, mu)`                 | `soc_projection_3d(r, mu)`                    |
| `projectionOnDualCone(u, mu)`             | `soc_dual_projection_3d(u, mu)`               |
| `projectionOnSecondOrderCone(r, mu, n)`   | `soc_projection(r, mu, n)` (now any n; was n = 3 only, exit otherwise) |
| `subdifferentialProjectionOnCone(H, r, mu)` | `soc_projection_jacobian_3d(H, r, mu)`      |
| `projectionOnConeVector(nc, r, mu, work)` | `soc_projection_3d_stack(nc, r, mu, work)`    |
| `naturalMapOnCone`, `naturalMapOnConeVector` | `convex_set_natural_map_block`, `convex_set_natural_map` (v = rho u given by the caller) |
| `projectionOnDisk(r, R)`                  | `ball_projection(r, 2, R)`                    |
| `projectionOnCylinder(r, R)`              | `positive_cylinder_projection(r, 3, R)`       |
| `projectionOnGeneralCylinder(r, R, n)` (empty stub) | `positive_cylinder_projection(r, n, R)` |
| `projectionOnRollingCone`, `projectionOn2DRollingCone`, `projectionOnDualRollingCone`, `subdifferentialProjectionOnRollingCone`, `display_status_rolling_cone` | `rolling_cone_projection`, `rolling_cone_2d_projection`, `rolling_cone_dual_projection`, `rolling_cone_projection_jacobian`, `rolling_cone_projection_status_display` |
| `PROJCONE_DUAL/INSIDE/BOUNDARY`           | `SOC_PROJECTION_POLAR/INSIDE/BOUNDARY` (same values) |
| `PROJRCONE_*`                             | `ROLLING_CONE_PROJECTION_*`                   |
| `SOC_scaling.h`: `SOC_norm_*`, `SOC_scaling_*`, `SOC_geom_scaling_*`, `SOC_mixed_scaling_*` (16 functions) | `natural_map_error_norm(norm, x, m, dim, mu, alpha)`, `natural_map_error_scale(norm, reduction, x, y, m, dim, mu, alpha)` |
| `project_on_box` (Relay_Solvers.h)        | `box_projection(x, n, lb, ub)`                |
| `plasticity_2d_scaling`                   | `natural_map_error_scale`                     |

The Plasticity functions `plasticity_2d_projectionOnVonMises(Ball)`,
`plasticity_2d_vonMises_projection_jacobian` and
`plasticity_2d_DruckerPrager_projection_jacobian` are kept as thin wrappers (Von Mises radius,
return values 1 inside / 0 outside).

## 3. The error

For a stack `K` of `m` blocks, `r` the primal variable, `v` the modified dual variable (De
Saxcé, dilatancy, change of variables), `vref` its reference and `rho` the balance of the
units (sections 3.1, 3.2):

```
F_i = r_i - P_{K_i}(r_i - rho_i v_i)
NO           : ‖F‖
PER_BLOCK    : sqrt( sum_i ‖F_i‖^2 / sigma(r_i, rho_i v_i)^2 )
PER_VECTOR   : ‖F‖ / sigma(r, rho v)
‖y‖ in sigma : max(‖y‖, ‖rho vref‖)          (vref = |Mz| + |q|, see 3.2)
sigma(x, y)  : MIXED max(s_min, ‖x‖ + ‖y‖)                  (default)
               MEAN  sqrt(max(s_min, ‖x‖) max(s_min, ‖y‖))
               MAX   min(max(s_min, ‖x‖), max(s_min, ‖y‖))     = 1 / max of the two relative errors
s_min        : delta * max_j (‖r_j‖ + rho_j max(‖v_j‖, ‖vref_j‖)), delta = 1e-8 by default
               (1 for delta < 0: the former absolute safeguard), floor sqrt(DBL_MIN)
block norms  : EUCLIDEAN ‖x‖, CONE |x_N| + ‖x_T‖, CONE_MU |x_N| + mu ‖x_T‖ (mu = p1 for
               cones, 1 for the other sets), CONE_WEIGHTED sqrt(x_N^2 + alpha ‖x_T‖^2)
stack norms  : sum of block norms (CONE, CONE_MU), sqrt of sum of squares (EUCLIDEAN, WEIGHTED)
```

Options, the same indices for all the problems:

| index | meaning | values |
|---|---|---|
| `iparam[24]` | norm | `NATURAL_MAP_ERROR_NORM_*` (`EUCLIDEAN` = 0, `NO` = 1, `CONE` = 3, `CONE_MU` = 5, `CONE_WEIGHTED` = 6) |
| `iparam[25]` | scope | `PER_BLOCK` = 0, `PER_VECTOR` = 1 |
| `iparam[26]` | reduction | `MIXED` = 0 (default), `MEAN` = 1, `MAX` = 2 (renumbered 2026-11-30: set them by name) |
| `iparam[30]` | balance rho | `NATURAL_MAP_ERROR_RHO_BLOCK` = 0 (rho_i = 1/‖M_ii‖_F), `ONE` = 1, `GLOBAL` = 2 (min over the blocks) |
| `dparam[5]` | alpha of `CONE_WEIGHTED` | |
| `dparam[30]` | safeguard delta | 0: default (1e-8), > 0: delta, < 0: absolute safeguard 1 |

The `SICONOS_FRICTION_3D_SCALING_*`, `SICONOS_FRICTION_2D_SCALING_*` and
`PLASTICITY_SCALING_*` enumerators are aliases with unchanged values.
`natural_map_error_scaling(options, defaults)` reads them; `OPTIONS_PARAM_SIZE` is 32 (was 30)
for `iparam[30]`. Plasticity keeps its own balance `iparam[PLASTICITY_SCALING_RHO]` (27),
computed in the variables of its solvers, and passes `rho = NULL`.

Defaults (zero-initialized options, and `options == NULL`): Euclidean norm, per block,
`MIXED`, rho per block, delta = 1e-8, for every problem. See section 6 for the choice.

API:

```c
/* v = Mz + q and its reference |Mz| + |q| (Mz given on input, overwritten by the reference) */
natural_map_error_affine_terms(n, Mz, q, w);
/* rho_i = 1/||M_ii||_F per block (index: block starts, or NULL for blocks of size dim) */
const double* rho = natural_map_error_rho(M, nblocks, dim, index, scaling.rho_mode, buffer);
double e = natural_map_error(&scaling, &K, r, v, vref, rho); /* both passes */
```

In a `compute_error` with options, use `natural_map_error_rho_cached(options, M, ...)` (or
`globalFrictionContact_compute_error_rho_cached`) so that rho is computed once per driver
call.

`fc3d_compute_complementarity_error(nc, r, u, u_ref, rho, mu, &scaling, work, tmp)` (and the
fc2d one) take the reference, rho and the scaling.

A product of sets of different types (MixedProblem, cohesive, SOCLCP with cones of different
sizes) uses one `NaturalMapErrorSum`:

```c
NaturalMapErrorSum sum;
natural_map_error_init(&sum);
/* first pass: max of the block scales, for the relative safeguard */
natural_map_error_scale_add(&scaling, &K_friction, r_f, v_f, vref_f, rho_f, &sum);
natural_map_error_scale_add(&scaling, &K_plasticity, r_p, v_p, vref_p, rho_p, &sum);
/* second pass: residuals */
natural_map_error_add(&scaling, &K_friction, r_f, v_f, vref_f, rho_f, &sum);
natural_map_error_add(&scaling, &K_plasticity, r_p, v_p, vref_p, rho_p, &sum);
double e = natural_map_error_value(&scaling, &sum);
```

The norms are accumulated (sums or sums of squares) so that PER_VECTOR is the scale of the
whole product.

### 3.1 Balance of the units: rho

`r` (reaction, stress) and `v` (velocity, strain rate) have different units: with rho = 1,
`F = r - P_K(r - v)` subtracts a velocity from a reaction and any scale built from ‖r‖ and ‖v‖
depends on the units. With rho_i = 1/‖M_ii‖_F (diagonal block of the matrix giving `v`),
rho_i v_i is the reaction producing v_i through the diagonal block: the error is unchanged
under (kappa M, kappa q), and the zeros of the natural map are the same for any rho > 0.

For the global problems the matrix is the Delassus W = H^T M^{-1} H, approximated by
H^T diag(M)^{-1} H (`globalFrictionContact_compute_error_rho`).

### 3.2 Attainable accuracy: the reference of v

`v = Mz + q` is computed with an error eps (|M||z| + |q|), which does not vanish when `v`
does. At a solution, `v_i = 0` in every sticking block; without a reference, a scale built from
‖v_i‖ cannot be reached. `vref = |Mz| + |q|` (|H^T u| + |b| for the global problems) gives the
size of the terms `v` is computed from.

## 4. Changes of the error definitions

**Refactoring** (no change of definition): round-off only — `r - (u + mu ‖u_T‖ e_N)` instead
of `(r - u) - mu ‖u_T‖`, stack norms by accumulated squares instead of `cblas_dnrm2`, Von
Mises `sqrt` instead of `hypot`; fc3d old/new errors agree to 1.3e-15 (relative). Fixes:
Tresca projection for `r_N < 0` (the old code put `r_T` on the boundary even when
`‖r_T‖ < R`), `projectionOnGeneralCylinder` (empty), `projectionOnSecondOrderCone` (dim 3
only), `mcp_old_compute_error` (inequality rows), safeguarded MIXED scale.

**Harmonization** (definitions changed, 2026-11-27):

| problem | before | now |
|---|---|---|
| FC3D, FC2D | scaled natural map, rho = 1 | + rho, + vref |
| GFC3D | primal/max(‖q‖,‖Mv‖,‖Hr‖) + scaled complementarity | + rho, + vref (‖H^T v‖ + ‖b‖) |
| GFC2D | (primal + scaled complementarity) / max(‖q‖,‖Mv‖,‖Hr‖): complementarity divided twice | as GFC3D |
| MixedProblem | √Σ‖F_e‖² / ‖q‖ | scaled natural map on the product, rho, vref |
| Rolling 2D, 3D | ‖F‖ / max(norm, ‖r‖, ‖u‖) (2D: / norm) | scaled natural map, rho, vref |
| Cohesive | ‖F‖ / max(norm, ‖r‖, ‖u‖) | scaled natural map (tangential part of the cohesive points, as before), rho, vref |
| Tresca, LCP | ‖F‖ / ‖q‖ | scaled natural map, rho, vref |
| Relay, SOCLCP | ‖F‖ / (‖q‖ + 1) | scaled natural map, rho, vref |
| MCP | orthant min-map by hand | same definition, on the orthant code |
| Plasticity | scaled, rho_e | + vref |

Not changed: MLCP (not a natural map: sum of `z_i w_i` and negative parts relative to
`1 + ‖q‖`), the global rolling problem, `fc3d_compute_error_velocity`, the per-contact helpers
`*_unitary_compute_and_add_error` used by the local errors of the Gauss–Seidel solvers
(absolute, rho = 1).

**Defaults (2026-11-30):** MIXED, per block, rho per block, reference, safeguard relative
(delta = 1e-8) for all the problems. Effect on the tests (all pass):

| test | change | classification |
|---|---|---|
| fc3d NSGS (collections 1, 2, freeze), ADMM (1, 2): Capsules-*.dat | now fail (marked) | forces < 1e-1, lightly loaded contacts not converged relative to their own force within the budget (Capsules-i122: 2.8e-5 after 20000 sweeps, per vector 6.6e-9); the former error was absolute |
| fc3d PROX, BoxesStack1 | fails (marked), budget 10^4 | stalls at 1.2e-7 > 1e-8 (10^6 iterations, 420 s) |
| rolling ADMM (rockfall_14, rockfall_21, spheres_pile) | now fail (marked) | the former error accepted iterates far from a solution (scaled error > 5e-2 after 20000 iterations; spheres_pile forces ~1e-4) |
| rolling NSGS rockfall_21 | now fail (marked) | converges in ~1100 sweeps, budget 1000 |
| rolling NSGS spheres_pile (2, 11) | now succeed | expectation removed |
| cohesive NSGS diamond_sphere_sphere_pack, tol 1e-4 | now fail (marked), read-file test accepts MAX_ITER | hyperstatic problem, NSGS stalls at ~1.7e-4 |
| soclcp_test1 | tolerance 1e-16 → 1e-14 | below the floor of a relative error |
| plasticity_2d_nsn_test, FEM footing | recheck tolerance 1e-8 | solver error 2e-15 in its variables; recomputed on the original problem: 2e-9 = round-off of the back-transformation divided by delta (floor eps/delta) |
| FCLIB fc3d NSGS, Capsules-i125-1213 (default local solver, NSN_GP) | budget 1000 → 10000 | converges in ~2300 sweeps (3e-6) |
| FCLIB gfc3d ADMM, Spheres-i099-356-679 (default, residual balancing rho) | tolerance 1e-12 → 1e-10 | converged to round-off (residuals 1e-14, per vector 1e-16); floor of the per-contact error 1.2e-12, 5.2e-12 |
| FCLIB gfc3d ADMM, spheres-in-a-box-98 (scaled residual balancing) | budget 10000 → 30000 | 1e-4 after 10000 iterations (per vector 9e-7), 4e-7 after 20000 |
| formula tests (vectorized, 2D, plasticity) | use delta = -1, rho = 1, or the kernel as reference | they check the norms/reductions |

Fixed while doing it: 0/0 (NaN) when all the blocks vanish (s_min underflowed; MultiBodyTest
aborted at its first step).

**Cost:** rho depends only on the matrix: it is computed once per driver call and stored in
the options (`SolverOptions.errorData`, `natural_map_error_cache_begin/_end` called by the
drivers fc3d, fc2d, gfc3d, gfc2d, soclcp, rolling 2D/3D, cohesive, mixed; keyed by M, H and
the number of blocks; nested driver calls share it; a solver called directly, or LCP/Relay
whose `compute_error` has no options, computes it at each evaluation). For NM_SPARSE the
diagonal blocks already extracted by the solver (`M->sparse_block`, NSGS) are read; otherwise
one O(nnz) pass over the CSC. With the cache the error costs 1.1–2.7 matrix-vector products
(1.1–2.2 with rho = 1; 4–5 for NM_SPARSE when rho was recomputed at each evaluation).

## 5. Adding a set

1. Write the projection (and its Jacobian) in a `projection_<set>.{h,c}` file.
2. Add a `CONVEX_SET_<SET>` type and its case in `convex_set_project_block`,
   `convex_set_projection_jacobian_block`, and in `cone_coefficient` of `natural_map_error.c`
   if the CONE_MU norm should weight it.
3. In the problem: build `v`, its reference (`natural_map_error_affine_terms`), rho
   (`natural_map_error_rho`), a `ConvexSet`, call `natural_map_error`.

## 6. Goals and choice of the reduction

Theory and examples: `Error_SOC_natural_map.tex`, sections "Goals of a Stopping Error" to
"Recommended Error". Summary:

**Goals.** A stopping error should (G1) vanish exactly at the solutions; (G2) be invariant to
the scale of the data (W, lambda q); (G3) be invariant to the units (kappa W, kappa q); (G4)
be attainable: its floating-point floor at the solution is O(eps), so any tolerance well above
eps can be reached; (G5) be reliable: r and v accurate to tol relative to their natural scale
in every block; (G6) mean the same for all the problems, global and local formulations, and
local solvers; (G7) cost O(n).

**MAX is not attainable.** At a solution, complementarity makes one variable of each block
vanish (v_i = 0 when sticking, r_i = 0 when separated). Its own scale is max(1, 0) = 1, so the
MAX scale min(max(1, ‖r_i‖), max(1, ‖v_i‖)) is 1 and the error of the block is absolute: its
floor is eps (‖(Wr)_i‖ + ‖q_i‖), large for large data (relay1: 8.6e-8 for LEMKE; footing:
stalls at 2e-12). The cases where MAX "correctly flags" the smaller variable
(tex examples 2–8) are iterates far from a solution, in a common unit. MAX remains useful as a
diagnostic of iterates, not as a stopping test.

**rho_i = 1/‖W_ii‖ puts r and v in the same unit.** It is the same as rescaling the rows of
the problem block by block (a cone automorphism, same solutions) and measuring with rho = 1.
After the balance, the larger of ‖r_i‖ and rho_i ‖v_i‖ is the size of the block, which removes
the objection to MIXED (dominated by the larger variable).

**Rescaling before the solve versus rho in the error.** They play different roles: balancing
the problem (`SICONOS_FRICTION_3D_RESCALING`) changes the conditioning seen by the solver; rho
only changes the stopping test, and must be computed on the original problem so that a
tolerance means the same whatever the solver does internally. Only block-scalar scalings
commute with the cones; an anisotropic scaling (normal vs tangential) changes the cone.

**Recommended:** per block, MIXED with rho and vref,

    e = sqrt( sum_i ‖F_i‖² / s_i² ),  s_i = max(s_min, ‖r_i‖ + rho_i max(‖v_i‖, ‖vref_i‖)),

which satisfies (G1)–(G7), with s_min = delta max_j s_j. **Decision (2026-11-30): it is the
default everywhere, with the strict delta = 1e-8** (each block relative to its own size, also in
the kernel simulations; simulations may need more solver iterations). The price of the strict
delta is a floor ~eps/delta on blocks lighter than delta times the largest (round-off coming
from the other blocks). Open points: the local solvers of the Gauss–Seidel methods
(`*_unitary_compute_and_add_error`, absolute, rho = 1) should use the same definition on their
one-block problem (G6); cache of rho per solve.

## 7. Local errors of the Gauss–Seidel solvers (goal G6)

The local (one-block) solvers of the NSGS methods measured their convergence in several ways:
‖F_i‖ / ‖q_loc‖ (FC3D one-contact Newton, `compute_local_error`), absolute residuals (Newton
internal residual, projection with local iterations, the `*_unitary_compute_and_add_error`
helpers of FC2D, rolling, Von Mises, SOCLCP), and the scaled error of the Drucker–Prager local
solvers (`plasticity_2d_DruckerPrager_local_scaled_error`). The local tolerance, set by NSGS
from the global error (strategy ADAPTIVE: error / 10, floored at tol / n_c), therefore meant
different things, and the NSGS filter (discard a local solution whose residual is > 1) was
meaningful only for a bounded relative error.

**Definition.** The one-block problem of block i is v_i = W_ii r_i + q_loc,
q_loc = q_i + Σ_{j≠i} W_ij r_j. Its error is the global one restricted to the block:

    e_i = ‖F_i‖ / s_i,  F_i = r_i − P_{K_i}(r_i − rho_i v_i),
    s_i = max(s_min, ‖r_i‖ + rho_i max(‖v_i‖, ‖vref_i‖)),
    rho_i = 1/‖W_ii‖_F,  vref_i = |W_ii r_i| + |q_loc|,

with v_i shifted as in the global errors (De Saxcé, dilatancy, rolling terms) and the default
scaling (Euclidean, MIXED). `natural_map_error_block` (`natural_map_error.h`) computes it; each
problem has a thin wrapper building v_i (`fc3d_local_error`, ...).

**Consistency.** The local and global errors of a block differ only by their reference:
|W_ii r_i| + |q_i + Σ_{j≠i} W_ij r_j| locally, |Σ_j W_ij r_j| + |q_i| globally. Neither bounds the
other (W_ii r_i = 5 with a coupling −5 gives 10 locally and 0 globally), so local convergence of
every block does not guarantee the global tolerance: the global error evaluated by NSGS stays
the stopping test. Without coupling (block-diagonal W) they coincide: sqrt(Σ e_i²) is the
global error (checked by `tools_natural_map_error_properties`). With MIXED, e_i ≲ 1, so that the
filter threshold 1 means "the local solve did not improve anything".

**Safeguard.** s_min = delta max_j s_j needs the scale of the whole problem. The local options
carry it (`dparam[NATURAL_MAP_ERROR_DPARAM_LOCAL_SMIN]` = 31, set by NSGS from the last global
evaluation); 0 gives the floor sqrt(DBL_MIN) (purely relative).

**Choices.** The Newton internal residual still drives the Newton steps; the local error is used
for the acceptance (keep or discard a local solution, hybrid strategy) and is the residual
reported to NSGS. ADAPTIVE remains the default local tolerance; tau / sqrt(n_c) will be an
option (exact only without coupling, see above).

**Done (steps 1–2, 2026-11-30):** `natural_map_error_block`, `fc3d_local_error`. FC3D one-contact
Newton: `compute_local_error` (acceptance in the hybrid strategy, reported residual) uses it;
the Newton steps still stop on their internal residual; the local error of the verbose prints is
evaluated only when printed (it was evaluated at every Newton iteration, also before).
Projection with local iterations (PLI): a fixed number of local iterations, 2 by default (was
1000 with a loop test; the rolling 2D NSGS, which creates its local solver with the FC3D PLI
identifier, keeps 1000 for its own projection). The loop tests the error of the local problem
only when more than 2 iterations are allowed: with 2 it never stops earlier and its evaluations
cost 20–30 % of NSGS; with more (the PLI fallback of the hybrid Newton, 100 iterations; tests
setting 10) it stops as soon as the contact is solved (without the test the hybrid Newton was 2
times slower on KaplasTower). The error of the
local problem is the reported residual, computed only when the caller reads it
(`iparam[NATURAL_MAP_ERROR_IPARAM_LOCAL_RESIDUAL]` = 31 of the local options, set by the NSGS
solvers when their local-solution filter is on, and by a direct call of PLI); otherwise -1. The local scaling is the default
one (the local options use their slots 24–26 for their own parameters); s_min from
`dparam[NATURAL_MAP_ERROR_DPARAM_LOCAL_SMIN]`, not set by NSGS yet (step 4).

Measurements (NSGS, tol 1e-5, at most 10000 sweeps, best of 3; before = commit 89f9314c2):

* the local error costs 42 ns per call (28 ns for the former ‖F‖/‖q_loc‖);
* Newton local solvers (hybrid default, NSN_GP): same sweeps and final errors, 7–22 % faster
  (no evaluation in the prints); RockPile with the hybrid: 6.6e-3 instead of 1.9e-2;
* PLI with the local error as loop test and 1000 local iterations: NSGS keeps the default local
  tolerance (strategy GIVEN_VALUE, 1e-14), so every contact is solved almost exactly at every
  sweep: 3.5–8 times more per call, 3 to 13 times slower overall, no consistent gain;
* PLI with a cap of local iterations (time, before → cap 2): Capsules-i100 0.14 → 0.27 s,
  -i101 0.037 → 0.045 s, -i122 not solved → solved in 6407 sweeps (0.23 s), BoxesStack1
  0.29 → 0.085 s (error 7.6e-5 → 2.9e-5), KaplasTower 0.50 → 0.30 s, RockPile 4.1 → 0.70 s
  (error 1.6e-2 → 9.1e-4). Cap 1 stalls (i100, i122, KaplasTower); caps ≥ 5 drift back to the
  cost of exact local solves; cap 3 misses i122;
* PLI with 2 iterations, error test in the loop vs fixed 2 iterations without evaluation: same
  sweeps and errors, the latter 20–30 % faster. Final (before → after): Capsules-i100
  0.14 → 0.23 s, -i101 0.037 → 0.034 s, -i122 not solved → 0.17 s, BoxesStack1 0.29 → 0.056 s
  (7.6e-5 → 2.9e-5), KaplasTower 0.50 → 0.23 s, RockPile 4.1 → 0.50 s (1.6e-2 → 9.4e-4);
* local solvers compared (NSGS, tol 1e-5, ≤ 10000 sweeps; time, `max` = sweeps exhausted):

  | problem | NSN | NSN_GP | hybrid (default) | PLI (2) | ProjectionOnCone |
  |---|---|---|---|---|---|
  | Capsules-i100 | 0.074 s | 0.076 s | 0.153 s | 0.232 s | max (0.66) |
  | Capsules-i101 | max (0.13) | 0.046 s | 0.090 s | 0.036 s | max (0.84) |
  | Capsules-i122 | max (3.5e-5) | max (3.5e-5) | max (3.5e-5) | **0.172 s** | max (0.69) |
  | BoxesStack1 | max, 7.6e-5 | max, 7.6e-5 | max, 7.6e-5 | max, **2.9e-5** | max, 1.3e-4 |
  | KaplasTower | 0.308 s | 0.281 s | 0.393 s | 0.235 s | **0.163 s** |
  | RockPile | max, 0.26 | max, 9.7e-3 | max, 1.1e-2 | max, **9.3e-4** | max, 1.7 |

  QUARTIC aborts on these problems (also before these changes);
* adaptive local tolerance (strategy ADAPTIVE: error / 10): close to cap 2 for PLI, but for the
  Newton local solvers it multiplies the sweeps (KaplasTower hybrid 1947 → 5430, NSN_GP
  Capsules-i100 4577 → 10000) while the final error is far below the tolerance: NSGS stops on
  the incremental error, which stays high when the local solves are loose. Not the default;
  the stopping test of NSGS with loose local solves is an open point.

**Done (step 3, 2026-12-01): the other problems.** Core: `natural_map_error_local_terms`
(v = W r + q, reference, rho = 1/‖W‖_F of a dense block), `NATURAL_MAP_ERROR_DEFAULT_SCALING`,
and the contract of the local options: `natural_map_error_local_residual_requested`,
`natural_map_error_request_local_residual` (iparam 31), `natural_map_error_local_smin`
(dparam 31); the FC3D code uses them. One wrapper per problem, the shift and the set of its
global error:

| problem | wrapper | shift, set |
|---|---|---|
| FC3D | `fc3d_local_error` | De Saxcé, cone K_mu |
| rolling 3D / 2D | `rolling_friction_3d_local_error`, `_2d_` | (mu ‖v_T‖ + mu_r ‖v_R‖) e_N, rolling cone |
| SOCLCP | `soclcp_local_error` (any cone dimension) | none, K_mu |
| cohesive point | `cohesive_friction_3d_cohesive_point_local_error` | tangential part, disk of radius c_t (W includes the compliance) |
| Drucker–Prager | `plasticity_2d_DruckerPrager_local_error` (`_local_scaled_error` = smin 0) | dilatancy, K_eta |
| Von Mises | `plasticity_2d_vonMises_local_error` | none, cylinder (plane strain) or ball |
| plasticity, any model | `plasticity_2d_local_residual` (requested ? error : -1) | from the model of the local problem |

FC2D needs none: its local problem is solved in closed form (`fc2d_nsgs_local_solve`).

Use, with the rule of step 2 (an iteration test drives the iterations; the local error is the
reported residual, computed only when read unless the loop computes it anyway):

* loop tests that were already an error switch to the local error: cohesive point projection
  (was the absolute ‖F‖), SOCLCP projection with local iterations (was the squared absolute
  ‖F‖² with rho = 1, compared to the tolerance 1e-6; it now also reports its residual, it
  reported none), Drucker–Prager projection with local iterations and one-cone Newton (same
  error, now with s_min);
* step tests and Newton residuals stay: rolling 3D / 2D projections with local iterations
  (‖r_{k+1} − r_k‖), rolling 3D one-contact Newton (‖F‖ / ‖q_loc‖), the plasticity
  semi-smooth Newton and fixed point (‖Φ‖ ≤ tol (1 + ‖σ‖)); their reported residual is the
  local error on request, -1 otherwise; so is the one of the one-step projections and
  return mappings (Drucker–Prager, Von Mises), which reported none;
* the NSGS solvers request the residual when their local-solution filter is on (rolling 3D,
  rolling 2D, cohesive: both local solvers, plasticity, plasticity generic adapter); a direct
  call of the rolling local solvers requests it;
* fixed on the way: the rolling 3D one-contact Newton summed F[2]³ (and dR[2]³) instead of the
  squares in its residual; it and the Drucker–Prager one-cone Newton evaluated the local error
  in their verbose prints at every iteration (now only when printed).

Tests (`tools_natural_map_error_properties`): uncoupled blocks give the global error for
rolling 3D, rolling 2D and SOCLCP (cones of dimension 4); invariance to the scale of the data
and to the units for the cohesive point, Drucker–Prager, Von Mises (cylinder, ball).

Not done: the SOCLCP projection with local iterations updates and measures only the first 3
components of the cone (wrong for cones of dimension > 3, before as now).

**Steps.** 1. core `natural_map_error_block` and tests; 2. FC3D one-contact Newton and
projection with local iterations; 3. rolling, Von Mises, cohesive, SOCLCP, Drucker–Prager
as a wrapper (done); 4. NSGS: s_min passed to the local options, local tolerance
tau / sqrt(n_c) as an option; 5. docs.
