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
