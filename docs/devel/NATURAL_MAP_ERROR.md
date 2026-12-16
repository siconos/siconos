# Projections on convex sets and the natural-map error

How the solvers of numerics measure their error: projections on the convex sets
(`numerics/src/tools/convex_sets`) and the scaled natural-map error shared by all problem
classes, then the choice of its default scope.

Contents:

- [natural-map error](#natural-map-error)
- [default scope of the error](#default-scope)

<a id="natural-map-error"></a>

## Projections on convex sets and the natural-map error

Code: `numerics/src/tools/convex_sets/`. Theory of the scaled error on second-order cones:
`docs/devel/Error_SOC_natural_map.tex`.

### 1. Why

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

### 2. Layout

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

### 3. The error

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
**Scope since 2026-12-11: per vector for the users, per block in the tests** (below).

**Default scope (2026-12-11).** `natural_map_error_default_scope()` (initially
`NATURAL_MAP_ERROR_SCOPE_PER_VECTOR`, changed by `natural_map_error_set_default_scope()`,
python `sn.natural_map_error_set_default_scope`) is written in `iparam[25]` of every
`SolverOptions` created by `solver_options_create` (internal solvers included) and is the scope
of the errors computed with `options == NULL`. The tests of Siconos set per block without any
environment variable: `cmake/tests/natural_map_error_scope.c` is compiled into every test
executable by `new_test` (`cmake/tools4tests.cmake`) and sets it in a constructor before
`main`; the python tests set it in the common `python/conftest.py.in`. Test expectations and
references are therefore unchanged. Solvers that fix their scope in their `set_default` keep it
(plasticity NSGS / NSN: per element; GenericMechanical: per block; local problems of the mixed
NSGS: per block). Reason and
measurements: [default scope of the error](#default-scope) (per block lets lightly loaded contacts
decide the stop of large simulations whose v and H r are already accurate; the safeguard delta is
no alternative). `siconos_fclib_bench` sets the scope explicitly for both `--error-scope` values.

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

#### 3.1 Balance of the units: rho

`r` (reaction, stress) and `v` (velocity, strain rate) have different units: with rho = 1,
`F = r - P_K(r - v)` subtracts a velocity from a reaction and any scale built from ‖r‖ and ‖v‖
depends on the units. With rho_i = 1/‖M_ii‖_F (diagonal block of the matrix giving `v`),
rho_i v_i is the reaction producing v_i through the diagonal block: the error is unchanged
under (kappa M, kappa q), and the zeros of the natural map are the same for any rho > 0.

For the global problems the matrix is the Delassus W = H^T M^{-1} H, approximated by
H^T diag(M)^{-1} H (`globalFrictionContact_compute_error_rho`).

#### 3.2 Attainable accuracy: the reference of v

`v = Mz + q` is computed with an error eps (|M||z| + |q|), which does not vanish when `v`
does. At a solution, `v_i = 0` in every sticking block; without a reference, a scale built from
‖v_i‖ cannot be reached. `vref = |Mz| + |q|` (|H^T u| + |b| for the global problems) gives the
size of the terms `v` is computed from.

**Global problems (2026-12-09).** The local velocity `u = H^T v + b` is the small difference
of large terms, but the cancellation happens one step earlier, inside the equilibrium
`v = M^{-1}(q + H r)`. The reference `|H^T v| + |b|` (used until 2026-12-09) is taken after it:
on a lightly loaded contact it is as small as `u` and the scale collapses to ‖r_i‖. The
reference is now that of the reduced problem `u = W r + q_W` (W = H^T M^{-1} H,
q_W = H^T M^{-1} q + b), written in global variables:

    u_ref = |H^T v - H^T M^{-1} q| + |H^T M^{-1} q + b|   (= |W r| + |q_W| at equilibrium)

(`globalFrictionContact_compute_error_Hq`, `friction_error_toolkit_local_velocity_with_reduced_reference`).
When equilibrium and `u = H^T v + b` hold, the global error of a solution equals the error of
the reduced problem (FC3D/FC2D) of the same solution, as it should: the per-contact natural
maps are identical, and so are rho and the reference. H^T M^{-1} q costs one sparse LU of a
copy of M (or `M_inverse` if given), once per driver call (cache of the options, keyed by M,
H, q); if M cannot be solved, the former reference is used.

Example (FCLIB Capsules-ndof-600-nc-118-15166, GFC3D_NSGS_WR at tol 1e-4): NSGS stopped on
its reduced error 7.6e-5 while the global error was 1.2e-2, from one contact with
‖r_i‖ = 1.1e-5 and rho‖W_i r‖ + rho‖q_W,i‖ = 2.6e-3. On 5 Capsules/BoxStacks problems and
3 solvers (NSGS_WR, NSN_AC, ADMM) the former global error was 1.3 to 160 times the reduced
one; it is now equal to it.

#### 3.3 Floor of the error per block: blocks at round-off (2026-12-12)

Per block, a block whose own scale is below the safeguard is measured against
`s_min = delta max_j s_j`. If its residual is round-off and does not vanish exactly, e.g. a
free block with r, v and q all at round-off, its error is that round-off divided by
`delta max_j s_j`:

    floor ~ eps (|M||z| + |q|)_max / (delta max_j s_j) ~ c eps / delta ~ 1e-8 .. 1e-7

with delta = 1e-8 (c: a few units to a few hundreds, from the accumulation in M z). No
number of iterations goes below it, so **a tolerance below about 1e-6 may not be reachable**
on problems with blocks at rest. Blocks at exactly zero (r = 0 and the natural map exactly 0)
do not count, which is why most tests at 1e-10 pass. Per vector the scale is that of the whole
vector and the floor is round-off itself.

Example: tutorials `cylindrical_stops.py` (GenericMechanical, 9 joint equalities, 1 LCP stop,
1 relay of a frictionless joint direction, tol 1e-10). The iterates are converged (|v| ≤ 4e-13,
reactions up to 18), but the relay has r = -4.4e-16, v = -3.6e-13 (its q is round-off):
rho |v| = 4.4e-16 against s_min = 1e-8 x 18, error 2.5e-9. 495 of the 500 steps stopped at
the 100 000-sweep limit with errors 2e-8 .. 1.2e-7; the former GenericMechanical error (absolute
in the equalities) reached 1e-10 after ~490 sweeps on the same iterates. At tol 1e-6 every step
converges (median 1314 sweeps, at most 1906), the run takes 3.9 s instead of ~140 s, same final
state. Not done (to measure first, FCLIB benchmark): ignore the part of a block residual below
c eps times the reference of v, which would remove the floor without changing delta.

### 4. Changes of the error definitions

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
| GFC3D | primal/max(‖q‖,‖Mv‖,‖Hr‖) + scaled complementarity | + rho, + vref (‖H^T v‖ + ‖b‖; since 2026-12-09 the reference of the reduced problem, §3.2) |
| GFC2D | (primal + scaled complementarity) / max(‖q‖,‖Mv‖,‖Hr‖): complementarity divided twice | as GFC3D |
| MixedProblem | √Σ‖F_e‖² / ‖q‖ | scaled natural map on the product, rho, vref |
| Rolling 2D, 3D | ‖F‖ / max(norm, ‖r‖, ‖u‖) (2D: / norm) | scaled natural map, rho, vref |
| Cohesive | ‖F‖ / max(norm, ‖r‖, ‖u‖) | scaled natural map (tangential part of the cohesive points, as before), rho, vref |
| Tresca, LCP | ‖F‖ / ‖q‖ | scaled natural map, rho, vref |
| Relay, SOCLCP | ‖F‖ / (‖q‖ + 1) | scaled natural map, rho, vref |
| MCP | orthant min-map by hand | same definition, on the orthant code |
| Plasticity | scaled, rho_e | + vref |
| GenericMechanical (2026-12-11) | max over the blocks of their errors; FC3D / FC2D: absolute natural map / (1 + ‖q_local‖), relay divided twice | scaled natural map on the product of the block sets (free set for equalities, orthant, box, SOC with De Saxcé velocity), rho per element, vref, one safeguard |
| Global rolling 3D (2026-12-11) | primal + dual + absolute complementarity / max(‖r‖, ‖u‖) | as GFC3D: relative primal residual + scaled natural map on the rolling cones, u = Hᵀv + b recomputed, reduced reference, rho_c from Hᵀ diag(M)⁻¹ H |

Not changed: MLCP (not a natural map: sum of `z_i w_i` and negative parts relative to
`1 + ‖q‖`), `fc3d_compute_error_velocity`, the per-contact helpers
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

### 5. Adding a set

1. Write the projection (and its Jacobian) in a `projection_<set>.{h,c}` file.
2. Add a `CONVEX_SET_<SET>` type and its case in `convex_set_project_block`,
   `convex_set_projection_jacobian_block`, and in `cone_coefficient` of `natural_map_error.c`
   if the CONE_MU norm should weight it.
3. In the problem: build `v`, its reference (`natural_map_error_affine_terms`), rho
   (`natural_map_error_rho`), a `ConvexSet`, call `natural_map_error`.

### 6. Goals and choice of the reduction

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

### 7. Local errors of the Gauss–Seidel solvers (goal G6)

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
evaluation, step 4); 0 gives the floor sqrt(DBL_MIN) (purely relative).

**Choices.** The Newton internal residual still drives the Newton steps (until 2026-12-11: they
now stop on a scaled residual, see "Newton stopping residuals" below); the local error is used
for the acceptance (keep or discard a local solution, hybrid strategy) and is the residual
reported to NSGS. GIVEN_VALUE remains the default local tolerance of FC3D NSGS; tau / sqrt(n_c)
is an option (exact only without coupling, see above, and not useful: step 4).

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
  the stopping test of NSGS with loose local solves is solved by the scheduled full checks of
  step 4.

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

**Done (step 4, 2026-12-11): NSGS.** FC3D NSGS (`fc3d_nsgs.c`), hence GFC3D_NSGS, whose hook
evaluates the error through the same function.

* s_min: each global FC3D error evaluation stores the safeguard delta max_j s_j of its
  per-block scales in the error cache of the options (`natural_map_error_with_local_smin`,
  `natural_map_error_cache_set_local_smin`; NSGS opens the cache for the whole call); NSGS copies
  it to `dparam[31]` of the local options at each sweep and restores the caller's value at the
  end. The same value in both scopes: with the per-vector scope, passing the scale S of the
  vectors made the local errors of the lightly loaded contacts tiny, and the hybrid local
  solver accepted loose solutions (KaplasTower 294 → 583 sweeps, BoxesStack1 1687 → 2169).
  Per contact, s_min changes no iterate on the set below.
* local tolerance tau / sqrt(n_c): strategy `SICONOS_NSGS_INTERNAL_ERROR_STRATEGY_TOL_SQRT_N_CONTACT`
  (3), not the default. It does not bound the error (coupling, see Consistency) and leaves an
  error floor: per contact, KaplasTower (hybrid) stalls at 1.6e-4, BoxesStack1 and RockPile end
  2 to 9 times higher than with GIVEN_VALUE.
* stopping test with loose local solves. With any local-tolerance strategy but GIVEN_VALUE,
  the incremental error ||dr||/||r|| stays above the working tolerance long after the full
  error is below tol. Tried first: the estimate sqrt(sum_i e_i^2) of the errors reported by
  the local solvers as a trigger of the full check. It fails: each local error is measured
  before the next contacts of the sweep move, so it misses the Gauss–Seidel coupling and is
  1e-9 to 1e-3 times the full error (KaplasTower: 1e-8 for 13 at the first sweeps, 2e-7 for
  5e-5 at the end); used as is it checks the full error at nearly every sweep (the gains seen
  came from those checks), calibrated by the last ratio it never fires. Asking the local
  solvers for their error is what cost up to 4x with the cheap ones (NSN_GP on Capsules), useless
  when their iterations are capped; a full error costs only 0.1 to 0.4 sweep (6 problems x 3
  local solvers). Kept: scheduled full checks. While the incremental test has not fired, the
  full error is evaluated every min(k/4, 16) sweeps, k the sweeps done (`FullCheckSchedule`,
  `FULL_CHECK_MAX_INTERVAL`): at most ~2 % more time, a stop at most 16 sweeps after
  convergence. A first version predicted the next check from the linear rate between the last
  two checks, capped at k/4 sweeps later (~40 checks in 10000 sweeps). It failed on the shape of
  the NSGS error: plateaus followed by sharp drops (Capsules-i100: ~6e-5 from sweep 458 to 3664,
  5e-7 at 7328) and non-monotone (per vector, BoxesStack1 with NSN_GP dips below 1e-5 near
  sweep 2800 and ends at 1.2e-5: the rate-based schedule missed the dip, 10000 sweeps), so
  only the cap acted and stopped up to 25 % late. Compared (ADAPTIVE, 36 runs): checks every
  sweep +7 to +31 % on the runs that exhaust the sweeps; interval <= 8 within 8 sweeps of it
  and +1 to +4 %; interval <= 16 kept. The local solvers compute their error only when the
  solution filter reads it, as before. GIVEN_VALUE (the default) is unchanged.

Measurements (FC3D NSGS, tol 1e-5, at most 10000 sweeps, best of 3, local solvers hybrid 565,
NSN_GP 551, PLI 553, strategies GIVEN_VALUE and ADAPTIVE; before = HEAD 4943af7e6 of
feature/GF3CD_nsgs, no scheduled check): no run more than 3 % slower, in either scope; GIVEN_VALUE: same sweeps and errors. Runs that changed (sweeps,
time):

| problem | local | scope | before | after |
|---|---|---|---|---|
| Capsules-i100 | NSN_GP | contact | 10000, 0.154 s | 4718, 0.076 s |
| Capsules-i101 | hybrid | contact | 4243, 0.128 s | 3054, 0.094 s |
| Capsules-i101 | NSN_GP | contact | 7720, 0.099 s | 4014, 0.056 s |
| KaplasTower | hybrid | contact | 5430, 0.830 s | 2014, 0.380 s |
| Capsules-i100 | hybrid / NSN_GP / PLI | vector | 4655 / 4658 / 9174 | 110 / 110 / 51 |
| Capsules-i101 | hybrid / NSN_GP / PLI | vector | 971 / 976 / 1572 | 158 / 158 / 94 |
| Capsules-i122 | hybrid / NSN_GP / PLI | vector | 2451 / 2452 / 6364 | 41 / 41 / 51 |
| BoxesStack1 | hybrid / NSN_GP / PLI | vector | 1687 / 10000 / 1468 | 1134 / 2822 / 974 |
| KaplasTower | hybrid / NSN_GP / PLI | vector | 294 / 1513 / 327 | 238 / 887 / 270 |
| RockPile | PLI | vector | 10000, 0.539 s | 5166, 0.281 s |

Per vector, the Capsules errors were already below 1e-5 after a few dozen sweeps (the error is
dominated by the loaded contacts); the incremental test had kept NSGS sweeping to 1e-7–1e-8.
Test: ADAPTIVE case added to `test_nsgs_1.c` (FC3D NSGS collections).

**Rolling and plasticity NSGS (2026-12-11).** Same two changes, shared: the schedule is
`NSGSFullCheckSchedule` in `nsgs_utils.h` (`nsgs_full_check_due`,
`nsgs_full_check_schedule_update`), the copy of s_min `natural_map_error_pass_local_smin`. The
global errors of rolling 3D / 2D and plasticity store s_min in the cache
(`natural_map_error_with_local_smin`); `rolling_friction_3d_nsgs`, `rolling_friction_2d_nsgs`,
`plasticity_2d_nsgs` open the cache, pass s_min at each sweep, check the full error on the
schedule (strategy not GIVEN_VALUE, LIGHT_WITH_FULL_FINAL; the incremental error, which drives
the ADAPTIVE local tolerance, is kept apart). The generic loop (`nsgs_generic.h`) has the
schedule as an opt-in toolkit field `scheduled_full_check`, set by the plasticity adapter
(`PLASTICITY_2D_NSGS_GENERIC`); the FC3D generic adapter and the cohesive NSGS do not set it.
All default to GIVEN_VALUE: defaults unchanged.

Measurements (before = HEAD e3a54c5d7; best of 3):

* rolling 3D (tol 1e-6, at most 5000 sweeps; default and PLI local solvers): GIVEN_VALUE same
  sweeps and errors; ADAPTIVE rockfall_14 3526 → 3502 (default), 3532 → 3503 (PLI),
  rockfall_21 3126 → 3118, rfc3d_sphere_from_grfc3d (PLI) 21 → 5 sweeps; spheres_pile not
  solved with ADAPTIVE (8e-2 after 5000 sweeps, before as after; 3272 sweeps with
  GIVEN_VALUE). Timings within ±6 % (spheres_pile re-timed alternately: noise);
* rolling 2D (`test_rfc2d_nsgs`, 25 random chains per size, tol 1e-12): ADAPTIVE nc = 2, 5,
  20: 1059 → 1037, 3925 → 3750, 9552 → 9535 sweeps; default unchanged;
* plasticity (tol 1e-4, at most 10000 sweeps; NSGS and generic NSGS): GIVEN_VALUE same sweeps
  and errors; ADAPTIVE Von Mises strip 4 / 10 (NSGS) 7195 → 6063, 6382 → 5134 sweeps (0.161 →
  0.138 s, 0.147 → 0.120 s); the small problems stop one sweep earlier; the generic NSGS with
  ADAPTIVE diverges on the strips (7.75 after 10000 sweeps, before as after); the
  Drucker–Prager footing FEM 40 is not solved in 10000 sweeps by any of them.
  `plasticity_2d_footing_10.dat` is in an older format (no model line) and crashes the reader
  (before as after; not in the collection).

Tests: ADAPTIVE cases in `test_first_order_rfc3d_1.c` (rockfall), `Plasticity/test/test_nsgs_1.c`,
and an ADAPTIVE mode in `test_rfc2d_nsgs.c` (which now prints the sweeps). Not done: the
cohesive NSGS (generic loop, flag not set) and the FC3D generic adapter.

**Newton stopping residuals (2026-12-11).** The one-contact nonsmooth Newtons of FC3D
(`ONECONTACT_NSN`, `NSN_GP`, the Newton part of `NSN_GP_HYBRID`), rolling 3D (`ONECONTACT_NSN`)
and plasticity (`ONECONE_NSN`, `NSN_GP`, Newton part of the hybrid) stopped on ||F|| / ||q_loc||,
F = r − P_K(r − ρ v) their own function (natural map or Alart–Curnier). F is proportional to ρ
at r = 0: ||F|| / ||q|| ≈ ρ there (1e-7 on the rolling sphere, where the local error is 1),
and it is not a relative measure of anything. It worked only with a tiny local tolerance
(GIVEN_VALUE 1e-12 / 1e-14), where it could also stop too early (GMP5: 4e-19 at a local error
2e-7) or never be reached (plasticity Drucker–Prager footing: every local solve to the
iteration limit). With ADAPTIVE (local tolerance 0.1 down to tol / n_c), most local solves
stopped before the first Newton step: rolling 3D spheres_pile not solved (86 % of the local
solves without a step), and on rfc3d_sphere_from_grfc3d no reaction ever moved (incremental
error 0, full error 1.41, the ADAPTIVE tolerance 5e-7 stayed above the residual 1.1e-7).

The Newtons now stop on `natural_map_error_newton_residual`: the same F, scaled like the local
error, ||F|| / max(s_min, ||r|| + max(||ρ ṽ||, ||ρ v_ref||)), v_ref = |v − q| + |q| = |W r| + |q|,
ṽ = v + shift e_0 (De Saxcé shift for rolling, none for Alart–Curnier and plasticity), ρ the
Newton's own (per component for FC3D and plasticity), s_min from `dparam[31]`. No projection
beyond the one of F, a few small norms per iteration. Dimensionless, ≈ 1 at r = 0 far from the
solution.

**Monotone ADAPTIVE local tolerance (rolling 3D).** error / ratio may loosen the local
tolerance again: the jitter of the loose local solves keeps the incremental error up, which
keeps the tolerance loose (rolling 3D rockfall_21 with the scaled Newton residual: oscillating
between 1e-4 and 4e-4, not solved in 5000 sweeps). `nsgs_local_tolerance_cap` (`nsgs_utils.h`)
keeps the local tolerance at its smallest value of the solve; used by `rolling_friction_3d_nsgs`
and `rolling_friction_2d_nsgs` only (strategy not GIVEN_VALUE). Measured in FC3D and plasticity and not kept there:
KaplasTower hybrid 5407 sweeps → not converged in 10000, NSN 4590 → 9358, RockPile worse,
plasticity strips +4 % sweeps (Capsules-i101 3886 → 2782 was the only gain).

Measurements (Mac, harness against the build library):

* rolling 3D, ADAPTIVE (tol 1e-6, ≤ 5000 sweeps, default local solver; before = HEAD 23bc262d1):
  rfc3d_sphere_from_grfc3d not solved (1.41) → 6 sweeps; spheres_pile not solved (8.1e-2) →
  894 sweeps (1.08 s); rockfall_14 3502 → 3502; rockfall_21 3118 → 3150 (without the cap:
  not solved);
* rolling 3D, GIVEN_VALUE: spheres_pile 3272 → 1051 sweeps (3.9 → 1.4 s, final error 2e-7 <
  1e-6); rockfall_14 / 21, sphere unchanged (±3 sweeps);
* FC3D NSGS, GIVEN_VALUE (tol 1e-5, ≤ 10000 sweeps; hybrid and NSN local solvers on Capsules
  i100 / i101 / i122, BoxesStack1, KaplasTower, RockPile): same sweeps and errors, except
  KaplasTower NSN 2095 → 1941; RockPile not solved before and after;
* FC3D NSGS, ADAPTIVE: Capsules-i101 hybrid 3054 → 3886, NSN 4014 → 3646; KaplasTower hybrid
  2014 → 5407, NSN not converged → 4590; the others within ±3 %. (The old NSN residual
  stopped many local Newtons at once: cheaper sweeps that happened to converge on KaplasTower);
* plasticity, Drucker–Prager footing FEM 40 (not solved in 10000 sweeps by any solver, same
  final error): NSN 7.9 → 1.9 s, hybrid 38.7 → 2.7 s (GIVEN_VALUE); the default local solver
  is not a Newton of this file: unchanged;
* GMP5 with the FC3D NSN / NSN_GP block solver: converged in 1434 / 1467 sweeps before, now
  4.3e-5 after 10000 sweeps, like the exact QUARTIC and the hybrid (also 4.3e-5): the old
  Newton stopped at local errors ~1e-7, an accidental damping of a slowly converging GS.
  `GenericMechanical/test/test_solvers_1.c` marks these 4 cases as expected failures.

**Local iterations of the rolling projections and plasticity (2026-12-11).**
`rolling_friction_{3d,2d}_projectionOnConeWithLocalIteration` stopped on the absolute increment
||r_{k+1} − r_k|| (reaction units); this increment is the natural map F = r − P_K(r − ρ_k ṽ) at
r_k, so they now stop on `natural_map_error_newton_residual` of the same F (no extra projection).
The plasticity local semismooth Newton and the Von Mises fixed point
(`plasticity_2d_local_newton.c`, also used by MixedProblems) stopped on ||Φ|| ≤ tol (1 + ||s||),
with an absolute 1 in stress units; they now stop on `plasticity_2d_local_scaled_residual`,
||Φ|| / max(s_min, ||s|| + ρ₀ max(||w||, ||w_ref||)), ρ₀ = 1/||M||₂, w = M s + q,
w_ref = |M s| + |q| (`_w` variant: the fixed point reuses w of its natural map, so the scaled
test costs no extra product). The defaults were retuned for the scaled tests:

* rolling 3D PLI local tolerance 1e-12 → 1e-8 (GIVEN_VALUE). A scaled 1e-12 is out of reach
  in practice (spheres_pile, tol 1e-6: 61.7 s for 5000 sweeps, HEAD 15.6 s). Measured on
  spheres_pile / rockfall_14 / rockfall_21 (local tolerance, sweeps or time):

  | local tol | rockfall_14 1e-6 | rockfall_21 1e-6 | rockfall_21 1e-8 | spheres_pile 1e-5 | spheres_pile 1e-6 |
  |---|---|---|---|---|---|
  | before (absolute increment 1e-12) | 0.037 s | 0.150 s | not solved (20000) | 24.3 s | not solved (3.8e-6, 20000) |
  | 1e-8 | 0.021 s | 0.063 s | 0.205 s | 36.2 s | 43.8 s |
  | 1e-7 | 0.018 s | 0.048 s | not solved (3.4e-8) | 7.9 s | 12.6 s |

  The local tolerance must stay about as tight as the NSGS tolerance (1e-7 stalls at 3e-8);
  1e-8 keeps NSGS tolerances down to 1e-8 reachable. With a loose NSGS tolerance, a looser
  local tolerance (or ADAPTIVE) is faster: spheres_pile to 1e-5 is slower with 1e-8 than
  before.
* rolling 3D ADAPTIVE (ratio 10 kept, the best of 10/20/50/100): PLI rockfall_21 not solved
  (5000) → 3416 sweeps (0.034 s); spheres_pile 4.4e-2 → 5.2e-6 after 5000 sweeps; NSN
  unchanged.
* rolling 2D ADAPTIVE ratio 10 → 50, with the monotone cap of rolling 3D
  (`nsgs_local_tolerance_cap`): test_rfc2d_nsgs ADAPTIVE sweeps for nc = 2/5/20, before
  1037/3750/9535, scaled test with ratio 10 1228/5632/11909 (with the cap 1184/4229/11392),
  ratio 50 838/3606/9447; the default (GIVEN_VALUE) unchanged.
* plasticity ADAPTIVE ratio 10 → 15 (strips 4 / 10, tol 1e-4, time): fixed point
  0.160 / 0.140 s → 0.159 / 0.140 s, Newton (default) 0.134 / 0.116 → 0.135 / 0.118 s (ratio
  10 favours the Newton, 20 the fixed point); GIVEN_VALUE unchanged; Drucker–Prager footing
  FEM 40 not solved in 10000 sweeps before and after (final error 1.7e-3 → 6.9e-3, 1.3e-3
  with ratio 20: the NSGS stall there, no trend).

**GenericMechanical and global rolling 3D errors (2026-12-11).** `gmp_compute_error` is now
the scaled error of the whole problem (table above; the rho cache is opened by `gmp_driver`).
gmp_TEST_NSGS_COLLECTION_1 (67 cases, tol 1e-5): GMP5 converges with every local solver (1019
to 1918 sweeps; before 4.3e-5 after 10000 sweeps, 29 with the hybrid), GMP6 fails in the same
four cases as before (2.4e-2 after 10000), GMP1 64 → 188 and GMP3 317 → 700 sweeps with the
default solvers (the former error divided the friction blocks by 1 + ‖q_local‖, looser on
these problems), the other cases within a few sweeps; expected failures updated in
`GenericMechanical/test/test_solvers_1.c`.

`global_rolling_friction_3d_compute_error` (new argument `options`, no caller in numerics)
follows `gfc3d_compute_error`. Check on GRFC3D_Chute-ndof-768-nc-4-3 solved by the global
rolling IPM (tol 1e-10, back to the original variables): primal residual 8e-16; error of
the rolling problem, global / reduced (`rolling_friction_3d_compute_error` of
`globalRollingFrictionContact_reformulation_RollingFrictionContact`): 7.41e-4 / 7.49e-4
with rho per contact (diagonal approximation of W), 0.2997547 / 0.2997547 with rho = 1.
Found on the way (not changed): the global rolling IPM returns r and u in its scaled
variables (P_mu = diag(1, μ, μ, μ_r, μ_r); the back-transformation is commented out, the
returned point has −Mv + Hr + q = 0.17 instead of 8e-16), and its default
(`IPARAM_UPDATE_S` = 0) solves the convex problem of the cone without the De Saxcé shift
(error 1.4e-8 on that problem, 7.4e-4 on the rolling friction problem).

Remaining mis-scaled local stopping tests (audit 2026-12-11, not changed): the Glocker
local solvers (NCP Newton FB, fixed point, PATH) and the Tresca cylinder with local
iterations (||F||², ρ = 1, absolute) on absolute merit functions; the QUARTIC solver uses the
tolerance as an absolute physical threshold in its case choices. The one-step projections,
QUARTIC and the cylinder do not set their residual (the NSGS filter then reads a stale
value).

**Steps.** 1. core `natural_map_error_block` and tests; 2. FC3D one-contact Newton and
projection with local iterations; 3. rolling, Von Mises, cohesive, SOCLCP, Drucker–Prager
as a wrapper (done); 4. NSGS: s_min passed to the local options, local tolerance
tau / sqrt(n_c) as an option, stopping test with loose local solves (done for FC3D NSGS and
GFC3D_NSGS); 5. docs.

*(Formerly `docs/devel/NATURAL_MAP_ERROR.md`.)*

<a id="default-scope"></a>

## Per-vector error by default for users, per cone for the tests (2026-12-10, done 2026-12-11)

Status: implemented on 2026-12-11, with one change to the proposal below: the tests set per
block in their code, not through an environment variable (decision of 2026-12-11).
`natural_map_error_set_default_scope()` / `natural_map_error_default_scope()` (numerics, python
`sn.natural_map_error_set_default_scope`), no environment variable; `solver_options_initialize`
writes the default in `iparam[25]`, `natural_map_error_scaling(NULL, ...)` uses it; the tests
set per block in `cmake/tests/natural_map_error_scope.c` (a constructor compiled into every test
executable by `new_test`) and in `python/conftest.py.in`; `fclib_bench.py` sets both scopes
explicitly. Tests outside ctest built by `new_test` also run per block. The decision: the
per-contact test makes large simulations unreachable at tight tolerances although v and H r are
accurate (measurements below).

### Motivation

The default natural-map error is relative per contact (`NATURAL_MAP_ERROR_SCOPE_PER_BLOCK`,
`iparam[25] = 0`). On problems whose contact forces vary widely (Chute), double precision gives a
floor of ~1e−9 per contact on lightly loaded stick contacts, while the error per vector is
~1e−12 (`GLOBAL_FRICTION_CONTACT.md#ipm-anm`, "Why the NSN polishing stalls"). For time-stepping simulations the
per-vector error is the more tractable stopping test. The per-contact error stays the stricter
reference for benchmarks and solver validation.

FCLIB benchmark with both scopes (stopped run, 38 problems: BoxStacks 16, LMA_block 22, tol 1e−8,
`/scratch/vincent/claude/fclib_bench/scope_*.h5`, `scope_profiles.py`): a few more problems solved per
vector (IPM_FP 36 → 38, NSGS_WR 20 → 24, IPM_ANM 18 → 21, NSN_AC 30 → 32), ~10 % faster at the
median, same ranking. Chute, where the scopes differ by up to 1e3, was not reached.

### Current mechanism

- `solver_options_initialize` (`numerics/src/core/SolverOptions.c`) allocates `iparam` with
  `calloc`: `iparam[25] = 0` (per block) for every solver, internal solvers included.
- `natural_map_error_scaling` (`natural_map_error.c`) reads `iparam[25]`; index 25 is reserved
  for it in every problem family (`natural_map_error.h`).

### Proposal

1. **User default in numerics**, as `NSM_set_default_linear_solver` /
   `SICONOS_SPARSE_LINEAR_SOLVER` (`NumericsSparseMatrix.c`): `solver_options_initialize` sets
   `iparam[NATURAL_MAP_ERROR_IPARAM_SCOPE]` from
   - `natural_map_error_set_default_scope(scope)` (new, exposed in python), otherwise
   - the environment variable `SICONOS_NATURAL_MAP_ERROR_SCOPE=block|vector`, otherwise
   - **per vector**.

   Internal solvers (NSN polishing of the IPMs) follow automatically. A user who wants per cone
   sets `iparam[25]` (`SICONOS_FRICTION_3D_SCALING_SCOPE_PER_CONE`) as today.
2. **Per cone for the tests in one place**: `cmake/tools4tests.cmake` adds
   `SICONOS_NATURAL_MAP_ERROR_SCOPE=block` to the `ENVIRONMENT` of every test (as for
   `LD_LIBRARY_PATH`): numerics collections, kernel tests (`TimeSteppingSchemesTest` refs at
   1e−8), python tests, tutorials (check that their CMake uses the same macros). No expectation
   or `.ref` changes.
3. **Explicit per cone where it is a choice of the method**:
   - `MixedProblem_nsgs.c:750` already forces per block for its local problems;
   - `io/python/fclib_bench.py --error-scope contact` must then set the scope explicitly (today
     it writes nothing for `contact` and relies on the default);
   - Plasticity: probably keep per block, set in its `*_set_default`.

### Points to weigh

- Behaviour change for existing user scripts (earlier stops on problems with disparate forces):
  release note + [natural-map error](#natural-map-error).
- Tests run outside ctest do not see the variable (by hand: per vector). Optionally also call
  the setter in the common `*_test_function.c`.
- Alternative without environment variable: keep per block in numerics and set per vector only
  in the kernel OSNS constructors (`FrictionContact`, `GlobalFrictionContact`) and python. Simpler,
  but numerics C users (LMGC90, FCLIB) keep per block and the kernel refs must be regenerated.

### Verification (when implemented)

Full `ctest --preset fclib`, kernel and tutorial tests unchanged under ctest; one run outside
ctest showing the per-vector default; FCLIB benchmark on a Chute sample with both scopes.

### Measurements (2026-12-11): scope and safeguard delta

Question: can a larger safeguard delta (`dparam[30]`, s_min = delta max_j s_j) keep the
per-contact error and remove its floor, instead of switching the default to per vector?

Setup: 15 FCLIB global problems (Chute 6 from nc 130 to 6060, BoxStacks 4, LMA_block 2,
Spheres 3), solvers GFC3D_NSN_AC, IPM_FP, IPM_SNM, NSGS_WR with their defaults, tol 1e-8,
300 s per run; each run stops on one of: per vector, per contact with delta = 1e-8 (default),
1e-6, 1e-4; its final point is evaluated with all four errors. Scripts and results:
`/scratch/vincent/claude/scope_delta/` (`run_one.py`, `drive.py`, `analyze.py`, `delta_sweep.py`,
`results_1e-8.jsonl`).

**delta has no effect up to 1e-4.** Same solved runs, same times, same iterations for delta =
1e-8, 1e-6, 1e-4. On a given point the per-contact error only moves for delta ≥ 1e-2 (points
stopped per vector by IPM_SNM):

| point | per vector | per contact, delta 1e-8 | 1e-4 | 1e-2 | 1e-1 | 1 |
|---|---|---|---|---|---|---|
| Chute nc 130 | 8.7e-9 | 1.5e-5 | 1.5e-5 | 1.5e-6 | 1.5e-7 | 1.5e-8 |
| Chute nc 3278 | 1.1e-4 | 1.3 | 0.80 | 2.1e-2 | 2.2e-3 | 2.2e-4 |
| Spheres nc 279 | 2.2e-10 | 2.8e-8 | 2.8e-8 | 2.8e-8 | 6.3e-9 | 6.3e-10 |

The contacts that dominate the per-contact error are loaded at ~1e-3 to 1e-2 of the largest
force, not the near-zero ones the safeguard is meant for (on Chute |r| spans 1e-13 to 1). A delta
large enough to cover them (0.1 to 1) measures every contact against the heaviest one: the
per-vector error under another name. **Raising delta is not an alternative.**

**Per vector against per contact (delta 1e-8):**

| class | solved per vector / per contact | median time of the solved runs |
|---|---|---|
| BoxStacks, LMA_block, Spheres | same for every solver | per vector 5–15 % faster on LMA_block (NSN_AC 35.4 / 36.9 s, IPM_FP 21.9 / 25.1 s, IPM_SNM 47.3 / 51.1 s), up to 2x on the small BoxStacks (IPM, < 0.25 s) |
| Chute nc 130, 284 | IPM_FP 2 / 1, IPM_SNM 2 / 1, NSGS_WR 1 / 0 | |
| Chute nc ≥ 2385 (4 problems) | none in either scope | errors per vector 1e-5 to 1e-2 at the iteration limit, NSN_AC times out on the two largest |

At tol 1e-8 no solver reaches a double-precision floor of the per-contact error: where it
converges (IPM_FP, IPM_SNM on the small Chute) it reaches 7.6e-9 to 1.6e-13 per contact. The
large Chute problems fail for other reasons, in both scopes.

**Cost of per vector.** On the 36 runs solved per vector, the per-contact error of the final
point has median 1.1e-7 but reaches 1e-6 to 3e-2 on 12 runs (IPM on BoxStacks nc 638/640:
2e-2 to 3e-2; Chute nc 130/284: 1e-6 to 1e-4; Spheres nc 2283: 2e-6 to 1.5e-4): some contacts
are far from their own solution (wrong stick/slip status possible). The runs stopped per contact
have per-vector errors of median 2.1e-12, max 9.6e-10.

**Conclusion.** Option "larger delta" rejected. The choice stays between the per-contact default
(strict, a few more failures and 5–15 % more time) and per vector (cheaper, but individual
contacts with relative errors up to 1e-2 at tol 1e-8, mainly at the end of the IPMs).

### GenericMechanical keeps per block (2026-12-12)

Tutorials with the per-vector default: 339/341 pass; the two `NE_3DS_3Knee_1Prism_GMP` joint
examples (JointsTests, JointsTestsWithBoundaryConditions; GenericMechanical at tol 1e-4,
trajectory compared at 1e-12) differ from their references. Against a run at tol 1e-10
(JointsTests), maximum difference of the trajectory:

| run (tol 1e-4) | t ≤ 1 | t ≤ 3 | 10 s |
|---|---|---|---|
| reference (former GMP error) | 3.4e-4 | 5.7e-4 | 0.34 |
| new error, per vector | 1.1e-2 | 2.9 | 2.9 |
| new error, per block | 1.2e-3 | 1.2e-3 | 1.8 |

The large reactions of the joints (equality blocks) set the scale of the whole vector, so that
the other blocks are solved loosely per vector. Decision (2026-12-12): `gmp_set_default` sets
per block (`iparam[25]`), as plasticity does; `gmp_compute_error` without options is per block
too. The references are only tol 1e-4 trajectories (0.34 from the tight one over 10 s): a change
of the stopping test moves them beyond the 1e-12 of the comparison.

#### Default tolerance 1e-6 (2026-12-12)

Why per block is still not enough at tol 1e-4 (trace of both errors along the Gauss–Seidel
sweeps of `NE_3DS_3Knee_1Prism_GMP`, JointsTests: 14 joint equalities + 1 floor LCP per step,
restitution 0.9): on the 986 ordinary steps (joint reactions ~0.3) the new error is ~70 times
stricter than the former one (absolute joint velocity residual ≤ tol), 27 sweeps instead of
~14, joint residual ~1e-6 at the stop. On the 14 impact steps the joint reactions jump to
5–13 and the error, relative to the reactions of the step, allows joint residuals of
1.7–3.4e-4 m/s. Every jump of the deviation from the exactly solved trajectory is on one of
them; at t = 4.45 a bounce takes another branch.

Tolerance sweep (per block; deviation from the run at 1e-12):

| tol | sweeps (median / max per step) | t ≤ 1 | t ≤ 10 |
|---|---|---|---|
| former error, 1e-4 (reference) | – | 3.4e-4 | 0.34 |
| 1e-4 | 44 370 (28 / 176) | 1.2e-3 | 1.8 |
| 1e-5 | 56 929 (34 / 213) | 1.3e-4 | 0.14 |
| 1e-6 | 64 751 (41 / 247) | 1.2e-5 | 1.2e-5 |
| 1e-8 | 84 045 (55 / 289) | 1.2e-7 | 1.2e-7 |

From 1e-6 no bounce changes branch and the deviation is ~12 tol; time 0.28 s → 0.36 s.
JointsTestsWithBoundaryConditions (which sets tol 1e-4 itself): 2.4e-3 at 1e-4 (former
reference 1.1e-2), 2.4e-5 at 1e-6 for twice the sweeps. `gmp_set_default` and the registry
now give 1e-6; the two example references are regenerated (the former ones are tol-1e-4
trajectories of the former error).

*(Formerly `docs/devel/NATURAL_MAP_ERROR_DEFAULT_SCOPE_PLAN.md`.)*
