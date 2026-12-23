# Global friction-contact problem (GFC3D, GFC2D)

Developer notes on the solvers of the global friction-contact problem

```
M v = H r + q,      u = Hᵀ v + b,      (u, r) satisfy Coulomb's law per contact,
```

(`numerics/src/FrictionContact/gfc3d_*.c`, `gfc2d_*.c`), and on the existence check of a
problem. Each section below was a separate note; the dates in the section titles are those of
the changes they record.

| solver (id) | method | notes |
|---|---|---|
| `GFC3D_NSGS` (605) | Gauss–Seidel on the velocity update, no W | [GFC3D_NSGS](#nsgs-velocity) |
| `GFC3D_NSGS_WR` (600) | reduction to W = Hᵀ M⁻¹ H, then FC3D_NSGS | [NSN and NSGS on FEM problems](#nsn-fem-profile) |
| `GFC3D_NSN_AC` (607), `GFC2D_NSN_AC` (720) | nonsmooth Newton on Alart–Curnier, proximal term, LM fallback, proximal point rescue | [LM fallback](#nsn-lm-fallback), [rigid bodies](#nsn-ac-rigid), [proximal term](#nsn-proximal), [proximal point rescue](#nsn-ppa-rescue), [FEM problems](#nsn-fem-profile) |
| `GFC3D_NSN_AC_WR` (606) | reduction to W, then FC3D_NSN_AC | [NSN and NSGS on FEM problems](#nsn-fem-profile) |
| `GFC3D_ADMM` (613) | ADMM, Cholesky of M + ρHHᵀ | [GFC3D_ADMM](#admm) |
| `GFC3D_IPM_FP` (615), `GFC3D_IPM_SNM` (617) | interior point methods (NT scaling) | [linear systems](#ipm-linear-systems), [stopping test](#ipm-stopping), [fixed pattern](#ipm-fixed-pattern) |
| `GFC3D_IPM_ANM` (619) | IPM central path followed by the asymptotic numerical method | [GFC3D_IPM_ANM](#ipm-anm), [Chute: stalls, Padé step, hybrid](#ipm-chute) |
| `gfc3d_check_existence` (no id) | margin of the sufficient existence condition | [existence check](#existence) |

References of the interior point solvers:

- GFC3D_IPM_FP (second-order cone, convex problem, with a fixed point on s = ‖u_T‖):
  V. Acary, P. Armand, H. M. Nguyen, M. Shpakovych, *Second-order cone programming for
  frictional contact mechanics using interior point algorithm*, Optimization Methods and
  Software 39(3):634–663, 2024, doi:10.1080/10556788.2023.2296438,
  [hal-03913568](https://hal.science/hal-03913568); and, for the rolling friction IPM,
  V. Acary, P. Armand, H. M. Nguyen, *High-accuracy computation of rolling friction contact
  problems*, 2022, [hal-03741048](https://hal.inria.fr/hal-03741048).
- GFC3D_IPM_SNM, FC3D_IPM_SNM, GFC3D_IPM_ANM (Coulomb friction, semismooth Newton on s and path
  following): V. Acary, P. Armand, H. M. Nguyen, *Solving contact problems with Coulomb
  friction using an interior point algorithm and path following techniques*, Computer Methods
  in Applied Mechanics and Engineering 461:119227, 2026, doi:10.1016/j.cma.2026.119227,
  [hal-05551912](https://hal.science/hal-05551912).

The error measures of all these solvers are in [NATURAL_MAP_ERROR.md](NATURAL_MAP_ERROR.md),
the benchmark on FCLIB in [FCLIB_BENCHMARK.md](FCLIB_BENCHMARK.md), the sparse
factorizations in [SPARSE_LINEAR_SOLVERS.md](SPARSE_LINEAR_SOLVERS.md).

Contents:

- [GFC3D_NSGS](#nsgs-velocity)
- [GFC3D_NSN_AC: Levenberg–Marquardt fallback](#nsn-lm-fallback)
- [GFC3D_NSN_AC on rigid bodies](#nsn-ac-rigid)
- [GFC3D_NSN_AC: proximal term on the reactions](#nsn-proximal)
  - [Proximal point rescue after a stall](#nsn-ppa-rescue)
- [NSN and NSGS on FEM problems](#nsn-fem-profile)
- [GFC3D_ADMM](#admm)
- [IPM linear systems](#ipm-linear-systems)
- [GFC3D_IPM_SNM stopping test](#ipm-stopping)
- [IPM fixed-pattern Newton matrices](#ipm-fixed-pattern)
- [GFC3D_IPM_ANM](#ipm-anm)
- [IPM solvers on Chute: stalls, Padé step, hybrid path follower](#ipm-chute)
- [rescaling of the problem by the driver](#rescaling)
- [existence check](#existence)

<a id="nsgs-velocity"></a>

## GFC3D_NSGS: velocity-update NSGS for the global friction-contact problem

Solver: `gfc3d_nsgs` (`numerics/src/FrictionContact/gfc3d_nsgs.c`), solver id
`SICONOS_GLOBAL_FRICTION_3D_NSGS` (605). It replaces the earlier body of `gfc3d_nsgs`, a
Jacobi-like sweep (one solve with M per sweep, then a projection with a fixed step for every
contact) that did not use the internal solver options.

### 1. The method

The global problem

```
M v = q + H r,      u = H^T v + b,      K* ∋ u + g(u) ⊥ r ∈ K   (per contact, 3D Coulomb)
```

reduces, with W = H^T M^{-1} H and q_red = H^T M^{-1} q + b, to the friction-contact problem
u = W r + q_red solved by `GFC3D_NSGS_WR` (reduction, then `fc3d_nsgs`). For contact i,
`fc3d_nsgs` solves the one-contact problem

```
u_i = W_ii r_i + q_i^loc,      q_i^loc = q_red,i + Σ_{j≠i} W_ij r_j.
```

`GFC3D_NSGS` runs the same iteration without W. It keeps the global velocity
v = M^{-1}(q + H r) = v_free + Z r, with v_free = M^{-1} q and Z = M^{-1} H, and uses

```
q_i^loc = H_i^T v + b_i − W_ii r_i,         W_ii = H_i^T Z_i   (3x3),
after a change δ_i of r_i:   v ← v + Z_i δ_i.
```

These are exact identities (H_i^T v + b_i = q_red,i + Σ_j W_ij r_j). With the same order of the
contacts, the same local solver, the same W_ii and the same local q, the iterates are those of
`GFC3D_NSGS_WR`. They differ only by rounding: W and q_red are assembled differently, and v
accumulates the updates.

Cost per contact: three sparse dot products with columns of H (local q) and three sparse
axpy with columns of Z (update), against one block row of W for `fc3d_nsgs`. W, whose block
rows may be long (fill-in of H^T M^{-1} H), is never formed.

### 2. Z = M^{-1} H

Z is built once per call, in CSC form, with its exact nonzeros (no drop tolerance, so the
iterates stay exact):

- `problem->M_inverse` given: Z = M_inverse · H;
- M block diagonal with contiguous blocks of at most 64 dofs (rigid bodies): blockwise
  inverse, then Z = M^{-1} H, as sparse as H. The partition is computed in O(nnz) by
  `NM_is_small_diagonal_block_matrix`. `NM_is_diagonal_block_matrix` is not used: a connected
  FEM matrix is for it one block of size n, which `NM_inverse_diagonal_block_matrix` then
  inverts as a dense matrix (minutes for 2·10⁴ dofs). It also sorts each connected component
  with a quadratic sort;
- otherwise (e.g. FEM mass matrix): one LU factorization of a sparse copy of M (run-time
  sparse LU, see `SPARSE_LINEAR_SOLVERS.md`), then for each contact one solve with the 3
  columns of H as right-hand sides. The cost is nc triple solves and the fill of Z may be
  large: Z_i is the response of the whole mesh to the contact forces of contact i.

The problem (M, H, q, b) is not modified.

### 3. Reuse of the fc3d_nsgs loop (hooks)

Shuffle, relaxation, freezing, filtering of the local solutions, the error evaluation
strategies, the tolerance manager and every local solver must behave exactly as in `fc3d_nsgs`.
The loop is therefore shared: `fc3d_nsgs` is `fc3d_nsgs_with_hooks(..., NULL)`
(`fc3d_nsgs_hooks.h`). The hooks are:

- `start_sweep`: v ← v_free + Z r every k sweeps
  (`iparam[SICONOS_GLOBAL_FRICTION_3D_NSGS_IPARAM_RECOMPUTE_V]`, default 1, 0 = never). This
  removes the drift of the accumulated updates and costs one product with Z, about one sweep;
- `before_local`: writes q_i^loc into the q of the problem given to the loop;
- `reaction_changed`: v ← v + Z_i (r_i − r_i^old), called at every write of a reaction (the
  accept step, filtered or not, and the relaxation pass of `NSGS_FC3D_BATCHED_PASSES`);
- `compute_error`: the full error of the reduced problem without W (below).

The problem given to the loop (proxy) has M = the diagonal blocks W_ii only (`NM_SPARSE_BLOCK`)
and q = the local q written by `before_local`. Every local update function computes
q + (block row of M)·r − (diagonal part)·r. With a diagonal-only M the off-diagonal sum is zero
and the diagonal terms cancel, so it gets exactly q_i^loc. This holds for the update functions
with their own formulas too (diagonalization, regularization, Glocker). The initializations of
the local solvers (ρ from W_ii, …) see the true diagonal blocks.

### 4. Error

During the iterations, the error is the one of the reduced problem, `fc3d_compute_error`, split
into `fc3d_compute_error_given_Mz`: W r = H^T (Z r) is given by the caller, and the scaling
(u_ref = |W r| + |q_red|, ρ_i = 1/‖W_ii‖_F) is unchanged. The light/full error decisions and the
number of iterations are therefore those of `GFC3D_NSGS_WR`. At the end, v = v_free + Z r is
recomputed from r (not taken from the accumulated v), u = H^T v + b, and the reported error is
`gfc3d_compute_error`, as for `GFC3D_NSGS_WR`.

### 5. Validation

`test_gfc3d_nsgs_vs_wr` (numerics FrictionContact tests) runs both solvers from r = 0 on the
GFC3D data files, as given and with M + c 1 1^T (dense, not block diagonal: general path of §2).
It covers 8 local solvers (default NSN_GP, NSN_GP_HYBRID, NSN, ProjectionOnCone,
…WithLocalIteration, …WithDiagonalization, …WithRegularization, QUARTIC), the plain, shuffled
(fixed seed), relaxed and full-error variants, and 1, 5 and 50 sweeps (3264 cases on
2026-12-14). The iteration counts and info
are equal. The reactions and global velocities agree to 2e-11 (relative). The final errors agree
to round-off. QUARTIC amplifies the rounding of W_ii to 3e-6 on the badly scaled problem with
coupled M, and is compared at 1e-4.

Writing this test exposed three bugs of the existing code, fixed with it:

- `globalFrictionContact_reduce_to_FrictionContact`, `NM_SPARSE_BLOCK` M: the inversion of M
  was done in place inside an `assert`. With `NDEBUG` it was skipped, so `GFC3D_NSGS_WR` (and
  every `_WR` solver) solved W = H^T M H. Otherwise it changed the M of the problem. A copy is
  now inverted.
- same function, `NM_DENSE` M: M was LU-factorized in place (not preserved), so the global
  velocity and the error computed afterwards used the LU factors as M (invisible when M is
  diagonal). M is now preserved.
- `fc3d_unitary_enumerative_free` (QUARTIC local solver) freed the local matrix. For a
  block-sparse problem that is a diagonal block of the problem (double free). Its initialization
  allocated a buffer that was lost at the first fill. The local problem now owns its matrix
  (`fc3d_local_problem_allocate` / `fc3d_local_problem_free`).

### 6. Performance

Benchmark `gfc3d_nsgs_benchmark.c` (siconos-tutorials,
`examples/friction_contact_solvers`, see its `README.md`). The problems are generated, with M and H
in `NM_SPARSE` storage:

- granular: spheres on a cubic lattice (6 dofs, M block diagonal), contacts with the +x, +y and +z
  neighbours and the floor (at most 7 per sphere);
- lid: two layers of spheres under a heavy plate that touches every sphere of the top layer, so
  one body has nx·ny contacts and W fills in;
- fem: grid nodes with 3 dofs, M = m I + k (graph Laplacian ⊗ I3) (sparse, not block diagonal),
  contacts at the nodes of the bottom face.

Both solvers start from r = 0 and run a fixed number of sweeps (tolerance 1e-300). The machine is
an arm64 Mac with Accelerate (`VECLIB_MAXIMUM_THREADS=1`), release build. In every case both
solvers did the same number of sweeps and reached the same error, and the reactions agree to
5e-13 (relative).
k is `SICONOS_GLOBAL_FRICTION_3D_NSGS_IPARAM_RECOMPUTE_V`. "WR, W" is the time to form W by
`globalFrictionContact_reduce_to_FrictionContact`. The time per sweep of WR is
(total − W)/sweeps, which includes the computation of the final velocities.

| case | n | nc | nnz W | nnz Z | sweeps | WR, W | WR total | WR sweep | new setup | new sweep k=1 / k=10 | new total k=1 / k=10 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| granular 20³ | 48 000 | 23 200 | 0.91 M | 0.23 M | 500 | 0.02 s | 2.35 s | 4.6 ms | 0.02 s | 4.6 / 4.5 ms | 2.31 / 2.26 s |
| granular 30³ | 162 000 | 79 200 | 3.1 M | 0.79 M | 200 | 0.07 s | 3.59 s | 17.6 ms | 0.06 s | 17.0 / 16.5 ms | 3.47 / 3.36 s |
| lid 20×20×2 | 4 806 | 2 720 | 1.5 M | 27 k | 500 | 0.01 s | 1.20 s | 2.4 ms | 0.002 s | 0.60 / 0.58 ms | 0.30 / 0.29 s |
| lid 40×40×2 | 19 206 | 11 040 | 23.4 M | 0.11 M | 500 | 0.21 s | 16.2 s | 32 ms | 0.01 s | 2.7 / 2.5 ms | 1.34 / 1.24 s |
| fem 20×20×6 | 7 200 | 400 | 0.48 M | 2.88 M | 500 | 0.12 s | 0.44 s | 0.6 ms | 0.61 s | 2.7 / 1.4 ms | 1.97 / 1.34 s |
| fem 10×10×30 | 9 000 | 100 | 30 k | 0.90 M | 500 | 0.04 s | 0.07 s | 0.05 ms | 0.24 s | 1.0 / 0.4 ms | 0.73 / 0.47 s |
| fem 30×30×4 | 10 800 | 900 | 2.4 M | 9.7 M | 300 | 0.56 s | 1.58 s | 3.4 ms | 1.82 s | 12.2 / 6.9 ms | 5.49 / 3.90 s |

The fem rows of WR are measured with the reduction of [NSN and NSGS on FEM problems](#nsn-fem-profile) §7 (sparse Cholesky,
W = YᵀY, factors reused for v). Before §5, M⁻¹ was formed densely: W took 3.8 s, 6.1 s and 9.2 s, and W kept its
structural zeros (1.44 M, 90 k and 7.3 M entries; the fem M does not couple x, y and z, so two
thirds of the entries of W are exact zeros, now dropped).

What the table shows:

- **Rigid bodies, few contacts per body (granular).** The run is 1–7 % faster. Z has the
  nonzeros of H, 4× fewer than W.
- **One body with many contacts (lid).** W has a dense block row and column for that body:
  23 M nonzeros against 0.11 M for Z. A sweep is 12× cheaper and the run 13× faster. The time
  to form W alone (0.21 s) is above the setup and 3 sweeps of `GFC3D_NSGS`.
- **Sparse, not block-diagonal M (fem).** W and Z are dense, and Z (n × 3nc) is larger than W
  (3nc × 3nc). The reduction no longer forms M⁻¹ and, for a symmetric M, needs only sparse
  triangular solves: its setup is 3–6× cheaper than that of `GFC3D_NSGS`. A sweep of WR is also
  cheaper (2–4× with k = 1), so **use `GFC3D_NSGS_WR`** for FEM problems (3.5–11× faster here).
  `GFC3D_NSGS` only gains when W has more nonzeros than Z (one body with many contacts).
- **Recompute interval.** With k = 10 or k = 0 (never), the reactions still agree with WR to
  5e-13 on these runs. For a sparse Z (rigid bodies) the recomputation is cheap and k = 1 costs
  almost nothing. For a dense Z it doubles the cost of a sweep.

*(Formerly `docs/devel/GFC3D_NSGS_VELOCITY.md`.)*

<a id="nsn-lm-fallback"></a>

## GFC3D_NSN_AC: Levenberg–Marquardt fallback and default formulation

Solver: `gfc3d_nonsmooth_Newton_AlartCurnier` (`numerics/src/FrictionContact/gfc3d_nonsmooth_Newton_AlartCurnier.c`),
solver id `SICONOS_GLOBAL_FRICTION_3D_NSN_AC`.

### 1. The method

The global friction-contact problem (velocity v, local velocity u, reaction r)

```
M v - H r = f,      u = H^T v + w,      (u, r) satisfy the Coulomb law (3x3 per contact)
```

is written as a system of nonsmooth equations Ψ(x) = 0, x = (v, u, r), where the Coulomb law of
each contact is replaced by a 3×3 function F(r, u) (`compute_ac_fun_3x3`). The semi-smooth Newton
iteration solves

```
J(x_k) d_k = -Ψ(x_k),     x_{k+1} = x_k + α_k d_k,
```

with α_k given by a Goldstein–Price line search on the merit function q(x) = ½‖Ψ(x)‖²
(`global_linesearch_goldstein_price`), or α_k = 1 without line search.

Two formulations of F are available (`SICONOS_FRICTION_3D_NSN_FORMULATION`):

- **Alart–Curnier** (`..._ALARTCURNIER_STD`): radius of the friction disk μ·max(0, r_N − ρ_N u_N)
  (projected normal reaction);
- **Jean–Moreau** (`..._JEANMOREAU_STD`): radius μ·r_N (current normal reaction), hence an extra
  coupling ∂F_T/∂r_N = −μ (r_T − ρ_T u_T)/‖r_T − ρ_T u_T‖ outside the disk.

The local Jacobians of both were checked branch by branch (normal part open/closed, tangential
part inside/outside the disk): they are the derivatives of F.

Optional shift regularization (`SICONOS_FRICTION_3D_NSN_REGULARIZATION`, `..._REGUL` = ε):
the step solves (J + εI) d = −Ψ.

### 2. The failure (FCLIB collection, `gfc3d_TEST_NSN_COLLECTION_FCLIB`)

On `Spheres-i099-356-679` (356 contacts, 12000 dofs) and `Box_Stacks-i0122-82-5` (82 contacts),
with tolerance 1e-5, ε = 1e-6 and 1000 iterations, the Jean–Moreau presets with line search did
not converge (error ~2e-4 after 1000 iterations), while every Alart–Curnier preset with line
search converged in 4–20 iterations. The failure was already present before the 2026-11 changes.

Iteration log (Jean–Moreau, line search, ε = 1e-6, Spheres): normal progress for 24 iterations,
then at iteration 24 a full step brings ‖Ψ‖ from 1.4 to 2.6e-4 and the contact statuses freeze
(90 open, 222 stick, 44 slip); afterwards ‖Ψ‖ stays at 2.134e-4 for hundreds of iterations, the
line search accepting only steps of 1e-5…2e-4 (1e-16 without regularization).

Diagnosis:

- the Jacobian is nearly singular at that point: without regularization the Newton system is
  solved only to ‖J d + Ψ‖ ≈ 1e-4…2e-6 for ‖Ψ‖ ≈ 2e-4 (LU on a nearly singular matrix);
- with the shift (J + εI) d = −Ψ, the components of d along the directions of the small
  singular values σ of J are multiplied by ~1/ε: ‖d‖ ≈ 0.1, a step that crosses many kinks of
  the nonsmooth function, so the linear model is useless and the line search only accepts tiny
  steps: the iterate is stuck at a point where q no longer decreases although Ψ ≠ 0;
- the outcome depends erratically on ε (0: stall, 1e-10: stall, 1e-8: converged in 26
  iterations, 1e-6: stall): the iterates fall or not in the basin of the solution.

A plausible origin of the near-singularity is redundant sticking contacts (each sticking contact
acts as 3 bilateral constraints u = 0; several on the same body make the reactions non unique);
not verified on these problems.

### 3. The Levenberg–Marquardt fallback

When the Newton iteration stalls, i.e. ‖Ψ_k‖ > 0.99 ‖Ψ_{k-1}‖
(`GFC3D_NSN_AC_LM_STALL_RATIO`), the direction of the iteration is computed from

```
(J^T J + λ I) d = -J^T Ψ,     λ = c ‖Ψ_k‖     (c = SICONOS_FRICTION_3D_NSN_LM_COEF)
```

(`gfc3d_nsn_ac_lm_direction`), then the usual line search is applied. Properties:

- d is a descent direction of q for any λ > 0: ∇q·d = (J^T Ψ)·d = −d^T (J^T J + λI) d < 0;
- along a singular direction of J (singular value σ) the component of d is
  σ/(σ² + λ) × (component of Ψ): damped instead of amplified (1/ε for the shift);
- λ ∝ ‖Ψ‖ vanishes at a solution, so the fast local convergence of Newton is recovered as soon
  as the iteration progresses again (the next iterations use the Newton direction).

The fallback only acts on stalled iterations: when Newton progresses, the iterates are unchanged.
Its cost is the product J^T J and its LU factorization (instead of the LU of J) on the stalled
iterations only. If the factorization fails, the Newton direction is used.

Options (`FrictionContact_options.h`):

| option | index | default | meaning |
|---|---|---|---|
| `SICONOS_FRICTION_3D_NSN_LM_FALLBACK` | iparam 23 | 1 (GFC3D_NSN_AC), 0 (FC3D_NSN_AC/FB/NM) | 0: off, 1: on |
| `SICONOS_FRICTION_3D_NSN_LM_COEF` | dparam 6 | 1.0 | c in λ = c‖Ψ‖ |
| `SICONOS_FRICTION_2D_NSN_LM_FALLBACK` | iparam 28 | 0 | GFC2D_NSN_AC |
| `SICONOS_FRICTION_2D_NSN_LM_COEF` | dparam 6 | 1.0 | GFC2D_NSN_AC |

The direction and the stall test are shared (`numerics/src/NonSmoothSolvers/nonsmooth_newton_levenberg_marquardt.{h,c}`:
`nonsmooth_newton_lm_direction`, which works on a sparse copy of a dense or sparse-block
Jacobian, and `nonsmooth_newton_lm_is_stalled`). On a Levenberg–Marquardt step the
Goldstein–Price line search is bounded by α ≤ 1 (the direction is already damped; with the
unbounded bracket [1e-16, 1e10] and few line-search iterations, as the 10 of GFC2D_NSN_AC, the
step could end up at ~5e9 and the iteration diverged).

Limitation: without line search (`SICONOS_FRICTION_3D_NSN_LINESEARCH_NO`) the iteration is not
globalized and the fallback does not help (Box_Stacks, Jean–Moreau, no line search: full steps
cycle around ‖Ψ‖ ≈ 1.1e-3 with or without it).

#### Other solvers (GFC2D_NSN_AC, FC3D_NSN_AC/FB/NM): available, off by default

The fallback was added to `gfc2d_nonsmooth_Newton_AlartCurnier.c` and to the reduced 3D
solvers (`fc3d_nonsmooth_Newton_solvers.c`), but enabling it by default degraded them:

- GFC2D (`test_gfc2d_nsn_vs_fc2d_nsgs`, `gfc2d_TEST_NSN_COLLECTION_1`): after a slow phase of
  Newton (‖Ψ‖ decreasing by < 1% per iteration), the first Levenberg–Marquardt step (α = 1)
  moved the iterate to a wrong region (contact statuses from 196 open / 34 sliding to 1 open /
  229 sliding) where the residual was a bit smaller; the iteration then crept and never
  converged, while Newton alone converges to the solution of the reference NSGS solver;
- FC3D_NSN_AC on `Capsules-i100-889`: 132 iterations (error 7.6e-7) without the fallback,
  not converged after 200 iterations (2.5e-4) with it (triggered every other iteration);
- requiring 3 consecutive stalled iterations instead of 1 did not fix GFC2D and lost the
  rescue of GFC3D on Spheres.

The fallback is therefore enabled by default only for GFC3D_NSN_AC, where it was validated;
for the other solvers it remains available as an option. A more robust globalization (trust
region, non-monotone line search) would be needed to make it a default there.

### 4. Default formulation

The default formulation of `GFC3D_NSN_AC` is now **Alart–Curnier** (it was Jean–Moreau). This
changes the default behaviour of the solver (e.g. the python `GlobalFrictionContactProblem.solve`
helper without options); the Jean–Moreau formulation remains available with
`SICONOS_FRICTION_3D_NSN_FORMULATION_JEANMOREAU_STD`.

### 5. Results (macOS arm64, tolerance 1e-5, ε = 1e-6, max 1000 iterations)

`gfc3d_TEST_NSN_COLLECTION_FCLIB` (9 presets × 2 problems):

| case | problem | preset | before | after |
|---|---|---|---|---|
| 4 | Box_Stacks | JM, no line search | error 1.1e-3 (1000 it.) | unchanged, expected failure |
| 10 | Spheres | AC, no line search | error 1.9 | unchanged, expected failure |
| 12 | Spheres | JM, Goldstein–Price | error 2e-4 (1000 it.) | converged (26 it., error 1.2e-10) |
| 13 | Spheres | JM, no line search | error 4.9 | unchanged, expected failure |
| 16 | Spheres | JM, line search, warm start auto | error 2e-4 (1000 it.) | converged |
| others | | | converged | converged (unchanged) |

Run time of the collection: 39 s → 7.8 s. All the other tests (194 with FCLIB and HDF5, 181 in
the release configuration) pass.

### 6. Update (2026-12-07): scaled LM, one LM iteration at a time, scaled rho

On a FEM problem (3D LMA block, [NSN and NSGS on FEM problems](#nsn-fem-profile) §3 finding 4 and §8) the fallback
never let go. The velocity columns of J are of order ‖K‖ ≈ 1e5, the reaction columns of order
1, so λI with λ = ‖Ψ‖ froze the reactions, and every slow LM step selected LM again. For the
global solvers (`GFC3D_NSN_AC`, `GFC2D_NSN_AC`), the fallback now:
- solves (JᵀJ + λD)d = −JᵀΨ with D = diag(JᵀJ) (`nonsmooth_newton_lm_direction_scaled`;
  `nonsmooth_newton_lm_direction`, D = I, stays for the reduced solvers and the plasticity NSN);
- uses LM for one iteration at a time: the next iteration tries Newton again.

The default rho of the global solvers is also scaled: rho_i = 0.05 / (H_iᵀ diag(M)⁻¹ H_i).

`gfc3d_TEST_NSN_COLLECTION_FCLIB` with these changes:

| case | problem | preset | §5 | now |
|---|---|---|---|---|
| 4 | Box_Stacks | JM, no line search | error 1.1e-3, expected failure | converged |
| 10 | Spheres | AC, no line search | error 1.9, expected failure | converged |
| 13 | Spheres | JM, no line search | error 4.9, expected failure | converged |
| others | | | converged | converged |

Run time of the collection: 5.5 s (scaled rho, old LM) → 0.23 s. Cases 4 and 10 converge with the
scaled rho alone, case 13 needs the new LM too. The expected failures are removed from
`gfc3d_test_collection.c.in`. The limitation of §3 (no globalization without line search) is
therefore not reached on these problems any more.

Note: the FCLIB collections need `-DWITH_FCLIB=ON -DWITH_HDF5=ON`; `WITH_HDF5` is not declared as
an option in the CMake files (only tested), so it must be given explicitly.

*(Formerly `docs/devel/GFC3D_NSN_LM_FALLBACK.md`.)*

<a id="nsn-ac-rigid"></a>

## GFC3D_NSN_AC on rigid bodies: rho from the exact diagonal blocks of W (2026-12-10)

### Observation

On the FCLIB rigid-body problems GFC3D_NSN_AC solved far fewer problems than GFC3D_NSN_AC_WR,
while it was better on BoxStacks and the elastic LMA block:

| benchmark | NSN_AC | NSN_AC_WR | only NSN_AC | only NSN_AC_WR |
|---|---|---|---|---|
| Spheres, tol 1e−4, per vector (116) | 93 | 111 | 2 | 20 |
| Capsules, tol 1e−8 (200) | 45 | 77 | 9 | 41 |
| BoxStacks + LMA_block, tol 1e−8 (39) | 31 | 23 | 8 | 0 |

Both are Newton iterations on the same Alart–Curnier function; the global one eliminates v
exactly, so with the same rho, line search and safeguards they would give the same iterates.
They do not (equal iteration counts on 13 of the 91 Spheres problems both solve). The default
options differ by: rho (SPLIT_SPECTRAL_NORM on 0.05 × the diagonal approximation
W_cc ≈ H_cᵀ diag(M)⁻¹ H_c, against SPECTRAL_NORM of the exact W_cc), the Levenberg–Marquardt
fallback ([GFC3D_NSN_AC: Levenberg–Marquardt fallback](#nsn-lm-fallback), NSN_AC only), the zero-diagonal regularization of the
global Newton matrix (NSN_AC only, no effect on the direction), the line search budget.

### Study (`/scratch/vincent/claude/fclib_bench/nsn_study`)

66 problems: Spheres 20 (12 where NSN_AC failed, the 2 where NSN_AC_WR failed, 6 both solved;
tol 1e−4 per vector), Capsules 20, BoxStacks 16, LMA_block 10 (tol 1e−8 per contact); timeout
60 s, 4 jobs. Problems solved:

| set | AC | AC, rho without 0.05 | AC, no LM | both | WR |
|---|---|---|---|---|---|
| Spheres | 8 | **16** | 8 | 13 | 18 |
| Capsules | 4 | 5 | **9** | 7 | 8 |
| BoxStacks | **9** | **9** | 6 | 6 | 3 |
| LMA_block | 8 | 8 | 8 | 8 | 7 |

- **rho.** The factor 0.05 (`GLOBAL_FRICTION_NSN_RHO_DIAGONAL_FACTOR`) compensates the diagonal
  approximation of W, which overestimates rho by 2 to 13 on FEM meshes ([NSN and NSGS on FEM problems](#nsn-fem-profile)).
  For rigid bodies M is block diagonal (diagonal for spheres): the approximation is exact or
  close, and the factor made rho 20 times too small. Removing it doubles the Spheres solved.
- **LM fallback.** It helps on BoxStacks and hurts on Capsules (below).

### Change

`globalFrictionContact_compute_rho_from_diagonal_blocks()` (`GlobalFrictionContactProblem.c`):
when M is `NM_SPARSE` and block diagonal with blocks of size ≤ `GLOBAL_FRICTION_RHO_MAX_BLOCK`
(64; `NM_is_small_diagonal_block_matrix`), each block of M is inverted
(`NM_inverse_diagonal_block_matrix`) and W_cc = H_cᵀ M⁻¹ H_c is exact (M may be non symmetric:
Capsules); rho then follows the same split-spectral-norm rule. Otherwise (FEM, connected M) the
diagonal approximation is used as before. GFC3D_NSN_AC and GFC2D_NSN_AC apply the factor 0.05
only to the approximated blocks.

Study set, new default:

| set | AC before | AC now | WR |
|---|---|---|---|
| Spheres | 8 | 16 | 18 |
| Capsules | 4 | 5 | 8 |
| BoxStacks | 9 | 9 | 3 |
| LMA_block | 8 | 7 (same iterates; one 50 s run over the 60 s budget under load) | 7 |

Full `ctest --preset fclib`: 220 tests pass.

### Levenberg–Marquardt trigger rules (study, 2026-12-10, not adopted)

Correction of the first version of this note: the Capsules problem nc-116-15798 converged
without LM in 16 iterations with the **old** rho (0.05 factor); with the exact blocks it fails
with and without LM (residual stuck near 1.3e−4: a full Newton step every third iteration, two
steps of ~1e−5 in between). On Capsules the gap to NSN_AC_WR is mostly rho: the old, 20 times
smaller rho without LM solved 9 of 20 (15174, 15798, 19480, 20755, 28366 among them), the exact
rho 5 (LM) or 7 (no LM), NSN_AC_WR 8.

Rules compared with the exact-block rho (scratch copy of `gfc3d_nonsmooth_Newton_AlartCurnier.c`
with a rule switch, `/scratch/vincent/claude/fclib_bench/nsn_study/lmrule`), same sets and settings as
above, max 1000 iterations:

| rule | Spheres (20) | Capsules (20) | BoxStacks (16) | total |
|---|---|---|---|---|
| R0 current: LM after 1 stalled iteration, never twice in a row | 16 | 5 | 9 | 30 |
| no LM | 13 | 7 | 6 | 26 |
| R1 merit: at a stall, line search on both Newton and LM, keep the lower residual | 15 | 5 | 9 | 29 |
| R2 backoff: the k-th LM needs 2^(k−1) consecutive stalls | 16 | 7 | 7 | 30 |
| R3 LM only after a failed Newton line search | 16 | 7 | 7 | 30 |
| R4 LM after 3 stalled iterations | 16 | 6 | 11 | 33 |
| NSN_AC_WR | 18 | 8 | 3 | 29 |

- R1 changes nothing on Capsules: at the stalls the Newton step gives almost no decrease and
  the LM step ~20 %, so the merit comparison picks LM, as R0 does. Comparing the steps of one
  iteration cannot tell that the short Newton steps would lead to a full step later.
- R2 and R3 are, on Capsules, close to "no LM" and lose 2 BoxStacks problems that need LM.
- R4 solves the most (+3 on BoxStacks), but those runs take 280 to 580 iterations, and it
  loses nc-639-13 (time-out) and 2 Capsules gained by R2/R3. The header remark that 3 stalled
  iterations came too late was measured with the old rho.

No rule wins on every class; the differences (3 problems of 56) are within what one changed
step does on these hard problems. The default trigger is kept. The larger gain left is rho on
Capsules (M with 312 off-diagonal, non-symmetric entries in its 6x6 blocks; diagonal for Spheres): the exact rho is too large there, while it is right on
Spheres.

### rho factor on the exact blocks (study, 2026-12-10, not adopted)

Factor f applied to the exact-block rho (scratch library), problems solved:

| f | LM | Spheres (20) | Capsules (20) | BoxStacks (16) |
|---|---|---|---|---|
| 1 (default) | on | 16 | 5 | 9 |
| 0.5 | on | 16 | 4 | 10 |
| 0.2 | on | 16 | 5 | 11 |
| 0.1 | on | 16 | 4 | 8 |
| 0.05 | on | 8 | 4 | 9 |
| 1 | off | 13 | 7 | 6 |
| 0.5 | off | | 7 | 6 |
| 0.2 | off | | 9 | 6 |
| 0.05 | off (= the former default on Capsules, same iterates) | | 9 | 6 |
| NSN_AC_WR | | 18 | 8 | 3 |

Capsules needs a small rho **and** no LM; BoxStacks needs LM; Spheres needs LM and f ≥ 0.1.
f = 0.2 with LM gains 2 BoxStacks problems but doubles the Spheres time (median 11 iterations
instead of 9). The default f = 1 is kept: no single setting is best on every class.

The split rule (normal 1/W_nn, tangent 1/‖W_tt‖) and the spectral norm of NSN_AC_WR
(1/‖W_cc‖ for the three components) differ only on the normal component, by 2 to 3 on
Capsules and 3.5 on Spheres (W_tt/W_nn): NSN_AC_WR's rho is close to the exact split rho.

### Kinks of the Alart–Curnier function (2026-12-10)

**Census** (scratch instrumentation; distance relative to |r| + |ρu|):

- BoxStacks nc-638 (fails): the iterates drift onto the cone boundary
  ‖r_t − ρu_t‖ = μ(r_n − ρu_n) and stay there: after 300 iterations ~210 of 638 contacts are
  within 1e−10 of it, 40 to 140 within 1e−14 (on the kink to round-off), probably the
  degenerate contacts of the stacks (friction force not unique).
- Capsules nc-116 (fails): 1 or 2 contacts near a kink.
- Normal kink r_n − ρu_n = 0: never observed.

**Choice of the element at the cone boundary.** `computeAlartCurnierSTD` takes the stick
element (A_t = ρI, B_t = 0) on the boundary, like the tools projections (below). A wrapper
taking the slip element instead, always or at random (seeded), on the contacts within a
tolerance of the boundary (Capsules + BoxStacks, LM on):

| variant | Capsules (20) | BoxStacks (16) |
|---|---|---|
| stick (current) | 5 | 9 |
| slip, tol 1e−10 | 5 | 10 |
| random, tol 1e−10, seed 1 | 5 | 11 |
| random, tol 1e−10, seed 7 | 5 | 9 |
| random, tol 1e−6 | 5 | 9 |
| slip, tol 1e−6 | 5 | 9 |

The differences depend on the seed and are of the size of the run-to-run changes of these
hard problems (some runs 2–6 times faster, nc-660-9 from 43 to 300–600 iterations): not
adopted. On a degenerate contact both one-sided elements are poor; a full Newton step from
either lands back on the kink.

**Bug fixed: zero radius.** For an open contact (r_n − ρu_n < 0) or μ = 0 the radius
μ(r_n − ρu_n)₊ is 0 in a whole neighbourhood, and the tangential part F_t = r_t − P_{0}(…) = r_t
is smooth there, with A_t = 0, B_t = I. The test `RV <= Radius` sent RV = 0 (exact zero
tangential argument, e.g. vertical falls) to the disk branch, A_t = ρI, B_t = 0, which is not
an element of the generalized Jacobian (same F value). Fixed in `computeAlartCurnierSTD` and
`computeAlartCurnierSTDOld` (disk only for Radius > 0). On the study set the case never occurs:
same status and iterations on the 66 problems (two LMA_block runs close to the 60 s time-out
changed with the load only; nc-2112-2 rerun without time-out: 14 iterations before and after).

Not a bug: `computeAlartCurnierJeanMoreau` (Christensen–Pang, radius μ r_n). Its radius
depends on r itself: near r = 0 with a separating u, the stick region r_n > 0, |r_t| < μ r_n
exists, and the disk element is a valid one-sided limit (finite-difference check below); a
zero-radius element there is not. Left unchanged.

Not fixed: the generated functions (`fc3d_AlartCurnierFABGenerated.c` and siblings, used by
the GENERATED formulation, e.g. FC3D_NSN_AC of NSN_AC_WR) take the disk branch when
RV ≤ max(ε, μ(r_n − ρu_n)₊), ε = 2.2e−16: the generator must be changed.

**Comparison with the tools projections** (`numerics/src/tools/convex_sets`): same
convention at every kink — the constant side where the projection is constant on one side
(orthant `x > 0`, box at a bound, SOC apex and polar boundary: J = 0, the "open" choice of the
AC normal part), the identity side on the boundary of a ball or cone (ball `n <= R`, SOC
`t <= μ x_N`, rolling cone: J = I, the "stick" choice). Exception, now fixed:
`ball_projection_jacobian` and `cylinder_projection_jacobian` with R = 0 at x = 0 returned I
where the projection on {0} is constant (J = 0). The code came from the Von Mises Jacobians
(radius = yield stress > 0, case unreachable) and was moved to the tools in a5aaeeaba, where it
also serves the Tresca set (`CONVEX_SET_POSITIVE_CYLINDER`, zero threshold possible). Now
R <= 0 gives J = 0 (the "outside" formula would give 0/0); checked in `test_projection.c`.

**Finite-difference check** (scratch program against the library): away from the kinks the
analytic Jacobians of the ball, cylinder and SOC projections and of the STD and Christensen–Pang
AC functions agree with central differences to 1e-11–1e-9. At each kink (ball and cylinder
boundary and R = 0, SOC cone boundary, polar boundary and apex, AC cone boundary, open contact
with u_t = 0, r = u = 0) the returned matrix is compared with the finite-difference Jacobians at
2000 random points x₀ + 1e−6 d (step 1e−10): it equals one of them to 1e−7 or better, i.e. it is
an element of the B-subdifferential. The former elements of the ball with R = 0 (I) and of the STD open contact
with u_t = 0 (A_t = ρI, B_t = 0) differ from the only limit there (J = 0; A_t = 0, B_t = I).

*(Formerly `docs/devel/GFC3D_NSN_AC_RIGID.md`.)*

<a id="nsn-proximal"></a>

## GFC3D_NSN_AC: proximal term on the reactions (2026-12-15)

Default of `SICONOS_FRICTION_3D_NSN_REGULARIZATION` since 2026-12-15:
`SICONOS_FRICTION_3D_NSN_REGULARIZATION_PROXIMAL`, coefficient
`dparam[SICONOS_FRICTION_3D_NSN_TAU]` = 1.

### Why

The unknowns of the Newton iteration are (v, u, r) and its matrix is
J = [−M 0 H; Hᵀ −I 0; 0 A B]. On a stuck contact the Alart–Curnier rows are A_t = ρI,
B_t = 0: the tangential reaction is fixed only through H r. On rigid-body problems H is rank
deficient whenever two flat faces touch at several points (Bullet's contact manifolds give up to
four): the tangential reactions of these points are not unique, and J is singular on them.
Measured by dense SVD of M^{-1/2} H on two Chute problems of a 1024-rock simulation:

| problem | 3 nc | 3 nc − rank(H) | nc − rank(H_N) |
|---|---|---|---|
| Chute 6144 dofs, nc 1013 | 3039 | 932 (31 %) | 0 |
| Chute 6144 dofs, nc 1850 | 5550 | 1855 (33 %) | 0 |

Every redundant direction is tangential. NSN then alternated a Newton step that the line search
cut to 1e−4 … 1e−8 with a Levenberg–Marquardt step (the fallback), and the error stayed between
1e−4 and 1e−2 after 200 iterations on all six Chute problems tried (1013 to 3615 contacts), even
from an ADMM point at 1e−4. The default ZERO_DIAGONAL regularization does not help: it only
fixes the LU pivoting and refines back to the singular J.

### Scheme

The Alart–Curnier equations become Φ_AC(u, r) + τ_k (r − r_k) = 0, linearized at the iterate:

    (J + τ_k D) d = −Ψ(x_k),   D = diag(s_i) on the reaction unknowns,
    τ_k = min(1, c ε_{k−1}),   c = dparam[SICONOS_FRICTION_3D_NSN_TAU] (default 1),
    s_i = ρ_i W_ii,

ε_{k−1} the relative error of the previous iterate (`gfc3d_compute_error`, 1 at the first
iteration), W_ii the reference of the split rule for ρ (exact diagonal blocks of W when M is
block diagonal, otherwise the diagonal approximation H_iᵀ diag(M)⁻¹ H_i;
`globalFrictionContact_compute_rho_from_diagonal_blocks`). The system is solved as it stands,
without refinement back to J; the line search and the LM fallback are unchanged.

- Among the reactions that solve the linearized problem, the step picks the one closest to r_k;
  the term vanishes with the error, so a limit point solves the original problem (regularized
  Newton for problems with non-isolated solutions).
- Scale. On a stuck component the row reads ρ_i du_i + τ s_i dr_i with du_i ≈ W_ii dr_i, so
  s_i = ρ_i W_ii makes τ relative to the other term of the row. With the default ρ, s_i = 1 on
  rigid bodies (exact blocks) and s_i = 0.05 (GLOBAL_FRICTION_NSN_RHO_DIAGONAL_FACTOR) on meshes.
  Without s (τ alone, compared with the dimensionless B), a one-contact problem with M = I
  (dense, so the approximated ρ = 0.05) took 16 iterations to 1e−8 instead of 1: the error
  decreased by 0.84 per iteration while τ dominated ρW. With s: 5 iterations (quadratic once
  τ is small). A first version with τ = c ‖Ψ‖ mixed the units of the residual (forces and
  velocities): c = 1 was too strong on the FEM LMA block (4 of 10 problems lost to the
  timeout) and on BoxStacks.
- τ is added on every reaction component, so B has no zero diagonal entry left: no
  refinement solves, hence the lower time per iteration below.

### Results

Study set of 2026-12-10 ([rigid bodies](#nsn-ac-rigid); 60 s timeout, Mac, first version
τ = c ‖Ψ‖ bounded by 1):

| set | ZERO_DIAGONAL | c = 0.1 | c = 1 |
|---|---|---|---|
| Spheres (20, tol 1e−4) | 16 | 18 | 19 |
| Capsules (20) | 5 | 13 | 13 |
| BoxStacks (16) | 11 | 14 | 9 |
| LMA_block (10) | 10 | 10 | 6 |

FCLIB `Global/siconos` (1106 problems), tol 1e−8, error per vector, timeout 120 s, scale-free
τ (Linux workstation, 24 jobs per variant, one BLAS thread each):

| class | ZERO_DIAGONAL | c = 0.1 | c = 1 |
|---|---|---|---|
| BoxStacks (16) | 11 | 12 | 12 |
| Capsules (200) | 47 | 93 | 99 |
| Chute (175) | 4 | 11 | 14 |
| KaplasTower (200) | 30 | 62 | 69 |
| LMA_block (25) | 15 | 15 | 15 |
| PrimitiveSoup (190) | 19 | 31 | 38 |
| Spheres (200) | 77 | 78 | 86 |
| Spheres1mm (54) | 1 | 0 | 0 |
| Spheres1mmScaled (46) | 2 | 4 | 2 |
| total | 206 | 306 | 335 |

Second run, same settings, of the final code (scale s_i = ρ_i W_ii) against the unscaled τ and
ZERO_DIAGONAL (3 × 24 jobs at once, hence a few more timeouts on LMA_block than above):

| class | ZERO_DIAGONAL | c = 1, unscaled | c = 1, scaled (default) |
|---|---|---|---|
| BoxStacks (16) | 11 | 12 | 12 |
| Capsules (200) | 47 | 99 | 100 |
| Chute (175) | 4 | 14 | 14 |
| KaplasTower (200) | 29 | 69 | 69 |
| LMA_block (25) | 11 | 14 | 14 |
| PrimitiveSoup (190) | 19 | 37 | 37 |
| Spheres (200) | 77 | 85 | 85 |
| Spheres1mm (54) | 1 | 0 | 0 |
| Spheres1mmScaled (46) | 2 | 2 | 2 |
| total | 201 | 332 | 333 |

The scaling changes nothing measurable on FCLIB (on rigid bodies s_i = 1); it matters for a dense
or mesh M (s_i = 0.05), as in the one-contact example above. The scaled default gains 142
problems over ZERO_DIAGONAL and loses 10; on the 191 solved by both, same iterations (median
ratio 1.00), time × 0.77; the median error of the failures drops from 1.1e−4 to 2.1e−6.

- c = 1 solves 141 problems that ZERO_DIAGONAL does not, and loses 12 (at most 3 per class).
- On the 182 problems solved by the three variants: same number of iterations (median ratio
  1.00), time × 0.80 (c = 0.1) and × 0.67 (c = 1), the refinement solves being gone.
- c = 1 needs more iterations than c = 0.1 on PrimitiveSoup (median 56 against 22 on the
  solved problems) and solves 7 more there.
- About half the runs time out in every variant (Chute, large Spheres, PrimitiveSoup,
  Spheres1mm, Spheres1mmScaled): one sparse LU of J per iteration dominates there.

### What it does not fix: the Chute packings

On the Chute problems of the 1024-rock run, the proximal term brings the error from 5e−3 to
1e−4 at best (nc 1013), still far from 1e−8; a fixed τ (proximal point) does not converge
either. The iterates do not drift onto the cone boundary (same counts of sticking contacts and
of contacts with ‖r_t‖ = μ r_n as at the ADMM points). The basin of the Newton iteration is
small: started from an ADMM point at 1e−7, NSN converges in 1 or 2 iterations; from 1e−6 it
does not. The ADMM point at 1e−5 is at distance 0.036 (1.5 % of ‖r‖) from the 1e−8 solution:
the problem is close to degenerate, as its existence margin says (η_rel ≈ 1e−4,
[existence check](#existence)). ADMM down to 1e−7, then NSN, is the working combination there
(5600 ADMM iterations, about 2 s, on the nc 1013 problem).

<a id="nsn-ppa-rescue"></a>

### Proximal point rescue after a stall (default since 2026-12-22)

`iparam[SICONOS_FRICTION_3D_NSN_PROXIMAL_POINT_RESCUE]` = 1 (default; 0 switches it off).

**Origin.** As the *main* scheme, the proximal point method with a corrected right-hand side
(scratch prototype, 2026-12-15) was worse than the proximal term above: 316 against 337 on the
FCLIB set (38 gained, 59 lost, 1.17 × the iterations on the common problems). But on the 251
non-timeout failures of the unscaled τ it solved 30 against 8: its linear convergence costs
iterations where Newton works and helps where Newton stalls. Hence a rescue, entered only
after a stall.

**Scheme.** The proximal term of the default regularization is recentred at each iterate
(centre r_k): it only regularizes the Newton matrix. The rescue holds the centre r̄ over
several iterations and solves the proximal problem F(x) = Φ_AC(u, r) + τ D (r − r̄) = 0
(with the equilibrium and velocity rows of Ψ unchanged), linearized with the corrected
right-hand side:

    (J + τ D) d = −(Ψ(x) + τ D (r − r̄)),   D = diag(ρ_i W_ii) as above.

- **New centre** r̄ = r when ‖F‖ ≤ 0.1 ‖Ψ(r̄)‖ or after 10 iterations on the same centre;
  τ = min(1, c ε) at each centre (c = `dparam[SICONOS_FRICTION_3D_NSN_TAU]`, ε the current
  error). The solution of the proximal problem is the reaction closest to r̄ (D-weighted) among
  the ones that solve the linearized problem, which selects one of the non-unique tangential
  reactions; at a fixed point (r = r̄) it solves the original problem.
- **Line search:** Armijo backtracking on ‖F‖² (coefficient 1e−4), with a *strict* decrease
  and at most 20 halvings (steps below 1e−6 are failures).
- **Exit:** when this line search fails, the step is not taken and the run goes back to the
  Newton / LM iteration from the current iterate (stall counter reset).
- **Entry:** a stall (residual decreased by less than 1 % over the stall window) when the
  previous iteration was a Levenberg–Marquardt step ([LM fallback](#nsn-lm-fallback)), or
  at once when the LM fallback is off. At most 2 activations per run.
- **Memory:** one vector of size 3 nc (the centre).

The guards come from a first version that lost problems near convergence (KaplasTower
nc 810): the rescue fired with the error already near the tolerance, and the line search
accepted steps of 1e−20, for which the Armijo condition holds to round-off without any
decrease. With the strict decrease, the halving limit, the exit on failure and at most 2
activations: 27 against 26 solved on a 56-problem study set (Mac), no loss.

**Results.** FCLIB `Global/siconos` (1106 problems), tol 1e−8, error per vector, timeout
120 s, zero start (Linux workstation, 2026-12-21):

| class | NSN_AC (rescue off) | NSN_AC + rescue | gained / lost |
|---|---|---|---|
| BoxStacks (16) | 12 | 14 | 2 / 0 |
| Capsules (200) | 100 | 111 | 12 / 1 |
| Chute (175) | 14 | 14 | 0 / 0 |
| KaplasTower (200) | 70 | 79 | 11 / 2 |
| LMA_block (25) | 16 | 16 | 0 / 0 |
| PrimitiveSoup (190) | 37 | 48 | 11 / 0 |
| Spheres (200) | 86 | 86 | 0 / 0 |
| Spheres1mm (54) | 0 | 0 | 0 / 0 |
| Spheres1mmScaled (46) | 2 | 2 | 0 / 0 |
| total | 337 | 370 | 36 / 3 |

- The gains are runs that stopped at the iteration limit (failed: 319 → 285; median error of
  these failures 8.8e−6 → 5.6e−6); the timeouts do not change.
- On the 334 problems solved by both: median time ratio 1.01, median iteration ratio 1.00
  (the rescue is entered only after a stall); 27 problems more than 1.5 × slower, at most
  2.2 ×. The higher median times of the table (PrimitiveSoup 0.55 → 0.84 s) come from
  the harder problems added to the solved set.
- Chute and the Spheres classes are unchanged: the rescue does not cure the near-degenerate
  packings ([above](#what-it-does-not-fix-the-chute-packings)), nor the timeouts (one LU of J
  per iteration).

### Open
- `GFC2D_NSN_AC` keeps ZERO_DIAGONAL (same Newton matrix structure; not measured).
- Time per iteration on the large classes: keep the pattern of J and refactorize (KLU), as for
  `GFC3D_IPM_SNM` ([IPM linear systems](#ipm-linear-systems)).
- Switching from ADMM to NSN on near-degenerate problems.

<a id="nsn-fem-profile"></a>

## Profile of the friction-contact solvers on FEM problems (LMA benchmark)

This note records the cost of the Newton (NSN) and Gauss–Seidel (NSGS) solvers of the global
friction-contact problem on a published FEM benchmark. It was written before any change to the
NSN solvers: the measurements say what should be changed, and in which order.

### 1. Benchmark

Benchmark of the LMA (Laboratoire de Mécanique et d'Acoustique, Marseille), published in
M. Raous, P. Chabrand, F. Lebon, *Numerical methods for frictional contact problems and
applications*, J. Méc. Théor. Appl. 7(1), 111–128, 1988, §7.1 (hal-04685568):

- **Geometry and material:** half block 40 × 40 mm, plane strain, E = 13000 daN/mm², ν = 0.2.
- **Boundary conditions:** symmetry on DE, D fixed.
- **Loads:** F on GA (along x) and f on EG (along y).
- **Contact:** Coulomb friction on AD against a rigid plane.
- **Reference results:** Table 1 gives the separated, sliding and stuck parts of AD for 5 cases
  (μ, F, f); Table 2 gives nodal values.

Generator: siconos-tutorials `examples/friction_contact_solvers/lma_benchmark.c`. It writes
the static problem as a global problem with M = K (Dirichlet dofs removed), q = f_ext and b = 0,
on crossed P1 triangles. For 3D it extrudes the mesh into tetrahedra, with plane-strain side
faces.

**Validation:**
- 2D, 32 contact nodes: the zones of Table 1 are reproduced exactly, in length, for the 5
  cases, by `GFC2D_NSN_AC` and `GFC2D_NSGS_WR`. This is the test `test_gfc2d_lma_block`, with the
  data `GFC2D_LMA_block_*.dat`.
- Table 2: reactions agree within 1 % (6 % at the first node after the separated part).
- Refinement: the zones converge, to 3.1 / 19.4 / 17.5 mm for μ = 1, F = 10, f = −5.
- 3D: the extruded block gives the zones within one node.

### 2. Measurements

Arm64 Mac, `VECLIB_MAXIMUM_THREADS=1`, release build, CSparse unless stated, tolerance 1e-10,
case μ = 1, F = 10, f = −5 (stick, slip and separation). "LU(K)" is one sparse LU of K, the
reference cost.

| problem | dofs | contacts | LU(K) | solver | iterations | time | per iteration |
|---|---|---|---|---|---|---|---|
| 2D nx = 32 | 4 192 | 32 | 0.012 s | GFC2D_NSN_AC | 19 | 0.36 s | 0.019 s (1.6 LU(K)) |
| 2D nx = 64 | 16 576 | 64 | 0.063 s | GFC2D_NSN_AC | 32 | 3.96 s | 0.12 s (2 LU(K)) |
| 2D nx = 128 | 65 920 | 128 | 0.46 s | GFC2D_NSN_AC | 36 | 31.5 s | 0.87 s (1.9 LU(K)) |
| 2D nx = 128, KLU | 65 920 | 128 | 0.29 s | GFC2D_NSN_AC | 36 | 174 s | 4.8 s |
| 2D nx = 32 | 4 192 | 32 | | GFC2D_NSGS_WR | 2 288 | 33 s | (reduction, before §5) |
| 3D nx = 32, 1 layer | 8 450 | 64 | 0.049 s | GFC3D_NSN_AC | > 300 | > 277 s | 0.85 s (17 LU(K)) |
| idem, KLU | 8 450 | 64 | 0.032 s | GFC3D_NSN_AC | > 20 | | 0.52 s |
| idem | 8 450 | 64 | | GFC3D_NSN_AC_WR | 12 | 358 s | (reduction, before §5) |
| idem | 8 450 | 64 | | GFC3D_NSGS | 9 368 | 16 s | 1.7 ms |
| 3D nx = 32, 2 layers | 14 755 | 96 | 0.56 s | GFC3D_NSN_AC | | | ≈ 6 s (11 LU(K)) |
| idem | 14 755 | 96 | | GFC3D_NSGS | 11 702 | 52 s | 4.5 ms |

Profiles (`sample`):
- `GFC2D_NSN_AC`, nx = 128: 98 % in `NM_LU_factorize` (CSparse `cs_lu`) and 1 % in the
  ordering (`cs_sqr`/AMD); the assembly and the line search are negligible.
- `GFC3D_NSN_AC`, 3D: 99 % in `cs_lu`, 0.5 % in the ordering.
- `GFC2D_NSGS_WR` and `GFC3D_NSN_AC_WR`: almost all of the time is in
  `globalFrictionContact_reduce_to_FrictionContact` → `NM_inverse_diagonal_block_matrix` →
  `NM_LU_inv`.

### 3. Findings

1. **The global NSN costs one LU of its Newton matrix per iteration, and nothing else.**
   The ordering takes 1 % of the time, so reusing the symbolic analysis (refactorization)
   would gain nothing. The Newton matrix costs about 2 LU(K) in 2D, and 1.2–2.2 LU(K) in 3D
   (1 LU(K) since §10).
   The 11–17 LU(K) first measured in 3D were the Levenberg–Marquardt normal equations
   (JᵀJ + λI, denser than J), see finding 4. KLU is no better: 5× slower in 2D, 1.6× faster in
   3D.
2. **The WR reduction inverted K as one dense block** (fixed, §5). `NM_is_diagonal_block_matrix` sees a
   connected FEM matrix as one diagonal block of size n, and `NM_inverse_diagonal_block_matrix`
   then inverted it densely with n solves. This took 33 s for 4 192 dofs and 358 s for 8 450
   dofs, and was not feasible beyond (memory n²). Every `_WR` solver and the NSN on W were
   affected, and `GFC3D_NSGS` too.
3. **For FEM with boundary contacts (m ≪ n), the cheapest Newton works on W formed by solves.**
   Factorize K once, compute W = Hᵀ K⁻¹ H with d·nc solves (m × m dense: 256 × 256 for
   nx = 128), then solve every Newton system on W with a dense LU. On 2D nx = 128 this is
   0.46 s plus 256 solves plus 36 dense LUs of order 256, a few seconds against 31.5 s. In 3D
   the gain is similar (`GFC3D_NSN_AC_WR` 0.041 s, `GFC3D_NSN_AC` with a scaled rho 0.69 s,
   12 iterations each).
4. **`GFC3D_NSN_AC` does not converge on the 3D LMA block with its defaults**: the error
   stays at 5.8 after 300 iterations, while the NSN on W converges in 12 iterations. There are
   two causes, both needed for the failure (3D, 1 layer, 200 iterations at most):

   | rho | LM fallback | result |
   |---|---|---|
   | 1 (default) | on (default) | error 5.8 after 200 iterations, 184 s |
   | 1 | off | 46 iterations, 5.0 s (0.11 s = 2.2 LU(K) per iteration) |
   | 100 … 100 000 | on | 12–13 iterations, 0.7–1.2 s |
   | from the diagonal of M (`WARM_START_RHO_FROM_DIAGONAL`) | on | 12 iterations, 0.69 s (1.2 LU(K) per iteration) |

   - **rho = 1 is not scaled to an elastic problem.** The compliance W = HᵀK⁻¹H is of order
     1e-4 to 1e-3, so ρu ≪ r in Φ_AC = r − P(r − ρu). The first Newton direction (solved to
     1e-11) predicts 58 sliding contacts and none stuck (the solution has about 28 stuck), and
     the line search cuts it to 0.0078.
   - **The Levenberg–Marquardt fallback then never lets go.** The stall test fires after one
     iteration with less than 1 % decrease (`NONSMOOTH_NEWTON_LM_STALL_ITERATIONS` = 1). The
     LM step solves (JᵀJ + λI)d = −JᵀΨ with λ = ‖Ψ‖ ≈ 0.75. In JᵀJ the velocity block is of
     order ‖K‖² ≈ 1e10 and the reaction block of order 1, so λ damps the reaction components
     almost entirely. Each step decreases ‖Ψ‖ by 0.1–0.8 %, so the test keeps choosing LM.
     JᵀJ also fills much more than J, hence the 11–17 LU(K) per iteration.

   2D (`GFC2D_NSN_AC`, also rho = 1) still converges in 19–36 iterations. Both causes are
   fixed in §8.
5. **NSGS is robust but slow on these problems** (2 000–12 000 sweeps): the elastic coupling
   between contact nodes is strong (W dense, not diagonally dominant).

### 4. Proposed changes, in order

1. Done (§5): the WR reduction by a sparse LU of M and m solves.
2. Done (§6): NSN on W with a dense J = AW + B (LAPACK).
4. Done (§7): Cholesky reduction, factorization of M reused for v.
3. Done differently (§10): the global NSN keeps the full Newton matrix, with regul on the
   zero diagonal of its contact block and iterative refinement. The Schur complement on the
   velocities costs the same LU, and it is indefinite as soon as contacts slide (no
   Cholesky).
5. Done (§8): finding 4, a scaled default rho and a scale-aware LM fallback.

### 5. Change 1: W by a sparse LU of M and solves

`globalFrictionContact_reduce_to_FrictionContact`, `NM_SPARSE` M, no `M_inverse` given:

- `NM_is_small_diagonal_block_matrix` (O(nnz), contiguous blocks of at most 64 dofs) replaces
  `NM_is_diagonal_block_matrix`. Rigid bodies keep the blockwise inverse.
- Otherwise: one sparse LU of a copy of M, then the m columns of H are solved by batches of 48.
  Each batch of columns of W is Hᵀ times the solutions, so neither M⁻¹ nor M⁻¹H is stored
  (memory n·48 + nnz(W)). W keeps its exact zeros only in the diagonal contact blocks.
  q_red = Hᵀ M⁻¹ q + b costs one more solve. `NM_LU_inv` is no longer called.
- `GFC3D_NSGS` uses the same detection (§2 of [GFC3D_NSGS](#nsgs-velocity)).

Results, case μ = 1, F = 10, f = −5:

| problem | dofs | solver | before | after |
|---|---|---|---|---|
| 2D nx = 32 | 4 192 | GFC2D_NSGS_WR (2 288 sweeps) | 33 s | 0.04 s |
| 2D nx = 128 | 65 920 | reduction alone (m = 256) | (n² = 35 GB) | 1.9 s, 360 MB |
| 3D 1 layer | 8 450 | GFC3D_NSN_AC_WR (12 it) | 358 s | 0.24 s |
| 3D 1 layer | 8 450 | GFC3D_NSGS_WR (9 368 sweeps) | | 0.81 s (GFC3D_NSGS: 16 s) |
| 3D 2 layers | 14 755 | GFC3D_NSN_AC_WR (11 it) | | 1.9 s (GFC3D_NSN_AC: ≈ 6 s per iteration) |

The sweep counts are those of the dense reduction. On 2D nx = 48, W r + q equals the u of the
global NSN solution to 1e-14, and `FC2D_LEMKE` on the reduced problem gives its reactions to
2e-12.

**`FC2D_NSGS` stalls on the finer 2D meshes**: at nx = 48 the error is 0.04 after 1e5
sweeps on the exact W, and `GFC2D_NSGS_WR` stays at 2.4 (nx = 48, 64) and 3.4 (nx = 128). This is a
solver issue (the 3D NSGS converges on the extruded block), not a reduction issue. To be
investigated.

The `fem` rows of the `GFC3D_NSGS` benchmark ([GFC3D_NSGS](#nsgs-velocity) §6) were re-measured: the
setup of `GFC3D_NSGS_WR` now matches that of `GFC3D_NSGS`, and the whole run is 2–2.4× faster.

### 6. Change 2: dense W, dense Newton matrix of the NSN on W

Profile of `GFC3D_NSN_AC_WR` after change 1 (3D block, 4 layers, 27 365 dofs, m = 480, 11
iterations, 4.5 s):

| part | share |
|---|---|
| reduction: LU of M | 19 % |
| reduction: 481 solves | 46 % |
| `globalFrictionContact_computeGlobalVelocity`: a second LU of M, for v | 26 % |
| NSN on W (sparse LU of the full J = AW + B, 11 times) | 8 % |

The W formed by solves is full for an elastic body. The reduction now returns it `NM_DENSE` when
at least half of its entries are nonzero (`GFC_REDUCE_DENSE_FILL`), and the NSN then takes its
existing dense path: `compute_dense_awpb` and the LAPACK LU in `NM_LU_solve`. No change in the
NSN itself. Same reduced problem, NSN on W alone, tolerance 1e-10:

| problem | m | iterations | sparse W | dense W |
|---|---|---|---|---|
| 3D, 4 layers | 480 | 11 | 0.42 s | 0.011 s |
| 3D nx = 64, 2 layers | 576 | 15 | 0.95 s | 0.022 s |
| 3D nx = 64, 4 layers | 960 | 16 | 4.4 s | 0.086 s |

The iterates are the same (same iteration counts, errors within round-off). The threshold is
50 % and not lower: on the `fem` problems of the `GFC3D_NSGS` benchmark, W is 33 % full (the M
of that generator does not couple x, y and z), and `GFC3D_NSGS_WR` sweeps were 1.3–1.6× slower
with dense rows. A threshold of 50 % keeps them sparse. Above 2/3, dense storage also takes less
memory than CSC.

The NSN on W is now negligible. What remains in `GFC3D_NSN_AC_WR` is the work on M: the m
solves (46 %) and a second LU of M (26 %), done by `globalFrictionContact_computeGlobalVelocity`
to recover v. Both are addressed in §7.

### 7. Changes 3 and 4: Cholesky reduction, factors reused for v

**Cholesky.** When M is symmetric (‖M − Mᵀ‖∞ ≤ 1e-12 ‖M‖∞) and the sparse Cholesky
P M Pᵀ = L Lᵀ succeeds (CSparse `cs_schol` with AMD and `cs_chol`), the reduction computes

```
Y = L⁻¹ P H,   W = Yᵀ Y,   q_red = Yᵀ (L⁻¹ P q) + b.
```

Each column of Y is one sparse triangular solve (`cs_spsolve`) whose right-hand side is the
sparse column of PH. Only the reach of its nonzeros in the elimination tree is visited, and Y is
stored sparse. The LU path needed two dense triangular solves over all of L and U per column.
Otherwise (not symmetric, or not positive definite) the LU path of §5 is used.

**Factors reused.** `globalFrictionContact_reduce_to_FrictionContact_with_factors` also returns
the factorization of M: the Cholesky factors, or the LU-factorized copy of M. Then
`globalFrictionContact_computeGlobalVelocity_with_factors` gives v = M⁻¹(q + Hr) with two
triangular solves and no new factorization. The 9 `_WR` wrappers of `gfc3d_solvers_wr.c`, the
one of `gfc2d_solvers_wr.c` and the WR branch of `gfc2d_driver` use this pair.
`globalFrictionContact_reduce_to_FrictionContact` is unchanged for the other callers.

Results (case μ = 1, F = 10, f = −5, whole solve, same iterates):

| problem | m | solver | after §6 | after §7 |
|---|---|---|---|---|
| 2D nx = 32 | 64 | GFC2D_NSGS_WR, 2 288 sweeps | 0.030 s | 0.010 s |
| 2D nx = 128, reduction | 256 | GFC2D_NSGS_WR, 1 sweep | 1.9 s | 0.25 s |
| 3D, 1 layer | 192 | GFC3D_NSN_AC_WR, 12 it | 0.21 s | 0.041 s |
| 3D, 1 layer | 192 | GFC3D_NSGS_WR, 9 368 sweeps | 0.57 s | 0.41 s |
| 3D, 2 layers | 288 | GFC3D_NSN_AC_WR, 11 it | 1.9 s | 0.38 s |
| 3D, 4 layers | 480 | GFC3D_NSN_AC_WR, 11 it | 5.2 s | 1.03 s |
| 3D nx = 64, 4 layers | 960 | GFC3D_NSN_AC_WR, 16 it | 18.0 s | 3.55 s |

Over the whole series, the 3D block with 8 450 dofs went from 358 s to 0.041 s for
`GFC3D_NSN_AC_WR`. The global `GFC3D_NSN_AC` takes 0.69 s with a scaled rho (it does not
converge with its defaults, §3 finding 4), and `GFC3D_NSGS` takes 16 s.

Profile of the last case after §7 (3.5 s): sparse triangular solves of Y 44 % (of which the
depth-first search of the reach 20 %), the product YᵀY 28 %, the Cholesky factorization 23 %,
the NSN on W 3 %, v < 1 %. Possible next gains:
- one reach per contact instead of per column (the 3 columns of a node have the same pattern);
- YᵀY by a dense `dsyrk` when Y is dense enough (W is full anyway);
- the Cholesky path for the Z of `GFC3D_NSGS` (§2 of [GFC3D_NSGS](#nsgs-velocity)). It still uses
  the LU and dense solves, but `GFC3D_NSGS_WR` is now the better choice for FEM anyway.

**Tests.** `test_gfc3d_nsgs_vs_wr` also solves each problem with the coupled M in sparse
storage, in three forms. With 64 extra dofs on a chain, M is symmetric (Cholesky reduction) or
made non-symmetric (LU reduction). Without the extra dofs, it is one small block (NM_SPARSE W).
The test now has 2 856 cases. The non-symmetric `GFC3D_OneContact` is left out: no local solver
converges on it, and after 50 sweeps the two iterations drift apart.

The NM_SPARSE W variant exposed a bug in the local solver
`ProjectionOnConeWithDiagonalization` (555). `fc3d_projectionWithDiagonalization_update`
handled dense and block-sparse W only. For NM_SPARSE its `else { assert(0); }` vanished with
NDEBUG, so the local q kept q_i only, without the coupling with the other contacts. It now uses
`NM_row_prod_no_diag3` and the off-diagonal terms of the diagonal block.

The exact reduction also exposed a bug in `NM_is_diagonal_block_matrix`, which the old
reduction used: it listed the block sizes in the order the connected components were found,
not in the order of their indices. On the friction oscillator of `TimeSteppingSchemesTest`
(dofs 0 and 1 coupled, blocks 2 + 1) it returned 1 + 2, so M⁻¹ lost the coupling term, and the
references `frictionOscillator{,Sparse}MoreauJeanGOSI.ref` held that wrong solution (relative
error 1e-6). The function now sorts the blocks by first index, and the regenerated references
agree with the non-global `frictionOscillatorMoreauJean.ref` to 3e-15.

**Open:** `FC2D_NSGS` stalls on the finer 2D meshes (§5).

### 8. Defaults of the global NSN: scaled rho, scale-aware LM fallback

Both causes of finding 4 are fixed, in `GFC3D_NSN_AC` and `GFC2D_NSN_AC`.

**Rho.** The default rho strategy of the global NSN is now `SPLIT_SPECTRAL_NORM` (iparam 9),
with rho_i = 0.05 / (H_iᵀ diag(M)⁻¹ H_i) per component of each contact
(`GLOBAL_FRICTION_NSN_RHO_DIAGONAL_FACTOR`, `globalFrictionContact_compute_rho_from_diagonal_approximation`).
The diagonal approximation underestimates W_ii for an SPD M, since (M⁻¹)_ii ≥ 1/M_ii; on the LMA
it gives 2 to 13 times 1/W_ii. A grid of constant rho on the 2D LMA cases shows that rho from
0.01/W_ii to 1/W_ii works, while the Jean–Moreau preset without line search fails for
rho ≳ 2000 (1/W_ii ∈ [741, 9765]). The factor 0.05 passes every collection; 1 failed 6 gfc2d
cases and 0.1 one (JM without line search, f = −25). `WARM_START_RHO_FROM_DIAGONAL` keeps the
raw diagonal value, and `RHO_STRATEGY_CONSTANT` the old behaviour (dparam rho, default 1).

**LM fallback.** Two changes (`nonsmooth_newton_lm_direction_scaled`, global solvers only):
- Marquardt's scaling: (JᵀJ + λD)d = −JᵀΨ with D = diag(JᵀJ), so that λ damps each unknown
  relative to its own column of J. With D = I, the velocities (column norms ~‖K‖) were not
  damped and the reactions (~1) were frozen.
- one LM iteration at a time: after an LM step the next iteration tries Newton again, even if
  the LM step decreased ‖Ψ‖ by less than 1 %. Otherwise the slow LM steps kept the iteration
  on LM.

Neither change alone was enough (3D LMA block, 1 layer, constant rho = 1, at most 200
iterations):

| LM | result |
|---|---|
| off | 46 iterations, 5.2 s |
| D = I, LM while stalled (old) | error 5.8 after 200 iterations, 190 s |
| D = diag(JᵀJ), LM while stalled | error 5.8 after 200 iterations, 185 s |
| D = I, one LM iteration at a time | error 5.7 after 200 iterations, 103 s |
| D = diag(JᵀJ), one LM iteration at a time (new) | 70 iterations, 20.5 s |

**Results with the new defaults.** All the LMA cases converge with the default global NSN:
3D 1 layer in 12 iterations (0.7 s, LM not triggered), 2 layers in 7–12 iterations, 2D
nx = 128 case 1 in 13 iterations (9.9 s, was 36 iterations, 31.5 s). On the FCLIB collection
`gfc3d_TEST_NSN_COLLECTION_FCLIB`, the presets without line search, which cycled, now converge.
The collection takes 0.23 s instead of 5.5 s ([GFC3D_NSN_AC: Levenberg–Marquardt fallback](#nsn-lm-fallback), §6). All numerics
tests pass (release 136, FCLIB build 149), as do the 197 tests of the release build.

### 9. Summary of the results

LMA block (§1), macOS arm64, `VECLIB_MAXIMUM_THREADS=1`.

**WR reduction and NSN on W (§5–§7)**

| problem | contacts (m) | solver | before | after |
|---|---|---|---|---|
| 3D, 1 layer (8 450 dofs) | 192 | `GFC3D_NSN_AC_WR` | 358 s | 0.041 s |
| 3D, 2 layers | 288 | `GFC3D_NSN_AC_WR`, 11 it | 1.9 s | 0.38 s |
| 3D, 4 layers | 480 | `GFC3D_NSN_AC_WR`, 11 it | 5.2 s | 1.03 s |
| 3D nx = 64, 4 layers | 960 | `GFC3D_NSN_AC_WR`, 16 it | 18.0 s | 3.55 s |
| 2D nx = 128 (reduction only) | 256 | W = HᵀM⁻¹H | 1.9 s | 0.25 s |

**Defaults of the global NSN (§8)**

| problem | solver / setting | before | after |
|---|---|---|---|
| 3D, 1 layer | `GFC3D_NSN_AC`, defaults | not converged, error 5.8 after 200 it, 184 s | 12 it, 0.7 s |
| 3D, 2 layers | `GFC3D_NSN_AC`, defaults | not converged | 7–12 it |
| 2D nx = 128, case 1 | `GFC2D_NSN_AC`, defaults | 36 it, 31.5 s | 13 it, 9.9 s |

With rho = 1 forced on the 3D 1-layer case, the LM variants compare as in the table of §8:
only the new LM converges (70 it, 20.5 s); without LM, 46 it, 5.2 s.

**FCLIB collection `gfc3d_TEST_NSN_COLLECTION_FCLIB` (18 cases)**

| setting | cases failing | run time |
|---|---|---|
| old defaults | 4, 10, 13 (expected failures) | 7.8 s ([GFC3D_NSN_AC: Levenberg–Marquardt fallback](#nsn-lm-fallback) §5, earlier setup) |
| scaled rho, old LM | 13 | 5.5 s |
| scaled rho + new LM | none | 0.23 s |

**Linear solve of the global NSN (§10)**: `GFC3D_NSN_AC` / `GFC2D_NSN_AC`, case 1, same
iterations and errors before and after

| problem | n | m | before | after | `GFC3D_NSN_AC_WR` |
|---|---|---|---|---|---|
| 3D, 1 layer | 8 450 | 192 | 12 it, 0.7 s | 12 it, 0.74 s | 0.041 s |
| 3D (32, 8, 4) | 7 205 | 480 | 15 it, 7.3 s | 15 it, 2.2 s | 0.20 s |
| 3D (32, 4, 16) | 14 321 | 1 632 | 19 it, 203 s | 19 it, 44 s | 4.8 s |
| 3D (32, 2, 32) | 15 745 | 3 168 | 15 it, 190 s | 15 it, 19 s | 13.6 s |
| 3D (64, 2, 32) | 31 329 | 6 336 | 26 it, 1 218 s | 26 it, 85 s | 98 s |
| 3D (32, 1, 64) | 18 785 | 6 240 | 9 it, 68 s | 9 it, 8.0 s | 62 s |
| 2D nx = 128 | 65 920 | 256 | 13 it, 9.9 s | 13 it, 6.5 s | |

**Tests (macOS; Linux not run)**

| suite | result |
|---|---|
| release build, all | 197/197 pass |
| numerics, release build | 136/136 pass |
| numerics, FCLIB build | 149/149 pass |
| `TimeSteppingSchemesTest` | passes after the `NM_is_diagonal_block_matrix` fix and the regenerated GOSI references (§7), which agree with the non-global reference to 3e-15 |

### 10. Linear solve of the global NSN: regul on the zero diagonal, iterative refinement

**Cause.** The Newton matrix of `GFC3D_NSN_AC` is J = [−M 0 H; Hᵀ −I 0; 0 A B] (size n + 2m).
B is zero on the normal component of every closed contact and on the stuck tangential
components (Φ = ρu there), and `update_jacobian_blocks` does not store these entries. CSparse
`cs_lu` (`NM_LU_factorize`: order 1, AMD on J + Jᵀ, pivot tolerance DBL_EPSILON) pivots on the
diagonal when it can; on a structurally zero diagonal it pivots off the diagonal, which breaks
the AMD order. Fill and time of the factorization of J, measured on dumped iterates
(scratch harness; 3D LMA case 1, iterates 2 and 4 of `GFC3D_NSN_AC` and the converged
solution, one thread):

| mesh (n, m) | LU(K): fill, time | J (before): fill, time | J + regul E: fill, time | refinement |
|---|---|---|---|---|
| 32, 8, 4 (7 205, 480) | 1.34 M, 0.12 s | 2.6–2.9 M, 0.46–0.64 s | 1.33–1.35 M, 0.12–0.13 s | 2 solves |
| 32, 4, 16 (14 321, 1 632) | 7.7 M, 2.1 s | 16.3–17.6 M, 7.4–10.0 s | 7.5–7.6 M, 2.0–2.2 s | 2 solves |
| 32, 1, 64 (18 785, 6 240) | 5.3 M, 0.79 s | 20.0–22.3 M, 6.9–7.8 s | 5.2–5.3 M, 0.75–0.80 s | 2 solves |

E has a 1 on each zero diagonal entry of B. With regul E the factorization keeps the AMD order
and costs one LU(K): 4 to 10 times faster. The refinement x_{k+1} = x_k + (J + regul E)⁻¹(b − J x_k)
reaches a relative residual of 1e-14, as the LU of J, and the direction agrees with it to
1e-12: Newton is unchanged. Any regul from 1e-4 to 1e-14 works (1 to 4 solves; the fill does
not depend on it), the default is 1e-6 (dparam `SICONOS_FRICTION_3D_NSN_REGUL`).

**Variants measured and not kept.**
- Elimination of u and r contact by contact (K_c = M + H G Hᵀ, G_c = B_ε⁻¹ A_c, pattern of K
  at every iteration): same fill and time as J + regul E with `cs_lu` (both
  have the fill of K).
- Cholesky of K_c or of its symmetric part (CSparse, CHOLMOD supernodal): K_c is unsymmetric
  and its symmetric part indefinite as soon as a contact slides (coupling terms μρ/ε between
  the normal and tangential components). For an SPD matrix of the pattern of K, CHOLMOD is
  9 to 30 times faster than `cs_chol` / `cs_lu` (0.065 s against 0.58 s / 2.1 s at n = 14 321):
  a possible gain for the WR reduction (Cholesky of M), not for the global NSN.

**Implementation.** `SICONOS_FRICTION_3D_NSN_REGULARIZATION_ZERO_DIAGONAL` (and the 2D value),
default of `GFC3D_NSN_AC` and `GFC2D_NSN_AC` (iparam 22; `_YES`, regul I on the whole matrix,
gives an approximate direction, `_NO` the plain LU). `zero_diagonal_regularization` builds
J + regul E at each iteration (E changes with the contact states); `NM_LU_solve_refined`
factorizes it and refines on J (at most `GFC3D_NSN_AC_MAX_REFINEMENT` = 10 corrections, stops
at round-off or when a correction no longer halves the residual). The line search and the LM
fallback use the exact J.

**Results.** Same iterations and errors on all the LMA meshes (table in §9): 3 to 14 times
faster in 3D as soon as m is not small, 1.5 times in 2D (nx = 128). The global NSN now beats
`GFC3D_NSN_AC_WR` for m/n ≳ 0.2 on large meshes (64, 2, 32: 85 s against 98 s; 32, 1, 64:
8 s against 62 s), whose dense LU of W costs O(m³) per iteration; WR stays far ahead for small
m/n. In the gfc2d NSN collection, the granular-flow problem with 230 contacts now converges
without the VI warm start (4 presets that were expected to fail). On FCLIB Box_Stacks
(`Box_Stacks-i0122-82-5`), whose Newton matrix was singular without regularization (info −23),
the default `GFC3D_NSN_AC` converges in 6 iterations (0.002 s); Spheres in 7 (0.020 s). The
FCLIB NSN collection still forces `REGULARIZATION_YES` on all its presets.

*(Formerly `docs/devel/NSN_FEM_PROFILE.md`.)*

<a id="admm"></a>

## GFC3D_ADMM: scheme, options, the fixes of 2026-12-09, linear algebra and rho updates

`numerics/src/FrictionContact/gfc3d_admm.c`, solver id `SICONOS_GLOBAL_FRICTION_3D_ADMM` (613).

### Scheme

Global problem M v = q + H r, u = H^T v + b, with the modified velocity
u_s = u + mu |u_T| e_1 in the dual cone K*, r in K, u_s ⟂ r. ADMM splits on
u_s = H^T v + b_s (b_s = b + mu |u_T| e_1, the fixed point on s of UPDATE_S_YES), with the
scaled dual variable r / rho:

1. v: (M + rho H H^T) v = q + rho H (û - b_s + r̂ / rho) (sparse Cholesky by CHOLMOD when M
   is symmetric, LU otherwise; factors kept while rho and W do not change; see
   "Linear algebra" below; FULL_H_YES replaces H by H (I + d(mu |u_T|)/du), see below);
2. u = proj_{K*}(H^T v + b_s - r̂ / rho);
3. r / rho = r̂ / rho + u - H^T v - b_s;
4. Nesterov acceleration of (u, r) with restart when the combined residual
   e = |primal|^2 + |rho (û - u)|^2 does not decrease by eta = 0.999 (Goldstein et al. 2014),
   or Anderson acceleration (see "Anderson acceleration" below);
5. rho: constant, or residual balancing (Boyd et al. 2011 §3.4.1): rho *= tau = 2 when the
   primal residual exceeds phi = 10 times the dual one, rho /= tau in the opposite case (the
   scaled variant divides them by their scales), or the spectral rule (see "Rule for rho on
   rigid bodies" below). A change of rho rescales r / rho and
   refactorizes M + rho H H^T. When it may change and by how much: `IPARAM_RHO_UPDATE`,
   see "Rho updates" below.

FULL_H_YES: H is replaced by H (I + D), D the derivative of mu |u_T| e_1, recomputed when the
sliding directions change by more than 10 %; untested.

### Stopping test

The residuals r = |u - H^T v - b_s| and s = |rho H (û - u)| are compared with tol times their
scales (+ sqrt(m), sqrt(n)). When both are met, and every ERROR_EVALUATION_FREQUENCY = 50
iterations, the error of the problem (`gfc3d_compute_error`, or `gfc3d_compute_error_convex`
with UPDATE_S_NO) is computed on the user's M and H; info = 0 when it is < tol. Otherwise the
tolerance on the residuals becomes max(r/scale_r, s/scale_s) tol / error.

### Defaults

max_iter 20000, tol 1e-6, initial rho AUTO (since 2026-12-14: 0.1 times the Delassus scale on
mesh-like problems, rho = 0.1 otherwise; INITIAL_RHO_GIVEN, rho = 0.1, before) with
rho strategy AUTO (since 2026-12-14: SCALED_RESIDUAL_BALANCING on rigid bodies,
RESIDUAL_BALANCING on mesh-like problems; RESIDUAL_BALANCING everywhere before, constant
before 2026-12-09; pending the FCLIB comparison below), UPDATE_S_YES,
FORCED_SYMMETRY (M used as is, LU, or the Cholesky of CHOLMOD when M is symmetric),
FULL_H_NO, no rescaling, KEEP_STORAGE, RHO_UPDATE_FACTORIZATION_COST with COST_FRACTION 0.5
(since 2026-12-12), FACTORIZATION_CACHE 3 (since 2026-12-14), acceleration AUTO (since
2026-12-14: Anderson on mesh-like problems, ACCELERATION_AND_RESTART otherwise; the latter
before).

### Fixes of 2026-12-09

* **Index collision.** `SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION_FREQUENCY` became 14 with
  the NSGS reorganization (`baf79f569`, 2026-02-21), the index of
  `SICONOS_FRICTION_3D_ADMM_IPARAM_GET_PROBLEM_INFO`: set_default wrote 50, then 0, and the error
  was never evaluated periodically. `GET_PROBLEM_INFO` is now 16.
* **Adaptive tolerance.** It was tolerance^2 / error (eps / scale = tolerance): 1e-8 →
  1e-13 → 5e-20 on BoxStacks-ndof-450-nc-660-9, after which the residual test was never met and,
  with the collision, the solver ran to max_iter (20000 iterations, error 1.5e-11 reached long
  before). Now the relative residuals reached times tol / error. BoxStacks-…-660-9: 8000
  iterations.
* **Reaction scaled twice** when the convergence was detected at iteration max_iter.
* **u overwritten by the error**: `gfc3d_compute_error` writes H^T v + b into its velocity
  argument, which was the ADMM variable u; the error is now computed on a copy in `velocity`
  (the convex error reads it as u).
* **Error on the user's matrices** (not on the forced sparse copies or the symmetrized M), and
  the user's `problem->M`, `problem->H` restored at the end (the copies were leaked and left in
  the user's problem; SYMMETRIZE would have left a freed M there).
* **The SYMMETRY option was overwritten** by FORCED_SYMMETRY at each call: it is now honoured
  (SYMMETRIZE and ASSUME_SYMMETRY use Cholesky).
* **Initialization**: `dWorkSize != 2m + n` (init allocates m + n) reinitialized at every call
  and leaked the data of the registry init; `gfc3d_ADMM_init` frees the previous data, u is
  reset to 0 at each call.
* **Cone rescaling** (`RESCALING_CONE_YES`) freed its scaling matrix before using it and
  discarded the rescaled H: it is ignored with a warning.

FCLIB, tol 1e-8, 6 problems per class (`siconos_fclib_bench`), solved constant rho →
residual balancing: BoxStacks 4 → 6, Capsules 1 → 4, Spheres 3 → 4, LMA_block 0 → 2 (4
timeouts at 120 s).

Not changed: the local FC3D_ADMM (`fc3d_admm.c`); u is not warm-started from the given velocity.

### Local FC3D_ADMM (`fc3d_admm.c`)

Checked for the same bugs on 2026-12-09. It has no periodic error evaluation (no index
collision) and its reaction is not scaled by rho (no double scaling); the asymmetric variant
computes the error at every iteration. Fixed in the symmetric variant:

* the same adaptive tolerance tolerance^2 / error, now max(r/scale_r, s/scale_s) tol / error.
  BoxesStack1-i942-737 with residual balancing: "solved" at max_iter 20000 → 3509 iterations;
  Chain-i932-990 (default): 17270 → 11535; Chain-i4817-674: 5333 → 3700;
* SYMMETRIZE: the error was computed on the symmetrized M; now on the user's M;
* the forced sparse copy of M was leaked; the scalar rescaling printed norm_q unconditionally.

Default rho strategy: RESIDUAL_BALANCING since 2026-12-09 (rho = 1, tau = 2, phi = 2; it was
CONSTANT). On 4 problems of each of BoxesStack, Capsules, Chain and KaplasTower (Local/siconos,
tol 1e-8) it solves 12 problems against 10, in fewer iterations except on Chain-i694-714,
which the constant rho solves in 2697 iterations and residual balancing does not (error 0.74
after 20000).

### Linear algebra (2026-12-12)

Profile before (installed library, tol 1e-6): about 85 % of the time in `cs_lu` of
W = M + rho H H^T, refactorized at every change of rho (4 changes on Capsules and Spheres, 41
on LMA 160, 111 on LMA 544: 269 s).

* **Cholesky by CHOLMOD.** When M and H are `NM_SPARSE`, FULL_H_NO and M is symmetric
  (`CSparseMatrix_is_symmetric`, relative 1e-12), H H^T is formed once and
  K = M + rho H H^T (columns sorted) is factorized by `NM_CHOLMOD_factorize` (simplicial,
  AMD/METIS, analysis kept while the pattern does not change: once per call). W itself is not
  formed. On failure (not positive definite in floating point) a warning and the LU, as before.
  Same iterations; LMA 160 8.0 s → 2.3 s, LMA 544 269 s → 41 s, Spheres 1.4 s → 0.9 s.
* **The error reference** H^T M^{-1} q of the natural-map error was already computed once per
  driver call (`natural_map_error_cache`, checked); it is now computed by a sparse Cholesky
  when M is symmetric (`globalFrictionContact_compute_error_Hq`), LU otherwise.
* **Not done: a factorization independent of rho.** The factors of a sum cannot be built from
  those of M and H H^T. Exact alternatives (Woodbury with the Delassus W = H^T M^{-1} H and its
  eigendecomposition, or the generalized eigenproblem of (H H^T, M)) make every rho free but
  need a dense eigendecomposition of size min(n, m) and dense products at each iteration:
  affordable up to min(n, m) ~ 2000-3000 only, and the rho rule below changes rho rarely.

### Rho updates (2026-12-12)

Each change of rho costs a factorization, while one more iteration costs a solve. The old rule
(×/÷ tau = 2 when the residuals differ by phi = 10, checked at every iteration) changes rho
often on the meshes (111 times on LMA 544). `SICONOS_FRICTION_3D_ADMM_RHO_UPDATE_FACTORIZATION_COST`
(default; `EVERY_ITERATION` is the old rule):

* **Interval.** After each CHOLMOD factorization, k = ceil(COST_FRACTION · flops of the
  factorization / flops of one iteration), with the flops of the analysis
  (`NM_CHOLMOD_cost`: cholmod_common fl and lnz; an iteration: 4 lnz for the solve,
  4 nnz(H), 20 m). rho may change only k iterations after its last change. A count of flops, not
  a time, so that the iterates are reproducible. k = 8-17 on Spheres1mm, 19-43 on LMA; k = 1
  with the LU (Capsules, KaplasTower: M not taken as symmetric sparse), i.e. the old rule.
* **Change.** On mesh-like problems (nnz(M + H H^T) ≤ 2 nnz(M), M not of rigid bodies, the test of the IPM AUTO
  factorization): rho ← rho sqrt(r/s), when this factor is above 5 or below 1/5 (the
  balancing value if the residuals were linear in rho, as in OSQP, Stellato et al. 2020).
  Otherwise the old ×/÷ tau rule. No change when r = 0 (since 2026-12-14): a problem whose
  contacts are all open with r = 0 from the first iteration got the factor 0, rho = 0 and NaN
  iterates, which crashed Bullet in the simulation.
* **Mesh-like test of rigid bodies with few contacts** (2026-12-14). Chute steps with 2 of 18
  bodies in contact passed nnz(M + H Hᵀ) ≤ 2 nnz(M): the sqrt rule then got s = 0 at the first
  iteration, rho jumped by ~1e154 and ADMM diverged (|r| ~ 1e123 on a 3-contact impact that
  NSN_AC solves in 4 iterations), crashing Bullet. The test now also requires that M is not
  the mass matrix of rigid bodies (`gfc3d_rigid_bodies_mass`, shared with the IPM AUTO
  factorization): both Chute problems are solved by the defaults (31 and 20 iterations at
  1e-3), LMA stays mesh-like.

Benchmark (scratch variants, tol 1e-6, one thread, 51 FCLIB problems: BoxStacks, Capsules,
Chute, KaplasTower, PrimitiveSoup, Spheres, Spheres1mm, Spheres1mmScaled, LMA_block; Chute 2
and Spheres1mm 3 fail with every variant at 20000 iterations):

| rule | solved | time (the 46 solved by the old rule) | geometric mean of the time ratio | worst |
|---|---|---|---|---|
| old (×/÷ 2, every iteration) | 46 | 165 s | 1 | |
| interval 0.5 flops, ×/÷ 2 | 46 | 99 s | 0.88 | Spheres1mm-4547 1.13x |
| interval 0.5 flops, sqrt | 45 | 81 s | 0.86 | loses KaplasTower-494, Spheres1mm-3459 2.1x |
| **default: interval 0.5 flops, sqrt if mesh-like** | 46 | 65 s | 0.81 | Spheres1mm-4547 1.13x |

Fixed intervals (every 10 or 25 iterations, on 16 and 36 of these problems) gave the same
picture: ×/÷ 2 every 10 iterations 0.80-0.93, sqrt every 25 0.70-0.83 but Spheres1mm 2.2 times
slower. Fractions 0.25, 1 and 2 of the factorization cost: within 10 % of 0.5.

The sqrt rule is worse on rigid bodies whatever the interval (also checked at every
iteration), and twice as fast as ×/÷ 2 on the meshes. Default on the LMA block, iterations /
time: 160-1 798 / 2.2 s → 723 / 1.0 s; 544-1 1806 / 40.4 s → 1474 / 9.8 s (269 s before
CHOLMOD); 544-3 483 / 12.2 s → 590 / 4.1 s; 2080-5 2571 / 36.0 s → 2412 / 8.7 s; 2112-5
1458 / 43.2 s → 1280 / 14.2 s. Rigid bodies: the ×/÷ 2 rule with interval, within ±15 % except
Spheres1mm-4603 (2.2 s → 0.55 s).

Scripts and raw results: `/scratch/vincent/claude/ipm_la/admm_rho*.sh`, `admm_rho*.txt`.

Note: `SICONOS_FRICTION_3D_ADMM_BALANCING_RESIDUAL_TAU` (dparam 5) is also
`NATURAL_MAP_ERROR_DPARAM_ALPHA`, read only with the cone-weighted error norm (not the default).

### Profile and products per iteration (2026-12-14)

`sample` on the fclib build (tol 1e-6, one thread):

* **LMA_block 544-1** (n 14321, nnz(M) 572k, nnz(H) 1632; 1474 iterations, 10 s): 58 % CHOLMOD
  factorization (`rowfac`, 18 values of rho), 40 % the two triangular solves, 2 % the rest.
  The rho rule changes rho almost as often as the interval allows (the factorizations cost
  ~1.5 times the solves, the bound being 2 with COST_FRACTION 0.5), and the sqrt rule
  alternates between ~15 and ~300. On the first change the dual residual is exactly 0 (every
  contact open, u = û), and rho jumps from 0.1 to sqrt(r / DBL_MIN) rho ≈ 7e152, then comes
  back in 4 changes. Neither a bound on the factor ([1/10, 10] or [1/100, 100]) nor a damped
  exponent (rho (r/s)^e, e = 0.25 or 0.35) is better on the 5 LMA problems of the table above:
  e = 0.25 halves 544-1 and 160-1 but triples 2112-5 (scratch
  `/scratch/vincent/claude/ipm_la/admm_cap/bench_lma.txt`). The rule is unchanged.
* **Rigid bodies** (Chute 3278: M NM_SPARSE but asymmetric in the file, relative 1e-4, hence
  the LU; Spheres 3045): the sparse products by H and H^T take ~45 % of the time, 5 per
  iteration of about equal cost.

Products now: H^T v is computed once (it was computed twice, for u and for the residual), and
H reaction, which only scales the dual tolerance, only when the primal test is met (otherwise
the stopping test fails whatever its value), with the scaled residual balancing, or at
verbose ≥ 2. Same iterations and errors on 13 FCLIB problems; time −13 to −22 % on rigid
bodies (Chute 12.5 → 10.1 s, KaplasTower-494 1.73 → 1.35 s, Spheres 0.87 → 0.70 s), unchanged
on LMA.

**Over-relaxation** (H^T v replaced by alpha H^T v + (1 - alpha)(û - b_s) in the u and dual
updates, residuals unrelaxed; with the default acceleration and restart), alpha = 1.5, 1.6,
1.8: KaplasTower-494 and PrimitiveSoup −35 %, but BoxStacks, Capsules, Spheres1mmScaled +30
to +60 % and LMA 160-1 x2.4 iterations, PrimitiveSoup fails at 1.8. Not added.

### Initial rho, factorization cache, rho per contact (2026-12-14)

**Initial rho from the Delassus matrix** (`SICONOS_FRICTION_3D_ADMM_INITIAL_RHO_DELASSUS`).
rho multiplies H H^T in M + rho H H^T: its unit is that of 1/W, W = H^T M^{-1} H. The
scale g is the geometric mean over the contacts of 1/||W_cc||_F, W approximated by
H^T diag(M)^{-1} H (`globalFrictionContact_compute_error_rho()`, the balance of the
natural-map error), and rho_0 = `dparam[SICONOS_FRICTION_3D_ADMM_RHO_DELASSUS_FACTOR]` g
(default 0.1). On the LMA block the given rho = 0.1 is 2 to 3 orders of magnitude below the
values reached by the residual balancing (50-300 on 544-1): the first changes of rho are
factorizations spent to get there. On rigid bodies the given 0.1 is already right (2
factorizations on Spheres1mmScaled) and g is not: the Delassus value made Spheres1mmScaled up to
8 times slower. Hence the default `SICONOS_FRICTION_3D_ADMM_INITIAL_RHO_AUTO`: DELASSUS on
mesh-like problems (nnz(M + H H^T) <= 2 nnz(M), the test of the sqrt rule), GIVEN otherwise.

Factor (fclib-library `Global/siconos/LMA_block`, 25 problems, tol 1e-6, one thread, scratch
variants): geometric mean of the time ratios to rho = 0.1: 0.03 → 0.61, 0.1 → 0.47, 0.2 → 0.46,
0.3 → 0.46; total time 241 s → 143 s (0.1), 176 s (0.2), 188 s (0.3); worst problem 1.12 times
slower (0.1), 1.52 (0.3). Iterations 2412 → 31 on 2080-5, 1280 → 39 on 2112-5, 1673 → 44 on
544-4; 2080-1 and 2112-1/2 hardly change (2000-5000 iterations).

**Factorization cache** (`SICONOS_FRICTION_3D_ADMM_IPARAM_FACTORIZATION_CACHE`, default 3,
CHOLMOD only). The factorizations of M + rho H H^T are kept for the last 3 values of rho (one
CHOLMOD workspace each: analysis and factor, 3 times the memory of one factor), the least
recently used one is replaced. With a capacity > 1, a new rho is rounded to rho_0 2^(k/2), so
that the values repeat exactly; the x/÷ 2 rule stays on this grid (rigid bodies: the same
iterates, and a return to a previous rho is free), the sqrt rule is rounded by at most 2^(1/4).
Capacity 1: the former behaviour (no rounding). On the 25 LMA problems with the factor 0.1:
164 → 111 factorizations, total time 143 s → 126 s, same geometric mean (the rounding changes
the iterates, ±10-40 % on a problem either way); the gain is on the problems that still change
rho often (2080-1 20.9 → 17.6 s, 2112-2 32.1 → 24.6 s, 2112-4 13.2 → 8.9 s).

Not adopted, measured with the same scratch variants:

* **A rho per contact**, R = rho diag(w_c) with w_c = (1/||W_cc||_F)/g: M + H R H^T (same
  pattern, the projection unchanged since the cones are invariant under a positive scaling,
  products by H diag(w), dual residual |H R (û - u)|). LMA (25): geometric mean 0.46 against
  0.47 for the scalar rho, but erratic (544-5 5.5 → 2.0 s, 2080-4 2.95 → 18.7 s); slower on
  Spheres1mmScaled.
* **No change of rho when s = 0** (all contacts open at the start, the sqrt rule then jumps to
  ~1e152): LMA 544-1 1474 → 4441 iterations. The jump is a crude way to reach the right
  scale, which the Delassus initial value now gives.

Defaults (AUTO, factor 0.1, cache 3) against those of 2026-12-12, FCLIB set of the rho
benchmark (51 problems, 4 runs in parallel): the same 46 solved; LMA_block (7) 46.9 s → 9.4 s;
the 44 other problems: the same iterations, time within ±5 %. 25 LMA_block problems: 241 s →
128 s, geometric mean of the time ratios 0.49, iterations 0.34, worst 1.49 (8450-64-3: 0.14 s
→ 0.20 s with 184 → 139 iterations: the setup, Delassus scale and cache workspaces, on a
problem solved in 0.1 s).

Scripts and raw results: `/scratch/vincent/claude/ipm_la/admm_cap/` (`full/`, `lma25/`, `final_*`).

### Anderson acceleration (2026-12-14)

**Fixed-point residual.** One ADMM iteration is a map T: x = (û, r̂/rho) -> (u, r/rho). The
residual |T(x) - x| (logged at every iteration, scratch variant, tol 1e-6) decreases linearly
on LMA_block 2080-1 once the contact status is settled: 0.65 decades per 1000 iterations with
the Nesterov acceleration and restart, 0.36 without acceleration. On KaplasTower-494 it creeps
at 0.03-0.06 decades per 1000 iterations whatever the acceleration (a stall, not a linear tail;
plain ADMM there needs 10500 iterations, Nesterov 15650). On Spheres1mmScaled-3459 Nesterov
gains over plain ADMM (8784 against 12835 iterations).

**NO_ACCELERATION was half speed.** Its next point was (u_k, r_k), the previous iterate, as in
a restart of Goldstein et al.: x_{k+1} = T(x_{k-1}), two interleaved ADMM sequences (2080-1:
12285 iterations, plain ADMM 6363). Fixed: the next point is the new iterate. Same in the local
FC3D_ADMM (`fc3d_admm.c`, both variants). Not a default.

**Scheme** (`SICONOS_FRICTION_3D_ADMM_ANDERSON`): type II Anderson acceleration (Walker and Ni
2011; safeguarded as in SCS 3, Zhang, O'Donoghue and Boyd 2020) of T on x = (û, r̂/rho), of
size 2m (v follows from x). With f = T(x), g = f - x and the differences ΔF, ΔG of the last k
values (`SICONOS_FRICTION_3D_ADMM_IPARAM_ANDERSON_MEMORY`, default 10), the next point is
f - ΔF γ, γ the least-squares solution of ΔG γ = g (normal equations, Gram matrix ΔG^T ΔG
updated by one row per iteration, regularized by 1e-10 its trace, k x k Gaussian elimination):
O(k m) per iteration, negligible against the solve. Safeguard: an Anderson point whose residual
|g| exceeds the residual of the point it came from is rejected; the plain point of that
iteration is taken, the memory emptied, and `SICONOS_FRICTION_3D_ADMM_IPARAM_ANDERSON_COOLDOWN`
plain iterations follow (-1, default: 0 on mesh-like problems, 20 otherwise). The memory is
also emptied at each change of rho (the map changes, r/rho is rescaled).

Cooldown, iterations against Nesterov (scratch variant, geometric mean of the ratios):

| cooldown | 25 LMA_block | 51 FCLIB (rho benchmark set) |
|---|---|---|
| none | 0.40, every problem at most 1.07 | rigid bodies: stagnates (Spheres1mmScaled-3459: 0.2 after 20000; KaplasTower-494 fails) |
| 5 | 0.51 (2080-1: 4005 → 5171) | |
| 20 | 0.71 (2080-1 → 6200, 2080-4 417 → 2700) | 0.81; Chute 3278 solved, none lost |
| 100, accepted if |g| < 0.9 ref | 1.62 | 1.20 |

Time (tracked build, each problem run with Nesterov then Anderson, default cooldown):

| set | solved | time | geometric mean time / iterations |
|---|---|---|---|
| 25 LMA_block | 25 / 25 | 98.9 s → 76.4 s | 0.71 / 0.40 |
| 51 FCLIB | 46 / 46: Chute 3278 gained, Spheres1mmScaled-1332-2 lost | 28.7 s → 29.9 s (45 both solved) | 0.95 / 0.78 |

per class on the 51: LMA_block 0.77 (time), KaplasTower 0.93, PrimitiveSoup 0.84, BoxStacks and
Capsules 1.00, Spheres 1.13, Spheres1mmScaled 1.12. On the LMA block the time gains less than
the iterations: the factorizations (changes of rho) and the setup (H H^T, analysis, Delassus
scale) are a larger part once the iterations are few (544-1: 1474 iterations before
2026-12-14, 312 with the Delassus rho, 44 with Anderson). Hence the default
`SICONOS_FRICTION_3D_ADMM_ACCELERATION_AUTO`: Anderson on mesh-like problems, Nesterov with
restart otherwise. On `spheres-in-a-box-98` (test collection, tol 1e-5, 10000 iterations)
Anderson reaches 2e-5, Nesterov 7e-3.

Scripts and raw results: `/scratch/vincent/claude/ipm_la/admm_aa/` (`fpr/` residual logs, `res/`,
`timing/`).

### Rule for rho on rigid bodies (2026-12-14)

**Failures.** On the 51 FCLIB problems of the rho benchmark set, the default ADMM failed on
Chute 3278 and 5111 (3e-5 to 5e-5 after 20000 iterations: a slow tail) and on Spheres1mm-2873-1,
Spheres1mmScaled 4432-21 and 4489-114 (1e-2 to 5e-2: a stall). The spheres classes differ from
Spheres, which ADMM solves, only by the scale of the Delassus operator: |W_cc| ≈ 9 (Spheres),
3e3 (Spheres1mmScaled), 3e6 (Spheres1mm, diag(M) from 1e-12 to 3e-6, |q| = 3e-5); b = 0 and
mu = 0.7 in all three. On 4432-21 rho stayed at its initial 0.1 for 3000 iterations: r / s ≈ 5,
inside the band of the residual balancing (phi = 10), while a constant rho = 1e-3 reaches 3e-5
in 5000 iterations (2.8e-5 after 20000 with 3e-4; 4489-114: 2e-6). The balance point is not the
fast rho. (The initial rho from the Delassus scale on every problem: Spheres1mm 1.4e-2 → 1.5e-3,
not solved. The FCLIB files hold no reference solution: r = u = v = 0.)

**Residual balancing, unscaled and scaled.** Both multiply rho by tau = 2 when the primal
residual exceeds phi = 10 times the dual one, and divide it in the opposite case. RESIDUAL_BALANCING
compares r = |H^T v + b - u| (a velocity) with s = |rho H (û - u)| (an impulse): the balance
point depends on the units, and moves with the masses. SCALED_RESIDUAL_BALANCING compares
r / max(|u|, |H^T v|, |b|) with s / |rho H r̃| (r̃ = r / rho the scaled reaction; Wohlberg
2017), the relative residuals of the stopping test: it is invariant to a scaling of the masses.
It solves Spheres1mm in 2400 iterations and spheres-in-a-box-98 (test collection) in 3300 (7e-3
after 10000 before), but its balance point is slower on the well-scaled classes.

**Spectral rho** (`SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY_SPECTRAL`; Xu, Figueiredo and
Goldstein, AISTATS 2017). With the splitting H^T v - u = -b (A = H^T, B = -I) and the physical
multipliers lambda = rho r̃ and lambda_hat = lambda + rho (û - u) (after the v-step), every
`IPARAM_SPECTRAL_PERIOD` = 2 iterations (at least the factorization-cost interval) the
differences from the previous sample give the curvatures of the two sub-steps, by the hybrid of
the steepest-descent and minimum-gradient spectral step sizes: alpha from (Δ(H^T v + b),
Δlambda_hat), beta from (-Δu, Δlambda). Then rho = sqrt(alpha beta) when both correlations
<Δx, Δlambda> / (|Δx| |Δlambda|) exceed `SPECTRAL_CORRELATION` = 0.2, alpha or beta when one
does, unchanged otherwise; a change is bounded by `SPECTRAL_MAX_FACTOR` = 100 and kept only
above 20 % (each change costs a factorization). H^T v + b includes the De Saxcé term
mu |u_T|: H^T v alone was worse on every class tried (Capsules-268 256 → 545 iterations,
Spheres1mm not solved). Without acceleration: PrimitiveSoup-1122 691 → 4600, 4432-21 unchanged.

**Measured** (44 rigid problems of the set, tol 1e-6, error of the solved point computed by the
same function for every rule; iterations, the times having been measured under different loads):

| rule | solved | iterations against RESIDUAL_BALANCING (geometric mean, both solved) |
|---|---|---|
| RESIDUAL_BALANCING | 36 | 1 |
| SCALED_RESIDUAL_BALANCING | 39 (+ Spheres1mm, 3 Spheres1mmScaled; − KaplasTower-494) | 2.46 (Capsules 13.3, PrimitiveSoup 2.1, Spheres 1.6) |
| SPECTRAL | 40 (+ Spheres1mm, 3 Spheres1mmScaled) | 1.55 (PrimitiveSoup 2.0, BoxStacks 1.8, KaplasTower 1.6, Spheres 1.5; Capsules 1.3) |

Every rule fails Chute 3278 and 5111 and Spheres1mmScaled 4432-21 and 4489-114. On 4432-21 the
correlations of the spectral estimates stay near 0 and their value points to rho ≈ 5, where a
constant 1e-3 is fast. Other solvers on these five problems (300 s): NSGS and NSGS_WR solve
Spheres1mm and 4489-114 and reach 1e-5 on 4432-21; GFC3D_NSN_AC, NSN_AC_WR, IPM_SNM and
IPM_ANM solve none; ADMM warm-starting NSN_AC (hybrid, scratch) none.

**Default.** RHO_STRATEGY_AUTO: SCALED_RESIDUAL_BALANCING on rigid bodies, RESIDUAL_BALANCING on
mesh-like problems (whose sqrt(r/s) rule was tuned with the unscaled residuals). To be decided on
the whole FCLIB library with the preset `presets/gfc3d_admm.json` of the fclib-bench repository
(`make gfc3d-admm`): the default, each rule (RESIDUAL_BALANCING, SCALED, SPECTRAL) with the
Nesterov and the Anderson acceleration, and RESIDUAL_BALANCING and SPECTRAL with the initial rho
DELASSUS. Scripts and raw results: `/scratch/vincent/claude/ipm_la/admm_nsn/`,
`/scratch/vincent/claude/ipm_la/admm_sp/`.

*(Formerly `docs/devel/GFC3D_ADMM.md`.)*

<a id="ipm-linear-systems"></a>

## Linear systems of GFC3D_IPM_SNM and GFC3D_IPM_FP

Contents: row order of the SNM Newton matrix (2026-12-09); measurements of the factorizations,
reuse of the SNM factorization with KLU, Schur complement of FP with CHOLMOD (2026-12-12).

### GFC3D_IPM_SNM: row order of the Newton matrix (2026-12-09)

#### The system

`GFC3D_IPM_SNM` (forms `LS_4X4_NOSCAL`, the default, and `LS_4X4_QP2`) solves at each
iteration two linear systems (predictor, corrector) with the Newton matrix J on the unknowns
(v, u, r, t), size m + 2 nd + n. Its block rows are four groups of equations:

```
equilibrium      [ M     0         -Hᵀ        0  ]
primal           [ -H    I          0        -e  ]     u = H v + w + ...
complementarity  [ 0     Arrow(r)   Arrow(u)  0  ]     u ∘ r = 2 μ e  (QP2: [0 Qp² I 0])
fixed point      [ 0     ∂|u_T|     0         I  ]     t = |u_T|
```

#### Before: complementarity rows second

The rows were ordered equilibrium, complementarity, primal, fixed point. The diagonal block of
the primal rows and the r column was then **structurally zero** (size nd). The same pathology
was found for the global NSN ([NSN and NSGS on FEM problems](#nsn-fem-profile) §10). CSparse `cs_lu` computes the AMD
order of J + Jᵀ and pivots on the diagonal when it can. On a structurally zero diagonal it
pivots off the diagonal, which breaks the order. LU fill on the LMA block, 3D, ndof 7205,
case 3, measured at every iteration:

| | nnz(L+U) | time |
|---|---|---|
| iteration 0 | 1.34 M | 0.13 s |
| iterations 1 to 12 | 3.0 to 3.8 M | 0.63 to 0.72 s |

#### Now: primal rows second

The rows are ordered equilibrium, primal, complementarity, fixed point. This is the same system
with a better row order. The diagonal blocks are M, I, Arrow(u), I (M, I, I, I with QP2), so no
diagonal block is structurally zero. This is the order of the NSN matrix
[−M 0 H; Hᵀ −I 0; 0 A B]: Arrow(u) = ∂(u∘r)/∂r plays the role of B = ∂Φ/∂r.
- **Pivots.** The diagonal of Arrow(u) is u₀ on every entry. It goes to 0 like μ/r₀ only on
  the contacts where u → 0, and the LU still pivots on it.
- **Refinement.** The usual iterative refinement (`IPARAM_REFINEMENT`, default YES) absorbs
  the small pivots: 2 to 6 solves, final relative residual ≤ 1e-10.
- **Layout.** The right-hand sides and the residuals keep the order of the equations. The
  complementarity and primal blocks are swapped only in the solve
  (`gfc3d_ipm_snm_to_row_order`, `gfc3d_ipm_snm_solve`, `gfc3d_ipm_snm_residual`).

The fill is 1.41 M at every iteration (0.14 s). On FCLIB `Global/siconos`, the iterations and
errors are the same as before (tol 1e-8, one thread):

| problem | before | now |
|---|---|---|
| LMA_block-ndof-7205-nc-160-3 | 13 it, 8.8 s | 13 it, 2.2 s |
| LMA_block-ndof-14321-nc-544-1 | 13 it, 137 s | 13 it, 35 s |
| LMA_block-ndof-18785-nc-2080-3 | 13 it, 150 s | 13 it, 12 s |
| BoxStacks-ndof-450-nc-31-0 | 8 it | 8 it |
| LMA_block-ndof-7205-nc-160-3, `LS_4X4_QP2` | 14 it, 3.6 s | 14 it, 2.5 s |

On Spheres and Capsules, the iterates change at round-off level (another pivot order), and
both orders fail. The cause is the end of the IPM, not the linear algebra: see
[GFC3D_IPM_SNM stopping test](#ipm-stopping).

#### Variants measured and not kept

- **J + regul E on the zero block, with refinement on J** (the NSN cure, [NSN and NSGS on FEM problems](#nsn-fem-profile)
  §10). It gives the same fill. But regul has to stay far below the Arrow blocks, which
  decrease like μ. With regul = 1e-6, the refinement diverged from iteration 9 on the LMA
  block, ndof 18785, and the IPM stalled at an error of 1e-6. Values from 1e-8 to 1e-14 worked.
  The row permutation gives the same fill with the exact matrix and no parameter.
- **Condensation on v.** It is not used for SNM: K_c is unsymmetric, as in NSN, and it would
  invert Arrow(u), which is singular at the boundary of the cone.

### Where the time goes (2026-12-12)

Harness: FCLIB `Global/siconos` problems, tol 1e-8, one thread (`VECLIB_MAXIMUM_THREADS=1`),
Newton matrices dumped at every iteration and factorized offline. Before the changes below:

| problem | ndof / nc | SNM | FP |
|---|---|---|---|
| Capsules-ndof-600-nc-268-21731 | 600 / 268 | 74 it, 7.0e-9, 0.09 s | fails, 86 it, 5.8e-6, 0.10 s |
| LMA_block-ndof-7205-nc-160-1 | 7205 / 160 | 13 it, 2.8e-10, 2.4 s | 25 it, 9.4e-9, 1.4 s |
| Spheres-ndof-12000-nc-3045-8393 | 12000 / 3045 | fails, 105 it, 1.6e-3, 5.2 s | fails, 1000 it, 7.2e-5, 18.6 s |
| LMA_block-ndof-14321-nc-544-1 | 14321 / 544 | 12 it, 1.6e-9, 32.9 s | 22 it, 4.1e-9, 17.0 s |
| LMA_block-ndof-31329-nc-2112-1 | 31329 / 2112 | 12 it, 2.8e-9, 47.8 s | 22 it, 8.6e-9, 25.1 s |

(iterations of the IPM; the NSN polishing ran only where the IPM missed the tolerance:
Capsules FP, Spheres.) On LMA 544, 95 % of SNM is in `cs_lu` and 94 % of FP in `ldl_numeric`.

Measured and not kept:
- **SNM, J + δ I on the complementarity block, LU tol ε, refinement on J** (δ = 1e-8, 1e-6). The
  pivots are already on the diagonal (row order above): the fill is unchanged, and on the
  last Capsules iterates 10 refinement steps leave 1e-11 (δ = 1e-8) or 3e-9 (δ = 1e-6).
- **SNM, larger pivot tolerance of `cs_lu`** (0.1, 1). Exact single solves, but 2.4 times the
  fill and 3.5 times the time on LMA 544 once Arrow(u) has small entries.
- **SNM, SuperLU**: 2.5 times slower than CSparse per factorization (LMA 160, 544).
- **FP, CSparse `cs_chol` of K = M + Hᵀ Qp² H with AMD**: same time as the LDLᵀ of JR (same
  fill: AMD on JR eliminates the identity block cheaply).
- **CHOLMOD supernodal**: 9 times faster than the LDLᵀ of JR on LMA 544 (0.064 s against
  0.60 s), but the Supernodal module of CHOLMOD is GPL (as UMFPACK). Not used.
- MUMPS: see the last section.

### GFC3D_IPM_SNM: the factorization kept across iterations (2026-12-12)

`iparam[SICONOS_FRICTION_3D_IPM_IPARAM_NEWTON_FACTORIZATION]` (index 23), form `LS_4X4_NOSCAL`:

- `NEW` (0): the old behaviour, linear solver data freed and a new LU at each iteration.
- `REFACTORIZE` (1): J keeps its linear solver data; `gfc3d_ipm_snm_factorize_J` compares the
  CSC pattern of J (column pointers, row indices) with the one of the last factorization and
  calls `NM_LU_refactorize` when it is the same (CSparse: symbolic analysis kept; KLU:
  `klu_refactor` with the old pivot order, a new factorization when the pivot growth or the
  condition estimate says the old pivots are unstable). A different pattern (the first
  iteration assembles J by `NM_insert`, the next ones rewrite the triplet in place) or a
  failure gives a new factorization. `klu_refactor` does not check the pattern itself: the
  comparison is needed.
- `KLU_REFACTORIZE` (2, default): the same with J's solver set to KLU when it is built
  (whatever the default sparse solver).

The QP2 form rebuilds J at each iteration: unchanged. Same iterations and errors in every case:

| problem | NEW (CSparse) | REFACTORIZE (CSparse) | KLU_REFACTORIZE |
|---|---|---|---|
| Capsules | 0.088 s | 0.063 s | 0.045 s |
| LMA 160 | 2.49 s | 2.55 s | 1.59 s |
| Spheres | 5.34 s | 4.91 s | 3.24 s |
| LMA 544 | 33.6 s | 33.4 s | 23.3 s |
| LMA 2112 | 49.0 s | 48.7 s | 33.9 s |

On the FEM problems the gain is KLU's numeric factorization (1.5 times faster than `cs_lu`
per factorization on LMA 544: 1.37 s against 2.13 s); on the rigid ones the reused ordering.

Since 2026-12-21, with iterative refinement on (`REFINEMENT` = YES, the default) the KLU
refactorization skips the pivot growth test (`NM_LU_refactorize_unchecked`) and SNM checks
the residuals of its refined solves instead: a normwise backward error above 1e−8 drops the
factorization and factorizes again (`gfc3d_ipm_snm_solve_checked`). The growth test cost
about 10 % of a refactorization and, when it fired just below its threshold, the new pivots
filled L + U 7 times more for the rest of the run (PrimitiveSoup: 18 s instead of 2.9 s, same
iterates). On 40 rigid-body problems: same iterates, median 1.05 times faster, the backward
error at most 8e−12. Details in [SPARSE_LINEAR_SOLVERS.md](SPARSE_LINEAR_SOLVERS.md).

### GFC3D_IPM_FP: Schur complement on v with CHOLMOD (2026-12-12)

The default form `LS_2X2_QPH` solves JR = [−M, Bᵀ; B, I], B = Qp H, symmetric quasi-definite,
by an LDLᵀ (LDL package, AMD, no pivoting). Eliminating the second block row:

```
JR [x; y] = [b1; b2]   <=>   K x = Bᵀ b2 − b1,   y = b2 − B x,   K = M + Hᵀ Qp² H
```

K is symmetric positive definite (Qp² is, M is SPD): this is the condensation that the global
NSN could not use (its K_c is unsymmetric and indefinite when contacts slide).

`iparam[SICONOS_FRICTION_3D_IPM_IPARAM_NEWTON_FACTORIZATION] = SCHUR_CHOLMOD` (3, default of FP
when numerics is built with CHOLMOD; `NEW` restores the LDLᵀ of JR):

- **Factorization.** In the predictor, `gfc3d_ipm_fp_schur_factorize` forms K by CSparse
  (Bᵀ B + M, columns sorted) and factorizes it by CHOLMOD (`NM_CHOLMOD.c`), simplicial LLᵀ.
  The corrector reuses the factors, and the matrices are released after it. The modules used
  (Core, Cholesky, Partition) are LGPL.
- **Ordering.** CHOLMOD tries AMD and METIS (`nmethods = 3`) and keeps the ordering of smallest
  fill. The symbolic analysis is kept while the pattern of K is unchanged (it is at every
  iteration: one analysis per call). The METIS ordering is the whole gain: CHOLMOD's simplicial
  factorization is not faster per entry than LDL (LMA 2112, AMD: 7.2 M entries in L, 1.06 s,
  against 6.9 M and 0.93 s for the LDLᵀ of JR; METIS: 5.8 M, 0.65 s).
- **When.** On rigid bodies M is (block) diagonal and Bᵀ B couples the bodies in contact:
  nnz(K) = 7 nnz(M) on Capsules, 20 nnz(M) on Spheres, and the LDLᵀ of JR is cheaper (Spheres
  was 7 % slower with K). The Schur complement is used when nnz(K) ≤ 2 nnz(M)
  (`GFC3D_IPM_FP_SCHUR_FILL`), decided at the first iteration; on the FEM meshes
  nnz(K) = nnz(M). If K cannot be factorized (not positive definite in floating point, M not
  `NM_SPARSE`), the iteration falls back to the LDLᵀ of JR.
- **Solves.** One solve, as before (`IPARAM_REFINEMENT` = NO by default). With refinement on,
  the corrections are computed with K and the residuals with JR. On the last iterates JR is
  ill-conditioned: the residuals of the two methods are the same (2e-8 relative on LMA 544).

Same iterations, errors equal to 3 digits:

| problem | LDLᵀ of JR | SCHUR_CHOLMOD |
|---|---|---|
| Capsules | 86 it, 0.101 s | 86 it, 0.103 s (LDLᵀ: nnz(K) = 7 nnz(M)) |
| LMA 160 | 25 it, 1.48 s | 25 it, 1.37 s |
| Spheres | 1000 it, 18.7 s | 1000 it, 18.8 s (LDLᵀ) |
| LMA 544 | 22 it, 17.3 s | 22 it, 10.2 s |
| LMA 2112 | 22 it, 25.8 s | 22 it, 19.8 s |

Tests: `test_ipm_snm_gfc3d_1.c` (block `NEW`) and `test_ipm_gfc3d_1.c` (block `NEW`, LDLᵀ) keep
the previous paths tested, in the collections `*_IPM_*_COLLECTION_1` and `_FCLIB` (LMA block).

### MUMPS on mesh-like problems: NEWTON_FACTORIZATION_AUTO (2026-12-12)

MUMPS 5.8.2 (conda `mumps-seq`, with Scotch 7.0.11 and METIS) measured on the same problems,
tolerance 1e-8, one thread, MUMPS for every factorization of the solver (s):

| problem | SNM KLU | SNM MUMPS Scotch / METIS / AMD | FP CHOLMOD | FP MUMPS Scotch / METIS / AMD |
|---|---|---|---|---|
| Capsules | 0.056 | 1.62 / 0.61 / 0.26 | 0.21 | 0.73 / 0.39 / 0.21 |
| LMA 160 | 1.47 | 1.17 / 1.02 / 0.66 | 1.25 | 1.29 / 1.07 / 0.70 |
| Spheres | 3.43 | 32.5 / 22.1 / 8.3 | 29.5 | 130 / 89 / 32.8 |
| LMA 544 | 21.0 | 4.0 / 3.45 / 4.1 | 7.6 | 3.8 / 3.26 / 3.55 |
| LMA 2112 | 29.6 | 9.2 / 8.3 / 6.1 | 15.5 | 8.5 / 7.6 / 6.5 |

MUMPS (multifrontal, dense BLAS kernels on the fronts) is 2 to 6 times faster on the 3D
meshes, and 2.5 to 30 times slower on rigid bodies (small fronts, the analysis dominates).
Scotch is never the best ordering here: `NM_MUMPS_default_ordering` keeps METIS from
`NM_MUMPS_METIS_MIN_SIZE` and AMD below. The default of both solvers is now
`SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_AUTO`:

- **Mesh-like test** (`gfc3d_ipm_mesh_like`, decided once at the first iteration):
  nnz(M + BᵀB) ≤ 2 nnz(M), with B = Hᵀ of the problem (SNM) or Qp H (FP; same pattern). It
  holds on the FEM meshes (nnz(M + HHᵀ) = nnz(M)) and fails on rigid bodies (7 to 20 nnz(M)),
  except when few bodies are in contact; since 2026-12-14 M must also not be the mass matrix
  of rigid bodies (`gfc3d_rigid_bodies_mass`: block diagonal with contiguous blocks of at
  most 12 dofs, `NM_is_small_diagonal_block_matrix`). The same test drives the GFC3D_ADMM
  defaults ([GFC3D_ADMM](#admm)).
- **Mesh-like and numerics built with MUMPS** (`gfc3d_ipm_use_mumps`): SNM factorizes J by MUMPS
  (LU, a new factorization at each iteration); FP factorizes JR by the LDLᵀ of MUMPS (instead of
  the CHOLMOD Schur complement).
- **Otherwise**: KLU_REFACTORIZE (SNM) and SCHUR_CHOLMOD (FP), as before. Without MUMPS, AUTO is
  then exactly the previous default.

`NEWTON_FACTORIZATION_MUMPS` forces MUMPS on any problem (when built with it).

**FP with MUMPS: stale values of JR (fixed 2026-12-23).** Since the fixed-pattern KKT
matrix (`gfc3d_ipm_kkt`, 2026-12-16), `gfc3d_ipm_kkt_update` writes the values of JR in its
compressed columns, in place. The LDLᵀ of MUMPS (sym = 2) is given the half triplet of the
matrix (`NM_half_triplet`), a storage derived from the compressed columns and rebuilt only when
their version is newer: the version was not incremented, and MUMPS factorized the JR of the
first iteration at every iteration (CSparse and CHOLMOD read the compressed columns and were not
affected; SNM rewrites the triplet it gives to MUMPS). The IPM_FP iterations then went wrong
with MUMPS: LMA_block 160-1 1000 iterations instead of 25, 544-1 diverged, Hertz3D hc 0.01
failed. `gfc3d_ipm_kkt_update` now increments the version of the compressed columns of JR and
Qp H (`NSM_inc_version`). Check on small matrices (CSC origin, values changed in place,
refactorized): residual of the MUMPS LDLᵀ solve 0.96 before, 5e-16 after. Measured after the fix
(MUMPS 5.8.2, tolerance 1e-8, one thread; same iterations for both):

| problem | FP SCHUR_CHOLMOD | FP MUMPS (AUTO) |
|---|---|---|
| LMA_block 160-1 | 25 it, 1.07 s | 25 it, 1.33 s |
| LMA_block 544-1 | 22 it, 6.9 s | 22 it, 9.4 s |
| LMA_block 2112-1 | 22 it, 14.1 s | 22 it, 8.9 s |
| Cattaneo-Mindlin hc 0.02 (FEM/native, μ = 0.3) | 22 it, 19.1 s | 22 it, 6.3 s |
| Hertz3D hc 0.01 (FEM/native, frictionless) | 20 it, 72.1 s | 20 it, 13.6 s |

**SNM, form LS_4X4_QP2: fixed pattern (2026-12-23).** J was freed and assembled again at each
iteration, and factorized from scratch by the default sparse solver. It is now assembled once
with its fixed blocks; Q_{p²} (all the entries of the 3x3 blocks, zeros included) and the
subdifferential of |u_T| are written in its triplet at each iteration, as for LS_4X4_NOSCAL, and
the factorization goes through `gfc3d_ipm_snm_factorize_J` (pivot order kept, MUMPS on the
mesh-like problems with AUTO) and the checked solves. With AUTO and without MUMPS, QP2 keeps the
default sparse solver: KLU is slower than CSparse on this J. The projection error of the log is
computed only with the log on (one solve with M per iteration). Cattaneo-Mindlin hc 0.02
(μ = 0.3, 21 iterations, same error): KLU build 151 s → 146.5 s (KLU with the kept pivots 169 s,
CSparse with the kept analysis 148 s: the numeric LU dominates), MUMPS build 5.0 s → 4.8 s.

*(Formerly `docs/devel/GFC3D_IPM_LINEAR_SYSTEMS.md`.)*

<a id="ipm-stopping"></a>

## GFC3D_IPM_SNM: stopping test and returned values (2026-12-09)

### What was wrong

Seen in the FCLIB benchmark (`siconos_fclib_bench`, `FCLIB_BENCHMARK.md`): GFC3D_IPM_SNM returned
info = 0 after about 30 iterations while the error of its point (`gfc3d_compute_error`, the common
error of the benchmark) was 5e-3 to 0.4 at tol 1e-8.

1. **Stopping test.** The solver stopped when the residuals of its own scaled problem were below
   tol: max(primal, dual, |s - ‖u_T‖|, complementarity), absolute values. That says little about
   the per-contact relative natural-map error (`NATURAL_MAP_ERROR.md`). On
   Spheres-ndof-12000-nc-1084-2727:

   | IPM tolerance | IPM residual | error (per contact, default) | error (per vector) |
   |---------------|--------------|------------------------------|--------------------|
   | 1e-10         | 9.8e-12      | 1.2e-2                       | 3.2e-8             |
   | 1e-14         | 7.7e-15      | 2.8e-6                       | 7.2e-12            |

2. **Non-symmetric M.** The IPM needs a symmetric M; a non-symmetric one (Capsules: rotational
   terms, |M - M^T| = 5.5e-3 for |M| = 1.4) is replaced by (M + M^T)/2 without notice. The
   solver solved that other problem exactly (equilibrium with the symmetric part 4e-18) and
   reported success; with the user's M the equilibrium residual is 1e-4.
3. **Returned velocity.** GFC3D_IPM (now GFC3D_IPM_FP) and GFC3D_IPM_SNM returned the modified velocity
   u + mu ‖u_T‖ e_N, the other global solvers u = H^T v + b.
4. **Iterations.** `iparam[SICONOS_IPARAM_ITER_DONE]` was not set by GFC3D_IPM_SNM.
5. **Output.** The iteration table and several messages were printed at any verbose level.

### Now (`gfc3d_ipm_snm.c`)

- The IPM test is a necessary condition. When it is met, the error of the original problem is
  computed: `gfc3d_compute_error` on the reaction brought back from the P_mu scaling, the user's
  M and u = H^T v + b, with the natural-map parameters of the options (iparam 24-26, 30, dparam
  5, 30), in separate options because `gfc3d_compute_error` uses `options->dWork`, which holds the
  right-hand side of the IPM. The cache of the error (rho, H^T M^-1 q) is opened on them.
- error <= tol: info = 0. Otherwise the IPM tolerance is divided by 10 (down to 1e-16,
  `GFC3D_IPM_SNM_MIN_INTERNAL_TOL`) and the error is computed at each following iteration;
  the solver stops with info = 0 as soon as it is <= tol, with info = 1 when it has not decreased
  by 10 % in 20 iterations (`GFC3D_IPM_SNM_STALL_*`) or when the IPM test is met at 1e-16.
  Without the stall test, a problem with a non-symmetric M ran to the default budget (10^6).
- `dparam[SICONOS_DPARAM_RESIDU]` = that error, `iparam[SICONOS_IPARAM_ITER_DONE]` = iterations.
- velocity = H^T v + b on return (also in GFC3D_IPM_FP, whose warm start keeps the modified one).
- Messages only for verbose >= 1; the starting point preserves M before its factorization
  (`NM_preserve`, as GFC3D_IPM_FP: the per-iteration projection error warned otherwise).

Effect (tol 1e-8): BoxStacks-ndof-450-nc-31-0 solved in 8 iterations (2.2e-9); Capsules (non
symmetric M) info = 1 after 59 and 76 iterations at 9.9e-5 and 4.9e-4; Spheres-…-2727 info = 1
after 62 iterations at 9.6e-7. FCLIB test collection: Box_Stacks-i0122-82-5 and
Spheres-i099-356-679 stall at 5.5e-10 and 1.2e-9: their tolerance is now 1e-8 (was 1e-10).

**No symmetrization (2026-12-09).** The Newton systems of GFC3D_IPM_SNM are solved by LU and
hold M itself (derivative of M v - H r - f in the first block row), so nothing requires a
symmetric M: (M + M^T)/2 is no longer used. Only the two solves with M (starting point, projection
error of the log) used Cholesky; they use LU when M is not symmetric (`data->cholesky_failed`
set from `NM_is_symmetric` at the start). Capsules at tol 1e-8 (error, iterations):

| problem | symmetrized M | M |
|---|---|---|
| Capsules-ndof-600-nc-100-15174 | 9.9e-5 (59) | 2.0e-8 (62) |
| Capsules-ndof-600-nc-168-18927 | not run | 1.0e-7 (62) |
| Capsules-ndof-600-nc-291-24076 | 4.9e-4 (76) | 3.9e-7 (83) |
| Capsules-ndof-600-nc-93-14530 | not run | 1.5e-7 (67) |

(info = 1: the per-contact error stalls a little above 1e-8, as on Spheres.)

**Rename.** GFC3D_IPM is now GFC3D_IPM_FP (id 615 unchanged; `SICONOS_GLOBAL_FRICTION_3D_IPM`
kept as a deprecated alias in C and Python; function `gfc3d_IPM_FP`, `gfc3d_ipm_fp_set_default`):
it handles the De Saxce term by a fixed point on s = ‖u_T‖ (`UPDATE_S` INTERNAL by default);
with `UPDATE_S` = 0 it solves the associated convex problem. Files: the FP solver is in `gfc3d_ipm_fp.c`; the IPM tools it shares with GFC3D_IPM_SNM,
FC3D_IPM_SNM, the WR solvers and the rolling IPM (step length, residuals, gaps, projection
errors, BNRT classification, `gfc3d_IPM_init/free`) are in `gfc3d_ipm_tools.{c,h}` (formerly
all in `gfc3d_ipm.{c,h}`). The registry wrapper of
GFC3D_IPM_SNM called the other IPM (`gfc3d_IPM`); the driver dispatches by its own switch, so
only registry calls were affected; fixed.

GFC3D_IPM_FP keeps its own stopping test (not changed).

**GFC3D_IPM_FP (2026-12-09).** Same stopping test (helpers `gfc3d_ipm_error_options_new`,
`gfc3d_ipm_original_error`, constants `GFC3D_IPM_MIN_INTERNAL_TOL`, `GFC3D_IPM_STALL_*` in
`gfc3d_ipm_tools.h`, shared with GFC3D_IPM_SNM); its IPM test is checked before the Newton step,
so after a miss the iteration continues with the smaller IPM tolerance. M is still replaced by
(M + M^T)/2 in GFC3D_IPM_FP (its default 2x2 Nesterov-Todd system was not checked for a
non-symmetric M); the error is computed with the user's M. Both solvers keep the iterate of
smallest error and return it when they stop without convergence (after a reduction of the IPM
tolerance, GFC3D_IPM_FP degraded on Spheres-…-2727 from 1.4e-3 to 9.1e-2 before the stall exit;
it returns 9.9e-5 now). Tol 1e-8, GFC3D_IPM_FP:

| problem | before (info, error, iterations) | now |
|---|---|---|
| Capsules-ndof-600-nc-100-15174 | 0, 1.0e-4, 191 | 1, 1.0e-4, 211 |
| Capsules-ndof-600-nc-291-24076 | not run | 1, 5.1e-4, 1000 (IPM test never met) |
| BoxStacks-ndof-450-nc-31-0 | 0, 3.3e-10, 8 | 0, 3.3e-10, 8 |
| Spheres-ndof-12000-nc-1084-2727 | 0, 1.4e-3, 293 | 1, 9.9e-5, 350 |

**GFC3D_IPM_FP: error at each iteration (2026-12-10).** GFC3D_IPM_FP computed the error of
the original problem only once its IPM test was met (residuals of the scaled problem ≤ tol).
Those residuals are stricter than the natural-map error: on FCLIB Spheres at tol 1e−4 (per
vector) its median error was 1.4e−6, and 35 % of the runs ended below 1e−6 (73 iterations per
vector and 117 per contact on Spheres-ndof-12000-nc-633-1790, where the error passed tol much
earlier). It now does as GFC3D_IPM_SNM: the error is computed at each iteration from the start,
the solver stops as soon as it is ≤ tol. Unlike GFC3D_IPM_SNM, the stall test (20 iterations
without a 10 % decrease) applies only once the IPM test has been met: with the stall window of
GFC3D_IPM_SNM before the test (50 iterations), two problems were lost
(Spheres-ndof-12000-nc-2152-6278 at tol 1e−4 and BoxStacks-ndof-450-nc-644-12 at tol 1e−8, per
vector): the error stays flat for more than 50 iterations while the IPM still converges. The cost is one
error evaluation per iteration (sparse products; rho and HᵀM⁻¹q are cached), small against the
factorization of the IPM system.

FCLIB, GFC3D_IPM_FP before → after (4 jobs at once, timings indicative):

| set | problems | solved | median error | median iterations |
|---|---|---|---|---|
| Spheres, tol 1e−4, per vector | 24 | 24 → 24 | 1.9e−6 → 9.6e−5 | 147 → 82 |
| BoxStacks + LMA_block, tol 1e−8, per contact | 39 | 37 → 37 | 5.7e−9 → 6.3e−9 | 26 → 26 |
| BoxStacks + LMA_block, tol 1e−8, per vector | 39 | 39 → 39 | 1.8e−9 → 6.5e−9 | 22 → 22 |

**GFC3D_IPM_FP: error evaluated near convergence (2026-12-14).** The error of the original
problem (natural map, sparse products) was computed at each iteration of FP. It is now computed only when the IPM residual
`totalresidual_Jor` is ≤ `GFC3D_IPM_ERROR_GATE` tol (1e3), and every `GFC3D_IPM_ERROR_PERIOD`
(10) iterations, so that the best point returned on a stall is still found
(`gfc3d_ipm_tools.h`). Once the IPM test is met (residual ≤ ipm_tol ≤ tol) the error is computed
at each iteration, so the stall test is unchanged. The iterates do not depend on it.

Choice of the gate (101 FCLIB problems: BoxStacks, Capsules, Chute, KaplasTower, LMA_block,
PrimitiveSoup, Spheres; per vector; the residual and the error logged at each iteration):

| tol | solved | residual / tol where the error first falls below tol | evaluations skipped |
|---|---|---|---|
| 1e−8 | 50 | median 5.4, max 187 (Spheres-ndof-12000-nc-1231-3652) | 50 % |
| 1e−4 | 78 | median 3.5, max 167 (Spheres-ndof-12000-nc-996-2474) | 9 % |

A gate of 1e2 tol skips more (65 % at 1e−8) but is below the largest ratio above: the stop of
those problems would be delayed.

Measured on the same 101 problems, one job at a time, before → after:

| tol | solved | iterations | total time | Spheres | Chute | LMA_block |
|---|---|---|---|---|---|---|
| 1e−8 | 62 → 62 | identical | 594 → 531 s (1.12x) | 1.18x | 1.15x | 1.01x |
| 1e−4 | 99 → 99 | identical | 347 → 348 s (1.00x) | 1.02x | 1.02x | 0.95x |

The iterates are identical (residuals compared at each iteration). Only the point returned on a
stall changes, in 41 of the 202 runs (all at 1e−8, problems FP does not solve, and two Chute
problems that the polishing then solves from it): a new best point is kept only when its error
is below 0.9 times the best one, among the evaluated iterations, so the kept point depends on
which iterations are evaluated. Its error is smaller in 26 runs and larger in 15 (geometric
mean of the ratio 0.70, extremes 0.008 and 11.8). Without the periodic evaluation, 13 of the 51
problems not solved at 1e−8 would have no evaluated iteration near their best point.

### Why Spheres and Capsules still fail (diagnosis, 2026-12-09)

The stop is the stall test, not max_iter (1e6). On Spheres-ndof-12000-nc-1084-2727, μ and the
residuals of the IPM reach 1e-15 at iteration 40. The step length is then 0, so the iterate no
longer moves, and the stall test stops the IPM 20 iterations later. It returns the best
iterate:
- equilibrium |Mv − q − Hr| = 1.5e-14 (|Mv| = 531);
- natural map with ρ = 1: 1e-10;
- per-contact error: 1.85e-6.

The error comes only from **separated contacts that are barely open**. There the IPM leaves
r_i ≈ μ/|û_i| > 0 instead of 0. For example, contact 392 has |r_i| = 1.3e-11 and
ρ_i|û_i| = 1e-5, so its relative error is e_i = |r_i| / (|r_i| + ρ_i|û_i|) = 1.3e-6. Reaching
1e-8 would need μ ≈ 1e-17, below round-off at the scale of the problem. Capsules
(…-15174, error 1.27e-8) is the same case. The IPM cannot set these reactions exactly to 0;
a final step that identifies and fixes the active set would.

The linear systems of SNM (row order of the Newton matrix) are described in
[IPM linear systems](#ipm-linear-systems).

### Polishing by GFC3D_NSN_AC (`SICONOS_FRICTION_3D_IPM_IPARAM_POLISH`, default YES)

At the very end of `GFC3D_IPM_SNM` and `GFC3D_IPM_FP`, the problem holds the user's data
again and the point is in the original variables (u = Hᵀv + b). If the error of the original
problem is still above tol, `gfc3d_ipm_polish` (`gfc3d_ipm_tools.c`) runs
`internalSolvers[0]` from that point: `GFC3D_NSN_AC` with its defaults (zero-diagonal
regularization, LM fallback) and at most `GFC3D_IPM_POLISH_MAX_ITER` = 10 iterations.
`GFC3D_IPM_ANM` uses the same polishing with at most 100 iterations: the end of its path leaves
degenerate contacts undecided ([GFC3D_IPM_ANM](#ipm-anm)).
- **Error.** It uses the IPM's tol and natural-map error parameters.
- **Acceptance.** Its point replaces the IPM point only if its `gfc3d_compute_error` is
  smaller.
- **Outputs.** `dparam[SICONOS_DPARAM_RESIDU]` and `info` describe the returned point.
  `iparam[SICONOS_IPARAM_ITER_DONE]` still counts the IPM iterations only; the NSN iterations
  are in `iparam[SICONOS_FRICTION_3D_IPM_IPARAM_POLISH_ITER_DONE]`.

Near the solution, Newton fixes the active set: it sets exactly to 0 the reactions that the
IPM leaves at about μ/|û_i| on the contacts that are barely open. A rank-deficient H (rigid
bodies, redundant contacts) does not prevent this. NSN moves r and v by 1e-12 to 1e-8 only, so
it does not wander along the directions where r is not unique.

On FCLIB `Global/siconos`, 15 rigid problems (Spheres, Capsules, KaplasTower, BoxStacks,
PrimitiveSoup), tol 1e-8, one thread:

| | solved without | solved with | NSN iterations | extra time |
|---|---|---|---|---|
| GFC3D_IPM_SNM | 3 | 15 | 1 to 4 | ≤ 0.05 s |
| GFC3D_IPM_FP | 1 | 13 | 1 to 10 | ≤ 0.3 s |

FP stops further from the solution (error 1e-5 to 1e-3), so NSN needs more iterations. Two
Capsules problems stay above tol at the 10-iteration cap: one at 6.2e-7, and on the other the
IPM point (8e-4) is kept.

### Stall test over the whole run in SNM (2026-12-09)

On Chute (2385 to 4702 contacts), SNM jams from iteration 34: μ stays at 3.4e-6, the steps are
about 1e-3, and the residual of s = |u_T| grows. The stall test applied only once the IPM test
was met, which never happens there, and max_iter was 1e6, so SNM ran for hours (25 ms per
iteration). Now:
- **Error at every iteration.** `GFC3D_IPM_SNM` computes the error of the original problem at
  every iteration from the start, at the cost of a few sparse products with cached data, and
  stops as soon as it is ≤ tol.
- **Stall before the IPM test.** It also stalls before the IPM test is met, when the best
  error has not decreased by the factor 0.9 in `GFC3D_IPM_STALL_ITERATIONS_BEFORE_TEST` = 50
  iterations. After the test is met, the window is still 20 iterations.
- **max_iter.** The default is 500, the value announced by the registration.

| problem | before | now (SNM, + polishing) |
|---|---|---|
| Chute-ndof-10752 … 15744 (4 problems) | > 120 s (not finished) | 67–85 it, 1.8–5.9 s, error 6 to 8 |
| LMA_block-ndof-7205-nc-160-3 | 13 it, 2.2 s | 12 it, 2.3 s (stops on the error) |
| LMA_block-ndof-18785-nc-2080-3 | 13 it, 12 s | 12 it, 12.9 s |
| Spheres, Capsules, KaplasTower | | unchanged |

On Chute the best IPM point is far from the solution (per-contact error 6 to 8): the
polishing (10 NSN iterations) brings it only to 5.8 to 8.1. Chute is a failure of the IPMs
(`GFC3D_IPM_FP` stops at its 1000 iterations with error 0.35); it is still open.

*(Formerly `docs/devel/GFC3D_IPM_STOPPING.md`.)*

<a id="ipm-fixed-pattern"></a>

## GFC3D IPM solvers: Newton matrices with a fixed pattern (prototype, 2026-12-13)

Contents: where the time of `GFC3D_IPM_FP`, `GFC3D_IPM_SNM` and `GFC3D_IPM_ANM` went on the
rigid-body problems of FCLIB, what was changed in the linear algebra of the three solvers, what
changes in the results, and the measurements. Companion of [IPM linear systems](#ipm-linear-systems) (choice
of the factorization) and [GFC3D_IPM_SNM stopping test](#ipm-stopping).

### Why

The Newton matrices of the three solvers have a pattern that does not depend on the iteration:
only the blocks that hold the scaling (Qp H), the arrow matrices and the derivative of |u_T|
change, and their entries are always at the same places. The solvers nevertheless rebuilt
everything at each iteration. Profiles (`sample`, one thread, tol 1e-8, share of the solver
time; FCLIB `Global/siconos`):

| solver, problem | ordering + symbolic | numeric factorization | solves | assembly | products | error | Jordan algebra, steps |
|---|---|---|---|---|---|---|---|
| FP, Spheres-ndof-12000-nc-1084-2727 | 23 % | 11 % | 7 % | 40 % | 6 % | 3 % | 7 % |
| FP, BoxStacks-ndof-450-nc-644-12 | 21 % | 18 % | 3 % | 45 % | 4 % | 1 % | 6 % |
| FP, Chute-ndof-10752-nc-2385-3278 | 23 % | 24 % | 6 % | 33 % | 4 % | 2 % | 7 % |
| FP, LMA_block-ndof-7205-nc-160-1 | 2 % | 79 % | 3 % | 11 % | 1 % | 4 % | 0 % |
| SNM, Spheres (same) | 1 % | 40 % | 17 % | 13 % | 12 % | 8 % | 3 % |
| SNM, BoxStacks (same) | 1 % | 79 % | 7 % | 5 % | 4 % | 2 % | 1 % |
| SNM, LMA_block (same) | 0 % | 71 % | 20 % | 2 % | 2 % | 4 % | 0 % |
| ANM, Spheres (same) | 7 % | 17 % | 46 % | 4 % | 18 % | 0 % | 0 % |

- **FP on rigid bodies: the numeric factorization was 11 to 24 % of the time.** Each
  iteration created JR = [−M, (Qp H)ᵀ; Qp H, I] in triplet form with four `NM_insert` (one
  `cs_entry` per coefficient, `NM_csc_to_triplet` of each block), compressed it, ran AMD and
  the symbolic factorization of the LDL package again, and freed everything. `qnt_ph`
  allocated the matrix Qp H and called `Qx50y` once per 3×1 block of H (one `calloc` and one
  spectral decomposition of the scaling point per block). `QNTpz` recomputed the
  Nesterov–Todd vector (two `calloc`, `Qx05y`, `Jsqrtinv`, `Qx05y`) at each of its four calls.
- **SNM** already kept the KLU factorization ([IPM linear systems](#ipm-linear-systems)), but compressed
  the triplet of J and compared its pattern with the previous one at each iteration, ran the
  ten solves of its iterative refinement on most systems of the FEM problems (the absolute
  test ‖residual‖ ≤ 1e-14 cannot be met there), and made one more product with J and one
  solve with M per iteration for two columns of the log.
- **ANM** created the Jacobian at each step (triplet, copy by `NM_preserve`, two compressions,
  AMD and `cs_sqr`).

### What was changed

#### Linear algebra (`numerics/src/linalg`)

- `CSparseMatrix_ldlt_refactorization(A, factors)` and `NM_LDLT_refactorize(A)`: numeric LDLᵀ
  factorization (LDL package) of a matrix that has the pattern of the last factorized one. The
  permutation (AMD), the elimination tree and the column pointers of L kept with the factors
  are reused; `LDL_numeric` is called exactly as in `CSparseMatrix_ldlt_factorization`, so the
  factors are those of a new factorization. Other solvers (MUMPS) and storages: the kept
  factors are freed and `NM_LDLT_factorize` is called. Counterpart of `NM_LU_refactorize`.
- **Zero pivots (2026-12-14).** `LDL_numeric` returns the first column d with D[d] = 0 and
  stops there: the next columns of L and D are not computed (the refactorization leaves the
  values of the previous factorization in them). Its return was ignored, the factorization
  reported success and a solve used incomplete factors; a NaN was produced only when the stale
  entries happened to give one. Now `CSparseMatrix_ldlt_factorization` returns false,
  `CSparseMatrix_ldlt_refactorization` returns d + 1 (and −1 when the kept factors cannot be
  reused, the only case where a new factorization is tried), `NM_LDLT_factorize` and
  `NM_LDLT_refactorize` free the incomplete factors and return 1 (without the full
  factorization, which with the same pattern uses the same ordering and would stop at the same
  pivot). GFC3D_IPM_FP stops with info 2 when the LDLᵀ of its 2x2 matrix fails, as when its
  Jacobian has a NaN. Test: `test_ldlt_zero_pivot` (`SparseMatrix_test.c`).
- `CSparseMatrix_compress_map(T, C)`: for C = `cs_compress`(T), the index in C of each entry
  of the triplet T (`cs_compress` keeps the order of the triplet in each column). New values
  written in the triplet are then copied to C without a new compression. Returns NULL when C
  is not `cs_compress`(T) (the entries are checked), e.g. with the UMFPACK conversion, which
  sums duplicates: the callers then compress as before.

#### GFC3D_IPM_FP, form `LS_2X2_QPH` (`gfc3d_ipm_kkt.{h,c}`)

`gfc3d_ipm_kkt` holds the compressed-column forms of B = Qp H and of JR, built once at the
first iteration:

- **Pattern of B**: as `qnt_ph`, a column of H that touches a contact gets the three rows of
  this contact.
- **Arrays of JR**: column j < m holds −M(:, j) then B(:, j); column m + i holds the row i of B
  by increasing column, then the diagonal 1. This is the order produced before by the four
  `NM_insert` and `cs_compress`, so the AMD ordering and the factors are the same as before:
  the iterates are bit for bit those of the previous code (checked on the 101 FCLIB problems
  below, errors compared with 17 digits).
- **Update** (`gfc3d_ipm_kkt_update`): the spectral data of the scaling point are computed
  once per contact, the values of B are computed in place (same operations as `Qx50y`) and
  copied to their two places in JR. No allocation.
- **Factorization** (`gfc3d_ipm_kkt_factorize`): `NM_LDLT_refactorize`. The Schur complement
  on v (CHOLMOD) and MUMPS on the mesh-like problems are unchanged and use the same B and JR.
- **Nesterov–Todd vector**: computed once per iteration (`Nesterov_Todd_vector(3, …)`), then
  `Qx50y(nt_p2, z)` replaces the four `QNTpz(u, r, z)` (same operations).
- **M in dense or sparse block storage** (the `.dat` tests of numerics): `NM_insert` put the
  m² entries of such a matrix in JR at each iteration, zeros included. `gfc3d_ipm_kkt_new`
  keeps the nonzero entries only (`NM_copy_to_sparse`). The pattern, hence the ordering,
  differs there: same iteration counts on the six test problems, errors equal to 6 digits.
- The residual of the corrector system (two columns of the log) is computed only when the log
  is printed (`verbose >= 1`).

The other forms of `GFC3D_IPM_FP` (3X3_NOSCAL, 3X3_QP2, 3X3_QPH, 2X2_QP2, 1X1_QPH) are not
changed. No test and no benchmark selects them.

#### GFC3D_IPM_SNM, form `LS_4X4_NOSCAL`

- **Compressed columns updated in place.** From the second iteration the triplet of J is
  rewritten with the same entries. `gfc3d_ipm_snm_factorize_J` computes the map of
  `CSparseMatrix_compress_map` once; afterwards the new values are copied to the compressed
  columns, which are kept (no compression, no comparison of patterns). Same matrices, same
  KLU refactorizations: results identical to the bit with this change alone.
- **Iterative refinement** (numerical change): `gfc3d_ipm_snm_solve` stops when the residual
  is ≤ 1e-14 (as before) or when a correction no longer halves it (rule of
  `NM_LU_solve_refined`). Before, on LMA_block-ndof-7205-nc-160-1, 20 of the 28 systems ran
  the 10 solves while their residual no longer decreased after the second one (final relative
  residual 1e-11 in both cases). The solution of a system changes at the level of this
  stagnated residual: the errors of the solver change in their 4th to 6th digit. With
  `IPARAM_REFINEMENT` = NO the residual is no longer computed.
- **Log.** The projection error (one solve with M) and the residuals of the corrector system
  (one product with J) are computed at each iteration only when the log is printed. The
  projection error returned in `options->solverData` is then computed once at the end, for
  the last iterate (before: for the iterate at the start of the last step).

#### GFC3D_IPM_ANM

The Jacobian is created at the first step and kept in the model. Its entries are always
written in the same order, so each step rewrites the values of the triplet and copies them to
the compressed columns (`CSparseMatrix_compress_map`). With CSparse the symbolic analysis is
kept (`NM_LU_refactorize`: same ordering, new `cs_lu` with its pivoting, i.e. the factors of a
new factorization); with another solver the matrix is factorized again as before. The copy of
J by `NM_preserve` is removed (the factors of a sparse matrix are stored apart from its
values). Results identical to the bit.

### Measurements

Mac arm64, Release, one thread (`VECLIB_MAXIMUM_THREADS=1`), FCLIB `Global/siconos`, 101
problems (16 BoxStacks, 16 Capsules, 16 Spheres, 10 Chute, 10 KaplasTower, 8 PrimitiveSoup,
25 LMA_block; evenly spaced in number of contacts), zero initial point, error scope per vector,
"solved" = `gfc3d_compute_error` ≤ tol with the defaults of `GFC3D_NSN_AC`. The two libraries
(before: HEAD `fc693e05b`; after) are run one after the other on each problem; runs shorter
than 0.3 s are the best of 5. Driver and scripts: `/scratch/vincent/claude/ipm_fable/src`
(`bench.c`, `pair.py`, `summ.py`), results in `/scratch/vincent/claude/ipm_fable/res`.

Columns: number of problems, solved before / after, problems with the same iteration counts,
problems with the same error to the last bit, total time before and after (s), ratio of the
totals, geometric mean of the per-problem ratios.

**GFC3D_IPM_FP, tol 1e-8** (the failures run the 1000 iterations and the polishing)

| collection | n | solved | same it. | same bits | before | after | ratio | geo. mean |
|---|---|---|---|---|---|---|---|---|
| BoxStacks | 16 | 16 / 16 | 16 | 16 | 2.86 | 0.91 | 3.14 | 2.98 |
| Capsules | 16 | 5 / 5 | 16 | 16 | 6.79 | 2.41 | 2.82 | 2.35 |
| Spheres | 16 | 9 / 9 | 16 | 16 | 311.9 | 209.3 | 1.49 | 2.09 |
| Chute | 10 | 2 / 2 | 10 | 10 | 265.6 | 162.1 | 1.64 | 1.86 |
| KaplasTower | 10 | 3 / 3 | 10 | 10 | 19.1 | 9.0 | 2.13 | 2.06 |
| PrimitiveSoup | 8 | 2 / 2 | 8 | 8 | 55.8 | 27.9 | 2.00 | 1.98 |
| LMA_block | 25 | 25 / 25 | 25 | 25 | 142.9 | 137.4 | 1.04 | 1.07 |
| all | 101 | 62 / 62 | 101 | 101 | 804.9 | 549.0 | 1.47 | 1.88 |

**GFC3D_IPM_FP, tol 1e-4**

| collection | n | solved | same it. | same bits | before | after | ratio | geo. mean |
|---|---|---|---|---|---|---|---|---|
| BoxStacks | 16 | 16 / 16 | 16 | 16 | 0.43 | 0.14 | 3.00 | 2.81 |
| Capsules | 16 | 16 / 16 | 16 | 16 | 0.43 | 0.20 | 2.10 | 2.04 |
| Spheres | 16 | 15 / 15 | 16 | 16 | 181.1 | 125.5 | 1.44 | 2.13 |
| Chute | 10 | 10 / 10 | 10 | 10 | 189.2 | 113.0 | 1.67 | 1.94 |
| KaplasTower | 10 | 10 / 10 | 10 | 10 | 2.58 | 1.41 | 1.82 | 1.90 |
| PrimitiveSoup | 8 | 7 / 7 | 8 | 8 | 13.95 | 7.77 | 1.80 | 2.10 |
| LMA_block | 25 | 25 / 25 | 25 | 25 | 90.3 | 86.7 | 1.04 | 1.07 |
| all | 101 | 99 / 99 | 101 | 101 | 478.0 | 334.7 | 1.43 | 1.82 |

The gain is 2.7 to 3.3 on the problems where the assembly and the ordering dominated and
decreases with the fill of the factors: on Spheres it goes from 2.85 (up to 1500 contacts) to
1.3 (4500 contacts, where `ldl_numeric` is most of the time); the totals are dominated by
these large problems. On the FEM problems the Cholesky factorization of the Schur complement
(CHOLMOD) is 80 % of the time and only the assembly is saved.

**GFC3D_IPM_SNM, tol 1e-8**

| collection | n | solved | same it. | same bits | before | after | ratio | geo. mean |
|---|---|---|---|---|---|---|---|---|
| BoxStacks | 16 | 16 / 16 | 16 | 4 | 1.04 | 0.95 | 1.10 | 1.10 |
| Capsules | 16 | 16 / 16 | 16 | 16 | 0.41 | 0.33 | 1.23 | 1.23 |
| Spheres | 16 | 9 / 9 | 15 | 13 | 58.1 | 59.5 | 0.98 | 1.11 |
| Chute | 10 | 1 / 1 | 10 | 0 | 47.4 | 45.1 | 1.05 | 1.10 |
| KaplasTower | 10 | 7 / 7 | 10 | 4 | 16.6 | 16.1 | 1.03 | 1.07 |
| PrimitiveSoup | 8 | 4 / 4 | 8 | 2 | 9.67 | 9.04 | 1.07 | 1.12 |
| LMA_block | 25 | 25 / 25 | 25 | 0 | 351.6 | 315.9 | 1.11 | 1.16 |
| all | 101 | 78 / 78 | 100 | 39 | 484.9 | 447.0 | 1.08 | 1.14 |

**GFC3D_IPM_SNM, tol 1e-4**: 83 / 83 solved, same iteration counts on the 101 problems,
311.1 s → 284.5 s (ratio 1.09, geometric mean 1.17; LMA_block 214.4 → 191.1 s).

The gain of SNM is small: 4 to 23 %. The time is in the KLU refactorizations and the solves,
which are not changed. The results differ where the old refinement ran solves that the new
rule skips (62 problems, same iteration counts but for one): on
Spheres-ndof-12000-nc-4517-49149, which neither version solves, the run stops after 136
iterations instead of 95 (error 1.37e-4 instead of 1.55e-4) and takes longer, which is the
whole loss of the Spheres line at 1e-8.

**GFC3D_IPM_ANM, tol 1e-8** (21 problems: every third one of the rigid collections up to
Spheres with 1231 contacts; LMA_block and Chute left out: too long): 21 / 21 solved before and
after, results identical to the bit. Total time 302.8 s → 283.0 s (ratio 1.07; per problem 0.97 to 1.21, geometric mean 1.09).

The gain is small: the solves with the factors (25 right-hand sides per step, each with
refinement) and the products with J are 70 % of the time and are not changed; the ordering
and the symbolic analysis (7 %) and the creation of J are what is saved.

#### Profiles after the change

Same problems as in the first table (share of the solver time, before → after).

| solver, problem | ordering + symbolic | numeric factorization | solves | assembly | products | error | Jordan algebra, steps |
|---|---|---|---|---|---|---|---|
| FP, Spheres | 23 → 0 % | 11 → 31 % | 7 → 17 % | 40 → 8 % | 6 → 16 % | 3 → 9 % | 7 → 13 % |
| FP, BoxStacks | 21 → 0 % | 18 → 46 % | 3 → 13 % | 45 → 6 % | 4 → 8 % | 1 → 4 % | 6 → 17 % |
| FP, Chute | 23 → 0 % | 24 → 52 % | 6 → 13 % | 33 → 4 % | 4 → 6 % | 2 → 12 % | 7 → 10 % |
| FP, LMA_block | 2 → 2 % | 79 → 86 % | 3 → 3 % | 11 → 4 % | 1 → 1 % | 4 → 5 % | 0 → 0 % |
| SNM, Spheres | 1 → 1 % | 40 → 48 % | 17 → 21 % | 13 → 3 % | 12 → 11 % | 8 → 6 % | 3 → 4 % |
| SNM, BoxStacks | 1 → 1 % | 79 → 84 % | 7 → 6 % | 5 → 1 % | 4 → 3 % | 2 → 2 % | 1 → 1 % |
| SNM, LMA_block | 0 → 0 % | 71 → 85 % | 20 → 9 % | 2 → 1 % | 2 → 1 % | 4 → 4 % | 0 → 0 % |
| ANM, Spheres | 7 → 0 % | 17 → 19 % | 46 → 53 % | 2 → 0 % | 18 → 18 % | 0 → 1 % | 0 → 0 % |

What remains in FP on rigid bodies is the numeric factorization, the solves and the products;
the next items are the per-iteration error (`gfc3d_compute_error`, up to 12 %) and the
Jordan-algebra kernels (`getStepLength`, `dnrm2l` with `long double`).

#### Checks

- `ctest`: 220 / 220 (Mac, Release with FCLIB), as before the change.
- Warnings (clang with the devmode flags, `warncheck.py` / `cmpwarn.py` on the touched
  files): none added. The Linux GCC devmode build has not been run.
- Not tested: a build with MUMPS (AUTO then uses MUMPS on the mesh-like problems, on the same
  JR), UMFPACK (the map is then NULL and the previous path is used).

### Not done

- **KLU stability test in SNM.** `NM_KLU_refactorize` calls `klu_rgrowth` after each
  refactorization (4 to 10 % of SNM on rigid bodies). SNM computes the residual of its first
  solve anyway, which would detect an unstable factorization; using it needs a variant of
  `NM_LU_refactorize` without the test.
- **Elimination of du and dt in SNM** (system on (v, r) of size m + nd instead of
  m + 2 nd + n): exact (the eliminated blocks are I and I + E S), but the gain is not known:
  AMD already eliminates these pivots first.
- **Other forms of FP and the rolling friction IPM** (`global_rolling_friction_3d_ipm.c`):
  same per-iteration assembly by `NM_insert`; not touched.
- **`gfc3d_IPM_fixed`** (fixed barrier parameter, research code): moved to
  `gfc3d_ipm_fp_fixed.c`, sharing the workspace of `gfc3d_ipm_fp.c` through the internal header
  `gfc3d_ipm_fp_internal.h`; it keeps the per-iteration assembly and the MA57 solve (HSL builds
  only), and no test runs it.

*(Formerly `docs/devel/GFC3D_IPM_FIXED_PATTERN.md`.)*

<a id="ipm-anm"></a>

## GFC3D_IPM_ANM: continuation of the IPM central path by the asymptotic numerical method (2026-12-09)

Solver `SICONOS_GLOBAL_FRICTION_3D_IPM_ANM` (619), `numerics/src/FrictionContact/gfc3d_ipm_anm.c`.
This is a C port of V. Acary's Python reference `ipm_anm_socp.py` / `global_friction_model.py`.
The port follows the version that produced the published results (`gathered_results/wks`, May 2025).

The IPMs follow the central path μ → 0 with Newton steps. The ANM instead computes the path as
a power series in an arc-length parameter a. One LU of the Jacobian per step serves all the
orders, and each step is long: the series stays accurate up to a_max. Because a is not μ, the
path can be followed through the turning points of μ(a). On Chute, the central path is not
monotone in μ, and this is where GFC3D_IPM_SNM and GFC3D_IPM_FP jam.

### Model

Scaling by the friction coefficients, P = diag(1, μ_c, μ_c) per contact, makes the cones
self-dual. The unknowns are x = (u, r, s, v), of sizes nd, nd, n, m:

    u − P Hᵀ v − P b − E s = 0        (primal; E s = (s_c, 0, 0) per contact)
    u ∘ r = 2 μ e                      (Jordan product per cone, e = (1, 0, 0))
    s² − |u_T|² = 0                    (de Saxcé change of variable)
    M v − H P r − q = 0                (equilibrium, with the user's M)

The original variables are reaction = P r and velocity = Hᵀ v + b.

**Homotopy.** R(x) − μ (F + R0) = 0, with F = (0, 2e, 0, 0). The starting point x0 has
u = c (1, 0.1, −0.1) and r = c (1, −0.1, 0.1) in each cone, c = dparam STARTING_POINT (10).
It is completed by s = |u_T| and v = M⁻¹(q + H P r). With μ0 = uᵀr / nd and
R0 = R(x0)/μ0 − F, x0 lies on the path exactly.

### One continuation step (`anm_series`)

J = ∂R(x0) is assembled and factorized once (CSparse LU; see "Linear solves" below for the
pivoting). The solves are not refined since 2026-12-16 (iparam SOLVE_REFINEMENT = 0; before,
`NM_LU_solve_refined` with up to 10 steps), see [IPM solvers on Chute](#ipm-chute). Then:

- order 1: J x1 = μ1 (F + R0), with μ1 chosen so that |x1| = s (the current arc length);
- order d ≥ 2: J x_nl = −Σ_{i=1}^{d−1} Q(x_i, x_{d−i}), where Q is the quadratic part (u∘r, s², |u_T|²).
  Then μ_d = −(x1·x_nl) μ1/s² and x_d = (μ_d/μ1) x1 + x_nl, so that x_d ⟂ x1 (arc-length
  condition);
- the step length is a_max = (tol_series |x1| / |x_N|)^(1/(N−1)), with N = iparam DEGREE (25)
  and tol_series = dparam TOL_SERIES (1e-16);
- rescaling: when |x_d| leaves [1e−100, 1e100], the parameter is rescaled (a → a/ρ, so term k
  is multiplied by ρᵏ) and the arc length s is updated. All later orders and a_max then use the
  rescaled x1. The next step's arc length is adapted when |x_N| leaves [1e−10, 1e10].

  The Python reference keeps the stale x1 after a rescaling, both in a_max and in the later
  orders. Its steps are then about 1.5 times shorter and its series is slightly inconsistent.
  The C port uses the consistent version.

The new point is x(a) and μ(a) with a = direction · a_max (Horner); the direction starts at −1.

#### Linear solves: pivot threshold (2026-12-10)

The rows of J are primal / complementarity / s / equilibrium and its columns (u, r, s, v), the
same order as the Python reference. The diagonal blocks are I, Arrow(u), 2 diag(s) and M, all
structurally nonzero; any other pairing of rows and columns would put a zero block on the
diagonal. AMD on J + Jᵀ makes any symmetric reordering of the blocks irrelevant.

`NM_LU` factorizes with CSparse at the pivot threshold `DBL_EPSILON` (`NumericsMatrix.c`,
`NM_LU_factorize`, `NM_LU_refactorize`, and the solve without kept factors). `cs_lu` keeps the
diagonal pivot of column k when |x_kk| ≥ tol · max_i |x_ik|, so with `DBL_EPSILON` it keeps
almost any diagonal. At the end of the path the diagonal Arrow(u) of the closed contacts is
about 1e−9, against entries of H of order 1 in the same columns. The factors then lose about
9 digits, and the 10 refinement steps cannot recover them. The series becomes garbage (|x_N|
alternating between 1e−81 and 1e+81, arc length |x_1| down to 1e−15), the steps no longer move
the point, and the continuation stalled on Chute-3278-1 at μ = 6e−18 (error 4.9e−6).

With pivoting, the same path goes further: KLU (`SICONOS_SPARSE_LINEAR_SOLVER=klu`) reaches
μ = 1.6e−20 and 2.5e−7, and the C++ port with Eigen SparseLU (partial pivoting) reaches
μ = 5.9e−20 and 3.2e−7.

A local factorization with the threshold 0.1 (as `nsn_bordered_solve` in `MixedProblem_nsn.c`)
was tried: on Chute it reached μ = 1.6e−19 and 4.5e−7, but each step is slower (off-diagonal
pivots spoil the AMD ordering; KLU took about 0.6 s per step against 0.08 s for CSparse at
`DBL_EPSILON`). It was not kept: the ANM uses the standard `NM_LU` pivoting. The gain (4.9e−6 →
3e−7 relative) does not reach the tolerance either; the end point is limited by the degeneracy
below, and the NSN polishing takes it to 3.3e−9 in both cases.

### Roll-backs and direction

A roll-back undoes up to 5 steps from a ring of 10 previous points. It brings the point back to
the central path by a fixed-μ IPM (at most 10 iterations, tol dparam TOL_REFINEMENT 1e-16, step
to 0.99 of the cone boundary), rebuilds s and v, and updates the homotopy term
R0 += R(x, μ)/μ so that the point lies on the path again. A roll-back happens:

- at a change of monotony of μ(a) within a step. If the next step sees the change again, the
  direction is reversed instead: a turning point of μ(a);
- every 10 steps while the residual of the IPM system is above 1e−5, then every 50;
- when μ < 0, or when u or r leaves its cone. First, the root of μ(a) on the step (100
  samples, bisection, Newton) is tried as an end point;
- when s < 0.

These three features (rescaling, roll-back at the first change of monotony, periodic
roll-back over the whole run) are what made the reference solve Chute. The later Python
`src` version had lost them and looped around a fold of μ(a).

### Stopping test and failures

The run stops with success when the error of the original problem (`gfc3d_compute_error`, the
per-contact relative natural-map error, as in the other IPMs since 2026-12-09) is ≤ tol. The
Python reference stops instead on the absolute residual of its IPM system; see below why the
two differ. Failure flags:

| flag | cause |
|---|---|
| 1 | a_max < 1e−10 |
| 2 | μ > 1e3 μ_min |
| 3 | μ > μ0 |
| 4 | 5 roll-backs did not give a point inside the cones |
| 5 | max_iter steps (5000) |
| 7 | relative change of r < 1e−20 |
| 8 | linear solve failed |
| 9 | stuck: 10 consecutive steps without progress (see below). Without this test the solver ran to max_iter at the end of the path on Chute. |

**Progress test (2026-12-10).** A step makes no progress when it starts from a μ already used as
a starting point in the last 16 steps, or when it moves x and μ by less than 1e−10 relative
(`ANM_STUCK_WINDOW`, `ANM_STUCK_REL`). The first condition catches the roll-backs to the same
point and the cycles replayed exactly: with KLU on Chute the steps repeat with period 4 from
step 2068 (μ between 1.6e−20 and 4.7e−20), which the former test (same μ as the previous step
only) never detected. The second catches the steps of a collapsed series (|x1| ~ 1e−14 on
Chute). With the default CSparse solves, the test stops at the same step as before on Chute
(1793) and on the FCLIB collection (Spheres 249).

On failure the best point (smallest error) is returned. dparam RESIDU holds the error and
iparam ITER_DONE the number of steps. Then the NSN polishing (`gfc3d_ipm_polish`, as for the
other IPMs, see [GFC3D_IPM_SNM stopping test](#ipm-stopping)) runs when the error is above tol, with at most **100
iterations** for the ANM (10 for the other IPMs): see the degeneracy below.

### Results

FCLIB collection (`gfc3d_TEST_IPM_SNM_COLLECTION_FCLIB`, tol 1e−10, with the polishing):

| problem | steps | error ANM alone | error after polishing | time |
|---|---|---|---|---|
| Box_Stacks-i0122-82-5 | 170 | 1.2e−9 (flag 7) | 1.3e−16 (1 NSN iteration) | 0.3 s |
| Spheres-i099-356-679 | 249 | 1.9e−9 (flag 9) | 5.5e−13 (1 NSN iteration) | 4.3 s |
| LMA_block-ndof-2178-nc-32-1 | 163 | 9.1e−11 (converged) | — | 4.1 s |

The six small examples of `gfc3d_semismooth_TEST_IPM_COLLECTION_1` converge to between 1e−16
and 8e−15.

Chute-ndof-10752-nc-2385-3278-1 (Global/siconos/Chute, tol 1e−12): SNM and FP stall at an error
of 6 to 8.

| run | steps | time | relative error |
|---|---|---|---|
| ANM alone (flag 9) | 1793 | 146 s | 4.9e−6 |
| + 10 NSN iterations | | | 5.5e−7 |
| + 100 NSN iterations | | | 3.3e−9 |
| + 1000 NSN iterations | | | 3.3e−9 |
| Python reference point, evaluated by Siconos | 1681 | 193 s | 6.4e−4 (its own error: 9.8e−15) |

### Degeneracy at the end of the path (Chute)

**Absolute errors at the ANM end point:**

| measure | value | scale |
|---|---|---|
| equilibrium residual | 2e−14 | |
| complementarity \|u∘r\|∞ | 6e−16 | |
| absolute natural map (ρ = 1) | 1.8e−9 | ‖r‖∞ = 0.05 |

The relative error of 4.9e−6 comes from 69 contacts where r_i and û_i are both nonzero
(between 1e−11 and 1e−5 of their maxima): 32 nearly open contacts and 37 on the stick/slip
transition (r on the cone boundary, û ≈ 3e−9).

The cause is the central path itself: u_i∘r_i = 2μe makes both factors decrease like √μ. In
double precision the path ends at u∘r ~ 1e−16, so on these contacts |u_i|, |r_i| ~ 1e−8. For the
same reason the Python's 9.8e−15 is its complementarity product (+ residuals with (M + Mᵀ)/2).
It does not bound the natural map: on its worst contact u_i and r_i are both 1e−7, inside
their cones, so the natural map is 6.7e−8. Its equilibrium residual with the user's M
(|M − Mᵀ| = 3.4e−6) is 1e−4.

**Python and C follow the same path.** A scratch copy of the Python with the two choices of
the C port (x1 consistent after a rescaling, M not symmetrized) gives the same steps as C: a_max,
μ, |x1|, |x_N| equal to 3 printed digits up to step 411, within 5 % up to step 1183. The first
difference (step 412) is round-off of SuperLU against CSparse. The stale x1 changes little
(1681 against 1735 steps). The two codes differ by their stopping test:

| | Python, stale x1, (M + Mᵀ)/2 | Python, consistent | C |
|---|---|---|---|
| steps / time | 1681 / 193 s | 1735 / 191 s | 1793 / 146 s |
| Python criterion max(primal, dual, ‖u∘r‖, ‖(u∘r)_i‖, s − ‖u_T‖) | 1.0e−4 (9.8e−15 with (M + Mᵀ)/2) | 4.7e−15 | 2.2e−14 |
| ‖u∘r‖∞ | 9.8e−15 | 4.7e−15 | 6e−16 |
| equilibrium with the user's M | 1e−4 | 4e−16 | 2e−14 |
| absolute natural map | 6.7e−8 | 6.7e−8 | 1.8e−9 |
| Siconos relative error | 6.4e−4 | 6.4e−4 | 4.9e−6 |

The Python stops when its criterion is below 1e−14; the C point is further along the path (u∘r
40 times smaller) but its criterion is set by the equilibrium round-off of the nearly singular
Jacobian. The two criteria rank the points in opposite orders.

**Existence.** Acary, Cadoux, Lemaréchal, Malick (ZAMM 2011): a solution exists if M is SPD
and some v puts Hᵀ v + b in the interior of the dual cones. On Chute:
- the symmetric part of M has smallest eigenvalue 5e−6 (M itself is not symmetric: the
  theorem covers (M + Mᵀ)/2, the problem of the Python reference);
- an LP (inner polyhedral approximation of the cone) finds such a v with margin 1 on all
  contacts. With v = 0, 1047 contacts fail the condition.

The solution is not unique: H has numerical rank 4844 for 6327 columns, so the reactions are
defined only up to a 1483-dimensional null space. This explains what the end-game methods do:

| attempt | result |
|---|---|
| remove the open/touching contacts and restart (NSN or ANM) | NSN still stalls at 3.3e−9 on the reduced problem; restarting the ANM finds another point where the removed contacts penetrate |
| Newton on a fixed active set with the 37 transition contacts as stick | no exact solution (residual 1.6e−6); the steps drift along the null space |
| the same with the 37 as slip | diverges (slip directions from velocities of 3e−9) |
| primal–dual active set, with or without proximal regularization (ε = 1e−10 to 1e−4) | cycles, ~100–150 switches per iteration |
| NSN | ~3.3e−9 from 100 to 1000 iterations: the round-off floor of the stick contacts, not the degeneracy (see the reduced problem below) |

ANM + NSN polishing (100 iterations) is therefore the default.

The experiment scripts are in `/scratch/vincent/claude/fclib_bench/anm_c/`: `abserr.py`, `touching.py`,
`restart.py`, `fixed_set.py`, `active_set*.py`, `nsn_long.py`.

#### Confirmation in quadruple precision (2026-12-10)

`long double` is IEEE quad (113-bit mantissa, ε = 1.9e−34) on aarch64 Linux; macOS arm64 has
`long double` = double. The tests run in the arm64 image `siconos-ci:ubuntu24.04` (native on the
Mac), with stand-alone C++ programs templated on the scalar type (Eigen SparseLU, partial
pivoting): `/scratch/vincent/claude/fclib_bench/anm_quad/central_path.cpp` (Newton on the central path,
μ divided by 10 per stage) and `anm_quad.cpp` (the ANM of `gfc3d_ipm_anm.c`, thresholds tied to
round-off scaled by ε). Both start from the end point of the C solver.

Central path from μ = 1e−17 (natural map in absolute value; the 37 transition and 32 near-open
contacts as classified at the C end point):

| μ | double: natural map | quad: transition contacts | quad: near-open contacts | quad: relative error |
|---|---|---|---|---|
| 1e−17 | 3.1e−9 | 3.1e−9 | 1.4e−9 | 6.5e−6 |
| 1e−18 | 1.8e−9, Newton stalls (‖u∘r − 2μe‖ = 1e−17) | 9.7e−10 | 1.4e−10 | 2.1e−6 |
| 1e−19 | | 3.1e−10 | 1.4e−11 | 3.7e−7 |
| 1e−20 | | 6.0e−11 | 1.4e−12 | 2.4e−7 |
| 1e−21 | | 3.1e−11 | 1.4e−13 | 8.2e−8 |
| 1e−22 | | 7.3e−12 | 1.4e−14 | 1.3e−8 |
| 1e−23 | | 1.4e−12 | 2.6e−15 | 4.4e−9 |
| 1e−24 | | 6.2e−13 | 1.2e−15 | 3.7e−9 |

- In double the path stops at μ ≈ 1e−18 because of round-off; quad goes on.
- The 37 transition contacts are degenerate: their natural map decreases like √μ (slope 0.53
  from 1e−18 to 1e−22). The 32 near-open contacts are not: theirs decreases like μ.
- The quad run stops at 1e−24 for an algorithmic reason (feasibility stays at 7e−34): Newton on
  u∘r (the AHO direction) jams near the cone boundary on sliding contacts, where u and r are near
  opposite rays. A Nesterov–Todd scaling would be needed to go further.
- The quad ANM stopped at μ = 5e−20 (a roll-back failed: the same fixed-μ Newton), with the same
  √μ rate (slope 0.52).

Higher precision (double-double, MPFR) is possible with the same templates but would only
extend the range of μ: the data are known to 1e−16 relative.

#### Regularization u = Hᵀv + b + εr

Tested in the C++ ANM in double, from the recentred end point (the diagonal of the Delassus
operator HᵀM⁻¹H is about 7):

| ε | μ reached | natural map, regularized problem | transition contacts | natural map, original problem |
|---|---|---|---|---|
| 0 | 6.9e−20 | 2.1e−10 | 2.1e−10 | 2.1e−10 |
| 1e−12 to 1e−8 | 6e−20 to 7e−20 | 1.7e−10 to 2.4e−10 | same | 1.7e−10 to 3.4e−10 |
| 1e−6 | 5.7e−20 | 2.4e−10 | 2.4e−10 | 3.4e−8 |
| 1e−4 | 8.5e−20 | 1.3e−10 | 2.2e−11 | 3.4e−6 |
| 1e−3, 1e−2 | restart fails early | | | ≥ 2e−5 |

The degeneracy only starts to lift at ε ≈ 1e−5 relative to W, where the regularized solution is
already 2000 times further from the original problem than the ANM end point.

#### Winding of the central path

On Chute-3278-1 μ(a) has 22 turning points and increases on 516 of the 1793 steps. From step
466 to 1403 it goes three times between 7e−8 and 5.5e−7, turning at nearly the same μ (4.8e−7 at
steps 665, 870, 1403; 7.0e−8 at 580, 969, 1328). This is not a cycle:

- at the same μ the states differ by 3 to 10 % in r (0.1 to 0.35 % in u), the distance covered in
  10 to 30 steps: there are at least three central points at μ ≈ 4.8e−7;
- ‖R0‖ stays between 4e−10 and 6e−8 against ‖F‖ = 2√n ≈ 92: the followed homotopy is the central
  path to 1e−9 relative, the roll-backs do not create the oscillations;
- x1 is always oriented toward increasing μ (μ1 > 0), so going on along the curve past a fold
  requires the flip: each flip is a fold crossed.

The C++ port in double has its flips at the same steps (±1) and the same μ (4 digits) as C.
About three quarters of the steps are in the winding (224 to 1584), the rest is the way down
(28 → 2.2e−6, then 1e−9 → 6e−20). The winding comes from the non-convexity (de Saxcé term): a
convex problem has a unique central path, monotone in μ.

A standard IPM cannot follow or jump over it: from the central point at μ = 3.86e−6 (step 210,
before the first fold at 2.2e−6), Newton at fixed μ with μ divided by 10 or by 2 does not
converge in 60 iterations (‖u∘r − 2μe‖ stays at 2.6e−6). Pseudo-arclength continuation (Keller)
would follow the same folds at about the same cost per step. Shortening the winding means
changing the path (starting point, direction R0); not tried.

#### Why the NSN polishing stalls, and what the error measures

NSN (semismooth Newton on the Alart–Curnier function) takes the ANM end point from 4.9e−6 to
3.3e−9 and then stays there (3.34e−9 → 3.31e−9 in 1000 iterations). The degenerate contacts make
its Jacobian badly behaved (on the 37 transition contacts r − ρû lies on the kink of the
projection; the 1483-dimensional null space of H makes it singular), but they are **not** what
stops it: at the NSN point the 69 contacts contribute 3.9e−9 of the per-contact error, the other
contacts 1.4e−8 (estimate with ρ_i from diag(M); Siconos gives 3.3e−9 in total). The largest
terms are sticking contacts carrying 1e−4 to 1e−3 of the largest force, with a residual velocity
|û_i| ~ 1e−12 to 1e−13. This residual is not the round-off of Hᵀv + b (ε(|H|ᵀ|v| + |b|) ~ 1e−20
on those contacts) but the accuracy of the global solve for v: about 100 ε times max |v| = 44.
Relative to the small force of the contact, it gives the floor of ~1e−9. The same contacts (418,
247, 260, 1290, 1396) top the list in the reduced problem below. Removing the degenerate
contacts does not lower this floor; only the scale disparity between the velocities of the
system (44) and those of lightly loaded stick contacts sets it.

The default Siconos error (`natural_map_error.h`) is relative per contact,
e = √(Σ_i ‖F_i‖²/s_i²), s_i = max(s_min, ‖r_i‖ + ρ_i max(‖v_i‖, ‖v_ref,i‖)), s_min = 1e−8 max_j s_j.
A transition contact carries ‖r_i‖ ≈ 6e−4 (1 % of the largest reactions), so its s_i is small and
an absolute residual of 1.8e−9 becomes several 1e−6. With the per-vector scope
(`NATURAL_MAP_ERROR_SCOPE_PER_VECTOR`, iparam 25 = 1) on the same points:

| point | per contact (default) | per vector | absolute natural map |
|---|---|---|---|
| C ANM end point (CSparse, `DBL_EPSILON`) | 4.9e−6 | 1.9e−9 | 1.8e−9 |
| C++ ANM in double (μ = 6e−20) | 3.2e−7 | 2.2e−10 | 1.7e−10 |
| quad central path (μ = 1e−24) | 3.7e−9 | 1.8e−12 | 2.3e−12 |
| C ANM + NSN, 1000 iterations | 3.3e−9 | 4.9e−12 | 2.2e−11 |

Neither measure is wrong. The per-contact error judges each contact against its own force: a
contact with 1 % of the largest force and a residual velocity of 3e−9 is accurate to a few 1e−6
relative to itself. The per-vector error judges the solution against the largest forces. On
problems with degenerate contacts that carry small forces, the per-contact error shows the √μ
limit at full strength; with the per-vector scope, ANM + NSN meets 1e−11 on Chute.

#### Reduced problem without the degenerate contacts

To check that the end-point accuracy is limited by the degenerate contacts, the 69 contacts
(32 near-open, 37 transition) are removed from Chute-3278-1 (2109 → 2040 contacts, same M, q).
This is a different problem; only the accuracy matters here. Same solver, no polishing:

| problem | steps | time | μ reached | relative error | absolute natural map | undecided contacts |
|---|---|---|---|---|---|---|
| full | 1793 | 151 s | 5.7e−18 | 4.9e−6 | 1.8e−9 | 69 (32 near-open, 37 transition) |
| reduced | 1212 | 102 s | 4.1e−18 | 5.0e−7 | 1.5e−10 | 8 (5 near-open, 3 transition) |

The error drops by a factor of 10, but the reduced problem has degenerate contacts of its own
(r_i and û_i both between 1e−11 and 1e−5 of their maxima) and the continuation stalls at the same
μ. With the 0.1 pivot threshold (not kept) the reduced problem reached 4.2e−8 at μ = 3.5e−19.
The degeneracy is a property of the friction problem near its solution, not of a few
specific contacts. Script: `/scratch/vincent/claude/fclib_bench/anm_c/reduced.py`.

**Repeated removal** (`reduced_iter.py`, `round3_analysis.py`, `round3_nsn.py`,
`full_nsn_analysis.py`): the undecided contacts of each reduced solution are removed and the
problem is solved again.

| round | contacts | steps | time | relative error | per vector | absolute natural map | undecided |
|---|---|---|---|---|---|---|---|
| 1 | 2040 | 1212 | 98 s | 5.0e−7 | 2.5e−10 | 1.5e−10 | 8 (5 near-open, 3 transition) |
| 2 | 2032 | 2072 | 176 s | 7.7e−7 | 9.1e−10 | 6.3e−10 | 11 (near-open) |
| 3 | 2021 | 1233 | 102 s | 6.1e−7 | 2.9e−12 | 1.2e−11 | 0 |

- Round 2 has new near-open contacts only: the transition (stick/slip) degeneracy disappears
  after two removals.
- In round 3 no contact is undecided and the per-vector error is 2.9e−12, but the per-contact
  error stays at 6.1e−7. It comes from open contacts with a small gap velocity (|ρû_i| ~ 1e−5
  of the largest, |r_i| ~ 1e−11 of the largest): the interior point keeps r_i ~ μ/|û_i|, so the
  per-contact error is ~ μ/|û_i|², which needs a far smaller μ than the round-off allows. These
  contacts are not degenerate (r_i ~ μ, not √μ); NSN fixes them in one iteration.
- NSN from round 3: 1.9e−9 after one iteration (per vector 8.5e−13), then no further progress in
  100 iterations: the stick-contact floor described above, with the same contacts as for the
  full problem (3.3e−9).

**Conclusion.** The degenerate contacts limit the ANM end point (4.9e−6 full, 5e−7 after their
removal), not the final accuracy after polishing. ANM + NSN ends at ~2–3e−9 per contact whether
or not they are present. That floor comes from double precision on lightly loaded stick
contacts, measured relative to their own force.

<a id="ipm-anm-schur"></a>

### Newton systems reduced to v (2026-12-21)

`iparam[SICONOS_FRICTION_3D_IPM_ANM_IPARAM_NEWTON_SYSTEM]` (23): `FULL` (0, default), the
Jacobian in (u, r, s, v), of size 2 nd + n + m (nd = 3 nc unknowns u and r, n = nc unknowns s,
m velocities); `SCHUR_V` (1): u, s and r eliminated contact by contact, a system in v of
size m. Every linear system of the method uses it: the series terms (one factorization per
step, several right-hand sides), the predictor and corrector of the hybrid path following.

Per contact c, with t = b_P + g and g = P_c H_cᵀ dv, the rows of the Jacobian are

    primal:            du − e0 ds = t                        e0 = (1, 0, 0)
    s row:             a_T·du_T + β ds = b_S
    complementarity:   Arw(r) du + Arw(u) dr = b_C

with a_T = −2 u_T, β = 2 s for the ANM model (s² = |u_T|²) and a_T = −u_T/|u_T|, β = 1 for
the IPM one (s = |u_T|, smoothed). Then

    ds = (b_S − a_T·t_T) / β,   du = t + e0 ds = L t + e0 b_S / β,   L = I − e0 (0, a_T)ᵀ / β,
    dr = Arw(u)⁻¹ (b_C − Arw(r) du) = dr0 − G_c g,   G_c = Arw(u)⁻¹ Arw(r) L,

dr0 the value at g = 0, and the equilibrium rows M dv − H P dr = b_D become

    K dv = b_D + H P dr0,   K = M + H P G P Hᵀ,   G = blkdiag(G_c).

- Arw(u)⁻¹ y is explicit: z0 = (u0 y0 − ū·ȳ) / ((u0 − |ū|)(u0 + |ū|)), z̄ = (ȳ − z0 ū) / u0;
  it needs u strictly inside its cone, which the interior point iterates are, and β ≠ 0.
- K has the pattern of M + H Hᵀ, built once (`anm_schur_setup`: contributions deduplicated,
  rows sorted, a map from each 3×3 block product to its entries of K); each Jacobian rewrites
  the values and refactorizes (`NM_LU_refactorize`). G is not symmetric, nor is K: LU.
- The full solution is recovered per contact (du, ds, dr from dv), so the rest of the method
  (series, Padé step, roll-backs, stopping test) is unchanged: same iterates up to rounding.
  The step counts differ when rounding is amplified along the path, as with any change of
  linear solver; reactions agree to 1e−7..1e−5 where they are unique, up to 1e−3 relative on
  Chute (H rank deficient, non-unique r).

Mac, tol 1e−8, default path following (steps / time):

| problem | FULL | SCHUR_V |
|---|---|---|
| BoxStacks nc 109 | 116 / 0.16 s | 112 / 0.11 s |
| BoxStacks nc 112 | 65 / 0.09 s | 77 / 0.07 s |
| Capsules nc 100 | fails at 1.5e−8, 0.22 s | same, 0.17 s |
| Capsules nc 101 | 101 / 0.16 s | 69 / 0.08 s |
| Chute nc 130 | 103 / 0.50 s | 103 / 0.45 s |
| Chute nc 650 | 168 / 2.27 s | 205 / 1.90 s (1.46 × faster per step) |
| LMA_block nc 64 | 33 / 3.58 s | 25 / 2.79 s |

FCLIB `Global/siconos` (1106 problems), tol 1e−8, error per vector, timeout 300 s (Chute
1200 s), Linux workstation (solved; failed / timeout; median time of the solved problems):

| class | FULL | SCHUR_V |
|---|---|---|
| BoxStacks (16) | 16; 0 / 0; 1.94 s | 16; 0 / 0; 0.97 s |
| Capsules (200) | 163; 37 / 0; 0.39 s | 155; 45 / 0; 0.29 s |
| Chute (175) | 68; 60 / 47; 13.8 s | 73; 66 / 36; 10.8 s |
| KaplasTower (200) | 196; 4 / 0; 2.2 s | 192; 8 / 0; 1.48 s |
| LMA_block (25) | 14; 0 / 11; 21.3 s | 15; 0 / 10; 18.3 s |
| PrimitiveSoup (190) | 151; 18 / 21; 15.9 s | 150; 25 / 15; 10.2 s |
| Spheres (200) | 155; 4 / 41; 16.6 s | 155; 6 / 39; 12.5 s |
| Spheres1mm (54) | 1; 3 / 50 | 3; 12 / 39 |
| Spheres1mmScaled (46) | 11; 0 / 35; 74.9 s | 11; 0 / 35; 72.4 s |
| total | 775 | 770 |

SCHUR_V is faster on every class (median 1.2 to 2 times) and has fewer timeouts (Chute,
PrimitiveSoup, Spheres1mm), but more failures on the small rigid-body stacks (Capsules,
KaplasTower, PrimitiveSoup, Spheres1mm): it is not the default. Likely cause (not checked):
near the end of the path u approaches the boundary of its cone, Arw(u) becomes
ill-conditioned and the per-contact elimination loses accuracy that the pivoting LU of the
full Jacobian keeps. Open: look at the problems that only FULL solves; fall back to FULL for
the rest of the run when a reduced solve fails or the error stalls.

### Parameters

| parameter | default |
|---|---|
| iparam MAX_ITER (steps) | 5000 |
| dparam TOL | 1e−12 |
| iparam DEGREE (22) | 25 |
| dparam TOL_SERIES (12) | 1e−16 |
| dparam ARC_LENGTH (13) | 1 |
| dparam STARTING_POINT (14) | 10 |
| dparam TOL_REFINEMENT (15) | 1e−16 |
| dparam PADE_TOL (16) | 1e−6; 0: polynomial step (length a_max) |
| iparam SOLVE_REFINEMENT (27) | 0: no iterative refinement of the solves with J |
| iparam NEWTON_SYSTEM (23) | FULL; SCHUR_V: systems reduced to v ([above](#ipm-anm-schur)) |
| iparam POLISH (20) | YES; internal solver GFC3D_NSN_AC, 100 iterations |

Not ported: bifurcation detection (on Chute it sends the path to μ → ∞), and the symmetrization
of M.

*(Formerly `docs/devel/GFC3D_IPM_ANM.md`.)*

<a id="ipm-chute"></a>

## IPM solvers on the Chute problems: why GFC3D_IPM_SNM stalls, faster ANM steps, and a hybrid path follower (2026-12-16)

The 175 problems of FCLIB `Global/siconos/Chute` (130 to 6060 contacts) are solved at 1e−8
(error per vector, NSN polishing on) by GFC3D_IPM_SNM on 25 problems only, and by
GFC3D_IPM_ANM on 64 with its former step, given enough time. This section records why the IPMs
stall, and the prototypes that make the path following cheaper. With the Padé step, ANM solves
70; the hybrid path follower 78 (see [Comparison of the IPM solvers](#ipm-chute-comparison)).

**In the code (2026-12-16):** the Padé step and the solves without refinement of
GFC3D_IPM_ANM, by default (dparam `SICONOS_FRICTION_3D_IPM_ANM_DPARAM_PADE_TOL` = 1e−6,
iparam `SICONOS_FRICTION_3D_IPM_ANM_IPARAM_SOLVE_REFINEMENT` = 0; the former step is
PADE_TOL = 0 and SOLVE_REFINEMENT = 10). **Prototypes only:** the IPM_SNM variants, the
frozen-s and smoothing checks, the predictor–corrector and the hybrid. They are scratch copies
of `gfc3d_ipm_snm.c` and `gfc3d_ipm_anm.c`, switched by environment variables, on the
workstation in `/scratch/vincent/claude/` (`ipm_stall`, `anm_s`, `anm_pade3`); the sources are
also in `/scratch/vincent/claude/anm_prototypes/` on the Mac. The final hybrid is
`anm_pade3/anm_pc.c`.

All the problems are strictly feasible ([existence check](#existence), η_rel ≈ 3.5e−4 to 8e−4
on the ten hardest of nc ≤ 1412). About 1 % of the contacts are degenerate: weakly
complementary, or sticking on the boundary of the cone.

### Why GFC3D_IPM_SNM stalls

The end point of the IPM is strictly interior. The "infeasible" points of the bench came from
the NSN polishing (it returns its own iterate when its error is lower). Without polishing,
the IPM point is inside the cones, with a margin of about 3e−9. The IPM stalls in two ways:

1. **μ held, Newton cycle on s.** When ‖s − ‖û_T‖‖ > ‖u ∘ r‖, the predictor is skipped and
   σ = 0.499 keeps μ constant (`gfc3d_ipm_snm.c`, the "hold" rule). At contacts close to
   sticking, the row of s − ‖û_T‖ = 0 has a kink at û_T = 0 (its Jacobian row is
   −û_Tᵀ/‖û_T‖), and Newton cycles there.
2. **Loss of centrality.** One contact's u is driven to the boundary of its cone. The
   fraction-to-boundary step then shrinks by about 10 at every iteration.

Variants tried on the 175 problems (120 s per problem):

| variant | solved | failed | timeout |
|---|---|---|---|
| GFC3D_IPM_SNM (default) | 25 | 140 | 10 |
| no hold + smoothing s = sqrt(‖û_T‖² + μ²) | 24 | 142 | 9 |
| neighbourhood test + recentring | 25 | 144 | 6 |
| NT-scaled Newton system (LS_4X4_QP2) | 13 | 159 | 3 |
| GFC3D_IPM_FP (1000 iterations) | 19 | 152 | 4 |
| GFC3D_IPM_FP, 3000 iterations, 360 s | 19 | 156 | 0 |
| GFC3D_IPM_ANM | 39 | 0 | 136 |
| GFC3D_IPM_ANM, timeouts rerun with 1800 s | 64 in total | 1 | 110 |

The central path itself is not monotone in μ (turning points, see "Winding of the central
path" above). An IPM, where μ only decreases, cannot follow it; GFC3D_IPM_ANM can, and is
robust, but slow. Its time on the solved problems grows like nc^3.5, and the problems with
more than about 2900 contacts time out at 1800 s.

### Origin of the turning points: the variable s

- **Frozen s.** ANM was run with s fixed at its value s* = ‖u_T‖ at the solution: the s
  rows become s = s*, and the problem a convex SOCP. Its central path has no turning point
  on any of the five problems tested (nc 684, 961, 1017, 1121, 1369). With s free, the plain
  ANM turns 0, 0, 4, 2, 8 times. So the turns come from s² = ‖u_T‖²: its two branches
  s = ±‖u_T‖ cross where a contact sticks, and the Jacobian is singular there.
- **The convex path is not cheaper.** It needs 3 to 7 times more ANM steps and roll-backs,
  and fails on nc 1369 (4e−2 after 5000 steps). ANM's cost is driven by the sharp bends of
  the path, which the frozen-s problem also has, not by the turns.
- **Smoothing in ANM**, s² = ‖u_T‖² + cμ (homotopy term): with c = 1e−2 it saves 25 to 30 % of
  the steps on three of the five problems, and nothing on the other two. Larger c adds turns
  (up to 32 with c = 100).

### Cost of an ANM step, and two cheaper steps

A step is one assembly and LU refactorization of J (CSparse, symbolic analysis kept) and
N = 25 solves, one per order of the series. Measured on nc 961 and nc 1369:
- solves: 70 % of the time (each was refined, on average 2.75 LU solves);
- J and its refactorization: 20 to 30 %, a third of them for the fixed-μ refinements of the
  roll-backs;
- right-hand sides of the series (`anm_add_Q`): 5 %;
- error evaluations: 1 %.

**No iterative refinement of the series solves** (`NM_LU_solve` instead of
`NM_LU_solve_refined`). The steps and the final errors are identical on the five problems,
and the time is halved: for example 148 s → 69 s on nc 1369 (same batch).

**Padé step** (Cochelin 1994; Elhage-Hussein, Cochelin, Damil, Potier-Ferry 2000). The terms
of the series are scaled to the polynomial radius: y_k = X_k (±a_max)^k, t = a/(±a_max).
The approximant of order N is of type [N−1/N−1], with a denominator common to all the
unknowns and to μ:

    P_N(t) = y_0 + Σ_{i=1}^{N−1} t^i D_{N−1−i}(t) / D_{N−1}(t) y_i,    D_k(t) = Σ_{j=0}^{k} d_j t^j, d_0 = 1,

where d is chosen so that the coefficient of t^N of D_{N−1}(t)(x(t) − x_0) is orthogonal to
y_1 … y_{N−1}. That is, d_{N−i} = β_i, with β the least-squares projection of −y_N on
y_1 … y_{N−1}. This takes one QR of y_1 … y_{N−1} (modified Gram–Schmidt, two passes) and a
back substitution. P_{N−1} uses the leading (N−2)×(N−2) block of the same R. The step is the
largest t in [1, 20] (geometric scan by 1.02) such that:
- ‖P_N(t) − P_{N−1}(t)‖ ≤ tol_P ‖P_N(t) − y_0‖; the norms are computed from R, without
  vector operations;
- D_{N−1} and D_{N−2} stay positive on [0, t].

Safeguard: the Padé point must be inside the cones, with μ > 0 and s ≥ 0, and its homotopy
residual must be at most 10 times that of the polynomial point (+1e−13 ‖x‖). Otherwise t is
brought back towards 1 (t ← 1 + (t − 1)/2, at most 8 times), and then the polynomial step is
used. dμ/da at the end of the step, for the test of the turning points, is a central
difference of the Padé μ.

Without the residual safeguard, tol_P = 1e−10 failed on one problem and 1e−8 on four (the
step jumps to another branch). With it, every tolerance from 1e−12 to 1e−6 solves the five
problems:

| problem | polynomial: steps (roll-backs) | Padé 1e−12 | Padé 1e−6 | mean t at 1e−6 |
|---|---|---|---|---|
| nc 684 | 374 (23) | 190 (11) | 146 (10) | 2.9 |
| nc 961 | 452 (28) | 216 (13) | 157 (11) | 3.2 |
| nc 1017 | 452 (29) | 215 (13) | 159 (10) | 3.1 |
| nc 1121 | 596 (29) | 283 (16) | 213 (12) | 3.1 |
| nc 1369 | 697 (45) | 308 (23) | 223 (19) | 3.4 |

The QR (about 2 N² vector operations) and the residual checks make a step 20 to 40 % more
expensive.

**Implementation** (`gfc3d_ipm_anm.c`, `anm_pade_build`, `anm_pade_eval`): as above; the
Padé step needs a degree ≥ 4, and the solver prints at verbose ≥ 1 the number of Padé steps,
of shortened ones and their mean length. On the Mac (polishing off, tol 1e−8), against the
former step (polynomial, refined solves): BoxStacks-ndof-450-nc-109-3 116 steps against 180
(0.16 s against 0.36 s, both stop at 6.2e−7 without polishing), Spheres-ndof-12000-nc-1021
125 against 272 (2.7 s against 8.9 s). The IPM test collections pass.

### Roll-backs

Besides the roll-backs at a change of monotony of μ(a) (needed to go through the turning
points) and when a step leaves the cones or s < 0, the ANM rolls back periodically: every 10
steps while the error is above 1e−5, then every 50. The periodic roll-back undoes the last
step, brings the previous point back to the central path (fixed-μ IPM) and resets R0. Three
alternatives were tried (scratch copy `/scratch/vincent/claude/anm_corr`, switch `ANM_CORR`),
with the Padé step, polishing off, tol 1e−8: B, R0 reset through every end point (no
correction); C, in-place correction (fixed-μ IPM, R0 reset, no step undone) when the relative
homotopy residual |R(x) − μ(F + R0)|∞ / (μ max(2, |R0|∞)) exceeds 1e−4 or 1e−6; D, no periodic
roll-back and no correction. Steps (roll-backs), time on the Mac:

| problem | A: periodic (default) | B | C 1e−4 | C 1e−6 | D |
|---|---|---|---|---|---|
| Chute nc 684 | 152 (11), 2.9 s | 169, 2.7 s | 139 (0), 3.0 s | 140 (0), 3.6 s | 149 (3), 2.5 s |
| Chute nc 961 | 161 (11), 4.2 s | 270, 5.9 s | 202, 5.9 s | 209, 7.0 s | 243 (4), 5.4 s |
| Chute nc 1017 | 162 (10), 4.6 s | 213, 5.1 s | 171, 5.3 s | 186, 7.2 s | 195 (4), 4.7 s |
| Chute nc 1121 | 231 (13), 6.6 s | 301, 7.7 s | 237, 8.5 s | 225, 10.9 s | 270 (6), 7.1 s |
| Chute nc 1369 | 238 (21), 9.6 s | fails (1.8e−2) | 267, 10.9 s | 270, 13.5 s | 295 (12), 10.5 s |
| Spheres nc 1021 | 125 (10), 4.1 s | 237, 6.4 s | 195, 5.4 s | 170, 4.9 s | 217, 5.6 s |
| Capsules nc 100 | 87 (1.4e−7) | 140 | 60 | 61 | 88 |
| BoxStacks nc 109 | 116 (6.2e−7) | 80 (1.2e−5) | 77 (6.2e−7) | 72 (6.2e−7) | 125 |
| LMA_block nc 544 | 47, 175 s | 18, 58 s | 17, 80 s | 17, 126 s | 47, 152 s |

The periodic roll-backs are kept: they give the fewest steps and the shortest times on Chute
and Spheres. Without them (D) the ANM still converges, with 20 to 75 % more steps. Resetting
R0 at each step (B) lets the path drift (nc 1369 fails). The residual-triggered correction (C)
is better on the problems with a smooth path (Capsules: 60 steps and 1e−8 reached; BoxStacks;
LMA_block: 17 steps instead of 47, 2.2 times faster, each step costing about 4 s on this FEM
problem) and worse on Chute (15 to 65 % slower): a candidate option for FEM problems.

**Degree.** With refinement, a lower degree is slower: 4 and 6 do not reach the end in 5000
steps; 10 takes 2786 to 4441 steps; 15 takes 864 to 1694; 25 takes 374 to 697. Without
refinement an order costs about 1/30 of a factorization (instead of 1/8), so a higher
degree could pay off. Not tested yet.

### Pseudo-arclength predictor–corrector on the same homotopy

G(x, μ) = R(x) − μ(F + R0) = 0 is followed with:
- **predictor:** the unit tangent (t_x, t_μ), from J t_x = (F + R0) t_μ;
- **corrector:** chord Newton on the bordered system, with J factorized at the predicted
  point, at most 4 iterations, contraction ratio ≤ 0.1. The point is accepted when
  ‖G‖ ≤ 0.1 μ, after at least one corrector step. The corrector is damped (fraction 0.95 to
  the boundary of the cones) and rejected below a damping of 1e−8.
- **step control:** h grows by 1.5 after an acceptance and is halved after a rejection.
  Every 3 rejections the point is re-centred: refinement at fixed μ, R0 reset through the
  point, new tangent.

**Smoothing** s² = ‖u_T‖² + c μ^p. With p = 1 it fits in R0; with p = 2 it is explicit in R,
and ∂G/∂μ gets the term 2cμ on the s rows.

Results on the five problems, without polishing:
- **Unsmoothed:** it reaches μ ≈ 1e−14 but grinds (up to 5000 steps); nc 1369 diverges.
- **p = 1, c = 1:** 57 to 112 steps, 74 to 149 factorizations, 4 to 20 s. It stops at about
  5e−6, which is the bias √(cμ) of the smoothing at its last μ.
- **p = 2, c = 1:** 104 to 198 steps, 146 to 288 factorizations. It stops at 1.6e−6 to
  1e−5. The floor is no longer the smoothing but the end of the path, where the degenerate
  contacts are only √μ-accurate. 100 NSN iterations reach 1e−8 only on nc 1369.

So the predictor–corrector is 10 to 30 times cheaper than ANM on the bulk of the path, and
cannot finish it.

### Hybrid: predictor–corrector for the bulk, ANM for the end

1. **Bulk:** the predictor–corrector (p = 2, c = 1) runs from the IPM starting point until
   the error is ≤ 1e−6 or μ ≤ 1e−9 (`ANM_PC_MU_END` relative to μ0 = 32.7).
2. **Checkpoints:** it keeps 8 of its points, spaced in μ (a new one when μ has dropped by a
   factor 3), plus the initial point.
3. **Stagnation:** it stops after 10 re-centrings or 600 steps.
4. **Hand-over:** ANM starts from the end point of the predictor–corrector, or, after a
   failure or a stagnation, from the newest checkpoint with μ at least 10 times larger. The
   older checkpoints are refined and become ANM's roll-back history. At the hand-over the
   smoothing is switched off, the point is refined at fixed μ, and R0 is reset through it
   (R0 += G(x, μ)/μ), exactly as after a roll-back.
5. **Retries:** if ANM fails, it restarts from the next older checkpoint with μ at least 3
   times larger, down to the initial point (that is, plain ANM).

Three earlier versions of the hand-over failed on the 175 problems, each in its own way
(34 failures in the first 101 problems). The fixes:
- a hand-over from a point where ANM makes no progress (μ ≈ 3e−11) → retries, and the
  hand-over at μ = 1e−9;
- a predictor–corrector stuck for 5000 steps (nc 1408) → the stagnation stop;
- checkpoints every 10 steps, all within a factor 10 of the failure point (nc 1436) →
  checkpoints spaced in μ.

With the hand-over at μ = 1e−9, ANM finishes in 18 to 70 series steps on the five problems.

### Results

Same batch, polishing on, 5 problems (time / steps / roll-backs; every run ≤ 1e−8):

| problem | GFC3D_IPM_ANM | ANM, no refinement, Padé 1e−6 | hybrid | hybrid, no refinement, Padé 1e−6 |
|---|---|---|---|---|
| nc 684 | 25.4 s / 374 / 23 | 7.0 s / 146 / 10 | 6.7 s / 163 / 1 | 3.9 s / 139 / 1 |
| nc 961 | 49.0 s / 452 / 28 | 13.6 s / 157 / 11 | 19.4 s / 182 / 1 | 6.8 s / 143 / 1 |
| nc 1017 | 54.8 s / 452 / 29 | 16.6 s / 159 / 10 | 32.9 s / 264 / 5 | 17.6 s / 172 / 2 |
| nc 1121 | 74.3 s / 596 / 29 | 23.7 s / 213 / 12 | 31.6 s / 238 / 1 | 19.0 s / 242 / 1 |
| nc 1369 | 119.3 s / 697 / 45 | 35.5 s / 223 / 19 | 32.6 s / 231 / 0 | 16.5 s / 218 / 1 |

These hybrids hand over at μ ≈ 3e−11. The final version (hand-over at μ = 1e−9, robust
hand-over, no refinement, Padé 1e−6) takes 2.8 to 35 s on these five problems and on the
three problems the earlier hybrid failed (nc 979, 1408, 1436), with no retry.

175 Chute problems, 1800 s per problem, final version but with the hand-over at μ ≈ 3e−11
(the run was stopped after 107 problems to switch to μ = 1e−9):
- 78 solved, against 64 for GFC3D_IPM_ANM on all 175;
- 15 problems that ANM does not solve (nc 2657 to 3852), 1 lost;
- on the 63 problems that both solve, a median 8.4 times faster (1.9 to 23.6 times) and 2.9
  times fewer steps;
- time on the solved problems grows like nc^2.7 (ANM: nc^3.5);
- 19 failures, all on large problems (nc 1900 to 4130), after a median of 3290 steps; 10
  timeouts.

Full run with the hand-over at μ = 1e−9 (`ipm_stall/b175_IPM_HYB2.h5`), against
GFC3D_IPM_ANM with its former step (polynomial, refined solves):
- 78 solved (nc 130 to 3852, median 14 s, at most 1226 s), 24 failed (nc 1900 to 5922), 73
  timeouts (nc ≥ 3482): the hand-over at μ = 1e−9 is cheaper but solves no more problems;
- on the 63 problems both solve, 8.6 times faster in the median (2.3 to 23 times), 3.1 times
  fewer steps; but most of this gain comes from the Padé step and the solves without
  refinement, which the hybrid uses after the hand-over (see below);
- 15 problems that ANM does not solve, 1 lost (nc 1900: 1.5e−5 after 83 s, against 8.3e−9 in
  816 s for ANM); 79 solved by one or the other;
- 13 of the 24 failures stop at the 5000-step limit; the predictor–corrector often stagnates
  and hands over at a large μ (1e−3), from which ANM does not finish; two end just above the
  tolerance (nc 3271: 2.2e−8, nc 3278: 1.1e−8).

<a id="ipm-chute-comparison"></a>

### Comparison of the IPM solvers with their defaults (2026-12-17)

fclib-bench `make gfc3d-ipm-compare` (`presets/gfc3d_ipm.json`, `presets/gfc3d_ipm_hybrid.json`;
the hybrid runs in a copy of the numerics library built by `hybrid/build_hybrid.py`, the
prototype in place of `gfc3d_ipm_anm.c`), Siconos `824e681f7` on the workstation, 175 Chute
problems, tol 1e−8, error per vector, NSN polishing on, 1800 s per problem, 32 runs at once
(results in `fclib-bench/results/gfc3d_ipm/`):

| solver | solved | failed | timeout | median time of the solved |
|---|---|---|---|---|
| hybrid (prototype) | 78 | 26 | 71 | 14.6 s |
| GFC3D_IPM_ANM (Padé, no refinement) | 70 | 67 | 38 | 9.2 s |
| GFC3D_IPM_SNM_PROX | 35 | 51 | 89 | 26.8 s |
| GFC3D_IPM_SNM | 25 | 150 | 0 | 0.33 s |
| GFC3D_IPM_FP | 19 | 156 | 0 | 1.2 s |
| GFC3D_IPM_SNM_WR | 0 | 175 | 0 | – |

- With the Padé step, GFC3D_IPM_ANM solves 70 problems instead of 64, and ends its runs
  instead of timing out: 67 failures, after a median of 408 s and 751 steps at an error of
  8.6e−5, and 38 timeouts, all above 4000 contacts. Two failures end just above the
  tolerance (nc 1068: 4.1e−8, nc 1900: 3.1e−8).
- On the 67 problems both solve, ANM with Padé is as fast as the hybrid: time ratio
  ANM/hybrid 0.91 in the median (0.29 to 4.7). The hybrid solves 11 more (nc 1068 to 3852),
  ANM 3 that the hybrid does not (nc 2750, 3015, 3686).
- The hybrid gives the same 78 as with the scratch library: the result does not depend on
  the NSN polishing of the installed branch.
- 81 problems are solved by at least one IPM, all with nc ≤ 3852.
- GFC3D_IPM_SNM and FP stop early (median 0.3 s and 1.2 s on the solved ones) and solve
  little; SNM_PROX solves more but slowly; SNM_WR (on the reduced problem) solves none.

The hybrid is therefore worth porting for its robustness (11 more problems), not for its
speed; the Padé step already gave most of the speed-up.

### Open points

- Analyse the failures of the hybrid on the large problems, and the early stops of
  GFC3D_IPM_ANM (67 failures at 8.6e−5 in the median: stuck test or step limit).
- A cheaper Padé step: fewer terms in the QR, one residual check on a bisected t.
- Series degree above 25, now that the solves are cheap.
- Smoothing in the ANM series itself, with the slack ξ² = μ (μ = ξ² keeps the system
  quadratic; cμ² is then quadratic in (x, μ)). It would make the path smooth in ξ at the
  end, where it behaves like √μ.
- A smaller Newton system: elimination of u, s and r contact by contact, Schur complement on
  v. Done (option, 2026-12-21): [Newton systems reduced to v](#ipm-anm-schur).
- Residual-triggered correction instead of the periodic roll-backs, as an option for FEM
  problems (see "Roll-backs").
- The hybrid is ported (below); open: make it the default after looking at its Spheres
  timeouts, and try it with the systems reduced to v.

### Port of the hybrid (2026-12-20)

`gfc3d_ipm_anm.c`, `iparam[SICONOS_FRICTION_3D_IPM_ANM_IPARAM_PATH_FOLLOWING]` (28): `ANM` (0,
default) or `HYBRID` (1): the pseudo-arclength predictor–corrector of the prototype
`anm_pade3/anm_pc.c` (chord Newton corrector, s rows smoothed by s² = |u_T|² + c μ²,
checkpoints spaced in μ), then the ANM series from its end point, with retries from older
checkpoints. The environment variables of the prototype became options:

| prototype | option | default |
|---|---|---|
| `ANM_PC`, `ANM_HYBRID` | iparam PATH_FOLLOWING (28) | ANM |
| `ANM_SMOOTH_C` | dparam PC_SMOOTHING (19), c of c μ² | 1 |
| `ANM_PC_SWITCH` | dparam PC_SWITCH_ERROR (17): hand-over at this error | 1e−6 |
| `ANM_PC_MU_END` | dparam PC_MU_END (18): hand-over at μ < this × μ0 | 3.06e−11 |
| — | iparam PC_STEPS (29): output, steps of the predictor–corrector | |

`ANM_SMOOTH_P` (the power of μ) is fixed at 2 and `ANM_FROZEN_S` (a check) is not ported.
Same iterates as the prototype except the Padé step; plain ANM unchanged bit for bit. Test:
`test_ipm_snm_gfc3d_1.c` (HYBRID with the systems reduced to v).

FCLIB `Global/siconos` (1106 problems), tol 1e−8, timeout 300 s (Chute 1200 s), Linux
workstation, solved:

| class | ANM | HYBRID |
|---|---|---|
| BoxStacks (16) | 16 | 16 |
| Capsules (200) | 163 | 198 |
| Chute (175) | 68 | 78 |
| KaplasTower (200) | 195 | 200 |
| LMA_block (25) | 15 | 16 |
| PrimitiveSoup (190) | 155 | 155 |
| Spheres (200) | 157 | 147 (51 timeouts against 37) |
| Spheres1mm (54) | 1 | 0 |
| Spheres1mmScaled (46) | 11 | 17 |
| total | 777 | 827 |

HYBRID solves 50 more problems, mostly on Capsules, Chute and Spheres1mmScaled; it loses
Spheres by timeouts, where the predictor–corrector takes more steps.


<a id="rescaling"></a>

## Rescaling of the problem by the driver (2026-12-20)

`iparam[SICONOS_FRICTION_3D_IPARAM_RESCALING]` (3): NO, SCALAR, BALANCING_M, BALANCING_MH,
BALANCING_MHHT (`gfc3d_balancing.c`). It is applied by `gfc3d_driver` only
(`gfc3d_solve_rescaled`), for GFC3D_NSN_AC, GFC3D_IPM_FP and GFC3D_ADMM; a direct call of a
solver ignores it (GFC3D_ADMM rescaled the problem itself before). The driver rescales, runs
the solver, goes back to the original variables and recomputes the error on the original
problem with the error function the solver stops on:

- the reported error (dparam RESIDU) and info are those of the original problem. Before, the
  difference was only printed: IPM_FP with BALANCING_MHHT reported convergence at errors up
  to 1.1e−4 for a tolerance of 1e−4;
- GFC3D_ADMM with `ADMM_IPARAM_UPDATE_S` = NO solves the associated convex problem: its
  error is `gfc3d_compute_error_convex`, not the Coulomb error (which gave failures at 5e−2
  on converged runs of the test collection);
- when the solver converged on the rescaled problem but the original error is above the
  tolerance, the warm-started solvers (GFC3D_NSN_AC, GFC3D_ADMM) run again from their last
  point, with the tolerance multiplied by 0.5 × min(err_rescaled / err_original, 1), at most
  3 runs in all within iparam MAX_ITER (ITER_DONE is their sum). IPM_FP is not warm-started:
  one run.

Without rescaling (the default) nothing changes.

<a id="existence"></a>

## Existence check of a global friction-contact problem (`gfc3d_check_existence`)

`numerics/src/FrictionContact/gfc3d_existence.{h,c}` (2026-12-14) checks numerically the
sufficient condition for the existence of a solution of a 3D global friction-contact problem
(M v = H r + q, u = Hᵀ v + b, Coulomb's law with De Saxcé's change of variable), and
measures how far a problem is from violating it. It is a diagnostic function, not a solver
(no solver id). Python: `GlobalFrictionContactProblem.check_existence(...)` returns a dict;
`siconos_fclib_bench analyze` runs it on FCLIB classes (`FCLIB_BENCHMARK.md`).

### Condition and its alternative

With M symmetric positive definite, a solution exists when some velocity v separates every
contact strictly in the sense of the dual Coulomb cones:

    ∃ v :  Hᵀ v + b ∈ int K*,     K* = Π_c { u : u_N ≥ μ_c ‖u_T‖ }.

By conic duality (Gordan–Stiemke type alternative) it fails exactly when there is a
**self-stress**: contact forces r ∈ K = Π_c { r : μ_c r_N ≥ ‖r_T‖ } (Coulomb's cone, of
which K* is the dual: y_N x_N + y_Tᵀ x_T ≥ (y_N − μ‖y_T‖) x_N ≥ 0 for x ∈ K, y ∈ K*), r ≠ 0, with

    H r = 0   and   bᵀ r ≤ 0,

forces in equilibrium without load that the gaps do not release (with b = 0: a jammed
packing, e.g. a sphere between two parallel walls, or in a wedge when μ ≥ cot θ).

### Margin problem

Friction scaling P = diag(1, μ_c, μ_c) per contact (the `P_mu` of `gfc3d_ipm_fp.c`): the cones
become Lorentz cones L, e = (1, 0, 0) per contact: u ∈ K* ⇔ P u ∈ L, and r ∈ K ⇔ r = P s with
s ∈ L (the multiplier s of the scaled constraint gives r = P s, and sᵀ(P u) = rᵀ u). The margin

    η = max { t : P (Hᵀ v + τ b) − t e ∈ L,  vᵀ M v + β τ² ≤ 1,  τ ≥ 0 }

is the largest uniform normal separating speed (in the scaled cone) reachable with unit
"kinetic energy". η > 0 if and only if the condition holds: τ > 0 at the optimum means that
v/τ separates for b itself; τ = 0 that Hᵀ v ∈ int K* (the condition then holds for every b).
η = 0 means jammed. β = ‖P b‖² / σ² makes τ b comparable to Hᵀ v, with σ the largest singular
value of M^{-1/2} H P (power iteration with solves on M); the relative margin η_rel = η / σ is
in [0, 1] (1: one contact, or orthogonal contacts without friction coupling).
`homogeneous = 1` ignores b (τ = 0): the condition for b = 0, which implies it for every b.

The interior point method solves the equivalent homogenized convex QP

    min ½ vᵀ M v + ½ β τ² − t   s.t.   u = G v + τ g − t e ∈ L,   τ ≥ 0,
    G = P Hᵀ, g = P b,

whose optimum is t = η², ‖(v, τ)‖ = η (homogeneity of degree 2 against 1). Its KKT system

    M v = Gᵀ r,   β τ = gᵀ r + κ,   eᵀ r = 1,   u ∘ r = 0,   τ κ = 0,   r ∈ L,   κ ≥ 0,

has the multiplier r, normalized by Σ r_N = 1: at η = 0 it is the self-stress certificate
(in the original variables P r).

### Link with the condition of Acary, Cadoux, Lemaréchal, Malick (2011)

V. Acary, F. Cadoux, C. Lemaréchal, J. Malick, *A formulation of the linear discrete Coulomb
friction problem via convex optimization*, ZAMM 91(2), 2011, prove existence under

- (A) ∃ v : Hᵀ v + b ∈ int K*.

Its alternative is

- (B) ∃ r ∈ K, r ≠ 0 : H r = 0, bᵀ r ≤ 0 (self-stress).

**Exactly one of (A), (B) holds.**
(B) ⇒ not (A): for r ∈ K∖{0} and y ∈ int K*, rᵀ y > 0 (a ball around y stays in K*), while
rᵀ(Hᵀ v + b) = (H r)ᵀ v + bᵀ r = bᵀ r ≤ 0.
not (A) ⇒ (B): the affine set {Hᵀ v + b} and the open convex cone int K* are disjoint; a
separating hyperplane gives r ≠ 0, α with rᵀ y ≥ α ≥ rᵀ(Hᵀ v + b) for every y ∈ int K* and
every v. A linear function bounded below on a cone is ≥ 0 on it: r ∈ K** = K and α ≤ 0; an
affine function of v bounded above is constant: H r = 0; then bᵀ r ≤ α ≤ 0.
Homogeneous version: (A₀) ∃ v : Hᵀ v ∈ int K*, alternative (B₀) without the sign of bᵀ r.
(A₀) implies (A) for every b, since int K* is an open cone (Hᵀ(λv) + b ∈ int K* for λ large).

**Role of (A) in their proof.** De Saxcé's law u + μ‖u_T‖ e ∈ K* is written as a fixed point
of convex problems with a shift s = (μ_c ‖u_T,c‖)_c ≥ 0:

    min ½ vᵀ M v − qᵀ v   s.t.   Hᵀ v + b + s e ∈ K*.

As e ∈ K* and int K* + K* ⊂ int K*, the v of (A) is a Slater point of every subproblem,
uniformly in s: strong duality, multipliers r ∈ K (the reactions) bounded independently of
s, hence a compact convex set for the fixed-point theorem. (A) is sufficient, not necessary:
under (B) a solution may still exist, with r typically non-unique along the self-stress
(IPM_FP solves 15 of the 48 jammed Spheres1mm problems, below).

**The margin is the quantitative version of the alternative.** For y in the scaled space,
max { t : y − t e ∈ L } = min_c (y_N − ‖y_T‖) = min { sᵀ y : s ∈ L, eᵀ s = 1 }. Hence

    η = max_{(v,τ) ∈ E} min_{s ∈ S} sᵀ(G v + τ g),
    E = { vᵀ M v + β τ² ≤ 1, τ ≥ 0 },  S = { s ∈ L, eᵀ s = 1 },  G = P Hᵀ,  g = P b.

The function is bilinear, E and S are convex and compact (L is pointed): by Sion's minimax
theorem max and min commute, and the inner maximum is, by Cauchy–Schwarz in the norms of M
and β, √(‖Gᵀ s‖²_{M⁻¹} + max(gᵀ s, 0)² / β). With r = P s (r ∈ K, Σ r_N = 1, Gᵀ s = H r,
gᵀ s = bᵀ r):

    η = min { √(‖H r‖²_{M⁻¹} + max(bᵀ r, 0)² / β) : r ∈ K, Σ_c r_N = 1 }.

The minimum is attained, so η = 0 ⇔ (B), η > 0 ⇔ (A). η is the distance, in the norm of M⁻¹,
from the normalized admissible force systems to equilibrium without load (a Renegar-type
distance to ill-posedness). The bounds of the method are the two sides of this minimax: any
(v, τ) ∈ E gives η_lower, any r gives η_upper (weak duality), whence a valid bracket at every
iteration; at η = 0 the minimizing r is the self-stress of (B).

### Role of M

(A) and (B) do not involve M: whether a problem is jammed depends only on H, b and μ.
M enters at three places.

- **The existence theorem.** With M symmetric positive definite, each convex subproblem
  above has a unique, bounded v depending continuously on s, as the fixed-point argument
  needs. With M only positive semidefinite (free rigid modes, quasi-statics), ½ vᵀ M v − qᵀ v
  may be unbounded below along ker M, whatever (A): existence then needs a further condition
  on q and the rigid modes (no free motion v ∈ ker M with Hᵀ v ∈ K* along which the load does
  positive work, qᵀ v > 0). For M nonsymmetric with a positive definite symmetric part the
  problem is no longer a sequence of QPs, but each subproblem is a strongly monotone affine
  variational inequality with a unique solution, continuous in s: the same fixed-point
  argument applies, with the same (A).
- **The normalization of η.** The energy ellipsoid E is bounded and the norm ‖·‖_{M⁻¹} defined
  only if M is positive definite. With M singular, a v ∈ ker M with Hᵀ v ∈ int K* makes η
  infinite (a rigid mode separating every contact for free), and ‖H r‖_{M⁻¹} is undefined. The
  status (A)/(B) is unchanged by another symmetric positive definite matrix in place of M;
  only the value of η, and the speed of the method, change. This is why the nonsymmetric M
  of Capsules or Chute is replaced by its symmetric part: it gives the same status.
- **The computations.** The method factorizes M (Cholesky: σ, the upper bound ‖H r‖_{M⁻¹}, and
  the check of positive definiteness, which is the failure reported when it does not hold).

### Interior point method

Primal–dual, infeasible start (v = 0, t = 0, τ = 1, u = σ e, r = e / nc, κ = 1), Nesterov–Todd
scaling per cone (W symmetric, W r = W⁻¹ u = λ; formulas of L. Vandenberghe, *The CVXOPT
linear and quadratic cone program solvers*, 2010, §4.3: W = β_c(2 w wᵀ − J) with
w = (w̄ + e)/√(2(w̄₀ + 1)); taking w̄ itself gave a non-matching scaling that converged slowly
or not at all), Mehrotra predictor–corrector (σ_c = (μ_aff/μ)³), step 0.99 of the distance to
the boundary.

Newton system: eliminating du and dr = W⁻¹ z − W⁻² du leaves, on (dv, dτ, dt),

    [ M + Gᵀ W⁻² G    Gᵀ W⁻² g             −Gᵀ W⁻² e ] [dv]
    [      ·          β + κ/τ + gᵀ W⁻² g   −gᵀ W⁻² e ] [dτ]  = rhs.
    [      ·               ·                eᵀ W⁻² e ] [dt]

The v block N = M + B Bᵀ, B = H P W⁻¹ (the Schur complement on v of GFC3D_IPM_FP), is
factorized by CHOLMOD (CSparse Cholesky without CHOLMOD); the (τ, t) border is eliminated
with two more solves and a 2×2 Schur complement. One factorization per iteration, shared by
the predictor and the corrector, each followed by one step of iterative refinement on the
linearized KKT residuals (N is ill-conditioned near the boundary of the cones). M enters by
its symmetric part (M − Mᵀ is reported: up to 4e-4 relative on the Capsules problems).

### Rigorous bracket and stopping

The KKT residuals are not a good stopping test here: when η is small, t = η² is small and a
duality gap that looks converged (1e-8 relative to σ) still leaves η wrong by percents
(Chute-5111: 2 %). Each iteration therefore computes two bounds valid for any iterate
(up to round-off):

- lower: the current (v, τ) has margin t_v = min_c (u_N − ‖u_T‖), u = G v + τ g; scaled to
  unit energy, η ≥ t_v / √(vᵀ M v + β τ²) (when t_v > 0);
- upper: for any r ∈ L with eᵀ r = 1, rᵀ(G v + τ g − t e) ≥ 0 gives
  t ≤ rᵀ G v + τ gᵀ r ≤ √(‖Gᵀ r‖²_{M⁻¹} + max(gᵀ r, 0)² / β) at unit energy
  (Cauchy–Schwarz on (v, √β τ)); with b = 0 or `homogeneous`, η ≤ ‖H P r‖_{M⁻¹}.

The best bounds and their (v, r) are kept. The method stops when the bracket decides:
η_upper ≤ eta_tol σ (jammed; default eta_tol 1e-8), or η_lower > eta_tol σ and
η_upper − η_lower ≤ bracket_tol η_upper (default 1e-6); also when the KKT residuals are
≤ tol (1e-8) with complementarity at round-off, when the bracket has not shrunk by 10 % in
10 iterations, at max_iter (100), or on a numerical failure (an iterate leaving the cones).
When the Cholesky factorization of N fails (ill-conditioned near the boundary), its diagonal
is shifted by 1e-14, 1e-12, … 1e-6 times its largest entry: any direction is admissible,
since the bounds hold for every iterate. The status comes from the bracket
only: STRICTLY_FEASIBLE if η_lower > eta_tol σ (the returned v is the witness),
JAMMED if η_upper ≤ eta_tol σ (the returned r is the certificate, ‖H r‖_{M⁻¹}/σ ≤ eta_tol),
UNDECIDED otherwise. Result fields: η (midpoint), η_rel, both bounds, σ, β, τ, v (unit
energy), r (original variables, Σ r_N = 1), ‖H r‖_{M⁻¹}/σ, bᵀ r, support (contacts with
r_N > 1e-6 max r_N: the size of the jammed cluster), iterations, residuals.

### Validation

`test_gfc3d_existence` (ctest): one sphere (M = m I, contact frames as columns of H) on a
plane (η = 1/√m), between two parallel planes (jammed, r_N = (½, ½)), in a wedge with normals
tilted by θ = 60° (η = (cos θ − μ sin θ)/√m for μ = 0.3 < cot θ; jammed for μ = 0.8), between
two planes with open gaps b_N = (1, 1) (η = 1 with τ = 1, v = 0).

Reference: the same SOCP written directly for MOSEK 11 (Fusion, script
`/scratch/vincent/claude/ipm_la/existence/mosek_ref.py`: max t, ‖(Fᵀ v, √β τ)‖ ≤ 1 with M = F Fᵀ).
FCLIB `Global/siconos` problems, η (absolute):

| problem | MOSEK η | gfc3d_check_existence [η_lower, η_upper] | it | time |
|---|---|---|---|---|
| BoxStacks-31-0 | 1.811608e-1 | [1.811608e-1, 1.811608e-1] | 6 | 0.00 s |
| Spheres-3045-8393 | 2.255261e-3 | [2.255264e-3, 2.255265e-3] | 19 | 0.33 s |
| Spheres1mm-2873-1 | 2.2e-8 (jammed) | jammed, η_upper/σ = 5.1e-9, support 4 | 21 | 0.84 s |
| Spheres1mmScaled-4432-21 | 2.500085e-2 | [2.500133e-2, 2.500134e-2] | 18 | 1.95 s |
| Chute-3278 | 4.148541e-3 | [4.148571e-3, 4.148575e-3] | 22 | 0.20 s |
| Chute-5111 | 8.932795e-4 | [8.932791e-4, 8.932798e-4] | 27 | 0.98 s |
| KaplasTower-494-2533 | 1.218797e-2 | [1.218797e-2, 1.218798e-2] | 17 | 0.03 s |
| LMA_block-544-1 | 1.771881e-3 | [1.771886e-3, 1.771887e-3] | 13 | 4.7 s |

MOSEK's support on Spheres1mm-2873-1 is the same 4 contacts. MOSEK's values are below the
rigorous lower bound by 1e-6 to 2e-5 relative on Spheres, Spheres1mmScaled and Chute-3278
(its own accuracy, default tolerances). LMA_block's time is the product B Bᵀ (n = 14321).

Findings: the hard problems of the ADMM study ([GFC3D_ADMM](#admm)) Chute-3278/5111 and
Spheres1mmScaled-4432-21/4489-114 satisfy the condition (η_rel = 2.4e-4, 4.9e-5, 4.3e-4,
4.1e-4: small but clear margins); Spheres1mm-2873-1 does not: four contacts carry a
self-stress, so no solution needs to exist and its failures are not the solvers' fault.

### FCLIB `Global/siconos` (1106 problems, 2026-12-14)

`siconos_fclib_bench analyze` (results `/scratch/vincent/claude/ipm_la/existence/
analysis_global_siconos.h5`): every problem of BoxStacks, Capsules, Chute, KaplasTower,
LMA_block, PrimitiveSoup, Spheres and Spheres1mmScaled satisfies the condition; Spheres1mm:
48 jammed (self-stress supported by 0.1–3.7 % of the contacts), 4 undecided with
η_upper/σ ≤ 1.7e-8 (jammed up to round-off: the bracket stagnates there), 2 strictly
feasible (η_rel 3.3e-4 and 8.1e-3, the two smallest). About 2 s per Spheres problem.

Correlated with the `gfc3d` benchmark of 2026-12-12 at 1e-8 (`siconos_fclib_bench correlate`,
solved / problems):

| class, η_rel | ADMM | IPM_ANM | IPM_FP | IPM_SNM | NSGS | NSGS_WR | NSN_AC |
|---|---|---|---|---|---|---|---|
| Chute, [1e-4, 1e-2) (82) | 29 % | 55 % | 17 % | 29 % | 13 % | 13 % | 5 % |
| Chute, [1e-6, 1e-4) (93) | 1 % | 2 % | 0 % | 1 % | 0 % | 0 % | 0 % |
| Spheres1mm, jammed (48) | 0 % | 4 % | 31 % | 2 % | 0 % | 0 % | 0 % |
| Spheres1mmScaled, [1e-4, 1e-2) (46) | 50 % | 7 % | 24 % | 11 % | 26 % | 26 % | 4 % |

On Chute the margin separates the solvable problems from the others: below η_rel = 1e-4
almost nothing converges. The condition is only sufficient: IPM_FP still finds a solution
of 15 jammed Spheres1mm problems (b = 0 there; the solution, if any, is then not unique in r:
any multiple of the self-stress can be added).

#### Why the Chute margins are small

The Chute problems come from `fclib-scripts/siconos/Global/Chute/chute_con_rocas-MoreauJeanGOSI.py`
(6400 polyhedral rocks, Bullet multipoint contacts, MoreauJeanGOSI, h = 1e-4, θ = 1, Newton
impact law with μ = 1, e = 0.01). Three features of the script show in the analysis:

- **μ = 1 is a wedging threshold of the hopper.** A grain touching two walls whose inward
  normals make an angle α can carry a self-stress when α ≥ 180° − 2 atan μ, i.e. 90° for
  μ = 1. The lower channel has vertical end walls (normals ±x, `rear_down` and its opposite)
  and an inclined floor (`left_down`, normal (0, 0.269, 0.963)): their corners are exactly at
  90°. Varying μ on two problems:

  | problem | μ = 0.5 | 0.8 | 0.9 | 1.0 | 1.1 | 1.2 |
  |---|---|---|---|---|---|---|
  | Chute-3278, η_rel | 7.3e-4 | 4.5e-4 | 3.7e-4 | 2.4e-4 | jammed (6 contacts) | jammed (8) |
  | Chute-5111, η_rel | 2.3e-4 | 1.2e-4 | 9.2e-5 | 4.9e-5 | jammed (60) | jammed (70) |

  At μ = 1.1 the certificate of Chute-3278 is two single grains (bodies 23 and 344), each in a
  corner between an end wall and the floor, with three contacts and |r_T| ≈ 0.86–0.97 μ r_N.
  At μ = 1 the force balance of such a grain is exactly on the boundary of the cones, and only
  the moment balance at the multipoint contacts keeps the margin positive.
- **Rocks are small and light** (mass 0.046 kg, inertia ~1e-5 kg m²): the rotational part
  dominates σ = ‖M^{-1/2} H P‖, so η_rel is small for every Chute problem (≤ 7e-4 even at μ = 0.5).
- **M is nonsymmetric in the rotational blocks only** (up to 1.7 % of a block): MoreauJeanGOSI, through MoreauJeanOSI,
  builds W = I − hθ ∂(wrench)/∂(twist) (`computeIterationMatrix_NewtonEuler`), and the Jacobian
  of the gyroscopic term ω × Iω is not symmetric. All Chute problems need b (τ > 0), which
  holds the restitution term e u_N; it raises the margin only slightly (Chute-3278:
  η_rel 2.0e-4 with b = 0, 2.4e-4 with b).

### Restitution term of MoreauJeanGOSI (2026-12-14, corrected 2026-12-15)

**Where b comes from.** For the impact laws, `MoreauJeanGOSI::NonSmoothLawContributionToOutput`
adds b_N = e_n y_k,N (and b_T = e_t y_k,T when e_t > 0; `_NSLEffectOnFreeOutput` of
`MoreauJeanOSI`), y_k being the last output in memory. That output is computed at the
beginning of every step, after the contact detection: `TimeStepping::advanceToEvent` calls
`Simulation::initialize` (`updateWorldFromDS`, then `updateInteractions`: the interaction
manager creates interactions and, with Bullet, moves the contact points and normals of the
existing ones), then `newtonSolve` → `initializeNewtonSolve` →
`TimeStepping::updateAndSwapAllOutput`, which recomputes the Jacobians (`computeJach`) and the
outputs y = C v_k of every interaction and swaps them into memory. The output of the end of the
previous step (`updateOutput` after `updateState`) is overwritten there. Hence, for the one-step
integrators, y_k = C v_k with the very contact matrix C assembled in H, Bullet included:

    b_N = e_n H_Nᵀ v_k,   b_T = e_t H_Tᵀ v_k.

Checked to the last bit: `TimeSteppingSchemesTest::cubeFrictionMoreauJeanGOSIRestitutionTerm`
(kernel relations, contacts created during the simulation included) and, with an instrumented
kernel recomputing C v_k from `Interaction::getLeftInteractionBlock()` and the twists in memory
at every call, the Chute script with Bullet (1024 rocks, h = 1e−4, 5000 steps, Linux; 320 rocks,
h = 1e−3, 1500 steps, Mac): |C v_k − y_k| = 0 on every contact.

A first version of this note (2026-12-14) assumed the opposite (Bullet moving the contacts
after y_k was stored, b built from the old C); recomputing y_k = C v_k in
`NonSmoothLawContributionToOutput` gave exactly the same b. Its comparison on the 320-rock Chute
(159 against 13 jammed problems out of ~1240) compared two trajectories that diverged for another
reason (run-to-run round-off, e.g. multithreaded BLAS without `VECLIB_MAXIMUM_THREADS=1`), not two
restitution terms: it is withdrawn. Two 1024-rock runs at h = 1e−4 on Linux, with and without the
recomputation, dumped bit-identical problems.

**Consequences for existence.** A solution needs u_N ≥ 0 (û ∈ K* gives u_N ≥ 0), hence some v
with H_Nᵀv + b_N ≥ 0. By Farkas' lemma this fails exactly when a frictionless self-stress exists,
r_N ≥ 0, r_N ≠ 0, H_N r_N = 0, with b_Nᵀ r_N < 0. With b_N = e_n H_Nᵀ v_k it always holds
(v = −e_n v_k). For condition (A) itself, b matters only on the self-stresses (A₀ ⇒ (A) for
every b): with b = (e_n H_Nᵀ v_k, 0), bᵀr = e_n v_kᵀ H_N r_N = −e_n v_kᵀ H_T r_T on a
self-stress (H r = 0), zero on a frictionless one. The jammed Chute problems are therefore
genuine (frictional self-stresses with bᵀr ≤ 0), not an artefact of an inconsistent b.

**b = 0 on Chute (2026-12-15).** On the 10 smallest FCLIB Chute problems failed by
`GFC3D_NSN_AC` (nc 323–815, tol 1e−8, 120 s), removing the restitution term (e_n = 0.01) gives
NSN_AC 3/10 instead of 0/10 (solved in 12–17 iterations), GFC3D_ADMM 5/10 instead of 4/10,
GFC3D_IPM_SNM 8/10 instead of 9/10: not the cause of the NSN failures. On the same problems NSN_AC
warm-started from IPM_SNM stopped at 1e−6 solves 5/10 (5–16 iterations), from 1e−4 1/10; IPM_SNM
alone to 1e−8 solves 9/10 in 0.1–1.7 s.

Running it showed a GFC3D_ADMM bug: on a problem whose contacts are all open with r = 0
(2 bodies of 18 in contact, classified mesh-like), the √(r/s) rule of rho got r = 0, rho = 0
and NaN iterates, which crashed Bullet (fixed, [GFC3D_ADMM](#admm)).

### Possible extensions

Solution-based difficulty measures (degenerate contacts, non-uniqueness of r when H is
rank-deficient), a sparse rank estimate for large problems, 2D problems (2D cones).

*(Formerly `docs/devel/GFC3D_EXISTENCE.md`.)*
