# Local friction-contact problem (FC3D)

Developer notes on the solvers of the local friction-contact problem

```
u = W r + q,      (u, r) satisfy Coulomb's law per contact,
```

(`numerics/src/FrictionContact/fc3d_*.c`). The global problem is in
[GLOBAL_FRICTION_CONTACT.md](GLOBAL_FRICTION_CONTACT.md), the error of all the solvers in
[NATURAL_MAP_ERROR.md](NATURAL_MAP_ERROR.md).

| solver (id) | method | notes |
|---|---|---|
| `FC3D_APGD` (526) | accelerated projected gradient descent, three variants | [APGD](#apgd) |
| `FC3D_NSGS` (500) + iparam ACCELERATION | Nesterov or Anderson acceleration of the sweeps | [NSGS acceleration](#nsgs-acc) |
| `GFC3D_APGD` (622), `GFC3D_APGD_WR` (621) | APGD on the reduced global problem, without / with W | [global APGD](#apgd-global) |

The Nesterov sequence and its restarts are shared by APGD and the NSGS acceleration
(`numerics/src/tools/nesterov_momentum.h`, [acceleration](#acceleration)).

<a id="apgd"></a>
## FC3D_APGD: accelerated projected gradient descent (2026-12-17)

`fc3d_apgd.c`, `fc3d_apgd()`. The first version is N. Parent's (2019, branch `sub_nicolas`,
never merged). It was rewritten from a Python prototype
(`/scratch/vincent/claude/apgd/apgd.py`), and its iterates are identical to the prototype's.

Reference: H. Mazhar, T. Heyn, D. Negrut, A. Tasora, *Using Nesterov's method to accelerate
multibody dynamics with friction and contact*, ACM Trans. Graph. 34(3):32, 2015 (Alg. 1).

### 1. The method

APGD minimizes the quadratic f(r) = ½ rᵀW r + cᵀr over the stack K of friction cones. Each
iteration does the following:

```
g        = W y + c                                gradient at the extrapolated point y
γ⁺       = P_K(y − g / L)                         projected step
           backtracking: L ← 2L while dxᵀ W dx > L ‖dx‖²,  dx = γ⁺ − y
θ⁺       = (−θ² + θ √(θ² + 4)) / 2,   β = θ(1 − θ)/(θ² + θ⁺)
y⁺       = γ⁺ + β (γ⁺ − γ)                        Nesterov momentum
           restart (iparam RESTART): if gᵀ(γ⁺ − γ) > 0 then y⁺ = γ⁺, θ⁺ = 1
L        ← 0.9 L                                  (dparam L_SHRINK)
```

- **Initial L:** L₀ = ‖W(r₀ − 1)‖ / ‖r₀ − 1‖ (one product), unless dparam L0 > 0 is given.
- **Products with W:** one per backtracking trial, about 1.15 per iteration. W y is obtained
  by linearity, W y⁺ = W γ⁺ + β (W γ⁺ − W γ), instead of by a product. The Python prototype
  computes it by a product, which gives 2.15 products per iteration for the same iterates.
- **Backtracking test:** the paper writes the test f(γ⁺) ≤ f(y) + gᵀdx + L/2 ‖dx‖². For the
  quadratic with c frozen it is exactly dxᵀW dx ≤ L‖dx‖², evaluated with W dx = Wγ⁺ − Wy. The
  difference of the values of f cancels: in that form, round-off made the test fail forever
  on Capsules and BoxesStack, and L overflowed.
- **Stopping test:** the error of `fc3d_compute_error` (`fc3d_compute_error_given_Mz` with
  W γ⁺, so no extra product). It uses the scope and norm set in the options.
- **Returned point:** the iterate with the smallest error. The accelerated sequence is not
  monotone. The velocity returned is W r + q of that iterate.

### 2. The variants: the linear term c (iparam VARIANT)

- **`SICONOS_FRICTION_3D_APGD_CONVEX` (0), c = q: the paper.** This is the cone
  complementarity problem of Anitescu and Tasora (the convex relaxation, CCP). A sliding
  contact gets a normal velocity u_N = μ‖u_T‖ instead of 0. The solution is a Coulomb
  solution only when every contact sticks or is open (BoxesStack, KaplasTower). The error
  stays at 1e-2 to 1e-1 on Capsules, Chain and Chute.
- **`SICONOS_FRICTION_3D_APGD_DE_SAXCE` (1, default), c = q + s e_N.** Here
  s = μ‖(W y + q)_T‖ is recomputed from y at each iteration and frozen during that
  iteration's backtracking. A fixed point satisfies r = P_K(r − û(r)/L), with û the De Saxcé
  velocity: it is a Coulomb solution.
  - û is not the gradient of a function (a non-monotone variational inequality), so neither
    Nesterov's convergence proof nor the meaning of the restart test (a descent direction)
    applies. It is a heuristic, but the best variant on these problems.
- **`SICONOS_FRICTION_3D_APGD_DE_SAXCE_OUTER` (2): fixed point on s (as in Cadoux's
  approach).**
  - s is computed from the current r. APGD then solves the convex problem with c = q + s e_N,
    warm-started in r and L, up to an inner tolerance.
  - The inner tolerance starts at 1e-2, then decreases to max(0.1 × outer error, 0.1 × tol).
  - The inner error is the same scaled natural map with the velocity W r + c and its
    reference |W r| + |c| (no De Saxcé term).
  - The run stops on the Coulomb error, after at most iparam MAX_OUTER (200) outer iterations
    or MAX_ITER iterations in total.
  - Every inner problem is convex, so APGD's theory applies to each of them. The price is 8
    to 70 outer iterations.

### 3. Results (macOS arm64, tol 1e-8, per-vector error, 20000 iterations, r₀ = 0)

These are fclib-library Local/siconos problems. A cell gives the error, then the number of
iterations (products with W in parentheses), then the time; "max" means the run stopped at
20000 iterations. NSGS and VI_EG use their default options.

| problem (nc) | cvx | ds | ds-outer | NSGS | VI_EG |
|---|---|---|---|---|---|
| BoxesStack1-i967-139 (68) | 1.0e-8, 4252 (4901), 0.02 s | 9.9e-9, 4276, 0.03 s | 2.3e-9, 7186, 0.04 s | 1.6e-6 max, 0.24 s | 1.8e-6 max |
| BoxesStack1-i668-1001 (200) | 1.0e-8, 5581, 0.09 s | 9.9e-9, 5618, 0.10 s | 1.3e-9, 8907, 0.14 s | 9.6e-7 max, 0.73 s | 5.3e-7 max |
| Capsules-i987-782 (267) | 8.3e-2 max | 8.6e-9, 558 (646), 0.01 s | 8.9e-9 max (45 outer) | 2.0e-9 max, 0.41 s | 6.6e-9, 6206, 0.24 s |
| Capsules-i4569-1036 (280) | 5.9e-2 max | 1.2e-8 max, 0.34 s | 9.5e-9, 5774 (68 outer), 0.09 s | 1.7e-8 max | 1.2e-8 max, 2086 |
| Chain-i81-41 (12) | 1.5e-2 max | 4.8e-9, 113 | 6.6e-9, 353 | 1.5e-9, 474 | 3.1e-9, 470 |
| Chute_1000-i1000-4845-118 (4845) | 1.9e-2 max, 15 s | 2.0e-6 max, 16 s | 2.0e-5 max, 15 s | **1.7e-7** max, 28 s | 5.6e-4 max, 40 s |
| KaplasTower-i157-1 (48) | 9.2e-9, 103 | 9.1e-9, 104 | 2.5e-9, 142 | 1.3e-9, 719 | 1.4e-10, 185 |
| KaplasTower-i4-198 (933) | 9.8e-9, 448, 0.07 s | 9.6e-9, 482, 0.08 s | 3.2e-9, 778, 0.12 s | 3.6e-9, 2474, 0.76 s | 2.0e-10, 14533, 6.1 s |

The APGD times are those of the C solver; NSGS and VI_EG ran in the Python benchmark. The
ds-outer run on Capsules-i987 stops at 12982 iterations in the Python prototype and at 20000
in C: the outer loop amplifies round-off.

- The `ds` variant reaches 1e-8 where NSGS and VI_EG stall: BoxesStack (stacked, sticking
  contacts, 1e-6 at 20000 sweeps for NSGS) and KaplasTower-i4 (5x fewer iterations than
  NSGS). On Capsules and Chain it needs 100 to 600 iterations.
- It does not converge on Capsules-i4569 (1.2e-8 at 20000) and on Chute_1000 (2e-6). On
  Chute, NSGS is better: 1.7e-7 in 28 s.
- `ds-outer` is the most accurate when it stops (it overshoots the tolerance) and solves
  Capsules-i4569. Elsewhere it is 1.5 to 20 times slower than `ds`.
- With the error per block (the default of the tests), Capsules-i101-404 needs 841
  iterations for 1e-5 with `ds` (5484 with `ds-outer`), and more than 20000 for 1e-6. Test:
  `fc3d_TEST_VI_BASED_COLLECTION_1`, which includes `cvx` expected to fail.

### 4. Open

- A rule to switch from `ds` to `ds-outer` when `ds` stalls (Capsules-i4569).
- Use it as a warm start of NSN, as VI_EG is used by `NSN_HYBRID_STRATEGY_VI_EG_NSN`.

<a id="apgd-global"></a>
## GFC3D_APGD and GFC3D_APGD_WR: APGD on the global problem (2026-12-17)

Both solve the reduced problem W = Hᵀ M⁻¹ H, q_red = Hᵀ M⁻¹ q + b with `fc3d_apgd`, then
return v = M⁻¹(q + H r).

- **`GFC3D_APGD_WR` (621)**, `gfc3d_solvers_wr.c`: forms W
  (`globalFrictionContact_reduce_to_FrictionContact_with_factors`, as the other `_WR`
  solvers) and calls `fc3d_apgd`.
- **`GFC3D_APGD` (622)**, `gfc3d_apgd.c`: no W, as `GFC3D_NSGS`. APGD only needs products
  W x, done as Hᵀ(Z x) with Z = M⁻¹ H, by `fc3d_apgd_with_product` (the product is a
  callback; `fc3d_apgd` passes NULL, i.e. `problem->M`). Z, v_free = M⁻¹ q, q_red and the
  diagonal blocks W_ii (balance ρ_i of the error) come from `gfc3d_reduced_operator.{h,c}`,
  shared with `gfc3d_nsgs.c` (the code was moved there unchanged): Z by the inverse of a
  block-diagonal M (blocks ≤ 64), the given `M_inverse`, or one sparse LU of M and 3 solves
  per contact.

Same iterates up to rounding (same iteration counts in the bench below). A product costs
nnz(Z) + nnz(H) against nnz(W). Which one is faster:

- **Block-diagonal M (rigid bodies):** Z is as sparse as H, so GFC3D_APGD is faster. It
  saves the assembly of W: 1.5 to 2.7 times faster on BoxStacks, Capsules and KaplasTower.
- **Connected M (FEM, LMA_block):** GFC3D_APGD_WR is faster, by 1.5 to 5 times. Z = M⁻¹H is
  nearly dense (n × m), against m × m for W. Building Z (one LU, 3 solves per contact) also
  costs more than the reduction of the `_WR` path, a Cholesky with `cs_spsolve`.

<a id="nsgs-acc"></a>
## NSGS acceleration: Nesterov and Anderson (2026-12-17)

`fc3d_nsgs_acceleration.{h,c}`, called from both loops of `fc3d_nsgs` (and so from
`GFC3D_NSGS`, through its hooks). One sweep is a fixed-point map r ↦ T(r). After each sweep:

- the full error of T(r) is computed (one product with W: it replaces the light error and the
  evaluation strategy of iparam `ERROR_EVALUATION`); it is the convergence test, and the best
  iterate is kept and returned;
- the start of the next sweep is changed (the reactions are written contact by contact through
  the `reaction_changed` hook, so `GFC3D_NSGS` keeps its velocity v up to date).

iparam `SICONOS_FRICTION_3D_NSGS_IPARAM_ACCELERATION` (21):

- **`NESTEROV` (1).** r = T(r) + β_k (T(r) − T(r_prev)), β_k from the Nesterov sequence, and
  function restart: when the error of T(r) is larger than the previous one, β = 0 and θ = 1
  (O'Donoghue–Candès). Output iparam 23: number of restarts. Safeguard below
  ([Nesterov safeguard](#nsgs-acc-safeguard)).
- **`ANDERSON` (2).** Type II Anderson over the last m sweeps (iparam 22, default 5): the pairs
  (T(x_i), f_i = T(x_i) − x_i), γ by least squares on the differences of f (normal equations,
  Cholesky with a 1e-10 trace regularization), candidate P_K(T(x) − ΔX γ). The candidate is
  evaluated (one more product) and kept only if its error is smaller than that of T(x);
  otherwise the start is T(x) and the memory is cleared. Output iparam 23: rejected candidates.

**Freezing (iparam `FREEZING_CONTACT`) is ignored with an acceleration** (2026-12-19, verbose
message). A frozen contact is skipped by the sweep: its extrapolated value is never projected
back on the cone (cone violation 3e-13 seen), and the sweep map changes from sweep to sweep.
On BoxesStack1-i668-1001 at 1e-8, Nesterov + freezing 10 did not converge (3.9e-5, 17349
restarts in 20000 sweeps; 4184 sweeps without freezing), and KaplasTower-i4-198 took 11099
sweeps instead of 271. Freezing also slows plain NSGS on these two problems.

<a id="nsgs-acc-safeguard"></a>
**Nesterov safeguard: switch to plain sweeps and back** (2026-12-19, iparam
`ACCELERATION_WINDOW` (28) W = 200, 0: none; output iparam `ACCELERATION_FALLBACK` (29): the
number of switches to plain sweeps).

- *Why.* On LMA_block (FEM), the NSGS error is not monotone: the function restart fires every
  other sweep (1576 restarts in 3000 sweeps on the 64-contact mesh), each restart keeps T(y)
  of a bad extrapolated point, and the error stays at 2e-3 (best at sweep 77) where plain
  sweeps reach 2e-6. No restart rule fixes it: the gradient restart
  ((T(y) − y)·(T(y) − r_prev) < 0, fewer sweeps on the stacks: BoxesStack 2335 → 1353,
  Capsules-i987 257 → 173) also fails there (1e-2) and loses Capsules-i4569.
- *The rule.* The best error "progresses" when it goes below 0.99 × its reference (the
  reference is then reset, and at each switch). Nesterov → plain sweeps when there was no
  progress for W sweeps *and* more than W/3 of them restarted; then W plain sweeps, and back to
  Nesterov in any case. Both go on from the current sweep result.
- *Tried and rejected* (prototypes `/scratch/vincent/claude/apgd/fallback*_proto.py`,
  `restart_proto.py`): a permanent fallback on stagnation alone (BoxesStack and
  Capsules-i4569 have long Nesterov plateaus and then converge: both lost); a 10 % progress
  threshold (plain sweeps on LMA_block also have long plateaus: the switch keeps giving the
  control back to Nesterov); restarting from the best iterate at a switch (the same
  trajectory is repeated: Capsules-i122-1617 cycles between 1.3e-3 plateaus); plain sweeps
  until they make no progress for W sweeps (first committed rule: plain sweeps that gain a
  few % per window never hand back, 13 of 255 Local BoxesStack problems lost at 1e-8, e.g.
  BoxesStack1-i8248-254: plain from sweep 720 at 7.3e-5, 1.7e-7 after 10000 sweeps, where
  Nesterov reaches 1e-8 at 2043; with the W-sweep probe: 2232).
- *Results* (C, sweeps): LMA_block, 5 smallest meshes at 1e-4 (GFC3D_NSGS, global stop):
  716 / 422 / 2937 / 3652 / 1846, all solved (plain 2467 / 2322 / 2092 / 3307 / 3480;
  Nesterov without safeguard fails). Capsules-i4569 (1e-8): 15332 (15267 without safeguard,
  35 switches); Capsules-i122-1617 (per-block error 1e-5, test collection): 3102 (3098
  without, plain NSGS fails). The 13 BoxesStack problems above: 1 to 18 % more sweeps than
  without safeguard. BoxesStack ×2, Capsules-i987, Chain, KaplasTower ×2: unchanged (no
  switch).

**Rejected: the ADMM restart rule** (Goldstein et al. 2014: restart when e > η e_old,
η = 0.999, and go back to the previous iterate). The NSGS error is not monotone even without
acceleration: going back makes it cycle (BoxesStack, Capsules-i4569 and Chute fail).

**Results.** Python prototype first (`/scratch/vincent/claude/apgd/nsgs_acc.py`, T = one
`FC3D_NSGS` iteration); the C sweeps and restarts are the same to the iteration. Sweeps to
1e-8 (per-vector error), fclib-library Local/siconos:

| problem | NSGS | Nesterov (restarts) | Anderson |
|---|---|---|---|
| BoxesStack1-i967-139 | max (1.6e-6) | 2335 (131) | fails |
| BoxesStack1-i668-1001 | max (9.6e-7) | 4184 (76) | fails |
| Capsules-i987-782 | max (2.0e-9) | 257 (18) | 1474 |
| Capsules-i4569-1036 | max (1.7e-8) | 15267 (13690) | fails |
| Chain-i81-41 | 474 | 75 (3) | 11 |
| KaplasTower-i157-1 | 719 | 80 (3) | 42 |
| KaplasTower-i4-198 | 2474 | 271 (7) | 324 |
| Chute_1000 (4845 contacts) | 1.7e-7 at 20000 | 5.5e-8 at 20000 | – |

Nesterov is the robust choice: 3 to 10 times fewer sweeps, and it reaches 1e-8 where plain
NSGS stalls. Anderson is faster on easy problems but fails on the stacks.

<a id="bench-global-acc"></a>
### Global problems (siconos_fclib_bench, 5 problems per class, per-vector error)

Solved / total sweeps or iterations / total time; `/scratch/vincent/claude/apgd/bench2`.

| class, tol | GFC3D_NSGS | + Nesterov | + Anderson | GFC3D_APGD | GFC3D_APGD_WR |
|---|---|---|---|---|---|
| BoxStacks 1e-4 | 5, 2187, 0.22 s | 5, 448, 0.08 s | 5, 792, 0.19 s | 5, 1064, 0.06 s | 5, 1033, 0.15 s |
| BoxStacks 1e-8 | 2, 2.4 s | 4, 2.6 s | 3, 6.6 s | 4, 1.9 s | 4, 5.1 s |
| Capsules 1e-4 | 5, 1328, 0.06 s | 5, 46, 0.005 s | 5, 36, 0.006 s | 5, 165, 0.006 s | 5, 165, 0.007 s |
| Capsules 1e-8 | 3, 0.9 s | 3, 1.1 s | 3, 2.4 s | 5, 0.31 s | 5, 0.28 s |
| KaplasTower 1e-4 | 5, 7727, 1.0 s | 5, 355, 0.08 s | 5, 524, 0.14 s | 5, 903, 0.05 s | 5, 903, 0.08 s |
| KaplasTower 1e-8 | 2, 4.4 s | 2, 5.9 s | 1, 9.2 s | 3, 3.0 s | 3, 5.1 s |
| Chute 1e-4 | 3, 34 s | 3, 21 s | 2, 68 s | 2, 39 s | 2, 43 s |
| Chute 1e-8 | 0 | 0 | 0 | 0 | 0 |
| Spheres 1e-4 | 5, 13588, 11 s | 5, 568, 0.8 s | 4, 25 s | 3, 21 s | 3, 18 s |
| Spheres 1e-8 | 3, 18 s | 3, 28 s | 3, 42 s | 2, 29 s | 2, 22 s |
| Spheres1mm 1e-4 | 5, 6104, 6.3 s | 5, 1060, 1.7 s | 4, 26 s | 3, 26 s | 2, 34 s |
| Spheres1mm 1e-8 | 0 | 1, 60 s | 1, 93 s | 1, 47 s | 1, 42 s |
| Spheres1mmScaled 1e-4 | 5, 3613, 4.0 s | 5, 443, 0.75 s | 4, 21 s | 1, 50 s | 1, 46 s |
| Spheres1mmScaled 1e-8 | 1, 39 s | 1, 57 s | 1, 92 s | 1, 50 s | 1, 43 s |
| LMA_block 1e-4 | 3, 89 s | **0**, 122 s | 4, 118 s | 5, 177 s | 5, 120 s |
| LMA_block 1e-8 | 2, 87 s | **0**, 163 s | 2, 91 s | 4, 131 s | 5, 124 s |

(timeout 120 s per run; LMA_block: 2 or 3 timeouts per solver except APGD.)
- **Nesterov, rigid bodies:** it divides the sweeps by 5 to 30 at 1e-4 (Spheres*: 7 to 24
  times faster than plain NSGS). At 1e-8 it solves more problems than plain NSGS on
  BoxStacks, but the error it computes after every sweep makes it slower at equal success.
- **Nesterov, FEM (LMA_block): it failed** before the [safeguard](#nsgs-acc-safeguard) (this
  table). On two problems it stops with an error of 1.0e-4 at 1e-4: it stops on the reduced
  error at tol exactly, and the global error of the bench is slightly larger (plain NSGS
  overshoots the tolerance). On the smallest mesh it really stalled: 2.2e-3 after 10000
  sweeps. Anderson is better there than plain NSGS (4/5 at 1e-4).

<a id="gfc3d-nsgs-global-stop"></a>
**GFC3D_NSGS stops on the error of the global problem** (2026-12-19). Its error hook computes
v = v_free + Z r, u = Hᵀv + b and `gfc3d_compute_error` (scale of the reduced problem: HᵀM⁻¹q
and ρ cached in the options; one more product with M and H per evaluation), the error it
reports at the end. With the reduced error, Nesterov runs stopped at the tolerance exactly
and were reported above it (global error 1.0e-4 at tol 1e-4). LMA_block, 5 smallest meshes,
1e-4, Nesterov (safeguard): all solved (2 of 5 with the reduced error); plain NSGS stops at the same sweep as before (2092 to 3480, its error
overshoots the tolerance). `test_gfc3d_nsgs_vs_wr` now compares the two solvers at a fixed
number of sweeps (negative tolerance): their stopping tests differ (18 of 3264 cases one sweep
apart at 1e-10).

<a id="gfc3d-nsgs-sweep-cost"></a>
**Cost of a sweep of GFC3D_NSGS** (2026-12-20). Nesterov evaluates the error after every sweep;
on FEM problems Z = M⁻¹H is dense and every product with it costs about half a plain sweep.
Profile (macOS `sample`, LMA_block nc 160): the local solves are negligible, the time is in
the products with Z (recomputation of v at the start of each sweep, updates v += Z_i δ_i).
Removed, iterates unchanged up to round-off:

- the error hook takes the v kept by the hooks (it recomputed v = v_free + Z r);
- it computes u = Hᵀv + b once (twice before) and only the complementarity part,
  `gfc3d_compute_error_complementarity` (the relative residual of M v = q + H r is round-off
  for this v); when that error is below the tolerance, the full `gfc3d_compute_error` decides
  (with tol = 1e-300 the complementarity error alone reached 0, and the run stopped with a
  final error above the tolerance);
- `RECOMPUTE_V` default 10 (was 1).

Time per sweep (ms, Mac, `VECLIB_MAXIMUM_THREADS=1`, `sweep_cost.py` in
`/scratch/vincent/claude/apgd`):

| problem | plain before | plain now | Nesterov before | Nesterov now |
|---|---|---|---|---|
| LMA_block-ndof-7205-nc-160-1 | 3.83 | 2.09 | 6.96 | 2.87 |
| Spheres1mm-ndof-12000-nc-2873-1 | 0.43 | 0.37 | 0.94 | 0.66 |
| Chute-ndof-10752-nc-2385-3278 | 0.38 | 0.34 | 0.72 | 0.46 |

LMA_block, 5 smallest meshes at 1e-4: same sweeps, plain 2.2–8.1 s (was 3.8–14.6 s),
Nesterov 0.7–11.4 s (was 1.4–26.6 s). FC3D_NSGS (Local) with Nesterov: the full error (a
product with W) costs 1.4–1.6 × a plain sweep on BoxesStack and Chute_1000, nothing on Capsules;
not changed.

<a id="bench-nsgs-nesterov"></a>
### Plain NSGS against Nesterov, whole fclib collection (2026-12-18, before the safeguard)

Workstation (`/scratch/vincent/claude/apgd_bench/nsgs`), default options (10000 sweeps), per
vector error, timeout 120 s. Solved, then median time per problem.

| class | 1e-4 plain → Nesterov | 1e-8 plain → Nesterov |
|---|---|---|
| Global BoxStacks (16) | 16 → 16, 0.10 → 0.027 s | 9 → 12 |
| Global Capsules (200) | 200 → 200, 0.030 → 0.003 s | 127 → 163 |
| Global KaplasTower (200) | 200 → 200, 0.24 → 0.037 s | 69 → 94 |
| Global PrimitiveSoup (190) | 190 → 189, 0.67 → 0.32 s | 48 → 76 |
| Global Spheres (200) | 198 → 199, 0.33 → 0.08 s | 132 → 139 |
| Global Spheres1mm (54) | 54 → 54, 5.1 → 1.3 s | 0 → 1 |
| Global Spheres1mmScaled (46) | 46 → 46, 3.8 → 0.9 s | 12 → 17 |
| Global Chute (175) | 114 → 126, 8.1 → 0.7 s | 11 → 13 |
| Global LMA_block (25) | 5 → **0** | 2 → **0** |
| Local BoxesStack (255) | 255 → 255, 0.14 → 0.013 s | 4 → 238 |
| Local Capsules (249) | 249 → 249, 0.023 → 0.003 s | 140 → 218 |
| Local Chain (239) | 239 → 239 | 223 → 238 |
| Local KaplasTower (201) | 201 → 201, 0.32 → 0.16 s | 201 → 201, 0.97 → 0.36 s |
| Local Chute_1000 (156) | 156 → 156, 4.8 → 0.42 s | 21 → 53 |
| Local Chute_4000 (40) | 39 → 40, 63 → 4.3 s | 0 → 0 |

**With the safeguard** (2026-12-20, `/scratch/vincent/claude/apgd_bench/nsgs3`, commit
7e487e908, before the [cheaper sweeps of GFC3D_NSGS](#gfc3d-nsgs-sweep-cost); the machine was
shared, times are comparable only within a run): plain NSGS solves the same problems; Nesterov
solves the same as without the safeguard on every class (Local BoxesStack 1e-8: 238, Capsules
218, Chain 239, Spheres1mm 1e-8: 1), except Chute 1e-4 (149 with the first safeguard rule,
148 now; 126 without the safeguard and the global stop of GFC3D_NSGS) and Chute_1000 1e-8 (53
→ 52), one problem each at the sweep limit, and LMA_block, where every failure is the 120 s
timeout (5/25 at 1e-4 against 0 without the safeguard; plain NSGS 5 to 7 depending on the
load). The first safeguard rule (plain sweeps until they stall) had lost 13 BoxesStack
problems at 1e-8.

Kernel tests and tutorials with Nesterov as the default of FC3D_NSGS (scratch library,
Mac): same results and times (102 → 103 s, 397 → 393 s), except the reference of
ColumnOfBeadsTS-MoreauJeanGOSI (GFC3D_NSGS_WR at tol 1e-14, difference 6.4e-12 against an
eps of 1e-12).
<a id="nsgs-default"></a>
#### Default acceleration AUTO (2026-12-20)

`SICONOS_FRICTION_3D_NSGS_ACCELERATION_AUTO` (3) is the default of iparam 21:

- **FC3D_NSGS** (local problem): Nesterov. In Siconos the local problems come from rigid bodies
  (Moreau–Jean with `FrictionContact`); finite elements go through the global formulation. On
  the Local classes Nesterov solves the same problems as plain NSGS at 1e-4 and more at 1e-8
  (table above: BoxesStack 4 → 238, Capsules 140 → 218, Chute_1000 21 → 52).
- **GFC3D_NSGS, GFC3D_NSGS_WR:** Nesterov when M is the mass matrix of rigid bodies
  (`gfc3d_rigid_bodies_mass`: block diagonal, blocks of at most 12 dofs), none otherwise. On the
  rigid-body Global classes Nesterov solves at least as many problems (one fewer on
  PrimitiveSoup 1e-4); on LMA_block (finite elements) it solves fewer at 1e-8 (2 against 5 of
  25 with the cheaper sweeps, all failures being timeouts) and the extrapolation is often
  switched off by the safeguard. The AUTO value is resolved before `fc3d_nsgs` runs
  (`fc3d_nsgs_acceleration_resolve_auto`) and restored on return; `fc3d_nsgs` itself maps AUTO
  to Nesterov.
- **Pinned to plain sweeps:** the internal NSGS of FC3D_TFP (Tresca subproblems, one sweep loop
  per fixed-point iteration) and `test_gfc3d_nsgs_vs_wr` (the restarts are decided on the
  errors, which differ between GFC3D_NSGS and GFC3D_NSGS_WR).
- **Checks** (Mac): numerics, kernel and tutorial tests pass; the only result that changes is
  ColumnOfBeadsTS-MoreauJeanGOSI (GFC3D_NSGS_WR at tol 1e-14: 6.4e-12 absolute, 1.4e-12
  relative to the reference, eps 1e-12): reference regenerated in the tutorials.

- **APGD:** at 1e-8 it is the best on BoxStacks, Capsules, KaplasTower and LMA_block, and
  poor on the Spheres classes at 1e-4. GFC3D_APGD and GFC3D_APGD_WR take the same number
  of iterations; for their times, see [global APGD](#apgd-global).

<a id="nsn-ac-refactorize"></a>
## GFC3D_NSN_AC: refactorization of the Newton matrix with KLU (2026-12-20)

iparam `SICONOS_FRICTION_3D_NSN_NEWTON_FACTORIZATION` (19): `NEW` (0, the behaviour before:
a new LU of the regularized Newton matrix at each iteration, default sparse solver, CSparse)
or `KLU_REFACTORIZE` (1, default): KLU, one factorization, then refactorizations with the
same pivot sequence (`NM_LU_refactorize`; KLU factorizes again when the old pivots are unstable
for the new values: pivot growth, condition estimate).

- **Fixed pattern.** `update_jacobian_blocks` dropped the entries |x| ≤ DBL_EPSILON of the
  contact blocks A and B, so the pattern of J changed whenever a contact changed status (Chute
  3278: 55 factorizations and no refactorization in 100 iterations; LMA_block nc 160: 13 and
  1). With `KLU_REFACTORIZE` the 3×3 blocks are stored whole (explicit zeros): 1
  factorization, then refactorizations (Chute 1 + 54, LMA_block 1 + 13). The regularizations
  (PROXIMAL τD, ZERO_DIAGONAL, YES) add to the diagonal, which is in the pattern.
- **Storage.** The solver keeps a copy F of the regularized matrix in compressed columns
  (`NonsmoothNewtonFactorization`, `NonSmoothSolvers/nonsmooth_newton_factorization.h`, shared
  with GFC2D_NSN_AC); at each iteration the values of the new matrix are copied
  into F when the column pointers and row indices are the same, a new copy and factorization
  otherwise. The LM fallback and the line search are unchanged.
- **Results (Mac, tol 1e-8).** Same iterations and errors on 18 problems (one Chute problem,
  failed with both, ends at 2.3e-4 against 1.8e-4). LMA_block 1.7–2 × faster (nc 544: 42.6 →
  24.8 s; nc 2080: 6.6 → 3.7 s), Spheres 1.5–3 ×, BoxStacks, Capsules, KaplasTower 1.1–1.5 ×;
  Spheres1mm (1000 iterations, failed with both) 5–8 % slower, Chute ±10 %.
- **FCLIB Global collection** (workstation, 1106 problems, 1e-4 and 1e-8, timeout 120 s,
  `/scratch/vincent/claude/apgd_bench/nsn`): the same number of problems solved on every class
  and tolerance, except LMA_block 1e-8 (16 against 15); median times on the rigid-body
  classes 15–40 % lower. The machine was shared (load 60–90 besides the 36 workers):
  LMA_block nc 544 and nc 2080 timed one at a time are 2 × faster with KLU (nc-544-3 13.0 →
  5.8 s, nc-544-5 24.6 → 12.0 s, nc-2080-1 at 1e-8 11.5 → 6.0 s), the bench gave mixed times
  there.

**GFC2D_NSN_AC** (same iparam, `SICONOS_FRICTION_2D_NSN_NEWTON_FACTORIZATION` = 19, default
`KLU_REFACTORIZE`; the 2×2 blocks stored whole; the default ZERO_DIAGONAL regularization adds
to the diagonal of B, which is then in the pattern). Mac, tol 1e-8, LMA benchmark meshes of
`lma_benchmark --nx n --ny n` (case 1 unless stated): same iterations and final errors; nx 64
(16 576 dofs, 64 contacts, cases 1 to 5) 0.44–0.92 s → 0.21–0.46 s; nx 128 (65 920 dofs) 6.7 →
3.4 s (case 3: 3.4 → 1.6 s); nx 256 (262 912 dofs) 56 → 31 s; 1 factorization + 11 to 12
refactorizations. Granular 2D test problems and the small LMA files of the tests: same
iterations, times below 10 ms.

<a id="acceleration"></a>
## Shared Nesterov momentum (`nesterov_momentum.h`)

`NesterovMomentum` (θ, the previous error, the restart count) with
`nesterov_momentum_init`, `_advance` (θ_k → θ_{k+1}, returns
β_k = θ_k(1 − θ_k)/(θ_k² + θ_{k+1}) = (t_k − 1)/t_{k+1} with t = 1/θ, the FISTA form),
`_restart` and `_function_restart(e)` (restart if e > e_old). Used by `fc3d_apgd.c` (gradient
restart decided by APGD) and `fc3d_nsgs_acceleration.c` (function restart). The ADMM solvers
(`fc3d_admm.c`, `gfc3d_admm.c`) keep their own τ sequence: their restart goes back to the
previous iterate and scales the reference error by η, which the helper does not do.

### Open

- The `_WR` solvers stop on the error of the reduced problem and report the global error,
  slightly larger: an accelerated run that stops at the tolerance exactly is reported above
  it. GFC3D_NSGS stops on the global error since 2026-12-19 (below).
- The safeguarded Nesterov as the default of FC3D_NSGS / GFC3D_NSGS: the bench with the
  safeguard (above) has no loss against plain NSGS but LMA_block timeouts; the reference of
  ColumnOfBeadsTS-MoreauJeanGOSI would need regenerating.
- Nesterov on FC3D_NSGS: the full error each sweep (one product with W) costs 1.4–1.6 × a
  plain sweep on BoxesStack and Chute_1000; a light error between full checks would change
  the restart decisions (GFC3D_NSGS: [cost of a sweep](#gfc3d-nsgs-sweep-cost)).
- Anderson: a safeguard that keeps the memory (restart less often) on the stacks.
