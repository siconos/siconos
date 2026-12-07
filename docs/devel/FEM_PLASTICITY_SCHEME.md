# Elastoplastic FEM solids: Moreau–Jean scheme with stress unknowns

This note describes how `mechanics/fem/native` integrates a linear elastic solid with
stress-based plasticity constraints (`SolidLinearTIDS` + `StressLinearTIR` +
`MohrCoulombPlasticityNSL`), the sign convention of the iteration matrix and of the
plastic variables, and how the scheme was validated. It documents the fix of
November 2026 (example `plasticBernoulliBeam` failing: the plasticity problem had no
physical solution).

- Dynamical system: `SolidLinearTIDS` (unknowns `x = [v; σ]`, `real_size() = ndof + nσ`).
- Relation: `StressLinearTIR`, `y = C σ + e`, input `Cᵀλ`.
- Laws: `MohrCoulombPlasticityNSL(c, φ, 3)`: `b = c` on the first component of `y`, μ = 0
  (φ not used yet); `VonMisesPlasticityNSL(σ_y, hypothesis)` (§7);
  `DruckerPragerPlasticityNSL(η, θ, c')`, `mohrCoulombPlaneStrain(c, φ, ψ)` (§8).
- Integrators: `fem::integrators::MoreauJeanGOSI` (global, used by the examples) and
  `fem::integrators::MoreauJeanOSI` (non-global; untested with plasticity).
- One-step problems: `fem::nonsmooth_formulations::GlobalFrictionContact` (box bounds of
  `MohrCoulombPlasticityNSL`) and `fem::nonsmooth_formulations::Plasticity` (Von Mises and
  Drucker–Prager: numerics `GlobalPlasticityProblem`, or `GlobalMixedProblem` with
  frictional contacts, condensed by numerics on the stresses, §7, §8, §9).

---

## 1. Continuous model

```
M v̇ + Bᵀσ = F_ext + p                    (equilibrium, B: strain operator)
S σ̇ = B v − ε̇_p                           (constitutive law, S = D⁻¹: compliance)
ε̇_p = λ̇ ∂f/∂σ,  0 ≤ λ̇ ⊥ −f(σ) ≥ 0          (associated flow rule)
```

| symbol | meaning | in Siconos |
|---|---|---|
| `M` | mass matrix | `SolidLinearTIDS::mass()` |
| `B` | strain–displacement operator (element integrated) | `BMatrix()` |
| `S` | compliance, inverse of the elasticity tensor (element integrated) | `elasticityMatrix()` |
| `σ` | generalised stresses (6 per beam element) | `stress()` |
| `ε_p`, `ε̇_p` | plastic deformation and its rate | `plasticDeformation()`, `plasticRate()` |

A plasticity interaction is `y = C σ + c ≥ 0` (yield function `f = −y`). The example
uses two interactions per element with `C = +e₁ᵀ` and `C = −e₁ᵀ` to get `|σ₁| ≤ c`.

## 2. Time discretisation (θ-method)

With `x_{k+1} = [v_{k+1}; σ_{k+1}]`:

```
W x_{k+1} = q + H r,      W = [  M      hθBᵀ ]
                              [ −hθB     S   ]

q = [ M v_k − h(1−θ) Bᵀσ_k + h F_ext,θ ]      (MoreauJeanGOSI::computeResidu)
    [ S σ_k + h(1−θ) B v_k             ]

H r = [ p ; Cᵀλ ],   Cᵀλ = −h ε̇_p            (stress rows: plastic increment)
y   = Hᵀ x + b,      b = c                     (GlobalFrictionContact)
```

The second row is the discretised constitutive law
`S σ_{k+1} − hθ B v_{k+1} = S σ_k + h(1−θ) B v_k − h ε̇_p`.

### Why `[−hθB, S]` and not `[hθB, −S]`

Both write the same equations; the second one (used until November 2026) makes `W`
symmetric but **indefinite**. Its inverse has a negative definite stress block
`−(S + h²θ² B M⁻¹ Bᵀ)⁻¹`, so the Delassus operator of a stress interaction
`Hᵀ W⁻¹ H` is negative: increasing λ moves `y` the wrong way. On
`plasticBernoulliBeam` at the first plastic step:

```
W_loc (normal block) = [[−2.72e10,  2.72e10], [ 2.72e10, −2.72e10]],  eig ≤ 0
q_loc = [4.06e9, −6.3e7]
```

The only LCP solution activated the "+" interaction (σ ≥ −c) and sent σ to −c; the
solvers (NSGS_WR, NSN_AC, VI_EG, IPM) failed or diverged, and the stress went through the
yield bound. With `[−hθB, S]` the symmetric part of `W` is `diag(M, S)` (positive
definite), the Delassus operator is positive and the multiplier pushes σ back to the
yield surface. `W` is not symmetric, which the global solvers (LU of `M` in NSGS_WR)
handle.

The non-global integrator uses the same `W` in increment form
(`W Δx = rhs`, `Δx = x_{k+1} − x_k`):

```
rhs = [ −h Bᵀσ_k + F_ext,θ + p ;  h B v_k − h ε̇_p ]
```

(`MoreauJeanOSI::computeResidu`, `integrate`, `computeIteration`).

## 3. Plastic variables

- `StressLinearTIR::computeInput` **accumulates** `Cᵀλ` into `plasticRate()` (the "+"
  and "−" interactions share the same block), like `p` for contacts.
- `SolidLinearTIDS::resetAllNonSmoothParts` / `resetNonSmoothPart(1)` zero it before
  each input update (`Simulation::updateAllInput`). Without this reset the "rate" was
  the running sum of all multipliers (it never went back to 0 on unloading).
- `fem::integrators::MoreauJeanOSI::updateInput` converts it, after the relations, into
  the physical rate `ε̇_p = −Cᵀλ / h` (positive when σ is on the +c surface).
- `MoreauJeanOSI::updateState` integrates `ε_p,k+1 = ε_p,k + h ε̇_p` from
  `plasticDeformationMemory()` (idempotent over Newton iterations); `swapInMemory`
  stores `ε_p`.

## 4. Friction coefficient

`GlobalFrictionContact::updateMu` (and `compute_nslaw_contribution`) push μ = 0 for a
`MohrCoulombPlasticityNSL`: the law only bounds the first component of `y` by `c`.
Before, nothing was pushed and the solver read an empty `_mu` vector (uninitialised
memory). A Mohr–Coulomb cone would use μ = tan φ together with the cone `b`, not done.

## 5. Discrete operators of continuum elements (T3)

For a 2D continuum element e of area A_e and thickness t (`Material` thickness):

- Notation: Mandel, σ = (σxx, σyy, √2 σxy), ε = (εxx, εyy, √2 εxy) (since 2026-11-26; Voigt
  with the engineering shear strain γxy = 2 εxy before). The basis is orthonormal: the
  Euclidean product and norm of these vectors are the tensor ones (σ·ε is the work, ‖ε_p‖
  the tensor norm), and the cone coordinates of the numerics are an orthogonal change of
  basis (`PLASTICITY_STRESS_COORDINATES_CARTESIAN_MANDEL`). With T = diag(1, 1, √2),
  σ_M = T σ_V, ε_M = T⁻¹ ε_V, B_M = T⁻¹ B_V, D_M = T D_V T (D_M(2,2) = 2G): the iteration
  matrix of the Voigt formulation becomes diag(I, T⁻¹) W diag(I, T⁻¹), a congruence, so the
  velocities, the reaction and the invariants (von Mises stress, yield function, ‖ε_p‖) are
  the same up to round-off (tutorials: relative differences ≤ 2e-12 against the Voigt
  references). `elasticityTensor2D` (Voigt) and the displacement-based
  `computeStrainTensor`/`computeStressTensor` of `FiniteElementLinearTIDS` stay in Voigt
  notation.
- `BMatrix()`: the strain–displacement matrix (Mandel rows) scaled by `sqrt(A_e t)`, so that
  the stress unknowns are `σ̃_e = sqrt(A_e t) σ_e` (σ_e the physical stress, Mandel
  notation). The scaling is a positive scalar per element, independent of the notation.
- `elasticityMatrix()`: block diagonal, `S_e = D_M⁻¹` with D the plane strain or plane stress
  tensor of the material (`elasticityTensor2D`, D_M = T D T). The scaling cancels in S:
  `D_M⁻¹ σ̃̇_e = sqrt(A_e t) B_e v = B̃_e v`. With this scaling, `K = Bᵀ S⁻¹ B` (checked in
  `SolidLinearTIDSTest::testPlaneStressCompliance`). A yield criterion `f(σ) ≤ 0` written on
  the unknowns becomes `f(σ̃_e / sqrt(A_e t)) ≤ 0`; for a positively homogeneous criterion (von
  Mises, Drucker–Prager without cohesion) the yield stress of element e is
  `sqrt(A_e t) σ_y`.
- Mass: integral of `ρ t Nᵀ N` (consistent, default) or its row-sum lumping
  (`MassType::lumped`, constructor argument of `SolidLinearTIDS`). The lumped mass is
  diagonal, which keeps the stress Schur complement `S + h²θ² B M⁻¹ Bᵀ` sparse.

The analysis type is a constructor argument of `Material`:
`Material(ρ, E, ν, AnalysisType2D::plane_stress, t)` (the 3-argument constructor keeps plane
strain, t = 1). Before November 2026 the compliance was always the plane strain one (the
stiffness already used the analysis type) and the thickness did not enter the mass.

These operators are identical to those of the pytripopfem code (native T3 backend, one Gauss
point, `scaling_sigma_vector = sqrt(weight det J)`, lumped mass) to round-off on the strip with
a circular hole (`strip_with_circular_hole_72.msh`, plane stress): relative differences
6.7e-16 (B), 1.4e-16 (S), 4.5e-16 (M).

## 6. Validation (macOS arm64, release)

`plasticBernoulliBeam` (h = 1e−5, 1000 steps, c = 2e9):

| | before | after |
|---|---|---|
| solver warnings | 213 | 0 |
| max σ₁₇ | 2.48e9 (> c) | 2.000000000000e9 |
| plastic phase | none | steps 265–405, ε̇_p > 0 only on the yield surface |
| ε̇_p during unloading | – | exactly 0 |
| final ε_p | 0 | 0.1745 |

The stresses agree to ~3 digits with the June 2026 reference (computed with an older
NSGS_WR that happened to return the clamped solution); its "rate" column was −Σλ. The
reference has been regenerated and the example compares stresses and plastic variables
with tolerances relative to their magnitude.

`ballAgainstPlasticBernoulliBeam`: 602 → 0 solver warnings, |σ| ≤ c, plastic dissipation
≥ 0 (its energy post-processing now uses `plasticDeformation`, not `plasticRate`). The
total energy still drifts (also before the change): open.

Non-regression: `bernoulliBeam`, `ballAgainstBernoulliBeam`, `TH4`, `T3`, `T3-GOSI`,
`T3_collision_detection(_with_friction)`, `Hertz_T3_collision_detection` give
bit-identical results (without plasticity, negating a row and its right-hand side does
not change the solution).

## 7. Von Mises plasticity: condensed one-step problem

### Law and relation

`VonMisesPlasticityNSL(σ_y, hypothesis)` (kernel): the output y of a size-3 interaction is a
stress in Mandel notation (σxx, σyy, √2 σxy) that must stay in the elastic domain K, and the
multiplier is in the opposite of the normal cone (associated flow rule):

    0 ∈ λ + N_K(y),   Cᵀλ = −h ε̇_p

- plane stress: K = {σxx² + σyy² − σxx σyy + 3 σxy² ≤ σ_y²};
- plane strain (incompressible plastic flow, σzz = (σxx + σyy)/2):
  K = {(σxx − σyy)²/4 + σxy² ≤ σ_y²/3}.

One interaction per element, relation `StressLinearTIR(C_e)` with
`C_e = SolidLinearTIDS::elementStressSelection(e)` (the 3 stresses of the element divided by
`sqrt(A_e t)`, §5): y is then the physical stress and one law with the physical σ_y serves
all the elements. `b = 0` (no contribution of the law to the output).

### Condensation (`fem::nonsmooth_formulations::Plasticity`)

The friction solvers cannot be used: in `GlobalFrictionContact` the cone constrains the
multiplier (and the De Saxcé term modifies the condition on y), whereas plasticity constrains
the output y. The problem assembled by `GlobalFrictionContact::preCompute` (W of
`MoreauJeanGOSI`, boundary conditions included),

    W x = q + H z,   y = Hᵀ x + b,   0 ∈ z + N_K(y),   x = [v; σ],

is condensed on the stresses: x = [x_v; x_σ], σ the rows of x touched by H (the stresses
constrained by the cones), v the others (the velocities, and the stresses without a cone if
any: none in the FEM problems); W_vv, W_vσ, W_σv, W_σσ are the blocks of W, q_v, q_σ those of
q. H_σ = H(σ, :) must be square and invertible (each constrained stress belongs to exactly
one interaction). In the code, σ is written s (`W_ss`, `H_s`, `map_s`, `n_s`):

    W_red = W_σσ − W_σv W_vv⁻¹ W_vσ,   q̃ = q_σ − W_σv W_vv⁻¹ q_v,   W_red x_σ = q̃ + H_σ z,

and with `x_σ = H_σ⁻ᵀ (y − b)`:

    z = M_p y + q_p,   M_p = H_σ⁻¹ W_red H_σ⁻ᵀ,   q_p = −M_p b − H_σ⁻¹ q̃.

This is the numerics `PlasticityProblem` `0 ∈ M_p y + q_p + N_K(y)` (Von Mises model,
`PLASTICITY_STRESS_COORDINATES_CARTESIAN_VOIGT`, hypothesis of the laws), solved by
`plasticity_2d_driver` (default `PLASTICITY_2D_NSGS`). Then `x_v = W_vv⁻¹(q_v − W_vσ x_σ)`,
`_globalVelocities = x`, `_z = z` (λ of the interactions), `_w = y`. The warm start of the
next step is a copy of y kept by `Plasticity` (`_warm_start`, per interaction): the kernel sets `_w` to zero at
each step (`TimeStepping::initializeNewtonSolve` → `initializeOneStepNSProblem` →
`LinearOSNS::initVectorsMemory`, which keeps `_z` but always zeroes `_w`), so until
2026-12-01 the stresses were cold-started at every step. When W_vv is diagonal (lumped mass and every stress constrained: W_vv = M with the
boundary rows) it is inverted entry-wise and W_red = S + h²θ² B M⁻¹ Bᵀ (restricted) is
sparse; otherwise a sparse LU of W_vv is used (the result W_vv⁻¹ W_vσ is dense in general).
For the lumped T3 case, M_p is pytripopfem's W (up to the scaling of the stresses).

**Condensation in numerics (since 2026-12-03).** `Plasticity` gives numerics the global
problem as assembled by the kernel: a `GlobalPlasticityProblem` (W, H, q, b, the parameters of
the laws), solved by `globalPlasticity_driver`, which performs the condensation above for the
plasticity solver it is given, and returns x, z and y. With frictional contacts (§9) it gives
a `GlobalMixedProblem` (the plasticity problem + the contact columns of H, b_k, μ, numerics MixedProblems/), solved
by `globalMixedProblem_driver`, which reuses this condensation. Before, the condensation was
written with Eigen in mechanics (`PlasticityCondensation`). The numerics version (`global_plasticity_driver.c`, CSparse)
uses the same formulas: selections of the blocks of W and H, H_σ⁻¹ block by block (3 × 3; a
sparse LU of H_σ otherwise), W_vv diagonal inverted entry-wise or factorized once
(`NM_LU_factorize`, columns of W_vv⁻¹ W_vσ solved one by one), M_p and its block structure
(`PlasticitySchurStructure`) for `PLASTICITY_2D_NSN`.

W and H are time-invariant (linear elasticity, `StressLinearTIR`): the full assembly
(`GlobalFrictionContact::preCompute`) is done at the first step by `Plasticity::assemble`,
and numerics builds the plasticity part of the condensation at the first call of its driver
and keeps it in the problem (`GlobalPlasticityProblem::condensation`). `Plasticity` keeps
the problem between the steps; `Plasticity::preCompute` afterwards only recomputes q and b,
and numerics q̃, q_p and the solution. The problem (and its condensation) is rebuilt when
the plasticity interactions change.

Cost of the condensation, footing (§8) 1 080 / 2 900 / 9 000 / 30 600 T3, 40 steps
(macOS arm64, Newton systems of `PLASTICITY_2D_NSN` on the velocities):

| T3 | Eigen (mechanics), once | C (numerics), once | Eigen, q_p and x (40 steps) | C, q_p and x (40 steps) | solver |
|---|---|---|---|---|---|
| 1 080 | 6.7 ms | 2.2 ms | 3.9 ms | 3.6 ms | 0.52 s |
| 2 900 | 18 ms | 6.4 ms | 10 ms | 9.5 ms | 1.98 s |
| 9 000 | 59 ms | 20 ms | 31 ms | 29 ms | 8.6 s |
| 30 600 | 211 ms | 73 ms | 107 ms | 99 ms | 48.8 s |

Same forces. The condensation is below 1 % of the run in both versions: C builds it 3 times
faster, and the peak memory at 30 600 T3 is 1.50 GB against 1.63 GB (the Eigen version kept
the selection matrices and copies of M_p and of its blocks in both formats). With contacts
(`footing_contact`, `block_on_rough_floor`), the contact part rebuilt at each step costs
0.1 to 1 ms per step in C, for 10 ms to 1 s of solver: 11.2 s (Eigen) / 11.9 s (C) and
2.24 s / 2.20 s, the differences being in the solver (the matrices differ by round-off: the
results of `footing_contact` differ by up to 1e-6 relative, within the tolerances of its
reference checks).

`Plasticity::setProblemDump(prefix, steps)` writes the problem passed to the driver (numerics
`.dat` format: `globalPlasticity_printInFile` without contacts, `globalMixedProblem_printInFile`
with contacts) into `<prefix>_<n>.dat` for the chosen calls n of `compute` (time steps);
`globalPlasticity_new_from_filename` / `globalMixedProblem_new_from_filename` read them
back. Until 2026-12-03 it wrote the condensed `PlasticityProblem` (or the `MixedProblem`
with contacts): the problems of the strip below (steps 1, 4, 10, 100) are the numerics test
data `plasticity_2d_vonmises_strip_<n>.dat` (`plasticity_2d_strip_test`, see
`docs/devel/PLASTICITY.md`). The global problem `global_plasticity_strip_vonmises.dat`
(strip, step 10) is a data of `global_plasticity_test` and `global_mixed_test`,
`MixedProblems/test/data/global_mixed_block_contacts.dat` (block on rough floor, step 20, 34
contacts) of `global_mixed_test`.

### Prescribed velocities in `fem::integrators::MoreauJeanGOSI`

The global integrator solves for x_{k+1} itself. The right-hand side is now computed from the
unmodified blocks,

    q_v = M v_k − h(1−θ) Bᵀσ_k + h F_ext,θ,   q_σ = S σ_k + h(1−θ) B v_k,

and a prescribed velocity v_j = g_j(t_{k+1}) is eliminated with the original column of W
(stored in `iterationMatrixBoundaryConditions` before its row and column are zeroed):
`q −= g_j W(:, j)` in the velocity **and stress** rows (−hθB(:, j) g_j), then
`q_j = W_jj g_j`. Before November 2026 the increment formula of `MoreauJeanOSI`
(Δv = g − v_k) was used and the stress rows were not corrected: a non-zero prescribed
velocity was added at every step (velocity growing linearly) with the wrong sign, and the
stress equation lagged one step. Zero prescribed velocities (all the existing examples) are
not affected (results equal up to round-off: `ballAgainstBernoulliBeam` 2e-10 on a column of
order 1e5, its comparison is now relative).

### H of stress interactions with boundary conditions (`OSNSMatrix::fillH`)

`fillH` zeroed the columns of an interaction block at the constrained **velocity** indices.
For a `StressLinearTIR` the block acts on the stresses: unrelated stress components were
removed from H (15 on the strip below, element 0 of a clamped beam). Stress interactions
are now skipped.

### Validation: strip with a circular hole (pytripopfem)

Quarter of a strip (x ∈ [0, 0.5], y ∈ [0, 1], hole of radius 0.25), mesh
`strip_with_circular_hole_72.msh` (41 nodes, 60 T3), plane stress, E = 210e3, ν = 0.3,
ρ = 7.8e-9, σ_y = 210, lumped mass, symmetry conditions on the bottom and left edges, top edge
pulled at v = 100, h = 1e-6, 100 steps, θ = 1. Reference: pytripopfem native T3 backend
(`examples/Strip_with_hole`, ipopt tolerance 1e-10, fenicsx-siconos-0.10 container).

| NSGS tolerance | sweeps (total / max per step) | max rel. diff u | σ | top reaction R |
|---|---|---|---|---|
| 1e-12 | ≈ 1e7 / 1e5 (cap reached at steps 1–10) | 4.0e-6 | 2.2e-4 | 4.4e-6 |
| 1e-8 | 5.4e6 / 7.3e4 | 2.8e-5 | 3.5e-4 | 7.1e-6 |

The reaction of the top edge rises linearly (7.997 at step 1) and saturates at 56.511
(pytripopfem 56.511; net-section limit load σ_y · 0.25 = 52.5, overestimated by the coarse
mesh); 23 elements are plastic at the end in both codes; ‖σ‖_vm ≤ σ_y to 4e-16. The ipopt
solutions of the reference have a natural-map error of 1e-7–2e-6 (Siconos NSGS: the
tolerance), which bounds the stress agreement. The step problems of pytripopfem, re-solved
by `plasticity_2d_driver` (M = W, q = −q_σ, per-element σ_y scaled by sqrt(A_e)), give the
same stresses (relative difference ≤ 1e-4, ipopt accuracy).

Tutorial: `siconos-tutorials/examples/mechanics/FEM/Plasticity/StripWithHole`
(`strip_with_hole.cpp`, NSGS tolerance 1e-8; 20 steps in the tests, about 25 s on an M-series
Mac; 100 steps, about 2 min, when run directly).

Unit test `SolidLinearTIDSTest::testVonMisesTension`: plane stress uniaxial tension of
`square_6.msh`, σxx = E ε then σ_y in every element (exact for T3), σyy = σxy = 0, to 2e-7
outside the dynamic transients (start of the loading, onset of yield: 6e-4, decaying in
3 steps); von Mises stress ≤ σ_y.

### Cost

The NSGS of numerics needs 4e4–1e5 sweeps per step on the strip (about 20 µs per sweep for
60 elements). The cost is in the solver, not in the condensation: NSGS needs as many sweeps on
pytripopfem's W directly. In this quasi-static regime (h = 1e-6 ≫ wave transit time 2e-8 s
through an element) W_red is dominated by the rank-deficient term h² B M⁻¹ Bᵀ (≈ 1e-2 against
S ≈ 5e-6), condition number ≳ 1e4, and Gauss–Seidel needs O(κ) sweeps. The NSGS relaxation
option does not help: it relaxes after the exact local solve, σ ← ω σ_loc + (1 − ω) σ_old,
which leaves the (strictly convex) elastic domain for ω > 1 (no convergence for ω ≥ 1.8);
ω = 1.5 gives no gain. A tolerance of 1e-8 instead of 1e-12 saves 40 % (reaction within
1.3e-6).

The global semi-smooth Newton of numerics (`PLASTICITY_2D_NSN`, see `docs/devel/PLASTICITY.md`)
is the default solver of `fem::nonsmooth_formulations::Plasticity`. With tolerance 1e-10 it runs
the 100 steps of the strip in 0.33 s (NSGS: ~100 s), with 4–9 iterations per plastic step and a
better agreement with pytripopfem (displacements 4.0e-6, reaction 4.5e-6, stresses 2.2e-4 —
ipopt's accuracy). Finer meshes of pytripopfem (same data):

| mesh (T3 elements, stresses) | NSN iterations per plastic step (mean / max) | time | memory | final reaction |
|---|---|---|---|---|
| 60, 180 | 8 / 9 | 0.33 s | | 56.51 |
| 636, 1 908 | 13 / 18 | 17 s | 0.25 GB | 53.33 |
| 1 446, 4 338 | 19 / 30 | 104 s | 1.3 GB | 52.94 |

The reaction converges to the limit load σ_y · 0.25 = 52.5 from above.

Before 2026-11-26 the 1446-element mesh took 167 s (636: 24 s), ~70 s of them in the kernel:
- the dense LU (`FullPivLU`) of the (n_v + n_σ)² iteration matrix in
  `fem::MoreauJeanOSI::initializeIterationMatrix` (~30 s), useless for
  `fem::MoreauJeanGOSI` (the one-step problem holds W): skipped there
  (`needsIterationMatrixLU()`);
- the renumbering of the graphs (`Topology::setProperties` at each step through
  `Simulation::initialize`, `updateIndexSets` at each Newton iteration): O(V + E), and all
  the element interactions share the solid, so the interaction graphs have n_el²/2 edges.
  `SiconosGraph::update_{vertices,edges}_indices` now return at once when the graph has not
  changed since the last renumbering (flags set by its mutators);
- `OSNSMatrix::fillW`/`fillH` (scan of the dense W and of the dense C of each
  `StressLinearTIR`) and the condensation at each step: done once (see above).

- the dense iteration matrix (n_v + n_σ)²: `fem::MoreauJeanGOSI` assembles W sparse
  (`MoreauJeanOSI::initializeSparseIterationMatrix`, graph property
  `iterationMatrixSparse`, read by `OSNSMatrix::fillW` instead of the dense
  `iterationMatrix`, left null), with the boundary conditions applied on the sparse matrix
  (columns of the prescribed velocities kept in `iterationMatrixBoundaryConditions`, rows and
  columns removed except the diagonal; no O(n²) symmetry check, W is not symmetric). The
  non-global `fem::MoreauJeanOSI` keeps the dense W and its LU.

The initialization of the 1446-element mesh takes 0.9 s, and the kernel ~3 % of a step: the
rest is the numerics NSN, 90 % of it in the sparse LU of the Newton matrix (CSparse `cs_lu`,
no supernodes). The memory is still quadratic in the number of elements: 0.92 GB at
initialization for 1446 elements, 2.85 GB for 2612 (3.5 GB with the dense W), 4.7 GB for
3372. On 2612 elements (heap of the running process): 2.2 GB are the edges of the interaction
graphs (one per pair of interactions, 2612² blocks of 256 B + 2 × 2612² of 32 B: every
element interaction is attached to the same solid, and the topology links the interactions
sharing a dynamical system), 0.5 GB the dense 3 × n_σ C of the `StressLinearTIR` (192 KB
each). The interaction edges are only used by the Delassus assembly of `LinearOSNS`
(extra-diagonal blocks, `OSNSMatrix::fillM`); the global problems (`GlobalFrictionContact`,
`Plasticity`) use W and H.

Fine meshes (2026-12-02; footing of §8, crossed T3, 40 steps, measured with `heap`/`sample`
on the running process, `MallocStackLogging=lite`). At 2 900 T3 the heap was 3.4 GB: 2.8 GB
of interaction-graph edges, 0.6 GB of dense C; 85 % of the time was the CSparse `cs_lu` of
the NSN (left-looking, the symbolic analysis `cs_sqr` < 1 %, so reusing it gains nothing),
10–14 % the dense C products of `StressLinearTIR`. Three changes:
- interaction-graph edges built on demand (`Topology::buildInteractionEdges`), only for
  `REDUCED_BLOCK` assemblies (`OneStepNSProblem::needsInteractionEdges`): `Plasticity` is
  a `GlobalFrictionContact` (assembly `GLOBAL`) and builds none (3.8 GB → 1.1 GB);
- `StressLinearTIR::element(solid, e)` stores C as (offset, 3 × 3 D) instead of a dense
  3 × n_σ matrix (`LagrangianR::contactMatrixColumnBlock`, inserted as one block by
  `OSNSMatrix::fillHtrans`; 1.1 GB → 0.49 GB, 66 s → 58 s);
- sparse LU of the NSN Jacobian with KLU (default, LGPL) or UMFPACK (`WITH_UMFPACK`, GPL)
  instead of CSparse: 2 900 T3 58 s → 35 s (KLU) / 15 s (UMFPACK); details and SuperLU in
  `docs/devel/PLASTICITY.md`, "Linear solver of the Newton steps".

9 000 T3: 524 s / 33 GB → 281 s (KLU; 2.6 GB with SuperLU), 70 s / 2.4 GB (UMFPACK); 30 600 T3 (§8):
2 951 s / 6.1 GB with KLU, 98 % of it in the KLU factorization (`klu_kernel`).

Newton systems condensed on the velocities (2026-12-03, `PLASTICITY_NEWTON_LINEAR_SYSTEMS.tex`,
`docs/devel/PLASTICITY.md`): the condensation gives numerics, besides M_p, its block
structure M_p = C − B_2 W_vv⁻¹ B_1 (`PlasticitySchurStructure`), and `PLASTICITY_2D_NSN`
factorizes at each iteration K_v = W_vv − B_1 D⁻¹ J_P R G B_2 on the velocities (D: 3 × 3
local Newton block of each element) instead of the Jacobian on the stresses. Same forces;
1 080 / 2 900 / 9 000 / 30 600 T3: 6.4 s → 0.66 s, 36.5 s → 2.4 s, 276 s → 9.9 s,
2 951 s / 6.1 GB → 52 s / 1.6 GB (KLU). Not yet for the problems with contacts
(`MIXED_NSN`).

Pattern and factorization of K_v kept between the iterations and the time steps, condensed
problem built once in the variables of the solver (2026-12-06, `docs/devel/PLASTICITY.md`,
"Pattern and factorization of K_v kept between the iterations"): footing 5 336 T3, 200
steps, KLU 21.7 s → 11.7 s; 23 421 T3 KLU 420 s → 302 s, UMFPACK 262 s → 202 s, same
forces.

With contacts (`MIXED_NSN`, 2026-12-07, `docs/devel/PLASTICITY.md`, "bordered system in a
fixed pattern"): every contact kept in the bordered system, which then has a fixed pattern
(same assembly code, `plasticity_nsn_velocity_matrix.{h,c}`), equilibrated and
refactorized. `footing_contact` 2 390 T3, KLU: μ = 0 16.2 s → 9.8 s, μ = 10 6.3 s → 2.85 s,
μ = 0.3 4.75 s → 2.83 s, same iterations and forces.

## 8. Drucker–Prager (Mohr–Coulomb) plasticity: footing

### Law

`DruckerPragerPlasticityNSL(η, θ, c')` (kernel): y = (σxx, σyy, √2 σxy) (tension positive,
Mandel notation) in the cone of the numerics `PlasticityProblem` in Mandel coordinates,

    ‖σ_T‖ ≤ η σ_N + c',   σ_N = −(σxx + σyy)/√2,   σ_T = ((σxx − σyy)/√2, √2 σxy),

i.e. R ≤ −η p + c'/√2 with p = (σxx + σyy)/2 and R = √(((σxx − σyy)/2)² + σxy²) (radius of the
Mohr circle), and the flow rule −(w + θ ‖w_T‖ e_N) ∈ N_K(y) (θ = 0: associated).
`mohrCoulombPlaneStrain(c, φ, ψ)` gives the Mohr–Coulomb criterion of the plane (exact in
plane strain when σzz is the intermediate principal stress), R ≤ −p sin φ + c cos φ:

    η = sin φ,   c' = √2 c cos φ,   θ = sin φ − sin ψ   (ψ: dilatancy angle).

(The dilatancy: on the yield surface the plastic strain rate ε̇_p = −w has
ε̇_N = (θ − η) ‖ε̇_T‖ = −sin ψ ‖ε̇_T‖.) The condensed problem `fem::nonsmooth_formulations::
Plasticity` passes the Drucker–Prager model (η, θ, c' per interaction) to the numerics; the
driver removes the cohesion by a translation and maps the Mandel coordinates to the cone
coordinates (orthogonal map). pytripopfem writes the same criterion c₀ cos φ − (sin φ/2) I − J ≥ 0 (I = σxx + σyy,
J = R): its η is sin φ / 2 and its dilatancy sin ψ / 2.

### Validation: half footing (pytripopfem `examples/Footing/half_footing.py`)

Soil [0, 2]², 639 T3 (`half_footing_2x2_b02_size01.msh`), plane strain, E = 1e7, ν = 0.3,
ρ = 1.5e3, lumped mass, c = 2e3, φ = 25°, smooth footing of half-width 0.2 pushed at
v_y = −0.01, h = 0.05, 40 steps. Reference: pytripopfem native T3 backend, its semi-smooth
Newton solver (`compute_sigma_RMA_DP_NEW_SCALED`, the NSGS warm start through the old
`sn.MohrCoulomb2DProblem` API skipped), fenicsx-siconos-0.10 container.

| ψ | max rel. diff. u | σ | footing reaction | reaction at step 40 |
|---|---|---|---|---|
| 25° (associated, θ = 0) | 3.9e-12 | 3.3e-11 | 2.1e-13 | −11 897.25 |
| 10° (θ = 0.249) | 6.9e-12 | 2.8e-11 | 4.3e-13 | −11 562.82 |

Both codes solve the step problems to ~1e-10, hence the round-off agreement; the parameter
mapping (η, c', θ) is thus validated for associated and non-associated flow. 590 elements are
on the yield surface at the end (yield function ≤ 1.5e-14 c cos φ); Prandtl's weightless
bearing capacity (−8 288 for the half footing) is overestimated by the T3 mesh and the small
domain. Cost: 13 s for 40 steps (NSN 7–13 iterations per step); NSGS reaches an error of 3e-4
after 2e4 sweeps on one of these problems. Tutorial:
`siconos-tutorials/examples/mechanics/FEM/Plasticity/Footing`; numerics test data
`plasticity_2d_druckerprager_footing_fem_40.dat`, `..._psi10_40.dat`.

### Convergence to the limit load: T3 locking, crossed triangles (2026-12-02)

T3 meshes lock in plane strain plastic flow (the associated flow imposes ε_v = sin ψ γ):
on graded unstructured meshes the smooth-footing force stays 37 % (h_min = 0.02) and 28 %
(h_min = 0.01) above Prandtl, with a slow trend. "Crossed triangles" (each quadrilateral cut
into 4 T3 by its diagonals, Nagtegaal, Parks and Rice 1974) remove the locking without a
new element. Tutorial script `Footing/footing_convergence.py` (meshes generated, `footing`
run on each, settlement 0.1 b, plateau reached at 0.03 b), domain [0, 2]², uniform
refinement h_max = 5 h_min:

| h_min | T3 | force / Prandtl | time, Newton on the stresses (KLU) | time, Newton on the velocities (§7) | peak memory (stresses / velocities) |
|---|---|---|---|---|---|
| 0.04 | 1 080 | 1.0966 | 6 s | 0.66 s | 0.66 / 0.06 GB |
| 0.02 | 2 900 | 1.0532 | 35 s | 2.4 s | 0.78 / 0.28 GB |
| 0.01 | 9 000 | 1.0264 | 281 s | 9.9 s | 2.5 / 0.77 GB |
| 0.005 | 30 600 | 1.0136 | 2 951 s | 52 s | 6.1 / 1.6 GB |

First order convergence from above (error 9.7, 5.3, 2.6, 1.4 %: ratios 1.83, 2.05, 1.94);
Richardson (order 1) on the two finest meshes, 2 F(h) − F(2h) = 8 294 = Prandtl to 0.08 %.
Refining only at the footing edge (h_max = 0.25) stalls near +4 % (the passive wedge reaches
x ≈ 1.5); L = 4 instead of 2 changes the force by 0.4 %. Until 2026-12-02 the 9 000 T3 mesh
took 524 s and 33 GB (quadratic memory of the interaction graph and of the dense C, CSparse
LU; §7, Cost). T6 elements are not needed for the limit load; they would remain useful for
the stress fields.

## 9. Plasticity with frictional contacts (MixedProblem)

`fem::nonsmooth_formulations::Plasticity` also accepts frictional contacts:
`NewtonImpactFrictionNSL` interactions of size 2 or 3, all of the same size, acting on the
velocities.

**Notation.**
- As in §7, x = [x_v; x_σ] (up to a permutation of the rows): σ the rows constrained by the
  plasticity interactions (the stresses), v the other rows (the velocities).
- The contacts act only on the velocities and the plasticity interactions only on the
  stresses. With the contact reactions r first,

      H = [H_v  0 ]      (d n_k contact columns, 3 n_c plasticity columns),
          [0   H_σ]

  i.e. W_vv x_v + W_vσ x_σ = q_v + H_v r, W_σv x_v + W_σσ x_σ = q_σ + H_σ z_p,
  u = H_vᵀ x_v + b_k, y = H_σᵀ x_σ + b_p. The contact columns must be zero on the rows σ
  (checked).
- The subscripts k and p of the local quantities (q_k, b_k, n_k; q_p, b_p, z_p) stand for
  contact and plasticity.

**Elimination.** The contact reactions r are kept and x_v is eliminated, with
X = W_vv⁻¹ H_v:

    x_v = W_vv⁻¹ (q_v + H_v r − W_vσ x_σ),   x_σ = H_σ⁻ᵀ (y − b_p),

    u   = H_vᵀ X r − H_vᵀ W_vv⁻¹ W_vσ H_σ⁻ᵀ y + q_k,
    z_p = H_σ⁻¹ W_σv X r + M_p y + q_p,

with

    q_k = H_vᵀ W_vv⁻¹ (q_v + W_vσ H_σ⁻ᵀ b_p) + b_k,

and M_p, q_p as in §7. The result is a numerics `MixedProblem` (`docs/devel/MIXED_PROBLEMS.md`):

    w = [u; z_p] = M [r; y] + q,

with a FRICTION_2D (or FRICTION_3D) block for the contacts, then the VON_MISES or
DRUCKER_PRAGER block in Mandel coordinates.

**Properties of M.**
- For a symmetric W_vv the off-diagonal blocks are opposite transposes. Hence M is
  non-symmetric, with a symmetric part equal to that of blockdiag(H_vᵀ X, M_p).
- The default solver is the global semi-smooth Newton `SICONOS_MIXED_NSN` (constructor
  argument `mixedSolverId`). The tolerance and the maximum number of iterations are taken
  from `numericsSolverOptions()`, and the iterations and error are copied back into them.
- The condensation is done by numerics (`GlobalMixedProblem`, `globalMixedProblem_driver`,
  on top of the condensation of §7). The plasticity part is reused while the plasticity
  interactions are unchanged.
- The contact part (H_v, X, M, q) is rebuilt at each step, because the active contacts
  change.
- `setProblemDump` writes the global problem (`globalMixedProblem_printInFile`: the contact and
  the plasticity columns of H as two matrices).

**Kernel fix.** `GlobalFrictionContact::postCompute` copied the multipliers with a stride of
`_contactProblemDim`. It now uses the `absolute_position` of each interaction, which is
needed when interactions of different sizes are mixed (2D contacts and 3-component stresses).

- Warm start: the previous reactions and stresses (`_warm_start`, see §7), kept per
  interaction (2026-12-04; before, per column of H: when one contact opened and another
  closed with the same problem size, the columns shifted and stresses / reactions went to
  the wrong elements / contacts); zero for a new interaction.

**Example.** Tutorial `mechanics/FEM/Plasticity/BlockOnRoughFloor`: a Mohr–Coulomb block
compressed between a rigid platen and a rough floor, with μ = μ_top = 0.3 and 256 T3
elements. It converges at every step (30 steps in 0.7 s, about 4 Newton iterations per
step).
- In the elastic regime, μ = 0 reproduces a roller bottom edge (plasticity-only path,
  `PLASTICITY_2D_NSN`) to 1e-9, and μ = 10 reproduces a clamped edge to 5e-10.
- In the plastic regime (top edge bonded), μ = 0 reproduces the roller bottom edge to 1e-12.
- With a frictionless floor and platen the block is a free mechanism at the plane strain
  Mohr–Coulomb limit load 2c cos φ/(1 − sin φ) L, reached to 3e-11.
- Contacts on a flat floor use a linear relation, y = (u_y, u_x).
- `NodeFem2d2DR` (and `NodeFem1d2DR`, `NodeFem2d3DR`) measured the signed norm of
  pc2 − pc1: without `fem::ContactDetection` updating pc2, a sliding node got the gap
  ±|u_x| and was deactivated. Since 2026-12-02 they measure n · (pc1 − pc2), exact for a
  node sliding along a flat obstacle (see "Contact geometry" below).
- A closed contact needs a positive activation threshold
  (`setConstraintActivationThreshold`): with a zero threshold, round-off of the normal
  velocity opens it.

**Contact geometry: rigid edges, moving obstacles (2026-12-02).** For a contact with a
moving or rotating rigid body, or with a finite edge that a node can leave, the contact frame
must follow the geometry:

- relation `fem::NodeRigidEdge2DR` (`mechanics/src/fem/native`): a node P = X + u of the
  solid against a straight edge [a, b] of a 2D rigid body q_b = (x_b, y_b, θ) (or of a
  fixed obstacle, edge in the world frame). Edges are given counterclockwise along the
  body boundary, the outward normal is on the right of a → b. With A = x_b + R a,
  t = R t₀, n = R n₀:

      y = (g, s),   g = n · (P − A),   s = t · (P − A),
      H_N = [nᵀ at the node | −nᵀ, −r × n],   H_T = [tᵀ at the node | −tᵀ, −r × t],

  with C = A + s t the projection of the node and r = C − x_b. H_N is the exact gradient
  of g (the derivative of the rotating normal gives −(P − x_b) × n, and P − C is along n),
  H_T v is the tangential velocity of the node relative to the material point of the body
  at C. y_1 = s is informative only (the friction law works on velocities);
- detection `fem::RigidEdgeContactDetection` (InteractionManager, `FemTools.hpp`): one
  manager per simulation, obstacles added with `addObstacle(candidate nodes, polygon,
  closed, body or nullptr, nslaw, activation distance, edge tolerance)`. At the beginning
  of each step each candidate node is assigned to the edge of largest signed distance
  (convex polygons) among the edges its projection falls on (± tolerance), and is a
  contact if g < activation distance. A contact keeps its edge while its projection stays
  on it: at a vertex both edges have g ≈ 0, and a switch decided by round-off rotated the
  contact frame under the warm-started reaction (the sticking footing corner node of
  `footing_contact` jumped to the side edge, then `MIXED_NSN` failed and every contact
  opened). Contacts get a `NodeRigidEdge2DR` interaction, which is updated when the node
  changes edge and unlinked when it is no longer a contact. Vertex contacts (projection
  outside every edge) are not detected: the edge tolerance must be physical (a fraction of
  the element size), so that a node sliding past a vertex stays on the edge;
- `fem::ContactDetection` (flat obstacle n · x = −gap) now places the contact point at the
  projection of the node for any normal (it assumed n = (0, 1)) and unlinks the
  interactions of the nodes it drops (they stayed in the model);
- validation: `SolidLinearTIDSTest::testNodeRigidEdgeRelation` (y, H_N against finite
  differences to 8e-11, H v against the relative velocity, translated and rotated body)
  and `testRigidEdgeContactDetection` (contact sets of a moving, rotated rectangle).
  BlockOnRoughFloor with the floor and a 3-dof platen in `RigidEdgeContactDetection`
  instead of the linear relations (scratch run): same platen force, floor force, corner
  displacement and yield function to 2e-9 for μ = μ_top = 0.3, the collapse and the
  sticking platen, and identical with the top edge bonded. The tangential reaction has
  the opposite sign: t is the edge direction, right to left for the floor.
- example: tutorial `mechanics/FEM/Plasticity/Footing/footing_contact.cpp`, a rigid strip
  footing (3-dof body) in frictional contact with the Mohr–Coulomb soil. μ = 10 reproduces
  the rough footing (v_x = 0, v_y prescribed) to 6e-9 over the 40 steps; μ = 0 reproduces
  the smooth footing (v_y prescribed) to 5e-10 while every footing node is in contact (26
  steps), then the edge node slides past the corner by more than the tolerance (0.05 b,
  half an element) and leaves: force −6 %. μ = 0.3 lies between the two (reference).

**Failures near the limit load (fixed 2026-12-01).** With a frictionless floor and the top
edge bonded, `MIXED_NSN` stopped at 200 iterations with an error of 1e-3 on 9 of the 30
steps (and `PLASTICITY_2D_NSN` on 4 steps with a roller bottom edge, whose force was then
wrong by a factor 4). Two causes, found by replaying the dumped problems:
- the warm start of the stresses was lost (see §7): the steps started from y = 0;
- the factor 10 of ρ of the full Newton steps made them cycle between active sets, and the
  merit phase (½‖Φ‖², Levenberg–Marquardt) stalled near 1e-3. With factor 1 every step
  converges (`docs/devel/PLASTICITY.md`, "Choice of ρ").

Now: the watchdog continues with full steps with factor 1 before the merit phase, and
`MIXED_NSN` uses factor 1 by default. Iterations over the 30 steps (frictionless floor, top
bonded): 3005 with 9 failures → 125; sticking platen (μ_top = 10): 1033 (6.2 s) → 136
(0.7 s).

**Limitation.** Plane strain Von Mises with T3 elements locks (isochoric flow).

## 10. Open points

- Kernel: `LinearOSNS::initVectorsMemory` zeroes `_w` at every step (called through
  `TimeStepping::initializeNewtonSolve`), contrary to its comment ("If one of them has
  already been allocated, nothing is done") and unlike `_z`. `Plasticity` works around it
  (`_warm_start`); other OSNS using `_w` as an initial guess are affected.
- `PLASTICITY_2D_NSN` factor of ρ: 10 was chosen from cold starts (strip problems); with
  the warm start restored it should be measured again on the time-stepping runs.

- The non-global `MoreauJeanOSI` path with stress interactions is untested.
- φ (Mohr–Coulomb cone) is not used.
- Energy balance of `ballAgainstPlasticBernoulliBeam`.
- Kernel costs for large meshes (§7, Cost): dense iteration matrix of SolidLinearTIDS and
  its dense LU, assembly of W and H at each step from dense matrices, dense C of
  `StressLinearTIR`; a sparse iteration matrix and a sparse/offset relation are needed.
- `PLASTICITY_2D_NSN`: new LU of H at each iteration (reuse the symbolic factorization).
- NSGS relaxation of the Plasticity solvers: relax before the projection (projected SOR) or
  forbid ω > 1.
- `StressLinearTIR` takes a dense C of size 3 × nσ per element (memory O(n_el²)); a sparse
  or offset-based relation is needed for large meshes.
- `MoreauJeanOSI::computeIterationMatrixBoundaryConditions` prints a warning (W not
  symmetric) for every SolidLinearTIDS with boundary conditions; the elimination uses
  columns only and is valid for a non-symmetric W.
