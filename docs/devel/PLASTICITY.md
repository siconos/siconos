# Plasticity component (`numerics/src/Plasticity`)

2D plasticity problems solved element by element (one "cone" per element): Drucker–Prager
(Mohr–Coulomb) with dilatancy and cohesion, Von Mises (J2), stresses in cone or Cartesian
coordinates.

## Files

| file | content |
|---|---|
| `PlasticityProblem.{h,c}` | problem, models (`Plasticity_DruckerPrager_model`: eta, theta, cohesion; `Plasticity_VonMises_model`: sigma_y), `stress_coordinates`, cohesion shift |
| `plasticity_2d_driver.c` | driver: Cartesian → cone change of variables, cohesion translation, trivial case, registry |
| `GlobalPlasticityProblem.{h,c}` | global problem (W, H, q, b, model), file I/O |
| `global_plasticity_driver.c`, `global_plasticity_condensation.h` | condensation of the global problem on the stresses, `globalPlasticity_driver` (plasticity solvers); the condensation is exported for `globalMixedProblem_driver` |
| `numerics/src/MixedProblems/GlobalMixedProblem.{h,c}`, `global_mixed_driver.c` | global problem with frictional contacts (plasticity problem + contact columns of H, b_k, μ), file I/O, `globalMixedProblem_driver` (mixed solvers) |
| `plasticity_2d_stress_coordinates.{h,c}` | Cartesian ↔ cone maps of stresses, strain rates, M and problems |
| `plasticity_2d_compute_error.{h,c}` | natural-map error (both models, cohesion, coordinates), `plasticity_2d_DruckerPrager_zero_is_solution` |
| `plasticity_2d_druckerprager.{h,c}` | Drucker–Prager local solvers: projection, projection with local iterations, return mapping, semi-smooth Newton |
| `plasticity_2d_local_newton.{h,c}` | semi-smooth Newton on the natural map of one element (line searches, rho, fallback), shared by Drucker–Prager and Von Mises |
| `plasticity_2d_onecone_nonsmooth_Newton_solvers.c` | Drucker–Prager semi-smooth Newton local solvers |
| `plasticity_2d_vonmises.{h,c}` | Von Mises domain, projection, error, return mapping, fixed point and semi-smooth Newton local solvers, their SolverOptions and registration |
| `plasticity_2d_nsgs.c`, `plasticity_2d_nsgs_generic_adapter.c` | NSGS (and generic NSGS) |
| `numerics/python/plasticity_pybind11.cpp` | Python: problems (`PlasticityProblem_new`, `PlasticityProblem_new_VonMises`), enums, `plasticity_2d_driver`, `plasticity_2d_compute_error`; `GlobalPlasticityProblem` (W, H, q, b), `globalPlasticity_new_from_filename`, `globalPlasticity_driver` |
| `Plasticity_options.h` | solver ids and options |
| `test/plasticity_2d_{simple_solve,vonmises,cohesion,cartesian}_test.c` | tests (see below) |

MixedProblems uses the same models per element (see `MIXED_PROBLEMS.md`).

## Problem and cone coordinates

For each element, the solvers work in cone coordinates sigma = (sigma_N, sigma_T1, sigma_T2).
These are the components of the 2x2 symmetric stress tensor in an orthonormal basis
(Frobenius inner product) whose first vector is along the identity:

    sigma_N  = −(sxx + syy)/sqrt2      (compression positive)
    sigma_T1 =  (sxx − syy)/sqrt2
    sigma_T2 =  sqrt2 sxy

so that:

* ||sigma_T|| = ||dev sigma|| (the in-plane deviator) = sqrt2 × (radius of the Mohr circle);
* sigma_N = −sqrt2 × (in-plane mean stress).

In mechanics terms, cone coordinates are **hydrostatic–deviatoric coordinates**:

* sigma_N is the hydrostatic (spherical) part of the stress;
* (sigma_T1, sigma_T2) are the components of the deviator in an orthonormal basis;
* the basis is the 2D Cartesian form of the Haigh–Westergaard frame. The Haigh–Westergaard
  (or Lode) coordinates (xi, rho, theta) are its cylindrical version.

The code keeps the name "cone" (`PLASTICITY_STRESS_COORDINATES_CONE`, `*_to_cone`) and the
N/T indices. They come from the second-order cone of the Drucker–Prager model and the friction
notation shared with the solvers. The coordinates themselves do not depend on the model: the
Von Mises yield set is a cylinder.


With w = M sigma + q (the strain rate, dual of the stress), the problem on each element is the
variational inequality

    sigma in K,   −(w + theta ||w_T|| e_N) in N_K(sigma),

where K is the yield set of the element and theta = 0 for Von Mises.

## Cartesian stress coordinates

### Change of variables

`PlasticityProblem::stress_coordinates`:

| value | stress s | strain rate w (dual) | P (sigma_c = P s) |
|---|---|---|---|
| `PLASTICITY_STRESS_COORDINATES_CONE` (default) | sigma_c | w_c | I |
| `..._CARTESIAN_MANDEL` | (sxx, syy, sqrt2 sxy) | (exx, eyy, sqrt2 exy) | P_M, orthogonal |
| `..._CARTESIAN_VOIGT` | (sxx, syy, sxy) | (exx, eyy, 2 exy) | P_M diag(1, 1, sqrt2) |

with

    P_M = [ −1/sqrt2  −1/sqrt2  0 ]
          [  1/sqrt2  −1/sqrt2  0 ]
          [  0         0        1 ]

The strain rate is mapped by the dual map, w_c = P^{-T} w_s, so that the power is preserved:
s·w_s = sigma_c·w_c (= sxx exx + syy eyy + 2 sxy exy).

Since N_{P^{-1}K}(s) = P^T N_K(P s), the variational inequality is invariant under this change
of variables: s solves the Cartesian problem (M_s, q_s) if and only if sigma_c = P s solves the
cone problem

    M_c = P^{-T} M_s P^{-1},   q_σ = P^{-T} q_s,

with the same model parameters (eta, theta, cohesion, sigma_y) in cone coordinates.

* Mandel's notation: P^{-T} = P, so M_c = P M_s P^T has the conditioning of M_s.
* Voigt's notation: P is not orthogonal (the shear row and column of each block are scaled by
  1/sqrt2 in M_c). The change of variables is still exact.

### Implementation: once and for all in the driver

The driver performs a general change of variables s = T y on every element
(`plasticity_2d_change_of_variables`), y being the unknown of the solved problem:

    T = P^{-1} D,   M_y = T^T M T,   q_y = T^T q,   w_y = T^T w,

with P the Cartesian → cone map (identity in cone coordinates) and D the plane stress
Von Mises scaling (identity otherwise, see "Plane stress: the ball model" below). Both are
composed into one 3x3 map, so M is transformed only once.

When T != I, `plasticity_2d_driver`:

1. builds M_y = T^T M T once (`plasticity_2d_matrix_change_of_variables`):
   * dense M: 3x3 blocks transformed in place in a copy;
   * sparse-block M with block sizes multiple of 3: each block of a copy is transformed, and
     the structure is kept;
   * otherwise (NM_SPARSE): products with sparse block-diagonal matrices, giving an NM_SPARSE
     result;
2. computes q_y = T^T q, and y = T^{-1} s for the initial guess;
3. solves the problem in y, a shallow copy of the problem that shares the model parameters
   (with the plane stress hypothesis replaced by the ball), so the cohesion translation and
   the trivial-case tests apply unchanged;
4. maps the solution back: s = T y, w = T^{-T} w_y.

The other entry points:

* The solvers and local solvers are not changed.
* `plasticity_2d_nsgs` and `plasticity_2d_nsgs_generic` called directly on a Cartesian or
  plane stress problem return an error (`info = 1`).
* `plasticity_2d_compute_error` accepts both coordinates. It computes w = M s + q in the given
  coordinates, then the natural-map error element by element on (P s, P^{-T} w).
* `plasticity_2d_problem_to_cone` returns a deep copy in cone coordinates;
  `plasticity_2d_problem_change_of_variables` returns a deep copy of the problem in y (the one
  the driver solves).
* `plasticity_printInFile` saves the coordinates, the Von Mises hypothesis and the cohesion
  (see "Data file format").

### Mechanical meaning in Cartesian coordinates

* **Drucker–Prager / Mohr–Coulomb**: with eta = sin(phi), ||sigma_T|| ≤ eta sigma_N + c is the
  in-plane Mohr–Coulomb criterion R_Mohr ≤ −sin(phi) p + c/sqrt2 (p the in-plane mean stress,
  tension positive). It is exact in plane strain when szz is the intermediate principal
  stress.
* **Von Mises**: ||sigma_T|| ≤ sqrt(2/3) sigma_y is the J2 criterion with
  szz = (sxx + syy)/2, i.e. plane strain with incompressible (rigid-plastic) flow:
  * pure shear yields at sxy = sigma_y/sqrt3;
  * plane strain uniaxial loading yields at sxx − syy = 2 sigma_y/sqrt3.
  This is the default hypothesis, `PLASTICITY_VONMISES_PLANE_STRAIN`.
* **Von Mises, plane stress** (szz = 0, `PLASTICITY_VONMISES_PLANE_STRESS`): see "Plane
  stress: the ball model" below.
* **Not covered**: elasto-plastic plane strain with nu < 1/2, where szz is an independent
  unknown (4 stress components).

## Drucker–Prager (Mohr–Coulomb)

### Model

    K = { ||sigma_T|| <= eta sigma_N + c },

* eta: cone coefficient;
* theta: dilatancy coefficient, entering through the term theta ||w_T|| e_N;
* c >= 0: the cohesion (`Plasticity_DruckerPrager_model::cohesion`), one value per cone, owned
  by the problem. NULL means no cohesion.

### Trivial solution

sigma = 0 solves a cone without cohesion if and only if q + theta ||q_T|| e_N is in the dual
cone:

    eta ||q_T|| <= q_N + theta ||q_T||     (plasticity_2d_DruckerPrager_zero_is_solution)

q_N >= 0 is enough only when theta >= eta. Both the driver (`plasticity_2d_checkTrivialCase`)
and the Newton local solver use this test.

### Cohesion: translation of the problem

With a = c/eta (eta > 0 is required when c != 0), K = K_eta − a e_N, where K_eta is the cone
without cohesion. For sigma~ = sigma + a (a = a e_N on each cone):

    w = M sigma + q = M sigma~ + q~,   q~ = q − M a,

and N_K(sigma) = N_{K_eta}(sigma~): sigma~ solves the problem without cohesion with q~.

* `plasticity_DruckerPrager_cohesion_shift` builds a. It returns NULL if there is no non-zero
  cohesion, and an error if eta <= 0 with c != 0.
* `plasticity_2d_driver`:
  * translates the problem (q~, and sigma~ = sigma + a as initial guess);
  * hides the cohesion during the solve, so the solvers and their error computation see the
    problem without cohesion;
  * solves, then translates back (sigma = sigma~ − a; q and the cohesion are restored).

  A solver called directly (e.g. `plasticity_2d_nsgs`) ignores the cohesion: use the driver.
* `plasticity_2d_compute_error` takes the cohesion into account (error on sigma + a).
* MixedProblems (`mixedProblem_set_druckerprager_cohesion`): the translation is done for each
  element in the element-wise Gauss–Seidel (q_e~ = q_e − M_ee a e_N, z_e~ = z_e + a e_N), and
  in `mixedProblem_compute_error`.
* Python: `PlasticityProblem_new(dim, M, q, eta, theta, cohesion=None)`.
* The data files do not store the cohesion.

### Return mapping: exact one-cone solver (`plasticity_2d_DruckerPrager_return_mapping`)

For a 3x3 local matrix M (any, not necessarily symmetric) and any dilatancy theta, the
solver enumerates the three possible cases:

* **elastic**: w = 0, sigma = −M^{-1} q, if it lies in K;
* **apex**: sigma = 0, if q + theta ||q_T|| e_N is in the dual cone;
* **sliding**: sigma on the boundary, sigma = sigma_N (1, eta t) with t = (cos phi, sin phi)
  and sigma_N > 0. The normality rule gives w_T = −lambda t and w_N = lambda (eta − theta),
  lambda >= 0, so

      sigma_N M a(phi) − lambda b(phi) = −q,   a = (1, eta cos phi, eta sin phi),
                                               b = (eta − theta, −cos phi, −sin phi).

  These 3 equations in (sigma_N, lambda, phi) are solvable only if det[M a, b, q] = 0:

  * this determinant is bilinear in a and b, i.e. a trigonometric polynomial of degree 2 in
    phi;
  * with tau = tan(phi/2), (1 + tau²)² det is a quartic in tau, solved by `BIQUADROOTS`
    (`utils/quartic.h`; lower degree when the leading coefficients vanish, phi = pi added);
  * for each real root: least-squares (sigma_N, lambda), then Newton's method on
    (sigma_N, lambda, phi) to round-off.

The solutions are the candidates with a zero natural-map residual (up to round-off).

* For a symmetric positive definite M and theta = 0 (associated flow, −w ∈ N_K(sigma)), the
  solution is unique: the closest-point projection of the trial stress −M^{-1} q on K in the
  M-norm.
* Otherwise there may be several solutions: non-associated flow (theta ≠ 0, e.g.
  theta = eta, the De Saxcé form shared with Coulomb friction) or non-symmetric M. The one
  closest to the input stress is returned, for continuity of the Gauss–Seidel iterations.
  (Before 2026-11-27 this note said theta = eta for the associated case, which was wrong.)

### Semi-smooth Newton (`plasticity_2d_DruckerPrager_semismooth_newton`)

The method works on the natural map

    Phi(sigma) = sigma − P_K(sigma − rho v),   v = w + theta ||w_T|| e_N,

with the generalized Jacobian H = I − J_P(y)(I − rho J_v):

* J_v = (I + theta e_N [0, n^T]) M, with n = w_T/||w_T|| (0 if w_T = 0);
* J_P is the Jacobian of the projection on K, with the same cases as `soc_projection_3d`:
  * 0 in the polar cone;
  * I inside K;
  * on the boundary, with P = alpha (1, eta u), alpha = (y_N + eta ||y_T||)/(1 + eta²) and
    u = y_T/||y_T||, the derivative of this formula.

The line searches, the rho strategy, the stopping test and the fallback to the return mapping
are those of the Von Mises Newton (`plasticity_2d_local_semismooth_newton`). The existing
`PLASTICITY_2D_ONECONE_NSN*` solvers (Alart–Curnier or natural map, ported from fc3d) remain:
they use a rho per component, static state, no line search by default, and a hybrid
projection loop.

On the random local problems of `plasticity_2d_druckerprager_test`, without fallback, the
Newton method takes 2.0 iterations on average and never fails.

## Von Mises (J2)

### Yield domain

`Plasticity_VonMises_model::hypothesis` (`PlasticityVonMisesHypothesis`) selects the yield set:

| hypothesis | yield set in cone coordinates | meaning |
|---|---|---|
| `PLASTICITY_VONMISES_PLANE_STRAIN` (default) | cylinder ‖sigma_T‖ ≤ sqrt(2/3) sigma_y | plane strain, szz = (sxx + syy)/2 |
| `PLASTICITY_VONMISES_PLANE_STRESS` | ellipsoid sigma_N²/2 + (3/2)‖sigma_T‖² ≤ sigma_y² | plane stress, szz = 0 |
| `PLASTICITY_VONMISES_BALL` | ball ‖sigma‖ ≤ sigma_y | plane stress in the scaled variables |

The rest of this section first describes the plane strain cylinder. The plane stress model is
described after the iterative solvers.

With the 3D J2 convention sigma_eq = sqrt(3/2) ||dev sigma||, the plane strain Von Mises domain
is the cylinder

    C = { sigma : ||sigma_T|| <= R },   R = sqrt(2/3) sigma_y,

where `sigma_y` (parameter of `Plasticity_VonMises_model`) is the **uniaxial yield stress**.

The previous implementation had three problems:

* it used Cartesian components (sigma_x, sigma_y, tau_xy) with the plane-stress formula;
* it applied a radial scaling of the whole stress, which is not a projection;
* the data file `plasticity_2d_vonmises_example1.dat` used Drucker–Prager-like data.

### Problem

The normal cone N_C(sigma) is:

* {0} inside C;
* {lambda sigma_T/R, lambda >= 0} on the boundary, with no N component.

Hence, with sigma in C and −w in N_C(sigma), equivalently sigma = P_C(sigma − rho w) for any
rho > 0:

* w_N = 0: the plastic flow is isochoric, and sigma_N is not constrained by the yield
  condition;
* w_T = −lambda sigma_T / R, lambda >= 0, lambda (R − ||sigma_T||) = 0.

The Euclidean projection P_C is the radial return of sigma_T, with sigma_N unchanged
(`plasticity_2d_projectionOnVonMises`). The natural-map residual sigma − P_C(sigma − w) is used
by `plasticity_2d_compute_error` (absolute error, as for Drucker–Prager) and by
`mixedProblem_compute_error`.

sigma = 0 lies inside C, so it is a solution only if q = 0.

### Return mapping: exact one-element solver (`plasticity_2d_vonMises_return_mapping`)

When M is symmetric positive definite, the one-element problem is the optimality condition of
min 1/2 sigma^T M sigma + q^T sigma over C. Its solution is the closest-point projection, in
the M-norm (M is a compliance), of the trial stress −M^{-1} q on C, i.e. the classical return
mapping. The solver computes it exactly, also for a non-symmetric M.

For a 3x3 local matrix M (column-major), w_N = 0 gives

    sigma_N = −(q_N + M_NT sigma_T) / M_NN

and a 2D problem on the disk D_R:

    S sigma_T + q~ in −N_{D_R}(sigma_T),   S = M_TT − M_TN M_NT / M_NN,
                                            q~ = q_T − M_TN q_N / M_NN.

* Elastic case: sigma_T = −S^{-1} q~, if its norm is <= R.
* Plastic case: (S + mu I) sigma_T = −q~ with ||sigma_T|| = R and mu = lambda/R > 0.
  * The scalar equation g(mu) = 1/||sigma_T(mu)|| − 1/R = 0 is increasing, and concave for a
    symmetric S (as in trust-region subproblems).
  * It is solved by Newton's method from mu = 0, safeguarded by bisection on a bracket
    [lo, hi].
  * hi = ||q~||/R is enough when the symmetric part of S is positive semi-definite. Otherwise
    hi is doubled until ||sigma_T(hi)|| <= R.
  * Finally sigma_T is scaled to ||sigma_T|| = R.

The solver requires M_NN > 0 and S + mu I invertible. It returns 1 otherwise, and 2 if the
scalar equation is solved only to ~1e3 eps.

### Iterative one-element solvers on the natural map

These solvers use the same options as the friction local solvers (`Plasticity_options.h`,
`PLASTICITY_NSN_*`). Their stopping test is ||sigma − P_C(sigma − rho0 w)|| <= tol (1 + ||sigma||),
with rho0 = 1/||M||_2 (power iteration on M^T M).

**Fixed point** (`plasticity_2d_vonMises_fixed_point`, id `PLASTICITY_2D_ONECONE_VONMISES_FP`):
sigma <- P_C(sigma − rho (M sigma + q)). Default: 1000 iterations, tol 1e-14.

The step rho is set by `iparam[PLASTICITY_NSN_RHO_STRATEGY]`:

* `..._RHO_STRATEGY_CONSTANT`: rho = `dparam[PLASTICITY_NSN_RHO]` (0 means rho0);
* `..._SPECTRAL_NORM` (and the other spectral variants): rho = rho0;
* `..._ADAPTIVE` (default), as in the friction local iteration solvers:
  * rho is multiplied by 2/3 until rho ||w(sigma+) − w(sigma)|| <= 0.9 ||sigma+ − sigma||, at
    most `iparam[PLASTICITY_NSN_LINESEARCH_MAX_ITER]` times (default 10);
  * rho is multiplied by 3/2 when that ratio is below 0.3.

**Semi-smooth Newton** (`plasticity_2d_vonMises_semismooth_newton`, id
`PLASTICITY_2D_ONECONE_VONMISES_NSN`), on Phi(sigma) = sigma − P_C(sigma − rho w(sigma)).
Default: 50 iterations, tol 1e-14.

* Generalized Jacobian: H = I − J_P(y)(I − rho M), with y = sigma − rho w. J_P = I inside C.
  Outside C, J_P is the identity on sigma_N and (R/||y_T||)(I − n n^T) on sigma_T, with
  n = y_T/||y_T||.
* Options:
  * rho strategy: constant, or spectral norm (default);
  * `iparam[PLASTICITY_NSN_LINESEARCH]`: Armijo (default), Goldstein–Price or none, on
    1/2 ||Phi||^2, with `iparam[PLASTICITY_NSN_LINESEARCH_MAX_ITER]` steps (default 20);
  * `iparam[PLASTICITY_NSN_HYBRID_STRATEGY]`: any value other than `NO` (the default is one of
    them) falls back to the return mapping when the Newton method does not converge.

### Plane stress: the ball model

**Yield set.** In plane stress (szz = 0), with p = (sxx + syy)/2 and d = (sxx − syy)/2,

    sigma_eq² = sxx² + syy² − sxx syy + 3 sxy² = p² + 3 (d² + sxy²)
              = sigma_N²/2 + (3/2) ||sigma_T||²   <= sigma_y²

This is an ellipsoid with semi-axes sqrt2 sigma_y along N and sqrt(2/3) sigma_y along T. The
hydrostatic part is bounded:

* equibiaxial tension sxx = syy = sigma_y is on the surface (sigma_N = −sqrt2 sigma_y);
* uniaxial tension sxx = sigma_y is on the surface;
* pure shear yields at sxy = sigma_y/sqrt3, as in plane strain.

The flow is normal to the ellipsoid, so w_N ≠ 0: in plane stress the in-plane flow is not
isochoric, because ezz is free.

**Change of variables.** With

    sigma = D y,   D = diag(sqrt2, sqrt(2/3), sqrt(2/3)),

the ellipsoid becomes the ball ||y|| <= sigma_y (D does not depend on sigma_y, so it is the
same for all the elements). The strain rate is mapped with the dual map, w_y = D w, so the
power is preserved. The driver composes D with the Cartesian map (T = P^{-1} D), solves the
problem in y with the hypothesis `PLASTICITY_VONMISES_BALL`, and maps the solution back. The
solution of the problem is the same as with a projection on the ellipsoid in the
sigma-metric: only the metric of the natural map changes (the error is measured in y).

`plasticity_2d_compute_error` on a plane stress problem computes the error in y:
y = D^{-1} sigma, w_y = D w, error of the ball.

**Ball local solvers** (`plasticity_2d_vonmises.c`, selected by the hypothesis of the local
problem, with the same solver ids as the cylinder):

* projection: P_B(y) = y min(1, sigma_y/||y||) (`plasticity_2d_projectionOnVonMisesBall`);
* return mapping (`plasticity_2d_vonMises_ball_return_mapping`):
  * elastic trial y = −M^{-1} q;
  * plastic case: (M + mu I) y = −q with ||y|| = sigma_y, mu = lambda/sigma_y > 0;
  * the scalar equation 1/||y(mu)|| = 1/sigma_y is solved by the same safeguarded Newton as
    for the cylinder (`vonmises_shifted_norm_equation`, here in dimension 3 and without the
    Schur complement on N);
  * this is the classical plane stress closest-point return mapping, in the M-metric;
* fixed point and semi-smooth Newton on the natural map
  (`Plasticity2DVonMisesLocalParameters::ball = 1`): J_P = I inside the ball and
  (sigma_y/||y||)(I − u u^T), u = y/||y||, outside;
* one projection step (`PLASTICITY_2D_ONECONE_ProjectionOnCone`): y <- P_B(y − rho w),
  rho = 1/M_NN.

MixedProblems Von Mises blocks are plane strain only.

## Error and scaling (`plasticity_2d_compute_error`)

The error is scaled as in `fc3d_compute_error`, with the same option indices and values.

For each element e, the quantities are computed in the variables of the solvers (cone
coordinates, cohesion shift, plane stress scaling):

* r_e, the stress;
* v_e, the modified strain rate: w + theta ||w_T|| e_N for Drucker–Prager, w for Von Mises;
* F_e = r_e − P_K(r_e − rho_e v_e), the natural-map residual. rho_e balances the stress and
  the strain rate, which have different units: see "Balancing rho" below.

The error is then:

* scope `PLASTICITY_SCALING_SCOPE_PER_CONE` (default): sqrt(sum_e ||F_e||² / s_e²), where s_e
  is computed from r_e and v_e;
* scope `PLASTICITY_SCALING_SCOPE_PER_VECTOR`: ||F|| / s, where s is computed from the whole
  vectors.

The scale combines the norms of r and v (v with its reference |T M z| + |T q|, see
`docs/devel/NATURAL_MAP_ERROR.md`), safeguarded by s_min = delta max_e s_e (relative to the
problem, delta = 1e-8, `dparam[NATURAL_MAP_ERROR_DPARAM_SAFEGUARD]` (30); a negative value gives
the former max(1, ·)):

| option | values |
|---|---|
| `iparam[PLASTICITY_SCALING_NORM]` (24) | `EUCLIDEAN` (default); `NO` (no scaling); `CONE` \|x_N\| + \|\|x_T\|\|; `CONE_ETA` \|x_N\| + eta \|\|x_T\|\| (Von Mises: eta = 1); `CONE_WEIGHTED` sqrt(x_N² + alpha \|\|x_T\|\|²) |
| `iparam[PLASTICITY_SCALING_REDUCTION]` (26) | `MIXED` (default, value 0 since 2026-11-30): \|r\| + \|v\|; `MEAN` (1): geometric mean; `MAX` (2): min(max(s_min, \|r\|), max(s_min, \|v\|)) |
| `iparam[PLASTICITY_SCALING_SCOPE]` (25) | `PER_CONE` (default), `PER_VECTOR` |
| `iparam[PLASTICITY_SCALING_RHO]` (27) | `ELEMENT` (default): rho_e = 1/\|\|M_ee\|\|_2; `GLOBAL`: rho = 1/max_e \|\|M_ee\|\|_2; `ONE`: rho = 1 (as in fc3d) |
| `dparam[PLASTICITY_SCALING_ALPHA]` (5) | alpha of `CONE_WEIGHTED` |

**Defaults.** `plasticity_2d_nsgs_set_default` (used by `PLASTICITY_2D_NSGS` and
`PLASTICITY_2D_NSGS_GENERIC`) sets `EUCLIDEAN`, `PER_CONE`, `MIXED` and `ELEMENT`, and
`options == NULL` gives the same defaults. The error is then relative to the stress of each
element, and it does not depend on the units of the strain rate. The NSGS passes its options
to the error, so these options are set on the NSGS options. The enum values are those of
fc3d (`natural_map_error.h`): options created for another solver (zero-initialized) give
`EUCLIDEAN`, `PER_CONE`, `MIXED`, but rho = 1 (`PLASTICITY_SCALING_RHO_ONE` is the value 0 of
the plasticity rho option, which is computed in the variables of the solvers and distinct from
the generic `NATURAL_MAP_ERROR_IPARAM_RHO`). `NO` with `ONE` gives the former absolute error. Python: `sn.params.PLASTICITY_SCALING_*`, and
`plasticity_2d_compute_error(problem, stress, w, tol, options=None)`.

**Scaling on the footing problems.** There, |sigma_e| ~ 3e2–5e3 while |w_e| < 4e-4 (M is a
compliance, ~1e-6). The default scaling (min of the safeguarded norms) is then 1, so the
error stays absolute. With the new Drucker–Prager Newton local solver:

| scaling | tol 1e-10 | tol 1e-12 | tol 1e-14 |
|---|---|---|---|
| `NO` (absolute) | ok (error 2e-12) | stalls at 2e-12 | stalls |
| default (`EUCLIDEAN`, `PER_CONE`, `MAX`) | ok (2e-12) | stalls at 2e-12 | stalls |
| `PER_CONE`, `MEAN` | ok (5e-14) | ok, 3016 iterations | stalls at 4e-14 |
| `PER_CONE`, `MIXED` | ok (1e-15) | ok, 3016 iterations | ok, 3636 iterations (8e-16) |
| `PER_VECTOR`, `MIXED` | ok (9e-17) | ok, 3016 iterations | ok, 3636 iterations |

At tolerance 1e-10 the NSGS stops after the same number of iterations (2388) with every
scaling: the stop is decided by the light (incremental, relative) error, and the final
full-error check passes.

**Balancing rho.** The natural map with rho = 1 compares a stress with a strain rate. The
scales of r and v (and the reductions) are then meaningful only if both have comparable
magnitudes, which is not the case for compliance problems (|sigma| ~ 5e3, |w| < 4e-4 on the
footing problems). With rho_e = 1/||M_ee||_2, computed on the diagonal block T^T M_ee T in
the variables of the solvers, rho_e v_e is a stress. The solutions are the same (zero of the
natural map for any rho > 0), and the error no longer depends on the units of the strain
rate: (kappa M, kappa q) gives the same error, which is checked by the test.

The choice of the reduction still matters with rho_e. In each element one of the two
variables usually vanishes: w = 0 for an elastic element (sticking contacts in fc3d). Then
the per-cone `MAX` scale min(max(1, |r_e|), max(1, |rho_e v_e|)) is 1, and the error of the
element stays absolute in stress units (floor eps |sigma_e|). On the footing problem, with
rho_e and the new Drucker–Prager Newton local solver:

| scaling (rho_e) | tol 1e-12 | tol 1e-14 |
|---|---|---|
| `PER_CONE`, `MAX` | stalls at 4e-12 | stalls |
| `PER_CONE`, `MEAN` | ok, 3600 iterations | stalls at 1e-13 |
| `PER_CONE`, `MIXED` | ok, 3323 iterations | 1.06e-14 (floor ~1e-14) |
| `PER_VECTOR`, `MAX` | ok, 3296 iterations | 1.01e-14 |
| `PER_VECTOR`, `MIXED` | ok, 3016 iterations | ok, 3636 iterations (8e-15) |

The objection to `MIXED` (it under-reports the error of the smaller variable when the two
have different magnitudes, `Error_SOC_natural_map.tex`) is removed by rho_e. `PER_CONE` +
`MIXED` + `ELEMENT`, the default since 2026-11-25, gives an error relative to the stress of
each element.

With the default error, all the Drucker–Prager local solvers converge at tolerances 1e-10
and 1e-12 on the footing problems (see the table of the next section). The floor of the
default error is ~1e-14.

**Local errors.** The local solvers measure their error with the same scaling, through
`plasticity_2d_DruckerPrager_local_scaled_error`: ||F|| / max(1, ||r|| + rho ||v||), with
rho = 1/||M_loc||_F. This is used by the old Newton solvers (`plasticity_2d_compute_local_error`)
and by the projection with local iterations. The local tolerance (1e-14 by default) is thus
relative, like the global one. Before, the old Newton solvers used ||F|| / ||q_loc||, which
on compliance problems (|q_loc| ~ 1e-4) could not reach the local tolerance. The projection
with local iterations used the squared absolute residual.

The Frobenius norm is used for rho (local and global errors): it is cheap and within a factor
sqrt(3) of ||M||_2. With a power iteration at every evaluation, the old Newton solvers were
15 times slower.

## Global semi-smooth Newton (`PLASTICITY_2D_NSN`, `plasticity_2d_nsn.c`)

NSGS needs O(cond(M)) sweeps: on the problems of a FEM solid in a quasi-static regime
(`plasticity_2d_vonmises_strip_*.dat`, cond(M) ≳ 1e4) it takes 5e4–7e4 sweeps, and its
stresses are only accurate to about cond(M) × tolerance. `PLASTICITY_2D_NSN` solves the whole
problem by a semi-smooth Newton method. It works on the problem given by
`plasticity_2d_driver` after the change of variables (cone coordinates; Von Mises cylinder or
ball; Drucker–Prager without cohesion).

**Natural map.** For each element e, with w = M σ + q,

    Φ_e(σ) = σ_e − P_{K_e}(σ_e − ρ_e v_e(w)),

v_e = w_e (Von Mises), v_e = w_e + θ_e ‖w_eT‖ e_N (Drucker–Prager, dilatancy). An element of
the generalized Jacobian is

    H = (I − J_P) + J_P R G M,

J_P = blockdiag(J_P,e) the Jacobians of the projections at y_e = σ_e − ρ_e v_e
(`plasticity_2d_vonMises_projection_jacobian`, `plasticity_2d_DruckerPrager_projection_jacobian`,
the same as in the one-element Newton solvers), R = blockdiag(ρ_e I), G = blockdiag(∂v_e/∂w_e).
H has the sparsity of M; the Newton direction H d = −Φ is computed by a sparse LU (`NM_LU_solve`).
H was checked against finite differences of Φ (relative difference 1e-10).

**Globalization** (`iparam[PLASTICITY_NSN_GLOBALIZATION]`):

* `WATCHDOG` (default): phases of full Newton steps σ ← σ + d and of steps on the merit
  function below (see "Watchdog" after this list). The full steps correct the active set
  (plastic elements) for all the elements at once, like a primal-dual active set method; the
  residual is not monotone.
* `MERIT`: merit function only, chosen automatically:
  * *QP objective* when the problem is a convex QP — associated flow (Von Mises, Drucker–Prager
    with θ = 0) and M symmetric (`‖M − Mᵀ‖∞ ≤ 1e-12 ‖M‖∞`): f(σ) = ½ σᵀMσ + qᵀσ over K, feasible
    iterates (the initial guess is projected), Armijo search along the projected arc
    σ(t) = P_K(σ + t d) (f(σ(t)) ≤ f(σ) + 1e-4 wᵀ(σ(t) − σ) + 16 ε |f(σ)|, the last term
    accepting the decreases below the round-off of f), projected gradient arc P_K(σ − t R w)
    when the Newton arc gives no decrease (projected Newton, Bertsekas). When both arcs fail,
    the full projected Newton step P_K(σ + d) is taken if it decreases the error of
    `plasticity_2d_compute_error` (the stopping test), and the iteration stops otherwise (see
    "Full Newton step on the error" below);
  * *natural map* ½‖Φ‖² otherwise (dilatancy, non-symmetric M): Armijo line search,
    Levenberg–Marquardt direction `(HᵀH + λI) d = −HᵀΦ`, λ = c‖Φ‖, when the iteration stalls or
    H is singular (`nonsmooth_newton_levenberg_marquardt.h`).
* `NONE`: full steps only (returns the best iterate).

**Watchdog** (2026-12-01, shared with `SICONOS_MIXED_NSN`; constants
`PLASTICITY_NSN_WATCHDOG_*` in `Plasticity_options.h`). Progress in a phase is an error
(`plasticity_2d_compute_error`) below `PROGRESS` (0.99) times the best error of the phase,
its starting point excluded.

* A full-step phase ends after `NO_PROGRESS` (10) steps without progress, after
  `ITERATIONS` (50) steps, or on a non-finite iterate or a singular system. If the factor c
  of ρ (`dparam[PLASTICITY_NSN_RHO_FACTOR]`) is > 1, the first such end starts a new
  full-step phase with c = 1 from the best iterate (2026-12-01, see "Choice of ρ"); then the
  merit phase starts from the best iterate of all the phases.
* A merit phase returns to full steps when the error is below `DECREASE` (0.1) times the
  error it started from (the full steps then start from the current iterate), or when it
  stalls, `NO_PROGRESS` steps without progress (the full steps then restart from the best
  iterate).
* The no-progress window doubles at each return (10, 20, 40, capped at 50): the full steps are
  deterministic, and restarting them from the same iterate with the same window would repeat
  them. After `MAX_CYCLES` (5) returns the merit phase continues to the end.
* Without convergence, the best iterate is returned (whatever the globalization).

Why (tutorial `BlockOnRoughFloor` with a rigid platen in sticking contact, `SICONOS_MIXED_NSN`,
step 17):

* Progress is measured among the iterates of the phase, not against its starting point. A
  cold or warm start may have a small error far from the solution. From z = 0 the error was
  1.7e-2, then 5 to 9 while the full steps identify the active set, below 1.7e-2 again at
  iteration 22 only, then quadratic convergence (25 iterations, 1e-13). The former test (10
  full steps without a new best error, the starting point included) switched at iteration 10.
* The merit phase may stall: ½‖Φ‖² with Levenberg–Marquardt stayed at ‖Φ‖ = 2.97e4, error
  3.86, for 188 iterations (a stationary point of the merit function), and the former
  watchdog never left it. With the return to full steps, that step converges in 46
  iterations (11 full steps, 11 merit steps, then full steps).
* A sufficient decrease (0.99) is needed: in the stalled merit phase the error still
  decreased in the 4th digit at each iteration, which counted as progress.
* The former watchdog (full steps for 50 iterations, then the merit function for good) is
  the special case of a single cycle. On the Plasticity test problems the iterations are
  unchanged, except `footing_1` (one element, the full steps cycle): 51 → 13.

**Full Newton step on the error (QP merit, 2026-12-01).** Near the solution, the decrease
f(σ) − f(σ*) is O(‖σ − σ*‖²) while f itself is O(‖σ‖² ‖M‖): the Armijo tests on f fail by
round-off although the Newton step is good (quadratic convergence of Φ). On the strip
problem `plasticity_2d_vonmises_strip_10.dat` with the merit function alone, |Φ| goes from
1.9e-3 to 8.2e-7 (error 4.7e-7 → 2.1e-10), then no arc step is accepted and the method
stopped at 2.1e-10 > 1e-10 (the watchdog, which takes full steps, reached 5.8e-13). The last
resort is the full projected step P_K(σ + d), accepted only if the scaled error decreases: the
error is the quantity the stopping test needs, it is not subject to the cancellation of f, and
requiring its decrease keeps the method from leaving the basin when the search failed far
from the solution (the iteration then stops as before, `info = 1`). With it the strip problem
converges in 34 iterations to 7e-15. The counter "accepted on the error" of the final verbose
line reports these steps. The same fallback is used by `SICONOS_MIXED_NSN`
(`MIXED_PROBLEMS.md`).

The default options of `PLASTICITY_2D_NSN` set the error scaling of the NSGS
(`PLASTICITY_SCALING_*`: EUCLIDEAN, per element, MIXED, ρ_e = 1/‖M_ee‖, α = 1) since
2026-12-01. They were left at 0, i.e. ρ = 1 and α = 0: with a Drucker–Prager cohesion, the
error is computed for σ + c/η e_N, and with ρ = 1 the strain rate (compliance problem,
‖M_ee‖ ~ 1e-6) was negligible against c/η, so that σ = 0 had an error of 6e-12 and the
method stopped at iteration 0 (elastic check of the tutorial `BlockOnRoughFloor`, cohesion
× 1000). With ρ_e the error of σ = 0 is 1e-5 and the method converges in one iteration.

**Choice of ρ** (`iparam[PLASTICITY_NSN_RHO_STRATEGY]`, `dparam[PLASTICITY_NSN_RHO_FACTOR]`).
ρ_e decides which elements a full Newton step treats as plastic (through y_e), so it shapes
the path of the full steps. Default: ρ_e = c ‖M_ee⁻¹‖₂ = c/λ_min(M_ee) with c = 10 for the
full steps and c = 1 in the merit phase (`INVERSE_SPECTRAL_NORM`; `SPECTRAL_NORM`:
ρ_e = c/‖M_ee‖₂). Experiments on the FEM strip problems (60 to 1446 elements) and the footing
problems, number of full steps from a zero initial guess:

| ρ_e | strip 1446, step 10 | strip 636, step 18 | strip 60, step 100 | footing 100 |
|---|---|---|---|---|
| 1/‖M_ee‖₂ | – | 73 | 19 | 11 |
| ‖M_ee⁻¹‖₂ | 80 | 19 | 11 | 12 |
| 10 ‖M_ee⁻¹‖₂ (default) | 23 | 12 | 9 | 9 |
| 30 ‖M_ee⁻¹‖₂ | 18 | 11 | 7 | 12 |
| 100 ‖M_ee⁻¹‖₂ | 15 | 11 | 7 | diverges |
| ‖(M⁻¹)_ee‖₂ | 8 | 6 | 4 | diverges |

The full steps converge fastest for ρ in a window (too large: no convergence). The diagonal
block of M⁻¹ (the effective compliance of the element in the coupled problem, 5e3–2e4 times
‖M_ee⁻¹‖ on the strip) is at the edge of this window and fails on several problems; c = 10 is
robust on all the problems tried. With c = 10 the one-cone `footing_1` problem cycles and is
solved by the watchdog (50 full steps, then 2 merit iterations); the merit phase converges
faster with c = 1 (strip step 10: 33 iterations, 196 with c = 10).

Near a limit load c = 10 fails (2026-12-01). Tutorial `BlockOnRoughFloor` with a roller
bottom edge and the top edge bonded to the platen (plasticity only, 256 elements, 30 steps;
dumped problems replayed with the warm start of the time stepping): with c = 10 the full
steps cycle at steps 7, 14, 21, 28 and the merit phase (½‖Φ‖², dilatancy) stalls at an error
of 7e-4 (200 iterations, 1445 in total); with c = 1 every step converges in at most 7
iterations (105 in total). Hence the watchdog falls back to full steps with c = 1 before the
merit phase: 466 iterations, no failure, and no change on the problems where c = 10
converges (strip 1490 steps 10 and 11: 22 iterations, against 65 and 115 with c = 1; strip
684, footing, `footing_1`: unchanged). `SICONOS_MIXED_NSN` uses c = 1 by default
(`MIXED_PROBLEMS.md`).

**Options.** `iparam[SICONOS_IPARAM_MAX_ITER]` (100), `dparam[SICONOS_DPARAM_TOL]` (1e-10,
`plasticity_2d_compute_error`, the error of the NSGS solvers),
`iparam[PLASTICITY_NSN_GLOBALIZATION]` (`WATCHDOG`), `iparam[PLASTICITY_NSN_RHO_STRATEGY]`
(`INVERSE_SPECTRAL_NORM`), `dparam[PLASTICITY_NSN_RHO_FACTOR]` (10),
`iparam[PLASTICITY_NSN_LINESEARCH_MAX_ITER]` (30), `iparam[PLASTICITY_NSN_LM_FALLBACK]` (1),
`dparam[PLASTICITY_NSN_LM_COEF]` (1).

**Results** (macOS arm64, zero initial guess; NSGS tolerance 1e-8, NSN 1e-10, default options):

| problem | NSGS sweeps | NSN iterations |
|---|---|---|
| strip step 1 (elastic) | 72 894 | 1 |
| strip step 4 (1 plastic element) | 72 365 | 4 |
| strip step 10 (18 plastic) | 53 216 | 7 |
| strip step 100 (23 plastic) | 52 575 | 9 |
| footing 100, θ > 0 (natural map) | | 9 |
| footing 100, θ = 0 | | 9 |
| Von Mises footing 100 | | 5 |

NSN and NSGS stresses differ by 4e-5 relative on the strip: the error of NSGS
(cond(M) × 1e-8). In the FEM simulation of the strip (100 steps, warm start from the previous
step, tolerance 1e-10; meshes of pytripopfem):

| mesh (T3 elements, stresses) | NSN iterations per plastic step (mean / max) | time | final reaction |
|---|---|---|---|
| 60, 180 | 8 / 9 | 0.33 s | 56.51 |
| 636, 1 908 | 13 / 18 | 24 s | 53.33 |
| 1 446, 4 338 | 19 / 30 | 167 s | 52.94 |

(NSGS: about 100 s on the 60-element mesh.) The number of iterations grows slowly with the
mesh. On the 1446-element mesh, a Newton iteration costs ~54 ms (new sparse LU of H at each
iteration): ~100 s of the 167 s; the rest is the kernel (dense iteration matrix and its LU at
the initialization, assembly of W and H at each step, see `FEM_PLASTICITY_SCHEME.md`).

**Behaviour and limits.**

* With the merit function alone, the iteration first identifies the plastic elements with
  short projected-arc steps (the Newton direction is computed for a wrong active set and
  overshoots), then converges fast; this first phase grew with the mesh (636 elements: up to
  470 iterations), hence the full steps by default.
* The error stagnates at ~1e-13 on the strip problems (round-off amplified by cond(M)):
  tolerances below ~1e-12 are not reached reliably; 1e-10 is the practical value.
* Possible improvements: reuse the symbolic factorization of H (same pattern at each
  iteration), a better ρ (between ‖M_ee⁻¹‖ and ‖(M⁻¹)_ee‖), a theory of the window of ρ.

### Linear solver of the Newton steps (2026-12-02)

Each Newton iteration factorizes the sparse Jacobian H = (I - J_P) + blockdiag(J_P R G) M
(3 n_el unknowns, the sparsity of M; same for `MIXED_NSN`) with `NM_LU_solve`. With CSparse
(`cs_lu`, left-looking, AMD ordering) this was 85 % of the time of the FEM footing; the
symbolic analysis (`cs_sqr`) is under 1 %, so reusing it gains nothing. On the same pattern
(n = 8 700, 43 nonzeros per row, fill x5.7):

| CSparse `cs_lu` | KLU | SuperLU | UMFPACK |
|---|---|---|---|
| 269 ms | 143 ms | 77 ms | 47 ms |

`PLASTICITY_2D_NSN` and `MIXED_NSN` factorize their Newton systems with the default sparse
solver of numerics (since 2026-12-03, branch `features/LU_solvers`; before, they forced
UMFPACK when built `WITH_UMFPACK`, else KLU). The default is CSparse unless MUMPS, SuperLU
or MKL PARDISO are built; choose KLU (LGPL, found with SuiteSparse) or UMFPACK (GPL,
`WITH_UMFPACK`) with `NSM_set_default_linear_solver(NSM_KLU)`,
`sn.set_default_linear_solver("klu")` or `SICONOS_SPARSE_LINEAR_SOLVER=klu`
(`docs/devel/SPARSE_LINEAR_SOLVERS.md`). With the Newton systems on the stresses, FEM
footing (crossed T3, 40 steps), 1 080 / 2 900 T3: CSparse 9.2 s / 58 s, KLU 6.1 s / 35 s,
UMFPACK 3.7 s / 15 s (same forces); 9 000 T3 with UMFPACK 70 s and 2.4 GB (524 s and 33 GB
before the cost work of 2026-12-02: interaction-graph edges on demand, StressLinearTIR
column blocks, UMFPACK). With the Newton systems on the velocities (below), the solver
matters less: 30 600 T3 KLU 53 s, CSparse 76 s.

SuperLU 7.0.1 (BSD; `WITH_SUPERLU`, now supported by `NM_LU_factorize/solve`,
`NM_LU_solve_matrix_rhs`; it is the default sparse LU of a `WITH_SUPERLU` build, as before)
is not faster than KLU on these Jacobians: 2 900 T3 35-37 s whatever the column ordering
(COLAMD, MMD on AᵀA + A, with or without a diagonal pivot threshold 0.1/0.001 and
`SymmetricMode`) and the BLAS (Accelerate, OpenBLAS); 9 000 T3 339 s (KLU 281 s, UMFPACK
70 s). 98 % of its time is in `dgstrf` (`dpanel_bmod` and BLAS-2 on small supernodes): the
supernodes of these 2D FEM matrices are too small for BLAS to pay off. The default ordering of the wrapper is MMD on
AᵀA + A (`NM_SUPERLU_PERMC_SPEC`, was COLAMD).

KLU pivoting (2026-12-02): KLU's default threshold (`tol` = 0.001, a diagonal pivot is
kept unless it is 1000 times smaller than its column maximum) silently gave wrong solutions
on the saddle-point Jacobian of `GFC2D_NSN_AC` ([−M, H; Hᵀ, −I; A, B], cable of 8 400 dofs:
‖J d − b‖/‖b‖ = 1.3e2, rcond 1.8e-17, status OK; the Newton direction went uphill and the
solver stalled at a residual 1, 12 failures in 400 steps). CSparse (as numerics calls it)
and UMFPACK solve it to 1e-16. `NM_KLU.c` keeps `tol` = 0.001 and refactorizes with 1.0
(partial pivoting) when the factorization looks unstable: reciprocal pivot growth
`klu_rgrowth` < 1e-10 or `klu_rcond` < DBL_EPSILON. On the cable the unstable
factorizations have rgrowth 2e-22 (one of them rcond 3.3e-16, just above DBL_EPSILON: the
rcond test alone missed it, 1 failure in 400 steps); stable ones, cable after the
refactorization and FEM plasticity Jacobians, have rgrowth >= 2e-6. Result: no failure in
400 steps, footing unchanged (2 900 T3 38 s). `tol` = 0.1 everywhere (UMFPACK's default)
also fixed the cable but made the footing 4 times slower (160 s): more off-diagonal pivots,
fill 4.8 M instead of 2.5 M on a plastic Jacobian.

### Newton systems condensed on the velocities (2026-12-03)

Derivation, measurements of the three forms of the Newton matrix (reduced on the stresses,
global in (v, sigma), condensed on the velocities) and invertibility of the local blocks:
`PLASTICITY_NEWTON_LINEAR_SYSTEMS.tex`.

When M is the Schur complement M = C - B_2 A^{-1} B_1 of a larger sparse problem
(`PlasticitySchurStructure`, `PlasticityProblem::schur`: A (n_v x n_v) sparse, C one 3x3
block per element), the Newton system H d = -Phi is the Schur complement on d of

    [ A          B_1 ] [ u ]   [  0   ]
    [ J_P R G B_2  D ] [ d ] = [ -Phi ],    D = (I - J_P) + J_P R G C   (3x3 blocks),

and `PLASTICITY_2D_NSN` eliminates d element by element instead of u:

    K_v u = B_1 D^{-1} Phi,   K_v = A - B_1 D^{-1} J_P R G B_2,   d = -D^{-1} (Phi + J_P R G B_2 u).

For the FEM problems A = W_vv (lumped mass), B_1 = W_vσ H_σ^{-T}, B_2 = H_σ^{-1} W_σv,
C = H_σ^{-1} S H_σ^{-T} (element compliances): K_v is the dynamic stiffness
M + h^2 theta^2 B^T C_alg B with the algorithmic tangent of each element, with the size and
the nodal sparsity of the velocities (13 nonzeros per row against 38 for H, fill 2.3 M
against 52 M at 30 600 T3, pivot growth 1). D_e is nonsingular when C_e is symmetric
positive definite and G_e = I (Von Mises, associated Drucker-Prager: lemma of the note); a
singular D_e (`nsn_inverse3`) or K_v falls back to the reduced system for that iteration.
The error, the merit functions, the line search and the watchdog are unchanged.

- Option `iparam[PLASTICITY_NSN_NEWTON_SYSTEM]` (20): AUTO (default: velocities when the
  problem has a Schur structure), REDUCED, VELOCITY.
- `plasticity_2d_driver` maps the structure with its change of variables s = T y
  (B_1 T, T^T B_2, T^T C_e T; A unchanged); the cohesion shift does not change it.
- The structure is owned by the caller: not freed, copied or saved with the problem (a dump
  by `setProblemDump` loses it).
- mechanics `fem::nonsmooth_formulations::Plasticity` sets it from its condensation when
  C is 3x3 block diagonal (all stresses constrained, one interaction per element), also when
  W_vv is not diagonal (K_v needs A, not A^{-1}). `MIXED_NSN` (contacts) uses it too,
  with a bordered system (below).

FEM footing (crossed T3, Mohr-Coulomb, 40 steps, KLU, macOS arm64, same forces and number
of plastic elements with both systems):

| T3 | reduced | velocities | memory reduced / velocities |
|---|---|---|---|
| 1 080 | 6.4 s | 0.66 s | 658 / 62 MB |
| 2 900 | 36.5 s | 2.4 s | 775 / 276 MB |
| 9 000 | 276 s | 9.9 s | 2.45 / 0.77 GB |
| 30 600 | 2 951 s | 52 s | 6.1 / 1.6 GB |

#### Pattern and factorization of K_v kept between the iterations (2026-12-06)

K_v = A - Σ_e B_1e Z_e B_2e (Z_e = D_e⁻¹ J_P R G, 3 × 3) has the same pattern at every
iteration and every time step: A plus, for each element, the block I_e × J_e (rows of its 3
columns of B_1, columns of its 3 rows of B_2; 6 × 6 for a T3). Until 2026-12-05 each
iteration built K_v by two sparse products and a sum (entries of Z_e equal to zero dropped,
so the pattern could change) and factorized it from scratch (`NM_LU_solve` on a new matrix).
Now (`plasticity_2d_nsn.c`, `NSNVelocityMatrix`):

- the pattern of K_v (every entry of Z_e taken as nonzero), the dense blocks B_1e, B_2e and
  the positions of A and of each block I_e × J_e in the values of K_v are computed once and
  kept in the Schur structure (`PlasticitySchurStructure::workspace`, freed by its owner
  with `plasticitySchurStructure_clear_workspace`); each iteration writes the values in place
  (A, then −B_1e Z_e B_2e);
- the factorization is redone with `NM_LU_refactorize` (numerics, new): CSparse keeps its
  symbolic analysis (AMD ordering) and redoes `cs_lu`; KLU keeps the symbolic analysis and the
  pivot sequence (`klu_refactor`; new pivots with `klu_factor` if the pivot growth or the
  condition estimate of `NM_KLU.c` shows them unstable: never on the footing); UMFPACK keeps
  its symbolic object; other solvers factorize from scratch;
- `globalPlasticity_driver` builds the condensed problem in the variables of the solver
  (cone coordinates: T^T M_p T and its Schur structure) once, in the condensation, instead of
  `plasticity_2d_driver` redoing this change of variables (sparse products on M_p, B_1, B_2)
  at each call: 11 % of the run below. The kept structure carries the factorization from
  one time step to the next: KLU analyzes the pattern once per simulation.

Option `iparam[PLASTICITY_NSN_NEWTON_FACTORIZATION]` (23): REUSE (default) or NEW (the
previous behaviour). Same solutions: forces within 1e-11, stresses within 1e-7 of the
largest (the differences between CSparse and KLU before the change); the test
`plasticity_2d_nsn_test` solves each problem again with the kept factorization and with
NEW (stresses within 3e-11 of the largest).

FEM footing (Mohr–Coulomb, 200 steps, ψ = φ, `footing mesh.msh 25 200 0.02`, macOS arm64,
release; before → after):

| mesh | Newton iterations | CSparse | KLU | UMFPACK |
|---|---|---|---|---|
| crossed, h_min 0.001, 5 336 T3 | 993 | 25.0 → 17.2 s | 21.7 → 11.7 s | 22.2 → 14.1 s |
| graded, h_min 0.001, 23 421 T3 | ~1 700 | 614 → 553 s | 420 → 302 s | 262 → 202 s |

(The UMFPACK 262 s was measured on 2026-12-05, the other "before" times on 2026-12-06.) On
the small mesh the gain comes from the assembly (8 % of the run), the change of variables
(11 %) and the refactorization (KLU `klu_refactor` 1.6 times faster than `klu_factor`). On
the large one the numeric factorization dominates: 83 % of the KLU run is `klu_refactor`
(fill-in), and the next gains must come from fewer factorizations (inexact Newton with an
old factorization as preconditioner, TODO.md) or a better factorization (UMFPACK is the
fastest at 23 000 T3, KLU at 5 000). `MIXED_NSN` (contacts): see "bordered system in a
fixed pattern" below.

#### `SICONOS_MIXED_NSN`: bordered system (2026-12-03)

`MixedProblem::schur` (same `PlasticitySchurStructure`, on all the elements of the mixed
problem) is built by `globalMixedProblem_driver` for the FEM problems with contacts:
A = W_vv, B_1 = [-H_v, W_vσ H_σ^{-T}], B_2 = [H_v^T; H_σ^{-1} W_σv], C = blockdiag(0 on
the d x d contact blocks, C_e on the elements): M_kk = H_v^T W_vv^{-1} H_v, … are the
blocks of `build_mixed`. `mixedProblem_driver` maps it with its change of variables like
`plasticity_2d_driver`.

For a frictional contact C_e = 0, so D_e = I - J_P_e: identity when the contact is open,
singular when it sticks (J_P = I, D_e = 0) or slides (rank 1 in 2D). `MIXED_NSN` eliminates
the elements E whose D_e is invertible with cond_1(D_e) <= `MIXED_NSN_ELIMINATION_MAX_COND`
(1e10; the plasticity elements are below 2e5 on the footing) and keeps the others K:

    [ A - B_1E D_E^{-1} J_E B_2E   B_1K ] [ u   ]   [ B_1E D_E^{-1} Phi_E ]
    [ J_K B_2K                     D_K  ] [ d_K ] = [ -Phi_K              ],

d_E = -D_E^{-1} (Phi_E + J_E (B_2E u)), with J = J_P R G. The size is n_v plus a few rows
per closed contact (68 kept unknowns for the 34 contacts of the BlockOnRoughFloor test).
The bordered matrix has zero or tiny diagonal entries in the kept rows: with CSparse it is
factorized with the pivot threshold `MIXED_NSN_BORDERED_PIVOT_TOL` = 0.1 (NM_LU_solve
uses CSparse with tol = DBL_EPSILON, i.e. diagonal pivoting: directions with
||H d + Phi|| up to 1e-3 ||Phi||, the solver then failed; with 1e-3, 0.1 or 1 the
residuals are 1e-11 ||Phi||); the other solvers (KLU…) go through NM_LU_solve (KLU keeps
a pivoting threshold). Without kept elements K_v is solved by NM_LU_solve as in
`PLASTICITY_2D_NSN`. A singular system falls back to the LU of H for that iteration; the
Levenberg–Marquardt steps still use H. The end log gives the time of the Newton systems
and the largest number of kept unknowns.

Footing with a rigid footing in contact (`footing_contact`, crossed T3, Mohr–Coulomb,
CSparse, macOS arm64, same forces), time of each run, on z → on the velocities (the
footing without contact, `PLASTICITY_2D_NSN` on the velocities: 0.61 s and 2.4 s):

| T3 | μ = 0 | μ = 10 (bonded) | μ = 0.3 |
|---|---|---|---|
| 1 132 | 28.8 → 1.9 s | 12.2 → 0.97 s | 12.2 → 0.96 s |
| 2 985 | 190 → 7.8 s | 73.6 → 3.5 s | 73.2 → 3.6 s |

Not done: reusing an old factorization as a preconditioner of GMRES (inexact Newton), see
TODO.md.

#### `SICONOS_MIXED_NSN`: bordered system in a fixed pattern (2026-12-07)

Until 2026-12-06 the bordered system above was rebuilt at each iteration: its size changed
with the set K of the contacts kept (D_e singular), it was assembled by sparse products,
`NM_add` and a triplet grown with `NM_zentry`, and factorized from scratch (KLU: analysis
and factorization at each iteration). Now (`iparam[SICONOS_MIXED_NSN_IPARAM_NEWTON_FACTORIZATION]`
= 23, REUSE by default, NEW for the previous behaviour):

- **K fixed: every frictional contact (C_e = 0) is kept**, open ones (D_e = I, then
  d_e = -Phi_e) included; the other elements are eliminated. The system has the size n_v +
  the dimensions of all the contacts, and the same pattern at every iteration of a call.
- **Assembly in place**, by the code of `PLASTICITY_2D_NSN`, moved to
  `Plasticity/plasticity_nsn_velocity_matrix.{h,c}` and generalized to elements of
  dimension 2 or 3 at any row and to kept elements: a dense block per element,
  (I_e + kept rows) × (J_e + kept columns), = -B_1e Z_e B_2e for an eliminated element and
  [0, B_1e; J_e B_2e, D_e] for a kept one, at positions computed once; the matrix lives in
  `PlasticitySchurStructure::workspace` (rebuilt when the Schur structure or the elements
  change: the contact part is rebuilt at each call of `globalMixedProblem_driver`, so the
  pattern is kept for the iterations of one call).
- **Equilibration.** The values are scaled, K ← diag(r) K diag(c) (Ruiz, max norms, powers
  of two, at most 5 sweeps), before the factorization. Without it KLU rejected about a third
  of the refactorizations, and then factorized twice more (pivot tolerances 0.001 and 1):
  its condition estimate rcond = min |U_ii| / max |U_ii| was below DBL_EPSILON with any
  pivots, because the rows span 30 orders of magnitude (contact rows 0.05–1, the rigid
  footing of `footing_contact`, given a mass of 1e16 to impose its velocity: entries 1e16)
  although the scaled matrix is well conditioned (ratio 0.15 after equilibration). Rejected
  refactorizations: 528 → 9 on the footing below. Not applied without kept elements
  (`PLASTICITY_2D_NSN` unchanged).
- **Refactorization** with the symbolic analysis of the previous iteration
  (`NM_LU_refactorize`: KLU keeps its pivots too, unless its stability test rejects them;
  CSparse keeps its ordering and redoes `cs_lu` with the threshold
  `MIXED_NSN_BORDERED_PIVOT_TOL`).
- An eliminated D_e singular or with cond_1 > 1e10 makes that iteration fall back to the
  variable bordered system (counted in the end log as fixed-pattern failures).

Same Newton iterations (1 729 → 1 637, 348 → 348, 352 → 346 for μ = 0, 10, 0.3) and same
results: forces, displacements and stresses within 1e-8 relative. The only larger
difference is the tangential force of the node on the symmetry axis when it sticks: its
dof is also fixed by a boundary condition, so the split between the two reactions is not
unique. `global_mixed_test` compares REUSE and NEW on BlockOnRoughFloor (34 contacts):
1e-12.

Rigid footing in contact (`footing_contact mesh` with `half_footing_graded.geo`, gmsh
`-setnumber h_min 0.01 -setnumber h_max 0.1`, 2 390 T3, 40 steps, macOS arm64, release;
before → after; the footing without contact, `PLASTICITY_2D_NSN`: smooth 1.4 s, rough 3.0 s
with KLU, 2.2 s and 5.2 s with CSparse):

| solver | μ = 0 | μ = 10 (bonded) | μ = 0.3 |
|---|---|---|---|
| KLU | 16.2 → 9.8 s | 6.3 → 2.85 s | 4.75 → 2.83 s |
| CSparse | 21.1 → 16.4 s | 5.1 → 4.1 s | 5.1 → 3.9 s |

Per Newton iteration (KLU): 9.4 → 6.0 ms (μ = 0), 18.1 → 8.1 ms (μ = 10), 13.5 → 8.2 ms
(μ = 0.3). The assembly has disappeared from the profile (fill 3 %); 87 % of `MIXED_NSN` is
the refactorization. μ = 0 stays slow because of the number of iterations, not of the
linear systems: 27 iterations per call and 11 failed first solves (continuation on q),
against 6 iterations per step for the smooth footing.

Finer mesh (h_min 0.005, 3 639 T3, KLU): μ = 0 252 → 150 s, μ = 10 80 → 66 s, μ = 0.3
47.5 → 40 s (without contact: 2.9 s and 6.5 s); KLU analyses 16 198 → 203, rejected
refactorizations 998 → 1. Same iterations for μ = 10 and 0.3 (629, 646 → 651), but there
the time is the Levenberg–Marquardt fallback (52 and 29 steps): it factorizes JᵀJ + λI of
the Jacobian on z from scratch (`nonsmooth_newton_lm_direction`), about 1 s per step, most
of the 65 s of linear algebra of μ = 10. With μ = 0, MIXED_NSN does not converge in 2/3 of
the calls on this mesh, before (207 / 294) as after (194 / 276): the kernel goes on with
the unconverged solutions and the final forces differ (−8 631 before, −3 497 after; smooth
footing −9 371) — a convergence problem of MIXED_NSN, not of the linear systems.

### Continuation on q (2026-12-03)

`PLASTICITY_2D_NSN` and `SICONOS_MIXED_NSN` (shared helper
`NonSmoothSolvers/nonsmooth_newton_continuation.{h,c}`).

**Failure it addresses.** FEM footing, crossed T3 mesh with h_min = 0.001 at the edge of
the footing, 40 steps of 5e-4: from step 2 on, the Newton method reached its 200 iterations
(error stuck near 2e-3); the kernel only warned and went on with the unconverged solution,
and the force stayed frozen (0.77 Prandtl at the end instead of 1.04). Diagnosis on the
dump of step 2 (replayed in C):

- not the linear systems: the direction on the velocities equals the LU of H to 4e-9,
  ||H d + Phi|| = 6e-7 ||Phi||; the reduced system fails the same way;
- not the warm start: a cold start fails, and NSGS (1e4 sweeps, error 6e-5) as a starting
  point too; not the cone apex (no element at the apex);
- not the conditioning (∼ h² E / (ρ h_min²)): with a time step 10 times smaller and the same
  settlement per step, all the steps fail;
- the step changes the plastic zone a lot: 657 elements within 1e-3 of the elastic/plastic
  switch at the start, the first full step turns 1 410 elastic elements plastic at once,
  is 60 times larger than ||Phi|| and multiplies ||Phi|| by 8. The linearization around the
  starting partition of the elements (elastic / plastic / apex) only holds close to it;
  the settlement per step is half an element size at the corner of the footing. Smaller
  increments converge (1.5e-4 per step, 0.15 h_min).

**Method.** Any z_0 in K solves the problem with q_0 = -M z_0 (w = 0 is in every normal
cone; with a dilatancy or De Saxcé term the modified w vanishes too). With
z_0 = P_K(z_warm), the solver follows the solutions of

    q(t) = q_0 + t (q - q_0),   t from 0 to 1,

each solve warm-started from the previous solution; the increment of t starts at 1/2, is
halved on failure, doubled on success, and clipped to the remaining 1 - t (a failure
halves the remaining increment, not an increment already larger than it). The last solve
uses q itself: the result solves the given problem. This is a continuation of the Newton
path, not a subdivision of the time step: the discrete problem (one implicit step) is
unchanged.

Sequence: a first solve with at most `PLASTICITY_NSN_CONTINUATION_FIRST_MAX_ITER` (iparam
22, default 50, about one watchdog phase) iterations; on failure the continuation, each
intermediate solve (t < 1) with the same limit, the solves of the given problem (t = 1)
with the maximum number of iterations (a problem needing 51 to max_iter iterations is
solved there, not by the last solve); if it stops before t = 1 (increment below
`PLASTICITY_NSN_CONTINUATION_MIN_INCREMENT`, dparam 23, default 1/64), a last solve from the
warm start with the maximum number of iterations, i.e. the behaviour without continuation.
Option `PLASTICITY_NSN_CONTINUATION` (iparam 21): 1 (default), 0 to disable. The iteration
count returned is the total of all the solves; verbose 1 logs each solve.

**Results.**

- step 2 of the h_min = 0.001 footing: two solves, t = 0 → 1/2 → 1 (36 + 22 iterations,
  108 with the first 50); `MIXED_NSN` (rho factor 1): 9 solves, 4 failed, 379 iterations;
- the whole footing, h_min = 0.001, 40 steps: every step converges, 14 s (141 s before,
  unconverged), final force −8 591.7 against −8 592.0 with 200 steps of 1e-4 (the curves
  differ by up to 3 % early in the loading: discretization error of one large implicit step,
  not a solver error);
- unchanged where the first solve converges: the FEM tutorials, footing_contact 2 985 T3
  (7.9 / 3.6 / 3.6 s).

Tests: `global_plasticity_test` (PLASTICITY_2D_NSN) and `global_mixed_test`
(SICONOS_MIXED_NSN), footing of 360 T3 (h_min = 0.1) with a settlement of 0.2 per step,
step 3 warm-started from step 2: both solvers fail without the continuation and converge
with it, to the cold-start solution (4e-13).

## NSGS and local solvers (`plasticity_2d_nsgs.c`, `plasticity_2d_nsgs_generic_adapter.c`)

| internal solver id | Drucker–Prager | Von Mises |
|---|---|---|
| `PLASTICITY_2D_ONECONE_DRUCKERPRAGER_NSN` (default of the NSGS since 2026-11-25) | semi-smooth Newton (shared implementation) | semi-smooth Newton |
| `PLASTICITY_2D_ONECONE_NSN`, `..._NSN_GP`, `..._NSN_GP_HYBRID` (`NSN_GP_HYBRID` was the default) | semi-smooth Newton (Alart–Curnier / natural map, fc3d port) | semi-smooth Newton |
| `PLASTICITY_2D_ONECONE_VONMISES_NSN` | semi-smooth Newton (shared implementation) | semi-smooth Newton |
| `PLASTICITY_2D_ONECONE_ProjectionOnCone` | projection step | one projection step sigma <- P_C(sigma − rho w), rho = 1/M_NN |
| `PLASTICITY_2D_ONECONE_ProjectionOnConeWithLocalIteration` | projection with local iterations | fixed point |
| `PLASTICITY_2D_ONECONE_VONMISES_FP` | projection with local iterations | fixed point |
| `PLASTICITY_2D_ONECONE_DRUCKERPRAGER_RETURN_MAPPING` | return mapping | return mapping |
| `PLASTICITY_2D_ONECONE_VONMISES_RETURN_MAPPING` (`PLASTICITY_2D_ONECONE_VONMISES`, deprecated) | return mapping | return mapping |

Each id selects the solver of the same family for the other model, so the default options of
the NSGS work for both models.

On the footing problems (100 cones, default error), all the Drucker–Prager local solvers
converge in the same number of NSGS iterations:

| local solver | tol 1e-10 | tol 1e-12 |
|---|---|---|
| `DRUCKERPRAGER_NSN` (default) | 0.68 s | 0.83 s |
| `DRUCKERPRAGER_RETURN_MAPPING` | 0.80 s | 0.98 s |
| `ONECONE_NSN` | 0.75 s | 0.93 s |
| `ProjectionOnConeWithLocalIteration` | 0.73 s | 0.79 s |
| `ONECONE_NSN_GP`, `ONECONE_NSN_GP_HYBRID` | 4.0 s | 5.0 s |
| `ProjectionOnCone` (one step) | 0.08 s | |

Iterations on footing_100: 2655 at 1e-10, 3275 at 1e-12; footing_100_theta0 is similar.
Before the scaled local error, `NSN_GP_HYBRID` took 6.5–11 s and stalled on
footing_100_theta0 at 1e-12.

MixedProblems Von Mises blocks use the return mapping.

With the former absolute error (or the fc3d scaling, see "Error and scaling") and
|sigma| ~ 5e3, a tolerance of 1e-12 is at round-off (relative 5e-16): the NSGS stalls at
~2e-12 with every local solver.

## Bugs fixed (2026-11-23)

* `plasticity_2d_nsgs_init_wrap` (registry `init` of `PLASTICITY_2D_NSGS`) called
  `plasticity_2d_nsgs_set_default` at each driver call. Whatever the user had set, the
  tolerance was reset to 1e-4 and the internal solver replaced by the default one. This is why
  the NSGS "converged" with an error ~1e-6 for a tolerance of 1e-14 (footing problems). The
  same pattern was fixed in `fc2d_nsgs` (and its parallel variants), the fc3d
  Panagiotopoulos / Tresca / ACLM fixed-point solvers and `fc3d_proximal`.
* `PLASTICITY_2D_NSGS_GENERIC` did not iterate at all: its wrapper passed `info = 0` to
  `nsgs_solve`, which means "trivial case already solved", and
  `test_plasticity_2d_nsgs_generic` did not check the result. The adapter also printed every
  iteration (`verbose = 2` hard coded); it now follows the numerics verbosity.
* `plasticity_2d_compute_error` rejected the Von Mises model.
* (2026-11-25) The error of `plasticity_2d_compute_error` was absolute, whatever the scale of
  the problem (the `norm` argument was unused). It is now scaled as in fc3d (see "Error and
  scaling"); `PLASTICITY_SCALING_NO` gives the former error.
* (2026-11-25) Generic NSGS (`NonSmoothSolvers/nsgs_generic.h`, `nsgs_generic_instrumented.h`,
  shared with the friction generic solvers): after the final check of the full error against
  the user tolerance, info was set again by comparing the error with the working tolerance,
  which may have been lowered during the iterations. The solver then returned `info = 1`
  with an error below the user tolerance. With a full error, the final check now decides.
* (2026-11-25) Python bindings: the problems were freed with `delete` (M, q and the model
  parameters leaked), and M was copied from a C-ordered numpy array into the column-major
  dense storage, i.e. transposed for a non-symmetric M. The problems are now created by
  `plasticityProblem_new` and freed by `plasticityProblem_free`, and M is converted to
  Fortran order. `plasticity_2d_driver` was not exposed, so no Python test solved a
  problem.
* (2026-11-25) The final full-error test of the NSGS (`LIGHT_WITH_FULL_FINAL`, the default)
  compared the error with the incremental tolerance, which the loop may have lowered, instead
  of the required tolerance. The NSGS then returned `info = 1` with a residual below the
  tolerance (seen with the one-step projection local solver on the plane stress problems). The
  friction and rolling-friction NSGS already used `SOLVER_TOL(options)`.
* Trivial-solution tests (the driver and the Newton local solver) returned sigma = 0 whenever
  q_N >= 0; see the correct conditions above.
  * With the default Newton local solver, the NSGS stalled on
    `plasticity_2d_footing_100_theta0.dat` (theta = 0, eta = 0.1), with a cone kept at the
    apex.
  * It now converges with all local solvers (~2300 iterations, error ~2e-12).

## Global problems (`GlobalPlasticityProblem`, `GlobalMixedProblem`, 2026-12-03)

The problem of a FEM step as the kernel assembles it (`GlobalFrictionContact::preCompute`),
in the convention of `GlobalFrictionContactProblem`.

**Plasticity only** (`Plasticity/GlobalPlasticityProblem.h`):

    W x = q + H z,   y = Hᵀ x + b,

H: 3 n_c columns of plasticity elements, nonzero on the stresses only (y the stresses, z the plastic multipliers,
0 ∈ z + N_K(y), the model and the coordinates of `PlasticityProblem`).
`globalPlasticity_driver(problem, z, y, x, options)` condenses it into the
`PlasticityProblem` (M_p, q_p) with its `PlasticitySchurStructure` (Newton systems of
`PLASTICITY_2D_NSN` on the velocities, below), solved by `plasticity_2d_driver`; only the
plasticity solvers (ids 20000–20999, `plasticity_2d_is_solver`) are accepted.

**Frictional contacts + plasticity** (`MixedProblems/GlobalMixedProblem.h`): a
`GlobalPlasticityProblem` (W, q, the plasticity columns of H, b_p, model) and the contact
part (the d n_k contact columns of H, b_k, μ per contact):

    W x = q + H [r; z_p],   [u; y_p] = Hᵀ x + [b_k; b_p],   H = [H_v  0 ; 0  H_σ]

with x = [x_v; x_σ] up to a permutation of the rows: the contacts act on the velocities
only, the plasticity elements on the stresses only (k and p in q_k, b_k, z_p… stand for
contact and plasticity).

`globalMixedProblem_driver(problem, z, y, x, options)` (mixed solvers `SICONOS_MIXED_NSN`,
`SICONOS_MIXED_NSGS`) uses the condensation of the plasticity problem, adds the contact part
(rebuilt at each call: the contacts change) and solves the `MixedProblem` in (r, y_p) with
`mixedProblem_driver`; z = [r; z_p], y = [u; y_p], warm start from the input r and y_p. A
problem without contacts (n_k = 0) is the plasticity problem solved by a mixed solver.

The dependency goes one way: MixedProblems uses the plasticity element tools and the
condensation (`Plasticity/global_plasticity_condensation.h`, a numerics-internal API);
Plasticity does not know the mixed problems. The options of `SICONOS_MIXED_NSN` have their own names
(`SICONOS_MIXED_NSN_IPARAM_*`, `_DPARAM_*`, `MixedProblems_options.h`) with the indices and
values of the `PLASTICITY_NSN_*` ones (checked at compile time in `MixedProblem_nsn.c`).

Condensation (docs/devel/FEM_PLASTICITY_SCHEME.md §7 and §9 for the formulas): the rows of
x are split into σ (touched by the plasticity columns: the constrained stresses; H_σ must be
square and invertible) and v (the velocities); written s and v in the code. The plasticity part (blocks of W, H_σ⁻¹ by 3 × 3 blocks or by a sparse
LU of H_σ, W_vv diagonal inverted or factorized once, W_vv⁻¹ W_vσ, M_p, B_1, B_2, C) is built
at the first call and kept in `GlobalPlasticityProblem::condensation`; q and b may change
from one call to the next. The caller calls `globalPlasticity_reset_condensation` (or
`globalMixedProblem_reset_condensation`) when W or the plasticity columns of H change. The contacts must not act on
the rows σ.

Cost (footing, 30 600 T3): condensation 73 ms once, q_p and x 2.5 ms per step, against
1.2 s per step for the solver; the former Eigen condensation of mechanics took 211 ms
(table in FEM_PLASTICITY_SCHEME.md §7).

File formats (`globalPlasticity_printInFile` / `globalPlasticity_newFromFile`,
`globalMixedProblem_printInFile` / `globalMixedProblem_newFromFile`):

    global_plasticity
    dimension                        (3)
    numberOfCones
    model_type
    W, H                             (NM_write_in_file)
    q (n values), b (3 numberOfCones values)
    model part                       (as below: plasticity_model_printInFile)

    global_mixed
    numberOfContacts contactDimension
    Hk, contact columns of H (n rows) (NM_write_in_file; absent without contacts)
    b_k (d n_k values), mu (n_k values)   (absent without contacts)
    the global_plasticity problem    (as above)

`fem::nonsmooth_formulations::Plasticity::setProblemDump` writes a `global_plasticity` file
without contacts and a `global_mixed` file with contacts since 2026-12-03 (the condensed
`PlasticityProblem` or `MixedProblem` before).

## Data file format (`plasticity_printInFile`, `plasticity_newFromFile`)

    dimension
    numberOfCones
    model_type                       (PlasticityModelType)
    M                                (NM_write_in_file)
    q                                (dimension * numberOfCones values)
    eta, then theta (Drucker-Prager) | sigma_y (Von Mises)   (one line each)
    [stress_coordinates <int>]       (if not PLASTICITY_STRESS_COORDINATES_CONE)
    [vonmises_hypothesis <int>]      (if not PLASTICITY_VONMISES_PLANE_STRAIN)
    [cohesion <numberOfCones values>] (Drucker-Prager with cohesion)

The keyword lines (November 2026) are optional and written only when different from the
defaults: the files of default problems are unchanged, and older files are read as before
(defaults). Before, these three fields were lost (a plane stress / Voigt problem was read
back as a plane strain problem in cone coordinates). Sparse matrices are written with 17
significant digits (`CSparseMatrix_print_in_file`, `%.17g`, was `%g`: 6 digits).
`plasticity_2d_read_write_test` checks the round trip of a plane stress Voigt Von Mises
problem and of a Drucker–Prager problem with cohesion in Mandel coordinates.

## Tests (`numerics/src/Plasticity/test`)

* `plasticity_2d_simple_solve_test`: example1 (theta, theta = 0) and footing_1 with the NSGS
  (default and Newton local solvers); footing_100 (theta, theta = 0.05, theta = 0) with the
  generic NSGS, tolerance 1e-10.
* `plasticity_2d_vonmises_test`:
  * 1000 pseudo-random non-symmetric local problems (condition numbers up to ~1e2):
    * the return mapping has a residual < 2e-16;
    * Newton takes 2.6 iterations on average (all line searches);
    * the fixed point takes 100 (adaptive rho) / 184 (rho = 1/||M||_2) iterations;
    * all agree with the return mapping;
  * NSGS with all local solvers on `plasticity_2d_vonmises_example1.dat` and the footing
    problem;
  * a non-trivial case with q_N >= 0.
* `plasticity_2d_cohesion_test`:
  * M = I analytic cases: tension within the cohesion, apex, sliding;
    sigma = P_{K_eta}(−q + a) − a;
  * a cone with q_N >= 0 but theta < eta (not trivial), with three local solvers;
  * footing problem with c = 1% of the mean normal stress: same solution as the translated
    problem solved by hand.
* `plasticity_2d_cartesian_test` (the map is written again from the definitions):
  * Von Mises with M = I (Voigt, Mandel), pure shear and plane strain uniaxial loading:
    analytic values to ~1e-16;
  * random coupled non-symmetric problems (4 elements, 3 or 4 on the yield surface):
    * models: Drucker–Prager with dilatancy and cohesion, and Von Mises;
    * Mandel and Voigt; dense, sparse-block and sparse M;
    * the Cartesian solution equals the cone solution mapped back (~1e-16);
    * the power is preserved;
    * `plasticity_2d_compute_error` gives ~1e-15;
    * `plasticity_2d_problem_to_cone` gives back the cone problem;
  * footing problem rewritten in Voigt coordinates: same solution (relative difference 5e-11
    at tolerance 1e-12) and same number of iterations.
* `plasticity_2d_plane_stress_test`:
  * ball local solvers on 1000 pseudo-random non-symmetric local problems (959 plastic):
    * the return mapping has a residual < 4e-16;
    * the fixed point (adaptive rho, 22 iterations on average) and the semi-smooth Newton
      (3.4 iterations) agree with it to ~5e-14;
  * manufactured solutions (the plane stress formula and its gradient are written again in
    the test, in Voigt, Mandel and cone coordinates):
    * target stresses: uniaxial tension and compression, equibiaxial tension and compression,
      pure shear, random points of the yield surface, an interior point;
    * a coupled non-symmetric M with a positive definite symmetric part, and
      q = −M s − lambda grad(f²/2)(s), so that the solution is unique and equal to s;
    * dense, sparse-block and sparse M; default, return mapping, fixed point and one-step
      projection local solvers;
    * results: the solution equals s (~1e-16), sigma_eq = sigma_y on the plastic elements,
      and `plasticity_2d_compute_error` gives ~1e-15;
  * `plasticity_2d_problem_change_of_variables`: the ball problem gives s = T y.
* `plasticity_2d_druckerprager_test`:
  * return mapping on 3000 manufactured solutions (non-symmetric and symmetric M,
    theta in {0, eta/2, eta, 1.5 eta}):
    * elastic: sigma inside K, w = 0;
    * apex: sigma = 0, v strictly in the dual cone;
    * sliding: sigma on K, w from the flow rule;
    * all recovered to ~1e-15;
  * 2000 random local problems:
    * the return mapping has a residual < 4e-15;
    * the Newton method without fallback always converges (2.0 iterations);
    * both agree where the solution is unique (theta = 0, M symmetric);
  * NSGS on the three footing problems with five local solvers: same solution (see the
    timings above).
* `plasticity_2d_compute_error_test`:
  * the unscaled, default, MIXED per-cone and MIXED per-vector errors, computed again in the
    test (Drucker–Prager with dilatancy and cohesion, Von Mises);
  * homogeneity: with (M, 1e4 q) and 1e4 sigma, the absolute error is multiplied by 1e4 and
    the MIXED error is unchanged;
  * rho_e: the error is unchanged for (kappa M, kappa q), kappa = 1e-6 (per element and
    global rho); with rho = 1 it changes;
  * footing problem with rho_e and the MIXED scaling: converges at tolerance 1e-13, with an
    absolute error at round-off (2.5e-12).
* Python, `numerics/python/tests/test_plasticity_2d.py` (49 cases, including the error
  scaling; through
  `plasticity_2d_driver` and `plasticity_2d_compute_error`). The coordinate maps and the plane
  stress formula are written again in the test:
  * creation, invalid sizes, layout of M (C or Fortran order), default options;
  * Drucker–Prager: M = I analytic cases with cohesion, a non-trivial case with q_N >= 0,
    and a coupled problem with dilatancy and cohesion (all the local solvers agree);
  * Von Mises plane strain: pure shear and uniaxial loading (Voigt, Mandel);
  * Von Mises plane stress: the manufactured solutions of the C test (non-symmetric M;
    Voigt, Mandel and cone coordinates; all the Von Mises local solvers), and equibiaxial
    tension (on the plane stress surface, inside the plane strain cylinder);
  * Cartesian Drucker–Prager problems equal to the cone problem mapped back (power
    preserved).
* `plasticity_2d_nsn_test`: `PLASTICITY_2D_NSN` (tolerance 1e-10) on the Drucker–Prager
  footing problems (θ > 0 and θ = 0), the Von Mises footing, the small examples and the FEM
  strip (both globalizations), and on the FEM footing problems
  `plasticity_2d_druckerprager_footing_fem_40.dat` (associated) and
  `plasticity_2d_druckerprager_footing_fem_psi10_40.dat` (dilatancy angle 10°, θ = 0.249):
  siconos-tutorials `mechanics/FEM/Plasticity/Footing`, 639 T3, plane strain Mohr–Coulomb
  (η = sin 25°, cohesion √2 c cos φ, Voigt coordinates), step 40, written by `setProblemDump`
  (before the FEM stresses switched to the Mandel notation, 2026-11-26: the problems dumped
  now declare `stress_coordinates` Mandel; these files keep the Voigt ones).
  NSN: 12 and 13 iterations (default globalization; the merit function alone does not
  converge in 300 iterations; NSGS: error 3e-4 after 2e4 sweeps). Python: NSN = NSGS on a coupled non-symmetric Drucker–Prager problem with
  dilatancy and cohesion, NSN = exact solution of the manufactured plane stress problem.
* `plasticity_2d_strip_test`: NSGS, generic NSGS (tolerance 1e-8) and NSN (1e-10) on the problems of the
  FEM strip with a circular hole (siconos-tutorials `mechanics/FEM/Plasticity/StripWithHole`,
  60 T3 elements, plane stress, Voigt coordinates (dumped before the switch of the FEM to the
  Mandel notation), yield stress 210),
  `data/plasticity_2d_vonmises_strip_<n>.dat` for the time steps n = 1 (elastic), 4 (first
  plastic element), 10 (18 plastic elements) and 100 (plateau, 23 plastic elements), written
  by `fem::nonsmooth_formulations::Plasticity::setProblemDump`. Checks: convergence, error
  recomputed by `plasticity_2d_compute_error`, Von Mises stress ≤ yield stress, same stresses
  for the two NSGS, NSN = NSGS up to 1e-3 (accuracy of NSGS). These problems come from a quasi-static regime where M is
  ill-conditioned (condition number ≳ 1e4): NSGS needs 1e4–1e5 sweeps; they are the
  reference problems for global solvers.
* MixedProblems: `mixed_problem_mohr_coulomb_test` (coupled cones with cohesion, mixed NSGS
  vs Plasticity NSGS).
* `global_plasticity_test`: global problems dumped by `setProblemDump` from the tutorials
  StripWithHole (`data/global_plasticity_strip_vonmises.dat`, step 10, 18 plastic elements
  out of 60) and Footing. Checks W x = q + H z and y = Hᵀ x + b (relative residuals ~1e-13)
  for `PLASTICITY_2D_NSN` (Newton systems on the velocities and on the stresses: same y to
  1e-12), a written / read copy, a second call with another q (kept condensation = new one),
  W_vv made non-diagonal (factorized path), and the continuation on q on a large footing
  step (`data/global_plasticity_footing_large_step.dat`, 360 T3, step 3 of settlements of
  0.2, warm start from step 2 whose q is in `..._q_previous.dat`: NSN fails without it).
* `global_mixed_test` (MixedProblems): `SICONOS_MIXED_NSN` with both Newton systems on the
  strip (no contact, same y as `PLASTICITY_2D_NSN` to 5e-11) and on BlockOnRoughFloor
  (`MixedProblems/test/data/global_mixed_block_contacts.dat`, step 20, Drucker–Prager, 34
  contacts, 256 T3), a written / read copy, the refusal of a plasticity solver, and the
  continuation on q on the footing step. Checks W x = q + H [r; z_p] and the local
  outputs. Python: `test_global_problem_strip` in
  `numerics/python/tests/test_plasticity_2d.py` (both drivers).

## Known problems

* `plasticity_2d_footing_10.dat` is in an old format (no model type line) and cannot be read.
* `PLASTICITY_2D_ONECONE_NSN_GP` (damped Newton, Goldstein–Price line search, rho per
  component) and the hybrid solver built on it: on the footing problems, the scaled local
  error does not go below ~1e-12 on some cones, so the local solves run to their iteration
  limit with local tolerances <= 1e-12. They take 4–5 s, against 0.44 s with a local
  tolerance of 1e-10. `ONECONE_NSN` (no line search), with the same functions, reaches 1e-14.
  Not investigated further: the default local solver is now `DRUCKERPRAGER_NSN`.
* Not covered: elasto-plastic plane strain with szz as an unknown; plane stress in
  MixedProblems.
