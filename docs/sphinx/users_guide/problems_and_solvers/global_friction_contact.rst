.. SPDX-FileCopyrightText: INRIA
..
.. SPDX-License-Identifier: Apache-2.0

.. index::
   single: Global friction-contact problems (2 or 3D)

.. contents::

.. _gfc_problem:

Global friction-contact problems (2D or 3D)
*******************************************

Problem statement
=================

Given

* a symmetric positive semidefinite matrix :math:`{M} \in {{\mathrm{I\!R}}}^{n \times n}`

* a matrix :math:`{H} \in {{\mathrm{I\!R}}}^{n \times {d\, n_c}}`

* a vector :math:`{q} \in {{\mathrm{I\!R}}}^n`

* a vector :math:`{b} \in {{\mathrm{I\!R}}}^{d\, n_c}`

* a vector of coefficients of friction :math:`\mu \in{{\mathrm{I\!R}}}^{n_c}`

the global frictional contact problem, denoted by :math:`\mathrm{PFC}(M,H,q,b,\mu)`, consists in finding three vectors,

* the global velocity :math:`v\in{{\mathrm{I\!R}}}^n`,

* the relative local velocity :math:`u\in{{\mathrm{I\!R}}}^{d\,n_c}`,

* the contact forces :math:`r\in {{\mathrm{I\!R}}}^{d\,n_c}`,

such that:

.. math::

    \begin{eqnarray*} \begin{cases} M v = q + H r \\ u = H^\top v + b \\ \hat u = u +\left[ \left[\begin{array}{c} \mu^\alpha \|u^\alpha_{T}\|\\ 0 \\ 0 \end{array}\right]^T, \alpha = 1 \ldots n_c \right]^T \\ \ \ C^\star_{\mu} \ni {\hat u} \perp r \in C_{\mu} \end{cases} \end{eqnarray*}

where the Coulomb friction cone is defined by :math:`C_{\mu} = \prod\limits_{\alpha=1\ldots n_c} C^{\alpha}_{\mu^\alpha}`

with :math:`C^{\alpha}_{\mu^\alpha} =\{ r^\alpha, \|r^\alpha_{T}\| \leq \mu^\alpha r^\alpha_{N}\}`, and the set :math:`C^{\alpha,\star}_{\mu^\alpha}` is its dual.

The modified local velocity :math:`\widehat u` is not considered as an unknown, since it is uniquely determined by the local velocity :math:`u`.

Coulomb's friction law with Signorini's condition for the unilateral contact, written as a second-order cone complementarity condition

.. math::

    \begin{eqnarray} C^\star_{\mu} \ni {\hat u} \perp r \in C_{\mu} \end{eqnarray}

can be written, for each contact (index :math:`\alpha` dropped), in the more usual form

.. math::

    \begin{eqnarray} \begin{cases} 0 \leq u_{N} \perp r_N \geq 0 \quad\quad\text{ Signorini condition}\\ u_T = 0 \Rightarrow \|r_T\| \leq \mu r_N \quad\quad\text{ Sticking mode} \\ u_T \neq 0 \Rightarrow r_T = - \mu r_N \frac{u_T }{\|u_T\|} \quad\quad\text{ Sliding mode} \end{cases} \end{eqnarray}

This problem models any discretized frictional contact problem obtained from

* the time discretization of dynamic contact problems with event-capturing or event-tracking schemes,

* the time discretization of quasi-static contact problems,

* the modeling of static contact problems. In this last case, :math:`u` plays the role of the relative displacement at contact.

Implementation in numerics
==========================

Structure to define the problem: :cpp:class:`GlobalFrictionContactProblem`.

List of solvers: :cpp:enum:`FRICTION_SOLVER`, ids containing 'GLOBAL_FRICTION_3D' (:math:`d = 3`)
or 'GLOBAL_FRICTION_2D' (:math:`d = 2`).

The generic drivers are :cpp:func:`gfc3d_driver` (3D) and :cpp:func:`gfc2d_driver` (2D).

**From Python.** ``GlobalFrictionContactProblem(dimension, number_of_contacts, M, H, q, mu, b)``
(note the order: ``mu`` before ``b``; keywords are safer). ``M`` (n x n) and ``H``
(n x dimension * number_of_contacts) are numpy arrays (any memory order) or scipy sparse
matrices of any format (CSC, CSR, COO, BSR, sparse arrays...): a sparse matrix is converted to
CSC with sorted indices and no duplicate entries, on a copy (the caller's matrix is never
modified); a canonical CSC float64 matrix is shared without copy. The vectors may be any
array-like of floats. The shapes are checked when the problem is built, and ``solve`` requires
writeable contiguous float64 arrays of the right sizes for the reaction, the velocity and the
global velocity (it writes into them). ``GlobalFrictionContactProblem.from_file(fname)`` reads a
problem written by :cpp:func:`globalFrictionContact_printInFilename`, with dense or sparse
matrices.

.. code-block:: python

   import numpy as np
   import scipy.sparse as sp
   import siconos.numerics as sn

   problem = sn.GlobalFrictionContactProblem(
       dimension=3, number_of_contacts=nc, M=sp.csr_matrix(M), H=sp.csr_matrix(H),
       q=q, mu=mu, b=b)
   options = sn.SolverOptions(sn.solver_ids.SICONOS_GLOBAL_FRICTION_3D_NSN_AC)
   r, u, v = np.zeros(3 * nc), np.zeros(3 * nc), np.zeros(M.shape[0])
   info = problem.solve(r, u, v, options)

.. _gfc_error:

Error strategy
==============

**Error of a solution.** The solvers stop on the error computed by :cpp:func:`gfc3d_compute_error`
(:cpp:func:`gfc2d_compute_error` in 2D). It recomputes :math:`u = H^\top v + b` and adds

* the relative residual of the equilibrium,
  :math:`\|M v - q - H r\| / \max(\|q\|, \|M v\|, \|H r\|)`,

* a scaled error of the complementarity: the natural map
  :math:`F^\alpha = r^\alpha - P_{C^\alpha_{\mu^\alpha}}(r^\alpha - \rho_\alpha \hat u^\alpha)`
  divided by the scale
  :math:`s_\alpha = \max(s_{\min}, \|r^\alpha\| + \rho_\alpha \max(\|\hat u^\alpha\|, \|u^\alpha_{ref}\|))`.
  The reference :math:`u_{ref} = |H^\top v - H^\top M^{-1} q| + |H^\top M^{-1} q + b|` is the one of
  the reduced (local) problem, so that the global and the reduced errors coincide when :math:`M` is
  diagonal; :math:`\rho_\alpha = 1/\|W_{\alpha\alpha}\|_F` balances the units of :math:`r` and :math:`u`,
  with :math:`W \approx H^\top \mathrm{diag}(M)^{-1} H`.

The error is independent of the scale of the data and of the units. Its options have the same
indices for all the problems of numerics (``natural_map_error.h``):

* iparam[25], the scope of the scale:

  * per vector (``NATURAL_MAP_ERROR_SCOPE_PER_VECTOR`` = ``SICONOS_FRICTION_3D_SCALING_SCOPE_PER_VECTOR``,
    default): the residual of the whole vector is compared with the norms of the whole vectors
    :math:`r` and :math:`\rho \hat u`. Lightly loaded contacts weigh little: this is the stopping
    test suited to simulations, where the accuracy of :math:`v` and :math:`H r` matters.
  * per contact (``NATURAL_MAP_ERROR_SCOPE_PER_BLOCK`` = ``SICONOS_FRICTION_3D_SCALING_SCOPE_PER_CONE``):
    the error of each contact is relative to its own force and velocity. This is the stricter test,
    used by the tests of Siconos to validate the solvers; it may not be reachable at tight tolerances
    on large problems whose contact forces span many orders of magnitude.

  The default is written in every new ``SolverOptions`` (internal solvers included) and used by the
  errors computed without options. It can be changed with
  :cpp:func:`natural_map_error_set_default_scope` (python:
  ``siconos.numerics.natural_map_error_set_default_scope(siconos.numerics.NATURAL_MAP_ERROR_SCOPE_PER_BLOCK)``);
  options created before the call keep their scope.

* dparam[30], the safeguard :math:`\delta` of the scale: :math:`s_{\min} = \delta \max_\alpha s_\alpha`
  (default :math:`10^{-8}`), for the nearly unloaded contacts. Per contact it sets a floor of the
  error: a contact whose reaction and velocity are both at round-off level has an error of about
  :math:`c\,\epsilon/\delta`, :math:`10^{-8}` to :math:`10^{-7}`, which no iteration reduces.
  Tolerances below about :math:`10^{-6}` may therefore not be reachable when such contacts exist.

The details (norms, reductions, choice of the defaults, measurements) are in
``docs/devel/NATURAL_MAP_ERROR.md`` and ``docs/devel/NATURAL_MAP_ERROR.md#default-scope``.

**Tolerance of the internal solvers.** To set the tolerance of the internal solver (when it makes
sense), use :cpp:func:`gfc3d_set_internalsolver_tolerance`. See the details in :ref:`fc_error`.


.. _gfc3d_solvers:

Available 3D global friction solvers
====================================

The default values below are the ones of the ``SolverOptions`` created for each solver
(``solver_options_create(id)`` in C, ``SolverOptions(id)`` in python).

NSGS (:cpp:enumerator:`SICONOS_GLOBAL_FRICTION_3D_NSGS`)
""""""""""""""""""""""""""""""""""""""""""""""""""""""""

Nonsmooth Gauss-Seidel solver on the global problem, without forming the Delassus matrix
:math:`W = H^\top M^{-1} H`: each local problem uses the diagonal block :math:`W_{\alpha\alpha}`, and
the global velocity is updated after each contact. It gives the same iterates as
:cpp:enumerator:`SICONOS_GLOBAL_FRICTION_3D_NSGS_WR`, but it stops on the error of the global
problem (the error it reports), where ``NSGS_WR`` stops on the error of the reduced problem.

**Driver:** :cpp:func:`gfc3d_nsgs`

**Parameters:** same as :cpp:enumerator:`SICONOS_FRICTION_3D_NSGS`, with

* iparam[SICONOS_IPARAM_MAX_ITER] = 10000
* dparam[SICONOS_DPARAM_TOL] = 1e-4
* iparam[SICONOS_GLOBAL_FRICTION_3D_NSGS_IPARAM_RECOMPUTE_V] = 10: the global velocity is recomputed
  from the reactions every 10 sweeps (0: never), against the drift of its updates.

Internal solver: :cpp:enumerator:`SICONOS_FRICTION_3D_ONECONTACT_NSN_GP`.

The accelerations of :cpp:enumerator:`SICONOS_FRICTION_3D_NSGS`
(iparam[SICONOS_FRICTION_3D_NSGS_IPARAM_ACCELERATION]) apply; the default AUTO is the Nesterov
extrapolation when :math:`M` is the mass matrix of rigid bodies, plain sweeps otherwise.

APGD (:cpp:enumerator:`SICONOS_GLOBAL_FRICTION_3D_APGD`, :cpp:enumerator:`SICONOS_GLOBAL_FRICTION_3D_APGD_WR`)
""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

:cpp:enumerator:`SICONOS_FRICTION_3D_APGD` on the reduced problem. ``APGD`` does not form
:math:`W = H^\top M^{-1} H`: the products are :math:`W x = H^\top (Z x)` with
:math:`Z = M^{-1} H`, as :cpp:enumerator:`SICONOS_GLOBAL_FRICTION_3D_NSGS`. ``APGD_WR``
forms :math:`W`. Both give the same iterates up to rounding. ``APGD`` is faster when
:math:`M` is block diagonal (rigid bodies), ``APGD_WR`` when :math:`M` is a connected FEM
matrix: then :math:`Z` is nearly dense.

**Drivers:** :cpp:func:`gfc3d_apgd`, :cpp:func:`gfc3d_apgd_wr`

**Parameters:** those of :cpp:enumerator:`SICONOS_FRICTION_3D_APGD`
(iparam[SICONOS_IPARAM_MAX_ITER] = 20000, dparam[SICONOS_DPARAM_TOL] = 1e-6).

Nonsmooth Newton, Alart-Curnier (:cpp:enumerator:`SICONOS_GLOBAL_FRICTION_3D_NSN_AC`)
""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

Nonsmooth Newton method on the global problem: one sparse LU factorization of the Newton
matrix per iteration (by default a KLU refactorization that keeps the pivot sequence),
line search, and a Levenberg-Marquardt step when the Newton iteration stalls.

**Driver:** :cpp:func:`gfc3d_nonsmooth_Newton_AlartCurnier`

**Parameters:**

* iparam[SICONOS_IPARAM_MAX_ITER] = 1000
* dparam[SICONOS_DPARAM_TOL] = 1e-6

* iparam[SICONOS_FRICTION_3D_NSN_FORMULATION]

  * SICONOS_FRICTION_3D_NSN_FORMULATION_ALARTCURNIER_STD (default)
  * SICONOS_FRICTION_3D_NSN_FORMULATION_JEANMOREAU_STD
  * SICONOS_FRICTION_3D_NSN_FORMULATION_ALARTCURNIER_GENERATED
  * SICONOS_FRICTION_3D_NSN_FORMULATION_JEANMOREAU_GENERATED
  * SICONOS_FRICTION_3D_NSN_FORMULATION_NULL

* iparam[SICONOS_FRICTION_3D_NSN_NEWTON_FACTORIZATION]

  * SICONOS_FRICTION_3D_NSN_NEWTON_FACTORIZATION_KLU_REFACTORIZE (default): KLU (when it is
    built), one factorization then refactorizations with the same pivot sequence, a new
    factorization when they become unstable; the pattern of the Newton matrix is kept fixed
  * SICONOS_FRICTION_3D_NSN_NEWTON_FACTORIZATION_NEW: a new factorization at each iteration
    with the default sparse solver

* iparam[SICONOS_FRICTION_3D_NSN_RHO_STRATEGY]

  * SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_SPLIT_SPECTRAL_NORM (default): :math:`\rho_\alpha`
    per contact, from the exact diagonal blocks of :math:`W` when :math:`M` is block-diagonal
    (rigid bodies), otherwise :math:`0.05` times the inverse of the diagonal blocks of
    :math:`H^\top \mathrm{diag}(M)^{-1} H`
  * SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_CONSTANT: :math:`\rho` = dparam[SICONOS_FRICTION_3D_NSN_RHO] (default 1)
  * SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_SPECTRAL_NORM,
    SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_SPLIT_SPECTRAL_NORM_COND,
    SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_ADAPTIVE,
    SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_USER_PROVIDED

* iparam[SICONOS_FRICTION_3D_NSN_LINESEARCH]

  * SICONOS_FRICTION_3D_NSN_LINESEARCH_GOLDSTEINPRICE (default)
  * SICONOS_FRICTION_3D_NSN_LINESEARCH_ARMIJO
  * SICONOS_FRICTION_3D_NSN_LINESEARCH_NO

* iparam[SICONOS_FRICTION_3D_NSN_LINESEARCH_MAX_ITER] = 1000: maximum number of iterations of the line search.

* iparam[SICONOS_FRICTION_3D_NSN_LM_FALLBACK] = 1: Levenberg-Marquardt step when the Newton
  iteration stalls, with the coefficient dparam[SICONOS_FRICTION_3D_NSN_LM_COEF] = 1.

* iparam[SICONOS_FRICTION_3D_NSN_PROXIMAL_POINT_RESCUE] = 1: when the iteration stalls and a
  Levenberg-Marquardt step did not help, proximal point iterations on the reactions,
  :math:`\Phi_{AC}(u, r) + \tau D (r - \bar r) = 0` with the centre :math:`\bar r` held over
  several iterations, until their line search fails (at most twice per run).

* iparam[SICONOS_FRICTION_3D_NSN_REGULARIZATION] = SICONOS_FRICTION_3D_NSN_REGULARIZATION_PROXIMAL:
  proximal term :math:`\tau_k D (r - r_k)` on the reactions, :math:`\tau_k = \min(1, c\,\varepsilon_{k-1})`
  with :math:`c` = dparam[SICONOS_FRICTION_3D_NSN_TAU] = 1 and :math:`\varepsilon_{k-1}` the error
  of the previous iterate (non-unique tangential reactions when :math:`H` is rank deficient).
  SICONOS_FRICTION_3D_NSN_REGULARIZATION_ZERO_DIAGONAL: dparam[SICONOS_FRICTION_3D_NSN_REGUL] = 1e-6
  on the zero diagonal entries of the contact block of the Newton matrix, which keeps the
  fill-reducing order of the sparse LU; the exact Newton direction is recovered by iterative
  refinement.

* iparam[SICONOS_FRICTION_3D_NSN_WARM_START_STRATEGY] = SICONOS_FRICTION_3D_NSN_WARM_START_AUTO: warm
  start by :cpp:enumerator:`SICONOS_GLOBAL_FRICTION_3D_VI_FPP`
  (iparam[SICONOS_FRICTION_3D_NSN_WARM_START_MAX_ITER] = 50 iterations), only if the first factorization
  of the Newton matrix fails.

* iparam[SICONOS_FRICTION_3D_NSN_MEMORY_ALLOCATED] = 0: 0 if memory for the internal work arrays must be allocated, otherwise 1.
* iparam[SICONOS_FRICTION_3D_NSN_MPI_COM] = -1
* iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION_FREQUENCY] = 1

Interior point methods
""""""""""""""""""""""

The interior point methods follow the central path of the problem written as a second-order cone
complementarity problem. They stop on the error of the original problem (:ref:`gfc_error`) and
return the iterate with the smallest error. An interior point method stays inside the cones, so
that barely open contacts keep a small reaction: when the error is still above the tolerance at the
end, the returned point is polished by :cpp:enumerator:`SICONOS_GLOBAL_FRICTION_3D_NSN_AC`
(internal solver 0, at most 10 iterations), and the polished point is kept if its error is smaller
(iparam[SICONOS_FRICTION_3D_IPM_IPARAM_POLISH] = SICONOS_FRICTION_3D_IPM_POLISH_YES; the number of
polishing iterations is returned in iparam[SICONOS_FRICTION_3D_IPM_IPARAM_POLISH_ITER_DONE]).

Frictionless contacts are not handled: the problem is written on the self-dual second-order cone
by the change of variables :math:`r = \mathrm{diag}(1, \mu, \mu)\, \tilde r`, which degenerates
when :math:`\mu = 0` (the cone becomes the half-line of :math:`r_N`). When a friction coefficient
is not positive, the IPM solvers (:cpp:enumerator:`SICONOS_GLOBAL_FRICTION_3D_IPM_FP`,
:cpp:enumerator:`SICONOS_GLOBAL_FRICTION_3D_IPM_SNM` and its variants,
:cpp:enumerator:`SICONOS_GLOBAL_FRICTION_3D_IPM_ANM`) return info = 1 without iterating, with
an error message.

**IPM, fixed point on the De Saxcé shift** (:cpp:enumerator:`SICONOS_GLOBAL_FRICTION_3D_IPM_FP`,
formerly SICONOS_GLOBAL_FRICTION_3D_IPM, still accepted)

Primal-dual interior point method with the Nesterov-Todd scaling; the De Saxcé shift
:math:`\mu \|u_T\|` is updated inside the iterations.

**Driver:** :cpp:func:`gfc3d_IPM_FP`

**Parameters:**

* iparam[SICONOS_IPARAM_MAX_ITER] = 1000
* dparam[SICONOS_DPARAM_TOL] = 1e-8
* iparam[SICONOS_FRICTION_3D_IPM_IPARAM_UPDATE_S] = SICONOS_FRICTION_3D_IPM_IPARAM_UPDATE_S_INTERNAL
* iparam[SICONOS_FRICTION_3D_IPM_IPARAM_LS_FORM] = SICONOS_FRICTION_3D_IPM_IPARAM_LS_2X2_QPH
* iparam[SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT] = SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT_NO
* iparam[SICONOS_FRICTION_3D_IPM_IPARAM_NEWTON_FACTORIZATION] =
  SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_AUTO (default): when numerics is built with MUMPS
  and the problem is mesh-like (:math:`\mathrm{nnz}(M + H H^T) \le 2\,\mathrm{nnz}(M)`, finite
  elements), the 2x2 matrix is factorized by the :math:`LDL^T` of MUMPS; otherwise as
  SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_SCHUR_CHOLMOD.
  SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_MUMPS: MUMPS on any problem.
  SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_SCHUR_CHOLMOD: when numerics is built with CHOLMOD
  (SuiteSparse), the 2x2 system is solved through its Schur complement on the velocities
  :math:`K = M + H^T Q_p^2 H` (symmetric positive definite) by a sparse Cholesky factorization,
  used when :math:`K` has at most twice the nonzeros of :math:`M` (finite elements: same pattern;
  rigid bodies keep the :math:`LDL^T` factorization of the 2x2 matrix, also used with
  SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_NEW)
* dparam[SICONOS_FRICTION_3D_IPM_SIGMA_PARAMETER_1/2/3] = 1e-10, 3, 1 (centering parameter)
* dparam[SICONOS_FRICTION_3D_IPM_GAMMA_PARAMETER_1/2] = 0.9, 0.09 (safety coefficients of the step length)

**IPM, smoothing and Newton** (:cpp:enumerator:`SICONOS_GLOBAL_FRICTION_3D_IPM_SNM`)

Interior point method whose Newton system on :math:`(v, u, r, t)` is solved without scaling.

**Driver:** :cpp:func:`gfc3d_IPM_SNM`

**Parameters:**

* iparam[SICONOS_IPARAM_MAX_ITER] = 500
* dparam[SICONOS_DPARAM_TOL] = 1e-14
* iparam[SICONOS_FRICTION_3D_IPM_IPARAM_LS_FORM] = SICONOS_FRICTION_3D_IPM_IPARAM_LS_4X4_NOSCAL
* iparam[SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT] = SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT_YES
* iparam[SICONOS_FRICTION_3D_IPM_IPARAM_NEWTON_FACTORIZATION] =
  SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_AUTO (default): when numerics is built with MUMPS
  and the problem is mesh-like (finite elements), the Newton matrix is factorized by MUMPS at
  each iteration; otherwise as SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_KLU_REFACTORIZE.
  SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_MUMPS: MUMPS on any problem.
  SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_KLU_REFACTORIZE: the pattern of the Newton matrix
  does not change, so its sparse LU keeps the pivot order from one iteration to the next (a new
  factorization when the pattern differs or the old pivots are unstable), with KLU when numerics
  is built with it. SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_REFACTORIZE: the same with the
  default sparse solver; SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_NEW: a new factorization at
  each iteration.
* dparam[SICONOS_FRICTION_3D_IPM_SIGMA_PARAMETER_1/2/3] and dparam[SICONOS_FRICTION_3D_IPM_GAMMA_PARAMETER_1/2]: as
  :cpp:enumerator:`SICONOS_GLOBAL_FRICTION_3D_IPM_FP`

**IPM SNM, then proximal point** (:cpp:enumerator:`SICONOS_GLOBAL_FRICTION_3D_IPM_SNM_PROX`)

:cpp:enumerator:`SICONOS_GLOBAL_FRICTION_3D_IPM_SNM`, then the proximal point method
(:cpp:enumerator:`SICONOS_FRICTION_3D_PROX`, Newton inside) on the reduced problem, from the end
point of the IPM. The proximal stage replaces the NSN polishing, which is off.

**Driver:** :cpp:func:`gfc3d_driver`

**Parameters:** those of :cpp:enumerator:`SICONOS_GLOBAL_FRICTION_3D_IPM_SNM`, with
iparam[SICONOS_FRICTION_3D_IPM_IPARAM_POLISH] = SICONOS_FRICTION_3D_IPM_POLISH_NO and
internalSolvers[0] = :cpp:enumerator:`SICONOS_FRICTION_3D_PROX` at the tolerance of the IPM.
iparam[SICONOS_IPARAM_ITER_DONE] counts the IPM iterations and the Newton iterations of the
proximal stage; the solver fails when the error of the original problem is above the tolerance.

**IPM, asymptotic numerical method** (:cpp:enumerator:`SICONOS_GLOBAL_FRICTION_3D_IPM_ANM`)

Continuation of the central path by power series (asymptotic numerical method); it solves problems
on which the other interior point methods stall.

**Driver:** :cpp:func:`gfc3d_IPM_ANM`

**Parameters:**

* iparam[SICONOS_IPARAM_MAX_ITER] = 5000
* dparam[SICONOS_DPARAM_TOL] = 1e-12
* iparam[SICONOS_FRICTION_3D_IPM_ANM_IPARAM_DEGREE] = 25: degree of the series of a continuation step
* dparam[SICONOS_FRICTION_3D_IPM_ANM_DPARAM_TOL_SERIES] = 1e-16: tolerance on the series (step length)
* dparam[SICONOS_FRICTION_3D_IPM_ANM_DPARAM_ARC_LENGTH] = 1: arc length of the first step
* dparam[SICONOS_FRICTION_3D_IPM_ANM_DPARAM_STARTING_POINT] = 10: starting point
* dparam[SICONOS_FRICTION_3D_IPM_ANM_DPARAM_TOL_REFINEMENT] = 1e-16: tolerance of the roll-backs
* dparam[SICONOS_FRICTION_3D_IPM_ANM_DPARAM_PADE_TOL] = 1e-6: Padé step (0: polynomial step)
* iparam[SICONOS_FRICTION_3D_IPM_ANM_IPARAM_NEWTON_SYSTEM]

  * SICONOS_FRICTION_3D_IPM_ANM_NEWTON_SYSTEM_FULL (default): linear systems in (u, r, s, v), of
    size 7 nc + n
  * SICONOS_FRICTION_3D_IPM_ANM_NEWTON_SYSTEM_SCHUR_V: u, s and r eliminated contact by contact,
    linear systems in v only, of size n (matrix M + H P G P H^T, G block diagonal)
* iparam[SICONOS_FRICTION_3D_IPM_ANM_IPARAM_PATH_FOLLOWING]

  * SICONOS_FRICTION_3D_IPM_ANM_PATH_FOLLOWING_ANM (default): the series from the starting point
  * SICONOS_FRICTION_3D_IPM_ANM_PATH_FOLLOWING_HYBRID: a predictor-corrector (pseudo-arclength,
    with the cone constraint on the tangential velocity smoothed by
    dparam[SICONOS_FRICTION_3D_IPM_ANM_DPARAM_PC_SMOOTHING] :math:`\mu^2`, default 1) follows the
    path first; the series take over when :math:`\mu` falls below
    dparam[SICONOS_FRICTION_3D_IPM_ANM_DPARAM_PC_MU_END] = 3.06e-11 times its starting value,
    when the error falls below dparam[SICONOS_FRICTION_3D_IPM_ANM_DPARAM_PC_SWITCH_ERROR] = 1e-6,
    or when the predictor-corrector stalls; they restart from an older point of its path if they
    fail. More robust on the large granular problems (FCLIB Chute: 78 of 175 solved at 1e-8,
    against 70); output iparam[SICONOS_FRICTION_3D_IPM_ANM_IPARAM_PC_STEPS], the steps of the
    predictor-corrector

* polishing by :cpp:enumerator:`SICONOS_GLOBAL_FRICTION_3D_NSN_AC` with at most 100 iterations

PATH (GAMS) (:cpp:enumerator:`SICONOS_GLOBAL_FRICTION_3D_GAMS_PATH`)
""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

Available only when numerics is built with GAMS.

**Driver:** :cpp:func:`gfc3d_AVI_gams_path`

**Parameters:** same as :cpp:enumerator:`SICONOS_FRICTION_3D_GAMS_PATH`.

PATHVI (GAMS) (:cpp:enumerator:`SICONOS_GLOBAL_FRICTION_3D_GAMS_PATHVI`)
""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

Available only when numerics is built with GAMS.

**Driver:** :cpp:func:`gfc3d_AVI_gams_pathvi`

**Parameters:** same as :cpp:enumerator:`SICONOS_FRICTION_3D_GAMS_PATHVI`.

Fixed-Point projection (VI reformulation) (:cpp:enumerator:`SICONOS_GLOBAL_FRICTION_3D_VI_FPP`)
"""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

**Driver:** :cpp:func:`gfc3d_VI_FixedPointProjection`

**Parameters:** same as :cpp:enumerator:`SICONOS_FRICTION_3D_VI_FPP` (max_iter 1000, tol 1e-4).

Extra-Gradient (VI reformulation) (:cpp:enumerator:`SICONOS_GLOBAL_FRICTION_3D_VI_EG`)
""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

**Driver:** :cpp:func:`gfc3d_VI_ExtraGradient`

**Parameters:** same as :cpp:enumerator:`SICONOS_FRICTION_3D_VI_EG` (max_iter 1000, tol 1e-4).

ACLM Fixed point (:cpp:enumerator:`SICONOS_GLOBAL_FRICTION_3D_ACLMFP`)
""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

**Driver:** :cpp:func:`gfc3d_ACLMFixedPoint`

**Parameters:**

* iparam[SICONOS_IPARAM_MAX_ITER] = 1000;
* iparam[SICONOS_FRICTION_3D_IPARAM_INTERNAL_ERROR_STRATEGY] = SICONOS_FRICTION_3D_INTERNAL_ERROR_STRATEGY_ADAPTIVE
* dparam[SICONOS_DPARAM_TOL] = 1e-4;
* dparam[SICONOS_FRICTION_3D_DPARAM_INTERNAL_ERROR_RATIO] = 2.0

Internal solver: :cpp:enumerator:`SICONOS_CONVEXQP_ADMM` (max_iter 1000), see :ref:`convex_qp_solvers`.

ADMM (:cpp:enumerator:`SICONOS_GLOBAL_FRICTION_3D_ADMM`)
""""""""""""""""""""""""""""""""""""""""""""""""""""""""

Solver based on the `ADMM method <https://stanford.edu/~boyd/admm.html>`_.

**Driver:** :cpp:func:`gfc3d_ADMM`

**Parameters:**

* iparam[SICONOS_IPARAM_MAX_ITER] = 20000;

* iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION_FREQUENCY] = 50

* iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_ACCELERATION]

  * SICONOS_FRICTION_3D_ADMM_ACCELERATION
  * SICONOS_FRICTION_3D_ADMM_ACCELERATION_AND_RESTART (default)
  * SICONOS_FRICTION_3D_ADMM_NO_ACCELERATION

* iparam[SICONOS_FRICTION_3D_IPARAM_SPARSE_STORAGE]

  * SICONOS_FRICTION_3D_FORCED_SPARSE_STORAGE
  * SICONOS_FRICTION_3D_KEEP_STORAGE (default)

* iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_INITIAL_RHO] =

  * SICONOS_FRICTION_3D_ADMM_INITIAL_RHO_GIVEN (default)
  * SICONOS_FRICTION_3D_ADMM_INITIAL_RHO_NORM_INF
  * SICONOS_FRICTION_3D_ADMM_INITIAL_RHO_EIGENVALUES;

* iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_RHO_STRATEGY]

  * SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY_RESIDUAL_BALANCING (default)
  * SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY_SCALED_RESIDUAL_BALANCING
  * SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY_CONSTANT

* iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_RHO_UPDATE]: each change of rho costs a factorization
  of :math:`M + \rho H H^T` (a sparse Cholesky by CHOLMOD when :math:`M` is symmetric and numerics
  is built with it, LU otherwise)

  * SICONOS_FRICTION_3D_ADMM_RHO_UPDATE_FACTORIZATION_COST (default): rho may change only once
    the iterations since its last change cost
    dparam[SICONOS_FRICTION_3D_ADMM_RHO_UPDATE_COST_FRACTION] = 0.5 times a factorization
    (counted in flops); on finite element meshes the change is
    :math:`\rho \leftarrow \rho \sqrt{r/s}` (primal and dual residuals), when this factor is
    above 5 or below 1/5
  * SICONOS_FRICTION_3D_ADMM_RHO_UPDATE_EVERY_ITERATION: rho multiplied or divided by
    dparam[SICONOS_FRICTION_3D_ADMM_BALANCING_RESIDUAL_TAU] = 2 when the residuals differ by
    dparam[SICONOS_FRICTION_3D_ADMM_BALANCING_RESIDUAL_PHI] = 10, checked at every iteration

* iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_GET_PROBLEM_INFO]

  * SICONOS_FRICTION_3D_ADMM_GET_PROBLEM_INFO_NO (default)
  * SICONOS_FRICTION_3D_ADMM_GET_PROBLEM_INFO_YES

* iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_FULL_H] = SICONOS_FRICTION_3D_ADMM_FULL_H_NO;
* iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_UPDATE_S] = SICONOS_FRICTION_3D_ADMM_UPDATE_S_YES;

* iparam[SICONOS_FRICTION_3D_IPARAM_RESCALING]

  * SICONOS_FRICTION_3D_RESCALING_NO (default)
  * SICONOS_FRICTION_3D_RESCALING_SCALAR,
  * SICONOS_FRICTION_3D_RESCALING_BALANCING_M,
  * SICONOS_FRICTION_3D_RESCALING_BALANCING_MH

  The rescaling is done by :cpp:func:`gfc3d_driver` (also for GFC3D_NSN_AC and GFC3D_IPM_FP):
  the solver stops on the error of the rescaled problem, and the error reported
  (dparam[SICONOS_DPARAM_RESIDU], info) is that of the original problem, with the error the solver
  stops on (the associated convex problem when UPDATE_S is NO). When it is above the tolerance,
  ADMM and NSN_AC run again from their last point with a smaller tolerance (at most 3 runs in all,
  within the maximum number of iterations).

* iparam[SICONOS_FRICTION_3D_IPARAM_RESCALING_CONE]=SICONOS_FRICTION_3D_RESCALING_CONE_NO; (RESCALING_CONE_YES is not implemented for GFC3D_ADMM: ignored with a warning)
* dparam[SICONOS_DPARAM_TOL] = 1e-6;
* dparam[SICONOS_FRICTION_3D_ADMM_RHO] = 0.1;
* dparam[SICONOS_FRICTION_3D_ADMM_RESTART_ETA] = 0.999;
* dparam[SICONOS_FRICTION_3D_ADMM_BALANCING_RESIDUAL_TAU] = 2.
* dparam[SICONOS_FRICTION_3D_ADMM_BALANCING_RESIDUAL_PHI] = 10.;


Solvers with reformulation
--------------------------

All solvers whose id ends with '_WR' (With Reformulation)
start by reformulating the global problem as a local one, which is then solved
with one of the fc3d solvers. The Delassus matrix :math:`W = H^\top M^{-1} H` is formed with a
sparse Cholesky factorization of :math:`M` (LU when :math:`M` is not symmetric positive definite),
whose factors are reused to recover the global velocity.


NSGS, with reformulation (:cpp:enumerator:`SICONOS_GLOBAL_FRICTION_3D_NSGS_WR`)
"""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

Nonsmooth Gauss-Seidel solver with reformulation.

**Driver:** :cpp:func:`gfc3d_nsgs_wr`

**Parameters:** same as :cpp:enumerator:`SICONOS_FRICTION_3D_NSGS` (max_iter 10000, tol 1e-4).

Proximal point, with reformulation (:cpp:enumerator:`SICONOS_GLOBAL_FRICTION_3D_PROX_WR`)
"""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

**Driver:** :cpp:func:`gfc3d_proximal_wr`

**Parameters:** same as :cpp:enumerator:`SICONOS_FRICTION_3D_PROX`.

DeSaxce FixedPoint, with reformulation (:cpp:enumerator:`SICONOS_GLOBAL_FRICTION_3D_DSFP_WR`)
"""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

**Driver:** :cpp:func:`gfc3d_DeSaxceFixedPoint_wr`

**Parameters:** same as :cpp:enumerator:`SICONOS_FRICTION_3D_DSFP`.

Tresca FixedPoint, with reformulation (:cpp:enumerator:`SICONOS_GLOBAL_FRICTION_3D_TFP_WR`)
""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

**Driver:** :cpp:func:`gfc3d_TrescaFixedPoint_wr`

**Parameters:** same as :cpp:enumerator:`SICONOS_FRICTION_3D_TFP`.

Nonsmooth Newton, Alart-Curnier, with reformulation (:cpp:enumerator:`SICONOS_GLOBAL_FRICTION_3D_NSN_AC_WR`)
"""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

**Driver:** :cpp:func:`gfc3d_nonsmooth_Newton_AlartCurnier_wr`

**Parameters:** same as :cpp:enumerator:`SICONOS_FRICTION_3D_NSN_AC`.

ADMM, with reformulation (:cpp:enumerator:`SICONOS_GLOBAL_FRICTION_3D_ADMM_WR`)
""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

**Driver:** :cpp:func:`gfc3d_admm_wr`

**Parameters:** same as :cpp:enumerator:`SICONOS_FRICTION_3D_ADMM` (max_iter 20000, tol 1e-6).

IPM SNM, with reformulation (:cpp:enumerator:`SICONOS_GLOBAL_FRICTION_3D_IPM_SNM_WR`)
""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

**Driver:** :cpp:func:`gfc3d_ipm_snm_wr`

**Parameters:** same as :cpp:enumerator:`SICONOS_FRICTION_3D_IPM_SNM` (max_iter 500, tol 1e-10).

.. _gfc2d_solvers:

Available 2D global friction solvers
====================================

Nonsmooth Newton, Alart-Curnier (:cpp:enumerator:`SICONOS_GLOBAL_FRICTION_2D_NSN_AC`)
""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

**Driver:** :cpp:func:`gfc2d_nonsmooth_Newton_AlartCurnier`

**Parameters:**

* iparam[SICONOS_IPARAM_MAX_ITER] = 100
* dparam[SICONOS_DPARAM_TOL] = 1e-6
* iparam[SICONOS_FRICTION_2D_NSN_FORMULATION]

  * SICONOS_FRICTION_2D_NSN_FORMULATION_ALART_CURNIER (default)
  * SICONOS_FRICTION_2D_NSN_FORMULATION_JEAN_MOREAU

* iparam[SICONOS_FRICTION_3D_NSN_RHO_STRATEGY] = SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_SPLIT_SPECTRAL_NORM,
  as :cpp:enumerator:`SICONOS_GLOBAL_FRICTION_3D_NSN_AC`
* iparam[SICONOS_FRICTION_3D_NSN_LINESEARCH] = SICONOS_FRICTION_3D_NSN_LINESEARCH_GOLDSTEINPRICE, with at
  most iparam[SICONOS_FRICTION_3D_NSN_LINESEARCH_MAX_ITER] = 10 iterations
* iparam[SICONOS_FRICTION_2D_NSN_LM_FALLBACK] = 0: no Levenberg-Marquardt fallback (on the granular 2D
  test problems it moved the iterate to a wrong region); dparam[SICONOS_FRICTION_2D_NSN_LM_COEF] = 1
* iparam[SICONOS_FRICTION_2D_NSN_REGULARIZATION] = SICONOS_FRICTION_2D_NSN_REGULARIZATION_ZERO_DIAGONAL,
  dparam[SICONOS_FRICTION_2D_NSN_REGUL] = 1e-6, as in 3D
* iparam[SICONOS_FRICTION_2D_NSN_NEWTON_FACTORIZATION] =
  SICONOS_FRICTION_3D_NSN_NEWTON_FACTORIZATION_KLU_REFACTORIZE: KLU refactorization of the
  Newton matrix with the kept pivot sequence, as in 3D (NEW: a new factorization at each
  iteration)
* iparam[SICONOS_FRICTION_2D_NSN_WARM_START_STRATEGY] = SICONOS_FRICTION_2D_NSN_WARM_START_AUTO: warm start by
  :cpp:enumerator:`SICONOS_GLOBAL_FRICTION_2D_VI_FPP`
  (iparam[SICONOS_FRICTION_2D_NSN_WARM_START_MAX_ITER] = 50 iterations) only if the first
  factorization fails
* iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION_FREQUENCY] = 1

NSGS, with reformulation (:cpp:enumerator:`SICONOS_GLOBAL_FRICTION_2D_NSGS_WR`)
"""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

**Driver:** :cpp:func:`gfc2d_nsgs_wr`

**Parameters:** same as :cpp:enumerator:`SICONOS_FRICTION_2D_NSGS` (max_iter 1000, tol 1e-4).

Fixed-Point projection (VI reformulation) (:cpp:enumerator:`SICONOS_GLOBAL_FRICTION_2D_VI_FPP`)
"""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

**Driver:** :cpp:func:`gfc2d_VI_FixedPointProjection`

**Parameters:** max_iter 1000, tol 1e-4, as :cpp:enumerator:`SICONOS_GLOBAL_FRICTION_3D_VI_FPP`.

Extra-Gradient (VI reformulation) (:cpp:enumerator:`SICONOS_GLOBAL_FRICTION_2D_VI_EG`)
""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

**Driver:** :cpp:func:`gfc2d_VI_ExtraGradient`

**Parameters:** max_iter 1000, tol 1e-4, as :cpp:enumerator:`SICONOS_GLOBAL_FRICTION_3D_VI_EG`.
