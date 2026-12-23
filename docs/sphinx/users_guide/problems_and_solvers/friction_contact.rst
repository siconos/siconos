.. SPDX-FileCopyrightText: INRIA
..
.. SPDX-License-Identifier: Apache-2.0

.. index::
   single: Friction-contact problems (2 or 3D)

.. contents::

.. _fc_problem:

Friction-contact problems (2 or 3D)
***********************************

Problem statement
=================


Given

* a symmetric positive semidefinite matrix :math:`{M} \in {{\mathrm{I\!R}}}^{n \times n}`

* a vector :math:`{q} \in {{\mathrm{I\!R}}}^n`

* a vector of coefficients of friction :math:`\mu \in{{\mathrm{I\!R}}}^{n_c}`

the (reduced or dual) frictional contact problem, denoted by :math:`\mathrm{FC}(M,q,\mu)`, is to find two vectors, the relative local velocity :math:`u\in{{\mathrm{I\!R}}}^n` and the contact forces :math:`r\in {{\mathrm{I\!R}}}^n`, such that

.. math::

    \begin{eqnarray*} \begin{cases}
    u = M r + q \\
    \hat u = u +\left[ \left[\begin{array}{c} \mu^\alpha \|u^\alpha_{T}\|\\ 0 \\ 0 \end{array}\right]^T, \alpha = 1 \ldots n_c \right]^T \\ \ \ C^\star_{\mu} \ni {\hat u} \perp r \in C_{\mu}
    \end{cases} \end{eqnarray*}

where the Coulomb friction cone is defined by :math:`C_{\mu} = \prod\limits_{\alpha=1\ldots n_c} C^{\alpha}_{\mu^\alpha}`

with :math:`C^{\alpha}_{\mu^\alpha} =\{ r^\alpha, \|r_{t}\| \leq \mu_{\alpha} |r^\alpha_{n}|\}`, and the set :math:`C^{\alpha,\star}_{\mu^\alpha}` is its dual.

The modified local velocity :math:`\widehat u` is not considered as an unknown, since it is uniquely determined by the local velocity :math:`u`. Coulomb's friction law with Signorini's condition for the unilateral contact, written as a second-order cone complementarity condition

.. math::

    \begin{eqnarray} C^\star_{\mu} \ni {\hat u} \perp r \in C_{\mu} \end{eqnarray}

can be written in the more usual form

.. math::

    \begin{eqnarray} \begin{cases} 0 \leq u_{N} \perp r_N \geq 0 \quad\quad\text{ Signorini condition}\\ u_T = 0 \Rightarrow \|r_T\| \leq \mu |r_n| \quad\quad\text{ Sticking mode} \\ u_T \neq 0 \Rightarrow r_T = - \mu |r_n| \frac{u_T }{\|u_T\|} \quad\quad\text{ Sliding mode} \end{cases} \end{eqnarray}

This problem models any discretized frictional contact problem obtained from

* the time discretization of dynamic contact problems with event-capturing or event-tracking schemes,

* the time discretization of quasi-static contact problems,

* the modeling of static contact problems. In this last case, :math:`u` plays the role of the relative displacement at contact.

Implementation in numerics
==========================

Structure to define the problem: :cpp:class:`FrictionContactProblem`.

List of solvers: :cpp:enum:`FRICTION_SOLVER`

The generic drivers for friction-contact problems are:

* :cpp:func:`fc2d_driver` (ids containing FRICTION_2D)
* :cpp:func:`fc3d_driver` (ids containing FRICTION_3D)
* :cpp:func:`gfc3d_driver` (ids containing GLOBAL_FRICTION)
* :cpp:func:`rolling_friction_3d_driver` (ids containing ROLLING_FRICTION_3D, see :ref:`rfc_problem`)


For details on the global formulation and on rolling friction problems, see :ref:`gfc_problem` and :ref:`rfc_problem`.

.. _fc_error:

Error strategy
==============

To set the tolerance of the internal solver (when it makes sense), use one of the following functions:

:cpp:func:`fc3d_set_internalsolver_tolerance`, :cpp:func:`gfc3d_set_internalsolver_tolerance`, :cpp:func:`rolling_friction_3d_set_internalsolver_tolerance`

The computation of the tolerance depends on the value of iparam[SICONOS_FRICTION_3D_IPARAM_INTERNAL_ERROR_STRATEGY].

It can be:

* SICONOS_FRICTION_3D_INTERNAL_ERROR_STRATEGY_ADAPTIVE

  internal solver tolerance = error/dparam[SICONOS_FRICTION_3D_DPARAM_INTERNAL_ERROR_RATIO]

* SICONOS_FRICTION_3D_INTERNAL_ERROR_STRATEGY_ADAPTIVE_N_CONTACT

  internal solver tolerance = error/dparam[SICONOS_FRICTION_3D_DPARAM_INTERNAL_ERROR_RATIO] * number of contacts

* SICONOS_FRICTION_3D_INTERNAL_ERROR_STRATEGY_GIVEN_VALUE

  internal solver tolerance = value provided at the initialisation of the local solver.

Warning: iparam[SICONOS_FRICTION_3D_IPARAM_INTERNAL_ERROR_STRATEGY] and dparam[SICONOS_FRICTION_3D_DPARAM_INTERNAL_ERROR_RATIO] must be set properly for all the solvers that use an Xfc3d_set_internal_tolerance function.


.. _fc2d_solvers:

Available 2D friction solvers
=============================

Nonsmooth Gauss-Seidel (:cpp:enumerator:`SICONOS_FRICTION_2D_NSGS`)
"""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

Nonsmooth Gauss-Seidel solver.

**Driver:** :cpp:func:`fc2d_nsgs`

**Parameters:**

* iparam[SICONOS_IPARAM_MAX_ITER] = 1000
* iparam[SICONOS_IPARAM_NSGS_SHUFFLE] = 0
* iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] = SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT_WITH_FULL_FINAL;
* dparam[SICONOS_DPARAM_TOL] = 1e-4

Conjugate projected gradient (:cpp:enumerator:`SICONOS_FRICTION_2D_CPG`)
"""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

**Driver:** :cpp:func:`fc2d_cpg`

**Parameters:**

* iparam[SICONOS_IPARAM_MAX_ITER] = 1000
* dparam[SICONOS_DPARAM_TOL] = 1e-6

Lemke solver (:cpp:enumerator:`SICONOS_FRICTION_2D_LEMKE`)
""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

Converts the friction problem into an LCP and solves it with Lemke's solver.

**Driver:** :cpp:func:`fc2d_lexicolemke`

**Parameters:** same as :cpp:enumerator:`SICONOS_LCP_LEMKE`, see :ref:`lcp_solvers`.


Enumerative solver (:cpp:enumerator:`SICONOS_FRICTION_2D_ENUM`)
"""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

Converts the friction problem into an LCP and solves it with the enumerative solver.

**Driver:** :cpp:func:`fc2d_enum`

**Parameters:** same as :cpp:enumerator:`SICONOS_LCP_ENUM`, see :ref:`lcp_solvers`.

.. _fc3d_solvers:

Available 3D friction solvers
=============================

Nonsmooth Gauss-Seidel (:cpp:enumerator:`SICONOS_FRICTION_3D_NSGS`)
"""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""
**Driver:** :cpp:func:`fc3d_nsgs`

**Parameters:**


* iparam[SICONOS_IPARAM_MAX_ITER] = 1000: maximum number of iterations
* iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION]: error computation method,

  * SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_FULL: full error computation, including the velocity
  * SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT_WITH_FULL_FINAL (DEFAULT): light error computation with incremental values on the reaction, and a check of the absolute error at the end
  * SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT: light error computation only (velocity not computed)
  * SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_ADAPTIVE: the frequency of the full error evaluation is adapted.

* iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION_FREQUENCY] = 0: error computation frequency

* iparam[SICONOS_FRICTION_3D_IPARAM_INTERNAL_ERROR_STRATEGY] = SICONOS_FRICTION_3D_INTERNAL_ERROR_STRATEGY_GIVEN_VALUE

* iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE]: shuffle the contact indices in the loop

  * SICONOS_FRICTION_3D_NSGS_SHUFFLE_FALSE: no shuffle
  * SICONOS_FRICTION_3D_NSGS_SHUFFLE_TRUE: shuffle only at the beginning
  * SICONOS_FRICTION_3D_NSGS_SHUFFLE_TRUE_EACH_LOOP: shuffle at each iteration

* iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE_SEED] = 0: seed of the random generator used to shuffle the contacts

* iparam[SICONOS_FRICTION_3D_NSGS_FILTER_LOCAL_SOLUTION]: filter the local solution if the local error is greater than 1.0

  * SICONOS_FRICTION_3D_NSGS_FILTER_LOCAL_SOLUTION_FALSE (default): the filter is not applied
  * SICONOS_FRICTION_3D_NSGS_FILTER_LOCAL_SOLUTION_TRUE: the filter is applied

* iparam[SICONOS_FRICTION_3D_NSGS_RELAXATION]: use over-relaxation

  * SICONOS_FRICTION_3D_NSGS_RELAXATION_FALSE (default): relaxation is not used,
  * SICONOS_FRICTION_3D_NSGS_RELAXATION_TRUE: relaxation is used with parameter dparam[8],


* iparam[SICONOS_FRICTION_3D_NSGS_IPARAM_ACCELERATION]: acceleration of the sweeps, seen as a
  fixed-point map :math:`r \mapsto T(r)`. The full error is computed after each sweep (it
  replaces the error evaluation above) and the best iterate is returned. The freezing of
  contacts (iparam[SICONOS_FRICTION_3D_NSGS_FREEZING_CONTACT]) is ignored.

  * SICONOS_FRICTION_3D_NSGS_ACCELERATION_AUTO (default): Nesterov on rigid bodies, none
    otherwise. FC3D_NSGS: Nesterov. GFC3D_NSGS and GFC3D_NSGS_WR: Nesterov when :math:`M` is
    the mass matrix of rigid bodies (block diagonal, blocks of at most 12 dofs), none otherwise
    (finite elements, where it solved fewer problems at 1e-8)
  * SICONOS_FRICTION_3D_NSGS_ACCELERATION_NONE: plain sweeps (the default before 2026-12-20)
  * SICONOS_FRICTION_3D_NSGS_ACCELERATION_NESTEROV: extrapolation
    :math:`r = T(r) + \beta_k (T(r) - T(r_{prev}))` with the Nesterov sequence, restarted
    (:math:`\beta = 0`) when the error increases, with a safeguard: plain sweeps when, over the last
    iparam[SICONOS_FRICTION_3D_NSGS_IPARAM_ACCELERATION_WINDOW] = 200 sweeps, more than a third
    restarted and the best error did not decrease by 1 %, as many plain sweeps, then back to
    the extrapolation (0: no safeguard)
  * SICONOS_FRICTION_3D_NSGS_ACCELERATION_ANDERSON: Anderson acceleration (type II) over
    the last iparam[SICONOS_FRICTION_3D_NSGS_IPARAM_ANDERSON_MEMORY] = 5 sweeps, projected on
    the cones; the candidate is kept only if its error is lower than that of :math:`T(r)`

* dparam[SICONOS_DPARAM_TOL] = 1e-4: user tolerance on the loop
* dparam[SICONOS_FRICTION_3D_DPARAM_INTERNAL_ERROR_RATIO] = 10.0
* dparam[SICONOS_FRICTION_3D_NSGS_RELAXATION_VALUE]: the relaxation parameter omega

Output:

* iparam[SICONOS_IPARAM_ITER_DONE]: number of iterations performed
* dparam[SICONOS_DPARAM_RESIDU]: error reached
* iparam[SICONOS_FRICTION_3D_NSGS_IPARAM_ACCELERATION_COUNT]: restarts (Nesterov) or rejected
  candidates (Anderson)
* iparam[SICONOS_FRICTION_3D_NSGS_IPARAM_ACCELERATION_FALLBACK]: number of switches to plain
  sweeps (Nesterov safeguard)

Default internal solver: :cpp:enumerator:`SICONOS_FRICTION_3D_ONECONTACT_NSN_GP`.



Nonsmooth Gauss-Seidel, velocity version (:cpp:enumerator:`SICONOS_FRICTION_3D_NSGSV`)
""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

**Driver:** :cpp:func:`fc3d_nsgs_velocity`

**Parameters:**


* iparam[SICONOS_IPARAM_MAX_ITER] = 1000: maximum number of iterations
* dparam[SICONOS_DPARAM_TOL] = 1e-4: user tolerance
* iparam[7]: number of iterations performed
* dparam[SICONOS_DPARAM_RESIDU]: error reached

Default internal solver: :cpp:enumerator:`SICONOS_FRICTION_3D_ONECONTACT_NSN`.


Proximal point solver (:cpp:enumerator:`SICONOS_FRICTION_3D_PROX`)
""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

**Driver:** :cpp:func:`fc3d_proximal`

**Parameters:**

* iparam[SICONOS_IPARAM_MAX_ITER] = 100: maximum number of iterations
* iparam[SICONOS_FRICTION_3D_PROXIMAL_IPARAM_STRATEGY]

  * SICONOS_FRICTION_3D_PROXIMAL_REGULARIZATION
  * SICONOS_FRICTION_3D_PROXIMAL_PROX (default)

* iparam[SICONOS_FRICTION_3D_IPARAM_INTERNAL_ERROR_STRATEGY] = SICONOS_FRICTION_3D_INTERNAL_ERROR_STRATEGY_GIVEN_VALUE
* dparam[SICONOS_FRICTION_3D_DPARAM_INTERNAL_ERROR_RATIO] = 10.0

* dparam[SICONOS_DPARAM_TOL] = 1e-4: user tolerance on the loop
* dparam[SICONOS_FRICTION_3D_PROXIMAL_DPARAM_ALPHA] = 1e4
* dparam[SICONOS_FRICTION_3D_PROXIMAL_DPARAM_SIGMA] = 5.
* dparam[SICONOS_FRICTION_3D_PROXIMAL_DPARAM_NU] = 1.

Output:

iparam[SICONOS_FRICTION_3D_PROXIMAL_IPARAM_CUMULATIVE_ITER_DONE]

Default internal solver: :cpp:enumerator:`SICONOS_FRICTION_3D_NSN_AC`.

Fixed-point (Tresca) (:cpp:enumerator:`SICONOS_FRICTION_3D_TFP`)
""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

Fixed-point solver for the 3D friction-contact problem, based on the Tresca
problem with a fixed friction threshold.

**Driver:** :cpp:func:`fc3d_TrescaFixedPoint`

**Parameters:**


* iparam[SICONOS_IPARAM_MAX_ITER] = 1000
* iparam[SICONOS_FRICTION_3D_IPARAM_INTERNAL_ERROR_STRATEGY] =  SICONOS_FRICTION_3D_INTERNAL_ERROR_STRATEGY_ADAPTIVE;
* dparam[SICONOS_DPARAM_TOL] = 1e-4
* dparam[SICONOS_FRICTION_3D_DPARAM_INTERNAL_ERROR_RATIO] =10.0;


Default internal solver: :cpp:enumerator:`SICONOS_FRICTION_3D_NSGS` with
:cpp:enumerator:`SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnCylinderWithLocalIteration`
as internal solver.

Nonsmooth Newton, Alart-Curnier (:cpp:enumerator:`SICONOS_FRICTION_3D_NSN_AC`)
""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

**Driver:** :cpp:func:`fc3d_nonsmooth_Newton_AlartCurnier`

**Parameters:**

* iparam[SICONOS_IPARAM_MAX_ITER] = 200;

* iparam[SICONOS_FRICTION_3D_NSN_FORMULATION]

  * SICONOS_FRICTION_3D_NSN_FORMULATION_ALARTCURNIER_STD
  * SICONOS_FRICTION_3D_NSN_FORMULATION_JEANMOREAU_STD
  * SICONOS_FRICTION_3D_NSN_FORMULATION_ALARTCURNIER_GENERATED, (default)
  * SICONOS_FRICTION_3D_NSN_FORMULATION_JEANMOREAU_GENERATED
  * SICONOS_FRICTION_3D_NSN_FORMULATION_NULL

* iparam[SICONOS_FRICTION_3D_NSN_HYBRID_STRATEGY]

  * SICONOS_FRICTION_3D_NSN_HYBRID_STRATEGY_NO (default)
  * SICONOS_FRICTION_3D_NSN_HYBRID_STRATEGY_PLI_NSN_LOOP: PLI-NSN loop strategy
  * SICONOS_FRICTION_3D_NSN_HYBRID_STRATEGY_NSN_AND_PLI_NSN_LOOP: NSN, then PLI-NSN loop strategy for the hybrid solver
  * SICONOS_FRICTION_3D_NSN_HYBRID_STRATEGY_VI_EG_NSN: VI_EG preconditioning of NSN

* iparam[3] = 100000; /* nzmax*/
* iparam[5] = 1;

* iparam[SICONOS_FRICTION_3D_NSN_RHO_STRATEGY]

  * SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_CONSTANT: constant value of rho (dparam[SICONOS_FRICTION_3D_NSN_RHO])
  * SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_SPECTRAL_NORM
  * SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_SPLIT_SPECTRAL_NORM_COND
  * SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_SPLIT_SPECTRAL_NORM
  * SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_ADAPTIVE

* iparam[SICONOS_FRICTION_3D_NSN_MPI_COM] = -1: MPI communicator (Fortran)

* iparam[SICONOS_FRICTION_3D_NSN_LINEAR_SOLVER]: sparse linear solver used at each Newton
  iteration when W is sparse (a dense W is solved by LAPACK)

  * SICONOS_FRICTION_3D_NSN_USE_CSLUSOL (default, also when numerics is built with MUMPS)
  * SICONOS_FRICTION_3D_NSN_USE_MUMPS

* iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION_FREQUENCY] = 1; (must be > 0 !)

* iparam[SICONOS_FRICTION_3D_NSN_LINESEARCH]

  * SICONOS_FRICTION_3D_NSN_LINESEARCH_GOLDSTEINPRICE (default)
  * SICONOS_FRICTION_3D_NSN_LINESEARCH_ARMIJO
  * SICONOS_FRICTION_3D_NSN_LINESEARCH_NO

* iparam[SICONOS_FRICTION_3D_NSN_LINESEARCH_MAX_ITER] = 100: maximum number of iterations allowed for the line search.

* dparam[SICONOS_DPARAM_TOL] = 1e-6
* dparam[SICONOS_FRICTION_3D_NSN_RHO] = 1


Nonsmooth Newton, Alart-Curnier (test) (:cpp:enumerator:`SICONOS_FRICTION_3D_NSN_AC_NEW`)
""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

**Driver:** :cpp:func:`fc3d_nonsmooth_Newton_AlartCurnier_reformulated`

* iparam[SICONOS_FRICTION_3D_NSN_FORMULATION]

  * SICONOS_FRICTION_3D_NSN_FORMULATION_ALARTCURNIER_STD (default)
  * SICONOS_FRICTION_3D_NSN_FORMULATION_JEANMOREAU_STD
  * SICONOS_FRICTION_3D_NSN_FORMULATION_ALARTCURNIER_GENERATED,
  * SICONOS_FRICTION_3D_NSN_FORMULATION_JEANMOREAU_GENERATED
  * SICONOS_FRICTION_3D_NSN_FORMULATION_NULL

* iparam[SICONOS_IPARAM_LSA_SEARCH_CRITERION] = SICONOS_LSA_GOLDSTEIN;
* iparam[SICONOS_FRICTION_3D_NSN_HYBRID_STRATEGY]
* iparam[SICONOS_IPARAM_MAX_ITER] = 200;
* dparam[SICONOS_DPARAM_TOL] = 1e-6;

* iparam[SICONOS_IPARAM_LSA_NONMONOTONE_LS] = 0;
* iparam[SICONOS_IPARAM_LSA_NONMONOTONE_LS_M] = 0;
* dparam[SICONOS_DPARAM_LSA_ALPHA_MIN] = 1e-16;
* iparam[SICONOS_IPARAM_STOPPING_CRITERION] = SICONOS_STOPPING_CRITERION_RESIDU;


Fixed-Point (De Saxce formulation) (:cpp:enumerator:`SICONOS_FRICTION_3D_DSFP`)
"""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

**Driver:** :cpp:func:`fc3d_DeSaxceFixedPoint`

**Parameters:**

* iparam[SICONOS_IPARAM_MAX_ITER] = 1000;
* dparam[SICONOS_DPARAM_TOL] = 1e-4;
* dparam[SICONOS_FRICTION_3D_NSN_RHO] = 1.;


Fixed-Point projection (VI reformulation) (:cpp:enumerator:`SICONOS_FRICTION_3D_VI_FPP`)
""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

**Driver:** :cpp:func:`fc3d_VI_FixedPointProjection`

**Parameters:** same as :cpp:enumerator:`SICONOS_VI_FPP`, see :ref:`vi_solvers`.

Fixed-Point projection on cylinder (VI reformulation) (:cpp:enumerator:`SICONOS_FRICTION_3D_VI_FPP_Cylinder`)
"""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

**Driver:** :cpp:func:`fc3d_VI_FixedPointProjection_Cylinder`

**Parameters:** same as :cpp:enumerator:`SICONOS_VI_FPP`, see :ref:`vi_solvers`.

Extra Gradient (VI reformulation) (:cpp:enumerator:`SICONOS_FRICTION_3D_VI_EG`)
"""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

**Driver:** :cpp:func:`fc3d_VI_ExtraGradient`

**Parameters:** same as :cpp:enumerator:`SICONOS_VI_EG`, see :ref:`vi_solvers`.


Hyperplane Projection (:cpp:enumerator:`SICONOS_FRICTION_3D_HP`)
""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

**Driver:** :cpp:func:`fc3d_HyperplaneProjection`

**Parameters:**

* iparam[SICONOS_IPARAM_MAX_ITER] = 1000;
* iparam[SICONOS_FRICTION_3D_NSN_LINESEARCH_MAX_ITER] = 50.;

* dparam[SICONOS_DPARAM_TOL] = 1e-3;
* dparam[SICONOS_FRICTION_3D_PROXIMAL_DPARAM_SIGMA] = 0.99

Fixed-Point projection (:cpp:enumerator:`SICONOS_FRICTION_3D_FPP`)
"""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

**Driver:** :cpp:func:`fc3d_fixedPointProjection`

**Parameters:**

* iparam[SICONOS_IPARAM_MAX_ITER] = 1000;
* dparam[SICONOS_DPARAM_TOL] = 1e-4;
* dparam[SICONOS_FRICTION_3D_NSN_RHO] = 1.;


Extra Gradient (:cpp:enumerator:`SICONOS_FRICTION_3D_EG`)
"""""""""""""""""""""""""""""""""""""""""""""""""""""""""

**Driver:** :cpp:func:`fc3d_ExtraGradient`

**Parameters:**

* iparam[SICONOS_IPARAM_MAX_ITER] = 1000;
* dparam[SICONOS_DPARAM_TOL] = 1e-4;
* dparam[SICONOS_FRICTION_3D_NSN_RHO] = -1.;


Nonsmooth Newton (Fischer-Burmeister formulation) (:cpp:enumerator:`SICONOS_FRICTION_3D_NSN_FB`)
""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

**Driver:** :cpp:func:`fc3d_nonsmooth_Newton_FischerBurmeister`

**Parameters:**

* iparam[SICONOS_IPARAM_MAX_ITER] = 200;

* iparam[SICONOS_FRICTION_3D_NSN_FORMULATION]

  * SICONOS_FRICTION_3D_NSN_FORMULATION_ALARTCURNIER_STD (default)
  * SICONOS_FRICTION_3D_NSN_FORMULATION_JEANMOREAU_STD
  * SICONOS_FRICTION_3D_NSN_FORMULATION_ALARTCURNIER_GENERATED,
  * SICONOS_FRICTION_3D_NSN_FORMULATION_JEANMOREAU_GENERATED
  * SICONOS_FRICTION_3D_NSN_FORMULATION_NULL

* iparam[SICONOS_FRICTION_3D_NSN_LINESEARCH]

  * SICONOS_FRICTION_3D_NSN_LINESEARCH_GOLDSTEINPRICE (default)
  * SICONOS_FRICTION_3D_NSN_LINESEARCH_ARMIJO
  * SICONOS_FRICTION_3D_NSN_LINESEARCH_NO

* iparam[SICONOS_FRICTION_3D_NSN_LINESEARCH_MAX_ITER] = 100;

* iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION_FREQUENCY] = 1; (must be > 0 !)

* dparam[SICONOS_DPARAM_TOL] = 1e-6;
* dparam[SICONOS_FRICTION_3D_NSN_RHO] = 1.;


PATH (via GAMS) + AVI reformulation (:cpp:enumerator:`SICONOS_FRICTION_3D_GAMS_PATH`)
"""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

Solver using PATH (via GAMS) for the 3D friction-contact problem, based on an AVI reformulation.

**Driver:** :cpp:func:`fc3d_AVI_gams_path`

**Parameters:**

* iparam[SICONOS_IPARAM_MAX_ITER] = 1000;
* dparam[SICONOS_DPARAM_TOL] = 1e-6;

Output:

* dparam[TOTAL_TIME_USED]
* iparam[TOTAL_ITER]
* iparam[LAST_MODEL_STATUS]
* iparam[LAST_SOLVE_STATUS]

PATHVI (via GAMS) + AVI reformulation (:cpp:enumerator:`SICONOS_FRICTION_3D_GAMS_PATHVI`)
"""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

Solver using PATHVI (via GAMS) for the 3D friction-contact problem, based on an AVI reformulation.

**Driver:** :cpp:func:`fc3d_AVI_gams_pathvi`

**Parameters:**

* iparam[SICONOS_IPARAM_MAX_ITER] = 1000;
* dparam[SICONOS_DPARAM_TOL] = 1e-6;

Output:

* dparam[TOTAL_TIME_USED]
* iparam[TOTAL_ITER]
* iparam[LAST_MODEL_STATUS]
* iparam[LAST_SOLVE_STATUS]

ACLM Fixed-Point (:cpp:enumerator:`SICONOS_FRICTION_3D_ACLMFP`)
""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

**Driver:** :cpp:func:`fc3d_ACLMFixedPoint`

**Parameters:**

* iparam[SICONOS_IPARAM_MAX_ITER] = 1000;
* iparam[SICONOS_FRICTION_3D_IPARAM_INTERNAL_ERROR_STRATEGY] = SICONOS_FRICTION_3D_INTERNAL_ERROR_STRATEGY_GIVEN_VALUE
* dparam[SICONOS_DPARAM_TOL] = 1e-4;
* dparam[SICONOS_FRICTION_3D_DPARAM_INTERNAL_ERROR_RATIO] = 10.0

Internal solver: :cpp:enumerator:`SICONOS_SOCLCP_NSGS`, see :ref:`soclcp_solvers`.

Nonsmooth Gauss-Seidel (:cpp:enumerator:`SICONOS_FRICTION_3D_SOCLCP`)
"""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

**Driver:** :cpp:func:`fc3d_SOCLCP`

**Parameters:** same as :cpp:enumerator:`SICONOS_SOCLCP_NSGS`, see :ref:`soclcp_solvers`.


PATH (via GAMS) + LCP reformulation (:cpp:enumerator:`SICONOS_FRICTION_3D_GAMS_LCP_PATH`)
"""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

Solver using PATH (via GAMS) for the 3D friction-contact problem, based on an LCP reformulation.

**Driver:** :cpp:func:`fc3d_lcp_gams_path`

**Parameters:**

* iparam[SICONOS_IPARAM_MAX_ITER] = 10000;
* dparam[SICONOS_DPARAM_TOL] = 1e-9;

PATHVI (via GAMS) + LCP reformulation (:cpp:enumerator:`SICONOS_FRICTION_3D_GAMS_LCP_PATHVI`)
"""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

Solver using PATHVI (via GAMS) for the 3D friction-contact problem, based on an LCP reformulation.

**Driver:** :cpp:func:`fc3d_lcp_gams_pathvi`

**Parameters:**

* iparam[SICONOS_IPARAM_MAX_ITER] = 10000;
* dparam[SICONOS_DPARAM_TOL] = 1e-9;

Nonsmooth Newton, Natural Map (:cpp:enumerator:`SICONOS_FRICTION_3D_NSN_NM`)
""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

Nonsmooth Newton solver based on the natural map function for
the local (reduced) frictional contact problem in dense form.

**Driver:** :cpp:func:`fc3d_nonsmooth_Newton_NaturalMap`

**Parameters:**

* iparam[SICONOS_IPARAM_MAX_ITER] = 200;

* iparam[SICONOS_FRICTION_3D_NSN_FORMULATION]

  * SICONOS_FRICTION_3D_NSN_FORMULATION_ALARTCURNIER_STD (default)
  * SICONOS_FRICTION_3D_NSN_FORMULATION_JEANMOREAU_STD
  * SICONOS_FRICTION_3D_NSN_FORMULATION_ALARTCURNIER_GENERATED,
  * SICONOS_FRICTION_3D_NSN_FORMULATION_JEANMOREAU_GENERATED
  * SICONOS_FRICTION_3D_NSN_FORMULATION_NULL

* iparam[SICONOS_FRICTION_3D_NSN_LINESEARCH]

  * SICONOS_FRICTION_3D_NSN_LINESEARCH_GOLDSTEINPRICE (default)
  * SICONOS_FRICTION_3D_NSN_LINESEARCH_ARMIJO
  * SICONOS_FRICTION_3D_NSN_LINESEARCH_NO

* iparam[SICONOS_FRICTION_3D_NSN_LINESEARCH_MAX_ITER] = 100;
* iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION_FREQUENCY] = 1;

* dparam[SICONOS_DPARAM_TOL] = 1e-3;
* dparam[SICONOS_FRICTION_3D_NSN_RHO] = 1.;


Fixed point, Panagiotopoulos (:cpp:enumerator:`SICONOS_FRICTION_3D_PFP`)
""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

Fixed-point solver for the 3D friction-contact problem, based on the Panagiotopoulos
method, which alternates between the normal problem and the tangential one.

**Driver:** :cpp:func:`fc3d_Panagiotopoulos_FixedPoint`

**Parameters:**

* iparam[SICONOS_IPARAM_MAX_ITER] = 1000;
* iparam[SICONOS_FRICTION_3D_IPARAM_INTERNAL_ERROR_STRATEGY] =  SICONOS_FRICTION_3D_INTERNAL_ERROR_STRATEGY_ADAPTIVE;

* dparam[SICONOS_DPARAM_TOL] = 1e-4;
* dparam[SICONOS_FRICTION_3D_DPARAM_INTERNAL_ERROR_RATIO] =10.0;

Two internal solvers: :cpp:enumerator:`SICONOS_LCP_PGS` and :cpp:enumerator:`SICONOS_CONVEXQP_VI_FPP`.

ADMM (:cpp:enumerator:`SICONOS_FRICTION_3D_ADMM`)
"""""""""""""""""""""""""""""""""""""""""""""""""

Solver based on the `ADMM method <https://stanford.edu/~boyd/admm.html>`_.

**Driver:** :cpp:func:`fc3d_admm`

**Parameters:**

* iparam[SICONOS_IPARAM_MAX_ITER] = 20000;

* iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_SYMMETRY]

  * SICONOS_FRICTION_3D_ADMM_FORCED_SYMMETRY (default)
  * SICONOS_FRICTION_3D_ADMM_FORCED_ASYMMETRY
  * SICONOS_FRICTION_3D_ADMM_CHECK_SYMMETRY

* iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_ACCELERATION]

  * SICONOS_FRICTION_3D_ADMM_ACCELERATION
  * SICONOS_FRICTION_3D_ADMM_ACCELERATION_AND_RESTART (default)
  * SICONOS_FRICTION_3D_ADMM_NO_ACCELERATION

* iparam[SICONOS_FRICTION_3D_IPARAM_SPARSE_STORAGE]

  * SICONOS_FRICTION_3D_FORCED_SPARSE_STORAGE
  * SICONOS_FRICTION_3D_KEEP_STORAGE (default)

* dparam[SICONOS_FRICTION_3D_ADMM_INITIAL_RHO] =

  * SICONOS_FRICTION_3D_ADMM_INITIAL_RHO_GIVEN (default)
  * SICONOS_FRICTION_3D_ADMM_INITIAL_RHO_NORM_INF
  * SICONOS_FRICTION_3D_ADMM_INITIAL_RHO_EIGENVALUES

* iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_RHO_STRATEGY]

  * SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY_RESIDUAL_BALANCING (default)
  * SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY_SCALED_RESIDUAL_BALANCING
  * SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY_CONSTANT

* iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_GET_PROBLEM_INFO]

  * SICONOS_FRICTION_3D_ADMM_GET_PROBLEM_INFO_NO (default)
  * SICONOS_FRICTION_3D_ADMM_GET_PROBLEM_INFO_YES

* iparam[SICONOS_FRICTION_3D_IPARAM_RESCALING]

  * SICONOS_FRICTION_3D_RESCALING_NO (default)
  * SICONOS_FRICTION_3D_RESCALING_SCALAR,
  * SICONOS_FRICTION_3D_RESCALING_BALANCING_M,
  * SICONOS_FRICTION_3D_RESCALING_BALANCING_MH

* dparam[SICONOS_DPARAM_TOL] = 1e-6;
* dparam[SICONOS_FRICTION_3D_ADMM_RHO] = 1.
* dparam[SICONOS_FRICTION_3D_ADMM_RESTART_ETA] = 0.999;
* dparam[SICONOS_FRICTION_3D_ADMM_BALANCING_RESIDUAL_TAU] = 2.
* dparam[SICONOS_FRICTION_3D_ADMM_BALANCING_RESIDUAL_PHI] = 2.;

APGD (:cpp:enumerator:`SICONOS_FRICTION_3D_APGD`)
"""""""""""""""""""""""""""""""""""""""""""""""""

Accelerated projected gradient descent (Nesterov momentum, backtracking on the Lipschitz
estimate, adaptive restart) of Mazhar, Heyn, Negrut and Tasora (ACM Trans. Graph. 34(3), 2015),
on the quadratic :math:`\frac12 r^\top W r + c^\top r` over the friction cones. It needs only
products with :math:`W` (about 1.15 per iteration). It stops on the error of
:cpp:func:`fc3d_compute_error` and returns the best iterate.

**Driver:** :cpp:func:`fc3d_apgd`

**Parameters:**

* iparam[SICONOS_IPARAM_MAX_ITER] = 20000;
* iparam[SICONOS_FRICTION_3D_APGD_IPARAM_VARIANT]: the linear term :math:`c`

  * SICONOS_FRICTION_3D_APGD_DE_SAXCE (default): :math:`c = q + s\,e_N`,
    :math:`s = \mu\|(W y + q)_T\|` recomputed at each iteration (De Saxcé velocity: solves
    the Coulomb problem, no convergence proof)
  * SICONOS_FRICTION_3D_APGD_DE_SAXCE_OUTER: fixed point on :math:`s`, each convex problem
    solved by APGD with a warm start
  * SICONOS_FRICTION_3D_APGD_CONVEX: :math:`c = q`, the convex relaxation of Anitescu and
    Tasora (cone complementarity problem); not a Coulomb solution when contacts slide

* iparam[SICONOS_FRICTION_3D_APGD_IPARAM_RESTART] = 1 (adaptive restart);
* iparam[SICONOS_FRICTION_3D_APGD_IPARAM_MAX_OUTER] = 200 (outer variant);
* dparam[SICONOS_DPARAM_TOL] = 1e-6;
* dparam[SICONOS_FRICTION_3D_APGD_DPARAM_L_SHRINK] = 0.9 (L multiplied after each iteration);
* dparam[SICONOS_FRICTION_3D_APGD_DPARAM_L0] = 0 (estimated from one product).

Outputs: iparam[SICONOS_FRICTION_3D_APGD_IPARAM_PRODUCTS_DONE] (products with :math:`W`),
iparam[SICONOS_FRICTION_3D_APGD_IPARAM_OUTER_DONE] (outer variant).


"One contact" solvers
^^^^^^^^^^^^^^^^^^^^^

Newton (:cpp:enumerator:`SICONOS_FRICTION_3D_ONECONTACT_NSN`, ...)
""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

**Driver:** :cpp:func:`fc3d_onecontact_nonsmooth_Newton_solvers_solve`

which switches to one of the local drivers below:

.. csv-table:: One-contact Newton solvers
   :header: "Solver id", "Driver"
   :widths: 15, 30

   ":cpp:enumerator:`SICONOS_FRICTION_3D_ONECONTACT_NSN`",":cpp:func:`fc3d_onecontact_nonsmooth_Newton_solvers_solve_direct`"
   ":cpp:enumerator:`SICONOS_FRICTION_3D_ONECONTACT_NSN_GP`",":cpp:func:`fc3d_onecontact_nonsmooth_Newton_solvers_solve_damped`"
   ":cpp:enumerator:`SICONOS_FRICTION_3D_ONECONTACT_NSN_GP_HYBRID`",":cpp:func:`fc3d_onecontact_nonsmooth_Newton_solvers_solve_hybrid`"

**Parameters:**

* iparam[SICONOS_IPARAM_MAX_ITER] = 100
* iparam[SICONOS_FRICTION_3D_CURRENT_CONTACT_NUMBER]

* iparam[SICONOS_FRICTION_3D_NSN_FORMULATION]

  * SICONOS_FRICTION_3D_NSN_FORMULATION_ALARTCURNIER_STD (default)
  * SICONOS_FRICTION_3D_NSN_FORMULATION_JEANMOREAU_STD
  * SICONOS_FRICTION_3D_NSN_FORMULATION_ALARTCURNIER_GENERATED,
  * SICONOS_FRICTION_3D_NSN_FORMULATION_JEANMOREAU_GENERATED
  * SICONOS_FRICTION_3D_NSN_FORMULATION_NULL

* iparam[SICONOS_FRICTION_3D_NSN_RHO_STRATEGY]

  * SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_CONSTANT: constant value of rho (dparam[SICONOS_FRICTION_3D_NSN_RHO])
  * SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_SPECTRAL_NORM
  * SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_SPLIT_SPECTRAL_NORM_COND (default for NSN)
  * SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_SPLIT_SPECTRAL_NORM (default for NSN_GP and NSN_GP_HYBRID)
  * SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_ADAPTIVE

* iparam[SICONOS_FRICTION_3D_NSN_LINESEARCH]

  * SICONOS_FRICTION_3D_NSN_LINESEARCH_GOLDSTEINPRICE (default for NSN_GP and NSN_GP_HYBRID)
  * SICONOS_FRICTION_3D_NSN_LINESEARCH_ARMIJO
  * SICONOS_FRICTION_3D_NSN_LINESEARCH_NO (default for NSN)

* iparam[SICONOS_FRICTION_3D_NSN_LINESEARCH_MAX_ITER] = 10;

* iparam[SICONOS_FRICTION_3D_NSN_HYBRID_STRATEGY]

  * SICONOS_FRICTION_3D_NSN_HYBRID_STRATEGY_NO
  * SICONOS_FRICTION_3D_NSN_HYBRID_STRATEGY_PLI_NSN_LOOP (default for NSN)
  * SICONOS_FRICTION_3D_NSN_HYBRID_STRATEGY_NSN_AND_PLI_NSN_LOOP (default for NSN_GP and NSN_GP_HYBRID)
  * SICONOS_FRICTION_3D_NSN_HYBRID_STRATEGY_VI_EG_NSN

* iparam[SICONOS_FRICTION_3D_NSN_HYBRID_MAX_LOOP] = 1;
* iparam[SICONOS_FRICTION_3D_NSN_HYBRID_MAX_ITER] = 10 (for NSN), 100 (for NSN_GP and NSN_GP_HYBRID);


* dparam[SICONOS_DPARAM_TOL] =1e-14;
* dparam[SICONOS_FRICTION_3D_NSN_RHO] =1.0;


Projection on cone or cylinder (:cpp:enumerator:`SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnCone`, ...)
"""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

.. csv-table:: Projection on cone solvers
   :header: "Solver id", "Driver"
   :widths: 15, 30

   ":cpp:enumerator:`SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnCone`",":cpp:func:`fc3d_projectionOnCone_solve`"
   ":cpp:enumerator:`SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnConeWithRegularization`",":cpp:func:`fc3d_projectionOnCone_solve`"
   ":cpp:enumerator:`SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnConeWithLocalIteration`",":cpp:func:`fc3d_projectionOnConeWithLocalIteration_solve`"
   ":cpp:enumerator:`SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnConeWithDiagonalization`",":cpp:func:`fc3d_projectionWithDiagonalization_solve`"
   ":cpp:enumerator:`SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnCone_velocity`",":cpp:func:`fc3d_projectionOnCone_velocity_solve`"
   ":cpp:enumerator:`SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnCylinder`",":cpp:func:`fc3d_projectionOnCylinder_solve`"
   ":cpp:enumerator:`SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnProjectionOnCylinderWithLocalIteration`",":cpp:func:`fc3d_projectionOnCylinderWithLocalIteration_solve`"

**Parameters:**

* iparam[SICONOS_IPARAM_MAX_ITER] = 1000
* iparam[SICONOS_FRICTION_3D_CURRENT_CONTACT_NUMBER]
* dparam[SICONOS_DPARAM_TOL] =1e-14
* dparam[SICONOS_FRICTION_3D_NSN_RHO] = 1.: used only in the 'with regularization' case


NCP Fixed Point solver (:cpp:enumerator:`SICONOS_FRICTION_3D_NCPGlockerFBFixedPoint`, ...)
""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""


.. csv-table:: NCP Fixed-point solvers
   :header: "Solver id", "Driver", "Update"
   :widths: 15, 30, 30

   ":cpp:enumerator:`SICONOS_FRICTION_3D_NCPGlockerFBFixedPoint`",":cpp:func:`fc3d_FixedP_solve`",                                ":cpp:func:`NCPGlocker_update`"
   ":cpp:enumerator:`SICONOS_FRICTION_3D_NCPGlockerFBNewton`",    ":cpp:func:`fc3d_onecontact_nonsmooth_Newton_solvers_solve`",   ":cpp:func:`NCPGlocker_update`"
   ":cpp:enumerator:`SICONOS_FRICTION_3D_NCPGlockerFBPATH`",      ":cpp:func:`fc3d_Path_solve`",                                  ":cpp:func:`NCPGlocker_update`"

**Parameters:**

* iparam[SICONOS_IPARAM_MAX_ITER] = 100
* dparam[SICONOS_DPARAM_TOL] =1e-4


Quartic (:cpp:enumerator:`SICONOS_FRICTION_3D_ONECONTACT_QUARTIC`, ...)
"""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

ids: :cpp:enumerator:`SICONOS_FRICTION_3D_ONECONTACT_QUARTIC`, :cpp:enumerator:`SICONOS_FRICTION_3D_ONECONTACT_QUARTIC_NU`

**Driver:** :cpp:func:`fc3d_unitary_enumerative`

**Parameters:**

* dparam[SICONOS_DPARAM_TOL] =1e-12





As Convex QP (:cpp:enumerator:`SICONOS_FRICTION_3D_CONVEXQP_PG_CYLINDER`)
""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

Reformulates the problem as a convex QP and solves it with :cpp:enumerator:`SICONOS_CONVEXQP_PG`.


**Driver:** :cpp:func:`fc3d_ConvexQP_ProjectedGradient_Cylinder`

**Parameters:** same as :cpp:enumerator:`SICONOS_CONVEXQP_PG`, see :ref:`convex_qp_solvers`.
