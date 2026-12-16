.. SPDX-FileCopyrightText: INRIA
..
.. SPDX-License-Identifier: Apache-2.0

.. index::
   single: Generic mechanical problems

.. contents::

.. _gmp:

Generic mechanical problems
***************************

A complete problem with bilateral (equality) constraints, complementarity, impact and friction.

Problem statement
=================

Implementation in numerics
==========================

Structure to define the problem: :cpp:class:`GenericMechanicalProblem`.

List of solvers: :cpp:enum:`GENERIC_MECHANICAL_SOLVER`

The generic driver for generic mechanical problems is :cpp:func:`gmp_driver`.

.. _gmp_error:

Error strategy
==============

Use :cpp:func:`gmp_compute_error`: the scaled natural-map error of the whole problem on the
product of the sets of its blocks (free set for the equalities, orthant for the LCP, box for
the relay, second-order cone for the friction contacts), see :ref:`fc_error`.

Unlike the other problems, whose default scope is the whole vector, the error is computed per
block (per contact, per joint component) by default: the large reactions of the joints would
otherwise set the scale of every component. It is relative to the reactions of each step, so
at an impact the joint drift allowed by a given tolerance grows with the impulse.

Per block, a block at rest whose reaction and velocity are both at round-off level (a free joint
direction, for instance) is measured against the safeguard :math:`\delta \max_j s_j`
(:math:`\delta = 10^{-8}`): its error stays at about :math:`10^{-8}` to :math:`10^{-7}`, whatever
the number of sweeps. Tolerances below about :math:`10^{-6}` may not be reachable; with a tolerance
of :math:`10^{-10}`, a joint example stopped at the iteration limit at almost every step.


.. _gmp_solvers:

GMP solvers
===========

Nonsmooth Gauss-Seidel (:cpp:enumerator:`SICONOS_GENERIC_MECHANICAL_NSGS`)
""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

Gauss-Seidel over the blocks of the problem, each block solved by its own local solver.

**Driver:** :cpp:func:`gmp_driver`

**Parameters** (:cpp:func:`gmp_set_default`):

* iparam[SICONOS_IPARAM_MAX_ITER] = 1000
* dparam[SICONOS_DPARAM_TOL] = 1e-6 (1e-4 before 2026-12-12: at that tolerance the impacts of
  a jointed chain bouncing on the floor let the joints drift enough to change the trajectory)
* iparam[SICONOS_GENERIC_MECHANICAL_IPARAM_WITH_RELAXATION] = 0,
  dparam[SICONOS_DPARAM_GMP_RELAXATION_COEFF] = 1
* iparam[NATURAL_MAP_ERROR_IPARAM_SCOPE] = NATURAL_MAP_ERROR_SCOPE_PER_BLOCK

Internal solvers:

* internalSolvers[0] = :cpp:enumerator:`SICONOS_LCP_LEMKE`
* internalSolvers[1] = :cpp:enumerator:`SICONOS_FRICTION_3D_ONECONTACT_NSN_GP`
* internalSolvers[2] = :cpp:enumerator:`SICONOS_RELAY_LEMKE`
* internalSolvers[3] = :cpp:enumerator:`SICONOS_FRICTION_2D_NSGS`
