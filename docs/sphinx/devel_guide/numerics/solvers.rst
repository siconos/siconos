.. SPDX-FileCopyrightText: INRIA
..
.. SPDX-License-Identifier: Apache-2.0

.. _numerics_solvers:

###############################
Adding a new solver in numerics
###############################

* A solver must be associated with a problem formulation.

* Write the corresponding documentation in
  docs/sphinx/users_guide/problems_and_solvers/<formulation>.rst: describe the solver and all its
  parameters, with their default values.

* Choose an id and complete the corresponding enum:

  * the id must be SICONOS_<formulation>_<solver_name> (all upper-case), e.g. SICONOS_LCP_ENUM;

  * append it to the solver enum of the formulation, in <formulation>_cst.h or
    <formulation>_options.h (e.g. ``LCP_SOLVER`` in LCP_cst.h, ``FRICTION_SOLVER`` in
    FrictionContact_options.h). Ids must be unique: a duplicate id is only reported on stderr
    when the library is loaded, and ``solver_options_create`` then silently returns the options
    of the other solver.

* Write a driver function for the solver, named <formulation>_<solver_name> in <formulation>_<solver_name>.c

  .. code-block:: c

     void <formulation>_<solver_name>(<NonSmooth problem type>*problem, double * unknown_1, ..., int * info, SolverOptions* options)

* Use enum values for all indices in iparam and dparam (if required, add new values in
  <formulation>_cst.h or <formulation>_options.h), and check that the index is not already used
  by the same solver (generic NSGS indices and solver-specific indices share the same arrays).

* If the solver needs specific values of iparam and dparam, or internal solvers, write a
  <formulation>_<solver_name>_set_default function. It must set all the solver-specific values
  of iparam and dparam, e.g.:

  .. code-block:: c

     void lcp_lexicolemke_set_default(SolverOptions* options)
     {
       options->iparam[SICONOS_LCP_IPARAM_PIVOTING_METHOD_TYPE] = 0;
     }

* Register the solver in the same file with ``REGISTER_SOLVER`` (``REGISTER_SOLVER_3VAR`` for the
  global formulations whose solve function has three ``double*`` unknowns), see
  numerics/src/utils/solver_registry.h. The entry gives the default maximum number of
  iterations and tolerance, used by ``solver_options_create``, which then calls the
  set_default function:

  .. code-block:: c

     REGISTER_SOLVER(SICONOS_LCP_LEMKE, "LCP_LEMKE", "Lexicographic Lemke solver for LCP",
                     lcp_lexicolemke_init_wrap,   /* init(problem, options) */
                     lcp_lexicolemke_solve_wrap,  /* solve(problem, z, w, options) */
                     lcp_lexicolemke_free_wrap,   /* free(problem, options) */
                     NULL,                        /* error function */
                     lcp_lexicolemke_set_default, /* set_default */
                     1000,                        /* default_max_iter */
                     1e-6,                        /* default_tol */
                     0 /* is_local_solver */);

  The registration runs when the library is loaded (constructor attribute): no central list
  has to be updated. Check the free ranges of ids with ``solver_registry_lookup``.

* Some drivers (e.g. fc3d_driver, rolling_friction_3d_driver) dispatch through the registry; others
  (e.g. linearComplementarity_driver) still use a switch on the solver id, where a case must be
  added.

Usage:

.. code-block:: c

   // Use the default setup:
   int id = SICONOS_LCP_ENUM;
   SolverOptions * options = solver_options_create(id);
   // optional: set parameters
   options->iparam[SICONOS_LCP_IPARAM_ENUM_USE_DGELS] = 1;
   // ...
   // call driver
   lcp_enum(problem, z, w, &info, options);
   // ...
   // clear memory
   solver_options_delete(options);
