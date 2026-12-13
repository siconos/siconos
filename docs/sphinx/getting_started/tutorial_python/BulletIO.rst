.. SPDX-FileCopyrightText: INRIA
..
.. SPDX-License-Identifier: Apache-2.0

.. _BulletIO_example:

Collections of rigid bodies with Bullet-based contact detection (Siconos/Mechanics)
-----------------------------------------------------------------------------------------

Authors: Maurice Bremond, Vincent Acary 2013--2016

The source code of these examples is in the `siconos-tutorials repository
<https://gricad-gitlab.univ-grenoble-alpes.fr/nonsmooth/siconos-tutorials/-/tree/main/examples/mechanics>`_,
mainly in the directories GeometricPrimitives, RigidBodiesCollection, InterestingDynamics and
GranularMaterial.


Description of the physical problems: collections of rigid bodies with contact and Coulomb friction
```````````````````````````````````````````````````````````````````````````````````````````````````

In this set of examples (cube.py, n_cubes.py, ...), we model collections of rigid bodies
associated with shapes (primitives (sphere, cube, capsule, etc.), convex hulls, meshes) that interact
through contact and friction.

The examples use the :py:class:`MechanicsHdf5Runner` class of the ``siconos.io.mechanics_run``
module, which creates and manages the geometrical data and the results of the simulation in an
HDF5 file.

The results can be viewed with the siconos_vview and siconos_vexport Python scripts.

Brief description of the examples:

* GeometricPrimitives/cube.py is the simplest example, with a cube falling onto a fixed rigid
  plane. The scene is built with calls to MechanicsHdf5Runner methods such as

  * add_primitive_shape, to create a primitive shape

  .. code-block:: python

      from siconos.io.mechanics_run import MechanicsHdf5Runner, MechanicsHdf5Runner_run_options
      from siconos.mechanics.collision.tools import Contactor
      import siconos.numerics as sn

      with MechanicsHdf5Runner() as io:
          io.add_primitive_shape("Ground", "Box", (100, 100, 0.5))

  * add_convex_shape, to create a convex shape from a list of points

  .. code-block:: python

          io.add_convex_shape("Cube", [
              (-1.0, 1.0, -1.0),
              (-1.0, -1.0, -1.0),
              (-1.0, -1.0, 1.0),
              (-1.0, 1.0, 1.0),
              (1.0, 1.0, 1.0),
              (1.0, 1.0, -1.0),
              (1.0, -1.0, -1.0),
              (1.0, -1.0, 1.0)])

  * add_Newton_impact_friction_nsl, to define the contact law between groups of contactors

  .. code-block:: python

          io.add_Newton_impact_friction_nsl("contact", mu=0.3)

  * add_object, to associate a Newton-Euler dynamical system with one or more shapes (an object
    without mass is static: it is only involved in the contact detection)

  .. code-block:: python

          io.add_object("cube", [Contactor("Cube")], translation=[0, 0, 2],
                        velocity=[10, 0, 0, 1, 1, 1], mass=1)
          io.add_object("ground", [Contactor("Ground")], translation=[0, 0, 0])

  The computation is launched with the run() method. Its options are gathered in a dictionary
  (``help(MechanicsHdf5Runner_run_options)`` lists them with their defaults); the friction
  contact solver is set with a numerics SolverOptions object:

  .. code-block:: python

      options = sn.SolverOptions(sn.solver_ids.SICONOS_FRICTION_3D_NSGS)
      options.iparam[sn.params.SICONOS_IPARAM_MAX_ITER] = 100000
      options.dparam[sn.params.SICONOS_DPARAM_TOL] = 1e-8

      run_options = MechanicsHdf5Runner_run_options()
      run_options["t0"] = 0
      run_options["T"] = 5.0
      run_options["h"] = 0.0005
      run_options["theta"] = 0.50001
      run_options["Newton_max_iter"] = 20
      run_options["solver_options"] = options

      with MechanicsHdf5Runner(mode="r+") as io:
          io.run(run_options)

* RigidBodiesCollection/n_cubes.py: an extension of cube.py that builds a rectangular pile of cubes.

* GeometricPrimitives/cube_scene.py, cube_simulation.py, RigidBodiesCollection/n_cubes_scene.py,
  n_cubes_simulation.py: the same examples, but the construction of the scene and the simulation
  are in separate files. This way, one scene file can be produced and then used for several
  simulations. Furthermore, if the result of a simulation is stored in the HDF5 file, the next
  simulation restarts from the last state of the system. Several simulations can thus be chained
  in time.

* InterestingDynamics/MultipleContactorsAndNSlaws.py: two shapes are attached to the same
  mechanical system. This makes it possible to build clusters and to get complex contact shapes.

* InterestingDynamics/bar.py, bar_contact.py: simple simulations where the performance of the Lie
  integrator matters for the long-term, stable simulation of rotating bodies. They also test large
  inertia ratios in the solver.

* GeometricPrimitives/convexhull.py: shows how to build a collection of convex hull shapes.

* InterestingDynamics/PairWise_test_bullet.py: tests contacts between pairs of shapes of various
  kinds (primitives, convex hulls).

* GranularMaterial/chute.py: a more complex example where a collection of polyhedra falls into a
  hopper.
