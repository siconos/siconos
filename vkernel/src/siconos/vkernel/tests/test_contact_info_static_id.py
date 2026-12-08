# SPDX-FileCopyrightText: INRIA
#
# SPDX-License-Identifier: Apache-2.0
#
# Siconos is a program dedicated to modeling, simulation and control
# of non smooth dynamical systems.

"""cf_info column 5 (``static_body``) is the static *object* id.

A ``Box2d`` is inserted as four segments, each with its own ``ident`` (the
negative counter of the bridge), so the top face of a box added first is
``ident -2``; a fixed ``Disk`` is one shape.  The column must report the
object number (the ``id`` of the input, ``-1``, ``-2``, ...), as the AOS
``MechanicsIO`` does with ``staticBody->number``, and not the shape ident.

Run with pytest, nonos and siconos.io in the PYTHONPATH.
"""

import numpy as np

import nonos
import siconos.numerics as sn
from siconos.io.mechanics_run import (
    MechanicsHdf5Runner,
    MechanicsHdf5Runner_run_options,
    RunnerConfig,
)
from siconos.mechanics.collision.tools import Contactor

RADIUS = 0.1


def _run(filename, config, run_options):
    with MechanicsHdf5Runner(mode="r+", config=config, io_filename=filename) as io:
        io.run(run_options)
        return np.asarray(io.contact_info_data())


def test_contact_info_static_id(tmp_path):
    """A Box2d ground: its four faces share the object id, not their idents."""
    filename = str(tmp_path / "contact_info_static_id.hdf5")
    config = RunnerConfig("vnative")

    with MechanicsHdf5Runner(config=config, io_filename=filename) as io:
        io.add_primitive_shape("Disk", "Disk", [RADIUS])
        io.add_primitive_shape(
            "Ground", "Box2d", (10.0, 0.4), insideMargin=0.0, outsideMargin=0.0
        )
        # the ground is the first static object: its id is -1.  The disks rest
        # on its top face, one of the four segments of the box.
        io.add_object("ground", [Contactor("Ground")], translation=[0.0, -0.2])
        io.add_Newton_impact_friction_nsl("contact", mu=0.3, e=0.0)
        x = np.linspace(-3.0, 3.0, 7)
        io.add_objects(
            "disks",
            [Contactor("Disk")],
            np.column_stack([x, np.full(7, 0.3)]),
            mass=1.0,
        )

    options = sn.SolverOptions(sn.solver_ids.SICONOS_FRICTION_2D_NSGS)
    vnative_options = nonos.bridge.SpaceFilterOptions()
    vnative_options.neighborhood_radius = 3 * RADIUS
    vnative_options.min_radius = 0.5 * RADIUS

    run_options = MechanicsHdf5Runner_run_options()
    run_options["t0"] = 0
    run_options["T"] = 0.3
    run_options["h"] = 0.005
    run_options["solver_options"] = options
    run_options["vnative_options"] = vnative_options
    run_options["output_contact_info"] = True
    run_options["verbose"] = False

    info = _run(filename, config, run_options)

    assert info.shape[0] > 0
    # columns: [t, interaction_id, ds1, ds2, static_body]
    static = info[:, 4]
    static = static[static != 0]
    # the disks rest on the ground: at least one static contact, not vacuous
    assert static.size > 0
    # one object of id -1, whatever the number of segments of its Box2d
    assert {int(v) for v in static} == {-1}


def test_contact_info_static_id_fixed_disk(tmp_path):
    """A fixed Disk (translated disk) reports the object id too.

    The Box2d ground is added first (object -1, imported last because the
    objects are imported sorted by id: its shape idents are -2..-5), the
    fixed disk is object -2 (imported first, shape ident -1).  A disk moving
    into the fixed disk must report -2, not the shape ident -1.
    """
    filename = str(tmp_path / "contact_info_static_id_fixed_disk.hdf5")
    config = RunnerConfig("vnative")

    with MechanicsHdf5Runner(config=config, io_filename=filename) as io:
        io.add_primitive_shape("Disk", "Disk", [RADIUS])
        # a ground far below, not contacted: it only shifts the shape idents
        io.add_primitive_shape("Ground", "Box2d", (4.0, 0.4))
        io.add_object("ground", [Contactor("Ground")], translation=[0.0, -2.0])
        # a fixed disk at the origin, object -2
        io.add_primitive_shape("Peg", "Disk", [0.3])
        io.add_object("peg", [Contactor("Peg")], translation=[0.0, 0.0])
        io.add_Newton_impact_friction_nsl("contact", mu=0.0, e=0.0)
        # a disk sent straight into the fixed disk
        io.add_objects(
            "disk",
            [Contactor("Disk")],
            np.array([[-0.5, 0.0]]),
            velocities=np.array([[1.0, 0.0, 0.0]]),
            mass=1.0,
        )

    options = sn.SolverOptions(sn.solver_ids.SICONOS_FRICTION_2D_NSGS)
    vnative_options = nonos.bridge.SpaceFilterOptions()
    vnative_options.neighborhood_radius = 3 * RADIUS
    vnative_options.min_radius = 0.5 * RADIUS

    run_options = MechanicsHdf5Runner_run_options()
    run_options["t0"] = 0
    run_options["T"] = 0.2
    run_options["h"] = 0.005
    run_options["theta"] = 0.5
    run_options["solver_options"] = options
    run_options["vnative_options"] = vnative_options
    run_options["output_contact_info"] = True
    run_options["verbose"] = False

    # no gravity: the disk keeps its velocity and hits the fixed disk
    with MechanicsHdf5Runner(
        mode="r+",
        config=config,
        io_filename=filename,
        set_external_forces=lambda body: None,
    ) as io:
        io.run(run_options)
        info = np.asarray(io.contact_info_data())

    assert info.shape[0] > 0
    static = info[:, 4]
    static = static[static != 0]
    assert static.size > 0
    assert {int(v) for v in static} == {-2}
