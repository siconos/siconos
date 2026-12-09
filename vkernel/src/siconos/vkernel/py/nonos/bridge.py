# SPDX-FileCopyrightText: INRIA
#
# SPDX-License-Identifier: Apache-2.0
#
# Siconos is a program dedicated to modeling, simulation and control
# of non smooth dynamical systems.

import nonos as vkernel
import numpy as np
from math import sqrt
import siconos.numerics as sn
from siconos import integrators as siconos_integrators

from math import pi
import hashlib


def array(l):
    return np.array(l, dtype=np.float64)


class Stored:
    _data = None

    @classmethod
    def setStorage(cls, data):
        cls._data = data
        # the bodies and the shapes of a previous storage are gone: ids from
        # 1 again, and no shape handle into it
        BodyBase.set_count(0)
        BodyBase.shapes().clear()
        # no law of a previous storage
        NewtonImpactFrictionNSL.laws.clear()
        NewtonImpactFrictionNSL.rolling_resistance = False
        NewtonImpactFrictionNSL.max_en = 0.0

    @classmethod
    def data(cls):
        return cls._data

    def handle(self):
        return self._handle


class SpaceFilter(Stored):
    _static_shape_counter = 1  # in cf_info 0 -> shape associated to some ds

    def __init__(self, options):
        self._options = options
        self._initialized = False
        self._ngbh = vkernel.disks.add_neighborhood(self.data())
        self._ngbh.create(options.neighborhood_radius)
        self._interman = vkernel.disks.add_interaction_manager(self.data())
        self._handle = vkernel.disks.add_space_filter(self.data())
        self._handle.set_neighborhood(self._ngbh)
        self._handle.set_diskdisk_r(vkernel.disks.add_diskdisk_r(self.data()))
        contact_margin = getattr(options, "contact_margin", None)
        if contact_margin is not None:
            self._handle.set_contact_margin(contact_margin)
        # the cxd narrowphase stage: gives the polytope pairs the filter binds
        # on the generic diskdisk_r their polytopepolytope_r relations
        self._narrowphase = vkernel.disks.add_cxd_narrowphase(self.data())
        self._fdisks = {}

    # Fixed segment
    def insertSegment(self, x1, y1, x2, y2, collision_group=0, number=None):
        segment = vkernel.disks.add_segment_shape(self.data())
        segment.set_p1_p2(array([x1, y1, 0, x2, y2, 0]), 0)
        segment.set_collision_group(collision_group)

        mp = int(
            max(
                3,
                sqrt((x2 - x1) * (x2 - x1) + (y2 - y1) * (y2 - y1))
                / self._options.min_radius,
            )
        )

        segment.set_maxpoints(mp)  # fix / size of smallest disk
        segment.initialize(0)

        # ident is attached in io.hpp
        # it is negative for static shape, and unique per shape
        ident = -self._static_shape_counter
        segment.set_ident(ident)
        # the id of the static object this segment belongs to: cf_info
        # column 5 (static_body) reports it, so the four segments of a
        # Box2d share it (a segment may be removed alone by its ident).
        # Without a number, the ident: 0 is the column of a contact with no
        # static shape
        segment.set_static_id(ident if number is None else int(number))
        self._static_shape_counter = self._static_shape_counter + 1

        diskfsegment = vkernel.disks.add_diskfsegment_r(self.data())
        diskfsegment.set_segment(segment)

        self.handle().insert_diskfsegment_r(diskfsegment)

        # the ident, not the handle: a handle holds an index, that a removal
        # of another segment may move (see removeStaticBody)
        return ident

    def insertMesh(self, points):
        mesh

    # Fixed line (to be removed)
    def insertLine(self, a, b, c, number=None):
        line = vkernel.disks.add_line_shape(self.data())
        line.set_a(a)
        line.set_b(b)
        line.set_c(c)
        line.set_maxpoints(10000)
        line.initialize()

        # negative for static shape
        ident = -self._static_shape_counter
        line.set_ident(ident)
        line.set_static_id(ident if number is None else int(number))
        self._static_shape_counter = self._static_shape_counter + 1

        print("new line,  p0:", line.p0())
        print("--------, dir:", line.direction())

        diskline = vkernel.disks.add_diskline_r(self.data())
        diskline.set_line(line)

        self.handle().insert_line(diskline)

        return line

    # Fixed disk
    def insertTranslatedDisk(self, radius, translation, collision_group=0, number=None):
        disk_shape = None
        if radius in self._fdisks:
            disk_shape = self._fdisks[radius]
        else:
            disk_shape = vkernel.disks.add_disk_shape(self.data())
            disk_shape.set_radius(radius)
            self._fdisks[radius] = disk_shape

        mp = int(2 * pi * radius / self._options.min_radius)

        translated_disk_shape = vkernel.disks.add_translated_disk_shape(self.data())
        translated_disk_shape.set_translated(disk_shape)
        translated_disk_shape.set_translation(
            array([translation[0], translation[1], 0])
        )
        translated_disk_shape.translated().set_maxpoints(mp)
        translated_disk_shape.set_collision_group(collision_group)

        # negative for static shape
        ident = -self._static_shape_counter
        translated_disk_shape.set_ident(ident)
        translated_disk_shape.set_static_id(ident if number is None else int(number))
        self._static_shape_counter = self._static_shape_counter + 1

        diskfdisk = vkernel.disks.add_diskfdisk_r(self.data())
        diskfdisk.set_translated_disk_shape(translated_disk_shape)

        self.handle().insert_diskfdisk_r(diskfdisk)

        return translated_disk_shape

    def insertNonSmoothLaw(self, nslaw, gid1, gid2):
        # multiple nslaws: store in the matrix of both the space filter
        # and the interaction manager, indexed by collision groups.
        self._handle.insert_nonsmooth_law(nslaw.handle(), gid1, gid2)
        self._interman.insert_nonsmooth_law(nslaw.handle(), gid1, gid2)

    def updateInteractions(self, step):
        if not self._initialized:
            self._handle.make_points()
            self._ngbh.add_point_sets(step)
            # point sets, in the order of config::neighborhood (py_head.hpp):
            # 0 rigid body centre (disk or polytope), 1 mesh, 2 fixed segment,
            # 3 fixed disk. Only body probes search.
            self._ngbh.set_active(0, 0, True)  # body - body
            self._ngbh.set_active(0, 1, True)  # body - mesh
            self._ngbh.set_active(0, 2, True)  # body - segment
            self._ngbh.set_active(0, 3, True)  # body - fixed disk
            self._ngbh.set_active(1, 1, False)
            self._ngbh.set_active(2, 2, False)
            self._ngbh.set_active(3, 3, False)
            self._ngbh.set_active(1, 0, False)
            self._ngbh.set_active(2, 0, False)
            self._ngbh.set_active(3, 0, False)
            self._ngbh.set_active(1, 2, False)
            self._ngbh.set_active(2, 1, False)
            self._ngbh.set_active(1, 3, False)
            self._ngbh.set_active(3, 1, False)
            self._ngbh.set_active(2, 3, False)
            self._ngbh.set_active(3, 2, False)

            self._initialized = True

        self._ngbh.update(step)

        self._ngbh.search()
        self._handle.update_index_set0(step)
        self._narrowphase.ensure(step)
        # the z-order sort only improves memory locality, and it makes the
        # next search rebuild the whole hash table (static segment points
        # included) instead of updating the moved points
        freq = self._options.sort_frequency
        if freq > 0 and step % freq == 0:
            self._ngbh.sort()

    def removeStaticBody(self, body):
        # only segments are removable, a box2d is four of them. A removal
        # resets the neighborhood search (its hash table is rebuilt from the
        # coordinates), which the next removal needs initialized, as after a
        # sort: a search before each one. A segment is given by its ident
        # (insertSegment): storage::remove moves the last segment into the
        # freed slot, so an index kept since the insertion may be stale
        for ident in body if isinstance(body, list) else [body]:
            self._ngbh.search()
            self.handle().remove_static_segment(0, ident)


class NewtonImpactFrictionNSL(Stored):
    # the class names of the laws of the storage, and whether one of them
    # resists rolling: the scheme of the integrator depends on them (see
    # Simulation.insertIntegrator)
    laws = set()
    rolling_resistance = False
    # the largest normal restitution e of the laws of the storage: the quasi
    # inelastic shock law replaces the restitution (see insertIntegrator)
    max_en = 0.0

    def __init__(self, e, not_used, mu, dimension):
        self._handle = vkernel.disks.add_nslaw(self.data())
        self._handle.set_e(e)
        self._handle.set_mu(mu)
        # the law of the vkernel has a rolling resistance, none here
        self._handle.set_mu_r(0.0)
        # self._handle.set_dimension(dimension)
        NewtonImpactFrictionNSL.laws.add(type(self).__name__)
        NewtonImpactFrictionNSL.max_en = max(NewtonImpactFrictionNSL.max_en, abs(e))


class NewtonImpactRollingFrictionNSL(NewtonImpactFrictionNSL):
    """The Newton impact law with Coulomb friction and rolling resistance
    mu_r, a length (model::newton_impact_rolling_friction): the signature of
    the AOS kernel law (en, et, mu, mu_r, size), et and size not used (no
    tangential restitution, size 3 in 2D). Only the contacts of disks
    resist rolling; with mu_r = 0 it is NewtonImpactFrictionNSL."""

    def __init__(self, e, not_used, mu, mu_r, size=3):
        super().__init__(e, not_used, mu, size)
        self._handle.set_mu_r(mu_r)
        if mu_r > 0:
            NewtonImpactFrictionNSL.rolling_resistance = True


class FremondImpactFrictionNSL(NewtonImpactFrictionNSL):
    """The Frémond impact law (Acary & Collins-Craft, JTCAM 2025): the
    parameters of the Newton one, Coulomb friction on the theta-weighted
    velocity. The vkernel has one law type: the Frémond law is the
    Moreau-Jean-Frémond scheme of the integrator, on every interaction."""


class Osi(Stored):
    def __init__(self, theta):
        self._handle = vkernel.disks.add_osi(self.data())
        self._handle.set_theta(theta)

    def setTheta(self, theta):
        self.handle().set_theta(theta)

    def setConstraintActivationThreshold(self, cat):
        self.handle().set_constraint_activation_threshold(cat)

    def setGamma(self, gamma):
        self.handle().set_gamma(gamma)


class Topology(Stored):
    def __init__(self):
        self._handle = vkernel.disks.add_topology(self.data())

    def indexSetsSize(self):
        return 2


class NonSmoothDynamicalSystem(Stored):
    def __init__(self, t0, T):
        self._t0 = t0
        self._T = T
        self._topology = Topology()
        self._mapid = {}

    def topology(self):
        return self._topology

    def insertDynamicalSystem(self, body):
        self._mapid[int(body.number())] = body

    def dynamicalSystem(self, ds_id):
        return self._mapid[int(ds_id)]


class TimeDiscretisation(Stored):
    def __init__(self, t0, h):
        self._t0 = t0
        self._h = h
        self._handle = vkernel.disks.add_time_discretization(self.data())
        self.handle().set_t0(t0)
        self.handle().set_h(h)


# the schemes of the integrator (simul/selectable_scheme.hpp)
SCHEME_LOCAL_PROBLEM = 0
SCHEME_GLOBAL_PROBLEM = 1
SCHEME_CONE_COMPLEMENTARITY = 2
SCHEME_CONE_COMPLEMENTARITY_APGD = 3
SCHEME_EXPLICIT_PENALTY = 4
SCHEME_LOCAL_PROBLEM_FREMOND = 5
SCHEME_LOCAL_PROBLEM_QUASI_INELASTIC = 6
SCHEME_CONE_COMPLEMENTARITY_INELASTIC = 7
# the schemes whose normal shock law is on the gap: the quasi inelastic law
# and the Anitescu-Tasora stabilisation (the contact status of contact_work)
GAP_LAW_SCHEMES = (
    SCHEME_LOCAL_PROBLEM_QUASI_INELASTIC,
    SCHEME_CONE_COMPLEMENTARITY_INELASTIC,
)
# the names of the schemes, as the --scheme of the siconos command line
# (nonos/simoptions.py SCHEMES)
SCHEME_NAMES = {
    SCHEME_LOCAL_PROBLEM: "MoreauJean",
    SCHEME_GLOBAL_PROBLEM: "MoreauJeanGOSI",
    SCHEME_CONE_COMPLEMENTARITY: "AnitescuTasora",
    SCHEME_CONE_COMPLEMENTARITY_APGD: "AnitescuTasoraAPGD",
    SCHEME_EXPLICIT_PENALTY: "DEM",
    SCHEME_LOCAL_PROBLEM_FREMOND: "MoreauJeanFremond",
    SCHEME_LOCAL_PROBLEM_QUASI_INELASTIC: "MoreauJeanQuasiInelastic",
    SCHEME_CONE_COMPLEMENTARITY_INELASTIC: "AnitescuTasoraInelastic",
}


class Simulation(Stored):
    def __init__(self, nsds, timedisc):
        self._need_init = True
        self._nsds = nsds
        self._timedisc = timedisc
        t0 = timedisc.handle().t0()
        h = timedisc.handle().h()
        self._handle = vkernel.disks.add_simulation(self.data())

        # a time discretization is added during add_simulation: replace it
        self._handle.set_time_discretization(self._timedisc.handle())

        self._timedisc.handle().set_tmax(self._nsds._T)  # vkernel does not have nsds
        self._timedisc.handle().set_h(h)
        self._timedisc.handle().set_t0(t0)

        self.handle().initialize()
        self.handle().one_step_integrator().set_theta(0.50001)

    def insertIntegrator(self, osi):
        # the scheme of the vnative integrator: Moreau-Jean on the local
        # problem, or on the global one for a MoreauJeanGOSI (the solver
        # options must then be those of a global solver, GFC2D_*), or the
        # Anitescu-Tasora scheme for an AnitescuTasoraOSI (projected
        # Gauss-Seidel) or an AnitescuTasoraAPGDOSI (APGD), the tolerance
        # and the maximum number of iterations from the solver options), or
        # the explicit DEM scheme for an ExplicitDEMOSI (its penalty law and
        # its theta). The theta, the gamma and the constraint activation
        # threshold of the osi are those of the integrator (the gamma of a
        # MoreauJeanOSI is 1/2 if not set, its threshold 0, as the
        # integrator's)
        vosi = self.handle().one_step_integrator()
        if isinstance(osi, Osi):
            vosi.set_theta(osi.handle().theta())
            vosi.set_gamma(osi.handle().gamma())
            vosi.set_constraint_activation_threshold(
                osi.handle().constraint_activation_threshold()
            )
        else:
            vosi.set_theta(osi.theta)
            vosi.set_gamma(osi.gamma)
            vosi.set_constraint_activation_threshold(osi.constraintActivationThreshold)
        if type(osi).__name__ == "MoreauJeanGOSI":
            scheme = SCHEME_GLOBAL_PROBLEM
        elif type(osi).__name__ == "AnitescuTasoraOSI":
            scheme = SCHEME_CONE_COMPLEMENTARITY
        elif type(osi).__name__ == "AnitescuTasoraAPGDOSI":
            scheme = SCHEME_CONE_COMPLEMENTARITY_APGD
        elif type(osi).__name__ == "MoreauJeanQuasiInelasticOSI":
            scheme = SCHEME_LOCAL_PROBLEM_QUASI_INELASTIC
        elif type(osi).__name__ == "AnitescuTasoraInelastic":
            scheme = SCHEME_CONE_COMPLEMENTARITY_INELASTIC
        elif type(osi).__name__ == "ExplicitDEMOSI":
            scheme = SCHEME_EXPLICIT_PENALTY
            vosi.set_theta(osi.theta_dem)
            vosi.set_normal_stiffness(osi.normal_stiffness)
            vosi.set_normal_damping(osi.normal_damping)
            vosi.set_tangential_stiffness(osi.tangential_stiffness)
        else:
            scheme = SCHEME_LOCAL_PROBLEM
        self.setScheme(scheme, f"the osi is a {type(osi).__name__}")

    def setScheme(self, scheme, origin):
        """Set the scheme of the integrator, checked against the laws of the
        storage (and changed to the Frémond scheme under Frémond laws).
        origin: where the scheme comes from, for the messages (the osi of
        the script, or the --scheme of the siconos command line)."""
        # the quasi inelastic shock law of the vnative Moreau-Jean local
        # problem: it replaces the restitution, so e must be 0 on the laws (e
        # multiplies ydot, the law divides the gap by h; they agree only for a
        # contact exactly at gap 0 and a fixed h), and it cannot be the Frémond
        # law (which writes friction on the theta-weighted velocity)
        laws = NewtonImpactFrictionNSL.laws
        if scheme in GAP_LAW_SCHEMES:
            if NewtonImpactFrictionNSL.max_en > 0:
                raise ValueError(
                    "vnative: the inelastic gap law replaces the restitution, "
                    "set e = 0 on the interaction laws"
                )
            if "FremondImpactFrictionNSL" in laws:
                raise ValueError(
                    "vnative: the inelastic gap law and the Frémond impact "
                    "law cannot be mixed"
                )
        # the Frémond impact law is a scheme of the vkernel, on all the
        # interactions: it cannot be mixed with the Newton law, and only
        # Moreau-Jean on the local problem implements it
        if "FremondImpactFrictionNSL" in laws:
            if laws & {"NewtonImpactFrictionNSL", "NewtonImpactRollingFrictionNSL"}:
                raise ValueError(
                    "vnative: the Frémond and the Newton impact laws cannot be mixed"
                )
            if scheme not in (SCHEME_LOCAL_PROBLEM, SCHEME_LOCAL_PROBLEM_FREMOND):
                raise ValueError(
                    f"vnative: the Frémond impact law needs a MoreauJeanOSI, {origin}"
                )
            scheme = SCHEME_LOCAL_PROBLEM_FREMOND
        # rolling resistance: no 2D global rolling friction solver, no
        # rolling spring in the DEM scheme
        if NewtonImpactFrictionNSL.rolling_resistance and scheme in (
            SCHEME_GLOBAL_PROBLEM,
            SCHEME_EXPLICIT_PENALTY,
        ):
            raise ValueError(
                f"vnative: rolling resistance (mu_r > 0) is not supported, {origin}"
            )
        self.handle().one_step_integrator().set_scheme(scheme)

    def insertNonSmoothProblem(self, osnspb):
        self._osnspb = osnspb

    def insertInteractionManager(self, interman):
        self._interman = interman

    def setNewtonOptions(self, nopts):
        pass  # unimplemented

    def setNewtonMaxIteration(self, maxiter):
        pass  # unimplemented

    def setNewtonTolerance(self, newtontol):
        pass  # unimplemented

    def setNewtonWarningOnNonConvergence(self, opt):
        pass  # unimplemented

    def setSkipLastUpdateOutput(self, skipluo):
        pass  # unimplemented

    def setSkipLastUpdateInput(self, skiplui):
        pass  # unimplemented

    def setSkipResetLambdas(self, skipresetlbds):
        pass  # unimplemented

    def setDisplayNewtonConvergence(self, dnc):
        pass  # unimplemented

    def setWarningNonsmoothSolver(self, opt):
        pass  # unimplemented

    def startingTime(self):
        return self.handle().time_discretization().t0()

    def nextTime(self):
        return (
            self.startingTime()
            + self.handle().current_step() * self.handle().time_discretization().h()
        )

    def hasNextEvent(self):
        return self.handle().has_next_event()

    def updateInteractions(self):
        self._interman.updateInteractions(self.handle().current_step())

    def computeOneStep(self):
        return self.handle().compute_one_step()

    def clearNSDSChangeLog(self):
        pass  # unimplemented

    def nextStep(self):
        pass  # unimplemented

    def oneStepNSProblem(self, idx):
        return self._osnspb


# Allow for enumerated bodies with associated disk shape.
class BodyBase(Stored):
    __count = 0
    __shapes = {}

    @classmethod
    def count(cls):
        return cls.__count

    @classmethod
    def set_count(cls, newcount):
        # on BodyBase: cls.__count = ... from a subclass (Bodies) would
        # create a separate counter on the subclass
        BodyBase.__count = newcount

    @classmethod
    def shapes(cls):
        return cls.__shapes

    # one disk shape per radius, shared by all the bodies
    @classmethod
    def disk_shape(cls, radius):
        radius = float(radius)
        if radius not in cls.shapes():
            disk_shape = vkernel.disks.add_disk_shape(cls.data())
            disk_shape.set_radius(radius)
            cls.shapes()[radius] = disk_shape
        return cls.shapes()[radius]

    # one polytope shape per vertex set, shared by all the bodies
    @classmethod
    def polytope_shape(cls, vertices):
        vertices = np.asarray(vertices, dtype=float)[:, :2]
        key = ("polytope", tuple(map(tuple, vertices)))
        if key not in cls.shapes():
            polytope_shape = vkernel.disks.add_polytope_shape(cls.data())
            polytope_shape.set_vertices(vertices)
            cls.shapes()[key] = polytope_shape
        return cls.shapes()[key]


class Body(BodyBase):
    def __init__(self):
        pass

    def init_fem(
        self,
        mesh_data,
        fesolid,
        contact_nodes,
        contact_nodes_indices,
        collision_group=0,
    ):
        self._mesh_data = mesh_data
        self._fesolid = fesolid
        self.set_count(self.count() + 1)
        self._ident = self.count()

        body = vkernel.disks.add_fem(self.data())
        self._handle = body
        body.set_id(self._ident)
        body.set_collision_group(collision_group)
        sign = hashlib.sha256(mesh_data.encode("utf-8")).hexdigest()
        if sign in self.shapes():
            mesh_shape = self.shapes()[sign]
        else:
            mesh_shape = vkernel.disks.add_mesh_shape(self.data())
            print(contact_nodes_indices)
            print(contact_nodes)
            mesh_shape.set_nodes(contact_nodes)
            mesh_shape.segments().set_maxpoints(10)
            mesh_shape.set_global_indices(
                np.array(contact_nodes_indices, dtype=np.uint64)
            )

        body.set_shape(mesh_shape)

    def init_disk(
        self, radius, mass, position, velocity, collision_group=0, inertia=None
    ):
        """A disk; inertia about its centre, the one of a uniform disk
        (m r^2 / 2) if not given."""
        self.set_count(self.count() + 1)
        self._ident = self.count()

        body = vkernel.disks.add_body(self.data())
        self._handle = body
        body.set_id(self._ident)
        body.set_collision_group(collision_group)
        body.set_q(array(position))
        body.set_velocity(array(velocity))
        if inertia is None:
            inertia = mass * radius * radius / 2
        body.set_mass_matrix(array([mass, mass, inertia]))
        body.set_disk_shape(self.disk_shape(radius))
        body.set_fext(array([0, 0, 0]))  # default

    def init_polytope(
        self, vertices, mass, inertia, position, velocity, collision_group=0
    ):
        """A convex polygon: vertices (n x 2, 3 <= n <= 16) relative to the
        centre of mass, any orientation; inertia about the centre of mass."""

        self.set_count(self.count() + 1)
        self._ident = self.count()

        body = vkernel.disks.add_body(self.data())
        self._handle = body
        body.set_id(self._ident)
        body.set_collision_group(collision_group)
        body.set_q(array(position))
        body.set_velocity(array(velocity))
        body.set_mass_matrix(array([mass, mass, inertia]))
        body.set_polytope_shape(self.polytope_shape(vertices))
        body.set_fext(array([0, 0, 0]))  # default

    def getMassValue(self):
        return self.handle().mass_matrix()[0]

    def setConstantFext(self, fext, nargument=None):
        self.handle().set_fext(array(fext))

    def setFExtPtr(self, fext):
        self.handle().set_fext(array(fext))

    def setNumber(self, num):
        # FIX: in mechanics_run insertDynamicalsystem is done before
        # setNumber and as the map is handled in bridge.py by a python
        # map, this is buggy.
        # workaround: setNUmber is disabled
        # self.handle().set_id(num)
        pass

    def number(self):
        return self.handle().id()

    def setQ0Ptr(self, pos, step=0):
        # FIX: next step not necessary 1
        self.handle().set_q_at_step(array(pos), 0)
        self.handle().set_q_at_step(array(pos), 1)

    def setVelocity0Ptr(self, vel, step=0):
        # FIX: next step not necessary 1
        self.handle().set_velocity_at_step(array(vel), step)
        self.handle().set_velocity_at_step(array([0.0, 0.0, 0.0]), step + 1)

    def resetToInitialState(self):
        pass  # compatibility

    def swapInMemory(self):
        pass  # compatibility


class BodyWrap:
    def __init__(self, bdy):
        self._bdy = bdy

    def getMassValue(self):
        return self._bdy.mass_matrix()[0]

    def setConstantFext(self, fext, nargument=None):
        self._bdy.set_fext(array(fext))

    def number(self):
        return self._bdy.id()

    def setQ0Ptr(self, pos, step=0):
        # FIX: next step not necessary 1
        self._bdy.set_q_at_step(array(pos), 0)
        self._bdy.set_q_at_step(array(pos), 1)

    def setVelocity0Ptr(self, vel, step=0):
        # FIX: next step not necessary 1
        self._bdy.set_velocity_at_step(array(vel), step)
        self._bdy.set_velocity_at_step(array([0.0, 0.0, 0.0]), step + 1)

    def resetToInitialState(self):
        pass  # compatibility

    def swapInMemory(self):
        pass  # compatibility


# many bodies
class Bodies(BodyBase):
    def __init__(
        self, radius, mass, positions, velocities, collision_group=0, inertia=None
    ):
        bodies = self._add_bodies(positions, velocities)

        # radius, mass and inertia: a scalar shared by all the grains, or one
        # value per grain (polydisperse packing); the inertia of a uniform
        # disk, m r^2 / 2, if not given
        n = len(positions)
        radii = np.asarray(radius, dtype=np.float64)
        masses = np.asarray(mass, dtype=np.float64)
        inertias = (
            masses * radii * radii / 2
            if inertia is None
            else np.asarray(inertia, dtype=np.float64)
        )
        for what, values in (
            ("radius", radii),
            ("mass", masses),
            ("inertia", inertias),
        ):
            if values.ndim > 1 or (values.ndim == 1 and values.shape[0] != n):
                raise ValueError(f"{what} must be a scalar or have one value per grain")

        for body, r in zip(bodies.get(), np.broadcast_to(radii, n)):
            body.set_disk_shape(self.disk_shape(r))

        if masses.ndim == 0 and inertias.ndim == 0:
            m = float(masses)
            bodies.set_mass_matrix(array([m, m, float(inertias)]))
        else:
            m = np.broadcast_to(masses, n)
            bodies.multiple_set_mass_matrix(
                np.column_stack([m, m, np.broadcast_to(inertias, n)])
            )

        bodies.set_fext(array([0, 0, 0]))  # default
        bodies.set_collision_group(collision_group)

    def _add_bodies(self, positions, velocities):
        # ids from 1, as Body and the hdf5 file
        start = self.count() + 1
        self.set_count(self.count() + len(positions))
        self._ident = np.arange(start, self.count() + 1)

        bodies = vkernel.disks.multiple_add_body(self.data(), len(positions))
        self._handle = bodies
        bodies.multiple_set_id(self._ident)
        bodies.multiple_set_q(array(positions))
        bodies.multiple_set_velocity(array(velocities))
        return bodies

    def get(self):
        return [BodyWrap(bdy) for bdy in self.handle().get()]

    def getMassValue(self):
        return self.handle().mass_matrix()[0]

    def setConstantFext(self, fext, nargument=None):
        self.handle().set_fext(array(fext))

    def setFExtPtr(self, fext):
        self.handle().set_fext(array(fext))

    def setNumber(self, num):
        self.handle().set_id(num)

    def number(self):
        return self.handle().id()

    def setQ0Ptr(self, pos, step=0):
        # FIX: next step not necessary 1
        self.handle().set_q_at_step(array(pos), 0)
        self.handle().set_q_at_step(array(pos), 1)

    def setVelocity0Ptr(self, vel, step=0):
        # FIX: next step not necessary 1
        self.handle().set_velocity_at_step(array(vel), step)
        self.handle().set_velocity_at_step(array([0.0, 0.0, 0.0]), step + 1)

    def resetToInitialState(self):
        pass  # compatibility

    def swapInMemory(self):
        pass  # compatibility


# many convex polygons
class PolytopeBodies(Bodies):
    def __init__(
        self,
        vertices,
        shape_indices,
        masses,
        inertias,
        positions,
        velocities,
        collision_group=0,
    ):
        """vertices: one vertex set (n x 2, 3 <= n <= 16, relative to the
        centre of mass) per shape; shape_indices: the shape of each body;
        masses and inertias (about the centre of mass): one per body."""
        bodies = self._add_bodies(positions, velocities)

        shapes = [self.polytope_shape(v) for v in vertices]
        for body, k in zip(bodies.get(), shape_indices):
            body.set_polytope_shape(shapes[k])

        bodies.multiple_set_mass_matrix(np.column_stack([masses, masses, inertias]))
        bodies.set_fext(array([0, 0, 0]))  # default
        bodies.set_collision_group(collision_group)


class TraceParams(Stored):
    def __init__(self, tp_args):
        self._args = tp_args
        self._handle = vkernel.disks.add_trace_params(self.data())
        self.handle().set_filename(tp_args._fileName)
        self.handle().set_title(tp_args._title)
        self.handle().set_description(tp_args._description)
        self.handle().set_math_info(tp_args._mathInfo)


# the 2D rolling friction solvers of numerics (RollingFrictionContact_options.h)
_ROLLING_FRICTION_2D_IDS = range(4000, 4100)


class OSNSPB(Stored):
    def __init__(self, dim, solvopts):
        self._so = vkernel.disks.add_solver_options(self.data())

        if solvopts is not None and solvopts.solverId in _ROLLING_FRICTION_2D_IDS:
            # the options of a 2D rolling friction solver: the 2D friction
            # NSGS with their tolerance and maximum number of iterations. The
            # problem with rolling resistance is solved by the 2D rolling
            # NSGS with these two (one_step_nonsmooth_problem::solve_rolling)
            self._so.create(sn.solver_ids.SICONOS_FRICTION_2D_NSGS)
            self._so.set_iparam(
                sn.params.SICONOS_IPARAM_MAX_ITER,
                solvopts.iparam[sn.params.SICONOS_IPARAM_MAX_ITER],
            )
            self._so.set_dparam(
                sn.params.SICONOS_DPARAM_TOL,
                solvopts.dparam[sn.params.SICONOS_DPARAM_TOL],
            )
        elif solvopts is not None:
            self._so.create(solvopts.solverId)
            for i, v in enumerate(solvopts.iparam):
                self._so.set_iparam(i, v)

            for i, v in enumerate(solvopts.dparam):
                self._so.set_dparam(i, v)

        else:
            # default
            self._so.create(sn.solver_ids.SICONOS_FRICTION_2D_NSGS)
            self._so.set_iparam(sn.params.SICONOS_IPARAM_MAX_ITER, 100)
            self._so.set_dparam(sn.params.SICONOS_DPARAM_TOL, 1e-3)
            self._so.set_dparam(sn.params.SICONOS_FRICTION_3D_NSGS_FREEZING_CONTACT, 10)

        self._fc2d = vkernel.disks.add_fc2d(self.data())
        self._handle = vkernel.disks.add_osnspb(self.data())
        self._handle.set_options(self._so)
        self._fc2d.create(self._so.solver_id())
        self.handle().set_problem(self._fc2d)
        self.handle().set_verbose(False)
        self.handle().set_trace(False)

    #        self._fc2d.instance().dimension = 2

    def setMaxSize(self, maxs):
        self._maxSize = maxs

    def setMStorageType(self, stype):
        self._storageType = stype

    def setNumericsVerboseMode(self, vm):
        self._numericsVerboseMode = vm

    def setKeepLambdaAndYState(self, kly):
        self._keepLambdaAndYState = kly

    def setAssemblyType(self, at):
        pass

    def getSizeOutput(self):
        return 0  # unimplemented

    def numericsSolverOptions(self):
        return self.handle().options()


SICONOS_TS_NONLINEAR = "SICONOS_TS_NONLINEAR"


MoreauJeanOSI = Osi


class MoreauJeanQuasiInelasticOSI(Osi):
    """run_options["osi"] for the quasi inelastic shock law of Jean 1999
    (CMAME 177, Eq 25) of the vnative backend (simul/moreau_jean.hpp,
    local_problem_quasi_inelastic): a MoreauJeanOSI whose normal shock law is
    the positive part of the gap over h instead of the restitution.  The law
    replaces the restitution, so the interaction laws must have e = 0
    (refused otherwise), and it acts on the rigid-rigid contacts only (the FEM
    contacts keep the Newton law).  Only its type is read by
    Simulation.insertIntegrator."""


class Unimplemented:
    def __init__(self, *args):
        assert False


MoreauJeanGOSI = Unimplemented


class AnitescuTasoraOSI(siconos_integrators.MoreauJeanOSI):
    """run_options["osi"] for the Anitescu-Tasora scheme of the vnative
    backend (simul/anitescu_tasora.hpp): only its type is read by
    Simulation.insertIntegrator"""


class AnitescuTasoraAPGDOSI(siconos_integrators.MoreauJeanOSI):
    """the same, the cone complementarity problem solved by APGD"""


class AnitescuTasoraInelastic(siconos_integrators.MoreauJeanOSI):
    """run_options["osi"] for the Anitescu-Tasora scheme with the stabilisation
    of Anitescu-Tasora as Chrono implements it (simul/anitescu_tasora.hpp,
    cone_complementarity_inelastic): the normal RHS is the signed gap over h,
    clamped at the contact recovery speed (0.6).  A separation may close by the
    end of the step, an overlap is pushed out: this is NOT Jean's quasi
    inelastic law, which the comparison must not confuse it with.  Only its
    type is read by Simulation.insertIntegrator."""


class ExplicitDEMOSI(siconos_integrators.MoreauJeanOSI):
    """run_options["osi"] for the explicit DEM scheme of the vnative backend
    (simul/dem.hpp, penalty springs): its penalty law and its theta (1: the symplectic Euler
    scheme, stable for h < 2 sqrt(m / k_n)) are read by
    Simulation.insertIntegrator. The runner calls osi(theta): give the law
    with functools.partial(ExplicitDEMOSI, normal_stiffness=...)"""

    def __init__(
        self,
        theta=None,
        normal_stiffness=1e5,
        normal_damping=0.0,
        tangential_stiffness=None,
        theta_dem=1.0,
    ):
        super().__init__(theta_dem)
        self.theta_dem = theta_dem
        self.normal_stiffness = normal_stiffness
        self.normal_damping = normal_damping
        self.tangential_stiffness = (
            2.0 / 7.0 * normal_stiffness
            if tangential_stiffness is None
            else tangential_stiffness
        )


TimeSteppingDirectProjection = Unimplemented

FrictionContact = OSNSPB
# the same: the problem with rolling resistance is solved when a contact
# resists rolling (one_step_nonsmooth_problem::solve_rolling)
RollingFrictionContact = OSNSPB
# the same: the problem itself is chosen by the scheme of the integrator
GlobalFrictionContact = OSNSPB
GlobalRollingFrictionContact = OSNSPB


class MechanicsIO(Stored):
    def __init__(self):
        self._handle = vkernel.disks.add_io(self.data())
        self._simul = None

    # current step needed for output
    def setSimulation(self, simul):
        self._simulation = simul

    def p0s(self, nsds):
        return self.handle().p0s(self._simulation.handle().current_step())

    def radii(self, nsds):
        return self.handle().radii(self._simulation.handle().current_step())

    def displacements(self, nsds):
        return self.handle().displacements(self._simulation.handle().current_step())

    def stiffness_matrices(self, nsds):
        return self.handle().stiffness_matrices(
            self._simulation.handle().current_step()
        )

    def positions(self, nsds):
        return self.handle().positions(self._simulation.handle().current_step())

    def velocities(self, nsds):
        return self.handle().velocities(self._simulation.handle().current_step())

    def contactPoints(self, nsds, output_contact_index_set):
        points = self.handle().contact_points(self._simulation.handle().current_step())
        # the rolling columns only if a law resists rolling: the cf table of
        # the other runs is unchanged
        return points[:, : self.contactPointsColumns()]

    def contactPointsColumns(self):
        """the columns of contactPoints: 25, 31 with rolling resistance (the
        rolling rows of the relative velocity and of the reaction, two
        3-vectors, see io::contact_points)"""
        return 31 if NewtonImpactFrictionNSL.rolling_resistance else 25

    def contactInfo(self, nsds, output_contact_index_set):
        return self.handle().contact_info(self._simulation.handle().current_step())

    def mass_matrices(self, nsds):
        """the mass matrix of each FEM system (consistent, constant), by id"""
        return self.handle().mass_matrices(self._simulation.handle().current_step())

    def femVelocities(self, nsds):
        """the velocity of each FEM system (all its dofs), by id"""
        return self.handle().fem_velocities(self._simulation.handle().current_step())

    def integratorScheme(self):
        """the name of the scheme the vkernel integrator runs (SCHEME_NAMES):
        the osi of the script, a Frémond law or the --scheme of the siconos
        command line decide it"""
        scheme = self._simulation.handle().one_step_integrator().scheme()
        return SCHEME_NAMES.get(scheme, str(scheme))

    def integratorTheta(self):
        """the theta of the vkernel integrator (the theta_dem of a DEM osi),
        not the theta of the run options"""
        return self._simulation.handle().one_step_integrator().theta()

    def kineticEnergies(self, nsds):
        """(id, 1/2 v^T M v) of each system at the end of the step: the rigid
        ones (rotation included), then the FEM ones"""
        return self.handle().kinetic_energies(self._simulation.handle().current_step())

    def workOfForces(self, nsds):
        """(id, h f_theta . v_theta) of each system over the last step, as
        MoreauJeanOSI.computeWorkForces of the AOS kernel: f the total forces
        (fext, and - K q for a FEM system), theta and h of the integrator"""
        simulation = self._simulation.handle()
        return self.handle().work_of_forces(
            simulation.current_step(),
            self.integratorTheta(),
            simulation.time_discretization().h(),
        )

    def contactContactWork(
        self, nsds, output_contact_index_set, omega, tol=1e-8, gap_law=False, h=0.0
    ):
        # omega: the theta of the run options, unused: the theta-weighted
        # works are those of the integrator's theta (theta_dem for DEM).
        # gap_law and h, unused too: the scheme the integrator runs decides,
        # not the osi of the script (a --scheme of the siconos command line
        # changes it), and h is the integrator's
        simulation = self._simulation.handle()
        return self.handle().contact_work(
            simulation.current_step(),
            self.integratorTheta(),
            tol,
            int(simulation.one_step_integrator().scheme() in GAP_LAW_SCHEMES),
            simulation.time_discretization().h(),
        )


class SpaceFilterOptions:
    neighborhood_radius = 2.1
    min_radius = 0.5
    # z-order sort of the point sets every sort_frequency steps (0: never)
    sort_frequency = 100
    # the search finds pairs of body centres within neighborhood_radius, a
    # radius sized for the largest bodies: a pair gets an interaction only
    # when the gap between its bounding circles (disk radius, polytope
    # circumradius) is below contact_margin. None: every pair found.
    contact_margin = None

    def toJson(self):
        return json.dumps(self, default=lambda o: o.__dict__)
