# SPDX-FileCopyrightText: INRIA
#
# SPDX-License-Identifier: Apache-2.0
#
# Siconos is a program dedicated to modeling, simulation and control
# of non smooth dynamical systems.

"""Run a pre-configured Siconos "mechanics" HDF5 file."""

import bisect
import json
import numbers
import os
import shutil
import sys
from math import atan, atan2, cos, pi, sin, sqrt

import numpy as np
import scipy.constants
import siconos.io as sio

# Siconos imports
import siconos.io.mechanics_hdf5
import siconos.io.shape_collection
import siconos.io.svg
import siconos.io.vtkhdf

# Siconos Mechanics imports
# import siconos.mechanics.collision.tools as smc_tools
import siconos.mechanics
import siconos.mechanics.collision
import siconos.mechanics.fem
import siconos.mechanics.joints
import siconos.mechanics.quaternions
import siconos.modeling as sm
import siconos.nonsmooth_formulations
import siconos.nonsmooth_formulations as nsf
import siconos.numerics as sn
import siconos.simulation as simu
from siconos import integrators
from siconos.io.friction_contact_trace import FrictionContactTrace as FCTrace
from siconos.io.friction_contact_trace import GlobalFrictionContactTrace as GFCTrace
from siconos.io.friction_contact_trace import (
    GlobalRollingFrictionContactTrace as GRFCTrace,
)
from siconos.mechanics import czm


# rotation around the origin
def convex_hull_2d(points):
    """Convex hull of 2D points, counter-clockwise, collinear points dropped
    (Andrew's monotone chain)."""
    pts = sorted(set(map(tuple, np.asarray(points, dtype=float)[:, :2])))
    if len(pts) < 3:
        return np.array(pts)

    def cross(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])

    lower, upper = [], []
    for p in pts:
        while len(lower) >= 2 and cross(lower[-2], lower[-1], p) <= 0:
            lower.pop()
        lower.append(p)
    for p in reversed(pts):
        while len(upper) >= 2 and cross(upper[-2], upper[-1], p) <= 0:
            upper.pop()
        upper.append(p)
    return np.array(lower[:-1] + upper[:-1])


def polygon_mass_properties(vertices):
    """Area, area centroid and polar second moment of area about the
    centroid of a simple polygon (counter-clockwise vertices)."""
    v = np.asarray(vertices, dtype=float)
    x, y = v[:, 0], v[:, 1]
    xn, yn = np.roll(x, -1), np.roll(y, -1)
    cr = x * yn - xn * y
    area = 0.5 * cr.sum()
    cx = ((x + xn) * cr).sum() / (6 * area)
    cy = ((y + yn) * cr).sum() / (6 * area)
    j0 = ((x * x + x * xn + xn * xn + y * y + y * yn + yn * yn) * cr).sum() / 12
    return area, np.array([cx, cy]), j0 - area * (cx * cx + cy * cy)


def rotate_point(x, y, alpha):
    x_new = x * cos(alpha) - y * sin(alpha)
    y_new = x * sin(alpha) + y * cos(alpha)
    return x_new, y_new


def _relative_translation(translation, center_of_mass):
    """translation - center_of_mass, a translation of 2 values (2D contactor, kept
    as given by the writer) completed with z = 0."""

    def pad3(values):
        v = np.asarray(values, dtype=np.float64).ravel()
        return np.concatenate([v, np.zeros(3 - v.size)]) if v.size < 3 else v

    return pad3(translation) - pad3(center_of_mass)


def _addons_directory():
    """The directory of the addons of the run (as the siconos command: the one of the
    script, <script dir>/addons), else the working directory."""
    script = sys.argv[0] if sys.argv and sys.argv[0] else ""
    if script.endswith(".py") and os.path.isfile(script):
        return os.path.dirname(os.path.abspath(script))
    return os.getcwd()


def _addon_module(plugin_name, directory):
    """The addon addons.<plugin_name> (a pybind11 module built by the siconos command
    from <directory>/addons/<plugin_name>.cpp), None if it cannot be imported."""
    import importlib

    if directory not in sys.path:
        sys.path.insert(0, directory)
    importlib.invalidate_caches()
    try:
        return importlib.import_module(f"addons.{plugin_name}")
    except ImportError:
        return None


def _setter(obj, name):
    """The method name of obj, or the one of the same name in another case (the C++
    names in the files: setComputeFExtFunction for setComputeFextFunction)."""
    method = getattr(obj, name, None)
    if method is None:
        lower = name.lower()
        method = next((getattr(obj, n) for n in dir(obj) if n.lower() == lower), None)
    if method is None:
        raise AttributeError(f"{type(obj).__name__} has no method {name}")
    return method


class RunnerConfig:
    """A class to manage the backend and the default classes to be used

    This class allows you to configure the backend for the simulation.
    It supports three backends:
    - 'bullet' for Bullet Physics Engine
    - 'occ' for OpenCascade Geometry (occ)
    - 'native' for a native simulation
    - 'vnative' for a vectorized native simulation

    """

    def __init__(self, backend="bullet"):
        self.default_manager_class = None
        self.default_simulation_class = None
        self.default_body_class = None
        self.use_bullet = False
        self.backend = backend
        self.occ = None
        self.bullet = None
        self.set_backend(backend)

    def setup_default_classes(self):
        import siconos.mechanics

        have_bullet = siconos.mechanics.have_bullet
        have_occ = siconos.mechanics.have_occ
        # reset what a previous backend may have set (set_backend after the constructor)
        self.use_bullet = False
        self.occ = None
        self.bullet = None
        if self.backend == "bullet" and have_bullet:
            import siconos.mechanics.collision.bullet

            self.default_simulation_class = siconos.simulation.TimeStepping
            self.default_body_class = siconos.mechanics.collision.RigidBodyDS
            self.bullet = siconos.mechanics.collision.bullet

            def bullet_manager(bullet_options):
                if bullet_options is None:
                    bullet_options = self.bullet.SiconosBulletOptions()
                return self.bullet.SiconosBulletCollisionManager(bullet_options)

            self.default_manager_class = bullet_manager
            self.use_bullet = have_bullet
        elif self.backend == "occ" and have_occ:
            from siconos.mechanics import occ

            self.occ = occ
            self.default_manager_class = lambda options: occ.OccSpaceFilter()
            self.default_simulation_class = occ.OccTimeStepping
            self.default_body_class = occ.OccBody
        elif self.backend == "native":

            def native_manager(options):
                sp = siconos.mechanics.collision.SpaceFilter()
                sp.setBBoxfactor(3)
                sp.setCellsize(6)
                return sp

            self.default_manager_class = native_manager
            self.default_simulation_class = siconos.simulation.TimeStepping
            self.default_body_class = siconos.mechanics.collision.RigidBodyDS

        elif self.backend == "vnative":
            global sm
            global sio
            global nsf
            # global simu
            import nonos as vkernel
            import nonos.bridge as nsf
            import nonos.bridge as sio
            import nonos.bridge as sm

            self.use_bullet = False
            sm.Stored.setStorage(vkernel.disks.make_storage())
            self.default_manager_class = sio.SpaceFilter
            self.default_simulation_class = sio.Simulation
            self.default_body_class = sio.Body
            self.default_bodies_class = sio.Bodies
            self.default_polytope_bodies_class = sio.PolytopeBodies

        else:
            raise RuntimeError(f"Unavailable chosen backend {self.backend}")

    def set_backend(self, b):
        self.backend = b
        self.setup_default_classes()


class MechanicsHdf5Runner_run_options(dict):
    def __init__(self):
        d = {}
        self._d_comment = {}

        self._valid_options_keys = []

        def create_option(d, key, type_t, default, info):
            self._valid_options_keys.append(key)

            d[key] = default
            self._d_comment[key] = {}
            self._d_comment[key]["type"] = type_t
            self._d_comment[key]["default"] = default
            self._d_comment[key]["info"] = info

        create_option(
            d, "t0", "real, optional", 0.0, """initial time of the simulation"""
        )
        create_option(
            d, "T", "real, optional", 10.0, """final time of the simulation"""
        )

        create_option(d, "h", "real, optional", 5e-4, """time-step size""")
        create_option(
            d,
            "theta",
            "real, optional",
            0.50001,
            """theta parameter for Moreau-Jean one-step integrator in [0,1] """,
        )
        create_option(
            d,
            "gamma",
            "real, optional",
            None,
            """gamma parameter for Moreau-Jean one-step integrator OSI  """,
        )
        create_option(
            d,
            "set_external_forces",
            "python function, optional",
            None,
            """ if None, set to self.apply_gravity
                      function used to apply forces onto the body with signature :
                      def funcname(body):
                      ...
                      with body  a siconos Body (siconos.SecondOrderDS) """,
        )
        create_option(
            d,
            "gravity_scale",
            "real, optional",
            1.0,
            """ scaling factor for the gravity.
                      1.     for meters (default).
                      1./100 for centimeters.
                      This parameter may be needed for small
                      objects because of Bullet collision margin (0.04). """,
        )

        create_option(
            d,
            "bullet_options",
            "?, optional",
            None,
            """set of options for the interaction manager (e.g. SiconosBulletOptions)""",
        )

        create_option(
            d,
            "vnative_options",
            "?, optional",
            None,
            """set of options for the vnative backend""",
        )

        create_option(
            d,
            "multipoints_iterations",
            "boolean, optional",
            None,
            """if true use bullet "multipoint iterations (Obsolete)""",
        )

        create_option(
            d,
            "time_stepping",
            "siconos.kernel.Simulation, optional",
            None,
            "a siconos simulation type instance",
        )
        create_option(
            d,
            "interaction_manager",
            "SiconosCollisionManager, optional",
            None,
            """ user-defined interaction handler (e.g. from Bullet)
                      (depends on the backend, e.g. Bullet or OCC).
                      Warning: overwrite the value
                      provided during MechanicsHdf5Runner init.""",
        )

        # default hook options
        create_option(d, "start_run_iteration_hook", "", None, """ """)
        create_option(d, "before_next_step_iteration_hook", "", None, """ """)
        create_option(d, "end_run_iteration_hook", "", None, """ """)
        create_option(d, "controller", "", None, """ """)

        # create_optionaln(d,
        #                      "body_class",
        #                      "siconos.mechanics.RigidBodyDS, optional",
        #                      None,
        #                      """ class used for body definition (e.g. RigidBodyDS)""")
        # create_option(d,
        #                      "shape_class",
        #                      "?, optional",
        #                      None,
        #                      """class used for shape definition (e.g. occ.OccContactShape)""")
        # create_option(d,
        #                      "face_class",
        #                      "?, optional",
        #                      None,
        #                      """ class used for face definition (e.g. occ.OccContactFace)
        #                            occ only?""")
        # create_option(d,
        #                      "edge_class",
        #                      "?, optional",
        #                      None,
        #                      """ class used for edge definition (e.g. occ.OccContactEdge)
        #                            occ only?""")

        # default osi options
        create_option(
            d,
            "osi",
            "integrators.OneStepIntegrator, optional",
            integrators.MoreauJeanOSI,
            "class type used to describe one-step integration",
        )
        create_option(
            d,
            "constraint_activation_threshold",
            "real, optional",
            None,
            """threshold under which constraint is assume to be active.
                      if None, default value is taken as default value of osi class""",
        )
        create_option(
            d,
            "constraint_activation_threshold_velocity",
            "real, optional",
            None,
            """threshold under which constraint is assume to be active at the veloicity level.
                      if None, default value is taken as default value of osi class """,
        )
        create_option(
            d,
            "activate_with_negative_relative_velocity",
            "real, optional",
            None,
            """ activate constraints at the velocity level only if the relative velocity is negative
                      if None, default value is taken as default value of osi class """,
        )
        create_option(
            d,
            "projection_itermax",
            "int, optional",
            20,
            """ max number of iteration for projection
                      (only for TimeSteppingDirectProjection) """,
        )
        create_option(
            d,
            "projection_tolerance",
            "real, optional",
            1e-8,
            """ tolerance for the violation of the equality constraints at the  position level
                      (only for TimeSteppingDirectProjection)""",
        )
        create_option(
            d,
            "projection_tolerance_unilateral",
            "real, optional",
            1e-8,
            """ tolerance for the violation of the unilateral constraints at the  position level
                      (only for TimeSteppingDirectProjection) """,
        )

        # default Newton solve options
        create_option(
            d,
            "Newton_options",
            "siconos.simulation.TYPE, optional",
            siconos.simulation.NONLINEAR,
            """simu.TimeStepping options to control the Newton loop
                      possible values : LINEAR, LINEAR_IMPLICIT, NONLINEAR, NONLINEAR_FULL""",
        )
        create_option(
            d,
            "Newton_max_iter",
            "int, optional",
            20,
            """maximum number of iterations allowed for the Newton method""",
        )
        create_option(
            d,
            "Newton_tolerance",
            "real, optional",
            1e-10,
            """ required tolerance for the Newton method""",
        )
        create_option(
            d,
            "Newton_warning_on_nonconvergence",
            "boolean, optional",
            True,
            """ display a warning if the Newton method does not converge""",
        )
        create_option(
            d,
            "Warning_nonsmooth_solver",
            "boolean, optional",
            True,
            """ display a warning if the nonsmooth does not converge""",
        )
        create_option(
            d,
            "display_Newton_convergence",
            "boolean, optional",
            False,
            """ display the information about the convergence of the Newton method""",
        )
        create_option(
            d,
            "skip_last_update_output",
            "boolean, optional",
            False,
            """ Skip the computation of the last update of the output (kinematic contact variable)
                      in order to save time""",
        )
        create_option(
            d,
            "skip_last_update_input",
            "boolean, optional",
            False,
            """ Skip the computation of the last update of the input (contact reaction variable)
                      in order to save time""",
        )
        create_option(
            d,
            "skip_reset_lambdas",
            "boolean, optional",
            False,
            """ Skip the reset to 0.0 of the input (contact reaction variable) """,
        )

        # default osnpb options
        create_option(
            d,
            "solver_options",
            "numerics.SolverOptions, optional",
            None,
            """ SolverOptions for siconos.numerics solvers
                      we advice to create it with  siconos.numerics.solver_options_create
                      if solver_option is None, we leave siconos/numerics choosing the default option
                      (see numerics solvers documentation for details)""",
        )
        create_option(
            d,
            "solver_options_pos",
            "numerics.SolverOptions, optional",
            None,
            """ SolverOptions for siconos.numerics solvers at the poistion level
                      we advice to create it with  siconos.numerics.solver_options_create
                      if solver_option is None, we leave siconos/numerics choosing the default option
                      (see numerics solvers documentation for details)""",
        )

        create_option(
            d,
            "osnspb_max_size",
            "int, optional",
            0,
            """  estimation of the maximum number of dynamical systems taken into account.
                      Useful for memory pre-allocations and optimisation.
                      if equal to 0, it will be set to
                      simulation().nonSmoothDynamicalSystem().topology().numberOfConstraints() """,
        )
        create_option(
            d,
            "osns_assembly_type",
            "siconos.nonsmooth_formulations.TYPE, optional",
            None,
            """  Assembly method for the Delassus operator. Possible value are:
                      siconos.nonsmooth_formulations.REDUCED_BLOCK, GLOBAL,
                      REDUCED_DIRECT, GLOBAL_REDUCED.
                      if None, the osnspb uses thd default assembly type defined in LinearONSS.hpp""",
        )

        d["friction_contact_trace_params"] = None
        create_option(
            d,
            "friction_contact_trace_params",
            "FrictionContactTraceParams instance, optional",
            None,
            """  """,
        )

        # default output options
        create_option(
            d,
            "output_frequency",
            "int, optional",
            None,
            """ log and screen outputs frequency
                      The initial step (k=0) and the first step (k=1) are always written in hdf5 file.
                      if None set equal to 1. set equal to 0 to cancel output""",
        )
        create_option(
            d,
            "output_backup",
            "boolean, optional",
            False,
            """ if True, make a backup of the output (hdf5 file)""",
        )
        create_option(
            d, "output_backup_frequency", "int, optional", None, """ backup frequency"""
        )
        create_option(
            d,
            "output_contact_index_set",
            "int, optional",
            1,
            """ index set level for outputting contact info
                      1: only the contact active at the velocity level are written
                      0: all contact are written""",
        )
        create_option(
            d,
            "output_contact_forces",
            "boolean, optional",
            True,
            """if True, the contact forces are written in the hdf5 file  """,
        )
        create_option(
            d,
            "output_contact_info",
            "boolean, optional",
            True,
            """if True, the contact information are written in the hdf5 file.
                      it mainly contains for each contact, the bodies involved in the contact.""",
        )

        create_option(
            d,
            "output_contact_work",
            "boolean, optional",
            True,
            """if True, the contact work is computed and are written in the hdf5 file""",
        )
        create_option(
            d,
            "output_energy_work",
            "boolean, optional",
            False,
            """if True, the kinetic and work for each bodies are computed
                and written in the hdf5 file""",
        )
        create_option(
            d,
            "output_contact_internal_variables",
            "boolean, optional",
            True,
            """if True, the contact internal variables are written in the hdf5 file  """,
        )
        create_option(
            d,
            "output_format",
            "string, optional",
            "siconos",
            """output format of the bodies (positions, orientations, velocities)
                      'siconos': the dynamic and velocities tables of the hdf5 file
                      'vtkhdf': a transient VTKHDF file <io_filename>.vtkhdf,
                       readable by ParaView, instead of these tables
                      'both': both of them""",
        )
        create_option(
            d,
            "output_vtkhdf_disks",
            "boolean, optional",
            False,
            """if True, the ParaView state of the VTKHDF output draws the
                      bodies as disks (BODIES_AS_DISKS), much lighter than
                      their shapes for the large cases""",
        )
        create_option(
            d,
            "svg_output",
            "string or list, optional",
            None,
            """SVG pictures of the scene (2D) at these times, "0.5,1.0":
                      a value with a decimal point is a time, an int a
                      simulation step number; the step at or before each
                      time is drawn, in <io_filename>_svg_<time>.svg (see
                      siconos.io.svg and the siconos_svg converter)""",
        )
        create_option(
            d,
            "svg_options",
            "dict, optional",
            None,
            """the options of the SVG pictures (siconos.io.svg.Picture:
                      mode, arrows, chains, cones, scale, colour,
                      material_sides, labels) and of the run: directory,
                      coulomb (the Coulomb plot of each picture), animate
                      and strobe (of the output steps, written at the end
                      of the run), window (t0, t1: their output steps),
                      uniform, discrete, speed, controls""",
        )

        # default verbose and debug  options
        create_option(
            d,
            "verbose",
            "boolean, optional",
            True,
            """if true, print current step information""",
        )
        create_option(
            d,
            "verbose_progress",
            "boolean, optional",
            True,
            """if true, print the number of step""",
        )
        create_option(
            d,
            "numerics_verbose",
            "boolean, optional",
            False,
            """if true, activate numerics verbosity """,
        )
        create_option(
            d,
            "numerics_verbose_level",
            "int, optional",
            0,
            """numerics verbosity level""",
        )
        create_option(
            d,
            "violation_verbose",
            "boolean, optional",
            False,
            """if true, print info about contact violation """,
        )

        create_option(
            d,
            "with_timer",
            "boolean, optional",
            False,
            """if true, use a timer for log output in std::output and hdf5""",
        )
        create_option(
            d,
            "with_timer_output_at_the_end",
            "boolean, optional",
            True,
            """ if True, we store the timers into a dict and output it in hdf5 at the end
                      fastest method but need to complete the simulation""",
        )

        create_option(
            d,
            "explode_computeOneStep_in_python",
            "boolean, optional",
            False,
            """ if True, the ComputeOneStep function of siconos.TimeStepping is exploded
                      in a python version in order to add more log/trace during Newton loop. """,
        )

        create_option(
            d,
            "explode_computeOneStepNSProblem_in_python",
            "boolean, optional",
            False,
            """ if True, the ComputeOneStepNSProblem function of siconos.OneStepProblem is exploded
                     in a python version in order to add more log/trace during Newton loop. """,
        )
        create_option(
            d,
            "exit_tolerance",
            "boolean, optional",
            False,
            """ if True, the simulation run exits if the tolerance is not reached """,
        )

        super(self.__class__, self).__init__(d)

    def display(self):
        def print_comment(d_comment_item):
            if d_comment_item is None:
                print("  | no info on this option ")
            else:
                for k in d_comment_item:
                    print(f"  |   {k}: {d_comment_item[k]}")

        print("display run options")
        print("{} = {}".format("option", "value"))
        for k in self.keys():
            print(f"{k} = {self[k]}")
            print_comment(self._d_comment.get(k))

    def check_valid_run_options(self):
        if self.get("explode_Newton_solve") is not None:
            msg = "run_options.check_valid_run_options():"
            msg += "explode_Newton_solve option is obsolete."
            msg += " Use instead explode_computeOneStep_in_python"
            raise RuntimeError(msg)

        if self.get("explode_computeOneStep") is not None:
            msg = "run_options.check_valid_run_options():"
            msg += "explode_computeOneStep option is obsolete."
            msg += "Use instead explode_computeOneStepNSProblem_in_python"
            raise RuntimeError(msg)

        for k in self.keys():
            if k not in self._valid_options_keys:
                msg = (
                    "run_options.check_valid_run_options() : the key "
                    + str(k)
                    + " in run_options dictionnary is not a valid key"
                )
                raise RuntimeError(msg)


class MechanicsHdf5Runner(siconos.io.mechanics_hdf5.MechanicsHdf5):
    """a Hdf5 context manager that reads the translations and
    orientations of collision objects from hdf5 file

    It provides functions to output translations and orientations in
    the same file during simulation (output is done by default in
    pos.dat)

    Parameters
    ----------
    io_filename: string, optional
         hdf5 file name, default = <caller>.hdf5, caller being the name
         without ext of the file that instanciates the Runner.
     mode: string, optional
         h5 mode (w, r, append), default = 'w'
     interaction_manager: SiconosCollisionManager, optional
         user-defined interaction handler (e.g. from Bullet), default=None
     nsds: siconos::modeling::NonSmoothDynamicalSystem, optional
         default = None
     simulation: Simulation, optional
         default = None
     osi: OneStepIntegrator, optional
         default = None
     shape_filename: string
         vtk file describing a mesh, default = None
     set_external_forces: python function, optional
         function used to apply forces onto the body.
         Must be :

         def funcname(body)

         body being a siconos Body (DS)
         Default : apply gravity forces.
     gravity_scale: real, optional
         multiplication factor for the gravity.
         1.     for meters (default).
         1./100 for centimeters.
         This parameter may be needed for small
         objects because of Bullet collision margin.
     collision_margin: real number, optional
         tolerance for collision, default = None (0.04 in Shape builder)
     use_compression: boolean, optional
         true to use compression for h5 file, default=False
     output_domains: boolean, optional
         if trueoutputs info regarding contact point domains
         default=False
     verbose: boolean, optional
        default=True

    """

    def __init__(
        self,
        config=None,
        io_filename=None,
        io_filename_backup=None,
        mode="w",
        interaction_manager=None,
        nsds=None,
        simulation=None,
        osi=None,
        shape_filename=None,
        set_external_forces=None,
        gravity_scale=None,
        collision_margin=None,
        use_compression=False,
        output_domains=False,
        verbose=True,
    ):
        super().__init__(
            io_filename,
            mode,
            io_filename_backup,
            use_compression,
            output_domains,
            verbose,
        )
        if config is None:
            config = RunnerConfig()  # default backend is Bullet
        self.config = config
        self._interman = interaction_manager
        self._nsds = nsds
        self._simulation = simulation
        self._osi = osi
        self._osnspb = None
        self._static = {}
        self._shape = None
        self._occ_contactors = {}
        self._io = sio.MechanicsIO()
        self._set_external_forces = set_external_forces
        self._shape_filename = shape_filename
        self._number_of_shapes = 0
        self._number_of_permanent_interactions = 0
        self._number_of_dynamic_objects = 0
        self._number_of_static_objects = 0
        self._gravity_scale = gravity_scale
        self._collision_margin = collision_margin
        self._output_frequency = 1
        self._output_backup_frequency = 1
        self._scheduled_births = []
        self._scheduled_deaths = []
        self._births = {}
        self._deaths = {}
        self._initializing = True
        self._output_contact_index_set = 1
        self._output_format = "siconos"
        self._vtkhdf_writer = None
        self._vtkhdf_append = False
        self._vtkhdf_shapes = None
        self._vtkhdf_static_writer = None
        self._vtkhdf_contacts_writer = None
        self._vtkhdf_fem_writer = None
        self._svg = None
        self._svg_scheme_given = False
        self._static_rows = slice(0, 0)
        self._start_run_iteration_hook = None
        self._end_run_iteration_hook = None
        self._before_next_step_iteration_hook = None
        self._ds_positions = None
        self._ds_boundary_conditions = {}
        self._time_stepping_class = None
        self._k = None
        self._k0 = None
        self._q0 = []
        self._v0 = []
        self.fext = []
        self.weight = []
        self._timing = {}

        if self.config.backend == "vnative":
            self.get_io_array = lambda array: array
        else:
            self.get_io_array = lambda array: array.transpose()

    def __enter__(self):
        super().__enter__()

        if self._gravity_scale is None:
            self._gravity_scale = 1  # 1 => m, 1/100. => cm

        if self._set_external_forces is None:
            self._set_external_forces = self.apply_gravity

        # -- Build shape collection and save it in self._shape
        if self._shape_filename is None:
            shape_collection_ref = self
        else:
            shape_collection_ref = self._shape_filename

        # Note FP: I can't find an example using vtk file for shape_filename and I can not
        # understant how it can work. To be reviewed.
        self._shape = siconos.io.shape_collection.ShapeCollection(
            io=shape_collection_ref,
            collision_margin=self._collision_margin,
            backend=self.config.backend,
        )
        self.print_verbose(
            f"Start Mechanics Runner - Backend: {self.config.backend} - Mode: {self._mode}\n"
        )
        return self

    def log(self, fun, with_timer=False, after=True, already_done=False):
        if with_timer:
            t = siconos.io.tools.Timer()

            def logged(*args):
                if not already_done:
                    t.update()
                    if not after:
                        print(
                            f"[io.mechanics] |-->start {fun.__name__:42s} ...",
                            flush=True,
                        )

                    output = fun(*args)
                    endt = t.elapsed()

                    if not after:
                        print(
                            f"[io.mechanics] |-->end {fun.__name__:44s} .... {endt:6.2e} s",
                            flush=True,
                        )
                    else:
                        print(f"[io.mechanics] | {fun.__name__:50s} .... {endt:6.2e} s")
                else:
                    output, endt = fun(*args)

                # timing in hdf5
                if self._run_options["with_timer_output_at_the_end"]:
                    # we store timing in a dictionnary
                    if self._timing.get(fun.__name__) is None:
                        self._timing[fun.__name__] = [endt]
                    else:
                        self._timing[fun.__name__].append(endt)
                else:
                    # we store timing in hdf5
                    siconos.io.mechanics_hdf5.group(self.log_data(), fun.__name__)
                    siconos.io.mechanics_hdf5.add_line(
                        siconos.io.mechanics_hdf5.data(
                            self.log_data()[fun.__name__], "timing", 1
                        ),
                        endt,
                    )
                    if isinstance(output, numbers.Number):
                        siconos.io.mechanics_hdf5.add_line(
                            siconos.io.mechanics_hdf5.data(
                                self.log_data()[fun.__name__], "value", 1
                            ),
                            float(output),
                        )
                return output

            return logged
        else:

            def silent(*args):
                output = fun(*args)
                return output

            return silent

    def apply_gravity(self, body):
        g = scipy.constants.g / self._gravity_scale
        if hasattr(body, "scalarMass"):
            scalar_mass = body.scalarMass
        elif hasattr(body, "getMassValue"):
            scalar_mass = body.getMassValue()
        else:
            raise RuntimeError(f"Can't get mass value for this kind of DS {type(body)}")
        if self._dimension == 3:
            weight = [0, 0, -scalar_mass * g]
        elif self._dimension == 2:
            weight = [0, -scalar_mass * g, 0.0]
        self.weight.append(np.array(weight, dtype=np.float64))
        body.setConstantFext(self.weight[-1], siconos.modeling.alias_t)

    def import_nonsmooth_law(self, name):
        if self._interman is not None:
            self.print_verbose("Import nonsmooth law name:", name)
            self.print_verbose(
                "              type: {} ".format(
                    self._format_adaptor["nslaws"][name].attrs["type"]
                )
            )
            if hasattr(sm, self._format_adaptor["nslaws"][name].attrs["type"]):
                nslawClass = getattr(
                    sm, self._format_adaptor["nslaws"][name].attrs["type"]
                )
            elif hasattr(czm, self._format_adaptor["nslaws"][name].attrs["type"]):
                nslawClass = getattr(
                    czm, self._format_adaptor["nslaws"][name].attrs["type"]
                )
            else:
                raise RuntimeError("The nonsmoothlaw is not found is siconos")

            if (
                nslawClass == sm.NewtonImpactFrictionNSL
                or nslawClass == sm.FremondImpactFrictionNSL
            ):
                nslaw = nslawClass(
                    float(self._format_adaptor["nslaws"][name].attrs["e"]),
                    0.0,
                    float(self._format_adaptor["nslaws"][name].attrs["mu"]),
                    self._dimension,
                )
            elif nslawClass == sm.NewtonImpactRollingFrictionNSL:
                if self._dimension == 3:
                    nslaw = nslawClass(
                        float(self._format_adaptor["nslaws"][name].attrs["e"]),
                        0.0,
                        float(self._format_adaptor["nslaws"][name].attrs["mu"]),
                        float(self._format_adaptor["nslaws"][name].attrs["mu_r"]),
                        5,
                    )
                elif self._dimension == 2:
                    nslaw = nslawClass(
                        float(self._format_adaptor["nslaws"][name].attrs["e"]),
                        0.0,
                        float(self._format_adaptor["nslaws"][name].attrs["mu"]),
                        float(self._format_adaptor["nslaws"][name].attrs["mu_r"]),
                        3,
                    )
            elif nslawClass == sm.NewtonImpactNSL:
                nslaw = nslawClass(
                    float(self._format_adaptor["nslaws"][name].attrs["e"])
                )
            elif nslawClass == sm.RelayNSL:
                nslaw = nslawClass(
                    int(self._format_adaptor["nslaws"][name].attrs["size"]),
                    float(self._format_adaptor["nslaws"][name].attrs["lb"]),
                    float(self._format_adaptor["nslaws"][name].attrs["ub"]),
                )
            elif nslawClass == czm.BinaryCohesiveNSL:
                nslaw = nslawClass(
                    float(self._format_adaptor["nslaws"][name].attrs["e"]),
                    0.0,
                    float(self._format_adaptor["nslaws"][name].attrs["mu"]),
                    float(self._format_adaptor["nslaws"][name].attrs["sigma_c"]),
                    float(self._format_adaptor["nslaws"][name].attrs["delta_c"]),
                    3,
                    float(self._format_adaptor["nslaws"][name].attrs.get("gamma", 1.0)),
                )
            if not nslaw:
                raise AssertionError("no nslaw")
            # assert(nslaw)
            self._nslaws[name] = nslaw
            gid1 = int(self._format_adaptor["nslaws"][name].attrs["gid1"])
            gid2 = int(self._format_adaptor["nslaws"][name].attrs["gid2"])
            if gid1 >= 0 and gid2 >= 0:
                self._interman.insertNonSmoothLaw(nslaw, gid1, gid2)

    def fem_restart_state(self, ds_id, q0, v0):
        """The state (q, v) of the FEM body ds_id: on a cold restart, q0 plus
        the displacement and the velocity of the last output step of the
        file (fem_displacements_, fem_velocities_, through fem_dof_indices_);
        else (q0, v0)."""
        names = [
            f"fem_{what}_{ds_id}"
            for what in ("displacements", "velocities", "dof_indices")
        ]
        rows = self._data.get(names[0]) if self._data is not None else None
        if rows is None or rows.shape[0] == 0:
            return q0, v0
        if any(name not in self._data for name in names[1:]):
            siconos.io.tools.warn(
                f"FEM body {ds_id}: no {names[1]} or {names[2]} in the file, "
                "it restarts from its initial state"
            )
            return q0, v0
        dofs = self._data[names[2]][:]
        q = np.array(q0, dtype=np.float64)
        v = np.zeros_like(q)
        q[dofs] += rows[-1, 2:]
        v[dofs] = self._data[names[1]][-1, 2:]
        self.print_verbose(
            f"FEM body {ds_id}: restart from its state at t = {rows[-1, 0]:g}"
        )
        return q, v

    def import_native_object(
        self,
        name,
        translation,
        orientation,
        velocity,
        contactors,
        material,
        boundary_conditions,
        nodal_forces,
        mass,
        given_inertia,
        body_class,
        shape_class,
        birth=False,
        number=None,
    ):
        if material is None and mass is None:
            # a static object
            # for native only plans
            self._static[name] = {
                "number": number,
                "origin": translation,
                "orientation": orientation,
            }

            ctor = contactors[0]

            bdy = None
            # only one contactor
            if self._shape.attributes(ctor.shape_name)["primitive"] == "Line":
                a = self._shape._io.shapes()[ctor.shape_name][:][0][0]
                b = self._shape._io.shapes()[ctor.shape_name][:][0][1]
                c = self._shape._io.shapes()[ctor.shape_name][:][0][2]

                if self.config.backend == "vnative":
                    bdy = self._interman.insertLine(a, b, c, number=number)
                else:
                    # the SpaceFilter of the native backend takes no number
                    bdy = self._interman.insertLine(a, b, c)
            elif self._shape.attributes(ctor.shape_name)["primitive"] == "Segment":
                x10 = self._shape._io.shapes()[ctor.shape_name][:][0][0]
                y10 = self._shape._io.shapes()[ctor.shape_name][:][0][1]
                x20 = self._shape._io.shapes()[ctor.shape_name][:][0][2]
                y20 = self._shape._io.shapes()[ctor.shape_name][:][0][3]

                alpha = orientation[0]  # 2D

                x1a, y1a = rotate_point(x10, y10, alpha)
                x2a, y2a = rotate_point(x20, y20, alpha)

                tx = translation[0]
                ty = translation[1]

                x1 = x1a + tx
                y1 = y1a + ty
                x2 = x2a + tx
                y2 = y2a + ty

                bdy = self._interman.insertSegment(
                    x1, y1, x2, y2, ctor.collision_group, number=number
                )
            elif self._shape.attributes(ctor.shape_name)["primitive"] == "Box2d":
                thickness = self._shape._io.shapes()[ctor.shape_name][:][0][0]
                size = self._shape._io.shapes()[ctor.shape_name][:][0][1]

                # insert 4 segments
                xa0 = -thickness / 2
                xb0 = thickness / 2
                ya0 = -size / 2
                yb0 = size / 2

                alpha = orientation[0]  # 2D

                x1a = xa0
                y1a = ya0  # bottom left
                x2a = xa0
                y2a = yb0  # top left
                x3a = xb0
                y3a = yb0  # top right
                x4a = xb0
                y4a = ya0  # bottom right

                x1r, y1r = rotate_point(x1a, y1a, alpha)
                x2r, y2r = rotate_point(x2a, y2a, alpha)
                x3r, y3r = rotate_point(x3a, y3a, alpha)
                x4r, y4r = rotate_point(x4a, y4a, alpha)

                tx = translation[0]
                ty = translation[1]

                x1 = x1r + tx
                y1 = y1r + ty
                x2 = x2r + tx
                y2 = y2r + ty
                x3 = x3r + tx
                y3 = y3r + ty
                x4 = x4r + tx
                y4 = y4r + ty

                s1 = self._interman.insertSegment(
                    x1, y1, x2, y2, ctor.collision_group, number=number
                )
                s2 = self._interman.insertSegment(
                    x2, y2, x3, y3, ctor.collision_group, number=number
                )
                s3 = self._interman.insertSegment(
                    x3, y3, x4, y4, ctor.collision_group, number=number
                )
                s4 = self._interman.insertSegment(
                    x4, y4, x1, y1, ctor.collision_group, number=number
                )

                bdy = [s1, s2, s3, s4]

            elif self._shape.attributes(ctor.shape_name)["primitive"] == "Disk":
                r = self._shape._io.shapes()[ctor.shape_name][:][0][0]
                bdy = self._interman.insertTranslatedDisk(
                    r, translation, ctor.collision_group, number=number
                )
            else:
                self.print_verbose(
                    "unknown primitive:{}".format(
                        self._shape.attributes(ctor.shape_name)["primitive"]
                    )
                )
                raise RuntimeError("unknown primitive")
            body = bdy
            flag = "static"
        else:
            # a dynamic object
            # just one contactor
            ctor = contactors[0]
            # shape = self._shape.get(ctor.shape_name)
            # attrs = self._shape.attributes(ctor.shape_name)
            if self.config.backend == "vnative":
                body_class = self.config.default_body_class
                if self._shape.attributes(ctor.shape_name)["type"] == "msh":
                    # a gmsh mesh
                    mesh_data = self._shape._io.shapes()[ctor.shape_name][:][0].decode(
                        "utf-8"
                    )
                    fem_material = siconos.mechanics.fem.Material(
                        material[0], material[1], material[2]
                    )
                    mesh = siconos.mechanics.fem.createMeshFromGMSH2(
                        mesh_data, is_filename=False
                    )
                    tags = siconos.mechanics.fem.default_tags
                    material_tag = tags[siconos.mechanics.fem.MeshTags.bulk_material]
                    materials = {material_tag: fem_material}
                    fesolid = siconos.mechanics.fem.FiniteElementLinearTIDS(
                        mesh, materials
                    )

                    if boundary_conditions is None:
                        # from mesh
                        # shape_name = contactors[0].shape_name
                        # shape_data = self._shape._io.shapes()[shape_name][:][0].decode(
                        #    "utf-8"
                        # )

                        # get global dof from bc node indices
                        boundary_conditions = siconos.io.tools.extract_bc_global_dofs(
                            fesolid, mesh_data
                        )

                    if boundary_conditions is not None:
                        fesolid.applyDirichletBoundaryConditions(
                            tags[siconos.mechanics.fem.MeshTags.boundary_conditions],
                            boundary_conditions,
                        )

                    if nodal_forces is None:
                        nodal_forces = [0, 0]  # need fext storage.

                    if nodal_forces is not None:
                        fesolid.applyNodalForces(
                            tags[siconos.mechanics.fem.MeshTags.applied_forces],
                            nodal_forces,
                        )

                    body = body_class()

                    contact_tag = 4  # msh tag contact convention

                    femodel = fesolid.FEModel()

                    # the contact segments, in the file order and orientation
                    # of the mesh lines, put in chain order: the
                    # chained_segment shape has n nodes for n - 1 segments,
                    # segment i from node i to node i + 1, a closed loop
                    # repeating its first node at the end
                    contact_vertices, segments = (
                        siconos.io.tools.chain_contact_segments(
                            femodel.getContactSegments(contact_tag)
                        )
                    )

                    # x dof -> coordinates of the node
                    dof_to_coord = {}
                    for node in femodel.nodes():
                        dofs = node.global_dof_index()
                        if len(dofs) >= 2:
                            dof_to_coord[dofs[0]] = (node.x(), node.y())

                    contact_nodes = np.array(
                        [[*dof_to_coord[v], 0.0] for v in contact_vertices],
                        dtype=np.float64,
                    ).reshape(-1, 3)

                    # the 4 dofs (x1, y1, x2, y2) of each segment, segment i
                    # at 4 i
                    global_indices = np.array(segments, dtype=np.uint64).flatten()

                    body.init_fem(
                        mesh_data,
                        fesolid,
                        contact_nodes,
                        global_indices,
                        ctor.collision_group,
                    )

                    body.handle().set_mass_matrix(fesolid.mass())
                    body.handle().set_k_matrix(fesolid.stiffnessMatrix())
                    q, velocity = self.fem_restart_state(
                        int(body.number()), fesolid.q(), fesolid.velocity()
                    )
                    body.handle().set_q(q)
                    body.handle().set_q0(fesolid.q())
                    body.handle().set_fext(fesolid.fext_vector())
                    body.handle().set_velocity(velocity)
                    body.handle().set_bc_velocities_0(boundary_conditions)

                elif self._shape.attributes(ctor.shape_name)["type"] == "convex":
                    # a 2D convex polygon (at most 16 vertices): a rigid
                    # body with a polytope shape
                    hull, area, polar = self.convex_shape_2d(ctor.shape_name)
                    if given_inertia is None:
                        inertia = mass * polar / area
                    else:
                        inertia = self.vnative_inertia(given_inertia)

                    initial_pos = np.concatenate([translation, orientation], axis=0)
                    self._q0.append(initial_pos.copy())
                    self._v0.append(velocity)

                    body = body_class()
                    body.init_polytope(
                        hull,
                        mass,
                        inertia,
                        self._q0[-1],
                        self._v0[-1],
                        ctor.collision_group,
                    )
                    self._set_external_forces(body)

                elif self._shape.attributes(ctor.shape_name)["primitive"] == "Disk":
                    initial_pos = np.concatenate([translation, orientation], axis=0)
                    self._q0.append(initial_pos.copy())
                    self._v0.append(velocity)

                    body = body_class()
                    radius = self._shape._io.shapes()[ctor.shape_name][:][0][0]
                    # the inertia of a uniform disk if not given
                    inertia = (
                        None
                        if given_inertia is None
                        else self.vnative_inertia(given_inertia)
                    )
                    body.init_disk(
                        radius,
                        mass,
                        self._q0[-1],
                        self._v0[-1],
                        ctor.collision_group,
                        inertia=inertia,
                    )
                    self._set_external_forces(body)
                else:
                    print("vnative body error!")
                    sys.exit(1)
            else:
                initial_pos = np.concatenate([translation, orientation], axis=0)
                self._q0.append(initial_pos.copy())
                self._v0.append(velocity)
                if self._shape.attributes(ctor.shape_name)["primitive"] == "Disk":
                    body_class = siconos.mechanics.collision.Disk
                elif self._shape.attributes(ctor.shape_name)["primitive"] == "Circle":
                    body_class = siconos.mechanics.collision.Circle
                radius = self._shape._io.shapes()[ctor.shape_name][:][0][0]
                body = body_class(radius, mass, self._q0[-1], self._v0[-1])
                self._set_external_forces(body)

            self._nsds.insertDynamicalSystem(body)
            if birth and self._verbose:
                self.print_verbose(
                    f"birth of body named {name}, translation {translation}, orientation {orientation}"
                )
            flag = "dynamic"

            if number is not None:
                body.setNumber(int(number))

        return body, flag

    def import_occ_object(
        self,
        name,
        translation,
        orientation,
        velocity,
        contactors,
        mass,
        given_inertia,
        body_class,
        shape_class,
        face_class,
        edge_class,
        birth=False,
        number=None,
    ):
        assert self.config.backend == "occ"

        if mass is None:
            # a static object
            body = None

            self._static[name] = {
                "number": number,
                "origin": translation,
                "orientation": orientation,
            }
            flag = "static"
        else:
            if not np.isscalar(mass) or mass <= 0:
                raise RuntimeError("Warning mass must be a positive scalar")

            if body_class is None:
                body_class = self.config.default_body_class

            # assert (given_inertia is not None)
            if given_inertia is None:
                raise AssertionError("given_inertia is  None")
            else:
                if np.shape(given_inertia) == (3,):
                    given_inertia = np.diag(given_inertia)
                elif np.shape(given_inertia) != (3, 3):
                    self.print_verbose("Wrong shape of inertia")
                inertia = np.asfortranarray(given_inertia, dtype=np.float64)

            body = body_class(
                np.concatenate([translation, orientation], axis=0),
                velocity,
                mass,
                inertia,
            )

            if number is not None:
                body.setNumber(int(number))
            flag = "dynamic"

        ref_shape = {
            ctor.instance_name: self.config.occ.OccContactShape(
                self._shape.get(
                    ctor.shape_name,
                    shape_class,
                    face_class,
                    edge_class,
                    new_instance=True,
                )
            )
            for ctor in contactors
        }

        ref_added = {}
        for contactor in contactors:
            contact_shape = None
            reference_shape = ref_shape[contactor.instance_name]
            self._keep.append(reference_shape)

            if hasattr(contactor, "contact_type"):
                if contactor.contact_type == "Face":
                    contact_shape = self.config.occ.OccContactFace(
                        reference_shape, contactor.contact_index
                    )

                elif contactor.contact_type == "Edge":
                    contact_shape = self.config.occ.OccContactEdge(
                        reference_shape, contactor.contact_index
                    )

            if contact_shape is not None:
                if name not in self._occ_contactors:
                    self._occ_contactors[name] = {}

                self._occ_contactors[name][contactor.instance_name] = contact_shape

                if body is not None:
                    body.addContactShape(
                        contact_shape,
                        contactor.translation,
                        contactor.orientation,
                        contactor.collision_group,
                    )

            if reference_shape not in ref_added:
                if body is not None:
                    body.addShape(
                        reference_shape,
                        contactor.translation,
                        contactor.orientation,
                    )
                else:
                    self.config.occ.occ_move(
                        reference_shape,
                        np.concatenate([contactor.translation, contactor.orientation]),
                    )
                ref_added[reference_shape] = True

        if body is not None:
            self._set_external_forces(body)

            # add the dynamical system to the non smooth
            # dynamical system
            self._nsds.insertDynamicalSystem(body)
            self._nsds.setName(body, str(name))

            if birth and self._verbose:
                self.print_verbose(
                    f"birth of body named {name}, translation {translation}, orientation {orientation}"
                )

        return body, flag

    def import_bullet_object(
        self,
        name,
        translation,
        orientation,
        velocity,
        contactors,
        mass,
        inertia,
        body_class,
        shape_class,
        birth=False,
        number=None,
    ):
        if body_class is None:
            body_class = self.config.default_body_class

        if self._dimension == 2:
            body_class = siconos.mechanics.collision.RigidBody2dDS

        if self._interman is not None and "input" in self._data:
            body = None
            # ---------------
            # a static object
            # ---------------
            if mass is None:
                cset = siconos.mechanics.collision.SiconosContactorSet()
                csetpos = np.concatenate([translation, orientation], axis=0)
                for c in contactors:
                    shp = self._shape.get(c.shape_name)
                    if type(shp) is siconos.io.shape_collection.NativeSegmentShape:
                        # segment -> box2d
                        # to ==> in mechanics_hdf5 at the declaration level
                        x1 = shp.params[0]
                        y1 = shp.params[1]
                        x2 = shp.params[2]
                        y2 = shp.params[3]
                        d = sqrt((x1 - x2) ** 2 + (y1 - y2) ** 2)
                        shp = siconos.mechanics.collision.SiconosBox2d(d, 1.0)
                        shp.setInsideMargin(0.01)
                        shp.setOutsideMargin(0.3)
                        trans = [(x1 + x2) / 2, (y1 + y2) / 2, 0.0]
                        c.translation = trans
                        if x2 != x1:
                            orien = atan((y2 - y1) / (x2 - x1))
                        else:
                            orien = pi / 2
                        c.orientation = [cos(orien / 2), 0, 0, sin(orien / 2)]
                        pos = np.concatenate([c.translation, c.orientation], axis=0)
                        cset.append(
                            siconos.mechanics.collision.SiconosContactor(
                                shp, pos, c.collision_group
                            )
                        )
                    else:
                        pos = np.concatenate([c.translation, c.orientation], axis=0)
                        cset.append(
                            siconos.mechanics.collision.SiconosContactor(
                                shp, pos, c.collision_group
                            )
                        )
                        self.print_verbose(
                            f"              Adding shape {c.shape_name} to static contactor",
                            "at relative position",
                            pos,
                        )
                staticBody = self._interman.addStaticBody(cset, csetpos, number)

                self._static[name] = {
                    "number": number,
                    "origin": translation,
                    "orientation": orientation,
                    "shape": shp,
                }
                # In the case of a static object, we return the staticBody and a flag
                # this will be used to remove the contactor if we have a time of death
                return staticBody, "static"

            # ---------------
            # a dynamic object
            # ---------------
            else:
                if not np.isscalar(mass) or mass <= 0:
                    self.print_verbose("Warning mass must be a positive scalar")
                inertia_ok = False
                initial_pos = np.concatenate([translation, orientation], axis=0)
                if self._dimension == 3:
                    if inertia is not None:
                        if np.shape(inertia) == (3,):
                            inertia = np.diag(inertia)
                        elif np.shape(inertia) != (3, 3):
                            self.print_verbose("Wrong shape of inertia")
                        inertia = np.asfortranarray(inertia, dtype=np.float64)
                        inertia_ok = True

                elif (
                    self._dimension == 2
                    and inertia is not None
                    and (
                        np.shape(inertia) == (1, 1)
                        or np.shape(inertia) == (1,)
                        or np.isscalar(inertia)
                    )
                ):
                    inertia_ok = True

                if inertia_ok:
                    if not inertia.flags["F_CONTIGUOUS"]:
                        inertia = inertia.copy(order="F")
                    assert inertia.flags["F_CONTIGUOUS"]
                    # create the dynamics object with mass and inertia
                    self._q0.append(initial_pos.copy())
                    self._v0.append(velocity)
                    body = body_class(self._q0[-1], self._v0[-1], mass, inertia)
                    body.setUseContactorInertia(False)
                else:
                    if inertia is not None:
                        if self._dimension == 3:
                            self.print_verbose(
                                f"**** Warning inertia for object named {name} does not have the"
                                f" correct shape: {np.shape(inertia)} instead of (3, 3) or (3,)"
                            )
                            self.print_verbose(
                                "**** Inertia will be computed with the shape"
                                " of the first contactor"
                            )
                        elif self._dimension == 2:
                            self.print_verbose(
                                f"**** Warning inertia for object named {name} does not have the"
                                f" correct shape: {np.shape(inertia)} instead of (1, 1) or (1,)"
                                "or scalar"
                            )
                            self.print_verbose(
                                "**** Inertia will be computed with the shape of"
                                " the first contactor"
                            )
                    if self._dimension == 3:
                        inertia = np.zeros((3, 3), order="F", dtype=np.float64)
                    elif self._dimension == 2:
                        inertia = np.zeros((1, 1), order="F", dtype=np.float64)
                    np.fill_diagonal(inertia, 1)
                    self._q0.append(initial_pos.copy())
                    self._v0.append(velocity)
                    body = body_class(self._q0[-1], self._v0[-1], mass, inertia)
                    body.setUseContactorInertia(True)

                # attributes of the body (not child datasets); the fext is set below,
                # after _set_external_forces, which would overwrite it
                body_attrs = self._format_adaptor["input"][name].attrs
                self.fext.append(body_attrs.get("fext", None))
                self_collide = body_attrs.get("allow_self_collide", None)
                if self_collide is not None:
                    body.setAllowSelfCollide(bool(self_collide))

                cset = siconos.mechanics.collision.SiconosContactorSet()
                for c in contactors:
                    shp = self._shape.get(c.shape_name)
                    pos = np.concatenate([c.translation, c.orientation], axis=0)
                    cset.append(
                        siconos.mechanics.collision.SiconosContactor(shp, pos, c.group)
                    )
                    self.print_verbose(
                        f"              Adding shape {c.shape_name} to dynamic contactor",
                        "at relative position",
                        pos,
                    )
                body.setContactors(cset)

            if body:
                # set id number
                if number is not None:
                    body.setNumber(int(number))

                # set external forces; the fext of the scene replaces them (as
                # setConstantFext: give the weight in it to keep it)
                self._set_external_forces(body)
                if self.fext[-1] is not None:
                    body.setConstantFext(self.fext[-1], siconos.modeling.alias_t)

                # add the dynamical system to the non smooth
                # dynamical system
                self._nsds.insertDynamicalSystem(body)
                self._nsds.setName(body, str(name))
            return body, "dynamic"

    def make_coupler_jointr(self, ds1_name, ds2_name, coupled, references):
        topo = self._nsds.topology()
        dof1, dof2, ratio = coupled[0, :]
        refds_name = None
        if len(references) > 0:
            joint1_name = references[0]
            joint1 = topo.getInteraction(str(joint1_name)).relation()
            joint2 = joint1
            joint1_ds1 = self.joints()[joint1_name].attrs["object1"]
            joint1_ds2 = self.joints()[joint1_name].attrs.get("object2", None)
        if len(references) > 1:
            joint2_name = references[1]
            joint2 = topo.getInteraction(str(joint2_name)).relation()
            joint2_ds1 = self.joints()[joint2_name].attrs["object1"]
            joint2_ds2 = self.joints()[joint2_name].attrs.get("object2", None)

            if len(references) > 2:
                refds_name = references[2]
            else:
                # if second joint provided but no reference, then
                # infer refds_name from the reference joints
                dss = {joint1_ds1, joint1_ds2, joint2_ds1, joint2_ds2}
                diff = list(dss.difference({ds1_name, ds2_name}))
                # there must be exactly one reference in common that
                # is not either of the DSs
                refds_name = diff[0]

        if refds_name:
            refds = topo.getDynamicalSystem(str(refds_name))

            # Determine reference indexes:
            # Assert if neither ds in reference joints is the
            # ref ds and that the other ds is ds1/ds2 as
            # appropriate.
            refidx1, refidx2 = 0, 0
            if joint1_ds1 == ds1_name:
                refidx1 = 1
                if joint1_ds2 != refds_name:
                    raise AssertionError("joint1_ds2 != refds_name")
                # assert(joint1_ds2 == refds_name)
            else:
                if joint1_ds1 != refds_name:
                    raise AssertionError("joint1_ds1 != refds_name")
                # assert(joint1_ds1 == refds_name)
                if joint1_ds2 != ds1_name:
                    raise AssertionError("joint1_ds2 != ds1_name")
                # assert(joint1_ds2 == ds1_name)
            if joint2_ds1 == ds2_name:
                refidx2 = 1
                if joint2_ds2 != refds_name:
                    raise AssertionError("joint2_ds2 != refds_name")
                # assert(joint2_ds2 == refds_name)
            else:
                # assert(joint2_ds1 == refds_name)
                if joint2_ds1 != refds_name:
                    raise AssertionError("joint2_ds1 != refds_name")
                # assert(joint2_ds2 == ds2_name)
                if joint2_ds2 != ds2_name:
                    raise AssertionError("joint2_ds2 != ds1_name")

            joint = siconos.mechanics.joints.CouplerJointR(
                joint1,
                int(dof1),
                joint2,
                int(dof2),
                ratio,
                refds,
                refidx1,
                refds,
                refidx2,
            )
        else:
            # otherwise we assume no reference, coupler is directly
            # between ds1 and ds2
            joint = siconos.mechanics.joints.CouplerJointR(
                joint1, int(dof1), joint2, int(dof2), ratio
            )
        return joint

    def import_joint(self, name):
        if self._interman is None:
            self.print_verbose(
                "Try to import joints but no interaction manager has been defined."
                " Nothing will be done."
            )
            return

        nsds = self._nsds
        topo = nsds.topology()

        # Read hdf file: ["data"]["joints"][name]
        joint_type = self.joints()[name].attrs["type"]
        joint_class = getattr(siconos.mechanics.joints, joint_type)
        absolute = bool(self.joints()[name].attrs.get("absolute", True))
        allow_self_collide = self.joints()[name].attrs.get("allow_self_collide", None)
        stops = self.joints()[name].attrs.get("stops", None)
        nslaws = self.joints()[name].attrs.get("nslaws", None)
        friction = self.joints()[name].attrs.get("friction", None)
        coupled = self.joints()[name].attrs.get("coupled", None)
        references = self.joints()[name].attrs.get("references", None)

        # work-around h5py unicode bug
        # https://github.com/h5py/h5py/issues/379
        if references is not None:
            references = [
                r.decode("utf-8") if isinstance(r, bytes) else r for r in references
            ]

        points = self.joints()[name].attrs.get("points", [])
        axes = self.joints()[name].attrs.get("axes", [])
        siconos.io.mechanics_hdf5.check_points_axes(name, joint_class, points, axes)

        ds1_name = self.joints()[name].attrs["object1"]
        ds1 = topo.getDynamicalSystem(ds1_name)
        ds2 = None

        if "object2" in self.joints()[name].attrs:
            ds2_name = self.joints()[name].attrs["object2"]
            ds2 = topo.getDynamicalSystem(ds2_name)

        if joint_class == siconos.mechanics.joints.CouplerJointR:
            # This case is a little different, handle it specially
            # assert(references is not None)
            # assert(np.shape(coupled) == (1, 3))
            if references is None:
                raise AssertionError("references is None")
            if np.shape(coupled) != (1, 3):
                raise AssertionError("np.shape(coupled) != (1, 3)")

            joint = self.make_coupler_jointr(ds1_name, ds2_name, coupled, references)
            coupled = None  # Skip the use for "coupled" below, to
            # install joint-local couplings

        else:
            # Generic NewtonEulerJointR interface
            joint = joint_class()
            for n, p in enumerate(points):
                p = np.asarray(p, dtype=np.float64)
                joint.setPoint(n, p)
            for n, a in enumerate(axes):
                a = np.asarray(a, dtype=np.float64)
                joint.setAxis(n, a)
            joint.setAbsolute(absolute)

        q1 = ds1.q()
        q2 = None if ds2 is None else ds2.q()

        joint.setBasePositions(q1, q2)

        if allow_self_collide is not None:
            joint.setAllowSelfCollide(bool(allow_self_collide))
        joint_nslaw = sm.EqualityConditionNSL(joint.numberOfConstraints())
        joint_inter = sm.Interaction(joint_nslaw, joint)
        self._nsds.link(joint_inter, ds1, ds2)
        nsds.setName(joint_inter, str(name))

        # Add a e=0 joint by default, otherwise user can specify
        # the impact law by name or a list of names for each axis.
        if stops is not None:
            if np.shape(stops)[1] != 3:
                raise AssertionError("np.shape(stops)[1] != 3")
            # assert np.shape(stops)[1] == 3, 'Joint stops shape must be (?, 3)'
            if nslaws is None:
                nslaws = [sm.NewtonImpactNSL(0.0)] * np.shape(stops)[0]
            elif isinstance(nslaws, bytes):
                nslaws = [self._nslaws[nslaws.decode("utf-8")]] * np.shape(stops)[0]
            elif isinstance(nslaws, str):
                nslaws = [self._nslaws[nslaws]] * np.shape(stops)[0]
            else:
                if np.shape(nslaws)[0] != np.shape(stops)[0]:
                    raise AssertionError("np.shape(nslaws)[0] != np.shape(stops)[0]")
                # assert(np.shape(nslaws)[0] == np.shape(stops)[0])
                nslaws = [self._nslaws[nsl] for nsl in nslaws]
            for n, (nsl, (axis, pos, _dir)) in enumerate(zip(nslaws, stops)):
                # "bool()" is needed because type of _dir is
                # numpy.bool_, which SWIG doesn't handle well.
                stop = siconos.mechanics.joints.JointStopR(
                    joint, pos, bool(_dir < 0), int(axis)
                )
                stop_inter = sm.Interaction(nsl, stop)
                self._nsds.link(stop_inter, ds1, ds2)
                nsdsname = f"{name}_stop{n}"
                nsds.setName(stop_inter, nsdsname)

        # The per-axis friction NSL, can be ''
        if friction is not None:
            if isinstance(friction, str):
                friction = [friction]
            elif isinstance(friction, bytes):
                friction = [friction.decode("utf-8")]
            else:
                friction = [
                    (f.decode("utf-8") if isinstance(f, bytes) else f) for f in friction
                ]
            for ax, fr_nslaw in enumerate(friction):
                if fr_nslaw == "":  # no None in hdf5, use empty string
                    continue  # instead for no NSL on an axis
                nslaw = self._nslaws[fr_nslaw]
                fr = siconos.mechanics.joints.JointFrictionR(joint, ax)
                fr_inter = sm.Interaction(nslaw, fr)
                self._nsds.link(fr_inter, ds1, ds2)
                nsdsname = f"{name}_friction{ax}"
                nsds.setName(fr_inter, nsdsname)

        # An array of tuples (dof1, dof2, ratio) specifies
        # coupling between a joint's DoFs (e.g., to turn a
        # cylindrical joint into a screw joint)
        if coupled is not None:
            if len(coupled.shape) == 1:
                coupled = np.array([coupled])
            if coupled.shape[1] != 3:
                raise AssertionError("coupled.shape[1] != 3")
            # assert(coupled.shape[1] == 3)
            for n, (dof1, dof2, ratio) in enumerate(coupled):
                cpl = siconos.mechanics.joints.CouplerJointR(
                    joint, int(dof1), joint, int(dof2), ratio
                )
                cpl.setBasePositions(q1, q2)
                cpl_inter = sm.Interaction(sm.EqualityConditionNSL(1), cpl)
                self._nsds.link(cpl_inter, ds1, ds2)
                nsdsname = f"{name}_coupler{n}"
                nsds.setName(cpl_inter, nsdsname)

    def import_boundary_conditions(self, name):
        if self._interman is not None:
            topo = self._nsds.topology()

            bc_type = self.boundary_conditions()[name].attrs["type"]
            bc_class = getattr(sm, bc_type)

            ds1_name = self.boundary_conditions()[name].attrs["object1"]
            ds1 = topo.getDynamicalSystem(ds1_name)

            if bc_type == "HarmonicBC":
                bc = bc_class(
                    self.boundary_conditions()[name].attrs["indices"],
                    self.boundary_conditions()[name].attrs["a"],
                    self.boundary_conditions()[name].attrs["b"],
                    self.boundary_conditions()[name].attrs["omega"],
                    self.boundary_conditions()[name].attrs["phi"],
                )

            elif bc_type == "BoundaryCondition":
                velocity_values = self.boundary_conditions()[name].attrs.get("v", None)
                if velocity_values is None:
                    # fixed bc with zero prescribed velocities
                    bc = bc_class(self.boundary_conditions()[name].attrs["indices"])
                else:
                    # fixed bc with zero prescribed velocities
                    bc = bc_class(
                        self.boundary_conditions()[name].attrs["indices"],
                        velocity_values,
                    )

            # set bc to the ds1

            ds1.setBoundaryConditions(bc)

            # joint_inter = sm.Interaction(joint_nslaw, joint)
            #    self._nsds.\
            #        link(joint_inter, ds1)

    def import_permanent_interactions(self, name):
        """WIP"""
        if (
            self._interman is not None
            and "input" in self._data
            and self.permanent_interactions() is not None
        ):
            topo = self._nsds.topology()  # can't work for the moment
            pinter = self.permanent_interactions()[name]
            body1_name = pinter.attrs["body1_name"]
            body2_name = pinter.attrs["body2_name"]

            try:
                ds1 = topo.getDynamicalSystem(body1_name)
            except (IndexError, RuntimeError):  # static object: not a ds
                ds1 = None

            try:
                ds2 = topo.getDynamicalSystem(body2_name)
            except (IndexError, RuntimeError):  # static object: not a ds
                ds2 = None

            # static object in second
            if ds1 is None:
                ds2, ds1 = ds1, ds2

            contactor1_name = pinter.attrs.get("contactor1_name", None)
            contactor2_name = pinter.attrs.get("contactor2_name", None)

            if contactor1_name is None:
                contactor1_names = self._occ_contactors[body1_name].keys()
            else:
                contactor1_names = [contactor1_name]

            if contactor2_name is None:
                contactor2_names = self._occ_contactors[body2_name].keys()
            else:
                contactor2_names = [contactor2_name]

            distance_calculator = pinter.attrs["distance_calculator"]
            offset1 = pinter.attrs["offset1"]
            offset2 = pinter.attrs["offset2"]

            body1 = self._format_adaptor["input"][body1_name]
            body2 = self._format_adaptor["input"][body2_name]

            real_dist_calc = {
                "cadmbtb": self.config.occ.CadmbtbDistanceType,
                "occ": self.config.occ.OccDistanceType,
            }

            for contactor1_name in contactor1_names:
                for contactor2_name in contactor2_names:
                    ctr1 = body1[contactor1_name]
                    ctr2 = body2[contactor2_name]

                    cg1 = int(ctr1.attrs["group"])
                    cg2 = int(ctr2.attrs["group"])
                    nslaw = self._interman.nonSmoothLaw(cg1, cg2)

                    cocs1 = self._occ_contactors[body1_name][contactor1_name]
                    cocs2 = self._occ_contactors[body2_name][contactor2_name]

                    if ds2 is None:
                        self.print_verbose(
                            "moving contactor {} of static object {} to {}".format(
                                contactor2_name,
                                body2_name,
                                np.concatenate(
                                    [
                                        np.asarray(
                                            body2.attrs["translation"], dtype=np.float64
                                        )
                                        + np.asarray(
                                            ctr2.attrs["translation"], dtype=np.float64
                                        ),
                                        siconos.mechanics.quaternions.quaternion_multiply(
                                            ctr2.attrs["orientation"],
                                            body2.attrs["orientation"],
                                        ),
                                    ]
                                ),
                            )
                        )
                        self.config.occ.occ_move(
                            cocs2,
                            np.concatenate(
                                [
                                    np.asarray(
                                        body2.attrs["translation"], dtype=np.float64
                                    )
                                    + np.asarray(
                                        ctr2.attrs["translation"], dtype=np.float64
                                    ),
                                    siconos.mechanics.quaternions.quaternion_multiply(
                                        ctr2.attrs["orientation"],
                                        body2.attrs["orientation"],
                                    ),
                                ]
                            ),
                        )

                    cp1 = self.config.occ.ContactPoint(cocs1)
                    cp2 = self.config.occ.ContactPoint(cocs2)

                    relation = self.config.occ.OccR(
                        cp1, cp2, real_dist_calc[distance_calculator]()
                    )

                    relation.setOffset1(offset1)
                    relation.setOffset2(offset2)

                    inter = sm.Interaction(nslaw, relation)

                    if ds2 is not None:
                        self._nsds.link(inter, ds1, ds2)
                    else:
                        self._nsds.link(inter, ds1)

                    # keep pointers
                    self._keep.append([cocs1, cocs2, cp1, cp2, relation])

    def import_object(
        self,
        name,
        body_class=None,
        shape_class=None,
        face_class=None,
        edge_class=None,
        birth=False,
        translation=None,
        orientation=None,
        velocity=None,
    ):
        """Import an object by name,
        possibly overriding initial position and velocity.
        """
        obj = self._format_adaptor["input"][name]
        self.print_verbose("Import object name:", name)
        self.print_verbose("              number (id): {} ".format(obj.attrs["id"]))
        if translation is None:
            translation = obj.attrs["translation"]
        if orientation is None:
            orientation = obj.attrs["orientation"]
        if velocity is None:
            velocity = obj.attrs["velocity"]

        velocity = np.asarray(velocity, dtype=np.float64)
        translation = np.asarray(translation, dtype=np.float64)
        orientation = np.asarray(orientation, dtype=np.float64)

        # bodyframe center of mass
        center_of_mass = np.asarray(
            obj.attrs.get("center_of_mass", [0, 0, 0]), dtype=np.float64
        )

        material = obj.attrs.get("material", None)
        boundary_conditions = obj.attrs.get("boundary_conditions", None)
        nodal_forces = obj.attrs.get("nodal_forces", None)

        mass = obj.attrs.get("mass", None)
        inertia = obj.attrs.get("inertia", None)

        if material is not None:
            self.print_verbose("              material is defined")

        if material is None and mass is None:
            self.print_verbose("              static object")
            self.print_verbose(
                "              position", np.concatenate([translation, orientation])
            )
        elif material is None:
            self.print_verbose("              dynamic object")
            self.print_verbose(
                "              position", np.concatenate([translation, orientation])
            )
            self.print_verbose("              velocity", velocity)

        # self.print_verbose('mass = ', mass)
        # self.print_verbose('inertia = ', inertia)

        input_ctrs = [ctr for _n_, ctr in obj.items()]

        contactors = []
        occ_type = False

        for ctr in input_ctrs:
            if "type" in ctr.attrs:
                # occ contact
                occ_type = True
                contactors.append(
                    siconos.mechanics.collision.tools.Contactor(
                        instance_name=ctr.attrs["instance_name"],
                        shape_name=ctr.attrs["shape_name"],
                        collision_group=ctr.attrs["group"].astype(int),
                        contact_type=ctr.attrs["type"],
                        contact_index=ctr.attrs["contact_index"].astype(int),
                        relative_translation=_relative_translation(
                            ctr.attrs["translation"], center_of_mass
                        ),
                        relative_orientation=ctr.attrs["orientation"].astype(float),
                    )
                )
            elif "group" in ctr.attrs:
                # bullet contact
                if occ_type:
                    raise AssertionError("occ type is found")
                # assert not occ_type
                contactors.append(
                    siconos.mechanics.collision.tools.Contactor(
                        instance_name=ctr.attrs["instance_name"],
                        shape_name=ctr.attrs["shape_name"],
                        collision_group=ctr.attrs["group"].astype(int),
                        relative_translation=_relative_translation(
                            ctr.attrs["translation"], center_of_mass
                        ),
                        relative_orientation=ctr.attrs["orientation"].astype(float),
                    )
                )
            else:
                # occ shape
                occ_type = True
                # fix: not only contactors here
                contactors.append(
                    siconos.mechanics.collision.tools.Shape(
                        instance_name=ctr.attrs["instance_name"],
                        shape_name=ctr.attrs["shape_name"],
                        relative_translation=_relative_translation(
                            ctr.attrs["translation"], center_of_mass
                        ),
                        relative_orientation=ctr.attrs["orientation"].astype(float),
                    )
                )

        if occ_type:
            # Occ object
            body, flag = self.import_occ_object(
                name,
                translation,
                orientation,
                velocity,
                contactors,
                mass,
                inertia,
                body_class,
                shape_class,
                face_class,
                edge_class,
                birth=birth,
                number=self.instances()[name].attrs["id"],
            )
        elif self.config.backend == "native" or self.config.backend == "vnative":
            body, flag = self.import_native_object(
                name,
                translation,
                orientation,
                velocity,
                contactors,
                material,
                boundary_conditions,
                nodal_forces,
                mass,
                inertia,
                body_class,
                shape_class,
                birth=birth,
                number=self.instances()[name].attrs["id"],
            )
        else:
            # Bullet object
            body, flag = self.import_bullet_object(
                name,
                translation,
                orientation,
                velocity,
                contactors,
                mass,
                inertia,
                body_class,
                shape_class,
                birth=birth,
                number=self.instances()[name].attrs["id"],
            )

        # import boundary conditions
        bc_name = self._ds_boundary_conditions.get(name, None)
        if bc_name is not None:
            self.import_boundary_conditions(bc_name)

        # schedule its death immediately
        time_of_death = obj.attrs.get("time_of_death", None)

        if time_of_death is not None:
            bisect.insort_left(self._scheduled_deaths, time_of_death)
            if time_of_death in self._deaths:
                self._deaths[time_of_death].append((name, obj, body, flag))
            else:
                self._deaths[time_of_death] = [(name, obj, body, flag)]

    @staticmethod
    def vnative_inertia(given_inertia):
        """The inertia of a 2D vnative body from the one given to add_object:
        a scalar, or the zz entry of the principal inertias or of a 3x3
        matrix"""
        gi = np.asarray(given_inertia, dtype=float).ravel()
        if gi.size == 1:
            return float(gi[0])
        if gi.size == 3:
            return float(gi[2])
        return float(gi.reshape(3, 3)[2, 2])

    def convex_shape_2d(self, shape_name):
        """The convex hull of a 2D convex shape, its area and its polar
        second moment of area about the centroid. q is the centre of mass,
        so the vertices must be centred on their area centroid
        (siconos.mechanics.collision.convexhull.ConvexHull2d gives it)."""
        points = self._shape._io.shapes()[shape_name][:]
        hull = convex_hull_2d(points)
        area, centroid, polar = polygon_mass_properties(hull)
        extent = np.ptp(hull, axis=0).max()
        if np.linalg.norm(centroid) > 1e-6 * extent:
            raise ValueError(
                f"vnative: the vertices of the convex shape {shape_name} must be "
                f"centred on their centroid, found {centroid}"
            )
        return hull, area, polar

    def restart_grains(self, name, ids, positions, velocities, dpos, vel):
        """The positions and velocities of the grains ids at the rows dpos,
        vel of the dynamic and velocities tables, in place."""
        # rows of the grains in the tables
        order = np.argsort(dpos[:, 1])
        known = dpos[order, 1]
        where = np.clip(np.searchsorted(known, ids), 0, max(len(known) - 1, 0))
        found = (known[where] == ids) if len(known) else np.zeros(len(ids), bool)
        if not found.all():
            self.print_verbose(
                f"[warning] aggregate {name}: {np.count_nonzero(~found)} grains "
                "not in the last output, they restart from their initial state"
            )
        rows = dpos[order][where[found]]
        vorder = np.argsort(vel[:, 1])
        vwhere = np.searchsorted(vel[vorder, 1], ids[found])
        vrows = vel[vorder][vwhere]
        if self._dimension == 2:
            # (x, y, theta), (vx, vy, w): rotation about z from (qw, 0, 0, qz)
            positions[found, 0:2] = rows[:, 2:4]
            positions[found, 2] = 2.0 * np.arctan2(rows[:, 8], rows[:, 5])
            velocities[found, 0:2] = vrows[:, 2:4]
            velocities[found, 2] = vrows[:, 7]
        else:
            positions[found] = rows[:, 2:9]
            velocities[found] = vrows[:, 2:8]

    def import_objects(
        self,
        name,
        body_class=None,
        shape_class=None,
        face_class=None,
        edge_class=None,
        birth=False,
        last_rows=None,
    ):
        """
        Import several objects at once.

        last_rows: on a cold restart, the rows (dynamic, velocities) of
        the last output step; the grain k, of id <aggregate id> + k,
        starts from them.
        """

        # This is implemented only for the vnative backend
        assert self.config.backend == "vnative"

        obj = self._format_adaptor["input"][name]

        translations = np.asarray(obj["translations"][:], dtype=np.float64)
        orientations = np.asarray(obj["orientations"][:], dtype=np.float64)
        positions = np.concatenate([translations, orientations], axis=1)
        velocities = np.asarray(obj["velocities"][:], dtype=np.float64)
        mass = obj.attrs.get("mass", None)
        # base_id = obj.attrs["id"]
        count = obj.attrs["count"]
        # the inertia: per grain, shared, or computed from the shape
        if "inertias" in obj:
            inertia = np.asarray(obj["inertias"][:], dtype=np.float64)
        elif np.size(obj.attrs.get("inertia", [])) == 1:
            inertia = np.broadcast_to(float(np.ravel(obj.attrs["inertia"])[0]), count)
        else:
            inertia = None

        if last_rows is not None:
            ids = int(obj.attrs["id"]) + np.arange(count)
            self.restart_grains(name, ids, positions, velocities, *last_rows)

        collision_group = obj.attrs.get("group", 0)

        # the shape of each grain: one shared, or indexed in a list
        if "shape_names" in obj:
            shape_names = [
                n.decode("utf-8") if isinstance(n, bytes) else str(n)
                for n in obj["shape_names"][:]
            ]
            shape_indices = np.asarray(obj["shape_indices"][:], dtype=np.int64)
        else:
            shape_names = [obj.attrs["shape_name"]]
            shape_indices = np.zeros(count, dtype=np.int64)

        self.print_verbose(f"Importing aggregate {name} with {count} grains...")

        convex = [self._shape.attributes(n)["type"] == "convex" for n in shape_names]
        if any(convex) and not all(convex):
            raise ValueError(
                f"aggregate {name}: the shapes are all disks or all convex polygons"
            )

        if all(convex):
            if "radii" in obj or "radius" in obj.attrs:
                raise ValueError(f"aggregate {name}: radii are for disks only")
            hulls, areas, polars = zip(*map(self.convex_shape_2d, shape_names))
            area = np.asarray(areas)[shape_indices]
            polar = np.asarray(polars)[shape_indices]

            # mass: per grain, shared, or from the density
            if "masses" in obj:
                mass = np.asarray(obj["masses"][:], dtype=np.float64)
            elif "density" in obj.attrs:
                mass = obj.attrs["density"] * area
            # Only dynamic objects
            assert mass is not None
            mass = np.broadcast_to(np.asarray(mass, dtype=np.float64), count)

            bodies = self.config.default_polytope_bodies_class(
                hulls,
                shape_indices,
                mass,
                mass * polar / area if inertia is None else inertia,
                positions,
                velocities,
                collision_group,
            )
        else:
            # radius: per grain, shared, or the radius of the shape
            if "radii" in obj:
                radii = np.asarray(obj["radii"][:], dtype=np.float64)
            elif "radius" in obj.attrs:
                radii = float(obj.attrs["radius"])
            else:
                shape_radii = np.array(
                    [self._shape._io.shapes()[n][:][0][0] for n in shape_names]
                )
                radii = (
                    float(shape_radii[0])
                    if len(shape_names) == 1
                    else shape_radii[shape_indices]
                )

            # mass: per grain, shared, or from the density (2D disks)
            if "masses" in obj:
                mass = np.asarray(obj["masses"][:], dtype=np.float64)
            elif "density" in obj.attrs:
                mass = obj.attrs["density"] * np.pi * np.square(radii)

            # Only dynamic objects
            assert mass is not None

            bodies = self.config.default_bodies_class(
                radii, mass, positions, velocities, collision_group, inertia=inertia
            )
        np.vectorize(self._nsds.insertDynamicalSystem)(bodies.get())
        np.vectorize(self._set_external_forces)(bodies.get())

        self.print_verbose(f"Finished importing aggregate {name}")
        return bodies

    def import_scene(self, time, body_class, shape_class, face_class, edge_class):
        """
        From the specification given in the hdf5 file with the help of
        add* functions, import into the NSDS:

        - the static objects
        - the dynamic objects
        - the joints

        and into the interaction_manager:

          - the nonsmooth laws that have a specified time of birth <= current time.

        """

        # Ensure we count up from zero for implicit DS numbering
        # and for the interactions (their number is the contact id of the outputs):
        # the same numbers whatever was run before in the process
        if self.config.backend != "vnative":
            sm.DynamicalSystem.resetCount(0)
            sm.Interaction.resetCount(0)

        # import dynamical systems
        if self._interman is not None and "input" in self._data:
            # We map the boundary conditions with the object into
            #  self._ds_boundary_conditions.
            # In that way, boundary conditions will be imported once the
            # object is created in import_object and not necessarily at the
            # beginning of the simulation.
            for name in self.boundary_conditions():
                ds1_name = self.boundary_conditions()[name].attrs["object1"]
                self._ds_boundary_conditions[ds1_name] = name
                # only one boundary condition per object. list is not needed
                # ds_bc = self._ds_boundary_conditions.get(ds1_name, None)
                # if ds_bc is None:
                #     self._ds_boundary_conditions[ds1_name] = [name]
                # else:
                #     self._ds_boundary_conditions[ds1_name].append(name)

            # some dict to prefetch values in order to
            # speedup cold start in the case of many objects
            xdpos_data = {}
            xvelocities = {}

            # the rows of the last output step
            last_dpos_data, last_velocities = self.last_bodies_rows()

            # prefetch positions and velocities in dictionaries
            # this avoids calls to np.where for each object
            for ldpos_data in last_dpos_data:
                xdpos_data[ldpos_data[1]] = ldpos_data
            for lvelocities in last_velocities:
                xvelocities[lvelocities[1]] = lvelocities
            # cold restart if output previously done
            restart = len(xdpos_data) > 0

            self.print_verbose("import dynamical systems ...")
            for name, obj in sorted(
                self._format_adaptor["input"].items(), key=lambda x: x[1].attrs["id"]
            ):
                # Check if this is an aggregate object first
                obj_type = obj.attrs.get("type", "")

                if obj_type in ("dynamic_aggregate", "static_aggregate"):
                    # Import aggregate as individual bodies
                    self.import_objects(
                        name,
                        body_class,
                        shape_class,
                        face_class,
                        edge_class,
                        last_rows=(last_dpos_data, last_velocities)
                        if restart
                        else None,
                    )
                    continue

                mass = obj.attrs.get("mass", None)
                time_of_birth = obj.attrs.get("time_of_birth", -1)
                time_of_death = obj.attrs.get("time_of_death", float("inf"))

                if time_of_birth >= time:
                    #
                    # in the future
                    #
                    bisect.insort_left(self._scheduled_births, time_of_birth)
                    if time_of_birth in self._births:
                        self._births[time_of_birth].append((name, obj))
                    else:
                        self._births[time_of_birth] = [(name, obj)]
                elif time_of_death <= time:
                    # object already dead do not import
                    self.print_verbose("object", name, "already dead do not import")
                    # input()
                    # pass
                elif (
                    mass is not None
                    and restart
                    and xdpos_data.get(obj.attrs["id"], None) is None
                ):
                    # object already dead do not import
                    self.print_verbose(
                        "object",
                        name,
                        "Object",
                        obj.attrs["id"],
                        "have no initial position. Perhaps already removed from the simulation",
                    )
                    # input()
                    # pass
                else:
                    #
                    # this is for now
                    #
                    # cold restart if output previously done

                    if mass is not None and restart:
                        xpos = xdpos_data[obj.attrs["id"]]
                        translation = (xpos[2], xpos[3], xpos[4])
                        orientation = (xpos[5], xpos[6], xpos[7], xpos[8])
                        xvel = xvelocities[obj.attrs["id"]]
                        velocity = (
                            xvel[2],
                            xvel[3],
                            xvel[4],
                            xvel[5],
                            xvel[6],
                            xvel[7],
                        )
                        if self._dimension == 2:
                            # rotation about z: (qw, 0, 0, qz) =
                            # (cos(angle / 2), 0, 0, sin(angle / 2))
                            angle = 2.0 * atan2(orientation[3], orientation[0])
                            orientation = (angle,)
                            translation = (translation[0], translation[1])
                            velocity = (velocity[0], velocity[1], velocity[5])

                    else:
                        # start from initial conditions
                        translation = obj.attrs["translation"]
                        orientation = obj.attrs["orientation"]
                        velocity = obj.attrs["velocity"]

                    self.import_object(
                        name=name,
                        body_class=body_class,
                        shape_class=shape_class,
                        face_class=face_class,
                        edge_class=edge_class,
                        translation=translation,
                        orientation=orientation,
                        velocity=velocity,
                        birth=False,
                    )

            # import nslaws
            # note: no time of birth for nslaws and joints
            self.print_verbose("import nslaws ...")
            for name in self._format_adaptor["nslaws"]:
                self.import_nonsmooth_law(name)

            # As for the  boundary conditions, the joints should be imported
            # after the importation of the object, or the two objects. If one
            # of the object has a time of birth this will fail.

            self.print_verbose("import joints ...")
            # the joints that refer to other joints (CouplerJointR) after them
            joints = self.joints()
            for name in sorted(joints, key=lambda n: "references" in joints[n].attrs):
                self.import_joint(name)

            self.print_verbose("import permanent interactions ...")
            for name in self.permanent_interactions():
                self.import_permanent_interactions(name)

    def current_time(self):
        if self._initializing:
            return self._simulation.startingTime()
        else:
            return self._simulation.nextTime()

    def import_births(
        self,
        body_class=None,
        shape_class=None,
        face_class=None,
        edge_class=None,
    ):
        """
        Import new objects into the NSDS.
        """
        time = self.current_time()

        ind_time = bisect.bisect_right(self._scheduled_births, time)

        current_times_of_births = set(self._scheduled_births[:ind_time])
        self._scheduled_births = self._scheduled_births[ind_time:]

        for time_of_birth in current_times_of_births:
            for name, _ in self._births[time_of_birth]:
                self.import_object(
                    name, body_class, shape_class, face_class, edge_class, birth=True
                )

    def execute_deaths(self):
        """
        Remove objects from the NSDS
        """
        time = self.current_time()

        ind_time = bisect.bisect_right(self._scheduled_deaths, time)
        # print('ind_time', ind_time)
        # print('self._scheduled_deaths', self._scheduled_deaths )
        # print('self._deaths', self._deaths )

        current_times_of_deaths = set(self._scheduled_deaths[:ind_time])
        # print('current_times_of_deaths', current_times_of_deaths )
        self._scheduled_deaths = self._scheduled_deaths[ind_time:]
        # print(self._scheduled_deaths)
        for time_of_death in current_times_of_deaths:
            # print(self._deaths[time_of_death])
            for _, _, body, flag in self._deaths[time_of_death]:
                if flag == "static":
                    self._interman.removeStaticBody(body)
                elif flag == "dynamic":
                    self._interman.removeBody(body)
                    self._nsds.removeDynamicalSystem(body)
                else:
                    msg = "execute_deaths : unknown object type"
                    msg += "It should static or dynamic"
                    raise RuntimeError(msg)
        # input()

    def output_static_objects(self):
        """
        Outputs translations and orientations of static objects
        """
        time = self.current_time()

        # append new static position
        current_line = self._format_adaptor["static"].shape[0]
        self._format_adaptor["static"].resize(current_line + len(self._static), 0)
        self._static_rows = slice(current_line, current_line + len(self._static))

        # the rows of every static object, written at once: a write per row
        # is slow, with many static objects (a ground of grains)
        rows = []
        for static in self._static.values():
            translation = static["origin"]
            rotation = static["orientation"]
            if self._dimension == 3:
                rows.append(
                    [
                        time,
                        static["number"],
                        translation[0],
                        translation[1],
                        translation[2],
                        rotation[0],
                        rotation[1],
                        rotation[2],
                        rotation[3],
                    ]
                )
            elif self._dimension == 2:
                # VA. change the position such that is corresponds to a 3D object
                rows.append(
                    [
                        time,
                        static["number"],
                        translation[0],
                        translation[1],
                        0.0,
                        cos(rotation[0] / 2.0),
                        0.0,
                        0.0,
                        sin(rotation[0] / 2.0),
                    ]
                )

        if rows:
            self._format_adaptor["static"][self._static_rows, :] = np.array(
                rows, dtype=np.float64
            )

        # print('current_line , self._format_adaptor["static"]', current_line, self._format_adaptor["static"])
        # input()

    def output_radii(self):
        """
        Outputs radii.
        """

        current_line = self._format_adaptor["radii"].shape[0]

        radii = self.get_io_array(self._io.radii(self._nsds))

        if radii is not None:
            self._format_adaptor["radii"].resize(current_line + radii.shape[0], 0)
            self._format_adaptor["radii"][current_line:, :] = radii

    def output_p0s(self):
        """
        Outputs p0 vectors
        """

        current_line = self._format_adaptor["p0s"].shape[0]

        p0s = self.get_io_array(self._io.p0s(self._nsds))

        if p0s is not None:
            self._format_adaptor["p0s"].resize(current_line + p0s.shape[0], 0)
            self._format_adaptor["p0s"][current_line:, :] = p0s

    def _output_fem_dofs(self, prefix, values_by_id, dtype=None):
        """One row per FEM system in <prefix>_<ds_id>: t, ds_id, then the
        dofs in spatial order (self._fem_dof_mappings); dtype None: the h5py
        default, float32 (fem_displacements_, as it always was)."""
        for ds_id, values in values_by_id.items():
            mapping = self._fem_dof_mappings.get(ds_id)
            if mapping is None:
                continue

            spatial_values = values[mapping["dof_indices"]]

            dataset_name = f"{prefix}_{ds_id}"
            nbcolumns = 2 + len(spatial_values)
            if dataset_name not in self._data:
                dataset = self._data.create_dataset(
                    dataset_name,
                    (0, nbcolumns),
                    maxshape=(None, nbcolumns),
                    dtype=dtype,
                    chunks=True,
                    compression="gzip",
                )
                dataset.attrs["dof_count"] = len(spatial_values)
                dataset.attrs["spatial_order"] = True
            else:
                dataset = self._data[dataset_name]

            current_line = dataset.shape[0]
            dataset.resize(current_line + 1, 0)
            dataset[current_line, 0] = self.current_time()
            dataset[current_line, 1] = ds_id
            dataset[current_line, 2 : 2 + len(spatial_values)] = spatial_values

    def output_displacements(self):
        """
        Outputs displacements of fem objects.
        """
        disp_map = self._io.displacements(self._nsds)
        if disp_map is not None:
            self._output_fem_dofs("fem_displacements", disp_map)

    def output_fem_velocities(self):
        """
        Outputs the velocities of the nodes of the fem objects (vnative), in
        the layout of the displacements.
        """
        self._output_fem_dofs(
            "fem_velocities", self._io.femVelocities(self._nsds), dtype=np.float64
        )

    def output_fem_epsilon(self):
        """
        Outputs strain tensor for fem objects.
        """
        disp_map = self._io.displacements(self._nsds)
        for ds_id, mapping in self._fem_dof_mappings.items():
            fem_ds = self._nsds.dynamicalSystem(ds_id)
            displacement = disp_map.get(ds_id)
            if displacement is None:
                continue
            epsilon = fem_ds._fesolid.computeStrainTensorWithDisplacement(displacement)
            if epsilon is None or len(epsilon) == 0:
                continue

            num_elements = mapping["num_elements"]
            nbcolumns = 2 + num_elements * 3
            dataset_name = f"fem_epsilon_{ds_id}"

            if dataset_name not in self._data:
                dataset = self._data.create_dataset(
                    dataset_name,
                    (0, nbcolumns),
                    maxshape=(None, nbcolumns),
                    chunks=True,
                    compression="gzip",
                )
                dataset.attrs["tensor_type"] = "symmetric_2d"
                dataset.attrs["components"] = ["exx", "eyy", "exy"]
                dataset.attrs["num_elements"] = num_elements
            else:
                dataset = self._data[dataset_name]

            current_line = dataset.shape[0]
            dataset.resize(current_line + 1, 0)
            dataset[current_line, 0] = self.current_time()
            dataset[current_line, 1] = ds_id
            dataset[current_line, 2 : 2 + len(epsilon)] = epsilon

    def output_fem_sigma(self):
        """
        Outputs stress tensor for fem objects.
        """
        disp_map = self._io.displacements(self._nsds)
        for ds_id, mapping in self._fem_dof_mappings.items():
            fem_ds = self._nsds.dynamicalSystem(ds_id)
            displacement = disp_map.get(ds_id)
            if displacement is None:
                continue
            sigma = fem_ds._fesolid.computeStressTensorWithDisplacement(displacement)
            if sigma is None or len(sigma) == 0:
                continue

            num_elements = mapping["num_elements"]
            nbcolumns = 2 + num_elements * 3
            dataset_name = f"fem_sigma_{ds_id}"

            if dataset_name not in self._data:
                dataset = self._data.create_dataset(
                    dataset_name,
                    (0, nbcolumns),
                    maxshape=(None, nbcolumns),
                    chunks=True,
                    compression="gzip",
                )
                dataset.attrs["tensor_type"] = "symmetric_2d"
                dataset.attrs["components"] = ["sxx", "syy", "sxy"]
                dataset.attrs["num_elements"] = num_elements
            else:
                dataset = self._data[dataset_name]

            current_line = dataset.shape[0]
            dataset.resize(current_line + 1, 0)
            dataset[current_line, 0] = self.current_time()
            dataset[current_line, 1] = ds_id
            dataset[current_line, 2 : 2 + len(sigma)] = sigma

    def _output_fem_matrices(self, prefix, matrices, what, **attrs):
        """Write each FEM matrix once in CSC form, in the group <prefix>_<ds_id>
        (outer, inner, values; attrs format, rows, cols, nnz and attrs); on a
        restart, check the metadata of the existing group."""
        for ds_id, matrix in matrices.items():
            name = f"{prefix}_{ds_id}"
            rows, cols = matrix.shape
            outer = np.asarray(matrix.indptr, dtype=np.int64)
            inner = np.asarray(matrix.indices, dtype=np.int64)
            values = np.asarray(matrix.data, dtype=np.float64)

            if name in self._data:
                group = self._data[name]
                expected = ("csc", rows, cols, len(values))
                actual = (
                    group.attrs.get("format"),
                    int(group.attrs.get("rows", -1)),
                    int(group.attrs.get("cols", -1)),
                    int(group.attrs.get("nnz", -1)),
                )
                if actual != expected:
                    raise RuntimeError(
                        f"Existing {name} has incompatible {what} metadata: "
                        f"expected {expected}, found {actual}"
                    )
                continue

            group = self._data.create_group(name)
            group.attrs["format"] = "csc"
            group.attrs["rows"] = rows
            group.attrs["cols"] = cols
            group.attrs["nnz"] = len(values)
            for key, value in attrs.items():
                group.attrs[key] = value
            group.create_dataset("outer", data=outer)
            group.create_dataset("inner", data=inner)
            group.create_dataset("values", data=values)

    def output_fem_stiffness(self):
        """Write each vnative linear-FEM stiffness matrix once in CSC form."""
        self._output_fem_matrices(
            "fem_stiffness", self._io.stiffness_matrices(self._nsds), "stiffness"
        )

    def output_fem_mass(self):
        """Write each vnative linear-FEM mass matrix once in CSC form: the
        matrix the integrator uses, the consistent mass of the FEM model."""
        self._output_fem_matrices(
            "fem_mass",
            self._io.mass_matrices(self._nsds),
            "mass",
            mass="consistent",
        )

    def output_dynamic_objects(self, initial=False):
        """
        Outputs translations and orientations of dynamic objects.
        """

        current_line = self._format_adaptor["dynamic"].shape[0]

        time = self.current_time()

        # io.positions returns ds state vectors in columns.
        # Each column corresponds to one DS. First value in the column
        # is the ds number.
        positions = self.get_io_array(self._io.positions(self._nsds))

        if positions.shape[0] > 0:
            number_of_ds = positions.shape[0]
            self._format_adaptor["dynamic"].resize(current_line + number_of_ds, 0)

            times = np.empty((number_of_ds, 1))
            times.fill(time)
            if self._dimension == 3:
                self._format_adaptor["dynamic"][current_line:, :] = np.concatenate(
                    (times, positions), axis=1
                )
            elif self._dimension == 2:
                # VA. change the position such that is corresponds to a 3D object
                new_positions = np.zeros((number_of_ds, 8))

                new_positions[:, 0] = positions[:, 0]  # ds number
                new_positions[:, 1] = positions[:, 1]  # x position
                new_positions[:, 2] = positions[:, 2]  # y position

                new_positions[:, 4] = np.cos(positions[:, 3] / 2.0)
                new_positions[:, 7] = np.sin(positions[:, 3] / 2.0)

                self._format_adaptor["dynamic"][current_line:, :] = np.concatenate(
                    (times, new_positions), axis=1
                )

    def output_velocities(self):
        """
        Output velocities of dynamic objects
        """
        current_line = self._format_adaptor["velocities"].shape[0]

        time = self.current_time()

        velocities = self.get_io_array(self._io.velocities(self._nsds))
        if velocities.shape[0] > 0:
            number_of_ds = velocities.shape[0]
            self._format_adaptor["velocities"].resize(
                current_line + number_of_ds, axis=0
            )

            times = np.empty((number_of_ds, 1))
            times.fill(time)
            if self._dimension == 3:
                self._format_adaptor["velocities"][current_line:, :] = np.concatenate(
                    (times, velocities[:, :-1]), axis=1
                )
            elif self._dimension == 2:
                # VA. change the position such that is corresponds to a 3D object
                new_velocities = np.zeros((number_of_ds, 7))

                new_velocities[:, 0] = velocities[:, 0]  # ds number
                new_velocities[:, 1] = velocities[:, 1]  # x velocity
                new_velocities[:, 2] = velocities[:, 2]  # y velocity

                new_velocities[:, 6] = velocities[:, 3]  # theta velocity
                self._format_adaptor["velocities"][current_line:, :] = np.concatenate(
                    (times, new_velocities), axis=1
                )

    def last_bodies_rows(self):
        """
        Rows of the dynamic and velocities tables at the last output step,
        read from the VTKHDF file when the tables are not written.
        """
        _, starts, ends = self.step_rows("dynamic", nonempty=True)
        if len(starts) > 0:
            _, vstarts, vends = self.step_rows("velocities", nonempty=True)
            return (
                self.dynamic_data()[starts[-1] : ends[-1], :],
                self.velocities_data()[vstarts[-1] : vends[-1], :],
            )
        if self._vtkhdf_writer is not None:
            last = self._vtkhdf_writer.last_step()
            if last is not None:
                return siconos.io.vtkhdf.siconos_rows(*last)
        return np.empty((0, 9)), np.empty((0, 8))

    def output_bodies_vtkhdf(self):
        """
        Outputs positions, orientations, velocities (and radii with the
        vnative backend) of the dynamic objects in the VTKHDF file.
        """
        positions = self.get_io_array(self._io.positions(self._nsds))
        if positions.shape[0] == 0:
            return
        velocities = self.get_io_array(self._io.velocities(self._nsds))
        radii = None
        if self.config.backend == "vnative":
            radii = self.get_io_array(self._io.radii(self._nsds))
        points, point_data = siconos.io.vtkhdf.bodies_point_data(
            positions, velocities, radii
        )
        point_data.update(self._vtkhdf_shapes.point_data(point_data["id"]))
        self._vtkhdf_writer.write_step(self.current_time(), points, point_data)

    def output_fem_vtkhdf(self):
        """
        Outputs the deformed FEM meshes, as written in the FEM tables at
        this step, in the VTKHDF file of the meshes.
        """
        time = self.current_time()
        rows = siconos.io.vtkhdf.fem_rows(self._data, time)
        self._vtkhdf_fem_writer.write_step(
            time, *self._vtkhdf_shapes.fem.step_data(*rows)
        )

    def output_static_vtkhdf(self):
        """
        Outputs the static objects alive, as written in the static table
        at this step, in the VTKHDF file of the static objects, if they
        changed.
        """
        time = self.current_time()
        self._vtkhdf_static_writer.write_step(
            time,
            *self._vtkhdf_shapes.static_geometry(
                self._format_adaptor["static"][self._static_rows, 1:], time
            ),
        )

    def output_svg(self, output_step=False):
        """
        Counts the contacts of an output step for the sides of the segments
        and draws the SVG pictures due at this step (svg_output), from the
        rows the hdf5 tables have.
        """
        time = self.current_time()
        due = self._svg.due(time)
        if not (output_step or due):
            return
        positions = self.get_io_array(self._io.positions(self._nsds))
        velocities = self.get_io_array(self._io.velocities(self._nsds))
        points, point_data = siconos.io.vtkhdf.bodies_point_data(positions, velocities)
        bodies, velocities = siconos.io.vtkhdf.siconos_rows(time, points, point_data)
        columns = self._contact_points_columns()
        contacts = np.zeros((0, columns))
        if not self._initializing and self._nsds.topology().indexSetsSize() > 1:
            contacts = self._io.contactPoints(
                self._nsds, self._output_contact_index_set
            )
        # the FEM displacements in spatial order, as output_displacements
        fem = {}
        if self._fem_dof_mappings:
            for ds_id, displacements in self._io.displacements(self._nsds).items():
                mapping = self._fem_dof_mappings.get(ds_id)
                if mapping is not None:
                    fem[ds_id] = np.asarray(
                        displacements[mapping["dof_indices"]], dtype=np.float32
                    ).astype(np.float64)
        step = siconos.io.svg.Step(
            time,
            siconos.io.svg.as_table(bodies[:, 1:], 8),
            siconos.io.svg.as_table(velocities[:, 1:], 7),
            siconos.io.svg.as_table(
                self._format_adaptor["static"][self._static_rows, 1:], 8
            ),
            siconos.io.svg.as_table(np.asarray(contacts)[:, :columns], columns),
            fem,
        )
        if output_step:
            self._svg.output_step(step)
        if due:
            self._svg.draw(step)

    def output_bodies(self, with_timer=False, initial=False):
        """
        Outputs the dynamic objects in the format(s) given by output_format.
        """
        if self._output_format != "vtkhdf":
            self.log(self.output_dynamic_objects, with_timer)()
            self.log(self.output_velocities, with_timer)()
            # the radii table has no initial entry
            if self.config.backend == "vnative" and not initial:
                self.log(self.output_radii, with_timer)()

        # a restart continues the VTKHDF steps: its initial output would
        # repeat the time of the last one
        if self._vtkhdf_writer is not None and not (initial and self._vtkhdf_append):
            self.log(self.output_bodies_vtkhdf, with_timer)()
            if self._vtkhdf_static_writer is not None:
                self.log(self.output_static_vtkhdf, with_timer)()
            # the FEM tables have no row at the initial output: the meshes
            # undeformed
            if initial and self._vtkhdf_fem_writer is not None:
                self._vtkhdf_fem_writer.write_step(
                    self.current_time(),
                    *siconos.io.vtkhdf.initial_fem_step(self._vtkhdf_shapes.fem),
                )
            # no contact at the initial output, the time steps of the files
            # are the same
            if initial and self._vtkhdf_contacts_writer is not None:
                self._vtkhdf_contacts_writer.write_step(
                    self.current_time(),
                    *siconos.io.vtkhdf.contacts_point_data(
                        np.zeros((0, self._contact_points_columns()))
                    ),
                )

    def _contact_points_columns(self):
        """the columns of the contact points of the backend: 25, 31 with the
        rolling columns (see "cf" in format_v1.json)"""
        columns = getattr(self._io, "contactPointsColumns", None)
        return columns() if columns is not None else 25

    def output_contact_forces(self):
        """
        Outputs contact forces
        _output_contact_index_set default value is 1.
        """
        rows = np.zeros((0, 1 + self._contact_points_columns()))
        if self._nsds.topology().indexSetsSize() > 1:
            time = self.current_time()

            contact_points = self._io.contactPoints(
                self._nsds, self._output_contact_index_set
            )

            if contact_points.shape[0] > 0:
                times = np.empty((contact_points.shape[0], 1))
                times.fill(time)

                if self._dimension == 3 or self.config.backend == "vnative":
                    rows = np.concatenate((times, contact_points), axis=1)

                elif self._dimension == 2:
                    # VA. change the contact info such that
                    # this corresponds to a 3D object
                    new_contact_points = np.zeros((contact_points.shape[0], 25))
                    new_contact_points[:, 0] = contact_points[:, 0]  # mu
                    new_contact_points[:, 1] = contact_points[:, 1]  # posa
                    new_contact_points[:, 2] = contact_points[:, 2]
                    # new_contact_points[:, 3]
                    new_contact_points[:, 4] = contact_points[:, 3]  # posb
                    new_contact_points[:, 5] = contact_points[:, 4]
                    # new_contact_points[:, 6]
                    new_contact_points[:, 7] = contact_points[:, 5]  # nc
                    new_contact_points[:, 8] = contact_points[:, 6]
                    # new_contact_points[:, 9]
                    # cf
                    new_contact_points[:, 10] = contact_points[:, 7]
                    new_contact_points[:, 11] = contact_points[:, 8]
                    # new_contact_points[:, 12]
                    new_contact_points[:, 13] = contact_points[:, 9]  # gap
                    new_contact_points[:, 14] = contact_points[:, 10]
                    # new_contact_points[:, 15]
                    # relative velocity
                    new_contact_points[:, 16] = contact_points[:, 11]
                    new_contact_points[:, 17] = contact_points[:, 12]
                    # new_contact_points[:, 18]
                    # reaction impulse
                    new_contact_points[:, 19] = contact_points[:, 13]
                    new_contact_points[:, 20] = contact_points[:, 14]
                    # new_contact_points[:, 21]
                    # inter id
                    new_contact_points[:, 22] = contact_points[:, 15]
                    new_contact_points[:, 23] = contact_points[:, 16]  # ds 1
                    new_contact_points[:, 24] = contact_points[:, 17]  # ds 2
                    rows = np.concatenate((times, new_contact_points), axis=1)

            if rows.shape[0] > 0 and self._output_format != "vtkhdf":
                if self._format_adaptor["cf"].shape[1] != rows.shape[1]:
                    # the rolling columns: the table is still empty
                    self._format_adaptor.set_columns("cf", rows.shape[1])
                current_line = self._format_adaptor["cf"].shape[0]
                # Increase the number of lines in cf_data
                # (h5 dataset with chunks)
                self._format_adaptor["cf"].resize(current_line + rows.shape[0], 0)
                self._format_adaptor["cf"][current_line:, :] = rows

        # a step for each output, empty or not: ParaView would keep showing
        # the contacts of the last step written
        if self._vtkhdf_contacts_writer is not None:
            self._vtkhdf_contacts_writer.write_step(
                self.current_time(),
                *siconos.io.vtkhdf.contacts_point_data(rows[:, 1:]),
            )

        # return the number of contacts
        return rows.shape[0]

    def output_contact_info(self):
        """
        Outputs contact infos
        _output_contact_index_set default value is 1.
        """
        if self._nsds.topology().indexSetsSize() > 1:
            time = self.current_time()
            contact_info = self._io.contactInfo(
                self._nsds, self._output_contact_index_set
            )

            if contact_info is not None:
                current_line = self._format_adaptor["cf_info"].shape[0]
                # Increase the number of lines in cf_data
                # (h5 dataset with chunks)
                self._format_adaptor["cf_info"].resize(
                    current_line + contact_info.shape[0], 0
                )
                times = np.empty((contact_info.shape[0], 1))
                times.fill(time)

                self._format_adaptor["cf_info"][current_line:, :] = np.concatenate(
                    (times, contact_info), axis=1
                )
                # return the number of contacts
                return len(contact_info)
            return 0
        return 0

    def _contact_contact_work(self, nsds, index_set, omega, gap_law=False, h=0.0):
        """contactContactWork of the io of the backend.

        gap_law and h are only known by the io of the vkernel (vnative
        backend): for the other backends (the MechanicsIO of siconos.io),
        the call is made without them.
        """
        if self.config.backend == "vnative":
            return self._io.contactContactWork(
                nsds, index_set, omega=omega, gap_law=gap_law, h=h
            )
        return self._io.contactContactWork(nsds, index_set, omega=omega)

    def output_contact_work(self):
        """
        Outputs contact contact_work
        _output_contact_index_set default value is 1.
        """
        if self._nsds.topology().indexSetsSize() > 1:
            time = self.current_time()
            contact_work = self._contact_contact_work(
                self._nsds,
                self._output_contact_index_set,
                omega=self._run_options.get("theta"),
                gap_law=type(getattr(self, "_osi", None)).__name__
                in ("MoreauJeanQuasiInelasticOSI", "AnitescuTasoraInelastic"),
                h=self._run_options.get("h"),
            )

            # print(contact_work)
            if contact_work is not None:
                current_line = self._format_adaptor["cf_work"].shape[0]
                # Increase the number of lines in cf_data
                # (h5 dataset with chunks)
                self._format_adaptor["cf_work"].resize(
                    current_line + contact_work.shape[0], 0
                )
                times = np.empty((contact_work.shape[0], 1))
                times.fill(time)

                self._format_adaptor["cf_work"][current_line:, :] = np.concatenate(
                    (times, contact_work), axis=1
                )
                # return the number of contacts
                # print(self._cf_contact_work[:,:])
                return len(contact_work)
            return 0
        return 0

    def output_contact_internal_variables(self):
        """
        Outputs contact internal variables
        _output_contact_index_set default value is 0.
        """
        if self._nsds.topology().indexSetsSize() > 1:
            time = self.current_time()

            contact_internal_variables = None
            try:
                contact_internal_variables = self._io.contactInternalVariables(
                    self._nsds, 0
                )
            except AttributeError:
                self.print_verbose(
                    "[warning] self._io.contactInternalVariables is not defined."
                )

            # print(contact_internal_variables)
            # input()
            if contact_internal_variables is not None:
                current_line = self._format_adaptor["cf_internal_variables"].shape[0]
                # Increase the number of lines in cf_data
                # (h5 dataset with chunks)
                self._format_adaptor["cf_internal_variables"].resize(
                    current_line + contact_internal_variables.shape[0], 0
                )
                times = np.empty((contact_internal_variables.shape[0], 1))
                times.fill(time)

                self._format_adaptor["cf_internal_variables"][current_line:, :] = (
                    np.concatenate((times, contact_internal_variables), axis=1)
                )
                # return the number of contacts
                # print(self._cf_contact_work[:,:])
                return len(contact_internal_variables)
            return 0
        return 0

    def output_energy_and_work(self):
        """
        Outputs energy_and_work
        _output_contact_index_set default value is 1.
        """
        if self._nsds.topology().indexSetsSize() > 1:
            time = self.current_time()

            kinetic_sum = 0.0
            # external_forces_work_sum_old = 0.0
            external_forces_work_sum = 0.0
            energy_contact_work = np.zeros(8)

            nsds = self._nsds
            if self.config.backend == "vnative":
                # one column per quantity, computed by the vkernel io: the
                # rigid and the FEM systems, theta and h of the integrator
                kinetic_sum = np.sum(np.asarray(self._io.kineticEnergies(nsds))[:, 1])
                external_forces_work_sum = np.sum(
                    np.asarray(self._io.workOfForces(nsds))[:, 1]
                )
            else:
                positions = self.get_io_array(self._io.positions(self._nsds))
                if positions is not None:
                    ds_idx = positions[:, 0]
                    for i in ds_idx:
                        n_ds = int(i)
                        neds = nsds.dynamicalSystem(n_ds)
                        kinetic = neds.computeKineticEnergy()
                        kinetic_sum = kinetic + kinetic_sum

                work_forces = self._osi.computeWorkForces()
                if work_forces is not None:
                    # print(work_forces)
                    external_forces_work_sum = np.sum(work_forces[:, 1])

            cf_work = self._contact_contact_work(
                self._nsds,
                self._output_contact_index_set,
                omega=self._run_options.get("theta"),
                gap_law=type(getattr(self, "_osi", None)).__name__
                in ("MoreauJeanQuasiInelasticOSI", "AnitescuTasoraInelastic"),
                h=self._run_options.get("h"),
            )
            # print('cf_work', cf_work)

            if cf_work.shape[0] > 0:
                # print('cf_work', cf_work)

                normal_work = cf_work[:, 1]
                normal_work_negative = np.where(normal_work < 0, normal_work, 0)
                # print('normal_work_negative', normal_work_negative)

                tangent_work = cf_work[:, 2]
                tangent_work_negative = np.where(tangent_work < 0, tangent_work, 0)
                # print('tangent_work_negative', tangent_work_negative)

                normal_work_negative_sum = np.sum(normal_work_negative)
                tangent_work_negative_sum = np.sum(tangent_work_negative)

                normal_work_sum = np.sum(normal_work)
                tangent_work_sum = np.sum(tangent_work)

                normal_work_sum_theta = np.sum(cf_work[:, 3])
                tangent_work_sum_theta = np.sum(cf_work[:, 4])

            else:
                normal_work_negative_sum = 0.0
                tangent_work_negative_sum = 0.0

                normal_work_sum = 0.0
                tangent_work_sum = 0.0
                normal_work_sum_theta = 0.0
                tangent_work_sum_theta = 0.0

            energy_contact_work[0] = kinetic_sum
            energy_contact_work[1] = external_forces_work_sum

            energy_contact_work[2] = normal_work_sum
            energy_contact_work[3] = tangent_work_sum

            energy_contact_work[4] = normal_work_sum_theta
            energy_contact_work[5] = tangent_work_sum_theta

            energy_contact_work[6] = normal_work_negative_sum
            energy_contact_work[7] = tangent_work_negative_sum

            current_line = self._format_adaptor["energy_work"].shape[0]
            self._format_adaptor["energy_work"].resize(current_line + 1, 0)
            times = np.empty((1, 1))
            times.fill(time)
            energy_contact_work = np.array(energy_contact_work).reshape(
                (1, len(energy_contact_work))
            )

            self._format_adaptor["energy_work"][current_line:, :] = np.concatenate(
                (times, energy_contact_work), axis=1
            )

        return 0

    def output_domains(self):
        """
        Outputs domains of contact points
        """
        if self._nsds.topology().indexSetsSize() > 1:
            time = self.current_time()
            domains = self.get_io_array(self._io.domains(self._nsds))

            if domains is not None:
                current_line = self._format_adaptor["domain"].shape[0]
                self._format_adaptor["domain"].resize(
                    current_line + domains.shape[0], 0
                )
                times = np.empty((domains.shape[0], 1))
                times.fill(time)

                self._format_adaptor["domain"][current_line:, :] = np.concatenate(
                    (times, domains), axis=1
                )

    def output_solver_infos(self):
        """
        Outputs solver #iterations & precision reached
        """

        time = self.current_time()
        so = self._simulation.oneStepNSProblem(0).numericsSolverOptions()

        current_line = self._format_adaptor["solv"].shape[0]
        self._format_adaptor["solv"].resize(current_line + 1, 0)
        if self.config.backend == "vnative":
            # need a fix in bridge.py
            iterations = so.iparam(sn.params.SICONOS_IPARAM_ITER_DONE)
            precision = so.dparam(sn.params.SICONOS_DPARAM_RESIDU)
        else:
            iterations = so.iparam[sn.params.SICONOS_IPARAM_ITER_DONE]
            precision = so.dparam[sn.params.SICONOS_DPARAM_RESIDU]
        if so.solverId == sn.solver_ids.SICONOS_GENERIC_MECHANICAL_NSGS:
            local_precision = so.dparam[3]  # Check this !
        elif so.solverId == sn.solver_ids.SICONOS_FRICTION_3D_NSGS:
            local_precision = 0.0
        else:
            local_precision = precision

        self._format_adaptor["solv"][current_line, :] = [
            time,
            iterations,
            precision,
            local_precision,
        ]

    def output_results(self, with_timer=False):
        self.begin_output_step()
        self.log(self.output_static_objects, with_timer)()

        self.output_bodies(with_timer)

        if self.config.backend == "vnative":
            self.log(self.output_displacements, with_timer)()
            self.log(self.output_fem_velocities, with_timer)()
            self.log(self.output_fem_epsilon, with_timer)()
            self.log(self.output_fem_sigma, with_timer)()
            self.log(self.output_p0s, with_timer)()
            if self._vtkhdf_fem_writer is not None:
                self.log(self.output_fem_vtkhdf, with_timer)()

        if self._output_contact_forces:
            self.log(self.output_contact_forces, with_timer)()

        if self._output_contact_info and (
            self.config.backend == "bullet" or self.config.backend == "vnative"
        ):
            self.log(self.output_contact_info, with_timer)()
        else:
            self.print_verbose(
                "[warning] output_contact_info is only "
                "available with bullet backend for the moment"
            )
            self.print_verbose(
                "          to remove this message set output_contact_info options to False"
            )

        if self._output_contact_work:
            self.log(self.output_contact_work, with_timer)()
            if (
                self._run_options["skip_last_update_output"]
                or self._run_options["skip_last_update_input"]
            ):
                self.print_verbose(
                    "[warning] output_contact_work with "
                    "the options skip_last_update_output=True\n"
                    " or skip_last_update_input=True\n"
                    " could result in wrong output"
                )
        else:
            self.print_verbose(
                "[warning] output_contact_work is only "
                "available with bullet backend for the moment"
            )
            self.print_verbose(
                "          to remove this message set output_contact_info options to False"
            )

        if self._output_contact_internal_variables:
            self.log(self.output_contact_internal_variables, with_timer)()

        if self._output_energy_work:
            self.log(self.output_energy_and_work, with_timer)()

        if self._should_output_domains:
            self.log(self.output_domains, with_timer)()

        if self.config.backend != "vnative":
            self.log(self.output_solver_infos, with_timer)()

        self.end_output_step(self.current_time())
        self.log(self._out.flush)()
        if self._vtkhdf_writer is not None:
            self.log(self._vtkhdf_writer.flush)()
        for writer in (
            self._vtkhdf_static_writer,
            self._vtkhdf_contacts_writer,
            self._vtkhdf_fem_writer,
        ):
            if writer is not None:
                self.log(writer.flush)()

    def output_run_options(self):
        """
        Outputs run_options
        """
        d = self._run_options.copy()

        so = d["solver_options"]
        if so:
            d["solver_options"] = {}
            d["solver_options"]["solverId"] = so.solverId
            d["solver_options"]["solver name"] = so.solverId
            d["solver_options"]["iparam size"] = so.iSize
            for i in range(so.iSize):
                d["solver_options"]["iparam[" + str(i) + "]"] = int(so.iparam[i])
            for i in range(so.dSize):
                if so.dparam[i] <= 1e24:
                    d["solver_options"]["dparam[" + str(i) + "]"] = float(so.dparam[i])
            # d['solver_options']['numberOfInternalSolvers']=so.numberOfInternalSolvers
            # fix it

        sop = d["solver_options_pos"]
        if sop:
            d["solver_options_pos"] = {}
            d["solver_options_pos"]["solverId"] = sop.solverId
            d["solver_options_pos"]["solver name"] = sop.solverId
            d["solver_options_pos"]["iparam size"] = sop.iSize
            for i in range(sop.iSize):
                d["solver_options_pos"]["iparam[" + str(i) + "]"] = int(sop.iparam[i])
            for i in range(sop.dSize):
                if sop.dparam[i] <= 1e24:
                    d["solver_options_pos"]["dparam[" + str(i) + "]"] = float(
                        sop.dparam[i]
                    )
            # d['solver_options_pos']['numberOfInternalSolvers']=so.numberOfInternalSolvers
            # fix it

        bo = d["bullet_options"]
        if bo:
            opt = [
                "clearOverlappingPairCache",
                "contactBreakingThreshold",
                "contactProcessingThreshold",
                "dimension",
                "enablePolyhedralContactClipping",
                "enableSatConvex",
                "minimumPointsPerturbationThreshold",
                "perturbationIterations",
                "useAxisSweep3",
                "worldScale",
            ]  # fix it
            opt = [
                "contactProcessingThreshold",
                "dimension",
                "enablePolyhedralContactClipping",
                "enableSatConvex",
                "minimumPointsPerturbationThreshold",
                "perturbationIterations",
                "useAxisSweep3",
                "worldScale",
            ]
            d["bullet_options"] = {}
            for e in opt:
                #                print('getattr(bo, e)', getattr(bo, e))
                d["bullet_options"][e] = getattr(bo, e)

        # to fix the serialization of run_options, we should use pickle
        # which is able to serialize python object.

        d["friction_contact_trace_params"] = "not serialized"  # fix it
        # the class of the integrator given by the script
        d["osi"] = siconos.io.svg.scheme_name(d["osi"])
        # vnative: the scheme the integrator runs, which the osi alone does
        # not tell (a Frémond law, the --scheme of the siconos command line)
        integrator_scheme = getattr(self._io, "integratorScheme", None)
        if integrator_scheme is not None:
            d["scheme"] = integrator_scheme()
        d["time_stepping"] = "not serialized"  # fix it

        d["start_run_iteration_hook"] = "not serialized"  # fix it
        d["before_next_step_iteration_hook"] = "not serialized"  # fix it
        d["end_run_iteration_hook"] = "not serialized"  # fix it

        if d["set_external_forces"] is not None:
            try:
                d["set_external_forces"] = (
                    type(d["set_external_forces"]).__name__ + "(name serialized)"
                )
            except KeyError:
                d["set_external_forces"] = "not serialized"

        if d["controller"] is not None:
            try:
                d["controller"] = (
                    getattr(d["controller"], "__name__", type(d["controller"]).__name__)
                    + " (serialized)"
                )
            except Exception:  # noqa: BLE001
                d["controller"] = "not serialized"

        # Special care for enum, to make them json-complient
        def serialize_enum(obj):
            enum_types = (
                siconos.nonsmooth_formulations.LinearOSNSAssemblyType,
                siconos.simulation.TimeSteppingType,
            )
            if self.config.use_bullet:
                enum_types += (
                    siconos.mechanics.collision.bullet.SiconosBulletDimension,
                )
            if isinstance(obj, enum_types):
                return obj.value
            if isinstance(obj, (np.integer, np.floating, np.bool_)):
                return obj.item()
            if isinstance(obj, np.ndarray):
                return obj.tolist()
            # the other objects (vnative options, callables): their type only
            return f"not serialized ({type(obj).__name__})"

        dict_json = json.dumps(d, default=serialize_enum)
        self._format_adaptor["siconos_mechanics_run_options"].attrs["options"] = (
            dict_json
        )

    def print_solver_infos(self):
        """
        Outputs solver #iterations & precision reached
        """
        time = self.current_time()
        so = self._simulation.oneStepNSProblem(0).numericsSolverOptions()
        iterations = so.iparam[sn.params.SICONOS_IPARAM_ITER_DONE]
        precision = so.dparam[sn.params.SICONOS_DPARAM_RESIDU]
        msg = f"Numerics solver info at time : {time:10.6f}"
        msg += f" iterations = {iterations:8d}"
        msg += f" precision = {precision:5.3e}"
        self.print_verbose(msg)

    def import_plugins(self):
        """The plugins of the file are addons: pybind11 modules that the siconos
        command builds from <script dir>/addons/*.cpp before running the script. The
        source of a missing addon, stored in the file, is copied to addons/ and the run
        stops: run the script again with the siconos command, which builds it."""
        directory = _addons_directory()
        plugins = self._format_adaptor["plugins"]
        missing = []
        for name in plugins:
            filename = os.path.basename(plugins[name].attrs["filename"])
            if _addon_module(os.path.splitext(filename)[0], directory) is not None:
                continue
            path = os.path.join(directory, "addons", filename)
            if not os.path.isfile(path):
                text = plugins[name][()]
                if getattr(text, "shape", ()) != ():
                    text = text[0]  # a (1,) dataset (text_data)
                text = text.decode() if isinstance(text, bytes) else str(text)
                os.makedirs(os.path.dirname(path), exist_ok=True)
                with open(path, "w") as f:
                    f.write(text)
            missing.append(path)
        if missing:
            raise RuntimeError(
                f"addons not built: {missing}; run the script with the siconos "
                "command (siconos <script>.py), which builds <script dir>/addons"
            )

    def _external_function(self, plugin_name, plugin_function_name):
        """The function plugin_function_name of the addon plugin_name."""
        module = _addon_module(plugin_name, _addons_directory())
        if module is None:
            raise RuntimeError(
                f"external function {plugin_function_name}: no addon {plugin_name} "
                f"(addons/{plugin_name}.cpp next to the script, built by the siconos "
                "command, or a plugin source in the file)"
            )
        return getattr(module, plugin_function_name)

    def import_external_functions(self):
        topo = self._nsds.topology()

        for name in self._format_adaptor["external_functions"]:
            ext_fun = self._format_adaptor["external_functions"][name]
            plugin_name = ext_fun.attrs["plugin_name"]
            plugin_function_name = ext_fun.attrs["plugin_function_name"]
            body_name = ext_fun.attrs["body_name"]

            ds = topo.getDynamicalSystem(body_name)

            if "function_name" in ext_fun.attrs:
                function_name = ext_fun.attrs["function_name"]

                _setter(ds, function_name)(
                    self._external_function(plugin_name, plugin_function_name)
                )
            else:
                bc_indices = ext_fun.attrs["bc_indices"]
                # a boundary condition
                bc = sm.BoundaryCondition(bc_indices)
                bc.setComputePrescribedVelocityFunction(
                    self._external_function(plugin_name, plugin_function_name)
                )
                ds.setBoundaryConditions(bc)

    def computeOneStep_python(self, with_timer):
        s = self._simulation

        # 1 - s.initialize:
        # self.log(s.initialize, with_timer)()
        self.log(s.initializeOSIAssociations, with_timer)()
        self.log(s.initializeIndexSets, with_timer)()
        self.log(s.applyNSDSChangelogForDS, with_timer)()
        self.log(s.updateWorldFromDS, with_timer)()
        self.log(s.updateInteractions, with_timer)()
        self.log(s.initializeNSDSChangelog, with_timer)()

        self.log(s.firstInitialize, with_timer)()

        # 2  advanceToEvent:
        if not s.skipResetLambdas:
            self.log(s.resetLambdas, with_timer)()

        # 2.1   newtonSolve:
        # Again the access to s._newtonTolerance generates a segfault due to director
        newtonTolerance = s.newtonTolerance
        newtonMaxIteration = s.newtonMaxIteration

        # return _kernel.TimeStepping_newtonSolve(self, criterion, maxStep)
        # RuntimeError: accessing protected member newtonSolve
        # s.newtonSolve(newtonTolerance, newtonMaxIteration);

        newtonNbIterations = 0
        isNewtonConverge = False
        explode_computeOneStepNSProblem_in_python = self._run_options.get(
            "explode_computeOneStepNSProblem_in_python"
        )

        # self.log(s.initializeNewtonSolve, with_timer)()
        # explode version

        self.log(s.updateAndSwapAllOutput, with_timer)()
        self.log(s.updateIndexSets, with_timer)()
        self.log(s.initializeOneStepNSProblem, with_timer)()
        self.log(s.computeInitialStateOfTheStep, with_timer)()
        self.log(s.updateDSPlugins, with_timer)(s.nextTime())
        self.log(s.computeResidu, with_timer)()

        # missing computeResiduY
        # self.log(s.computeResiduY, with_timer)()

        if s.newtonOptions == simu.LINEAR or s.newtonOptions == simu.LINEAR_IMPLICIT:
            if s.newtonOptions == simu.LINEAR_IMPLICIT:
                self.log(s.prepareNewtonIteration, with_timer)()
            self.log(s.computeFreeState, with_timer)()
            info = 0
            if s.numberOfOSNSProblems > 0:
                if explode_computeOneStepNSProblem_in_python:
                    fc = self._osnspb
                    # self.log(fc.updateInteractionBlocks, with_timer)()
                    # as in FrictionContact::compute(): when preCompute returns false
                    # (no active interaction), the problem (size, M, q) is not updated
                    # and must not be solved (mu is empty, the rest is stale).
                    has_problem = self.log(fc.preCompute, with_timer, after=False)(
                        s.nextTime()
                    )
                    if has_problem:
                        self.log(fc.updateMu, with_timer)()
                        if self._run_options.get("osi") == integrators.MoreauJeanOSI:
                            if fc.getSizeOutput != 0:
                                info = self.log(fc.solve, with_timer)()
                                self.log(fc.postCompute, with_timer)()
                        else:
                            info = self.log(fc.solve, with_timer)()
                            self.log(fc.postCompute, with_timer)()
                else:
                    info = self.log(s.computeOneStepNSProblem, with_timer)(
                        simu.constants.SICONOS_OSNSP_TS_VELOCITY
                    )
                self.log(s.DefaultCheckSolverOutput, with_timer)(info)
                if not s.skipLastUpdateInput():
                    self.log(s.updateAllInput, with_timer)()
                self.log(s.computeIteration, with_timer)()

        else:
            while (not isNewtonConverge) and newtonNbIterations < newtonMaxIteration:
                # self.print_verbose('newtonNbIterations',newtonNbIterations)
                info = 0
                newtonNbIterations = newtonNbIterations + 1
                self.log(s.prepareNewtonIteration, with_timer)()
                self.log(s.computeFreeState, with_timer)()
                if s.numberOfOSNSProblems > 0:
                    if explode_computeOneStepNSProblem_in_python:
                        fc = self._osnspb
                        # see the linear case above
                        has_problem = self.log(fc.preCompute, with_timer)(s.nextTime())
                        if has_problem:
                            self.log(fc.updateMu, with_timer)()
                            if fc.getSizeOutput != 0:
                                info = self.log(fc.solve, with_timer)()
                                self.log(fc.postCompute, with_timer)()
                    else:
                        info = self.log(s.computeOneStepNSProblem, with_timer)(
                            simu.constants.SICONOS_OSNSP_TS_VELOCITY
                        )
                self.log(s.DefaultCheckSolverOutput, with_timer)(info)
                self.log(s.updateAllInput, with_timer)()
                self.log(s.computeIteration, with_timer)()
                if (not isNewtonConverge) and (newtonNbIterations < newtonMaxIteration):
                    self.log(s.updateOutput, with_timer)()
                isNewtonConverge = self.log(s.newtonCheckConvergence, with_timer)(
                    newtonTolerance
                )
                if s.displayNewtonConvergence():
                    s.displayNewtonConvergenceInTheLoop()

            if s.displayNewtonConvergence():
                s.displayNewtonConvergenceAtTheEnd(info, newtonMaxIteration)

        self.log(s.updateState, with_timer)()
        if not s.skipLastUpdateOutput():
            self.log(s.updateOutput, with_timer)()

    def build_run_options_from_old_arguments_in_kwargs(
        self,
        run_options=None,
        with_timer=False,
        time_stepping=None,
        interaction_manager=None,
        bullet_options=None,
        vnative_options=None,
        controller=None,
        gravity_scale=1.0,
        t0=0,
        T=10,
        h=0.0005,
        multipoints_iterations=None,
        theta=0.50001,
        gamma=0.0,
        Newton_options=siconos.simulation.NONLINEAR,
        Newton_max_iter=20,
        set_external_forces=None,
        solver_options=None,
        solver_options_pos=None,
        osnspb_max_size=0,
        exit_tolerance=None,
        projection_itermax=20,
        projection_tolerance=1e-8,
        projection_tolerance_unilateral=1e-8,
        numerics_verbose=False,
        numerics_verbose_level=0,
        violation_verbose=False,
        verbose=True,
        verbose_progress=True,
        output_frequency=None,
        output_backup=False,
        output_backup_frequency=None,
        output_contact_forces=True,
        output_contact_info=True,
        output_contact_work=True,
        output_energy_work=False,
        friction_contact_trace_params=None,
        output_contact_index_set=1,
        osi=integrators.MoreauJeanOSI,
        constraint_activation_threshold=0.0,
        explode_Newton_solve=False,
        explode_computeOneStep=False,
        explode_computeOneStep_in_python=False,
        explode_computeOneStepNSProblem_in_python=False,
        display_Newton_convergence=False,
        start_run_iteration_hook=None,
        end_run_iteration_hook=None,
        before_next_step_iteration_hook=None,
        skip_last_update_output=False,
    ):
        """Run a simulation from a set of parameters described in a hdf5 file."""
        build_from_kwargs = False
        if run_options is None:
            self.print_verbose("\nWARNING: no run_options given.")
            self.print_verbose("Please, consider to use a run options dictionnary.")
            self.print_verbose("Otherwise, some new options may not be available,")
            self.print_verbose("or becomes obsolete.")
            self.print_verbose("for instance:\n")

            run_options = MechanicsHdf5Runner_run_options()

            run_options["with_timer"] = with_timer
            run_options["time_stepping"] = time_stepping
            run_options["interaction_manager"] = interaction_manager
            run_options["bullet_options"] = bullet_options
            run_options["vnative_options"] = vnative_options
            run_options["controller"] = controller
            run_options["gravity_scale"] = gravity_scale
            run_options["t0"] = t0
            run_options["T"] = T
            run_options["h"] = h
            run_options["multipoints_iterations"] = multipoints_iterations
            run_options["theta"] = theta
            run_options["gamma"] = gamma
            run_options["Newton_options"] = Newton_options
            run_options["Newton_max_iter"] = Newton_max_iter
            run_options["interaction_manager"] = None
            run_options["set_external_forces"] = set_external_forces
            run_options["solver_options"] = solver_options
            run_options["solver_options_pos"] = solver_options_pos
            run_options["osnspb_max_size"] = osnspb_max_size
            run_options["exit_tolerance"] = exit_tolerance
            run_options["projection_itermax"] = projection_itermax
            run_options["projection_tolerance"] = projection_tolerance
            run_options["projection_tolerance_unilateral"] = (
                projection_tolerance_unilateral
            )
            run_options["numerics_verbose"] = numerics_verbose
            run_options["numerics_verbose_level"] = numerics_verbose_level
            run_options["violation_verbose"] = violation_verbose
            run_options["verbose"] = verbose
            run_options["verbose_progress"] = verbose_progress
            run_options["output_frequency"] = output_frequency
            run_options["output_backup"] = output_backup
            run_options["output_backup_frequency"] = output_backup_frequency
            run_options["friction_contact_trace_params"] = friction_contact_trace_params
            run_options["output_contact_index_set"] = output_contact_index_set
            run_options["osi"] = osi
            run_options["constraint_activation_threshold"] = (
                constraint_activation_threshold
            )
            run_options["explode_computeOneStep_in_python"] = explode_Newton_solve
            run_options["explode_computeOneStepNSProblem_in_python"] = (
                explode_computeOneStepNSProblem_in_python
            )
            run_options["display_Newton_convergence"] = display_Newton_convergence
            run_options["start_run_iteration_hook"] = start_run_iteration_hook
            run_options["before_next_step_iteration_hook"] = (
                before_next_step_iteration_hook
            )
            run_options["end_run_iteration_hook"] = end_run_iteration_hook
            run_options["skip_last_update_output"] = skip_last_update_output
            run_options["output_contact_forces"] = output_contact_forces
            run_options["output_contact_info"] = output_contact_info
            run_options["output_contact_work"] = output_contact_work
            run_options["output_energy_work"] = output_energy_work

            build_from_kwargs = True

        self._run_options = run_options

        return build_from_kwargs

    def run_initialize(self):
        run_options = self._run_options

        run_options.check_valid_run_options()

        if run_options["verbose"]:
            run_options.display()

        self.print_verbose("setup model simulation ...")
        if run_options["set_external_forces"] is not None:
            self._set_external_forces = run_options["set_external_forces"]

        interaction_manager = run_options["interaction_manager"]
        if interaction_manager is None:
            interaction_manager = self.config.default_manager_class

        if run_options["time_stepping"] is None:
            self._time_stepping_class = self.config.default_simulation_class
        else:
            self._time_stepping_class = run_options["time_stepping"]

        if run_options["output_frequency"] is not None:
            self._output_frequency = run_options["output_frequency"]

        if run_options["output_backup_frequency"] is not None:
            self._output_backup_frequency = run_options["output_backup_frequency"]

        if run_options["output_backup"] is not None:
            self._output_backup = run_options["output_backup"]

        if run_options["output_contact_forces"] is not None:
            self._output_contact_forces = run_options["output_contact_forces"]

        if run_options["output_contact_info"] is not None:
            self._output_contact_info = run_options["output_contact_info"]

        if run_options["output_contact_work"] is not None:
            self._output_contact_work = run_options["output_contact_work"]

        if run_options["output_energy_work"] is not None:
            self._output_energy_work = run_options["output_energy_work"]

        if run_options["output_contact_internal_variables"] is not None:
            self._output_contact_internal_variables = run_options[
                "output_contact_internal_variables"
            ]

        if run_options.get("output_format") is not None:
            self._output_format = run_options["output_format"]
        if self._output_format not in ("siconos", "vtkhdf", "both"):
            raise ValueError(
                f"output_format must be 'siconos', 'vtkhdf' or 'both', "
                f"not {self._output_format!r}"
            )

        if run_options["gravity_scale"] is not None:
            self._gravity_scale = run_options["gravity_scale"]

        t0 = run_options["t0"]
        T = run_options["T"]
        h = run_options["h"]

        # cold restart: the output steps are in the step index, or else in
        # the time column of the dynamic table
        times = set(self.step_rows("dynamic")[0])
        if len(times) > 0:
            t0 = float(max(times))

        # Time-related parameters for this simulation run
        self._k0 = 1 + int(t0 / h)
        self._k = self._k0
        kT = self._k0 + int((T - t0) / h)
        if T > t0:
            self.print_verbose("")
            msg = f"Simulation will run from time {t0:.4f} "
            msg += f"to {T:.4f}s, "
            msg += f"step {self._k0} to step {kT} (h={h}, "
            msg += "times=[{},{}])".format(
                min(times) if len(times) > 0 else "?",
                max(times) if len(times) > 0 else "?",
            )
            self.print_verbose(msg)
            self.print_verbose("")
        else:
            msg = f"Simulation time {t0} >= T={T}, exiting."
            self.print_verbose(msg)
            sys.exit(0)

        if self._output_format != "siconos":
            vtkhdf_filename = f"{os.path.splitext(self._io_filename)[0]}.vtkhdf"
            self._vtkhdf_shapes = siconos.io.vtkhdf.write_shapes_and_state(
                self._data,
                self._dimension,
                vtkhdf_filename,
                contacts=self._output_contact_forces,
                disks=run_options.get("output_vtkhdf_disks", False),
            )
            files = siconos.io.vtkhdf.companion_filenames(vtkhdf_filename)
            state, static_filename = files.state, files.static
            self.print_verbose(
                f"bodies written in {vtkhdf_filename}, view: paraview --state={state}"
            )
            # a restart continues the steps of the file
            self._vtkhdf_append = len(times) > 0
            self._vtkhdf_writer = siconos.io.vtkhdf.BodiesWriter(
                vtkhdf_filename,
                compression=self._use_compression,
                append=self._vtkhdf_append,
            )
            if self._output_contact_forces:
                self._vtkhdf_contacts_writer = siconos.io.vtkhdf.BodiesWriter(
                    files.contacts,
                    compression=self._use_compression,
                    append=self._vtkhdf_append,
                )
            if self._vtkhdf_shapes.fem:
                self._vtkhdf_fem_writer = siconos.io.vtkhdf.FemWriter(
                    files.fem, self._vtkhdf_shapes.fem, append=self._vtkhdf_append
                )
            if self._vtkhdf_shapes.has_static:
                self._vtkhdf_static_writer = siconos.io.vtkhdf.StaticWriter(
                    static_filename,
                    compression=self._use_compression,
                    append=self._vtkhdf_append,
                )

        svg_options = dict(run_options.get("svg_options") or {})
        if (
            run_options.get("svg_output")
            or svg_options.get("animate")
            or (svg_options.get("strobe"))
        ):
            if self._dimension != 2:
                siconos.io.tools.warn("svg_output: 2D simulations only, ignored")
            else:
                # the title: the scheme of svg_options, else the scheme that
                # runs (set below, once the integrator is inserted)
                self._svg_scheme_given = "scheme" in svg_options
                svg_options.setdefault(
                    "scheme", siconos.io.svg.scheme_name(run_options["osi"])
                )
                svg_options.setdefault("length_unit", run_options["gravity_scale"])
                self._svg = siconos.io.svg.RunPictures(
                    self._io_filename,
                    siconos.io.vtkhdf.ShapeTable(self._data, self._dimension),
                    siconos.io.svg.parse_times(run_options.get("svg_output") or ()),
                    h,
                    siconos.io.vtkhdf.FemMeshes(self._data),
                    **svg_options,
                )
                if len(times) > 0:
                    # a restart: the votes of the steps of the file
                    self._svg.preload(self._data)

        # Respect run() parameter for multipoints_iterations for
        # backwards compatibility, but this is overridden by
        # SiconosBulletOptions if one is provided.
        multipoints_iterations = run_options.get("multipoints_iterations")
        bullet_options = run_options.get("bullet_options")
        vnative_options = run_options.get("vnative_options")
        if (multipoints_iterations is not None) and (bullet_options is not None):
            msg = "[io.mechanics] run(): one cannot give multipoints_iterations"
            msg += " and bullet_options simultaneously. \n"
            msg += "                             multipoints_iterations will be marked"
            msg += " as obsolete. use preferably bullet_options\n"
            msg += "                             with"
            msg += " bullet_options.perturbationIterations and"
            msg += "bullet_options.minimumPointsPerturbationThreshold."
            raise RuntimeError(msg)

        if (
            bullet_options is None and self.config.use_bullet
        ):  # siconos.mechanics.have_bullet:
            bullet_options = self.config.bullet.SiconosBulletOptions()
            if multipoints_iterations:
                bullet_options.perturbationIterations = 3 * multipoints_iterations
                bullet_options.minimumPointsPerturbationThreshold = (
                    3 * multipoints_iterations
                )

        # MB: this may be in conflict with 'dimension' attribute
        if bullet_options is not None and self.config.bullet is not None:
            # we are using bullet
            if (
                self._dimension == 2
                and bullet_options.dimension != self.config.bullet.TwoD
            ):
                self.print_verbose(
                    """Warning. The infered dimention in attrs["dimension"] is 2D
                    but the bullet_options are not consistent
                    we impose bullet_options.dimension == self.config.bullet.TwoD"""
                )
                bullet_options.dimension = self.config.bullet.TwoD
        else:
            if self._out.attrs.get("dimension", None) is None:
                # this is a second place to set the default
                self._dimension = 3

        if self.config.backend == "vnative":
            if vnative_options is None:
                vnative_options = sio.SpaceFilterOptions()
            self._interman = interaction_manager(vnative_options)
        else:
            self._interman = interaction_manager(bullet_options)

        joints = list(self.joints())
        if hasattr(self._interman, "useEqualityConstraints"):
            if len(joints) == 0:
                self._interman.useEqualityConstraints(False)
            else:
                self._interman.useEqualityConstraints(True)

        # (0) NonSmooth Dynamical Systems definition
        self._nsds = sm.NonSmoothDynamicalSystem(t0, T)
        nsds = self._nsds

        self.print_verbose("import scene ...")
        body_class = run_options.get("body_class")
        shape_class = run_options.get("shape_class")
        face_class = run_options.get("face_class")
        edge_class = run_options.get("egde_class")

        self.import_scene(t0, body_class, shape_class, face_class, edge_class)

        self._output_contact_index_set = run_options.get("output_contact_index_set")

        # (1) OneStepIntegrators
        osi = run_options.get("osi")
        self._osi = osi(run_options.get("theta"))
        if run_options.get("gamma"):
            # a property in the pybind11 integrators (its setter: setGamma)
            if hasattr(self._osi, "setGamma"):
                self._osi.setGamma(run_options.get("gamma"))
            else:
                self._osi.gamma = run_options.get("gamma")
        if run_options.get("constraint_activation_threshold"):
            self._osi.setConstraintActivationThreshold(
                run_options["constraint_activation_threshold"]
            )

        if run_options.get("activate_with_negative_relative_velocity"):
            self._osi.setActivateWithNegativeRelativeVelocity(
                run_options["activate_with_negative_relative_velocity"]
            )

        if run_options.get("constraint_activation_threshold_velocity"):
            self._osi.setConstraintActivationThresholdVelocity(
                run_options["constraint_activation_threshold_velocity"]
            )

        # (2) Time discretisation --
        if self.config.backend != "vnative":
            timedisc = simu.TimeDiscretisation(t0, h)
        else:
            # cannot override simu, why ?
            timedisc = sio.TimeDiscretisation(t0, h)

        # (3) choice of default OneStepNonSmoothProblem
        # w.r.t the type of nslaws
        nslaw_type_list = []
        for name in self._format_adaptor["nslaws"]:
            nslaw_type_list.append(self._format_adaptor["nslaws"][name].attrs["type"])

        # print(set(nslaw_type_list))

        # This trick is used to add the EqualityConditionNSL
        # to the list of nslaw type
        # this must be improved by adding the EqualityConditionNSL
        # in self._format_adaptor["nslaws"]
        # when a joint is imported.
        # For the moment, the nslaw is implicitely added
        # when we import_joint but is not stored
        # self._format_adaptor["nslaws"]

        if len(joints) > 0:
            nslaw_type_list.append("EqualityConditionNSL")

        nb_of_nslaw_type = len(set(nslaw_type_list))

        # Check nslaw/OSI compatibility
        if osi == integrators.MoreauJeanGOSI:
            checknsl = "NewtonImpactFrictionNSL" in set(
                nslaw_type_list
            ) or "NewtonImpactRollingFrictionNSL" in set(nslaw_type_list)
            if not checknsl:
                msg = "MoreauJeanGOSI can only deal "
                msg += "with NewtonImpactFrictionNSL or NewtonImpactRollingFrictionNSL."
                raise RuntimeError(msg)
            if nb_of_nslaw_type > 1:
                msg = "MoreauJeanGOSI cannot only deal with multiple"
                msg += "impact laws at the same time "
                raise RuntimeError(msg)

        # Creates and initialises the one-step nonsmooth problem.
        # The OSI and/or the nonsmooth law drives the choice.

        # rationale for choosing numerics solver options
        # if solver_option is None --> we leave Siconos/kernel choosing the default option
        # else we use the user solver_options
        solver_options = run_options.get("solver_options")
        if solver_options is None and self.config.backend == "vnative":
            # the vnative FrictionContact needs its options (2D frictional
            # contact): the default solver of the other backends
            solver_options = sn.SolverOptions(sn.solver_ids.SICONOS_FRICTION_2D_NSGS)
        osnspb_max_size = run_options.get("osnspb_max_size")
        osnspb_assembly_type = run_options.get("osns_assembly_type")
        friction_contact_trace_params = run_options.get("friction_contact_trace_params")
        if friction_contact_trace_params is None:
            # Global friction contact.
            if osi == integrators.MoreauJeanGOSI:
                if "NewtonImpactFrictionNSL" in set(nslaw_type_list):
                    if solver_options is None:
                        osnspb = nsf.GlobalFrictionContact(self._dimension)
                    else:
                        osnspb = nsf.GlobalFrictionContact(
                            self._dimension, solver_options
                        )
                elif "NewtonImpactRollingFrictionNSL" in set(nslaw_type_list):
                    if self._dimension == 3:
                        dimension_contact = 5
                    elif self._dimension == 2:
                        dimension_contact = 3
                    if solver_options is None:
                        osnspb = nsf.GlobalRollingFrictionContact(dimension_contact)
                    else:
                        osnspb = nsf.GlobalRollingFrictionContact(
                            dimension_contact, solver_options
                        )

                osnspb.setMStorageType(sn.params.NM_SPARSE)
                # if sid == sn.solver_ids.SICONOS_GLOBAL_FRICTION_3D_ADMM:
                #     osnspb.setMStorageType(sn.params.NM_SPARSE)
                #     # which is the default for gfc in kernel, is it?
                # else:
                #     osnspb.setMStorageType(sn.params.NM_SPARSE_BLOCK)
                osnspb.setMaxSize(osnspb_max_size)
            else:
                if "EqualityConditionNSL" in set(nslaw_type_list):
                    if solver_options is None:
                        osnspb = nsf.GenericMechanical()
                    else:
                        osnspb = nsf.GenericMechanical(solver_options)
                elif "BinaryCohesiveNSL" in set(nslaw_type_list):
                    if self._dimension == 3:
                        dimension_contact = 3
                    elif self._dimension == 2:
                        dimension_contact = 2
                    if solver_options is None:
                        osnspb = nsf.CohesiveFrictionContact(dimension_contact)
                    else:
                        osnspb = nsf.CohesiveFrictionContact(
                            dimension_contact, solver_options
                        )
                else:
                    if (
                        ("NewtonImpactFrictionNSL" in set(nslaw_type_list))
                        or ("FremondImpactFrictionNSL" in set(nslaw_type_list))
                        or (len(set(nslaw_type_list)) == 0)
                    ):
                        if solver_options is None:
                            osnspb = nsf.FrictionContact(self._dimension)
                        else:
                            osnspb = nsf.FrictionContact(
                                self._dimension, solver_options
                            )
                        osnspb.setMaxSize(osnspb_max_size)
                        osnspb.setMStorageType(sn.params.NM_SPARSE_BLOCK)

                    elif "NewtonImpactRollingFrictionNSL" in set(nslaw_type_list):
                        if self._dimension == 3:
                            dimension_contact = 5
                        elif self._dimension == 2:
                            dimension_contact = 3
                        if solver_options is None:
                            osnspb = nsf.RollingFrictionContact(dimension_contact)
                        else:
                            osnspb = nsf.RollingFrictionContact(
                                dimension_contact, solver_options
                            )
                    else:
                        msg = "Unknown nslaw type"
                        msg += str(set(nslaw_type_list))
                        raise RuntimeError(msg)

            if osnspb_assembly_type:
                osnspb.setMStorageType(sn.params.NM_SPARSE)
                osnspb.setAssemblyType(osnspb_assembly_type)

        else:  # With trace
            if self.config.backend == "vnative":
                osnspb = nsf.FrictionContact(self._dimension, solver_options)

                vnative_tp = nsf.TraceParams(friction_contact_trace_params)
                osnspb.handle().set_trace_params(vnative_tp.handle())
                osnspb.handle().set_trace(True)
            else:
                if solver_options is None:
                    solver_options = sn.SolverOptions(
                        sn.solver_ids.SICONOS_FRICTION_3D_NSGS
                    )
                # sid = solver_options.solverId
                if osi == integrators.MoreauJeanGOSI:
                    if "NewtonImpactFrictionNSL" in set(nslaw_type_list):
                        osnspb = GFCTrace(
                            3, solver_options, friction_contact_trace_params, nsds
                        )
                        osnspb.setMStorageType(sn.params.NM_SPARSE)
                        osnspb.setMaxSize(osnspb_max_size)
                    elif "NewtonImpactRollingFrictionNSL" in set(nslaw_type_list):
                        osnspb = GRFCTrace(
                            5, solver_options, friction_contact_trace_params, nsds
                        )
                        osnspb.setMStorageType(sn.params.NM_SPARSE)
                        osnspb.setMaxSize(osnspb_max_size)
                    else:
                        msg = "Unknown nslaw type"
                        msg += str(set(nslaw_type_list))
                        raise RuntimeError(msg)
                else:
                    osnspb = FCTrace(
                        3, solver_options, friction_contact_trace_params, nsds
                    )
                    osnspb.setMaxSize(osnspb_max_size)
                    osnspb.setMStorageType(sn.params.NM_SPARSE_BLOCK)

        numerics_verbose = run_options.get("numerics_verbose")
        osnspb.setNumericsVerboseMode(numerics_verbose)
        if numerics_verbose:
            sn.numerics_set_verbose(run_options.get("numerics_verbose_level"))

        # keep previous solution
        osnspb.setKeepLambdaAndYState(True)

        self._osnspb = osnspb

        # (6) Simulation setup with (1) (2) (3) (4) (5)
        if self._time_stepping_class == simu.TimeSteppingDirectProjection:
            if run_options["solver_options_pos"] is None:
                osnspb_pos = nsf.MLCPProjectOnConstraints(
                    sn.solver_ids.SICONOS_MLCP_ENUM, 1.0
                )
            else:
                osnspb_pos = nsf.MLCPProjectOnConstraints(
                    run_options["solver_options_pos"], 1.0
                )

            osnspb_pos.setMaxSize(osnspb_max_size)
            osnspb_pos.setMStorageType(sn.params.NM_DENSE)
            # "not yet implemented for sparse storage"
            osnspb_pos.setNumericsVerboseMode(numerics_verbose)
            osnspb_pos.setKeepLambdaAndYState(True)
            simulation = self._time_stepping_class(
                nsds, timedisc, self._osi, osnspb, osnspb_pos
            )
            simulation.setProjectionMaxIteration(run_options["projection_itermax"])
            simulation.setConstraintTolUnilateral(
                run_options["projection_tolerance_unilateral"]
            )
            simulation.setConstraintTol(run_options["projection_tolerance"])
        else:
            simulation = self._time_stepping_class(nsds, timedisc)
            simulation.insertIntegrator(self._osi)
            simulation.insertNonSmoothProblem(osnspb)

        simulation.insertInteractionManager(self._interman)

        simulation.setNewtonOptions(run_options["Newton_options"])
        simulation.setNewtonMaxIteration(run_options["Newton_max_iter"])
        simulation.setNewtonTolerance(run_options["Newton_tolerance"])
        simulation.setNewtonWarningOnNonConvergence(
            run_options["Newton_warning_on_nonconvergence"]
        )
        simulation.setWarningNonsmoothSolver(run_options["Warning_nonsmooth_solver"])

        simulation.setSkipLastUpdateOutput(run_options.get("skip_last_update_output"))
        simulation.setSkipLastUpdateInput(run_options.get("skip_last_update_input"))
        simulation.setSkipResetLambdas(run_options.get("skip_reset_lambdas"))

        verbose = run_options.get("verbose")
        if verbose:
            simulation.setDisplayNewtonConvergence(
                run_options.get("display_Newton_convergence")
            )

        self._simulation = simulation

        # time step necessary for output
        if self.config.backend == "vnative":
            self._io.setSimulation(self._simulation)

        if len(self._format_adaptor["plugins"]) > 0:
            self.print_verbose("import plugins ...")
            self.import_plugins()

        if len(self._format_adaptor["external_functions"]) > 0:
            self.print_verbose("import external functions ...")
            self.import_external_functions()
        controller = run_options.get("controller")
        if controller is not None:
            controller.initialize(self)

        self._start_run_iteration_hook = run_options.get("start_run_iteration_hook")
        if self._start_run_iteration_hook is not None:
            self._start_run_iteration_hook.initialize(self)
        self._end_run_iteration_hook = run_options.get("end_run_iteration_hook")
        if self._end_run_iteration_hook is not None:
            self._end_run_iteration_hook.initialize(self)
        self._before_next_step_iteration_hook = run_options.get(
            "before_next_step_iteration_hook"
        )
        if self._before_next_step_iteration_hook is not None:
            self._before_next_step_iteration_hook.initialize(self)

        # fem/mesh indices
        for name, obj in self._format_adaptor["input"].items():
            if obj.attrs.get("material") is not None:  # FEM object
                ds_id = int(obj.attrs["id"])
                # mapping
                fem_ds = self._nsds.dynamicalSystem(ds_id)
                fem_model = fem_ds._fesolid.FEModel()
                mesh = fem_model.mesh()

                dof_to_vertex = []
                for v_idx, vertex in enumerate(mesh.vertices()):
                    node = fem_model.vertexToNode(vertex)
                    if node:
                        dofs = node.global_dof_index()
                        if len(dofs) >= 2:
                            dof_to_vertex.append(
                                (dofs[0], dofs[1], v_idx, vertex.y(), vertex.x())
                            )

                dof_to_vertex.sort(key=lambda x: (x[3], x[4]))  # spatial order

                dof_indices = np.array(
                    [(d[0], d[1]) for d in dof_to_vertex], dtype=np.int32
                ).flatten()
                coords = np.array(
                    [[d[4], d[3], 0.0] for d in dof_to_vertex], dtype=np.float64
                )

                self._fem_dof_mappings[ds_id] = {
                    "dof_indices": dof_indices,
                    "coords": coords,
                    "n_vertices": len(dof_to_vertex),
                    # NOTE: fem_model.elements() returns every raw mesh
                    # entity (points, lines, triangles); numT3Elements()
                    # matches the actual number of per-element strain/
                    # stress entries produced by computeStrainTensor()/
                    # computeStressTensor() (T3 only).
                    "num_elements": fem_model.numT3Elements(),
                }

                # Write coords once
                coord_name = f"fem_coords_{ds_id}"
                if coord_name not in self._data:
                    self._data.create_dataset(coord_name, data=coords)
                # the dof of M and K (fem_mass_, fem_stiffness_) of each
                # column of the spatial-order tables, once
                dof_name = f"fem_dof_indices_{ds_id}"
                if dof_name not in self._data:
                    self._data.create_dataset(
                        dof_name, data=dof_indices.astype(np.int64)
                    )

        if self.config.backend == "vnative":
            self.output_fem_stiffness()
            self.output_fem_mass()

        # vnative: the pictures titled with the scheme that runs, as the
        # siconos_svg converter titles them from the run options
        integrator_scheme = getattr(self._io, "integratorScheme", None)
        if (
            self._svg is not None
            and not self._svg_scheme_given
            and integrator_scheme is not None
        ):
            self._svg.picture.scheme = integrator_scheme()

        self.print_verbose("first output static and dynamic objects ...")
        self.init_step_index()
        self.begin_output_step()
        self.output_static_objects()
        self.output_bodies(initial=True)
        if self._svg is not None:
            self.output_svg(output_step=True)

        if self._should_output_domains:
            self.log(self.output_domains, run_options["with_timer"])()
        self.end_output_step(self.current_time())

        self.output_run_options()

        self.print_verbose("start simulation ...")
        self._initializing = False

    def solver_verbose(self, number_of_contacts):
        so = self._simulation.oneStepNSProblem(0).numericsSolverOptions()
        if self.config.backend == "vnative":
            # need a fix in bridge.py
            iterations = so.iparam(sn.params.SICONOS_IPARAM_ITER_DONE)
            precision = so.dparam(sn.params.SICONOS_DPARAM_RESIDU)
        else:
            iterations = so.iparam[sn.params.SICONOS_IPARAM_ITER_DONE]
            precision = so.dparam[sn.params.SICONOS_DPARAM_RESIDU]

        solver_output = {}
        mask = "|      "
        solver_output["solver iter"] = [iterations, mask + "{:<10d}"]
        solver_output["solver error"] = [precision, mask + "{:8.4e}"]

        print_violation = None

        if self._run_options.get("violation_verbose") and number_of_contacts > 0:
            print_violation = {}
            if len(self._simulation.y_output(0, 0)) > 0:
                y = self._simulation.y_output(0, 0)
                yplus = np.zeros((2, len(y)))
                yplus[0, :] = y
                y = np.min(yplus, axis=1)
                violation_max = np.max(-y)
                if (
                    self._collision_margin is not None
                    and violation_max >= self._collision_margin
                ):
                    self.print_verbose(
                        "  violation max is larger than the collision_margin"
                    )
                lam = self._simulation.lambda_input(1, 0)
                print_violation["violation max"] = [violation_max, mask + "{:8.4e}"]
                print_violation["reaction max"] = [np.max(lam), mask + "{:8.4e}"]

            if len(self._simulation.y_output(1, 0)) > 0:
                v = self._simulation.y_output(1, 0)
                vplus = np.zeros((2, len(v)))
                vplus[0, :] = v
                v = np.max(vplus, axis=1)
                print_violation["velocity max"] = [np.max(v), mask + "{:8.4e}"]
                print_violation["velocity min"] = [np.min(v), mask + "{:8.4e}"]

        if print_violation is not None:
            print_solver_verbose = {**solver_output, **print_violation}
        else:
            print_solver_verbose = solver_output

        # print banner
        ll = [f"| {k:<14} " for k in print_solver_verbose]
        ll.append("|")
        self.print_verbose(" ".join(ll))

        # print results
        ll = []
        for k in print_solver_verbose:
            fmt = print_solver_verbose[k][1]
            value = print_solver_verbose[k][0]
            ll.append(fmt.format(value))
        ll.append("|")
        self.print_verbose(" ".join(ll))

    def contact_statistics_verbose(self):
        # Note these are not the same and neither is correct.
        # "_interman.statistics" gives the number of contacts
        # collected by the collision engine, but it's possible some
        # are not in indexset1.  Meanwhile checking the size of
        # the non-smooth problem is wrong when there are joints.
        if self.config.use_bullet:
            number_of_contacts = self._interman.statistics().new_interactions_created
            number_of_contacts += (
                self._interman.statistics().existing_interactions_processed
            )
            if self._verbose and number_of_contacts > 0:
                bullet_statistics = self._interman.statistics()
                self.print_verbose(
                    "bullet_statistics:",
                    "new_interactions_created :",
                    bullet_statistics.new_interactions_created,
                    "existing_interactions_processed :",
                    bullet_statistics.existing_interactions_processed,
                    "interaction_warnings :",
                    bullet_statistics.interaction_warnings,
                )
                self.print_verbose(
                    "number of contacts",
                    number_of_contacts,
                    "(detected)",
                    self._osnspb.getSizeOutput // self._dimension,
                    "(active at velocity level. approx)",
                )
                # self.print_solver_infos()

        else:
            if self.config.backend != "vnative":
                number_of_contacts = self._osnspb.getSizeOutput // self._dimension
            else:
                number_of_contacts = self._osnspb.getSizeOutput() // self._dimension

            if self._run_options["verbose"] and number_of_contacts > 0:
                msg = "number of active contacts at the velocity level (approx)"
                self.print_verbose(msg, number_of_contacts)
                self.print_solver_infos()

        return number_of_contacts

    def run_loop(self):
        verbose = self._run_options.get("verbose")
        self._verbose = verbose
        with_timer = self._run_options.get("with_timer")
        body_class = self._run_options.get("body_class")
        shape_class = self._run_options.get("shape_class")
        face_class = self._run_options.get("face_class")
        edge_class = self._run_options.get("edge_class")
        controller = self._run_options.get("controller")
        friction_contact_trace_params = self._run_options.get(
            "friction_contact_trace_params"
        )
        exit_tolerance = self._run_options.get("exit_tolerance")
        t0 = self._run_options.get("t0")
        T = self._run_options.get("T")
        h = self._run_options.get("h")

        while self._simulation.hasNextEvent():
            if self._run_options.get("verbose_progress"):
                self.print_verbose(
                    "step",
                    self._k,
                    "of",
                    self._k0 + int((T - t0) / h) - 1,
                    f" time : {self.current_time():12.8f}",
                )

            if self._start_run_iteration_hook is not None and (
                self.log(self._start_run_iteration_hook.call, with_timer, after=False)(
                    self._k
                )
                is False
            ):
                break

            self.log(self.import_births, with_timer)(
                body_class, shape_class, face_class, edge_class
            )

            self.log(self.execute_deaths, with_timer)()

            if controller is not None:
                controller.step()

            if friction_contact_trace_params is not None:
                self._osnspb._stepcounter = self._k

            if self._run_options.get("explode_computeOneStep_in_python"):
                if self._time_stepping_class == simu.TimeStepping:
                    self.log(self.computeOneStep_python, with_timer, after=False)(
                        with_timer
                    )
                else:
                    self.print_verbose(
                        "| [warning]. simulation of type",
                        self._time_stepping_clasimu.__name__,
                        " has no exploded version",
                    )
                    if self.config.backend == "vnative":
                        self.log(self._simulation.updateInteractions, with_timer)()
                    self.log(self._simulation.computeOneStep, with_timer)()
            else:
                # vnative compute_one_step does not run the space filter: this
                # call is the only per-step contact detection
                if self.config.backend == "vnative":
                    self.log(self._simulation.updateInteractions, with_timer)()
                self.log(self._simulation.computeOneStep, with_timer)()
                if self.config.backend == "vnative":

                    def numerics_solver_duration():
                        return [
                            0,
                            self._simulation.handle()
                            .one_step_nonsmooth_problem()
                            .solver_duration_seconds(),
                        ]

                    self.log(
                        numerics_solver_duration,
                        with_timer,
                        after=True,
                        already_done=True,
                    )()
                    siconos.io.mechanics_hdf5.group(self.log_data(), "vnative")
                    siconos.io.mechanics_hdf5.add_line(
                        siconos.io.mechanics_hdf5.data(
                            self.log_data()["vnative"], "number_of_contacts", 1
                        ),
                        self._simulation.handle()
                        .one_step_nonsmooth_problem()
                        .number_of_contacts(),
                    )
                    siconos.io.mechanics_hdf5.add_line(
                        siconos.io.mechanics_hdf5.data(
                            self.log_data()["vnative"], "number_of_iterations", 1
                        ),
                        self._simulation.handle()
                        .one_step_nonsmooth_problem()
                        .number_of_iterations(),
                    )

            number_of_contacts = self.log(self.contact_statistics_verbose, with_timer)()

            self.log(self.solver_verbose, with_timer)(number_of_contacts)

            cond = self._output_frequency and (self._k % self._output_frequency == 0)
            if cond or self._k == 1:
                if verbose:
                    self.print_verbose(
                        "output results in hdf5 file at step ",
                        self._k,
                    )

                self.log(self.output_results, with_timer)()

            if self._svg is not None:
                self.log(self.output_svg, with_timer)(cond or self._k == 1)

            if self._output_backup and (
                self._k % self._output_backup_frequency == 0 or self._k == 1
            ):
                # close io file, hdf5 memory is cleaned
                self._out.close()
                try:
                    shutil.copyfile(self._io_filename, self._io_filename_backup)
                except shutil.Error as e:
                    siconos.io.tools.warn(str(e))
                # open the file again: it exists, "w" would truncate it
                finally:
                    if self._mode == "w":
                        self._mode = "r+"
                    self.__enter__()

            self.log(self._simulation.clearNSDSChangeLog, with_timer)()

            if exit_tolerance:
                solver_options = self._osnspb.numericsSolverOptions()
                precision = solver_options.dparam[sn.params.SICONOS_DPARAM_RESIDU]
                if precision > exit_tolerance:
                    print("precision is larger exit_tolerance")
                    return False

            if self._before_next_step_iteration_hook is not None and (
                self.log(self._before_next_step_iteration_hook.call, with_timer)(
                    self._k
                )
                is False
            ):
                break

            self.log(self._simulation.nextStep, with_timer)()

            if self._end_run_iteration_hook is not None and (
                self.log(self._end_run_iteration_hook.call, with_timer)(self._k)
                is False
            ):
                break

            self.print_verbose("")
            self._k += 1

        return True

    def output_timer_at_the_end(self):
        if len(self._timing) > 0:
            for k in self._timing:
                siconos.io.mechanics_hdf5.group(self.log_data(), k)
                timing_data = np.array(self._timing[k])
                data_set = siconos.io.mechanics_hdf5.data(
                    self.log_data()[k], "timing", 1
                )
                current_line = data_set.shape[0]
                data_set.resize(current_line + timing_data.shape[0], 0)
                data_set[current_line : current_line + timing_data.shape[0]] = (
                    timing_data[:].reshape(timing_data.shape[0], 1)
                )

    def run(self, *args, **kwargs):
        build_from_kwargs = self.build_run_options_from_old_arguments_in_kwargs(
            *args, **kwargs
        )

        if build_from_kwargs:
            run_options_default = MechanicsHdf5Runner_run_options()
            print("run_options = MechanicsHdf5Runner_run_options()")
            for k in self._run_options:
                if k in kwargs and kwargs[k] is not run_options_default[k]:
                    # print('arg', kwargs[k],run_options_default[k] )
                    # print('diff', kwargs[k],run_options_default[k] )
                    print(f'run_options["{k}"]={kwargs[k]}')

            # input('Enter a key to continue')

        with_timer = self._run_options.get("with_timer")

        try:
            info = self.log(self.run_initialize, with_timer)()
            info = self.log(self.run_loop, with_timer)()
            if self._svg is not None:
                self._svg.finish()
        finally:
            for writer in (
                self._vtkhdf_writer,
                self._vtkhdf_static_writer,
                self._vtkhdf_contacts_writer,
                self._vtkhdf_fem_writer,
            ):
                if writer is not None:
                    writer.close()
            self._vtkhdf_writer = self._vtkhdf_fem_writer = None
            self._vtkhdf_static_writer = self._vtkhdf_contacts_writer = None

        if with_timer and self._run_options["with_timer_output_at_the_end"]:
            self.output_timer_at_the_end()

        return info
