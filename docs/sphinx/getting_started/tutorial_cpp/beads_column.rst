.. SPDX-FileCopyrightText: INRIA
..
.. SPDX-License-Identifier: Apache-2.0

.. _beads_column_example:

Tutorial: a column of beads
==========================================

.. highlight:: c++

This tutorial deals with a column of beads subject to
gravity. It introduces linear Lagrangian systems with linear Lagrangian
relations and the Newton impact law.

Building the nonsmooth dynamical system
---------------------------------------

As shown in the figure below, we consider a ball of mass :math:`m` and radius :math:`R`, described by 3 generalized coordinates :math:`q=(z,x,\theta)`.
The ball is subject to gravity :math:`g`. The system also includes a rigid plane, defined by its position :math:`h` along
the axis Oz. We assume that the plane is fixed and not modeled as a dynamical system.

.. figure:: /figures/mechanics/BouncingBall/BouncingBall.*
   :width: 8cm
   :align: center

   fig 1: Coordinate system

The equation of motion of a ball is

.. math::

   M\ddot q = F_{ext}(t) + p \ \ with \ \ M=\left[\begin{array}{ccc}
   m &0 &0 \\
   0 & m & 0 \\
   0 & 0 & I
   \end{array}\right] \ \ , \ \ I = \frac{2}{5}mR^2 \ \ and \ \ F_{ext} = \left[\begin{array}{c}
   -m g \\
   0  \\
   0
   \end{array}\right]

with

* :math:`M` the inertia term, an :math:`n\times{}n` matrix;
* :math:`p` the force due to the nonsmooth law, i.e. the reaction at impact;
* :math:`F_{ext}(t):  \mathcal R \rightarrow \mathcal R^{n}` the given external force.

This is a linear time-invariant Lagrangian dynamical system, represented by the LagrangianLinearTIDS class (see :ref:`dynamical_systems`).

We now consider a column of "dsNumber" balls like the one above (mass and radius may differ; if necessary, variables are indexed by :math:`i`, the number of the ball). Each ball is governed by a linear system like the one written for a single ball, and may be in contact with the balls above and below it.

Let us now write the driver. We create a new directory and save the
:ref:`template <template_siconos_driver>` as ColumnOfBeadsTS.cpp. The complete drivers are in the
`siconos-tutorials repository <https://gricad-gitlab.univ-grenoble-alpes.fr/nonsmooth/siconos-tutorials>`_,
directory examples/mechanics/ColumnOfBeads (ColumnOfBeadsTS.cpp for time stepping,
BeadColumnED_NewtonLaw.cpp for the event-driven version).

The vectors and matrices are Eigen objects (see :ref:`siconos_algebra`); we use two short names::

  #include <SiconosKernel.hpp>

  using Matrix = siconos::algebra::SiconosMatrix;
  using Vector = siconos::algebra::SiconosVector;

We start by setting some parameters, like the number of balls, their initial positions and velocities and so on::

  // User-defined main parameters
  unsigned int nBeads = 10;     // the number of dynamical systems
  int nDof = 3;                 // degrees of freedom of each bead
  double t0 = 0;                // initial computation time
  double T = 2.0;               // final computation time
  double h = 0.0005;            // time step
  double position_init = 1.0;   // initial position of the lowest bead
  double velocity_init = 0.0;   // initial velocity of the lowest bead
  double initialGap = 0.25;     // initial distance between the centres of two beads
  double R = 0.1;               // radius of the beads
  double m = 1;                 // mass of the beads
  double g = 9.81;              // gravity

Then, we define the initial conditions of the balls, and create the
corresponding dynamical systems, all linear time-invariant Lagrangian systems
(:cpp:class:`siconos::modeling::LagrangianLinearTIDS`). All the balls have the same mass and radius.

Eigen does not initialize its objects: every vector and matrix is set to zero before being filled::

  // -------------------------
  // --- Dynamical systems ---
  // -------------------------

  Matrix mass{nDof, nDof};
  mass.setZero();
  mass(0, 0) = m;
  mass(1, 1) = m;
  mass(2, 2) = 2. / 5 * m * R * R;

  // q0[i] and v0[i]: initial position and velocity of ball i.
  std::vector<Vector> q0(nBeads), v0(nBeads);
  for (unsigned int i = 0; i < nBeads; i++) {
    q0[i] = Vector::Zero(nDof);
    v0[i] = Vector::Zero(nDof);
    q0[i](0) = position_init + i * initialGap;
    v0[i](0) = velocity_init;
  }

The external forces (gravity) are constant: they are given as a vector, with
``setConstantFext``. The ``alias_t`` tag tells the system to use the vector ``weight`` itself,
without copy (``copy_t`` would copy it), so ``weight`` must live as long as the systems. Forces that
depend on time would be given as a function instead, with ``setComputeFextFunction`` (see
:ref:`siconos_plugins`)::

  Vector weight{nDof};
  weight.setZero();
  weight(0) = -m * g;

  std::vector<std::shared_ptr<siconos::modeling::LagrangianLinearTIDS>> beads(nBeads);
  for (unsigned int i = 0; i < nBeads; i++) {
    beads[i] = std::make_shared<siconos::modeling::LagrangianLinearTIDS>(
        q0[i], v0[i], mass, siconos::algebra::copy_t);
    beads[i]->setConstantFext(weight, siconos::algebra::alias_t);
  }

The systems are gathered in the nonsmooth dynamical system, defined on the time interval
:math:`[t_0, T]`::

  auto columnOfBeads = std::make_shared<siconos::modeling::NonSmoothDynamicalSystem>(t0, T);
  for (unsigned int i = 0; i < nBeads; i++)
    columnOfBeads->insertDynamicalSystem(beads[i]);

Let us turn to the Interactions. The potential interactions are the contacts between beads and the
impact on the ground. Thus, for nBeads systems, there are nBeads-1 "bead-bead" Interactions plus
one between the "bottom bead" and the floor.

We start with the bead-floor Interaction: the bottom ball bounces on the rigid plane, which introduces a constraint on the position of the ball:
:math:`z-R-h\geq 0`.
To define an Interaction, we first need a relation between the local variables at contact and the global coordinates.
As local variables of the Interaction, we introduce :math:`y`, the distance between the ball and the floor, and :math:`\lambda`, the multiplier that corresponds to
the reaction at contact. The relation is then:

.. math::

   y =& Hq + b = [1 \ 0 \ 0] q - R - h \\
   p =& H^t \lambda

(below, we set h=0). It is a linear time-invariant Lagrangian relation,
:cpp:class:`siconos::modeling::LagrangianLinearTIR` (see :ref:`relations`).

.. compound::

   Finally, we need a nonsmooth law that defines the behaviour of the ball at impact.
   The unilateral constraint reads

   .. math:: 0 \leq y \perp \lambda \geq 0

   completed with a Newton impact law, with a restitution coefficient :math:`e` set to 0.9:

   .. math:: \textrm{if} \ y=0, \ \dot y(t^+) = -e \dot y(t^-)

   :math:`t^+` and :math:`t^-` being the post- and pre-impact times.

The first Interaction is built from the nonsmooth law and the relation, and linked to the bottom
bead::

  // --------------------
  // --- Interactions ---
  // --------------------
  double e = 0.9;
  auto nslaw = std::make_shared<siconos::modeling::NewtonImpactNSL>(e);

  Matrix H{1, nDof};
  H.setZero();
  H(0, 0) = 1.;
  Vector b{1};
  b << -R;
  auto relation = std::make_shared<siconos::modeling::LagrangianLinearTIR>(H, b);
  auto inter = std::make_shared<siconos::modeling::Interaction>(nslaw, relation);
  columnOfBeads->link(inter, beads[0]);

In the same way, the potential contact between two balls introduces new constraints:

:math:`(z_i-R_i)-(z_j-R_j)-h \geq 0`, if ball :math:`i` is on top of ball :math:`j`.

So, for the Interaction between balls :math:`i` and :math:`j`, with :math:`y` the distance between the two balls and :math:`\lambda` the multiplier, we get:

.. math::

   y =& HQ + b = [-1 \ 0 \ 0 \ 1 \ 0 \ 0]Q -R_j-R_i-h \\
   p =& H^t \lambda \\
   Q =& \left[\begin{array}{c}
   q_j \\
   q_i
   \end{array}\right]

With the same nonsmooth law as for the first Interaction::

  Matrix HOfBeads{1, 2 * nDof};
  HOfBeads.setZero();
  HOfBeads(0, 0) = -1.0;
  HOfBeads(0, 3) = 1.0;
  Vector bOfBeads{1};
  bOfBeads << -2 * R;
  std::vector<std::shared_ptr<siconos::modeling::Interaction>> interOfBeads(nBeads - 1);
  for (unsigned int i = 0; i < nBeads - 1; i++) {
    auto rel = std::make_shared<siconos::modeling::LagrangianLinearTIR>(HOfBeads, bOfBeads);
    interOfBeads[i] = std::make_shared<siconos::modeling::Interaction>(nslaw, rel);
    columnOfBeads->link(interOfBeads[i], beads[i], beads[i + 1]);
  }

Note that each Relation belongs to one and only one Interaction (unlike a NonSmoothLaw): that is
why a new relation is built for each Interaction. The order of the systems given to ``link``
matches the order of the blocks of :math:`Q`.

Here all the Interactions are declared at the beginning. The driver ColumnOfBeadsTS.cpp of the
tutorials instead links an Interaction only when the two beads come closer than a given distance
(a rough contact detection inside the time loop): the problem solved at each step is then smaller.

The Simulation
--------------

Time-Stepping scheme
""""""""""""""""""""

As a first example, we use Moreau's time-stepping scheme
(:cpp:class:`siconos::integrators::MoreauJeanOSI`), where the nonsmooth problem is written as an
LCP. The simulation is built from the nonsmooth dynamical system, the time discretisation, the
integrator (used for all the systems) and the one-step nonsmooth problem::

  // -- (1) OneStepIntegrator --
  double theta = 0.5;
  auto OSI = std::make_shared<siconos::integrators::MoreauJeanOSI>(theta);
  // -- (2) Time discretisation --
  auto t = std::make_shared<siconos::simulation::TimeDiscretisation>(t0, h);
  // -- (3) One-step nonsmooth problem (Lemke solver by default) --
  auto osnspb = std::make_shared<siconos::nonsmooth_formulations::LCP>();
  // -- (4) Simulation --
  auto s = std::make_shared<siconos::simulation::TimeStepping>(columnOfBeads, t, OSI, osnspb);

Event-Driven algorithm
""""""""""""""""""""""

In this second part, an event-driven algorithm is used to solve the problem. The principle of event-driven simulations is detailed in :ref:`event_driven`.

The dynamics are decomposed into "modes", time intervals where the dynamics are smooth, and discrete events, where the dynamics are nonsmooth.

Here, nonsmooth events are impacts between balls. Each time such an event is detected, a nonsmooth problem is formulated and solved (here as an LCP), while between events the systems are integrated with CVODE (CvodeOSI), an ODE solver with root finding.

During the integration, CVODE searches for the roots of some equations (the constraints, i.e. the
Interactions of the NonSmoothDynamicalSystem). Each time a root is found, a new nonsmooth event is
created and a nonsmooth problem must be formulated and solved. This requires two LCPs, one at the
"velocity" level (impact), and another at the "acceleration" level. The whole event-driven
algorithm for Lagrangian systems is described in :ref:`event_driven_lagrange`::

  auto OSI = std::make_shared<siconos::integrators::CvodeOSI>();
  auto t = std::make_shared<siconos::simulation::TimeDiscretisation>(t0, h);
  auto impact = std::make_shared<siconos::nonsmooth_formulations::LCP>();
  auto acceleration = std::make_shared<siconos::nonsmooth_formulations::LCP>();

  auto s = std::make_shared<siconos::simulation::EventDriven>(columnOfBeads, t);
  s->insertIntegrator(OSI);
  s->insertNonSmoothProblem(impact, siconos::simulation::SICONOS_OSNSP_ED_IMPACT);
  s->insertNonSmoothProblem(acceleration, siconos::simulation::SICONOS_OSNSP_ED_SMOOTH_ACC);

Simulation process
------------------

Time-Stepping
"""""""""""""

The simulation is initialized when the first step is computed. For the output, we save the
position and velocity of all the balls at each time step in a matrix::

  int N = ceil((T - t0) / h);  // Number of time steps
  unsigned int outputSize = 1 + 2 * nBeads;
  Matrix dataPlot(N + 1, outputSize);
  dataPlot.setZero();

  int k = 0;
  dataPlot(k, 0) = t0;
  for (unsigned int i = 0; i < nBeads; i++) {
    dataPlot(k, 1 + i * 2) = (*beads[i]->q())(0);
    dataPlot(k, 2 + i * 2) = (*beads[i]->velocity())(0);
  }

``q()`` and ``velocity()`` give access to the current state of a system. Next, we write::

  while (s->hasNextEvent()) {
    k++;
    s->computeOneStep();
    dataPlot(k, 0) = s->nextTime();
    for (unsigned int i = 0; i < nBeads; i++) {
      dataPlot(k, 1 + i * 2) = (*beads[i]->q())(0);
      dataPlot(k, 2 + i * 2) = (*beads[i]->velocity())(0);
    }
    s->nextStep();
  }

and to save the output file::

  siconos::algebra::io::write("result.dat", dataPlot, siconos::algebra::io::ASCII_OUT,
                              siconos::algebra::io::WriteType::nodim);

Event-Driven
""""""""""""

An EventDriven simulation roughly integrates between events, stops at each event and gives it a
special treatment. Events are handled by a specific object, the EventsManager, where events are
saved in chronological order. It belongs to the Simulation object and can be accessed with::

  auto eventsManager = s->eventsManager();

At the beginning, the manager holds the time events of the TimeDiscretisation (one per time step).

The simulation process then consists in:

* checking whether there is a "future" event;
* integrating the system until this future event is reached or until a nonsmooth event is found
  (``advanceToEvent``);
* processing the system at the event, for example, for a nonsmooth event, formulating and solving
  the LCPs, and scheduling the next events (``processEvents``).

Once again, this is only a summary; see :ref:`event_driven` for more details on the event-driven strategy.

The values saved in the objects are the last computed ones, here the post-impact values.
The previous values are saved in "memory" objects: at a nonsmooth event, we save both the pre- and
the post-impact values::

  int k = 0;
  while (s->hasNextEvent() && k < N) {
    dataPlot(k, 0) = s->startingTime();
    for (unsigned int i = 0; i < nBeads; i++) {
      dataPlot(k, 1 + i * 2) = (*beads[i]->q())(0);
      dataPlot(k, 2 + i * 2) = (*beads[i]->velocity())(0);
    }
    ++k;
    s->advanceToEvent();  // integrate up to the next event
    bool nonSmooth =
        eventsManager->nextEvent()->getType() == siconos::simulation::EventType::NS;
    s->processEvents();
    if (nonSmooth) {
      // pre-impact values
      dataPlot(k, 0) = s->startingTime();
      for (unsigned int i = 0; i < nBeads; i++) {
        dataPlot(k, 1 + i * 2) = beads[i]->qMemory().getSiconosVector(1)(0);
        dataPlot(k, 2 + i * 2) = beads[i]->velocityMemory().getSiconosVector(1)(0);
      }
      ++k;
    }
  }

The input file is completed with the headers and the try/catch block of the template.


Results
-------

You can now run in a terminal::

  siconos ColumnOfBeadsTS.cpp

and then plot the results, for example with gnuplot::

  gnuplot -persist result.gp

result.gp being a command file (see the one in examples/mechanics/ColumnOfBeads).

The results are shown in fig 2 below:

.. figure:: /figures/mechanics/MultiBeads/MultiBeads.*
   :align: center

   fig 2: Results of the MultiBeads simulation

.. highlight:: python
