// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include <pybind11/eigen.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <memory>

#include "Event.hpp"
#include "EventDriven.hpp"
#include "EventsManager.hpp"
#include "InteractionManager.hpp"
#include "NonSmoothDynamicalSystem.hpp"
#include "OneStepIntegrator.hpp"
#include "OneStepNSProblem.hpp"
#include "SimulationGraphs.hpp"
#include "SimulationTypes.hpp"
#include "TimeDiscretisation.hpp"
#include "TimeStepping.hpp"
#include "TimeSteppingDirectProjection.hpp"
#include "Topology.hpp"

namespace py = pybind11;

// PYBIND11_DECLARE_HOLDER_TYPE(T, std::shared_ptr<T>);

PYBIND11_MODULE(simulation, m) {
  m.doc() = "Siconos simulation module";

  py::class_<siconos::simulation::InteractionManager, py::smart_holder>(m,
                                                                        "InteractionManager")
      .def("updateInteractions", &siconos::simulation::InteractionManager::updateInteractions)
      .def("insertNonSmoothLaw", &siconos::simulation::InteractionManager::insertNonSmoothLaw)
      .def("nonSmoothLaw", &siconos::simulation::InteractionManager::nonSmoothLaw);

  py::class_<siconos::simulation::TimeDiscretisation, py::smart_holder>(m,
                                                                        "TimeDiscretisation")
      .def(py::init<double, double>());

  py::class_<siconos::simulation::Topology, py::smart_holder>(m, "Topology")
      .def("indexSetsSize", &siconos::simulation::Topology::indexSetsSize)
      .def("numberOfIndexSet", &siconos::simulation::Topology::numberOfIndexSet)
      .def("getDynamicalSystem",
           py::overload_cast<std::string>(&siconos::simulation::Topology::getDynamicalSystem,
                                          py::const_))
      .def("getInteraction", py::overload_cast<std::string>(
                                 &siconos::simulation::Topology::getInteraction, py::const_));

  // --- events (event-driven simulations, control toolbox) ---
  py::enum_<siconos::simulation::EventType>(m, "EventType", "type of an event")
      .value("TD", siconos::simulation::EventType::TD, "time discretisation event")
      .value("NS", siconos::simulation::EventType::NS,
             "nonsmooth event (impact, contact change)")
      .value("Sensor", siconos::simulation::EventType::Sensor)
      .value("Observer", siconos::simulation::EventType::Observer)
      .value("Actuator", siconos::simulation::EventType::Actuator)
      .value("UserDefined1", siconos::simulation::EventType::UserDefined1)
      .value("UserDefined2", siconos::simulation::EventType::UserDefined2);

  py::class_<siconos::simulation::Event, py::smart_holder>(m, "Event")
      .def("getType", &siconos::simulation::Event::getType, "type of the event (EventType)")
      .def("getDoubleTimeOfEvent", &siconos::simulation::Event::getDoubleTimeOfEvent,
           "time of the event")
      .def("display", &siconos::simulation::Event::display);

  py::class_<siconos::simulation::EventsManager, py::smart_holder>(m, "EventsManager")
      .def("currentEvent", &siconos::simulation::EventsManager::currentEvent,
           "the event at the starting time of the current integration")
      .def("nextEvent", &siconos::simulation::EventsManager::nextEvent,
           "the next event (its type tells whether the next step ends with an impact)")
      .def("hasNextEvent", &siconos::simulation::EventsManager::hasNextEvent)
      .def("startingTime", &siconos::simulation::EventsManager::startingTime)
      .def("nextTime", &siconos::simulation::EventsManager::nextTime)
      .def("display", &siconos::simulation::EventsManager::display);

  py::class_<siconos::simulation::Simulation, py::smart_holder>(m, "Simulation")
      .def("hasNextEvent", &siconos::simulation::Simulation::hasNextEvent)
      .def("advanceToEvent", &siconos::simulation::Simulation::advanceToEvent,
           "integrate up to the next event (time step end or detected nonsmooth event)")
      .def("processEvents", &siconos::simulation::Simulation::processEvents,
           "process the events at the current time (impacts, contact changes) and go on")
      .def("eventsManager", &siconos::simulation::Simulation::eventsManager)
      .def("timeStep", &siconos::simulation::Simulation::timeStep,
           "nextTime() - startingTime()")
      .def("nextTime", &siconos::simulation::Simulation::nextTime)
      .def("insertNonSmoothProblem", &siconos::simulation::Simulation::insertNonSmoothProblem,
           py::arg("osns"), py::arg("Id") = 0, "Insert a non-smooth problem into the system")
      .def("insertInteractionManager",
           &siconos::simulation::Simulation::insertInteractionManager, py::arg("manager"),
           "Set an object to automatically manage interactions during the simulation")
      .def("startingTime", &siconos::simulation::Simulation::startingTime,
           "get current time (ie starting point for current integration, time of currentEvent "
           "of eventsManager.)")
      .def("oneStepNSProblem", &siconos::simulation::Simulation::oneStepNSProblem,
           "get the OneStepNSProblem with the given id")
      .def("clearNSDSChangeLog", &siconos::simulation::Simulation::clearNSDSChangeLog,
           "clear the change log of the non-smooth dynamical system")
      .def("initializeOSIAssociations",
           &siconos::simulation::Simulation::initializeOSIAssociations,
           "initialize integrators-DS links in the NSDS graph")
      .def("initializeIndexSets", &siconos::simulation::Simulation::initializeIndexSets,
           "initialize integrators index sets")
      .def("applyNSDSChangelogForDS",
           &siconos::simulation::Simulation::applyNSDSChangelogForDS,
           "initialize/update all new dynamical systems and interactions")
      .def("computeInitialStateOfTheStep",
           &siconos::simulation::Simulation::computeInitialStateOfTheStep)
      .def("updateWorldFromDS", &siconos::simulation::Simulation::updateWorldFromDS)
      .def("updateInteractions", &siconos::simulation::Simulation::updateInteractions,
           "Call the interaction manager")
      .def("initializeNSDSChangelog",
           &siconos::simulation::Simulation::initializeNSDSChangelog,
           " initialize objects (DSs and Interations) found in the NSDS")
      .def("updateOutput", &siconos::simulation::Simulation::updateOutput,
           py::arg("level") = 0)
      .def("updateAndSwapAllOutput", &siconos::simulation::Simulation::updateAndSwapAllOutput)
      .def("updateWorldFromDS", &siconos::simulation::Simulation::updateWorldFromDS)
      .def("updateIndexSets", &siconos::simulation::Simulation::updateIndexSets,
           " update all index sets of the topology, using current states of the"
           "Interactions")
      .def("initializeOneStepNSProblem",
           &siconos::simulation::Simulation::initializeOneStepNSProblem)
      .def("computeOneStepNSProblem",
           &siconos::simulation::Simulation::computeOneStepNSProblem, py::arg("osnspb_number"))
      .def("firstInitialize", &siconos::simulation::Simulation::firstInitialize)
      .def("updateDSPlugins", &siconos::simulation::Simulation::updateDSPlugins)
      .def("computeResidu", &siconos::simulation::Simulation::computeResidu,
           "Compute the residu for all integrators")
      .def("updateAllInput", &siconos::simulation::Simulation::updateAllInput)
      .def("updateState", &siconos::simulation::Simulation::updateState, py::arg("level") = 0)
      .def("computeIteration", &siconos::simulation::Simulation::computeIteration)
      .def("y_output", &siconos::simulation::Simulation::y_output,
           py::return_value_policy::move)
      .def("lambda_input", &siconos::simulation::Simulation::lambda_input,
           py::return_value_policy::move)
      .def("indexSet", &siconos::simulation::Simulation::indexSet)
      .def_property_readonly("numberOfOSNSProblems",
                             &siconos::simulation::Simulation::numberOfOSNSProblems);

  py::class_<siconos::simulation::TimeStepping, siconos::simulation::Simulation,
             py::smart_holder>(m, "TimeStepping")
      .def(py::init<std::shared_ptr<siconos::modeling::NonSmoothDynamicalSystem>,
                    std::shared_ptr<siconos::simulation::TimeDiscretisation>,
                    std::shared_ptr<siconos::integrators::OneStepIntegrator>,
                    std::shared_ptr<siconos::nonsmooth_formulations::OneStepNSProblem>>())
      .def(py::init<std::shared_ptr<siconos::modeling::NonSmoothDynamicalSystem>,
                    std::shared_ptr<siconos::simulation::TimeDiscretisation>, int>(),
           py::arg("nsds"), py::arg("td"), py::arg("nb") = 0)
      .def("computeOneStep", &siconos::simulation::TimeStepping::computeOneStep)
      .def("nextStep", &siconos::simulation::TimeStepping::nextStep)
      .def("insertIntegrator", &siconos::simulation::TimeStepping::insertIntegrator)
      .def("setNewtonOptions", &siconos::simulation::TimeStepping::setNewtonOptions,
           py::arg("newton_options"))
      .def("setNewtonMaxIteration", &siconos::simulation::TimeStepping::setNewtonMaxIteration,
           py::arg("newton_max_iter"))
      .def("setNewtonTolerance", &siconos::simulation::TimeStepping::setNewtonTolerance,
           py::arg("newton_tol"))
      .def("setNewtonWarningOnNonConvergence",
           &siconos::simulation::TimeStepping::setNewtonWarningOnNonConvergence,
           py::arg("newton_warning"))
      .def("setWarningNonsmoothSolver",
           &siconos::simulation::TimeStepping::setWarningNonsmoothSolver,
           py::arg("nonsmooth_warning"))
      .def("setSkipLastUpdateOutput",
           &siconos::simulation::TimeStepping::setSkipLastUpdateOutput,
           py::arg("skip_last_update_output"))
      .def("setSkipLastUpdateInput",
           &siconos::simulation::TimeStepping::setSkipLastUpdateInput,
           py::arg("skip_last_update_input"))
      .def("setSkipResetLambdas", &siconos::simulation::TimeStepping::setSkipResetLambdas,
           py::arg("skip_reset_lambdas"))
      .def_property_readonly("skipResetLambdas",
                             &siconos::simulation::TimeStepping::skipResetLambdas)
      .def("setDisplayNewtonConvergence",
           &siconos::simulation::TimeStepping::setDisplayNewtonConvergence,
           py::arg("display_newton_convergence"))
      .def("resetLambdas", &siconos::simulation::TimeStepping::resetLambdas)
      .def_property_readonly("newtonTolerance",
                             &siconos::simulation::TimeStepping::newtonTolerance)
      .def_property_readonly("newtonMaxIteration",
                             &siconos::simulation::TimeStepping::newtonMaxIteration)
      .def_property_readonly("newtonOptions",
                             &siconos::simulation::TimeStepping::newtonOptions)
      .def("newtonCheckConvergence",
           &siconos::simulation::TimeStepping::newtonCheckConvergence)
      .def("displayNewtonConvergence",
           &siconos::simulation::TimeStepping::displayNewtonConvergence)
      .def("displayNewtonConvergenceInTheLoop",
           &siconos::simulation::TimeStepping::displayNewtonConvergenceInTheLoop)
      .def("displayNewtonConvergenceAtTheEnd",
           &siconos::simulation::TimeStepping::displayNewtonConvergenceAtTheEnd)
      .def("computeFreeState", &siconos::simulation::TimeStepping::computeFreeState)
      .def("DefaultCheckSolverOutput",
           &siconos::simulation::TimeStepping::DefaultCheckSolverOutput)
      .def("skipLastUpdateInput", &siconos::simulation::TimeStepping::skipLastUpdateInput)
      .def("skipLastUpdateOutput", &siconos::simulation::TimeStepping::skipLastUpdateOutput)
      .def("prepareNewtonIteration",
           &siconos::simulation::TimeStepping::prepareNewtonIteration);

  py::enum_<siconos::simulation::ProjectionUpdate>(
      m, "ProjectionUpdate",
      "update rule of the positions in the projection loop of the projected Moreau-Jean "
      "schemes (see docs/devel/TIME_STEPPING_SCHEMES.md#projection)")
      .value("incremental", siconos::simulation::ProjectionUpdate::incremental,
             "q_{j+1} = q_j + G(q_j)^T lambda_j, rhs g(q_j) (default, historical)")
      .value("from_origin", siconos::simulation::ProjectionUpdate::from_origin,
             "q_{j+1} = a + G(q_j)^T mu_j, rhs g(q_j) + G(q_j)(a - q_j): exact projection "
             "of a (Lagrangian systems only)");

  py::class_<siconos::simulation::TimeSteppingDirectProjection,
             siconos::simulation::TimeStepping, py::smart_holder>(
      m, "TimeSteppingDirectProjection")
      .def(py::init<std::shared_ptr<siconos::modeling::NonSmoothDynamicalSystem>,
                    std::shared_ptr<siconos::simulation::TimeDiscretisation>,
                    std::shared_ptr<siconos::integrators::OneStepIntegrator>,
                    std::shared_ptr<siconos::nonsmooth_formulations::OneStepNSProblem>,
                    std::shared_ptr<siconos::nonsmooth_formulations::OneStepNSProblem>,
                    unsigned int>(),
           py::arg("nsds"), py::arg("td"), py::arg("osi"), py::arg("osnspb_velo"),
           py::arg("osnspb_pos"), py::arg("level") = 1)
      .def("advanceToEvent",
           &siconos::simulation::TimeSteppingDirectProjection::advanceToEvent)
      .def("nextStep", &siconos::simulation::TimeSteppingDirectProjection::nextStep)
      .def("computeCriteria",
           &siconos::simulation::TimeSteppingDirectProjection::computeCriteria)
      .def("setProjectionMaxIteration",
           &siconos::simulation::TimeSteppingDirectProjection::setProjectionMaxIteration,
           py::arg("v"))
      .def("setConstraintTolUnilateral",
           &siconos::simulation::TimeSteppingDirectProjection::setConstraintTolUnilateral,
           py::arg("v"))
      .def("setConstraintTol",
           &siconos::simulation::TimeSteppingDirectProjection::setConstraintTol, py::arg("v"))
      .def("setProjectionUpdate",
           &siconos::simulation::TimeSteppingDirectProjection::setProjectionUpdate,
           py::arg("v"))
      .def("projectionUpdate",
           &siconos::simulation::TimeSteppingDirectProjection::projectionUpdate)
      .def("setProjectionTolq",
           &siconos::simulation::TimeSteppingDirectProjection::setProjectionTolq, py::arg("v"))
      .def("projectionTolq",
           &siconos::simulation::TimeSteppingDirectProjection::projectionTolq);

  // --- event-driven simulation (docs/devel/EVENT_DRIVEN_INTEGRATORS.md) ---
  py::class_<siconos::simulation::EventDriven, siconos::simulation::Simulation,
             py::smart_holder>(m, "EventDriven",
                               "event-driven simulation: integrate the smooth dynamics up to "
                               "the next event (CvodeOSI), solve the impact and acceleration "
                               "problems (OSNSP of ids constants.SICONOS_OSNSP_ED_IMPACT and "
                               "SICONOS_OSNSP_ED_SMOOTH_ACC) at the events")
      .def(py::init<std::shared_ptr<siconos::modeling::NonSmoothDynamicalSystem>,
                    std::shared_ptr<siconos::simulation::TimeDiscretisation>>(),
           py::arg("nsds"), py::arg("td"))
      .def(py::init<std::shared_ptr<siconos::modeling::NonSmoothDynamicalSystem>,
                    std::shared_ptr<siconos::simulation::TimeDiscretisation>, std::size_t>(),
           py::arg("nsds"), py::arg("td"), py::arg("nb"))
      .def("insertIntegrator", &siconos::simulation::EventDriven::insertIntegrator,
           py::arg("osi"))
      .def("setToleranceED", &siconos::simulation::EventDriven::setToleranceED, py::arg("tol"),
           "tolerance of the index sets, event location and Newton steps (absolute)")
      .def("toleranceED", &siconos::simulation::EventDriven::toleranceED)
      .def("setNewtonMaxIteration", &siconos::simulation::EventDriven::setNewtonMaxIteration,
           py::arg("max_iter"))
      .def("newtonMaxIteration", &siconos::simulation::EventDriven::newtonMaxIteration)
      .def("setNewtonTolerance", &siconos::simulation::EventDriven::setNewtonTolerance,
           py::arg("tol"))
      .def("newtonTolerance", &siconos::simulation::EventDriven::newtonTolerance)
      .def("setLocalizeEventsMaxIteration",
           &siconos::simulation::EventDriven::setLocalizeEventsMaxIteration,
           py::arg("max_iter"))
      .def("istate", &siconos::simulation::EventDriven::istate)
      .def("setIstate", &siconos::simulation::EventDriven::setIstate, py::arg("istate"));

  auto igpy =
      py::class_<siconos::graphs::InteractionsGraph, py::smart_holder>(m, "InteractionsGraph");

  py::module_ constants = m.def_submodule("constants", "Constants for simulation module");
  constants.attr("SICONOS_OSNSP_TS_VELOCITY") =
      static_cast<int>(siconos::simulation::SICONOS_OSNSP_TS_VELOCITY);
  constants.attr("SICONOS_OSNSP_TS_POS") =
      static_cast<int>(siconos::simulation::SICONOS_OSNSP_TS_POS);
  constants.attr("SICONOS_OSNSP_ED_SMOOTH_ACC") =
      static_cast<int>(siconos::simulation::SICONOS_OSNSP_ED_SMOOTH_ACC);
  constants.attr("SICONOS_OSNSP_ED_IMPACT") =
      static_cast<int>(siconos::simulation::SICONOS_OSNSP_ED_IMPACT);
  constants.attr("SICONOS_OSNSP_ED_SMOOTH_POS") =
      static_cast<int>(siconos::simulation::SICONOS_OSNSP_ED_SMOOTH_POS);

  py::enum_<siconos::simulation::TimeSteppingType>(m, "TimeSteppingType",
                                                   "define the type of time stepping scheme")
      .value("LINEAR", siconos::simulation::TimeSteppingType::LINEAR,
             "force a single iteration of the Newton Solver")
      .value("LINEAR_IMPLICIT", siconos::simulation::TimeSteppingType::LINEAR_IMPLICIT,
             "force a single iteration of the Newton Solver")
      .value("NONLINEAR", siconos::simulation::TimeSteppingType::NONLINEAR,
             "performs the newton iterations up to convergence")
      .value("NONLINEAR_FULL", siconos::simulation::TimeSteppingType::NONLINEAR_FULL,
             "performs the newton iterations up to convergence")
      .export_values();
}
