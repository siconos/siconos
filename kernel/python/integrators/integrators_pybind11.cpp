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

#include "CvodeOSI.hpp"
#include "EulerMoreauOSI.hpp"
#include "MoreauJeanBilbaoOSI.hpp"
#include "MoreauJeanDirectProjectionOSI.hpp"
#include "MoreauJeanGOSI.hpp"
#include "MoreauJeanOSI.hpp"
#include "SiconosAlgebraAddons.hpp"

namespace py = pybind11;

// PYBIND11_DECLARE_HOLDER_TYPE(T, std::shared_ptr<T>);

PYBIND11_MODULE(integrators, m) {
  // Optional docstring
  m.doc() = "Siconos one-step integrators";

  m.def("enable_solver_check", &siconos::algebra::enable_solver_check);
  m.def("disable_solver_check", &siconos::algebra::disable_solver_check);

  // OSI base class
  auto osipy = py::class_<siconos::integrators::OneStepIntegrator, py::smart_holder>(
      m, "OneStepIntegrator");

  // MoreauJean
  py::class_<siconos::integrators::MoreauJeanOSI, siconos::integrators::OneStepIntegrator,
             py::smart_holder>(m, "MoreauJeanOSI")
      .def(py::init<double, double>(), py::arg("theta") = 0.5,
           py::arg("gamma") = std::numeric_limits<double>::quiet_NaN())
      .def("setConstraintActivationThreshold",
           &siconos::integrators::MoreauJeanOSI::setConstraintActivationThreshold)
      .def_property("constraintActivationThreshold",
                    &siconos::integrators::MoreauJeanOSI::constraintActivationThreshold,
                    &siconos::integrators::MoreauJeanOSI::setConstraintActivationThreshold)
      .def("computeWorkForces", &siconos::integrators::MoreauJeanOSI::computeWorkForces,
           py::return_value_policy::move)
      .def_property("theta",
                    &siconos::integrators::MoreauJeanOSI::theta,    // getter
                    &siconos::integrators::MoreauJeanOSI::setTheta  // setter
                    )
      .def_property("gamma",
                    &siconos::integrators::MoreauJeanOSI::gamma,    // getter
                    &siconos::integrators::MoreauJeanOSI::setGamma  // setter
                    )
      .def("__repr__", [](const siconos::integrators::MoreauJeanOSI& a) {
        a.display();
        return "\n";
      });

  py::class_<siconos::integrators::MoreauJeanGOSI, siconos::integrators::MoreauJeanOSI,
             py::smart_holder>(m, "MoreauJeanGOSI")
      .def(py::init<double, double>(), py::arg("theta") = 0.5,
           py::arg("gamma") = std::numeric_limits<double>::quiet_NaN());

  py::class_<siconos::integrators::EulerMoreauOSI, siconos::integrators::OneStepIntegrator,
             py::smart_holder>(m, "EulerMoreauOSI")
      .def(py::init<double>(), py::arg("theta"))
      .def(py::init<double, double>(), py::arg("theta"), py::arg("gamma"))
      .def_property("theta",
                    &siconos::integrators::EulerMoreauOSI::theta,    // getter
                    &siconos::integrators::EulerMoreauOSI::setTheta  // setter
                    )
      .def_property("gamma",
                    &siconos::integrators::EulerMoreauOSI::gamma,    // getter
                    &siconos::integrators::EulerMoreauOSI::setGamma  // setter
                    )
      .def_property("useGamma", &siconos::integrators::EulerMoreauOSI::useGamma,
                    &siconos::integrators::EulerMoreauOSI::setUseGamma)
      .def_property("useGammaForRelation",
                    &siconos::integrators::EulerMoreauOSI::useGammaForRelation,
                    &siconos::integrators::EulerMoreauOSI::setUseGammaForRelation)

      .def("__repr__", [](const siconos::integrators::EulerMoreauOSI& a) {
        a.display();
        return "\n";
      });

  py::class_<siconos::integrators::MoreauJeanDirectProjectionOSI,
             siconos::integrators::MoreauJeanOSI, py::smart_holder>(
      m, "MoreauJeanDirectProjectionOSI")
      .def(py::init<double, double>(), py::arg("theta") = 0.5,
           py::arg("gamma") = std::numeric_limits<double>::quiet_NaN())
      .def(py::init<double>(), py::arg("theta"));

  // exact time-integration of linear oscillators with diagonal (modal) operators
  // (siconos::modeling::LagrangianLinearDiagonalDS), see Bilbao's schemes.
  py::class_<siconos::integrators::MoreauJeanBilbaoOSI,
             siconos::integrators::OneStepIntegrator, py::smart_holder>(m,
                                                                        "MoreauJeanBilbaoOSI")
      .def(py::init<>());

  // event-driven integration of the smooth dynamics by CVODE (SUNDIALS), with root finding
  // of the constraints (docs/devel/EVENT_DRIVEN_INTEGRATORS.md)
  auto cvode = py::class_<siconos::integrators::CvodeOSI,
                          siconos::integrators::OneStepIntegrator, py::smart_holder>(
      m, "CvodeOSI",
      "event-driven integrator based on CVODE (SUNDIALS), for EventDriven simulations");
  py::enum_<siconos::integrators::CvodeOSI::Method>(cvode, "Method")
      .value("ADAMS", siconos::integrators::CvodeOSI::Method::ADAMS,
             "Adams-Moulton, fixed-point iterations (non-stiff, default)")
      .value("BDF", siconos::integrators::CvodeOSI::Method::BDF,
             "BDF, Newton iterations (stiff)");
  py::enum_<siconos::integrators::CvodeOSI::Jacobian>(cvode, "Jacobian")
      .value("DYNAMICAL_SYSTEMS", siconos::integrators::CvodeOSI::Jacobian::DYNAMICAL_SYSTEMS,
             "computed by the dynamical systems (default)")
      .value("DIFFERENCE_QUOTIENT",
             siconos::integrators::CvodeOSI::Jacobian::DIFFERENCE_QUOTIENT,
             "approximated by CVODE");
  cvode.def(py::init<>())
      .def("setMethod", &siconos::integrators::CvodeOSI::setMethod, py::arg("method"),
           "linear multistep method (before the first step)")
      .def("method", &siconos::integrators::CvodeOSI::method)
      .def("setJacobian", &siconos::integrators::CvodeOSI::setJacobian, py::arg("jacobian"),
           "Jacobian of the Newton iterations of BDF (before the first step)")
      .def(
          "setTol",
          [](siconos::integrators::CvodeOSI& self, double rtol, double atol) {
            self.setTol(1, rtol, atol);
          },
          py::arg("rtol"), py::arg("atol"), "relative and absolute tolerances (scalars)")
      .def(
          "setTol",
          [](siconos::integrators::CvodeOSI& self, double rtol, std::vector<double> atol) {
            self.setTol(2, std::vector<double>{rtol}, std::move(atol));
          },
          py::arg("rtol"), py::arg("atol"),
          "relative tolerance and absolute tolerances (one per component of the state)")
      .def("getRtol", &siconos::integrators::CvodeOSI::getRtol)
      .def("getAtol", &siconos::integrators::CvodeOSI::getAtol)
      .def("setMaxNstep", &siconos::integrators::CvodeOSI::setMaxNstep, py::arg("max_steps"),
           "maximum number of internal steps per call (default 500)")
      .def("setMinMaxStepSizes", &siconos::integrators::CvodeOSI::setMinMaxStepSizes,
           py::arg("min_step"), py::arg("max_step"))
      .def("setMaxOrder", &siconos::integrators::CvodeOSI::setMaxOrder,
           py::arg("max_order_non_stiff"), py::arg("max_order_stiff"))
      .def("numberOfSteps", &siconos::integrators::CvodeOSI::numberOfSteps)
      .def("numberOfRhsEvaluations", &siconos::integrators::CvodeOSI::numberOfRhsEvaluations)
      .def("numberOfRootEvaluations", &siconos::integrators::CvodeOSI::numberOfRootEvaluations)
      .def("numberOfRestarts", &siconos::integrators::CvodeOSI::numberOfRestarts);
}
