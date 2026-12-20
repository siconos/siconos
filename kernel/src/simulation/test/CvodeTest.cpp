// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "CvodeTest.hpp"

#include <cmath>
#include <iomanip>
#include <iostream>

#include "CvodeOSI.hpp"
#include "Event.hpp"
#include "EventDriven.hpp"
#include "EventsManager.hpp"
#include "FirstOrderLinearDS.hpp"
#include "Interaction.hpp"
#include "LCP.hpp"
#include "LagrangianLinearTIDS.hpp"
#include "LagrangianLinearTIR.hpp"
#include "NewtonImpactNSL.hpp"
#include "NonSmoothDynamicalSystem.hpp"
#include "SiconosMatrix.hpp"
#include "SiconosVector.hpp"
#include "TimeDiscretisation.hpp"

CPPUNIT_TEST_SUITE_REGISTRATION(CvodeTest);

using siconos::algebra::SiconosMatrix;
using siconos::algebra::SiconosVector;
using siconos::integrators::CvodeOSI;

namespace {

// x' = b, b = (-1, 0), x(0) = (5, 10) on [0, 10]: x(10) = (-5, 10).
void checkConstantGradient(std::shared_ptr<siconos::modeling::DynamicalSystem> ds) {
  auto nsds = std::make_shared<siconos::modeling::NonSmoothDynamicalSystem>(0., 10.);
  auto td = std::make_shared<siconos::simulation::TimeDiscretisation>(0., 0.1);
  auto sim = std::make_shared<siconos::simulation::EventDriven>(nsds, td, 0);
  auto osi = std::make_shared<CvodeOSI>();
  nsds->insertDynamicalSystem(ds);
  sim->associate(osi, ds);
  sim->initialize();
  while (sim->hasNextEvent()) {
    sim->advanceToEvent();
    sim->processEvents();
  }
  CPPUNIT_ASSERT_DOUBLES_EQUAL(-5., (*ds->x())(0), 1e-12);
  CPPUNIT_ASSERT_DOUBLES_EQUAL(10., (*ds->x())(1), 1e-12);
}

// Ball (center height q) falling from q = 1 with v = 0 on the plane q = 0, restitution e:
// impacts at t_1 = sqrt(2/g), t_{k+1} = t_k + 2 e^k sqrt(2g)/g.
std::vector<double> bouncingBallImpacts(std::shared_ptr<CvodeOSI> osi, unsigned int count,
                                        double position = 1., double velocity = 0.) {
  const double g = 9.81, e = 0.9, m = 1.;
  SiconosMatrix mass(1, 1);
  mass(0, 0) = m;
  SiconosVector q0(1), v0(1), weight(1);
  q0(0) = position;
  v0(0) = velocity;
  weight(0) = -m * g;
  auto ball = std::make_shared<siconos::modeling::LagrangianLinearTIDS>(
      q0, v0, mass, siconos::algebra::alias_t);
  ball->setConstantFext(weight, siconos::algebra::alias_t);

  SiconosMatrix H(1, 1);
  H(0, 0) = 1.;
  auto inter = std::make_shared<siconos::modeling::Interaction>(
      std::make_shared<siconos::modeling::NewtonImpactNSL>(e),
      std::make_shared<siconos::modeling::LagrangianLinearTIR>(H));

  auto nsds = std::make_shared<siconos::modeling::NonSmoothDynamicalSystem>(0., 4.);
  nsds->insertDynamicalSystem(ball);
  nsds->link(inter, ball);

  osi->setTol(1, 1e-12, 1e-12);
  auto sim = std::make_shared<siconos::simulation::EventDriven>(
      nsds, std::make_shared<siconos::simulation::TimeDiscretisation>(0., 0.005));
  sim->insertIntegrator(osi);
  sim->insertNonSmoothProblem(std::make_shared<siconos::nonsmooth_formulations::LCP>(),
                              siconos::simulation::SICONOS_OSNSP_ED_IMPACT);
  sim->insertNonSmoothProblem(std::make_shared<siconos::nonsmooth_formulations::LCP>(),
                              siconos::simulation::SICONOS_OSNSP_ED_SMOOTH_ACC);
  sim->setToleranceED(1e-8);

  std::vector<double> impacts;
  auto events = sim->eventsManager();
  while (sim->hasNextEvent() && impacts.size() < count) {
    sim->advanceToEvent();
    bool nonSmooth = events->nextEvent()->getType() == siconos::simulation::EventType::NS;
    sim->processEvents();
    if (nonSmooth) impacts.push_back(sim->startingTime());
  }
  osi->display();
  return impacts;
}

void checkBouncingBall(std::shared_ptr<CvodeOSI> osi) {
  const double g = 9.81, e = 0.9;
  const unsigned int count = 5;
  auto impacts = bouncingBallImpacts(osi, count);
  CPPUNIT_ASSERT_EQUAL(static_cast<std::size_t>(count), impacts.size());
  double t = std::sqrt(2. / g), v = std::sqrt(2. * g);
  for (unsigned int k = 0; k < count; ++k) {
    std::cout << std::setprecision(17) << "impact " << k << ": " << impacts[k] << ", exact "
              << t << ", error " << impacts[k] - t << "\n";
    CPPUNIT_ASSERT_DOUBLES_EQUAL(t, impacts[k], 1e-8);
    v *= e;
    t += 2. * v / g;
  }
}

// Impact at the initial time (q = 0, v = -1, as BouncingBallED-initialImpact of the
// tutorials): the first integration interval [0, 0] is empty (CV_TOO_CLOSE), and CVODE must
// restart from the state after the impact (v = e), then impacts at t_k = sum_j 2 e^j / g.
void checkBouncingBallInitialImpact(std::shared_ptr<CvodeOSI> osi) {
  const double g = 9.81, e = 0.9;
  const unsigned int count = 4;
  auto impacts = bouncingBallImpacts(osi, count + 1, 0., -1.);
  CPPUNIT_ASSERT_EQUAL(static_cast<std::size_t>(count + 1), impacts.size());
  CPPUNIT_ASSERT_DOUBLES_EQUAL(0., impacts[0], 1e-14);
  double t = 0., v = 1.;
  for (unsigned int k = 1; k <= count; ++k) {
    v *= e;
    t += 2. * v / g;
    std::cout << std::setprecision(17) << "impact " << k << ": " << impacts[k] << ", exact "
              << t << ", error " << impacts[k] - t << "\n";
    CPPUNIT_ASSERT_DOUBLES_EQUAL(t, impacts[k], 1e-8);
  }
}

}  // namespace

void CvodeTest::testCstGradTIDS() {
  SiconosMatrix A(2, 2);
  A.setZero();
  SiconosVector b(2), x0(2);
  b(0) = -1.;
  b(1) = 0.;
  x0(0) = 5.;
  x0(1) = 10.;
  checkConstantGradient(std::make_shared<siconos::modeling::FirstOrderLinearDS>(
      x0, A, b, siconos::algebra::alias_t));
}

void CvodeTest::testCstGradNLDS() {
  SiconosVector x0(2);
  x0(0) = 5.;
  x0(1) = 10.;
  auto ds = std::make_shared<siconos::modeling::FirstOrderNonLinearDS>(
      x0, siconos::algebra::alias_t);
  ds->setComputefVectorFunction([](const Eigen::Ref<const siconos::algebra::SiconosVector>&,
                                   double,
                                   Eigen::Ref<siconos::algebra::MapVectorType> result) {
    result(0) = -1.;
    result(1) = 0.;
  });
  ds->setComputeJacobianfOver_xFunction(
      [](const Eigen::Ref<const siconos::algebra::SiconosVector>&, double,
         Eigen::Ref<siconos::algebra::MapType> result) { result.setZero(); });
  checkConstantGradient(ds);
}

void CvodeTest::testBouncingBallBDF() {
  auto osi = std::make_shared<CvodeOSI>();
  osi->setMethod(CvodeOSI::Method::BDF);
  checkBouncingBall(osi);
}

void CvodeTest::testBouncingBallAdams() {
  auto osi = std::make_shared<CvodeOSI>();
  osi->setMethod(CvodeOSI::Method::ADAMS);
  checkBouncingBall(osi);
  checkBouncingBallInitialImpact(std::make_shared<CvodeOSI>());
}
