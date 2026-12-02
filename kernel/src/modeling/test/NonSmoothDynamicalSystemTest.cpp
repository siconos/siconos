// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "NonSmoothDynamicalSystemTest.hpp"

#include <array>
#include <map>
#include <vector>

#include "Interaction.hpp"
#include "LagrangianLinearTIR.hpp"
#include "NewtonImpactNSL.hpp"
#include "SiconosMatrix.hpp"
#include "SiconosVector.hpp"
#include "StorageTools.hpp"
#include "Topology.hpp"

#define CPPUNIT_ASSERT_NOT_EQUAL(message, alpha, omega) \
  if ((alpha) == (omega)) CPPUNIT_FAIL(message);

// test suite registration
CPPUNIT_TEST_SUITE_REGISTRATION(NonSmoothDynamicalSystemTest);

void NonSmoothDynamicalSystemTest::setUp() {}

void NonSmoothDynamicalSystemTest::tearDown() {}

// insertDynamicalSystem
void NonSmoothDynamicalSystemTest::testinsertDynamicalSystem() {
  auto nsds = std::make_shared<siconos::modeling::NonSmoothDynamicalSystem>(1., 10.);
  CPPUNIT_ASSERT_EQUAL_MESSAGE(" test ndsn build: ", nsds->currentTime() == 1., true);

  siconos::algebra::SiconosVector3 q0, v0;

  auto ds =
      std::make_shared<siconos::modeling::LagrangianDS>(q0, v0, siconos::algebra::alias_t);
  ds->setNumber(23);

  try {
    std::shared_ptr<siconos::modeling::DynamicalSystem> dsnull;
    nsds->insertDynamicalSystem(dsnull);
  } catch (const siconos::exception& e) {
    /*  Pass */
    std::cout << "testinsertDynamicalSystemNull: success!" << std::endl;
  } catch (const std::exception& e) {
    std::cout << "testinsertDynamicalSystemNull:" << e.what() << std::endl;
    CPPUNIT_FAIL("testinsertDynamicalSystemNull: unexpected exception ");
  }

  nsds->insertDynamicalSystem(ds);

  CPPUNIT_ASSERT_EQUAL_MESSAGE(" testinsertDynamicalSystemA: ", nsds->getNumberOfDS() == 1,
                               true);
  CPPUNIT_ASSERT_EQUAL_MESSAGE(
      " testinsertDynamicalSystemB: ", nsds->getNumberOfInteractions() == 0, true);
  CPPUNIT_ASSERT_EQUAL_MESSAGE(
      " testinsertDynamicalSystemC: ", nsds->dynamicalSystem(23)->number() == 23, true);
  CPPUNIT_ASSERT_EQUAL_MESSAGE(
      " testinsertDynamicalSystemD: ", nsds->topology()->hasDynamicalSystem(ds) == true, true);

  // Try again : must be ignored
  nsds->insertDynamicalSystem(ds);
  CPPUNIT_ASSERT_EQUAL_MESSAGE(" testinsertDynamicalSystemE: ", nsds->getNumberOfDS() == 1,
                               true);

  std::cout << "------- test insertDynamicalSystem ok -------" << std::endl;
}

// insertInteraction
void NonSmoothDynamicalSystemTest::testinsertInteraction() {
  auto nsds = std::make_shared<siconos::modeling::NonSmoothDynamicalSystem>(0., 10.);
  siconos::algebra::SiconosVector3 q0, v0;

  auto ds =
      std::make_shared<siconos::modeling::LagrangianDS>(q0, v0, siconos::algebra::alias_t);
  ds->setNumber(23);

  nsds->insertDynamicalSystem(ds);

  CPPUNIT_ASSERT_EQUAL_MESSAGE(" testinsertInteractionA: ", nsds->getNumberOfDS() == 1, true);
  CPPUNIT_ASSERT_EQUAL_MESSAGE(
      " testinsertInteractionB: ", nsds->getNumberOfInteractions() == 0, true);
  CPPUNIT_ASSERT_EQUAL_MESSAGE(
      " testinsertInteractionC: ", nsds->dynamicalSystem(23)->number() == 23, true);

  siconos::algebra::SiconosMatrix Cmat{1, 3};
  Cmat.setConstant(1);
  auto r = std::make_shared<siconos::modeling::LagrangianLinearTIR>(Cmat);
  auto nsl = std::make_shared<siconos::modeling::NewtonImpactNSL>(0.0);
  auto inter = std::make_shared<siconos::modeling::Interaction>(nsl, r);

  nsds->link(inter, ds);

  CPPUNIT_ASSERT_EQUAL_MESSAGE(
      " testinsertInteractionD: ", nsds->getNumberOfInteractions() == 1, true);

  std::cout << "------- test insertInteraction ok -------" << std::endl;
}

void NonSmoothDynamicalSystemTest::testremoveDynamicalSystem() {
  auto nsds = std::make_shared<siconos::modeling::NonSmoothDynamicalSystem>(0., 10.);
  siconos::algebra::SiconosVector3 q0, v0;

  auto ds1 =
      std::make_shared<siconos::modeling::LagrangianDS>(q0, v0, siconos::algebra::alias_t);

  ds1->setNumber(23);
  auto ds2 =
      std::make_shared<siconos::modeling::LagrangianDS>(q0, v0, siconos::algebra::alias_t);

  ds2->setNumber(32);

  nsds->insertDynamicalSystem(ds1);

  CPPUNIT_ASSERT_EQUAL_MESSAGE(" testremoveDynamicalSystemA: ", nsds->getNumberOfDS() == 1,
                               true);
  CPPUNIT_ASSERT_EQUAL_MESSAGE(
      " testremoveDynamicalSystemB: ", nsds->getNumberOfInteractions() == 0, true);
  CPPUNIT_ASSERT_EQUAL_MESSAGE(
      " testremoveDynamicalSystemC: ", nsds->dynamicalSystem(23)->number() == 23, true);

  siconos::algebra::SiconosMatrix Cmat{1, 3};
  Cmat.setConstant(1);
  siconos::algebra::SiconosMatrix Cmat2{1, 6};
  Cmat2.setConstant(1);
  auto r1 = std::make_shared<siconos::modeling::LagrangianLinearTIR>(Cmat);
  auto r2 = std::make_shared<siconos::modeling::LagrangianLinearTIR>(Cmat2);
  auto nsl = std::make_shared<siconos::modeling::NewtonImpactNSL>(0.0);
  auto inter1 = std::make_shared<siconos::modeling::Interaction>(nsl, r1);
  auto inter2 = std::make_shared<siconos::modeling::Interaction>(nsl, r1);
  auto inter3 = std::make_shared<siconos::modeling::Interaction>(nsl, r2);
  nsds->link(inter1, ds1);

  CPPUNIT_ASSERT_EQUAL_MESSAGE(
      " testremoveDynamicalSystemD: ", nsds->getNumberOfInteractions() == 1, true);

  nsds->removeDynamicalSystem(ds1);

  CPPUNIT_ASSERT_EQUAL_MESSAGE(" testremoveDynamicalSystemE: ", nsds->getNumberOfDS() == 0,
                               true);
  CPPUNIT_ASSERT_EQUAL_MESSAGE(
      " testremoveDynamicalSystemF: ", nsds->getNumberOfInteractions() == 0, true);

  nsds->insertDynamicalSystem(ds1);
  nsds->insertDynamicalSystem(ds2);

  CPPUNIT_ASSERT_EQUAL_MESSAGE(" testremoveDynamicalSystemG: ", nsds->getNumberOfDS() == 2,
                               true);
  CPPUNIT_ASSERT_EQUAL_MESSAGE(
      " testremoveDynamicalSystemH: ", nsds->getNumberOfInteractions() == 0, true);
  CPPUNIT_ASSERT_EQUAL_MESSAGE(
      " testremoveDynamicalSystemI: ", nsds->dynamicalSystem(23)->number() == 23, true);
  CPPUNIT_ASSERT_EQUAL_MESSAGE(
      " testremoveDynamicalSystemI: ", nsds->dynamicalSystem(32)->number() == 32, true);

  nsds->link(inter1, ds1);
  nsds->link(inter2, ds2);
  nsds->link(inter3, ds1, ds2);

  CPPUNIT_ASSERT_EQUAL_MESSAGE(
      " testremoveDynamicalSystemJ: ", nsds->getNumberOfInteractions() == 3, true);

  nsds->removeDynamicalSystem(ds1);

  CPPUNIT_ASSERT_EQUAL_MESSAGE(" testremoveDynamicalSystemK: ", nsds->getNumberOfDS() == 1,
                               true);
  CPPUNIT_ASSERT_EQUAL_MESSAGE(
      " testremoveDynamicalSystemL: ", nsds->getNumberOfInteractions() == 1, true);

  std::cout << "------- test removeDynamicalSystem ok -------" << std::endl;
}

void NonSmoothDynamicalSystemTest::testremoveInteraction() {
  auto nsds = std::make_shared<siconos::modeling::NonSmoothDynamicalSystem>(0., 10.);
  siconos::algebra::SiconosVector3 q0, v0;

  auto ds =
      std::make_shared<siconos::modeling::LagrangianDS>(q0, v0, siconos::algebra::alias_t);
  ds->setNumber(23);

  nsds->insertDynamicalSystem(ds);

  CPPUNIT_ASSERT_EQUAL_MESSAGE(" testremoveInteractionA: ", nsds->getNumberOfDS() == 1, true);
  CPPUNIT_ASSERT_EQUAL_MESSAGE(
      " testremoveInteractionB: ", nsds->getNumberOfInteractions() == 0, true);
  CPPUNIT_ASSERT_EQUAL_MESSAGE(
      " testremoveInteractionC: ", nsds->dynamicalSystem(23)->number() == 23, true);
  siconos::algebra::SiconosMatrix Cmat{1, 3};
  Cmat.setConstant(1);

  auto r = std::make_shared<siconos::modeling::LagrangianLinearTIR>(Cmat);
  auto nsl = std::make_shared<siconos::modeling::NewtonImpactNSL>(0.0);
  auto inter = std::make_shared<siconos::modeling::Interaction>(nsl, r);

  nsds->link(inter, ds);

  CPPUNIT_ASSERT_EQUAL_MESSAGE(
      " testremoveInteractionD: ", nsds->getNumberOfInteractions() == 1, true);

  nsds->removeInteraction(inter);

  CPPUNIT_ASSERT_EQUAL_MESSAGE(
      " testremoveInteractionE: ", nsds->getNumberOfInteractions() == 0, true);

  std::cout << "------- test removeInteraction ok -------" << std::endl;
}

// edges of the interaction graph built on demand (Topology::buildInteractionEdges): same
// edges, in the same order, as when link() builds them
void NonSmoothDynamicalSystemTest::testInteractionEdges() {
  auto build = [](bool edges_first) {
    auto nsds = std::make_shared<siconos::modeling::NonSmoothDynamicalSystem>(0., 10.);
    if (edges_first) nsds->topology()->buildInteractionEdges();
    siconos::algebra::SiconosVector3 q0, v0;
    std::vector<std::shared_ptr<siconos::modeling::LagrangianDS>> ds;
    for (int i = 0; i < 3; i++) {
      ds.push_back(std::make_shared<siconos::modeling::LagrangianDS>(
          q0, v0, siconos::algebra::alias_t));
      ds.back()->setNumber(i);
      nsds->insertDynamicalSystem(ds.back());
    }
    auto nsl = std::make_shared<siconos::modeling::NewtonImpactNSL>(0.0);
    auto inter = [&](int a, int b) {
      siconos::algebra::SiconosMatrix C{1, b < 0 ? 3 : 6};
      C.setConstant(1.);
      auto i = std::make_shared<siconos::modeling::Interaction>(
          nsl, std::make_shared<siconos::modeling::LagrangianLinearTIR>(C));
      if (b < 0)
        nsds->link(i, ds[a]);
      else
        nsds->link(i, ds[a], ds[b]);
    };
    // single-ds interactions, pairs of interactions sharing one or two ds
    inter(0, -1);
    inter(0, 1);
    inter(1, 2);
    inter(0, 1);
    inter(2, -1);
    inter(1, -1);
    return nsds;
  };
  // edge list: (source rank, target rank, ds number) in the order of the graph
  auto edges = [](siconos::modeling::NonSmoothDynamicalSystem& nsds) {
    auto& IG = *nsds.topology()->indexSet0();
    std::map<const siconos::modeling::Interaction*, int> rank;
    siconos::graphs::InteractionsGraph::VIterator vi, viend;
    for (std::tie(vi, viend) = IG.vertices(); vi != viend; ++vi)
      rank[IG.bundle(*vi).get()] = static_cast<int>(rank.size());
    std::vector<std::array<int, 3>> list;
    for (std::tie(vi, viend) = IG.vertices(); vi != viend; ++vi) {
      siconos::graphs::InteractionsGraph::OEIterator oei, oeiend;
      for (std::tie(oei, oeiend) = IG.out_edges(*vi); oei != oeiend; ++oei)
        list.push_back({rank[IG.bundle(*vi).get()], rank[IG.bundle(IG.target(*oei)).get()],
                        static_cast<int>(IG.bundle(*oei)->number())});
    }
    return list;
  };

  auto eager = build(true);
  auto lazy = build(false);
  CPPUNIT_ASSERT_MESSAGE("no edges before buildInteractionEdges",
                         !lazy->topology()->hasInteractionEdges() &&
                             lazy->topology()->indexSet0()->edges_number() == 0);
  lazy->topology()->buildInteractionEdges();
  // one edge per shared ds: (0,1), (0,3) on ds0, (1,3) on ds0 and ds1, (1,2), (1,5), (2,3),
  // (2,5), (3,5) on ds1, (2,4) on ds2: 10 edges
  CPPUNIT_ASSERT_EQUAL_MESSAGE("number of edges", (size_t)10,
                               (size_t)eager->topology()->indexSet0()->edges_number());
  CPPUNIT_ASSERT_EQUAL_MESSAGE("same number of edges",
                               eager->topology()->indexSet0()->edges_number(),
                               lazy->topology()->indexSet0()->edges_number());
  CPPUNIT_ASSERT_MESSAGE("same edges in the same order", edges(*eager) == edges(*lazy));
}
