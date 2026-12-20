// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef __CvodeTest__
#define __CvodeTest__

#include <cppunit/extensions/HelperMacros.h>

#include <memory>
#include <vector>

/** Tests of CvodeOSI (SUNDIALS CVODE in an EventDriven simulation): smooth systems with
 *  constant gradients, and a bouncing ball whose impact times are known in closed form. */
class CvodeTest : public CppUnit::TestFixture {
 private:
  CPPUNIT_TEST_SUITE(CvodeTest);
  CPPUNIT_TEST(testCstGradTIDS);
  CPPUNIT_TEST(testCstGradNLDS);
  CPPUNIT_TEST(testBouncingBallBDF);
  CPPUNIT_TEST(testBouncingBallAdams);
  CPPUNIT_TEST_SUITE_END();

  void testCstGradTIDS();
  void testCstGradNLDS();
  void testBouncingBallBDF();
  void testBouncingBallAdams();

 public:
  void setUp() {}
  void tearDown() {}
};

#endif
