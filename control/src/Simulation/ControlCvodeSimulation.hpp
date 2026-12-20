// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*!\file ControlCvodeSimulation.hpp
 * \brief Event-driven simulation with control, integrated by CvodeOSI (SUNDIALS CVODE).
 * Formerly ControlLsodarSimulation (LsodarOSI, removed): the old name is a deprecated
 * alias.
 */

#ifndef ControlCvodeSimulation_hpp
#define ControlCvodeSimulation_hpp

#include "ControlSimulation.hpp"

namespace siconos::control {
class ControlCvodeSimulation : public ControlSimulation {
 public:
  ControlCvodeSimulation(double t0, double T, double h);

  virtual void run();
};

/** Deprecated name of ControlCvodeSimulation (LsodarOSI was removed). */
using ControlLsodarSimulation [[deprecated("use ControlCvodeSimulation")]] =
    ControlCvodeSimulation;
}  // namespace siconos::control
#endif
