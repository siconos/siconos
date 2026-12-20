// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*! \file
  LsodarOSI: removed (odepack LSODAR, Fortran). Use CvodeOSI.
*/

#ifndef LsodarOSI_H
#define LsodarOSI_H

#include "CvodeOSI.hpp"
#include "SiconosException.hpp"

namespace siconos::integrators {

/** Deprecated, removed: LsodarOSI was based on LSODAR (odepack, Fortran 77), no longer
 *  maintained. Use CvodeOSI (SUNDIALS CVODE), which has the same interface and the same
 *  coupling with EventDriven. Kept as an empty shell so that old code compiles: the
 *  constructor throws.
 */
class [[deprecated("LsodarOSI was removed: use CvodeOSI")]] LsodarOSI : public CvodeOSI {
 public:
  LsodarOSI() {
    THROW_EXCEPTION(
        "LsodarOSI was removed (odepack LSODAR, Fortran): use CvodeOSI, same interface.");
  }
};

}  // namespace siconos::integrators

#endif  // LsodarOSI_H
