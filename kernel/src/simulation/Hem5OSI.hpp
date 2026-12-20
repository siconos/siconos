// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*! \file
  Hem5OSI: removed (Hairer's HEM5, Fortran). Use CvodeOSI.
*/

#ifndef Hem5OSI_H
#define Hem5OSI_H

#include "CvodeOSI.hpp"
#include "SiconosException.hpp"

namespace siconos::integrators {

/** Deprecated, removed: Hem5OSI was based on HEM5 (E. Hairer, Fortran) and not fully
 *  working. Use CvodeOSI (SUNDIALS CVODE) for event-driven simulations. Kept as an empty
 *  shell so that old code compiles: the constructor throws.
 */
class [[deprecated("Hem5OSI was removed: use CvodeOSI")]] Hem5OSI : public CvodeOSI {
 public:
  Hem5OSI() { THROW_EXCEPTION("Hem5OSI was removed (Hairer's HEM5, Fortran): use CvodeOSI."); }
};

}  // namespace siconos::integrators

#endif  // Hem5OSI_H
