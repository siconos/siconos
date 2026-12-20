// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
//  of non smooth dynamical systems.


/*! \file
  C++ API to n2qn1 (externals/optim_misc/qnb.c, C translation of the Fortran qnb.f; the
  name of this header and of the namespace come from the former Fortran binding). The
  Fortran ODE solvers (odepack LSODAR, Hairer's HEM5) were removed (event-driven integrator:
  CvodeOSI, SUNDIALS).

*/

#ifndef SICONOSFORTRAN_H
#define SICONOSFORTRAN_H

#include <cstdio>

namespace siconos::fortran {

namespace optim {
// n2qn1 (externals/optim_misc/qnb.c) is compiled only with WITH_NONFREE_EXTERNALS=ON.
#if defined(HAS_N2QN1)

/** Computes the minimum of a constrained function

    see
   https://who.rocq.inria.fr/Jean-Charles.Gilbert/modulopt/optimization-routines/m2qn1/m2qn1.pdf

    \param[in] n number of variables on which f depends
    \param[in, out] x starting/final point, size n
    \param[in, out] function value at x
    \param[in, out] g gradient of, evaluated at x
    \param[in], dxmin, vector of size n, used to control precision among other things
    \param[in,out] df1 see paper
    \param[in, out] epsabs convergence criteria
    \param[in, out] mode control the way the algo is initialized (in) and give details
     about how it stops (out)
    \param[in] binf constraint on x (lower bound)
    \param[in] bsup constraint on x (upper bound)
    \param[in, out] iz work vector (size = 2n+1)
    \param[in, out] rz work vector (size = 1/2*n*(n+9))

    Reverse communication: while mode > 7 on return, compute f and g at x and call again
    with the same arguments. At most 500 iterations and 1500 evaluations per minimization;
    the convergence report is written in the file fort.16 (imp = 3). Not reentrant (static
    state, the SAVE statements of qnb.f).
*/
extern "C" void n2qn1(const int* n, double* x, double* f, double* g, double* dxmin,
                      double* df1, double* epsabs, int* mode, const double* binf,
                      const double* bsup, int* iz, double* rz);

#else
extern "C" inline void n2qn1(const int* n, double* x, double* f, double* g, double* dxmin,
                             double* df1, double* epsabs, int* mode, const double* binf,
                             const double* bsup, int* iz, double* rz) {
  printf(
      "n2qn1 is not available (Siconos built with WITH_NONFREE_EXTERNALS=OFF). This "
      "function has no effects.\n");
}
#endif

}  // namespace optim
}  // namespace siconos::fortran
#endif
