// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/** \file NSLawMatrix.hpp
 *  \brief Symmetric table of nonsmooth laws indexed by pairs of groups
 */

#ifndef NSLAWMATRIX_H
#define NSLAWMATRIX_H

#include <NonSmoothLaw.hpp>
#include <SiconosSerialization.hpp>
#include <algorithm>
#include <cstddef>
#include <memory>
#include <vector>

namespace siconos::modeling {
/** Symmetric table of NonSmoothLaws associated to pairs of integers (groups), used e.g. to
 *  maintain the non-smooth laws of the contacts between types of objects. Stored as the
 *  packed lower triangle (row by row): growing the table keeps the existing laws. */
class NSLawMatrix {
 public:
  using size_type = std::size_t;

  /** \param n initial number of groups */
  NSLawMatrix(size_type n = 1) { resize(n); }

  /** \return the number of groups (rows) */
  size_type size1() const { return _n; }

  /** \return the number of groups (columns) */
  size_type size2() const { return _n; }

  /** set the number of groups to n, keeping the laws of the groups below n
   *  \param n number of groups */
  void resize(size_type n) {
    _n = n;
    _laws.resize(n * (n + 1) / 2);
  }

  /** \return the law of the pair (i, j), symmetric */
  std::shared_ptr<NonSmoothLaw>& operator()(size_type i, size_type j) {
    return _laws[position(i, j)];
  }

  /** \return the law of the pair (i, j), symmetric */
  const std::shared_ptr<NonSmoothLaw>& operator()(size_type i, size_type j) const {
    return _laws[position(i, j)];
  }

 protected:
  ACCEPT_SERIALIZATION(NSLawMatrix);

 private:
  static size_type position(size_type i, size_type j) {
    const size_type r = std::max(i, j), c = std::min(i, j);
    return r * (r + 1) / 2 + c;
  }

  /** number of groups */
  size_type _n{0};

  /** packed lower triangle */
  std::vector<std::shared_ptr<NonSmoothLaw>> _laws;
};
}  // namespace siconos::modeling
#endif
