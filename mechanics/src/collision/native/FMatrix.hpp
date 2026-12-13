// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*! \file FMatrix.hpp
 *  \brief Declaration of types used to handle plugged functions
 */

#ifndef FMATRIX_DECL
#define FMATRIX_DECL

#include <cstddef>
#include <vector>

#include "FunctionTypes.hpp"

namespace siconos::collision::native {

/** A matrix of time functions (column-major), e.g. the functions A, B, C, Adot, Bdot, Cdot
 *  of each moving plan (one row per plan) */
class FMatrix {
 public:
  using value_type = siconos::modeling::func_prototypes::FunctionS_S;
  using size_type = std::size_t;

  /** \param rows number of rows
   *  \param cols number of columns */
  FMatrix(size_type rows = 0, size_type cols = 0)
      : _rows(rows), _cols(cols), _data(rows * cols) {}

  size_type size1() const { return _rows; }
  size_type size2() const { return _cols; }

  value_type& operator()(size_type i, size_type j) { return _data[i + j * _rows]; }
  const value_type& operator()(size_type i, size_type j) const { return _data[i + j * _rows]; }

 private:
  size_type _rows, _cols;
  std::vector<value_type> _data;
};

}  // namespace siconos::collision::native

#endif
