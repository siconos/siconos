// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef NM_PB11_H
#define NM_PB11_H

/* NumericsMatrix_pybind11.h
    Some tools to deal with NumericsMatrix and double*
    has members of numerics structures when it comes
    to wrap things with pybind11
*/

// Example of use: see friction_contact_pybind11.cpp

// Works only with NM_DENSE.
// TODO: sparse matrices

#include <pybind11/eigen.h>
#include <pybind11/iostream.h>
#include <pybind11/pybind11.h>

#include <string>   // for std::string, std::to_string
#include <utility>  // for std::pair

#include "NM_types.h"
#include "NumericsMatrix.h"
#include "NumericsSparseMatrix.h"

namespace py = pybind11;

static void inspect_array(py::array arr) {
  py::buffer_info info = arr.request();

  std::cout << "ndim    = " << info.ndim << std::endl;
  std::cout << "shape   = [";
  for (size_t i = 0; i < info.shape.size(); ++i) {
    std::cout << info.shape[i];
    if (i < info.shape.size() - 1) std::cout << ", ";
  }
  std::cout << "]" << std::endl;

  std::cout << "strides = [";
  for (size_t i = 0; i < info.strides.size(); ++i) {
    std::cout << info.strides[i];
    if (i < info.strides.size() - 1) std::cout << ", ";
  }
  std::cout << "]" << std::endl;

  std::cout << "itemsize = " << info.itemsize << " bytes" << std::endl;
  std::cout << "format   = " << info.format << std::endl;
  std::cout << "ptr      = " << info.ptr << std::endl;
}

template <typename T>
py::array_t<double> get_matrix(const T& self, NumericsMatrix* T::* matrix_attr) {
  NumericsMatrix* matrix = self.*matrix_attr;

  if (!matrix || !matrix->dense) {
    throw std::runtime_error("Input matrix has not been allocated.");
  }

  auto rows = matrix->size0;
  auto cols = matrix->size1;
  return py::array_t<double>({rows, cols},                             // Shape
                             {sizeof(double), sizeof(double) * rows},  // Strides
                             matrix->dense, py::capsule(matrix->dense));
}

template <typename T>
py::object get_matrix_sparse(const T& self, NumericsMatrix* T::* matrix_attr) {
  NumericsMatrix* matrix = self.*matrix_attr;
  if (!matrix || !matrix->sparse || !matrix->sparse->csc) {
    throw std::runtime_error("input matrix is not allocated.");
  }

  CSparseMatrix* csc = matrix->sparse->csc;
  // py::capsule data_capsule(csc->x, [](void *) {});
  // py::capsule indices_capsule(csc->i, [](void *) {});
  // py::capsule indptr_capsule(csc->p, [](void *) {});

  py::array_t<double> data({csc->nzmax}, {sizeof(double)}, csc->x, py::capsule(csc->x));
  // Note FP: capsule only for csc->x.
  // .cast for csc->i, csc->p
  // No copies.
  // This is the only way I found to ensure a correct behavior.
  // All other ways lead to strange results, with data corruption
  // after a sequence of print(M) in python ...
  //                                    .cast<py::array_t<int64_t>>();

  // py::array_t<int64_t> indptr = py::array_t<int64_t>({csc->n + 1}, {sizeof(int64_t)},
  // csc->p)
  //                                   .cast<py::array_t<int64_t>>();
  py::array_t<int64_t> indices({csc->nzmax}, {sizeof(int64_t)}, csc->i, py::capsule(csc->i));
  py::array_t<int64_t> indptr({csc->n + 1}, {sizeof(int64_t)}, csc->p, py::capsule(csc->p));

  // py::array_t<int64_t> indices = py::array_t<int64_t>({csc->nzmax}, {sizeof(int64_t)},
  // csc->i)
  //                                    .cast<py::array_t<int64_t>>();

  // py::array_t<int64_t> indptr = py::array_t<int64_t>({csc->n + 1}, {sizeof(int64_t)},
  // csc->p)
  //                                   .cast<py::array_t<int64_t>>();

  inspect_array(indices);
  inspect_array(data);
  // Build Python (scipy) csc (no copies)
  py::module scipy_sparse = py::module::import("scipy.sparse");
  py::object csc_matrix = scipy_sparse.attr("csc_matrix")(
      py::make_tuple(data, indices, indptr), py::make_tuple(csc->m, csc->n));
  // csc_matrix.attr("_keep_data") = data;
  // csc_matrix.attr("_keep_indices") = indices;
  // csc_matrix.attr("_keep_indptr") = indptr;

  return csc_matrix;
}
template <typename T>
void set_matrix(T& self, NumericsMatrix* T::* matrix_attr, py::array_t<double> array) {
  int size = self.dimension * self.numberOfContacts;

  if (array.ndim() != 2) {
    throw std::runtime_error("Input matrix must be a 2D matrix.");
  }
  NumericsMatrix*& matrix = self.*matrix_attr;
  if (matrix) {
    matrix->dense = nullptr;  // data is borrowed from numpy
    NM_free(matrix);
  }
  matrix = NM_create_with_data(NM_DENSE, array.shape(0), array.shape(1),
                               static_cast<double*>(array.mutable_data()));
}

template <typename T>
void set_array(T& self, double*& array_ptr, py::array_t<double> arr, int expected_size = -1) {
  // expected size must be given when it's possible. If equal to -1, then no check
  auto buf = arr.request();
  if (expected_size > 0) {
    if (buf.ndim != 1 || buf.shape[0] != expected_size)
      throw std::runtime_error("Incorrect array size");
  }
  array_ptr = static_cast<double*>(buf.ptr);
}

// Utility struct to keep buffers from numpy 'alive'
struct DenseMatrixMemoryOwner {
  py::array_t<double, py::array::f_style> data;
};

// Utility struct to keep buffers from scipy sparse 'alive'
struct SparseMatrixMemoryOwner {
  py::object scipy_ref;
  py::array data, indices, indptr;
  CSparseMatrix* csc_view{nullptr};  // csc header (new-allocated) over the borrowed arrays
};

/** Wrap the transfer from a numpy matrix to a XXpb matrix (e.g. M for FrictionContactProblem)

    \param self the struct representing the problem
    \param scipy_matrix python matrix
    \param mem a struct to keep memory alive in the wrapper
    \return the numerics matrix with some 'views' onto numpy memory (set matrix0 of
    NumericsMatrix)
 */
template <typename T>
NumericsMatrix* set_matrix_dense_new(T& self, py::object numpy_matrix,
                                     std::shared_ptr<DenseMatrixMemoryOwner>& mem) {
  if (!py::isinstance<py::array>(numpy_matrix))
    throw std::runtime_error("Expected a Numpy array");

  auto array =
      numpy_matrix.cast<py::array_t<double, py::array::f_style | py::array::forcecast>>();

  if (array.ndim() != 2) throw std::runtime_error("Matrix must be 2D");

  mem = std::make_shared<DenseMatrixMemoryOwner>();
  mem->data = array;

  auto* nm = NM_create_with_data(NM_DENSE, array.shape(0), array.shape(1),
                                 static_cast<double*>(mem->data.mutable_data()));

  return nm;
}

/** true for a scipy sparse matrix or array, whatever its format */
inline bool is_scipy_sparse(const py::object& m) {
  return py::module::import("scipy.sparse").attr("issparse")(m).cast<bool>();
}

/** Shape of a matrix argument of a problem (a 2D numpy array or a scipy sparse matrix), to be
    checked before any conversion: a failure then leaves nothing allocated.

    \param m the matrix
    \param name its name in the error messages
    \return (rows, columns)
 */
inline std::pair<ssize_t, ssize_t> checked_matrix_shape(const py::object& m,
                                                        const std::string& name) {
  if (!is_scipy_sparse(m) && !py::isinstance<py::array>(m))
    throw std::runtime_error(name + " must be a numpy array or a scipy sparse matrix");
  py::tuple shape = m.attr("shape").cast<py::tuple>();
  if (shape.size() != 2) throw std::runtime_error(name + " must be a 2D matrix");
  return {shape[0].cast<ssize_t>(), shape[1].cast<ssize_t>()};
}

/** A vector argument of a problem as a contiguous float64 array (the array itself when it is
    one, otherwise a copy: the C structures read it through its data pointer, without strides).

    \param v the vector
    \param size its expected size (negative: not checked)
    \param name its name in the error messages
 */
inline py::array_t<double> checked_vector(const py::object& v, ssize_t size,
                                          const std::string& name) {
  auto a = py::array_t<double, py::array::c_style | py::array::forcecast>::ensure(v);
  if (!a || a.ndim() != 1 || (size >= 0 && a.shape(0) != size))
    throw std::runtime_error(name + " must be a 1D array" +
                             (size >= 0 ? " of size " + std::to_string(size) : std::string()));
  return a;
}

/** Data pointer of an output vector argument, in which a solver writes its results: it must
    be a writeable C-contiguous float64 1D array of the expected size. Anything else is
    refused: pybind11 would convert it to a temporary copy (the results lost) or the solver
    would write past its end or without its strides.

    \param a the array
    \param size its expected size
    \param name its name in the error messages
 */
inline double* checked_output(py::array a, ssize_t size, const std::string& name) {
  if (!py::isinstance<py::array_t<double>>(a) || a.ndim() != 1 || a.shape(0) != size ||
      !(a.flags() & py::array::c_style) || !a.writeable())
    throw std::runtime_error(name +
                             " must be a writeable contiguous float64 1D array of size " +
                             std::to_string(size));
  return static_cast<double*>(a.mutable_data());
}

/** Wrap the transfer from a scipy sparse to a XXpb matrix (e.g. M for FrictionContactProblem)

    Any scipy sparse format is accepted: CSR, COO, BSR... are converted to CSC (a CSR matrix
    used to be read as the CSC of its transpose, with a wrong pattern when it is not square).
    The CSC arrays are then put in canonical form (sorted row indices, no duplicate entries,
    as KLU and CSparse expect) on a copy, never in the caller's matrix. A canonical CSC float64
    matrix is shared without copy (except the indices, converted to the CSparse index type).

    \param self the struct representing the problem
    \param scipy_matrix python sparse matrix
    \param mem a struct to keep memory alive in the wrapper
    \return the numerics matrix with some 'views' onto scipy sparse memory (set matrix2 of
   NumericsMatrix)
 */
template <typename T>
NumericsMatrix* set_matrix_sparse_new(T& self, py::object scipy_matrix,
                                      std::shared_ptr<SparseMatrixMemoryOwner>& mem) {
  if (!is_scipy_sparse(scipy_matrix)) throw std::runtime_error("Not a scipy sparse matrix");
  py::object csc = scipy_matrix;
  if (csc.attr("format").cast<std::string>() != "csc") csc = csc.attr("tocsc")();
  if (!csc.attr("has_canonical_format").cast<bool>()) {
    if (csc.is(scipy_matrix)) csc = csc.attr("copy")();
    csc.attr("sum_duplicates")(); /* sorts the indices too */
  }

  // Link/views between the CSC matrix and the 'memory owner'
  mem = std::make_shared<SparseMatrixMemoryOwner>();
  mem->scipy_ref = csc;  // To avoid memory destruction
  mem->data =
      csc.attr("data").cast<py::array_t<double, py::array::c_style | py::array::forcecast>>();
  mem->indices = csc.attr("indices")
                     .cast<py::array_t<int64_t, py::array::c_style | py::array::forcecast>>();
  mem->indptr = csc.attr("indptr")
                    .cast<py::array_t<int64_t, py::array::c_style | py::array::forcecast>>();

  auto shape = csc.attr("shape").cast<std::pair<ssize_t, ssize_t>>();

  // Build CSparse matrix with mem views
  auto* C = new CSparseMatrix;
  C->m = shape.first;
  C->n = shape.second;
  C->x = static_cast<double*>(mem->data.mutable_data());
  C->i = static_cast<int64_t*>(mem->indices.mutable_data());
  C->p = static_cast<int64_t*>(mem->indptr.mutable_data());
  C->nzmax = mem->data.shape(0);
  C->nz = -1;
  mem->csc_view = C;

  auto* nsm = NSM_new();
  nsm->csc = C;
  nsm->origin = NSM_CSC;

  auto* nm = NM_create_with_data(NM_SPARSE, C->m, C->n, nsm);

  return nm;
}

/** A matrix argument of a problem as a NumericsMatrix: NM_SPARSE for a scipy sparse matrix
    (set_matrix_sparse_new), NM_DENSE for a numpy array (set_matrix_dense_new) */
template <typename T>
NumericsMatrix* set_matrix_new(T& self, py::object matrix,
                               std::shared_ptr<SparseMatrixMemoryOwner>& sparse_mem,
                               std::shared_ptr<DenseMatrixMemoryOwner>& dense_mem) {
  if (is_scipy_sparse(matrix)) return set_matrix_sparse_new(self, matrix, sparse_mem);
  if (py::isinstance<py::array>(matrix)) return set_matrix_dense_new(self, matrix, dense_mem);
  throw std::runtime_error("Unsupported matrix type");
}

/** Free a NumericsMatrix built by set_matrix_dense_new or set_matrix_sparse_new.

    The numerical arrays are borrowed from numpy/scipy (kept alive by the memory owners), so
    they are detached first. Everything else is released by NM_free, including the storages and
    data the solvers attach to the matrix (triplet, transposed csc, LU factors, internal
    workspace, preserved copy, linear solver parameters...).

    \param nm the matrix (may be NULL)
    \param sparse_mem memory owner given to set_matrix_sparse_new (may be NULL)
    \param dense_mem memory owner given to set_matrix_dense_new (may be NULL)
 */
inline void free_wrapped_matrix(NumericsMatrix* nm, const SparseMatrixMemoryOwner* sparse_mem,
                                const DenseMatrixMemoryOwner* dense_mem) {
  if (!nm) return;
  if (dense_mem && nm->dense == dense_mem->data.data()) nm->dense = nullptr;
  if (sparse_mem && nm->sparse && nm->sparse->csc == sparse_mem->csc_view) {
    delete nm->sparse->csc;
    nm->sparse->csc = nullptr;
  }
  NM_free(nm);
}

template <typename T>
py::array_t<double> get_array(const T& self, double* array_ptr, int size) {
  return py::array_t<double>({size},                            // Shape
                             {sizeof(double)},                  // Strides
                             array_ptr, py::capsule(array_ptr)  // Data pointer
  );
}

#endif
