// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>

#include <stdexcept>
#include <string>

#include "NM_types.h"
#include "NumericsSparseMatrix.h"
#include "NumericsVector.h"
#include "NumericsVerbose.h"
#include "SolverOptions.h"
#include "natural_map_error.h"
#include "numerics_errors.h"
#include "numerics_errors_pybind11.h"

namespace py = pybind11;

/**
 * @brief Exception class for numerics solver errors
 */
class NumericsException : public std::exception {
 private:
  int error_code_;
  std::string message_;

 public:
  NumericsException(int code, const std::string& msg) : error_code_(code), message_(msg) {}

  const char* what() const noexcept override { return message_.c_str(); }

  int error_code() const { return error_code_; }
};

/**
 * @brief Check solver return code and throw Python exception on error
 *
 * This function should be called after solver operations to convert
 * C error codes into Python exceptions.
 *
 * @param info The error code returned by the solver
 * @param operation Name of the operation (for error message)
 */
inline void check_solver_error(int info, const char* operation) {
  if (info != 0) throw NumericsException(info, numerics_info_error(info, operation));
}

// Forward declarations

// Friction contact problems wrappers
void wrap_friction_contact(py::module_& m, py::module_& params, py::module_& solver_ids);
// LCP
void wrap_lcp(py::module_& m, py::module_& params, py::module_& solver_ids);

void wrap_mlcp(py::module_& m, py::module_& params, py::module_& solver_ids);

void wrap_relay(py::module_& m, py::module_& params, py::module_& solver_ids);

void wrap_generic_mechanical(py::module_& m, py::module_& params, py::module_& solver_ids);

// Plasticity
void wrap_plasticity(py::module_& m, py::module_& params, py::module_& solver_ids);

// Mixed Problems
void wrap_mixed_problems(py::module_& m, py::module_& solver_ids);

py::array_t<int> get_iparam(SolverOptions& options) {
  return py::array_t<int>({options.iSize}, {sizeof(int)}, options.iparam, py::cast(&options));
}

py::array_t<double> get_dparam(SolverOptions& options) {
  return py::array_t<double>({options.dSize}, {sizeof(double)}, options.dparam,
                             py::cast(&options));
}

PYBIND11_MODULE(_numerics, m) {
  m.doc() = "Siconos numerics - Nonsmooth problems solvers toolbox";

  // Register custom exception translator
  py::register_exception<NumericsException>(m, "NumericsError");

  // Export error codes to Python
  py::enum_<::NumericsError>(m, "ErrorCode", "Numerics error codes")
      .value("OK", NUMERICS_OK, "Success")
      .value("NULL_POINTER", NUMERICS_ERR_NULL_POINTER, "Null pointer error")
      .value("INVALID_ARGUMENT", NUMERICS_ERR_INVALID_ARGUMENT, "Invalid argument")
      .value("INVALID_OPTION", NUMERICS_ERR_INVALID_OPTION, "Invalid option")
      .value("INVALID_SOLVER", NUMERICS_ERR_INVALID_SOLVER, "Invalid solver")
      .value("NOT_IMPLEMENTED", NUMERICS_ERR_NOT_IMPLEMENTED, "Not implemented")
      .value("MEMORY", NUMERICS_ERR_MEMORY, "Memory allocation failed")
      .value("FILE_IO", NUMERICS_ERR_FILE_IO, "File I/O error")
      .value("MAX_ITER", NUMERICS_ERR_MAX_ITER, "Maximum iterations reached")
      .value("DIVERGENCE", NUMERICS_ERR_DIVERGENCE, "Solver diverged")
      .value("STAGNATION", NUMERICS_ERR_STAGNATION, "Solver stagnated")
      .value("LINEAR_SOLVER", NUMERICS_ERR_LINEAR_SOLVER, "Linear solver failed")
      .value("LOCAL_SOLVER", NUMERICS_ERR_LOCAL_SOLVER, "Local solver failed")
      .value("PROJECTION", NUMERICS_ERR_PROJECTION, "Projection failed")
      .value("INFEASIBLE", NUMERICS_ERR_INFEASIBLE, "Problem infeasible")
      .value("UNBOUNDED", NUMERICS_ERR_UNBOUNDED, "Problem unbounded")
      .value("ILL_CONDITIONED", NUMERICS_ERR_ILL_CONDITIONED, "Ill-conditioned problem")
      .value("SINGULAR_MATRIX", NUMERICS_ERR_SINGULAR_MATRIX, "Singular matrix")
      .value("UNKNOWN", NUMERICS_ERR_UNKNOWN, "Unknown error")
      .export_values();

  // Function to get error string
  m.def(
      "error_string", [](int code) { return numerics_error_string((::NumericsError)code); },
      "Get error message for error code", py::arg("error_code"));

  m.def(
      "cone_norms_3d",
      [](py::array_t<double, py::array::c_style | py::array::forcecast> v) {
        if (v.ndim() != 1) throw std::runtime_error("Input must be a 1-D array");
        const int n = static_cast<int>(v.size());
        if (n % 3 != 0)
          throw std::runtime_error(
              "Input size must be a multiple of 3 (3 components per cone)");
        const int nc = n / 3;
        py::array_t<double> out = py::array_t<double>(nc);
        NV_cone_norms_3d(v.data(), nc, out.mutable_data());
        return out;
      },
      "Compute the L2 norm of each 3-component cone.", py::arg("v"));

  m.def(
      "cone_tangential_norms_3d",
      [](py::array_t<double, py::array::c_style | py::array::forcecast> v) {
        if (v.ndim() != 1) throw std::runtime_error("Input must be a 1-D array");
        const int n = static_cast<int>(v.size());
        if (n % 3 != 0)
          throw std::runtime_error(
              "Input size must be a multiple of 3 (3 components per cone)");
        const int nc = n / 3;
        py::array_t<double> out = py::array_t<double>(nc);
        NV_cone_tangential_norms_3d(v.data(), nc, out.mutable_data());
        return out;
      },
      "Compute the tangential (L2) norm of each 3D cone.", py::arg("v"));

  py::class_<SolverOptions, std::shared_ptr<SolverOptions>>(m, "SolverOptions")
      .def(py::init([](int solver_id) {
             SolverOptions* opts = solver_options_create(solver_id);

             if (!opts) throw std::runtime_error("Error during Solver options creation");

             return std::shared_ptr<SolverOptions>(opts, [](SolverOptions* p) {
               if (p) solver_options_delete(p);
             });
           }),
           py::arg("solver_id"))

      .def("__enter__", [](std::shared_ptr<SolverOptions> self) { return self; })
      .def("__exit__",
           [](std::shared_ptr<SolverOptions>, py::object, py::object, py::object) {})
      .def_readwrite("solverId", &SolverOptions::solverId)
      .def_readonly("iSize", &SolverOptions::iSize)
      .def_readonly("dSize", &SolverOptions::dSize)
      .def_readwrite("isSet", &SolverOptions::isSet)
      .def_property_readonly("iparam", &get_iparam)
      .def_property_readonly("dparam", &get_dparam)
      .def_readwrite("filterOn", &SolverOptions::filterOn)
      .def("print", [](SolverOptions* self) { solver_options_print(self); })
      .def(
          "get_internal_solver",
          [](SolverOptions* self, size_t num) {
            return solver_options_get_internal_solver(self, num);
          },
          py::return_value_policy::reference_internal)
      .def("update_internal",
           [](SolverOptions* self, size_t num, int id) {
             return solver_options_update_internal(self, num, id);
           })
      .def_property_readonly(
          "name",
          [](SolverOptions* self) { return solver_options_id_to_name(self->solverId); })
      .def_readonly("number_of_internal_solvers", &SolverOptions::numberOfInternalSolvers)

      .def("__repr__", [](const SolverOptions* self) {
        std::ostringstream oss;
        oss << "SolverOptions (ID: " << self->solverId << ")";
        solver_options_print(const_cast<SolverOptions*>(self));
        return oss.str();
      });

  m.def("numerics_set_verbose", &numerics_set_verbose);

  // Default sparse linear solver of the new matrices (NSM_set_default_linear_solver)
  py::enum_<NSM_linear_solver>(m, "SparseLinearSolver", "Sparse linear solvers of numerics")
      .value("CSPARSE", NSM_CSPARSE)
      .value("MUMPS", NSM_MUMPS)
      .value("UMFPACK", NSM_UMFPACK)
      .value("MKL_PARDISO", NSM_MKL_PARDISO)
      .value("SUPERLU", NSM_SUPERLU)
      .value("SUPERLU_MT", NSM_SUPERLU_MT)
      .value("HSL", NSM_HSL)
      .value("KLU", NSM_KLU);
  auto set_default = [](NSM_linear_solver solver) {
    if (NSM_set_default_linear_solver(solver))
      throw std::invalid_argument(std::string("sparse linear solver ") +
                                  NSM_linear_solver_name(solver) +
                                  " not available in this build");
  };
  m.def("set_default_linear_solver", set_default, py::arg("solver"),
        "Default sparse linear solver of the new matrices (SparseLinearSolver); ValueError "
        "if it is not built in numerics");
  m.def(
      "set_default_linear_solver",
      [set_default](const std::string& name) {
        NSM_linear_solver solver;
        if (NSM_linear_solver_from_name(name.c_str(), &solver))
          throw std::invalid_argument("unknown sparse linear solver " + name);
        set_default(solver);
      },
      py::arg("name"),
      "Default sparse linear solver by name: csparse, klu, umfpack, superlu, superlu_mt, "
      "mumps, mkl_pardiso");
  m.def("default_linear_solver", &NSM_default_linear_solver,
        "Default sparse linear solver (set_default_linear_solver, environment variable "
        "SICONOS_SPARSE_LINEAR_SOLVER, or the compile-time default)");
  m.def(
      "linear_solver_is_available",
      [](NSM_linear_solver solver) { return NSM_linear_solver_is_available(solver) != 0; },
      py::arg("solver"), "True if the sparse linear solver is built in numerics");
  m.def("solver_options_id_to_name", &solver_options_id_to_name);

  // scope of the natural-map errors: per vector by default, per block in the tests
  m.attr("NATURAL_MAP_ERROR_SCOPE_PER_BLOCK") = (int)NATURAL_MAP_ERROR_SCOPE_PER_BLOCK;
  m.attr("NATURAL_MAP_ERROR_SCOPE_PER_VECTOR") = (int)NATURAL_MAP_ERROR_SCOPE_PER_VECTOR;
  m.def("natural_map_error_set_default_scope", &natural_map_error_set_default_scope,
        py::arg("scope"),
        "Default scope of the natural-map errors (NATURAL_MAP_ERROR_SCOPE_PER_VECTOR, the "
        "initial default, or NATURAL_MAP_ERROR_SCOPE_PER_BLOCK): written in iparam[25] of the "
        "SolverOptions created afterwards and used by compute_error without options");
  m.def("natural_map_error_default_scope", &natural_map_error_default_scope,
        "Default scope of the natural-map errors (natural_map_error_set_default_scope)");

  py::module_ params = m.def_submodule(
      "params", "Parameter names in numerics (storage types, param for solvers ...)");

  py::enum_<NumericsMatrix_types>(params, "NumericsMatrix_types",
                                  "Types of storage for NumericsMatrix")
      .value("NM_DENSE", NM_DENSE, "Dense format")
      .value("NM_SPARSE_BLOCK", NM_SPARSE_BLOCK, "Sparse block format")
      .value("NM_SPARSE", NM_SPARSE, "Compressed column format")
      .value("NM_UNKNOWN", NM_UNKNOWN, "Unset. Used in NM_null")
      .export_values();

  py::enum_<SICONOS_IPARAM>(params, "SICONOS_IPARAM_enum", "Some value for iparam index")
      .value("SICONOS_IPARAM_MAX_ITER", SICONOS_IPARAM::SICONOS_IPARAM_MAX_ITER,
             "Maximum iterations")
      .value("SICONOS_IPARAM_ITER_DONE", SICONOS_IPARAM::SICONOS_IPARAM_ITER_DONE,
             "Iterations done")
      .value("SICONOS_IPARAM_PREALLOC", SICONOS_IPARAM::SICONOS_IPARAM_PREALLOC,
             "Preallocate memory")
      .value("SICONOS_IPARAM_NSGS_SHUFFLE", SICONOS_IPARAM::SICONOS_IPARAM_NSGS_SHUFFLE,
             "Shuffle for NSGS")
      .value("SICONOS_IPARAM_ERROR_EVALUATION",
             SICONOS_IPARAM::SICONOS_IPARAM_ERROR_EVALUATION, "Error evaluation")
      .value("SICONOS_IPARAM_PATHSEARCH_STACKSIZE",
             SICONOS_IPARAM::SICONOS_IPARAM_PATHSEARCH_STACKSIZE, "Path search stack size")
      .export_values();

  py::enum_<SICONOS_DPARAM>(params, "SICONOS_DPARAM_enum",
                            "Some values for double parameter index")
      .value("SICONOS_DPARAM_TOL", SICONOS_DPARAM::SICONOS_DPARAM_TOL, "Tolerance parameter")
      .value("SICONOS_DPARAM_RESIDU", SICONOS_DPARAM::SICONOS_DPARAM_RESIDU,
             "Residual parameter")
      .export_values();

  py::module_ solver_ids = m.def_submodule(
      "solver_ids", "List of ids for all registered solvers in siconos.numerics");

  wrap_friction_contact(m, params, solver_ids);

  wrap_lcp(m, params, solver_ids);

  wrap_mlcp(m, params, solver_ids);

  wrap_relay(m, params, solver_ids);

  wrap_generic_mechanical(m, params, solver_ids);

  wrap_plasticity(m, params, solver_ids);

  wrap_mixed_problems(m, solver_ids);
}
