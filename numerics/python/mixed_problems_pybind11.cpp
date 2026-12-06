// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include <pybind11/numpy.h>
#include <pybind11/operators.h>
#include <pybind11/pybind11.h>

#include <cstring>
#include <memory>
#include <stdexcept>
#include <string>

#include "GlobalMixedProblem.h"
#include "GlobalPlasticityProblem.h"
#include "MixedProblem.h"
#include "MixedProblem_compute_error.h"
#include "MixedProblem_nsgs.h"
#include "MixedProblem_nsn.h"
#include "MixedProblems_options.h"
#include "NumericsMatrix.h"
#include "SolverOptions.h"

namespace py = pybind11;

namespace {
struct MixedProblemDeleter {
  void operator()(MixedProblem* problem) const { mixedProblem_free(problem); }
};
using MixedProblemPtr = std::unique_ptr<MixedProblem, MixedProblemDeleter>;

struct GlobalMixedProblemDeleter {
  void operator()(GlobalMixedProblem* problem) const { globalMixedProblem_free(problem); }
};
using GlobalMixedProblemPtr = std::unique_ptr<GlobalMixedProblem, GlobalMixedProblemDeleter>;

/* malloc'ed copy of a vector (owned by the problem: owns_data = 1) */
double* copy_vector(const py::array_t<double>& v, ssize_t expected, const char* name) {
  auto a = py::array_t<double, py::array::c_style | py::array::forcecast>::ensure(v);
  if (!a || (expected >= 0 && a.size() != expected))
    throw std::invalid_argument(std::string(name) + " must have size " +
                                std::to_string(expected));
  double* data = (double*)malloc((size_t)(a.size() > 0 ? a.size() : 1) * sizeof(double));
  std::memcpy(data, a.data(), (size_t)a.size() * sizeof(double));
  return data;
}

ssize_t block_size(MixedProblem* problem, int block_index) {
  if (!problem || block_index < 0 || block_index >= problem->num_blocks)
    throw std::invalid_argument("invalid block index");
  return problem->blocks[block_index].num_elements;
}

void require_owned(MixedProblem* problem) {
  if (!problem->owns_data)
    throw std::invalid_argument(
        "the parameters copied from Python are owned by the problem: create it with "
        "MixedProblem_new_with_data");
}
}  // namespace

void wrap_mixed_problems(py::module_& m, py::module_& solver_ids) {
  // MixedModelType enum
  py::enum_<MixedModelType>(m, "MixedModelType", "Type of mixed problem model")
      .value("UNKNOWN", MIXED_MODEL_UNKNOWN, "Unknown model")
      .value("FRICTION_2D", MIXED_MODEL_FRICTION_2D, "Friction-Contact 2D model")
      .value("FRICTION_3D", MIXED_MODEL_FRICTION_3D, "Friction-Contact 3D model")
      .value("ROLLING_FRICTION_2D", MIXED_MODEL_ROLLING_FRICTION_2D,
             "Rolling Friction-Contact 2D model")
      .value("ROLLING_FRICTION_3D", MIXED_MODEL_ROLLING_FRICTION_3D,
             "Rolling Friction-Contact 3D model")
      .value("VON_MISES", MIXED_MODEL_VON_MISES, "Von Mises plasticity model")
      .value("DRUCKER_PRAGER", MIXED_MODEL_DRUCKER_PRAGER, "Drucker-Prager plasticity model")
      .export_values();

  // Mixed_Friction2D_model
  py::class_<Mixed_Friction2D_model>(
      m, "Mixed_Friction2D_model",
      "Friction-Contact 2D model parameters (friction coefficient)")
      .def(py::init<>())
      .def_readwrite("mu", &Mixed_Friction2D_model::mu,
                     "Friction coefficients (pointer to array)");

  // Mixed_Friction3D_model
  py::class_<Mixed_Friction3D_model>(
      m, "Mixed_Friction3D_model",
      "Friction-Contact 3D model parameters (friction coefficient)")
      .def(py::init<>())
      .def_readwrite("mu", &Mixed_Friction3D_model::mu,
                     "Friction coefficients (pointer to array)");

  // Mixed_RollingFriction2D_model
  py::class_<Mixed_RollingFriction2D_model>(m, "Mixed_RollingFriction2D_model",
                                            "Rolling Friction-Contact 2D model parameters")
      .def(py::init<>())
      .def_readwrite("mu", &Mixed_RollingFriction2D_model::mu,
                     "Friction coefficients (pointer to array)")
      .def_readwrite("mur", &Mixed_RollingFriction2D_model::mur,
                     "Rolling friction coefficients (pointer to array)");

  // Mixed_RollingFriction3D_model
  py::class_<Mixed_RollingFriction3D_model>(m, "Mixed_RollingFriction3D_model",
                                            "Rolling Friction-Contact 3D model parameters")
      .def(py::init<>())
      .def_readwrite("mu", &Mixed_RollingFriction3D_model::mu,
                     "Friction coefficients (pointer to array)")
      .def_readwrite("mur", &Mixed_RollingFriction3D_model::mur,
                     "Rolling friction coefficients (pointer to array)");

  // Mixed_VonMises_model
  py::class_<Mixed_VonMises_model>(m, "Mixed_VonMises_model",
                                   "Von Mises plasticity model parameters (yield stress)")
      .def(py::init<>())
      .def_readwrite("sigma_y", &Mixed_VonMises_model::sigma_y,
                     "Yield stresses (pointer to array)")
      .def_readwrite("hypothesis", &Mixed_VonMises_model::hypothesis,
                     "Yield set: plane strain cylinder (default), plane stress, ball");

  // Mixed_DruckerPrager_model
  py::class_<Mixed_DruckerPrager_model>(m, "Mixed_DruckerPrager_model",
                                        "Drucker-Prager plasticity model parameters")
      .def(py::init<>())
      .def_readwrite("eta", &Mixed_DruckerPrager_model::eta,
                     "Cone coefficients (pointer to array)")
      .def_readwrite("theta", &Mixed_DruckerPrager_model::theta,
                     "Dilatancy coefficients (pointer to array)");

  // MixedProblemBlock
  py::class_<MixedProblemBlock>(m, "MixedProblemBlock", "Block/sub-problem in a mixed problem")
      .def(py::init<>())
      .def_readwrite("start_index", &MixedProblemBlock::start_index,
                     "Start index in global vector")
      .def_readwrite("dimension", &MixedProblemBlock::dimension,
                     "Dimension of this block (2 or 3)")
      .def_readwrite("num_elements", &MixedProblemBlock::num_elements,
                     "Number of elements in this block")
      .def_readwrite("model_type", &MixedProblemBlock::model_type, "Model type enum")
      .def_readwrite("model", &MixedProblemBlock::model, "Model parameters union")
      .def_readwrite(
          "stress_coordinates", &MixedProblemBlock::stress_coordinates,
          "Coordinates of the stresses of a plasticity block (cone, Mandel, Voigt)");

  // MixedProblem
  py::class_<MixedProblem, py::smart_holder>(
      m, "MixedProblem",
      "Mixed problem structure combining friction-contact and plasticity models")
      .def(py::init([]() { return MixedProblemPtr(mixedProblem_new()); }))
      .def_readwrite("total_dimension", &MixedProblem::total_dimension,
                     "Total dimension of the problem")
      .def_readwrite("num_blocks", &MixedProblem::num_blocks, "Number of blocks/sub-problems")
      .def_readwrite("blocks", &MixedProblem::blocks, "Array of blocks")
      .def_readwrite("M", &MixedProblem::M, "M matrix (shared)")
      .def_readwrite("q", &MixedProblem::q, "q vector (shared)")
      .def_readonly("owns_data", &MixedProblem::owns_data,
                    "1 if M, q and the parameters are freed with the problem")
      .def(
          "display", [](MixedProblem* problem) { mixedProblem_display(problem); },
          "Display the mixed problem");

  // Factory function for creating an empty MixedProblem (M, q not owned)
  m.def(
      "MixedProblem_new", []() { return MixedProblemPtr(mixedProblem_new()); },
      "Create an empty MixedProblem");

  // Factory function for creating MixedProblem with data (copies, owned by the problem; M
  // is converted to column-major storage)
  m.def(
      "MixedProblem_new_with_data",
      [](int num_blocks, py::array_t<double> M, py::array_t<double> q) {
        auto Mf = py::array_t<double, py::array::f_style | py::array::forcecast>::ensure(M);
        if (!Mf || Mf.ndim() != 2 || Mf.shape(0) != Mf.shape(1) || Mf.shape(0) != q.size())
          throw std::invalid_argument("M must be a square matrix of the size of q");
        ssize_t n = Mf.shape(0);
        double* data = (double*)malloc((size_t)(n * n) * sizeof(double));
        std::memcpy(data, Mf.data(), (size_t)(n * n) * sizeof(double));
        NumericsMatrix* M_matrix = NM_create_with_data(NM_DENSE, (int)n, (int)n, data);
        MixedProblemPtr problem(
            mixedProblem_new_with_data(num_blocks, M_matrix, copy_vector(q, n, "q")));
        problem->owns_data = 1;
        return problem;
      },
      py::arg("num_blocks"), py::arg("M"), py::arg("q"),
      "Create a MixedProblem (M and q are copied and owned by the problem)");

  // Function to set a block
  m.def("MixedProblem_set_block", &mixedProblem_set_block, "Set block information",
        py::arg("problem"), py::arg("block_index"), py::arg("start_index"),
        py::arg("dimension"), py::arg("num_elements"), py::arg("model_type"));

  // Helper function to set friction 2D params
  m.def(
      "MixedProblem_set_friction2d_params",
      [](MixedProblem* problem, int block_index, py::array_t<double> mu) {
        require_owned(problem);
        return mixedProblem_set_friction2d_params(
            problem, block_index, copy_vector(mu, block_size(problem, block_index), "mu"));
      },
      py::arg("problem"), py::arg("block_index"), py::arg("mu"),
      "Set Friction-Contact 2D parameters for a block");

  // Helper function to set friction 3D params
  m.def(
      "MixedProblem_set_friction3d_params",
      [](MixedProblem* problem, int block_index, py::array_t<double> mu) {
        require_owned(problem);
        return mixedProblem_set_friction3d_params(
            problem, block_index, copy_vector(mu, block_size(problem, block_index), "mu"));
      },
      py::arg("problem"), py::arg("block_index"), py::arg("mu"),
      "Set Friction-Contact 3D parameters for a block");

  // Helper function to set rolling friction 2D params
  m.def(
      "MixedProblem_set_rolling_friction2d_params",
      [](MixedProblem* problem, int block_index, py::array_t<double> mu,
         py::array_t<double> mur) {
        require_owned(problem);
        ssize_t ne = block_size(problem, block_index);
        return mixedProblem_set_rolling_friction2d_params(
            problem, block_index, copy_vector(mu, ne, "mu"), copy_vector(mur, ne, "mur"));
      },
      py::arg("problem"), py::arg("block_index"), py::arg("mu"), py::arg("mur"),
      "Set Rolling Friction-Contact 2D parameters for a block");

  // Helper function to set rolling friction 3D params
  m.def(
      "MixedProblem_set_rolling_friction3d_params",
      [](MixedProblem* problem, int block_index, py::array_t<double> mu,
         py::array_t<double> mur) {
        require_owned(problem);
        ssize_t ne = block_size(problem, block_index);
        return mixedProblem_set_rolling_friction3d_params(
            problem, block_index, copy_vector(mu, ne, "mu"), copy_vector(mur, ne, "mur"));
      },
      py::arg("problem"), py::arg("block_index"), py::arg("mu"), py::arg("mur"),
      "Set Rolling Friction-Contact 3D parameters for a block");

  // Helper function to set Von Mises params
  m.def(
      "MixedProblem_set_vonmises_params",
      [](MixedProblem* problem, int block_index, py::array_t<double> sigma_y) {
        require_owned(problem);
        return mixedProblem_set_vonmises_params(
            problem, block_index,
            copy_vector(sigma_y, block_size(problem, block_index), "sigma_y"));
      },
      py::arg("problem"), py::arg("block_index"), py::arg("sigma_y"),
      "Set Von Mises parameters for a block");

  m.def("MixedProblem_set_vonmises_hypothesis", &mixedProblem_set_vonmises_hypothesis,
        "Set the hypothesis of a Von Mises block (plane strain, plane stress, ball)",
        py::arg("problem"), py::arg("block_index"), py::arg("hypothesis"));
  m.def("MixedProblem_set_stress_coordinates", &mixedProblem_set_stress_coordinates,
        "Set the stress coordinates of a plasticity block (cone, Cartesian Mandel / Voigt)",
        py::arg("problem"), py::arg("block_index"), py::arg("coordinates"));

  // Helper function to set Drucker-Prager params
  m.def(
      "MixedProblem_set_druckerprager_params",
      [](MixedProblem* problem, int block_index, py::array_t<double> eta,
         py::array_t<double> theta) {
        require_owned(problem);
        ssize_t ne = block_size(problem, block_index);
        return mixedProblem_set_druckerprager_params(problem, block_index,
                                                     copy_vector(eta, ne, "eta"),
                                                     copy_vector(theta, ne, "theta"));
      },
      py::arg("problem"), py::arg("block_index"), py::arg("eta"), py::arg("theta"),
      "Set Drucker-Prager parameters for a block");

  m.def(
      "MixedProblem_set_druckerprager_cohesion",
      [](MixedProblem* problem, int block_index, py::array_t<double> cohesion) {
        require_owned(problem);
        double* c = copy_vector(cohesion, block_size(problem, block_index), "cohesion");
        int info = mixedProblem_set_druckerprager_cohesion(problem, block_index, c);
        if (info) free(c);
        return info;
      },
      py::arg("problem"), py::arg("block_index"), py::arg("cohesion"),
      "Set the cohesion of a Drucker-Prager block (K = {|z_T| <= eta z_N + c})");

  // Solvers (registered: sn.SolverOptions(sn.SICONOS_MIXED_NSN) gives the default options)
  py::enum_<MIXED_SOLVER>(solver_ids, "MIXED_SOLVER", "Mixed problem solver IDs")
      .value("SICONOS_MIXED_NSGS", SICONOS_MIXED_NSGS, "Non-smooth Gauss-Seidel")
      .value("SICONOS_MIXED_NSN", SICONOS_MIXED_NSN, "Global semi-smooth Newton")
      .export_values();
  m.attr("SICONOS_MIXED_NSGS") = (int)SICONOS_MIXED_NSGS;
  m.attr("SICONOS_MIXED_NSN") = (int)SICONOS_MIXED_NSN;
  m.attr("SICONOS_MIXED_IPARAM_ERROR_EVALUATION") = (int)SICONOS_MIXED_IPARAM_ERROR_EVALUATION;
  m.attr("SICONOS_MIXED_IPARAM_SCALING_NORM") = (int)SICONOS_MIXED_IPARAM_SCALING_NORM;
  m.attr("SICONOS_MIXED_IPARAM_SCALING_SCOPE") = (int)SICONOS_MIXED_IPARAM_SCALING_SCOPE;
  m.attr("SICONOS_MIXED_IPARAM_SCALING_REDUCTION") =
      (int)SICONOS_MIXED_IPARAM_SCALING_REDUCTION;
  m.attr("SICONOS_MIXED_IPARAM_SCALING_RHO") = (int)SICONOS_MIXED_IPARAM_SCALING_RHO;
  // SICONOS_MIXED_NSN options (same indices and values as PLASTICITY_NSN_*)
  m.attr("SICONOS_MIXED_NSN_IPARAM_RHO_STRATEGY") = (int)SICONOS_MIXED_NSN_IPARAM_RHO_STRATEGY;
  m.attr("SICONOS_MIXED_NSN_IPARAM_LINESEARCH_MAX_ITER") =
      (int)SICONOS_MIXED_NSN_IPARAM_LINESEARCH_MAX_ITER;
  m.attr("SICONOS_MIXED_NSN_IPARAM_NEWTON_SYSTEM") =
      (int)SICONOS_MIXED_NSN_IPARAM_NEWTON_SYSTEM;
  m.attr("SICONOS_MIXED_NSN_IPARAM_CONTINUATION") = (int)SICONOS_MIXED_NSN_IPARAM_CONTINUATION;
  m.attr("SICONOS_MIXED_NSN_IPARAM_CONTINUATION_FIRST_MAX_ITER") =
      (int)SICONOS_MIXED_NSN_IPARAM_CONTINUATION_FIRST_MAX_ITER;
  m.attr("SICONOS_MIXED_NSN_IPARAM_LM_FALLBACK") = (int)SICONOS_MIXED_NSN_IPARAM_LM_FALLBACK;
  m.attr("SICONOS_MIXED_NSN_IPARAM_GLOBALIZATION") =
      (int)SICONOS_MIXED_NSN_IPARAM_GLOBALIZATION;
  m.attr("SICONOS_MIXED_NSN_DPARAM_CONTINUATION_MIN_INCREMENT") =
      (int)SICONOS_MIXED_NSN_DPARAM_CONTINUATION_MIN_INCREMENT;
  m.attr("SICONOS_MIXED_NSN_DPARAM_LM_COEF") = (int)SICONOS_MIXED_NSN_DPARAM_LM_COEF;
  m.attr("SICONOS_MIXED_NSN_DPARAM_RHO_FACTOR") = (int)SICONOS_MIXED_NSN_DPARAM_RHO_FACTOR;
  m.attr("SICONOS_MIXED_NSN_NEWTON_SYSTEM_AUTO") = (int)SICONOS_MIXED_NSN_NEWTON_SYSTEM_AUTO;
  m.attr("SICONOS_MIXED_NSN_NEWTON_SYSTEM_REDUCED") =
      (int)SICONOS_MIXED_NSN_NEWTON_SYSTEM_REDUCED;
  m.attr("SICONOS_MIXED_NSN_NEWTON_SYSTEM_VELOCITY") =
      (int)SICONOS_MIXED_NSN_NEWTON_SYSTEM_VELOCITY;

  // Global problem with frictional contacts and plasticity elements (GlobalMixedProblem.h),
  // read from a file (globalMixedProblem_printInFile) or built on a GlobalPlasticityProblem
  // without contacts
  py::class_<GlobalMixedProblem, py::smart_holder>(
      m, "GlobalMixedProblem",
      "Global problem W x = q + H [r; z_p], [u; y_p] = H^T x + [b_k; b_p], H = [H_v, 0; 0, "
      "H_s] "
      "(rows of x: velocities v, stresses s; frictional contacts and the plasticity elements "
      "of a GlobalPlasticityProblem), "
      "condensed by globalMixedProblem_driver")
      .def(py::init([](GlobalPlasticityProblem* plasticity) {
             GlobalMixedProblem* problem = globalMixedProblem_new();
             problem->plasticity = plasticity;
             return GlobalMixedProblemPtr(problem);
           }),
           py::arg("plasticity"), py::keep_alive<1, 2>(),
           "Problem without contacts on a GlobalPlasticityProblem (kept alive, not copied)")
      .def_readonly("numberOfContacts", &GlobalMixedProblem::numberOfContacts)
      .def_readonly("contactDimension", &GlobalMixedProblem::contactDimension)
      .def_property_readonly(
          "plasticity", [](GlobalMixedProblem& self) { return self.plasticity; },
          py::return_value_policy::reference_internal, "the GlobalPlasticityProblem");
  m.def(
      "globalMixedProblem_new_from_filename",
      [](const std::string& filename) {
        GlobalMixedProblem* problem = globalMixedProblem_new_from_filename(filename.c_str());
        if (!problem) throw std::runtime_error("cannot read the global problem " + filename);
        return GlobalMixedProblemPtr(problem);
      },
      py::arg("filename"), "Read a GlobalMixedProblem (globalMixedProblem_printInFile)");
  m.def(
      "globalMixedProblem_driver",
      [](GlobalMixedProblem* problem, py::array_t<double, py::array::c_style> z,
         py::array_t<double, py::array::c_style> y, py::array_t<double, py::array::c_style> x,
         SolverOptions* options) {
        ssize_t n = problem->plasticity->W->size0;
        ssize_t m_size = (ssize_t)problem->numberOfContacts * problem->contactDimension +
                         problem->plasticity->H->size1;
        if (z.size() != m_size || y.size() != m_size || x.size() != n)
          throw std::invalid_argument("z and y must have size d n_k + 3 n_c, x size n");
        return globalMixedProblem_driver(problem, z.mutable_data(), y.mutable_data(),
                                         x.mutable_data(), options);
      },
      // noconvert: the outputs are written in place, a converted copy would be lost
      py::arg("problem"), py::arg("z").noconvert(), py::arg("y").noconvert(),
      py::arg("x").noconvert(), py::arg("options"),
      "Solve the global problem through its condensation with the mixed solver of options "
      "(SICONOS_MIXED_NSN, SICONOS_MIXED_NSGS). z: contact reactions (warm start), then "
      "plastic multipliers; y: local velocities of the contacts, then stresses (warm start); "
      "x: global unknowns. Arrays float64, contiguous, modified in place. Returns info (0: "
      "converged).");
  m.def(
      "MixedProblem_solver_options",
      [](MixedProblem* problem, int solver_id) {
        SolverOptions* options = (SolverOptions*)malloc(sizeof(SolverOptions));
        if (solver_id == SICONOS_MIXED_NSN)
          mixedProblem_NSN_set_default_solver_options(problem, options);
        else if (solver_id == SICONOS_MIXED_NSGS)
          mixedProblem_NSGS_set_default_solver_options(problem, options);
        else {
          free(options);
          throw std::invalid_argument("solver_id: SICONOS_MIXED_NSGS or SICONOS_MIXED_NSN");
        }
        return std::shared_ptr<SolverOptions>(options, [](SolverOptions* p) {
          if (p) solver_options_delete(p);
        });
      },
      py::arg("problem"), py::arg("solver_id") = (int)SICONOS_MIXED_NSGS,
      "Default options of a mixed solver (SICONOS_MIXED_NSGS, SICONOS_MIXED_NSN)");
  // Driver (as plasticity_2d_driver): z and w are written in place, so they must be float64
  // and C-contiguous (noconvert: a converted copy would be lost); default options: those of
  // SICONOS_MIXED_NSGS (solver registry)
  auto driver = [](MixedProblem* problem, py::array_t<double, py::array::c_style> z,
                   py::array_t<double, py::array::c_style> w, SolverOptions* options) {
    if (z.size() != problem->total_dimension || w.size() != problem->total_dimension)
      throw std::invalid_argument("z and w must have the size total_dimension");
    SolverOptions* opts = options ? options : solver_options_create(SICONOS_MIXED_NSGS);
    int info = mixedProblem_driver(problem, z.mutable_data(), w.mutable_data(), opts);
    if (!options) solver_options_delete(opts);
    return info;
  };
  const char* driver_doc =
      "Solve the problem with mixedProblem_driver (default solver: SICONOS_MIXED_NSGS). z "
      "(initial guess / solution) and w (M z + q), float64 C-contiguous of size "
      "total_dimension, are modified in place. Returns info (0: converged).";
  m.def("mixedProblem_driver", driver, py::arg("problem"), py::arg("z").noconvert(),
        py::arg("w").noconvert(), py::arg("options") = nullptr, driver_doc);
  m.def("MixedProblem_driver", driver, py::arg("problem"), py::arg("z").noconvert(),
        py::arg("w").noconvert(), py::arg("options") = nullptr, driver_doc);

  // Error: w is set to M z + q (written in place: noconvert); z is only read
  auto compute_error = [](MixedProblem* problem, py::array_t<double, py::array::c_style> z,
                          py::array_t<double, py::array::c_style> w, double tolerance,
                          SolverOptions* options) {
    if (z.size() != problem->total_dimension || w.size() != problem->total_dimension)
      throw std::invalid_argument("z and w must have the size total_dimension");
    double error = 0.0;
    int info = mixedProblem_compute_error(problem, z.mutable_data(), w.mutable_data(),
                                          tolerance, options, &error);
    return py::make_tuple(info, error);
  };
  const char* error_doc =
      "Scaled natural-map error (see mixedProblem_compute_error); w is set to M z + q. "
      "Returns (info, error).";
  m.def("mixedProblem_compute_error", compute_error, py::arg("problem"), py::arg("z"),
        py::arg("w").noconvert(), py::arg("tolerance"), py::arg("options") = nullptr,
        error_doc);
  m.def("MixedProblem_compute_error", compute_error, py::arg("problem"), py::arg("z"),
        py::arg("w").noconvert(), py::arg("tolerance"), py::arg("options") = nullptr,
        error_doc);
  m.def(
      "MixedProblem_new_from_filename",
      [](const std::string& filename) {
        MixedProblem* problem = mixedProblem_new_from_filename(filename.c_str());
        if (!problem)
          throw std::runtime_error("cannot read the MixedProblem file " + filename);
        return MixedProblemPtr(problem);
      },
      py::arg("filename"), "Read a MixedProblem file (MIXED_PROBLEM 1 format)");
  m.def(
      "MixedProblem_printInFilename",
      [](MixedProblem* problem, const std::string& filename) {
        return mixedProblem_printInFilename(problem, filename.c_str());
      },
      py::arg("problem"), py::arg("filename"), "Write a MixedProblem file");

  // Utility function to get string representation of model type
  m.def("MixedModelType_to_string", &mixedModelType_to_string,
        "Get string representation of model type", py::arg("model_type"));
}
