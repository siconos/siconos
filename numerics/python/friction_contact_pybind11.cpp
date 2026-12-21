// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include <pybind11/eigen.h>
#include <pybind11/iostream.h>
#include <pybind11/pybind11.h>
#include <pybind11/pytypes.h>
#include <stdint.h>

#include <cstddef>
#include <memory>
#include <vector>

// #include <cassert>

#include "CohesiveFrictionContactProblem.h"
#include "CohesiveFrictionContact_options.h"
#include "FrictionContactProblem.h"
#include "FrictionContact_options.h"
#include "GenericMechanicalProblem.h"
#include "GlobalFrictionContactProblem.h"
#include "GlobalRollingFrictionContactProblem.h"
#include "NonSmoothDrivers.h"
#include "NonSmoothSolvers/NonSmoothGaussSeidel_options.h"
#include "NumericsFwd.h"
#include "NumericsMatrix_pybind11.h"
#include "RollingFrictionContactProblem.h"
#include "RollingFrictionContact_options.h"
#include "SiconosBlas.h"
#include "SolverOptions.h"
#include "fc2d_compute_error.h"
#include "fc3d_compute_error.h"
#include "fc3d_compute_rho.h"
#include "fclib_interface.h"
#include "gfc2d_compute_error.h"
#include "gfc2d_nonsmooth_Newton_AlartCurnier.h"
#include "gfc3d_compute_error.h"
#include "gfc3d_existence.h"
#include "numerics_errors.h"
#include "numerics_errors_pybind11.h"

namespace py = pybind11;

/**
 * @brief Check solver return code and throw Python exception on error
 */
inline void check_numerics_error(int info, const char* operation) {
  if (info != 0) throw std::runtime_error(numerics_info_error(info, operation));
}

void display_csc_matrix(const CSparseMatrix* csc) {
  std::cout << "START ... " << csc->nzmax << " " << csc->n << "\n";
  std::cout << "Adress csc->p : " << static_cast<void*>(csc->p) << std::endl;
  std::cout << "Adress  csc->i : " << static_cast<void*>(csc->i) << std::endl;
  std::cout << "Adresd csc->x : " << static_cast<void*>(csc->x) << std::endl;
  std::cout << "p:" << std::endl;
  for (int j = 0; j < csc->n + 1; ++j) {
    std::cout << csc->p[j] << " ";
  }
  std::cout << std::endl;

  std::cout << "i):" << std::endl;
  for (int j = 0; j < csc->nzmax; ++j) {
    std::cout << csc->i[j] << " ";
  }
  std::cout << std::endl;

  std::cout << "(x):" << std::endl;
  for (int j = 0; j < csc->nzmax; ++j) {
    std::cout << csc->x[j] << " ";
  }

  std::cout << std::endl;
}

struct FrictionContactProblemWrapper {
  FrictionContactProblem* problem_{nullptr};
  std::shared_ptr<SparseMatrixMemoryOwner> mem_for_Msparse{nullptr};
  std::shared_ptr<DenseMatrixMemoryOwner> mem_for_Mdense{nullptr};
  py::array_t<double> q_array;
  py::array_t<double> mu_array;

  FrictionContactProblemWrapper(int dimension, int nc, py::object matrix,
                                py::array_t<double> q, py::array_t<double> mu) {
    // Check input vectors and matrices sizes
    if (q.ndim() != 1 || q.shape(0) != dimension * nc)
      throw std::runtime_error("q must be a 1D array of size dim * nc");

    if (mu.ndim() != 1 || mu.shape(0) != nc)
      throw std::runtime_error("mu must be a 1D array of size nc");

    q_array = q;
    mu_array = mu;

    NumericsMatrix* nm;
    if (py::hasattr(matrix, "data") && py::hasattr(matrix, "indices") &&
        py::hasattr(matrix, "indptr")) {
      nm = set_matrix_sparse_new(*this, matrix, mem_for_Msparse);
    } else if (py::isinstance<py::array>(matrix)) {
      nm = set_matrix_dense_new(*this, matrix, mem_for_Mdense);
    } else {
      throw std::runtime_error("Unsupported matrix type");
    }
    problem_ = new FrictionContactProblem;
    problem_->dimension = dimension;
    problem_->numberOfContacts = nc;
    problem_->M = nm;
    problem_->q = static_cast<double*>(q_array.mutable_data());
    problem_->mu = static_cast<double*>(mu_array.mutable_data());
    assert(problem_->M->size0 == problem_->M->size1);
    assert(problem_->M->size0 == dimension * nc);
  }

  ~FrictionContactProblemWrapper() {
    if (problem_) {
      free_wrapped_matrix(problem_->M, mem_for_Msparse.get(), mem_for_Mdense.get());
      problem_->M = nullptr;
      delete problem_;
    }
  }

  py::object M() const {
    if (problem_->M->storageType == NM_SPARSE) {
      py::module sp = py::module::import("scipy.sparse");
      return sp.attr("csc_matrix")(
          py::make_tuple(mem_for_Msparse->data, mem_for_Msparse->indices,
                         mem_for_Msparse->indptr),
          py::make_tuple(problem_->M->size0, problem_->M->size1));
    } else {
      return mem_for_Mdense->data;
    }
  }

  py::array_t<double> q() const { return q_array; }
  py::array_t<double> mu() const { return mu_array; }

  int solve(py::array_t<double> r, py::array_t<double> w, SolverOptions* solver_options) {
    int info = -1;
    int default_solver_options = 0;
    if (problem_->dimension == 2) {
      if (solver_options == nullptr) {
        solver_options = solver_options_create(SICONOS_FRICTION_2D_NSGS);
        default_solver_options = 1;
      }
      info = fc2d_driver(problem_, r.mutable_data(), w.mutable_data(), solver_options);
      if (default_solver_options) {
        solver_options_delete(solver_options);
        solver_options = nullptr;
      }
    } else if (problem_->dimension == 3) {
      if (solver_options == nullptr) {
        solver_options = solver_options_create(SICONOS_FRICTION_3D_NSGS);
        default_solver_options = 1;
      }
      info = fc3d_driver(problem_, r.mutable_data(), w.mutable_data(), solver_options);
      if (default_solver_options) {
        solver_options_delete(solver_options);
        solver_options = nullptr;
      }
    } else {
      throw std::runtime_error("FrictionContactProblem solve: wrong dimension");
    }
    check_numerics_error(info, "FrictionContactProblem.solve");
    return info;
  };

  /* error of (r, u) as the solvers measure it (fc3d/fc2d_compute_error); the options define
     the error (natural map scaling), by default those of FC3D_NSN_AC / FC2D_NSGS */
  double compute_error(py::array_t<double, py::array::c_style | py::array::forcecast> r,
                       py::array_t<double, py::array::c_style | py::array::forcecast> u,
                       double tolerance, SolverOptions* solver_options) {
    const int dim = problem_->dimension;
    if (dim != 2 && dim != 3)
      throw std::runtime_error("FrictionContactProblem compute_error: wrong dimension");
    const py::ssize_t m = static_cast<py::ssize_t>(dim) * problem_->numberOfContacts;
    if (r.size() != m || u.size() != m)
      throw std::runtime_error("compute_error: reaction and velocity must have size dim * nc");
    std::unique_ptr<SolverOptions, decltype(&solver_options_delete)> owned(
        nullptr, solver_options_delete);
    SolverOptions* options = solver_options;
    if (!options) {
      owned.reset(solver_options_create(dim == 3 ? SICONOS_FRICTION_3D_NSN_AC
                                                 : SICONOS_FRICTION_2D_NSGS));
      options = owned.get();
    }
    std::vector<double> rr(r.data(), r.data() + m), uu(u.data(), u.data() + m);
    double error = 0.0;
    const int info =
        dim == 3
            ? fc3d_compute_error(problem_, rr.data(), uu.data(), tolerance, options, &error)
            : fc2d_compute_error(problem_, rr.data(), uu.data(), tolerance, options, &error);
    check_numerics_error(info > 1 || info < 0 ? info : 0,
                         "FrictionContactProblem.compute_error");
    return error;
  }

  py::array_t<double> compute_rho(int rho_strategy, double rho_value) {
    if (problem_->dimension != 3)
      throw std::runtime_error(
          "compute_rho is only available for 3D friction contact problems");

    int nc = problem_->numberOfContacts;
    py::array_t<double> rho({nc, 3});
    int info = fc3d_compute_rho(problem_, rho_strategy, rho_value, rho.mutable_data());
    check_numerics_error(info, "FrictionContactProblem.compute_rho");
    return rho;
  }

  void somefunc() {
    // test function ...
    if (problem_->M->storageType == NM_SPARSE) {
      CSparseMatrix* mat = problem_->M->sparse->csc;
      for (int i = 0; i < mat->nzmax; ++i) {
        mat->x[i] += 10.0;
      }
    } else {
      double* mat = problem_->M->dense;
      int size = problem_->M->size0 * problem_->M->size1;
      for (int i = 0; i < size; ++i) {
        mat[i] += 5.0;
      }
    }

    for (int i = 0; i < problem_->dimension * problem_->numberOfContacts; ++i)
      problem_->q[i] += 100.0;
  }
};

struct RollingFrictionContactProblemWrapper {
  RollingFrictionContactProblem* problem{nullptr};
  std::shared_ptr<SparseMatrixMemoryOwner> mem_for_Msparse{nullptr};
  std::shared_ptr<DenseMatrixMemoryOwner> mem_for_Mdense{nullptr};
  py::array_t<double> q_array;
  py::array_t<double> mu_array;
  py::array_t<double> mu_r_array;

  RollingFrictionContactProblemWrapper(int dimension, int nc, py::object matrix,
                                       py::array_t<double> q, py::array_t<double> mu,
                                       py::array_t<double> mu_r) {
    // Check input vectors and matrices sizes
    if (q.ndim() != 1 || q.shape(0) != dimension * nc)
      throw std::runtime_error("q must be a 1D array of size dim * nc");

    if (mu.ndim() != 1 || mu.shape(0) != nc)
      throw std::runtime_error("mu must be a 1D array of size nc");

    if (mu_r.ndim() != 1 || mu_r.shape(0) != nc)
      throw std::runtime_error("mu must be a 1D array of size nc");

    q_array = q;
    mu_array = mu;
    mu_r_array = mu_r;

    NumericsMatrix* nm;
    if (py::hasattr(matrix, "data") && py::hasattr(matrix, "indices") &&
        py::hasattr(matrix, "indptr")) {
      nm = set_matrix_sparse_new(*this, matrix, mem_for_Msparse);
    } else if (py::isinstance<py::array>(matrix)) {
      nm = set_matrix_dense_new(*this, matrix, mem_for_Mdense);
    } else {
      throw std::runtime_error("Unsupported matrix type");
    }

    problem = new RollingFrictionContactProblem;
    problem->dimension = dimension;
    problem->numberOfContacts = nc;
    problem->M = nm;
    problem->q = static_cast<double*>(q_array.mutable_data());
    problem->mu = static_cast<double*>(mu_array.mutable_data());
    problem->mu_r = static_cast<double*>(mu_r_array.mutable_data());
    assert(problem->M->size0 == problem->M->size1);
    assert(problem->M->size0 == dimension * nc);
  }

  ~RollingFrictionContactProblemWrapper() {
    if (problem) {
      free_wrapped_matrix(problem->M, mem_for_Msparse.get(), mem_for_Mdense.get());
      problem->M = nullptr;
      delete problem;
    }
  }

  py::object M() const {
    if (problem->M->storageType == NM_SPARSE) {
      py::module sp = py::module::import("scipy.sparse");
      return sp.attr("csc_matrix")(
          py::make_tuple(mem_for_Msparse->data, mem_for_Msparse->indices,
                         mem_for_Msparse->indptr),
          py::make_tuple(problem->M->size0, problem->M->size1));
    } else {
      return mem_for_Mdense->data;
    }
  }

  py::array_t<double> q() const { return q_array; }
  py::array_t<double> mu() const { return mu_array; }
  py::array_t<double> mu_r() const { return mu_r_array; }
};

/** Small RAII helper to temporarily set a user-provided rho vector on
 *  SolverOptions and restore the original settings on scope exit. */
struct RhoOptionGuard {
  SolverOptions* options;
  void* original_solverData;
  int original_strategy;
  bool active;

  explicit RhoOptionGuard(SolverOptions* opt)
      : options(opt),
        original_solverData(opt->solverData),
        original_strategy(opt->iparam[SICONOS_FRICTION_3D_NSN_RHO_STRATEGY]),
        active(false) {}

  void activate(double* rho_data) {
    options->solverData = rho_data;
    options->iparam[SICONOS_FRICTION_3D_NSN_RHO_STRATEGY] =
        SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_USER_PROVIDED;
    active = true;
  }

  ~RhoOptionGuard() {
    if (active) {
      options->solverData = original_solverData;
      options->iparam[SICONOS_FRICTION_3D_NSN_RHO_STRATEGY] = original_strategy;
    }
  }
};

struct GlobalFrictionContactProblemWrapper {
  GlobalFrictionContactProblem* problem{nullptr};
  std::shared_ptr<SparseMatrixMemoryOwner> mem_for_Msparse{nullptr};
  std::shared_ptr<DenseMatrixMemoryOwner> mem_for_Mdense{nullptr};
  std::shared_ptr<SparseMatrixMemoryOwner> mem_for_Hsparse{nullptr};
  std::shared_ptr<DenseMatrixMemoryOwner> mem_for_Hdense{nullptr};
  py::array_t<double> q_array;
  py::array_t<double> mu_array;
  py::array_t<double> b_array;
  bool own_b_ = false;

  GlobalFrictionContactProblemWrapper(int dimension, int nc, py::object matrixM,
                                      py::object matrixH, py::array_t<double> q,
                                      py::array_t<double> mu, py::object b_obj = py::none()) {
    // Check input vectors and matrices sizes
    if (q.ndim() != 1) throw std::runtime_error("q must be a 1D array");

    if (mu.ndim() != 1 || mu.shape(0) != nc)
      throw std::runtime_error("mu must be a 1D array of size nc");

    q_array = q;
    mu_array = mu;

    NumericsMatrix* nm;
    if (py::hasattr(matrixM, "data") && py::hasattr(matrixM, "indices") &&
        py::hasattr(matrixM, "indptr")) {
      nm = set_matrix_sparse_new(*this, matrixM, mem_for_Msparse);
    } else if (py::isinstance<py::array>(matrixM)) {
      nm = set_matrix_dense_new(*this, matrixM, mem_for_Mdense);
    } else {
      throw std::runtime_error("Unsupported matrix type");
    }

    NumericsMatrix* nH;
    if (py::hasattr(matrixH, "data") && py::hasattr(matrixH, "indices") &&
        py::hasattr(matrixH, "indptr")) {
      nH = set_matrix_sparse_new(*this, matrixH, mem_for_Hsparse);
    } else if (py::isinstance<py::array>(matrixH)) {
      nH = set_matrix_dense_new(*this, matrixH, mem_for_Hdense);
    } else {
      throw std::runtime_error("Unsupported matrix type");
    }

    problem = new GlobalFrictionContactProblem;
    problem->dimension = dimension;
    problem->numberOfContacts = nc;
    problem->M = nm;
    problem->H = nH;
    problem->q = static_cast<double*>(q_array.mutable_data());
    problem->mu = static_cast<double*>(mu_array.mutable_data());

    if (!b_obj.is_none()) {
      b_array = b_obj.cast<py::array_t<double>>();
      own_b_ = false;
      if (b_array.ndim() != 1 || b_array.shape(0) != dimension * nc)
        throw std::runtime_error("b must be a 1D array of size dimension * nc");
      problem->b = static_cast<double*>(b_array.mutable_data());
    } else {
      double* b_data = (double*)calloc((size_t)dimension * nc, sizeof(double));
      b_array = py::array_t<double>(dimension * nc, b_data);
      own_b_ = true;
      problem->b = b_data;
    }
    problem->norm_q = cblas_dnrm2(q.shape(0), problem->q, 1);
    problem->norm_b = cblas_dnrm2(dimension * nc, problem->b, 1);
    problem->M_inverse = nullptr;
    problem->name = nullptr;
    problem->env = nullptr;

    assert(problem->M->size0 == problem->M->size1);
    assert(problem->H->size0 == problem->M->size0);
    assert(problem->H->size1 == dimension * nc);
    assert(q.shape(0) == problem->M->size0);
  }

  ~GlobalFrictionContactProblemWrapper() {
    if (problem) {
      if (own_b_ && problem->b) {
        free(problem->b);
        problem->b = nullptr;
      }
      free_wrapped_matrix(problem->M, mem_for_Msparse.get(), mem_for_Mdense.get());
      problem->M = nullptr;
      free_wrapped_matrix(problem->H, mem_for_Hsparse.get(), mem_for_Hdense.get());
      problem->H = nullptr;
      delete problem;
    }
  }

  py::object M() const {
    if (problem->M->storageType == NM_SPARSE) {
      py::module sp = py::module::import("scipy.sparse");
      return sp.attr("csc_matrix")(
          py::make_tuple(mem_for_Msparse->data, mem_for_Msparse->indices,
                         mem_for_Msparse->indptr),
          py::make_tuple(problem->M->size0, problem->M->size1));
    } else {
      return mem_for_Mdense->data;
    }
  }
  py::object H() const {
    if (problem->H->storageType == NM_SPARSE) {
      py::module sp = py::module::import("scipy.sparse");
      return sp.attr("csc_matrix")(
          py::make_tuple(mem_for_Hsparse->data, mem_for_Hsparse->indices,
                         mem_for_Hsparse->indptr),
          py::make_tuple(problem->H->size0, problem->H->size1));
    } else {
      return mem_for_Hdense->data;
    }
  }

  py::array_t<double> q() const { return q_array; }
  py::array_t<double> mu() const { return mu_array; }
  py::array_t<double> b() const { return b_array; }

  int solve(py::array_t<double> reaction, py::array_t<double> velocity,
            py::array_t<double> globalVelocity, SolverOptions* solver_options,
            py::object rho_obj = py::none()) {
    int info = -1;

    std::unique_ptr<SolverOptions, decltype(&solver_options_delete)> owned_options(
        nullptr, solver_options_delete);
    SolverOptions* options = solver_options;
    if (options == nullptr) {
      int solver_id = (problem->dimension == 2) ? SICONOS_GLOBAL_FRICTION_2D_NSN_AC
                                                : SICONOS_GLOBAL_FRICTION_3D_NSN_AC;
      owned_options.reset(solver_options_create(solver_id));
      options = owned_options.get();
    }

    py::array_t<double> rho;
    RhoOptionGuard rho_guard(options);
    if (!rho_obj.is_none()) {
      if (problem->dimension != 3)
        throw std::runtime_error(
            "rho parameter is only supported for 3D global friction contact problems");
      rho = rho_obj.cast<py::array_t<double>>();
      if (rho.ndim() != 1 || rho.shape(0) != problem->dimension * problem->numberOfContacts)
        throw std::runtime_error(
            "rho must be a 1D array of size dimension * numberOfContacts");
      rho_guard.activate(rho.mutable_data());
    }

    if (problem->dimension == 2) {
      info = gfc2d_driver(problem, reaction.mutable_data(), velocity.mutable_data(),
                          globalVelocity.mutable_data(), options);
    } else if (problem->dimension == 3) {
      info = gfc3d_driver(problem, reaction.mutable_data(), velocity.mutable_data(),
                          globalVelocity.mutable_data(), options);
    } else {
      throw std::runtime_error("GlobalFrictionContactProblem solve: wrong dimension");
    }

    check_numerics_error(info, "GlobalFrictionContactProblem.solve");
    return info;
  }

  /* error of (r, u, v) as the solvers measure it (gfc3d/gfc2d_compute_error, with the norms of
     q and b of the drivers); the options define the error (natural map scaling), by default
     those of GFC3D_NSN_AC / GFC2D_NSN_AC. u is recomputed as H^T v + b. */
  double compute_error(py::array_t<double, py::array::c_style | py::array::forcecast> r,
                       py::array_t<double, py::array::c_style | py::array::forcecast> u,
                       py::array_t<double, py::array::c_style | py::array::forcecast> v,
                       double tolerance, SolverOptions* solver_options) {
    const int dim = problem->dimension;
    if (dim != 2 && dim != 3)
      throw std::runtime_error("GlobalFrictionContactProblem compute_error: wrong dimension");
    const py::ssize_t m = static_cast<py::ssize_t>(dim) * problem->numberOfContacts;
    const py::ssize_t n = problem->M->size0;
    if (r.size() != m || u.size() != m || v.size() != n)
      throw std::runtime_error(
          "compute_error: reaction and velocity must have size dim * nc, global velocity n");
    std::unique_ptr<SolverOptions, decltype(&solver_options_delete)> owned(
        nullptr, solver_options_delete);
    SolverOptions* options = solver_options;
    if (!options) {
      owned.reset(solver_options_create(dim == 3 ? SICONOS_GLOBAL_FRICTION_3D_NSN_AC
                                                 : SICONOS_GLOBAL_FRICTION_2D_NSN_AC));
      options = owned.get();
    }
    std::vector<double> rr(r.data(), r.data() + m), uu(u.data(), u.data() + m),
        vv(v.data(), v.data() + n);
    const double norm_q = cblas_dnrm2(static_cast<int>(n), problem->q, 1);
    const double norm_b = problem->b ? cblas_dnrm2(static_cast<int>(m), problem->b, 1) : 0.0;
    double error = 0.0;
    const int info = dim == 3
                         ? gfc3d_compute_error(problem, rr.data(), uu.data(), vv.data(),
                                               tolerance, options, norm_q, norm_b, &error)
                         : gfc2d_compute_error(problem, rr.data(), uu.data(), vv.data(),
                                               tolerance, options, norm_q, norm_b, &error);
    check_numerics_error(info > 1 || info < 0 ? info : 0,
                         "GlobalFrictionContactProblem.compute_error");
    return error;
  }

  py::array_t<double> compute_rho_from_diagonal_approximation() {
    const int dim = problem->dimension;
    if (dim != 2 && dim != 3)
      throw std::runtime_error(
          "compute_rho_from_diagonal_approximation: only 2D and 3D problems are supported");
    py::array_t<double> rho(static_cast<py::ssize_t>(dim) * problem->numberOfContacts);
    int info = globalFrictionContact_compute_rho_from_diagonal_approximation(
        problem, rho.mutable_data());
    check_numerics_error(
        info, "GlobalFrictionContactProblem.compute_rho_from_diagonal_approximation");
    return rho;
  }

  py::dict check_existence(double tol, int max_iter, double eta_tol, double bracket_tol,
                           bool homogeneous, int verbose) {
    if (problem->dimension != 3)
      throw std::runtime_error("check_existence: only 3D problems are supported");
    gfc3d_existence_options options;
    gfc3d_existence_options_default(&options);
    options.tol = tol;
    options.max_iter = max_iter;
    options.eta_tol = eta_tol;
    options.bracket_tol = bracket_tol;
    options.homogeneous = homogeneous ? 1 : 0;
    options.verbose = verbose;
    gfc3d_existence_result res;
    const int info = gfc3d_check_existence(problem, &options, &res);
    py::dict out;
    const char* status[] = {"strictly_feasible", "jammed", "undecided"};
    out["info"] = info;
    out["status"] = status[res.status];
    out["eta"] = res.eta;
    out["eta_rel"] = res.eta_rel;
    out["eta_lower"] = res.eta_lower;
    out["eta_upper"] = res.eta_upper;
    out["sigma"] = res.sigma;
    out["beta"] = res.beta;
    out["tau"] = res.tau;
    out["iterations"] = res.iterations;
    out["primal_residual"] = res.primal_residual;
    out["dual_residual"] = res.dual_residual;
    out["complementarity"] = res.complementarity;
    out["M_asymmetry"] = res.M_asymmetry;
    out["certificate_residual"] = res.certificate_residual;
    out["b_dot_r"] = res.b_dot_r;
    out["support"] = res.support;
    const py::ssize_t n = problem->M->size0, m = 3 * problem->numberOfContacts;
    out["v"] = py::array_t<double>(n, res.v);
    out["r"] = py::array_t<double>(m, res.r);
    gfc3d_existence_result_free(&res);
    return out;
  }

  int warm_start(py::array_t<double> reaction, py::array_t<double> velocity,
                 py::array_t<double> globalVelocity, SolverOptions* solver_options) {
    int default_solver_options = 0;
    if (solver_options == nullptr) {
      solver_options = solver_options_create(SICONOS_GLOBAL_FRICTION_2D_NSN_AC);
      default_solver_options = 1;
    }
    int info =
        gfc2d_nsn_ac_warm_start(problem, reaction.mutable_data(), velocity.mutable_data(),
                                globalVelocity.mutable_data(), solver_options);
    if (default_solver_options) {
      solver_options_delete(solver_options);
      solver_options = nullptr;
    }
    return info;
  }

  static std::unique_ptr<GlobalFrictionContactProblemWrapper> from_file(
      const std::string& fname) {
    GlobalFrictionContactProblem* problem =
        globalFrictionContact_new_from_filename(fname.c_str());
    if (!problem)
      throw std::runtime_error("Failed to read global friction contact problem from file");

    const int dim = problem->dimension;
    const int nc = problem->numberOfContacts;
    const int n = problem->M->size0;

    py::object matrixM;
    py::object matrixH;
    if (problem->M->storageType == NM_DENSE && problem->H->storageType == NM_DENSE) {
      py::array_t<double> Marray({n, n}, {sizeof(double), n * sizeof(double)});
      std::memcpy(Marray.mutable_data(), problem->M->dense, n * n * sizeof(double));
      matrixM = Marray;

      py::array_t<double> Harray({n, dim * nc}, {sizeof(double), n * sizeof(double)});
      std::memcpy(Harray.mutable_data(), problem->H->dense, n * dim * nc * sizeof(double));
      matrixH = Harray;
    } else {
      globalFrictionContactProblem_free(problem);
      throw std::runtime_error(
          "GlobalFrictionContactProblem.from_file only supports dense matrices");
    }

    py::array_t<double> qarray(problem->M->size1);
    std::memcpy(qarray.mutable_data(), problem->q, problem->M->size1 * sizeof(double));
    py::array_t<double> muarray(nc);
    std::memcpy(muarray.mutable_data(), problem->mu, nc * sizeof(double));
    py::array_t<double> barray(dim * nc);
    std::memcpy(barray.mutable_data(), problem->b, dim * nc * sizeof(double));

    globalFrictionContactProblem_free(problem);

    return std::make_unique<GlobalFrictionContactProblemWrapper>(dim, nc, matrixM, matrixH,
                                                                 qarray, muarray, barray);
  }

  int write_to_file(const std::string& fname) const {
    return globalFrictionContactProblem_printInFilename(problem, fname.c_str());
  }

#if defined(WITH_FCLIB)
  int write_to_fclib(const std::string& fname, const std::string& title,
                     const std::string& description, const std::string& mathInfo) const {
    return globalFrictionContact_fclib_write(
        problem, const_cast<char*>(title.c_str()), const_cast<char*>(description.c_str()),
        const_cast<char*>(mathInfo.c_str()), fname.c_str());
  }
#endif

  void somefunc() {
    // test function ...
    if (problem->M->storageType == NM_SPARSE) {
      CSparseMatrix* mat = problem->M->sparse->csc;
      for (int i = 0; i < mat->nzmax; ++i) {
        mat->x[i] += 10.0;
      }
    } else {
      double* mat = problem->M->dense;
      int size = problem->M->size0 * problem->M->size1;
      for (int i = 0; i < size; ++i) {
        mat[i] += 5.0;
      }
    }

    for (int i = 0; i < problem->dimension * problem->numberOfContacts; ++i)
      problem->q[i] += 100.0;
  }
};

struct GlobalRollingFrictionContactProblemWrapper {
  GlobalRollingFrictionContactProblem* problem{nullptr};
  std::shared_ptr<SparseMatrixMemoryOwner> mem_for_Msparse{nullptr};
  std::shared_ptr<DenseMatrixMemoryOwner> mem_for_Mdense{nullptr};
  std::shared_ptr<SparseMatrixMemoryOwner> mem_for_Hsparse{nullptr};
  std::shared_ptr<DenseMatrixMemoryOwner> mem_for_Hdense{nullptr};
  py::array_t<double> q_array;
  py::array_t<double> mu_array;
  py::array_t<double> mu_r_array;

  GlobalRollingFrictionContactProblemWrapper(int dimension, int nc, py::object matrixM,
                                             py::object matrixH, py::array_t<double> q,
                                             py::array_t<double> mu,
                                             py::array_t<double> mu_r) {
    // Check input vectors and matrices sizes
    if (q.ndim() != 1) throw std::runtime_error("q must be a 1D array");

    if (mu.ndim() != 1 || mu.shape(0) != nc)
      throw std::runtime_error("mu must be a 1D array of size nc");

    if (mu_r.ndim() != 1 || mu_r.shape(0) != nc)
      throw std::runtime_error("mu must be a 1D array of size nc");

    q_array = q;
    mu_array = mu;
    mu_r_array = mu_r;

    NumericsMatrix* nm;
    if (py::hasattr(matrixM, "data") && py::hasattr(matrixM, "indices") &&
        py::hasattr(matrixM, "indptr")) {
      nm = set_matrix_sparse_new(*this, matrixM, mem_for_Msparse);
    } else if (py::isinstance<py::array>(matrixM)) {
      nm = set_matrix_dense_new(*this, matrixM, mem_for_Mdense);
    } else {
      throw std::runtime_error("Unsupported matrix type");
    }

    NumericsMatrix* nH;
    if (py::hasattr(matrixH, "data") && py::hasattr(matrixH, "indices") &&
        py::hasattr(matrixH, "indptr")) {
      nH = set_matrix_sparse_new(*this, matrixH, mem_for_Hsparse);
    } else if (py::isinstance<py::array>(matrixH)) {
      nH = set_matrix_dense_new(*this, matrixH, mem_for_Hdense);
    } else {
      throw std::runtime_error("Unsupported matrix type");
    }

    problem = new GlobalRollingFrictionContactProblem;
    problem->dimension = dimension;
    problem->numberOfContacts = nc;
    problem->M = nm;
    problem->H = nH;
    problem->q = static_cast<double*>(q_array.mutable_data());
    problem->mu = static_cast<double*>(mu_array.mutable_data());
    problem->mu_r = static_cast<double*>(mu_r_array.mutable_data());
    assert(problem->M->size0 == problem->M->size1);
    assert(problem->H->size0 == problem->M->size0);
    assert(problem->H->size1 == dimension * nc);
    assert(q.shape(0) == problem->M->size0);
  }

  ~GlobalRollingFrictionContactProblemWrapper() {
    if (problem) {
      free_wrapped_matrix(problem->M, mem_for_Msparse.get(), mem_for_Mdense.get());
      problem->M = nullptr;
      free_wrapped_matrix(problem->H, mem_for_Hsparse.get(), mem_for_Hdense.get());
      problem->H = nullptr;
      delete problem;
    }
  }

  py::object M() const {
    if (problem->M->storageType == NM_SPARSE) {
      py::module sp = py::module::import("scipy.sparse");
      return sp.attr("csc_matrix")(
          py::make_tuple(mem_for_Msparse->data, mem_for_Msparse->indices,
                         mem_for_Msparse->indptr),
          py::make_tuple(problem->M->size0, problem->M->size1));
    } else {
      return mem_for_Mdense->data;
    }
  }
  py::object H() const {
    if (problem->H->storageType == NM_SPARSE) {
      py::module sp = py::module::import("scipy.sparse");
      return sp.attr("csc_matrix")(
          py::make_tuple(mem_for_Hsparse->data, mem_for_Hsparse->indices,
                         mem_for_Hsparse->indptr),
          py::make_tuple(problem->H->size0, problem->H->size1));
    } else {
      return mem_for_Hdense->data;
    }
  }

  py::array_t<double> q() const { return q_array; }
  py::array_t<double> mu() const { return mu_array; }
  py::array_t<double> mu_r() const { return mu_r_array; }

  void somefunc() {
    // test function ...
    if (problem->M->storageType == NM_SPARSE) {
      CSparseMatrix* mat = problem->M->sparse->csc;
      for (int i = 0; i < mat->nzmax; ++i) {
        mat->x[i] += 10.0;
      }
    } else {
      double* mat = problem->M->dense;
      int size = problem->M->size0 * problem->M->size1;
      for (int i = 0; i < size; ++i) {
        mat[i] += 5.0;
      }
    }

    for (int i = 0; i < problem->dimension * problem->numberOfContacts; ++i)
      problem->q[i] += 100.0;
  }
};

void wrap_friction_contact(py::module_& m, py::module_& params, py::module_& solver_ids) {
  py::class_<FrictionContactProblemWrapper, py::smart_holder>(m, "FrictionContactProblem")
      .def(py::init<int, int, py::object, py::array_t<double>, py::array_t<double>>(),
           py::arg("dimension"), py::arg("number_of_contacts"), py::arg("matrix"),
           py::arg("q"), py::arg("mu"))
      .def("M", &FrictionContactProblemWrapper::M)
      .def("q", &FrictionContactProblemWrapper::q)
      .def("mu", &FrictionContactProblemWrapper::mu)
      .def_property_readonly(
          "dimension",
          [](const FrictionContactProblemWrapper& self) { return self.problem_->dimension; })
      .def_property_readonly("numberOfContacts",
                             [](const FrictionContactProblemWrapper& self) {
                               return self.problem_->numberOfContacts;
                             })
      .def("__repr__",
           [](const FrictionContactProblemWrapper& self) {
             std::stringstream ss;
             ss << "<FrictionContactProblemWrapper>\n";
             ss << "  dimension: " << self.problem_->dimension << "\n";
             ss << "  numberOfContacts: " << self.problem_->numberOfContacts << "\n";
             ss << "  M:\n" << py::str(self.M()).cast<std::string>() << "\n";
             ss << "  q: " << py::str(self.q()).cast<std::string>() << "\n";
             ss << "  mu: " << py::str(self.mu()).cast<std::string>() << "\n";
             if (self.problem_->M->sparse != nullptr) {
               CSparseMatrix* csc = self.problem_->M->sparse->csc;
               display_csc_matrix(csc);
             } else {
               ss << "  Dense matrix (matrix0):\n";
               for (int i = 0; i < self.problem_->M->size0; ++i) {
                 for (int j = 0; j < self.problem_->M->size1; ++j) {
                   ss << self.problem_->M->dense[i * self.problem_->M->size1 + j] << " ";
                 }
                 ss << "\n";
               }
             }

             return ss.str();
           })
      .def("somefunc", &FrictionContactProblemWrapper::somefunc)
      .def("compute_rho", &FrictionContactProblemWrapper::compute_rho, py::arg("rho_strategy"),
           py::arg("rho_value") = 0.0,
           "Compute rho values for all contacts using the given strategy")
      .def("solve", &FrictionContactProblemWrapper::solve, py::arg("reactions"),
           py::arg("velocities"), py::arg("solver_options") = nullptr)
      .def(
          "compute_error", &FrictionContactProblemWrapper::compute_error, py::arg("reaction"),
          py::arg("velocity"), py::arg("tolerance"), py::arg("solver_options") = nullptr,
          "Error of (reaction, velocity) as the solvers measure it (fc3d/fc2d_compute_error). "
          "The solver options define the error (natural-map scaling); by default those of "
          "FC3D_NSN_AC (3D) or FC2D_NSGS (2D).");

  py::class_<RollingFrictionContactProblemWrapper, py::smart_holder>(
      m, "RollingFrictionContactProblem")
      .def(py::init<int, int, py::object, py::array_t<double>, py::array_t<double>,
                    py::array_t<double>>(),
           py::arg("dimension"), py::arg("number_of_contacts"), py::arg("matrix"),
           py::arg("q"), py::arg("mu"), py::arg("mu_r"))
      .def("M", &RollingFrictionContactProblemWrapper::M)
      .def("q", &RollingFrictionContactProblemWrapper::q)
      .def("mu", &RollingFrictionContactProblemWrapper::mu)
      .def("mu_r", &RollingFrictionContactProblemWrapper::mu_r)
      .def_property_readonly("dimension",
                             [](const RollingFrictionContactProblemWrapper& self) {
                               return self.problem->dimension;
                             })
      .def_property_readonly("numberOfContacts",
                             [](const RollingFrictionContactProblemWrapper& self) {
                               return self.problem->numberOfContacts;
                             })
      .def("__repr__", [](const RollingFrictionContactProblemWrapper& self) {
        std::stringstream ss;
        ss << "<RollingFrictionContactProblemWrapper>\n";
        ss << "  dimension: " << self.problem->dimension << "\n";
        ss << "  numberOfContacts: " << self.problem->numberOfContacts << "\n";
        ss << "  M:\n" << py::str(self.M()).cast<std::string>() << "\n";
        ss << "  q: " << py::str(self.q()).cast<std::string>() << "\n";
        ss << "  mu: " << py::str(self.mu()).cast<std::string>() << "\n";
        if (self.problem->M->sparse != nullptr) {
          CSparseMatrix* csc = self.problem->M->sparse->csc;
          display_csc_matrix(csc);
        } else {
          ss << "  Dense matrix (matrix0):\n";
          for (int i = 0; i < self.problem->M->size0; ++i) {
            for (int j = 0; j < self.problem->M->size1; ++j) {
              ss << self.problem->M->dense[i * self.problem->M->size1 + j] << " ";
            }
            ss << "\n";
          }
        }

        return ss.str();
      });

  py::class_<GlobalFrictionContactProblemWrapper, py::smart_holder>(
      m, "GlobalFrictionContactProblem")
      .def(py::init<int, int, py::object, py::object, py::array_t<double>, py::array_t<double>,
                    py::object>(),
           py::arg("dimension"), py::arg("number_of_contacts"), py::arg("M"), py::arg("H"),
           py::arg("q"), py::arg("mu"), py::arg("b") = py::none(),
           "Build with all operators/parameters (H, M, ...)")
      .def(py::init([](const std::string& fname) {
             return GlobalFrictionContactProblemWrapper::from_file(fname);
           }),
           py::arg("fname"), "Build from file (dense matrices)")
      .def("M", &GlobalFrictionContactProblemWrapper::M)
      .def("H", &GlobalFrictionContactProblemWrapper::H)
      .def("q", &GlobalFrictionContactProblemWrapper::q)
      .def("b", &GlobalFrictionContactProblemWrapper::b, "Contact gap velocity")
      .def("mu", &GlobalFrictionContactProblemWrapper::mu, "Friction coefficient")
      .def_property_readonly("dimension",
                             [](const GlobalFrictionContactProblemWrapper& self) {
                               return self.problem->dimension;
                             })
      .def_property_readonly("numberOfContacts",
                             [](const GlobalFrictionContactProblemWrapper& self) {
                               return self.problem->numberOfContacts;
                             })
      .def("__repr__",
           [](const GlobalFrictionContactProblemWrapper& self) {
             std::stringstream ss;
             ss << "<GlobalFrictionContactProblemWrapper>\n";
             ss << "  dimension: " << self.problem->dimension << "\n";
             ss << "  numberOfContacts: " << self.problem->numberOfContacts << "\n";
             ss << "  M:\n" << py::str(self.M()).cast<std::string>() << "\n";
             ss << "  H:\n" << py::str(self.H()).cast<std::string>() << "\n";
             ss << "  q: " << py::str(self.q()).cast<std::string>() << "\n";
             ss << "  mu: " << py::str(self.mu()).cast<std::string>() << "\n";
             if (self.problem->M->sparse != nullptr) {
               CSparseMatrix* csc = self.problem->M->sparse->csc;
               display_csc_matrix(csc);
             } else {
               ss << "  Dense matrix (matrix0):\n";
               for (int i = 0; i < self.problem->M->size0; ++i) {
                 for (int j = 0; j < self.problem->M->size1; ++j) {
                   ss << self.problem->M->dense[i * self.problem->M->size1 + j] << " ";
                 }
                 ss << "\n";
               }
             }

             return ss.str();
           })
      .def("somefunc", &GlobalFrictionContactProblemWrapper::somefunc)
      .def("solve", &GlobalFrictionContactProblemWrapper::solve, py::arg("reaction"),
           py::arg("velocity"), py::arg("global_velocity"),
           py::arg("solver_options") = nullptr, py::arg("rho") = py::none(),
           "Solve the global friction contact problem. When rho is provided, it is "
           "used as the per-contact Alart-Curnier scaling vector (3 values per contact).")
      .def("compute_error", &GlobalFrictionContactProblemWrapper::compute_error,
           py::arg("reaction"), py::arg("velocity"), py::arg("global_velocity"),
           py::arg("tolerance"), py::arg("solver_options") = nullptr,
           "Error of (reaction, velocity, global_velocity) as the solvers measure it "
           "(gfc3d/gfc2d_compute_error, velocity recomputed as H^T v + b). The solver options "
           "define the error (natural-map scaling); by default those of GFC3D_NSN_AC (3D) or "
           "GFC2D_NSN_AC (2D).")
      .def("compute_rho_from_diagonal_approximation",
           &GlobalFrictionContactProblemWrapper::compute_rho_from_diagonal_approximation,
           "Compute the NSN rho vector (dimension * numberOfContacts values) from the "
           "diagonal approximation W ~ H^T diag(M)^{-1} H of the reduced matrix. "
           "This is what the solver uses with the *_NSN_WARM_START_RHO_FROM_DIAGONAL "
           "strategy.")
      .def("check_existence", &GlobalFrictionContactProblemWrapper::check_existence,
           py::arg("tol") = 1e-8, py::arg("max_iter") = 100, py::arg("eta_tol") = 1e-8,
           py::arg("bracket_tol") = 1e-6, py::arg("homogeneous") = false,
           py::arg("verbose") = 0,
           "Check the sufficient condition for the existence of a solution (3D, M symmetric "
           "part positive definite): a velocity v with H^T v + b in the interior of the dual "
           "Coulomb cones (gfc3d_check_existence, "
           "docs/devel/GLOBAL_FRICTION_CONTACT.md#existence). Returns a "
           "dict: status ('strictly_feasible', 'jammed', 'undecided'), the margin bracket "
           "eta_lower <= eta <= eta_upper (velocity per square root of energy), eta_rel = "
           "eta / sigma, tau, the separating direction v and the certificate r (in K, sum "
           "of r_N = 1; a self-stress H r ~ 0 when jammed), its residual |H r|_{M^-1} / "
           "sigma, b.r, support (contacts carrying r), iterations and residuals.")
      .def("warm_start", &GlobalFrictionContactProblemWrapper::warm_start, py::arg("reaction"),
           py::arg("velocity"), py::arg("global_velocity"),
           py::arg("solver_options") = nullptr,
           "Run a VI-FPP warm start / fallback for the NSN solver")
      .def_static("from_file", &GlobalFrictionContactProblemWrapper::from_file,
                  py::arg("fname"), "Read a global friction contact problem from a file")
      .def("write_to_file", &GlobalFrictionContactProblemWrapper::write_to_file,
           py::arg("fname"), "Write the problem to a text file")
#if defined(WITH_FCLIB)
      .def("write_to_fclib", &GlobalFrictionContactProblemWrapper::write_to_fclib,
           py::arg("fname"), py::arg("title") = "", py::arg("description") = "",
           py::arg("mathInfo") = "", "Write the problem to an FCLIB HDF5 file")
#endif
      ;

#if defined(WITH_FCLIB)
  using DoubleArray = py::array_t<double, py::array::c_style | py::array::forcecast>;
  m.def(
      "global_fclib_write_solution",
      [](const std::string& fname, DoubleArray v, DoubleArray u, DoubleArray r) {
        return globalFrictionContact_fclib_write_solution(v.mutable_data(), u.mutable_data(),
                                                          r.mutable_data(), fname.c_str());
      },
      py::arg("fname"), py::arg("global_velocity"), py::arg("velocity"), py::arg("reaction"),
      "Write the solution (v, u, r) in the FCLIB file of a global problem (1 on success)");
  m.def(
      "global_fclib_write_guess",
      [](const std::string& fname, DoubleArray v, DoubleArray u, DoubleArray r) {
        return globalFrictionContact_fclib_write_guess(v.mutable_data(), u.mutable_data(),
                                                       r.mutable_data(), fname.c_str());
      },
      py::arg("fname"), py::arg("global_velocity"), py::arg("velocity"), py::arg("reaction"),
      "Write one initial guess (v, u, r) in the FCLIB file of a global problem (1 on "
      "success)");
  m.def(
      "global_fclib_read_solution",
      [](const std::string& fname) -> py::object {
        GlobalFrictionContactProblem* problem =
            globalFrictionContact_fclib_read(fname.c_str());
        if (!problem)
          throw std::runtime_error("cannot read the FCLIB global problem " + fname);
        const py::ssize_t n = problem->M->size0;
        const py::ssize_t m = problem->dimension * problem->numberOfContacts;
        globalFrictionContactProblem_free(problem);
        py::array_t<double> v(n), u(m), r(m);
        if (!globalFrictionContact_fclib_read_solution(fname.c_str(), v.mutable_data(),
                                                       u.mutable_data(), r.mutable_data()))
          return py::none();
        return py::make_tuple(v, u, r);
      },
      py::arg("fname"),
      "Read the solution (v, u, r) stored in the FCLIB file of a global problem, None if "
      "there is none");
#endif

  py::class_<GlobalRollingFrictionContactProblemWrapper, py::smart_holder>(
      m, "GlobalRollingFrictionContactProblem")
      .def(py::init<int, int, py::object, py::object, py::array_t<double>, py::array_t<double>,
                    py::array_t<double>>(),
           py::arg("dimension"), py::arg("number_of_contacts"), py::arg("M"), py::arg("H"),
           py::arg("q"), py::arg("mu"), py::arg("mu_r"))
      .def("M", &GlobalRollingFrictionContactProblemWrapper::M)
      .def("H", &GlobalRollingFrictionContactProblemWrapper::H)
      .def("q", &GlobalRollingFrictionContactProblemWrapper::q)
      .def("mu", &GlobalRollingFrictionContactProblemWrapper::mu)
      .def("mu_r", &GlobalRollingFrictionContactProblemWrapper::mu_r)
      .def_property_readonly("dimension",
                             [](const GlobalRollingFrictionContactProblemWrapper& self) {
                               return self.problem->dimension;
                             })
      .def_property_readonly("numberOfContacts",
                             [](const GlobalRollingFrictionContactProblemWrapper& self) {
                               return self.problem->numberOfContacts;
                             })
      .def("__repr__",
           [](const GlobalRollingFrictionContactProblemWrapper& self) {
             std::stringstream ss;
             ss << "<GlobalFrictionContactProblemWrapper>\n";
             ss << "  dimension: " << self.problem->dimension << "\n";
             ss << "  numberOfContacts: " << self.problem->numberOfContacts << "\n";
             ss << "  M:\n" << py::str(self.M()).cast<std::string>() << "\n";
             ss << "  H:\n" << py::str(self.H()).cast<std::string>() << "\n";
             ss << "  q: " << py::str(self.q()).cast<std::string>() << "\n";
             ss << "  mu: " << py::str(self.mu()).cast<std::string>() << "\n";
             ss << "  mu_r: " << py::str(self.mu_r()).cast<std::string>() << "\n";
             if (self.problem->M->sparse != nullptr) {
               CSparseMatrix* csc = self.problem->M->sparse->csc;
               display_csc_matrix(csc);
             } else {
               ss << "  Dense matrix (matrix0):\n";
               for (int i = 0; i < self.problem->M->size0; ++i) {
                 for (int j = 0; j < self.problem->M->size1; ++j) {
                   ss << self.problem->M->dense[i * self.problem->M->size1 + j] << " ";
                 }
                 ss << "\n";
               }
             }

             return ss.str();
           })
      .def("somefunc", &GlobalRollingFrictionContactProblemWrapper::somefunc);

  // Exposing the FRICTION_SOLVER enum using .value
  py::enum_<FRICTION_SOLVER>(solver_ids, "FRICTION_SOLVER",
                             "Friction solver types for 2D and 3D frictional contact problems")
      // 2D Frictional Contact solvers
      .value("SICONOS_FRICTION_2D_NSGS", FRICTION_SOLVER::SICONOS_FRICTION_2D_NSGS,
             "2D Non-smooth Gauss Seidel")
#if defined(SICONOS_OMP) && defined(SICONOS_PETSC)
      .value("SICONOS_FRICTION_2D_NSGS_GRAPH", FRICTION_SOLVER::SICONOS_FRICTION_2D_NSGS_GRAPH,
             "Parallel FC2D_NSGS using graph coloring")
      .value("SICONOS_FRICTION_2D_NSGS_GRAPH_OPTI",
             FRICTION_SOLVER::SICONOS_FRICTION_2D_NSGS_GRAPH_OPTI,
             "Parallel version of FC2D_NSGS (OpenMP optimized)")
      .value("SICONOS_FRICTION_2D_NSGS_GRAPH_PERMUT",
             FRICTION_SOLVER::SICONOS_FRICTION_2D_NSGS_GRAPH_PERMUT,
             "Parallel version of FC2D_NSGS (OpenMP, with permutation)")
      .value("SICONOS_FRICTION_2D_NSGS_GRAPH_PERMUT_NOCOPY",
             FRICTION_SOLVER::SICONOS_FRICTION_2D_NSGS_GRAPH_PERMUT_NOCOPY,
             "Parallel version of FC2D_NSGS (OpenMP, without copy for each thread)")
      .value("SICONOS_FRICTION_2D_NSGS_GRAPH_PERMUT_FIRSTTOUCH",
             FRICTION_SOLVER::SICONOS_FRICTION_2D_NSGS_GRAPH_PERMUT_FIRSTTOUCH,
             "Parallel version of FC2D_NSGS (OpenMP, copy only what's needed)")
#endif
#if defined(WITH_CUDA) && defined(SICONOS_PETSC)
      .value("SICONOS_FRICTION_2D_NSGS_GRAPH_PERMUT_CUDA",
             FRICTION_SOLVER::SICONOS_FRICTION_2D_NSGS_GRAPH_PERMUT_CUDA,
             "GPU implementation of FC2D_NSGS")
      .value("SICONOS_FRICTION_2D_NSGS_GRAPH_PERMUT_CUDA_BLOCKLEGACY",
             FRICTION_SOLVER::SICONOS_FRICTION_2D_NSGS_GRAPH_PERMUT_CUDA_BLOCKLEGACY,
             "GPU implementation of FC2D_NSGS (uses legacy API for block format)")
#endif
      .value("SICONOS_FRICTION_2D_CPG", FRICTION_SOLVER::SICONOS_FRICTION_2D_CPG,
             "2D CPG solver")
      .value("SICONOS_FRICTION_2D_LEMKE", FRICTION_SOLVER::SICONOS_FRICTION_2D_LEMKE,
             "2D Lemke solver")
      .value("SICONOS_FRICTION_2D_ENUM", FRICTION_SOLVER::SICONOS_FRICTION_2D_ENUM,
             "2D Friction solver enum")

      // 3D frictional contact solvers on local formulation
      .value("SICONOS_FRICTION_3D_NSGS", FRICTION_SOLVER::SICONOS_FRICTION_3D_NSGS,
             "3D Non-smooth Gauss Seidel")
      .value("SICONOS_FRICTION_3D_NSGSV", FRICTION_SOLVER::SICONOS_FRICTION_3D_NSGSV,
             "3D Non-smooth Gauss Seidel-velocity")
      .value("SICONOS_FRICTION_3D_PROX", FRICTION_SOLVER::SICONOS_FRICTION_3D_PROX,
             "3D Proximal solver")
      .value("SICONOS_FRICTION_3D_TFP", FRICTION_SOLVER::SICONOS_FRICTION_3D_TFP,
             "3D Tresca solver")
      .value("SICONOS_FRICTION_3D_NSN_AC", FRICTION_SOLVER::SICONOS_FRICTION_3D_NSN_AC,
             "3D Non-smooth Newton Alart-Curnier")
      .value("SICONOS_FRICTION_3D_DSFP", FRICTION_SOLVER::SICONOS_FRICTION_3D_DSFP,
             "3D De Saxce fixed point")
      .value("SICONOS_FRICTION_3D_VI_FPP", FRICTION_SOLVER::SICONOS_FRICTION_3D_VI_FPP,
             "3D VI formulation, fixed point projection")
      .value("SICONOS_FRICTION_3D_VI_EG", FRICTION_SOLVER::SICONOS_FRICTION_3D_VI_EG,
             "3D VI formulation, Extra-gradient")
      .value("SICONOS_FRICTION_3D_HP", FRICTION_SOLVER::SICONOS_FRICTION_3D_HP,
             "3D Hyperplane projection")
      .value("SICONOS_FRICTION_3D_NCPGlockerFBFixedPoint",
             FRICTION_SOLVER::SICONOS_FRICTION_3D_NCPGlockerFBFixedPoint,
             "3D Fischer Burmeister fixed point")
      .value("SICONOS_FRICTION_3D_FPP", FRICTION_SOLVER::SICONOS_FRICTION_3D_FPP,
             "3D Fixed point projection")
      .value("SICONOS_FRICTION_3D_EG", FRICTION_SOLVER::SICONOS_FRICTION_3D_EG,
             "3D Extra-gradient")
      .value("SICONOS_FRICTION_3D_NSN_FB", FRICTION_SOLVER::SICONOS_FRICTION_3D_NSN_FB,
             "3D Non-smooth Newton Fischer Burmeister")
      .value("SICONOS_FRICTION_3D_GAMS_PATH", FRICTION_SOLVER::SICONOS_FRICTION_3D_GAMS_PATH,
             "3D GAMS/Path (Ferris)")
      .value("SICONOS_FRICTION_3D_GAMS_PATHVI",
             FRICTION_SOLVER::SICONOS_FRICTION_3D_GAMS_PATHVI, "3D GAMS/Path VI formulation")

      // 3D Frictional Contact solvers for one contact (used mainly inside NSGS solvers)
      .value("SICONOS_FRICTION_3D_ONECONTACT_NSN",
             FRICTION_SOLVER::SICONOS_FRICTION_3D_ONECONTACT_NSN,
             "3D One contact Non-smooth Newton Alart-Curnier")
      .value("SICONOS_FRICTION_3D_ONECONTACT_NSN_GP",
             FRICTION_SOLVER::SICONOS_FRICTION_3D_ONECONTACT_NSN_GP,
             "3D One contact Non-smooth Newton Alart-Curnier, damped")
      .value("SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnCone",
             FRICTION_SOLVER::SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnCone,
             "3D One contact Projection on cone")
      .value(
          "SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnConeWithLocalIteration",
          FRICTION_SOLVER::SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnConeWithLocalIteration,
          "3D One contact Projection on cone with local iteration")
      .value(
          "SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnConeWithRegularization",
          FRICTION_SOLVER::SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnConeWithRegularization,
          "3D One contact Projection on cone with regularization")
      .value(
          "SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnConeWithDiagonalization",
          FRICTION_SOLVER::SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnConeWithDiagonalization,
          "3D One contact Projection on cone with diagonalization")
      .value("SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnCone_velocity",
             FRICTION_SOLVER::SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnCone_velocity,
             "3D One contact Projection on cone, velocity")
      .value("SICONOS_FRICTION_3D_ONECONTACT_NSN_GP_HYBRID",
             FRICTION_SOLVER::SICONOS_FRICTION_3D_ONECONTACT_NSN_GP_HYBRID,
             "3D Frictional contact hybrid solver for one contact")
      .value("SICONOS_FRICTION_3D_VI_FPP_Cylinder",
             FRICTION_SOLVER::SICONOS_FRICTION_3D_VI_FPP_Cylinder,
             "3D VI formulation, Fixed Point Projection Cylinder")
      .value("SICONOS_FRICTION_3D_CONVEXQP_PG_CYLINDER",
             FRICTION_SOLVER::SICONOS_FRICTION_3D_CONVEXQP_PG_CYLINDER,
             "3D Convex QP Projection on Cylinder")
      .value("SICONOS_FRICTION_3D_ACLMFP", FRICTION_SOLVER::SICONOS_FRICTION_3D_ACLMFP,
             "Alart-Curnier fixed point, local formulation")
      .value("SICONOS_FRICTION_3D_SOCLCP", FRICTION_SOLVER::SICONOS_FRICTION_3D_SOCLCP,
             "Second-order Cone LCP, local formulation")
      .value("SICONOS_FRICTION_3D_GAMS_LCP_PATH",
             FRICTION_SOLVER::SICONOS_FRICTION_3D_GAMS_LCP_PATH,
             "GAMS/PATH (Ferris) LCP, local formulation")
      .value("SICONOS_FRICTION_3D_GAMS_LCP_PATHVI",
             FRICTION_SOLVER::SICONOS_FRICTION_3D_GAMS_LCP_PATHVI,
             "VI formulation, GAMS/PATH (Ferris) LCP, local formulation")
      .value("SICONOS_FRICTION_3D_NSN_NM", FRICTION_SOLVER::SICONOS_FRICTION_3D_NSN_NM,
             "Non-smooth Newton, natural map, local formulation")
      .value("SICONOS_FRICTION_3D_NSN_AC_NEW", FRICTION_SOLVER::SICONOS_FRICTION_3D_NSN_AC_NEW,
             "NSN AC Test solver")
      .value("SICONOS_FRICTION_3D_PFP", FRICTION_SOLVER::SICONOS_FRICTION_3D_PFP,
             "Panagiotopoulos, fixed point, local formulation")
      .value("SICONOS_FRICTION_3D_ADMM", FRICTION_SOLVER::SICONOS_FRICTION_3D_ADMM,
             "ADMM local formulation")
      .value("SICONOS_FRICTION_3D_APGD", FRICTION_SOLVER::SICONOS_FRICTION_3D_APGD,
             "Accelerated projected gradient descent (APGD), local formulation")

      // Fischer Burmeister/Path, Glocker formulation, one contact solver
      .value("SICONOS_FRICTION_3D_NCPGlockerFBPATH",
             FRICTION_SOLVER::SICONOS_FRICTION_3D_NCPGlockerFBPATH,
             "3D Fischer Burmeister, Glocker formulation")
      .value("SICONOS_FRICTION_3D_NCPGlockerFBNewton",
             FRICTION_SOLVER::SICONOS_FRICTION_3D_NCPGlockerFBNewton,
             "3D Fischer Burmeister, Glocker formulation, Newton")
      .value("SICONOS_FRICTION_3D_ONECONTACT_QUARTIC",
             FRICTION_SOLVER::SICONOS_FRICTION_3D_ONECONTACT_QUARTIC,
             "3D One contact Quartic solver")
      .value("SICONOS_FRICTION_3D_ONECONTACT_QUARTIC_NU",
             FRICTION_SOLVER::SICONOS_FRICTION_3D_ONECONTACT_QUARTIC_NU,
             "3D One contact Quartic solver, NU")
      .value("SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnCylinder",
             FRICTION_SOLVER::SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnCylinder,
             "3D One contact Projection on cylinder")
      .value("SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnCylinderWithLocalIteration",
             FRICTION_SOLVER::
                 SICONOS_FRICTION_3D_ONECONTACT_ProjectionOnCylinderWithLocalIteration,
             "3D One contact Projection on cylinder with local iteration")

      /** 3D Frictional contact local solvers on global formulation */
      .value("SICONOS_GLOBAL_FRICTION_3D_NSGS_WR",
             FRICTION_SOLVER::SICONOS_GLOBAL_FRICTION_3D_NSGS_WR,
             "Global 3D Frictional Contact solver NSGS (wrapped)")
      .value("SICONOS_GLOBAL_FRICTION_3D_NSGSV_WR",
             FRICTION_SOLVER::SICONOS_GLOBAL_FRICTION_3D_NSGSV_WR,
             "Global 3D Frictional Contact solver NSGSV (wrapped)")
      .value("SICONOS_GLOBAL_FRICTION_3D_PROX_WR",
             FRICTION_SOLVER::SICONOS_GLOBAL_FRICTION_3D_PROX_WR,
             "Global 3D Frictional Contact solver PROX (wrapped)")
      .value("SICONOS_GLOBAL_FRICTION_3D_DSFP_WR",
             FRICTION_SOLVER::SICONOS_GLOBAL_FRICTION_3D_DSFP_WR,
             "Global 3D Frictional Contact solver DSFP (wrapped)")
      .value("SICONOS_GLOBAL_FRICTION_3D_TFP_WR",
             FRICTION_SOLVER::SICONOS_GLOBAL_FRICTION_3D_TFP_WR,
             "Global 3D Frictional contact solver TFP (wrapped)")
      .value("SICONOS_GLOBAL_FRICTION_3D_NSGS",
             FRICTION_SOLVER::SICONOS_GLOBAL_FRICTION_3D_NSGS,
             "Global 3D Frictional contact solver NSGS")
      .value("SICONOS_GLOBAL_FRICTION_3D_NSN_AC_WR",
             FRICTION_SOLVER::SICONOS_GLOBAL_FRICTION_3D_NSN_AC_WR,
             "Global 3D Non-smooth Newton Alart-Curnier solver (wrapped)")
      .value("SICONOS_GLOBAL_FRICTION_3D_NSN_AC",
             FRICTION_SOLVER::SICONOS_GLOBAL_FRICTION_3D_NSN_AC,
             "Global 3D Non-smooth Newton Alart-Curnier solver")
      .value("SICONOS_GLOBAL_FRICTION_3D_GAMS_PATH",
             FRICTION_SOLVER::SICONOS_GLOBAL_FRICTION_3D_GAMS_PATH,
             "Global 3D GAMS/Path (Ferris) solver")
      .value("SICONOS_GLOBAL_FRICTION_3D_GAMS_PATHVI",
             FRICTION_SOLVER::SICONOS_GLOBAL_FRICTION_3D_GAMS_PATHVI,
             "Global 3D GAMS/Path VI solver")

      /** VI formulations */
      .value("SICONOS_GLOBAL_FRICTION_3D_VI_FPP",
             FRICTION_SOLVER::SICONOS_GLOBAL_FRICTION_3D_VI_FPP,
             "Global 3D VI formulation, Fixed Point Projection")
      .value("SICONOS_GLOBAL_FRICTION_3D_VI_EG",
             FRICTION_SOLVER::SICONOS_GLOBAL_FRICTION_3D_VI_EG,
             "Global 3D VI formulation, Extra-gradient")
      .value("SICONOS_GLOBAL_FRICTION_3D_ACLMFP",
             FRICTION_SOLVER::SICONOS_GLOBAL_FRICTION_3D_ACLMFP,
             "Global 3D Alart-Curnier fixed point")
      .value("SICONOS_GLOBAL_FRICTION_3D_ADMM",
             FRICTION_SOLVER::SICONOS_GLOBAL_FRICTION_3D_ADMM, "Global 3D ADMM solver")
      .value("SICONOS_GLOBAL_FRICTION_3D_APGD",
             FRICTION_SOLVER::SICONOS_GLOBAL_FRICTION_3D_APGD,
             "APGD without W (velocity update)")
      .value("SICONOS_GLOBAL_FRICTION_3D_APGD_WR",
             FRICTION_SOLVER::SICONOS_GLOBAL_FRICTION_3D_APGD_WR,
             "APGD on the reduced problem W = H^T M^{-1} H")
      .value("SICONOS_GLOBAL_FRICTION_3D_ADMM_WR",
             FRICTION_SOLVER::SICONOS_GLOBAL_FRICTION_3D_ADMM_WR,
             "Global 3D ADMM solver (wrapped)")
      .value("SICONOS_GLOBAL_FRICTION_3D_IPM_FP",
             FRICTION_SOLVER::SICONOS_GLOBAL_FRICTION_3D_IPM_FP,
             "Global 3D interior-point method, fixed point on s = |u_T|")
      .value("SICONOS_GLOBAL_FRICTION_3D_IPM",
             FRICTION_SOLVER::SICONOS_GLOBAL_FRICTION_3D_IPM_FP,
             "Deprecated name of SICONOS_GLOBAL_FRICTION_3D_IPM_FP")
      .value("SICONOS_GLOBAL_FRICTION_3D_IPM_SNM",
             FRICTION_SOLVER::SICONOS_GLOBAL_FRICTION_3D_IPM_SNM,
             "Global 3D Interior-point method SNM solver")
      .value("SICONOS_GLOBAL_FRICTION_3D_IPM_SNM_WR",
             FRICTION_SOLVER::SICONOS_GLOBAL_FRICTION_3D_IPM_SNM_WR,
             "Global 3D Interior-point method SNM solver (wrapped)")
      .value("SICONOS_GLOBAL_FRICTION_3D_IPM_SNM_PROX",
             FRICTION_SOLVER::SICONOS_GLOBAL_FRICTION_3D_IPM_SNM_PROX,
             "Global 3D Interior-point method SNM solver with prox")
      .value("SICONOS_GLOBAL_FRICTION_3D_IPM_ANM",
             FRICTION_SOLVER::SICONOS_GLOBAL_FRICTION_3D_IPM_ANM,
             "Global 3D Interior-point method, continuation of the central path by the "
             "asymptotic numerical method")

      /** Global 2D Frictional Contact solvers */
      .value("SICONOS_GLOBAL_FRICTION_2D_NSN_AC",
             FRICTION_SOLVER::SICONOS_GLOBAL_FRICTION_2D_NSN_AC,
             "Global 2D Non-smooth Newton Alart-Curnier solver")
      .value("SICONOS_GLOBAL_FRICTION_2D_VI_FPP",
             FRICTION_SOLVER::SICONOS_GLOBAL_FRICTION_2D_VI_FPP,
             "Global 2D VI formulation, Fixed Point Projection")
      .value("SICONOS_GLOBAL_FRICTION_2D_VI_EG",
             FRICTION_SOLVER::SICONOS_GLOBAL_FRICTION_2D_VI_EG,
             "Global 2D VI formulation, Extra-gradient")
      .value("SICONOS_GLOBAL_FRICTION_2D_NSGS_WR",
             FRICTION_SOLVER::SICONOS_GLOBAL_FRICTION_2D_NSGS_WR,
             "Global 2D Non-smooth Gauss-Seidel solver with reduction")
      .export_values();

  // Rolling Friction solver enum (separate from FRICTION_SOLVER)
  py::enum_<ROLLING_FRICTION_SOLVER>(solver_ids, "ROLLING_FRICTION_SOLVER_enum",
                                     "Rolling friction solver IDs")
      // Rolling Friction solvers (3D and 2D)
      .value("SICONOS_ROLLING_FRICTION_3D_NSGS",
             ROLLING_FRICTION_SOLVER::SICONOS_ROLLING_FRICTION_3D_NSGS,
             "3D Non-smooth Gauss Seidel, local formulation")
      .value("SICONOS_ROLLING_FRICTION_3D_ADMM",
             ROLLING_FRICTION_SOLVER::SICONOS_ROLLING_FRICTION_3D_ADMM,
             "3D Rolling friction ADMM solver")
      .value("SICONOS_ROLLING_FRICTION_3D_ONECONTACT_ProjectionOnConeWithLocalIteration",
             ROLLING_FRICTION_SOLVER::
                 SICONOS_ROLLING_FRICTION_3D_ONECONTACT_ProjectionOnConeWithLocalIteration,
             "3D Rolling friction one contact Projection on Cone with local iteration")

      // Rolling friction solvers for 2D problems
      .value("SICONOS_ROLLING_FRICTION_2D_NSGS",
             ROLLING_FRICTION_SOLVER::SICONOS_ROLLING_FRICTION_2D_NSGS,
             "2D Non-smooth Gauss Seidel, local formulation")
      .value("SICONOS_ROLLING_FRICTION_2D_ONECONTACT_ProjectionOnCone",
             ROLLING_FRICTION_SOLVER::SICONOS_ROLLING_FRICTION_2D_ONECONTACT_ProjectionOnCone,
             "2D Rolling friction one contact Projection on Cone")
      .value("SICONOS_ROLLING_FRICTION_2D_ONECONTACT_ProjectionOnConeWithLocalIteration",
             ROLLING_FRICTION_SOLVER::
                 SICONOS_ROLLING_FRICTION_2D_ONECONTACT_ProjectionOnConeWithLocalIteration,
             "2D Rolling friction one contact Projection on Cone with local iteration")
      .value("SICONOS_ROLLING_FRICTION_2D_ONECONTACT_ENUM",
             ROLLING_FRICTION_SOLVER::SICONOS_ROLLING_FRICTION_2D_ONECONTACT_ENUM,
             "2D Rolling friction one contact enumeration of the cases (exact)")

      // Global Rolling Friction solvers for 3D problems
      .value("SICONOS_GLOBAL_ROLLING_FRICTION_3D_NSGS_WR",
             ROLLING_FRICTION_SOLVER::SICONOS_GLOBAL_ROLLING_FRICTION_3D_NSGS_WR,
             "Global 3D Rolling friction solver NSGS (wrapped)")
      .value("SICONOS_GLOBAL_ROLLING_FRICTION_3D_IPM",
             ROLLING_FRICTION_SOLVER::SICONOS_GLOBAL_ROLLING_FRICTION_3D_IPM,
             "Global 3D Rolling friction solver IPM")
      .export_values();

  // Rolling Friction solver enum (separate from FRICTION_SOLVER)
  py::enum_<COHESIVE_FRICTION_SOLVER>(solver_ids, "COHESIVE_FRICTION_SOLVER_enum",
                                      "Cohesive friction solver IDs")
      // Rolling Friction solvers (3D and 2D)
      .value("SICONOS_COHESIVE_FRICTION_3D_NSGS",
             COHESIVE_FRICTION_SOLVER::SICONOS_COHESIVE_FRICTION_3D_NSGS,
             "3D Non-smooth Gauss Seidel, local formulation")
      .value("SICONOS_COHESIVE_FRICTION_3D_PROJECTION",
             COHESIVE_FRICTION_SOLVER::SICONOS_COHESIVE_FRICTION_3D_PROJECTION,
             "3D local projection solver")
      .export_values();

  py::enum_<SICONOS_FRICTION_3D_IPARAM>(params, "SICONOS_FRICTION_3D_IPARAM_enum")
      .value("SICONOS_FRICTION_3D_IPARAM_INTERNAL_ERROR_STRATEGY",
             SICONOS_FRICTION_3D_IPARAM_INTERNAL_ERROR_STRATEGY)
      .value("SICONOS_FRICTION_3D_IPARAM_RESCALING", SICONOS_FRICTION_3D_IPARAM_RESCALING)
      .value("SICONOS_FRICTION_3D_IPARAM_RESCALING_CONE",
             SICONOS_FRICTION_3D_IPARAM_RESCALING_CONE)
      .value("SICONOS_FRICTION_3D_CURRENT_CONTACT_NUMBER",
             SICONOS_FRICTION_3D_CURRENT_CONTACT_NUMBER)
      .value("SICONOS_FRICTION_3D_NUMBER_OF_CONTACTS", SICONOS_FRICTION_3D_NUMBER_OF_CONTACTS)
      .value("SICONOS_FRICTION_3D_SCALING_NORM", SICONOS_FRICTION_3D_SCALING_NORM)
      .value("SICONOS_FRICTION_3D_SCALING_SCOPE", SICONOS_FRICTION_3D_SCALING_SCOPE)
      .value("SICONOS_FRICTION_3D_SCALING_REDUCTION", SICONOS_FRICTION_3D_SCALING_REDUCTION)
      .value("SICONOS_FRICTION_3D_IPARAM_SPARSE_STORAGE",
             SICONOS_FRICTION_3D_IPARAM_SPARSE_STORAGE)
      .export_values();

  py::enum_<SICONOS_FRICTION_3D_STORAGE>(params, "SICONOS_FRICTION_3D_STORAGE_enum")
      .value("SICONOS_FRICTION_3D_KEEP_STORAGE", SICONOS_FRICTION_3D_KEEP_STORAGE)
      .value("SICONOS_FRICTION_3D_FORCED_SPARSE_STORAGE",
             SICONOS_FRICTION_3D_FORCED_SPARSE_STORAGE)
      .export_values();

  py::enum_<SICONOS_FRICTION_2D_IPARAM>(params, "SICONOS_FRICTION_2D_IPARAM_enum")
      .value("SICONOS_FRICTION_2D_SCALING_NORM", SICONOS_FRICTION_2D_SCALING_NORM)
      .value("SICONOS_FRICTION_2D_SCALING_SCOPE", SICONOS_FRICTION_2D_SCALING_SCOPE)
      .value("SICONOS_FRICTION_2D_SCALING_REDUCTION", SICONOS_FRICTION_2D_SCALING_REDUCTION)
      .export_values();

  py::enum_<SICONOS_NSGS_INTERNAL_ERROR_STRATEGY>(params,
                                                  "SICONOS_NSGS_INTERNAL_ERROR_STRATEGY_enum")
      .value("SICONOS_NSGS_INTERNAL_ERROR_STRATEGY_ADAPTIVE",
             SICONOS_NSGS_INTERNAL_ERROR_STRATEGY_ADAPTIVE)
      .value("SICONOS_NSGS_INTERNAL_ERROR_STRATEGY_GIVEN_VALUE",
             SICONOS_NSGS_INTERNAL_ERROR_STRATEGY_GIVEN_VALUE)
      .value("SICONOS_NSGS_INTERNAL_ERROR_STRATEGY_ADAPTIVE_N_CONTACT",
             SICONOS_NSGS_INTERNAL_ERROR_STRATEGY_ADAPTIVE_N_CONTACT)
      .value("SICONOS_NSGS_INTERNAL_ERROR_STRATEGY_TOL_SQRT_N_CONTACT",
             SICONOS_NSGS_INTERNAL_ERROR_STRATEGY_TOL_SQRT_N_CONTACT)
      .export_values();

  py::enum_<SICONOS_FRICTION_3D_RESCALING>(params, "SICONOS_FRICTION_3D_RESCALING_enum")
      .value("SICONOS_FRICTION_3D_RESCALING_NO", SICONOS_FRICTION_3D_RESCALING_NO)
      .value("SICONOS_FRICTION_3D_RESCALING_SCALAR", SICONOS_FRICTION_3D_RESCALING_SCALAR)
      .value("SICONOS_FRICTION_3D_RESCALING_BALANCING_M",
             SICONOS_FRICTION_3D_RESCALING_BALANCING_M)
      .value("SICONOS_FRICTION_3D_RESCALING_BALANCING_MH",
             SICONOS_FRICTION_3D_RESCALING_BALANCING_MH)
      .value("SICONOS_FRICTION_3D_RESCALING_BALANCING_MHHT",
             SICONOS_FRICTION_3D_RESCALING_BALANCING_MHHT)
      .export_values();

  py::enum_<SICONOS_FRICTION_3D_RESCALING_CONE>(params,
                                                "SICONOS_FRICTION_3D_RESCALING_CONE_enum")
      .value("SICONOS_FRICTION_3D_RESCALING_CONE_NO", SICONOS_FRICTION_3D_RESCALING_CONE_NO)
      .value("SICONOS_FRICTION_3D_RESCALING_CONE_YES", SICONOS_FRICTION_3D_RESCALING_CONE_YES)
      .export_values();

  py::enum_<SICONOS_NSGS_IPARAM>(params, "SICONOS_NSGS_IPARAM_enum")
      .value("SICONOS_NSGS_RELAXATION", SICONOS_NSGS_RELAXATION)
      .value("SICONOS_NSGS_SHUFFLE", SICONOS_NSGS_SHUFFLE)
      .value("SICONOS_NSGS_SHUFFLE_SEED", SICONOS_NSGS_SHUFFLE_SEED)
      .value("SICONOS_NSGS_FREEZING_CONTACT", SICONOS_NSGS_FREEZING_CONTACT)
      .value("SICONOS_NSGS_FILTER_LOCAL_SOLUTION", SICONOS_NSGS_FILTER_LOCAL_SOLUTION)
      .value("SICONOS_NSGS_ERROR_EVALUATION_TYPE", SICONOS_NSGS_ERROR_EVALUATION_TYPE)
      .value("SICONOS_NSGS_ERROR_EVALUATION_FREQUENCY",
             SICONOS_NSGS_ERROR_EVALUATION_FREQUENCY)
      .export_values();

  py::enum_<SICONOS_NSGS_DPARAM>(params, "SICONOS_NSGS_DPARAM_enum")
      .value("SICONOS_NSGS_RELAXATION_VALUE", SICONOS_NSGS_RELAXATION_VALUE)
      .value("SICONOS_NSGS_INTERNAL_ERROR_RATIO", SICONOS_NSGS_INTERNAL_ERROR_RATIO)
      .export_values();

  py::enum_<enum SICONOS_NSGS_LOCALSOLVER_USE_TRIVIAL_SOLUTION>(
      params, "SICONOS_NSGS_LOCALSOLVER_USE_TRIVIAL_SOLUTION_enum")
      .value("SICONOS_NSGS_LOCALSOLVER_USE_TRIVIAL_SOLUTION_FALSE",
             SICONOS_NSGS_LOCALSOLVER_USE_TRIVIAL_SOLUTION_FALSE)
      .value("SICONOS_NSGS_LOCALSOLVER_USE_TRIVIAL_SOLUTION_TRUE",
             SICONOS_NSGS_LOCALSOLVER_USE_TRIVIAL_SOLUTION_TRUE)
      .export_values();

  py::enum_<SICONOS_NSGS_ERROR_EVALUATION>(params, "SICONOS_NSGS_ERROR_EVALUATION_enum")
      .value("SICONOS_NSGS_ERROR_EVALUATION_FULL", SICONOS_NSGS_ERROR_EVALUATION_FULL)
      .value("SICONOS_NSGS_ERROR_EVALUATION_LIGHT", SICONOS_NSGS_ERROR_EVALUATION_LIGHT)
      .value("SICONOS_NSGS_ERROR_EVALUATION_LIGHT_WITH_FULL_FINAL",
             SICONOS_NSGS_ERROR_EVALUATION_LIGHT_WITH_FULL_FINAL)
      .value("SICONOS_NSGS_ERROR_EVALUATION_ADAPTIVE", SICONOS_NSGS_ERROR_EVALUATION_ADAPTIVE)
      .export_values();

  py::enum_<enum SICONOS_NSGS_SHUFFLE>(params, "SICONOS_NSGS_SHUFFLE_enum")
      .value("SICONOS_NSGS_SHUFFLE_FALSE", SICONOS_NSGS_SHUFFLE_FALSE)
      .value("SICONOS_NSGS_SHUFFLE_TRUE", SICONOS_NSGS_SHUFFLE_TRUE)
      .value("SICONOS_NSGS_SHUFFLE_EACH_LOOP", SICONOS_NSGS_SHUFFLE_EACH_LOOP)
      .export_values();

  py::enum_<enum SICONOS_NSGS_RELAXATION>(params, "SICONOS_NSGS_RELAXATION_enum")
      .value("SICONOS_NSGS_RELAXATION_FALSE", SICONOS_NSGS_RELAXATION_FALSE)
      .value("SICONOS_NSGS_RELAXATION_TRUE", SICONOS_NSGS_RELAXATION_TRUE)
      .export_values();

  py::enum_<enum SICONOS_NSGS_FILTER_LOCAL_SOLUTION>(params,
                                                     "SICONOS_NSGS_FILTER_LOCAL_SOLUTION_enum")
      .value("SICONOS_NSGS_FILTER_LOCAL_SOLUTION_FALSE",
             SICONOS_NSGS_FILTER_LOCAL_SOLUTION_FALSE)
      .value("SICONOS_NSGS_FILTER_LOCAL_SOLUTION_TRUE",
             SICONOS_NSGS_FILTER_LOCAL_SOLUTION_TRUE)
      .export_values();

  py::enum_<SICONOS_FRICTION_3D_NSN_IPARAM>(params, "SICONOS_FRICTION_3D_NSN_IPARAM_enum")
      .value("SICONOS_FRICTION_3D_NSN_RHO_STRATEGY", SICONOS_FRICTION_3D_NSN_RHO_STRATEGY)
      .value("SICONOS_FRICTION_3D_NSN_FORMULATION", SICONOS_FRICTION_3D_NSN_FORMULATION)
      .value("SICONOS_FRICTION_3D_NSN_LINESEARCH", SICONOS_FRICTION_3D_NSN_LINESEARCH)
      .value("SICONOS_FRICTION_3D_NSN_LINESEARCH_MAX_ITER",
             SICONOS_FRICTION_3D_NSN_LINESEARCH_MAX_ITER)
      .value("SICONOS_FRICTION_3D_NSN_LINEAR_SOLVER", SICONOS_FRICTION_3D_NSN_LINEAR_SOLVER)
      .value("SICONOS_FRICTION_3D_NSN_HYBRID_STRATEGY",
             SICONOS_FRICTION_3D_NSN_HYBRID_STRATEGY)
      .value("SICONOS_FRICTION_3D_NSN_HYBRID_MAX_LOOP",
             SICONOS_FRICTION_3D_NSN_HYBRID_MAX_LOOP)
      .value("SICONOS_FRICTION_3D_NSN_HYBRID_MAX_ITER",
             SICONOS_FRICTION_3D_NSN_HYBRID_MAX_ITER)
      .value("SICONOS_FRICTION_3D_NSN_MEMORY_ALLOCATED",
             SICONOS_FRICTION_3D_NSN_MEMORY_ALLOCATED)
      .value("SICONOS_FRICTION_3D_NSN_MPI_COM", SICONOS_FRICTION_3D_NSN_MPI_COM)
      .value("SICONOS_FRICTION_3D_NSN_NEWTON_FACTORIZATION",
             SICONOS_FRICTION_3D_NSN_NEWTON_FACTORIZATION)
      .value("SICONOS_FRICTION_3D_NSN_WARM_START_STRATEGY",
             SICONOS_FRICTION_3D_NSN_WARM_START_STRATEGY)
      .value("SICONOS_FRICTION_3D_NSN_WARM_START_MAX_ITER",
             SICONOS_FRICTION_3D_NSN_WARM_START_MAX_ITER)
      .value("SICONOS_FRICTION_3D_NSN_REGULARIZATION", SICONOS_FRICTION_3D_NSN_REGULARIZATION)
      .value("SICONOS_FRICTION_3D_NSN_LM_FALLBACK", SICONOS_FRICTION_3D_NSN_LM_FALLBACK)
      .value("SICONOS_FRICTION_3D_NSN_PROXIMAL_POINT_RESCUE",
             SICONOS_FRICTION_3D_NSN_PROXIMAL_POINT_RESCUE)
      .export_values();

  py::enum_<enum SICONOS_FRICTION_3D_NSN_NEWTON_FACTORIZATION>(
      params, "SICONOS_FRICTION_3D_NSN_NEWTON_FACTORIZATION_enum")
      .value("SICONOS_FRICTION_3D_NSN_NEWTON_FACTORIZATION_NEW",
             SICONOS_FRICTION_3D_NSN_NEWTON_FACTORIZATION_NEW)
      .value("SICONOS_FRICTION_3D_NSN_NEWTON_FACTORIZATION_KLU_REFACTORIZE",
             SICONOS_FRICTION_3D_NSN_NEWTON_FACTORIZATION_KLU_REFACTORIZE)
      .export_values();

  py::enum_<SICONOS_FC3D_NSN_LINEAR_SOLVER>(params, "SICONOS_FC3D_NSN_LINEAR_SOLVER_enum")
      .value("SICONOS_FRICTION_3D_NSN_USE_CSLUSOL", SICONOS_FRICTION_3D_NSN_USE_CSLUSOL)
      .value("SICONOS_FRICTION_3D_NSN_USE_MUMPS", SICONOS_FRICTION_3D_NSN_USE_MUMPS)
      .export_values();

  py::enum_<SICONOS_FRICTION_3D_NSN_DPARAM>(params, "SICONOS_FRICTION_3D_NSN_DPARAM_enum")
      .value("SICONOS_FRICTION_3D_NSN_RHO", SICONOS_FRICTION_3D_NSN_RHO)
      .value("SICONOS_FRICTION_3D_NSN_REGUL", SICONOS_FRICTION_3D_NSN_REGUL)
      .value("SICONOS_FRICTION_3D_NSN_TAU", SICONOS_FRICTION_3D_NSN_TAU)
      .value("SICONOS_FRICTION_3D_SCALING_ALPHA", SICONOS_FRICTION_3D_SCALING_ALPHA)
      .export_values();

  py::enum_<enum SICONOS_FRICTION_3D_NSN_RHO_STRATEGY>(
      params, "SICONOS_FRICTION_3D_NSN_RHO_STRATEGY_enum")
      .value("SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_CONSTANT",
             SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_CONSTANT)
      .value("SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_SPECTRAL_NORM",
             SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_SPECTRAL_NORM)
      .value("SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_SPLIT_SPECTRAL_NORM_COND",
             SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_SPLIT_SPECTRAL_NORM_COND)
      .value("SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_SPLIT_SPECTRAL_NORM",
             SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_SPLIT_SPECTRAL_NORM)
      .value("SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_ADAPTIVE",
             SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_ADAPTIVE)
      .value("SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_USER_PROVIDED",
             SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_USER_PROVIDED,
             "Use the rho vector supplied by the user (pointed to by solverData)")
      .export_values();

  py::enum_<enum SICONOS_FRICTION_3D_NSN_WARM_START>(params,
                                                     "SICONOS_FRICTION_3D_NSN_WARM_START_enum")
      .value("SICONOS_FRICTION_3D_NSN_WARM_START_NO", SICONOS_FRICTION_3D_NSN_WARM_START_NO)
      .value("SICONOS_FRICTION_3D_NSN_WARM_START_YES", SICONOS_FRICTION_3D_NSN_WARM_START_YES)
      .value("SICONOS_FRICTION_3D_NSN_WARM_START_AUTO",
             SICONOS_FRICTION_3D_NSN_WARM_START_AUTO)
      .value("SICONOS_FRICTION_3D_NSN_WARM_START_RHO_FROM_DIAGONAL",
             SICONOS_FRICTION_3D_NSN_WARM_START_RHO_FROM_DIAGONAL)
      .export_values();

  py::enum_<enum SICONOS_FRICTION_3D_NSN_REGULARIZATION>(
      params, "SICONOS_FRICTION_3D_NSN_REGULARIZATION_enum")
      .value("SICONOS_FRICTION_3D_NSN_REGULARIZATION_NO",
             SICONOS_FRICTION_3D_NSN_REGULARIZATION_NO)
      .value("SICONOS_FRICTION_3D_NSN_REGULARIZATION_YES",
             SICONOS_FRICTION_3D_NSN_REGULARIZATION_YES)
      .value("SICONOS_FRICTION_3D_NSN_REGULARIZATION_ZERO_DIAGONAL",
             SICONOS_FRICTION_3D_NSN_REGULARIZATION_ZERO_DIAGONAL)
      .value("SICONOS_FRICTION_3D_NSN_REGULARIZATION_PROXIMAL",
             SICONOS_FRICTION_3D_NSN_REGULARIZATION_PROXIMAL)
      .export_values();

  py::enum_<enum SICONOS_FRICTION_3D_SCALING>(params, "SICONOS_FRICTION_3D_SCALING_enum")
      .value("SICONOS_FRICTION_3D_SCALING_NO", SICONOS_FRICTION_3D_SCALING_NO)
      .value("SICONOS_FRICTION_3D_SCALING_EUCLIDEAN", SICONOS_FRICTION_3D_SCALING_EUCLIDEAN)
      .value("SICONOS_FRICTION_3D_SCALING_CONE", SICONOS_FRICTION_3D_SCALING_CONE)
      .value("SICONOS_FRICTION_3D_SCALING_CONE_MU", SICONOS_FRICTION_3D_SCALING_CONE_MU)
      .value("SICONOS_FRICTION_3D_SCALING_CONE_WEIGHTED",
             SICONOS_FRICTION_3D_SCALING_CONE_WEIGHTED)
      .export_values();

  py::enum_<enum SICONOS_FRICTION_3D_SCALING_SCOPE>(params,
                                                    "SICONOS_FRICTION_3D_SCALING_SCOPE_enum")
      .value("SICONOS_FRICTION_3D_SCALING_SCOPE_PER_CONE",
             SICONOS_FRICTION_3D_SCALING_SCOPE_PER_CONE)
      .value("SICONOS_FRICTION_3D_SCALING_SCOPE_PER_VECTOR",
             SICONOS_FRICTION_3D_SCALING_SCOPE_PER_VECTOR)
      .export_values();

  py::enum_<enum SICONOS_FRICTION_3D_SCALING_REDUCTION>(
      params, "SICONOS_FRICTION_3D_SCALING_REDUCTION_enum")
      .value("SICONOS_FRICTION_3D_SCALING_REDUCTION_MAX",
             SICONOS_FRICTION_3D_SCALING_REDUCTION_MAX)
      .value("SICONOS_FRICTION_3D_SCALING_REDUCTION_MEAN",
             SICONOS_FRICTION_3D_SCALING_REDUCTION_MEAN)
      .value("SICONOS_FRICTION_3D_SCALING_REDUCTION_MIXED",
             SICONOS_FRICTION_3D_SCALING_REDUCTION_MIXED)
      .export_values();

  py::enum_<enum SICONOS_FRICTION_2D_SCALING>(params, "SICONOS_FRICTION_2D_SCALING_enum")
      .value("SICONOS_FRICTION_2D_SCALING_NO", SICONOS_FRICTION_2D_SCALING_NO)
      .value("SICONOS_FRICTION_2D_SCALING_EUCLIDEAN", SICONOS_FRICTION_2D_SCALING_EUCLIDEAN)
      .value("SICONOS_FRICTION_2D_SCALING_CONE", SICONOS_FRICTION_2D_SCALING_CONE)
      .value("SICONOS_FRICTION_2D_SCALING_CONE_MU", SICONOS_FRICTION_2D_SCALING_CONE_MU)
      .value("SICONOS_FRICTION_2D_SCALING_CONE_WEIGHTED",
             SICONOS_FRICTION_2D_SCALING_CONE_WEIGHTED)
      .export_values();

  py::enum_<enum SICONOS_FRICTION_2D_SCALING_SCOPE>(params,
                                                    "SICONOS_FRICTION_2D_SCALING_SCOPE_enum")
      .value("SICONOS_FRICTION_2D_SCALING_SCOPE_PER_CONE",
             SICONOS_FRICTION_2D_SCALING_SCOPE_PER_CONE)
      .value("SICONOS_FRICTION_2D_SCALING_SCOPE_PER_VECTOR",
             SICONOS_FRICTION_2D_SCALING_SCOPE_PER_VECTOR)
      .export_values();

  py::enum_<enum SICONOS_FRICTION_2D_SCALING_REDUCTION>(
      params, "SICONOS_FRICTION_2D_SCALING_REDUCTION_enum")
      .value("SICONOS_FRICTION_2D_SCALING_REDUCTION_MAX",
             SICONOS_FRICTION_2D_SCALING_REDUCTION_MAX)
      .value("SICONOS_FRICTION_2D_SCALING_REDUCTION_MEAN",
             SICONOS_FRICTION_2D_SCALING_REDUCTION_MEAN)
      .value("SICONOS_FRICTION_2D_SCALING_REDUCTION_MIXED",
             SICONOS_FRICTION_2D_SCALING_REDUCTION_MIXED)
      .export_values();

  py::enum_<enum SICONOS_FRICTION_3D_NSN_FORMULATION>(
      params, "SICONOS_FRICTION_3D_NSN_FORMULATION_enum")
      .value("SICONOS_FRICTION_3D_NSN_FORMULATION_ALARTCURNIER_STD",
             SICONOS_FRICTION_3D_NSN_FORMULATION_ALARTCURNIER_STD)
      .value("SICONOS_FRICTION_3D_NSN_FORMULATION_JEANMOREAU_STD",
             SICONOS_FRICTION_3D_NSN_FORMULATION_JEANMOREAU_STD)
      .value("SICONOS_FRICTION_3D_NSN_FORMULATION_ALARTCURNIER_GENERATED",
             SICONOS_FRICTION_3D_NSN_FORMULATION_ALARTCURNIER_GENERATED)
      .value("SICONOS_FRICTION_3D_NSN_FORMULATION_JEANMOREAU_GENERATED",
             SICONOS_FRICTION_3D_NSN_FORMULATION_JEANMOREAU_GENERATED)
      .value("SICONOS_FRICTION_3D_NSN_FORMULATION_NULL",
             SICONOS_FRICTION_3D_NSN_FORMULATION_NULL)
      .export_values();

  py::enum_<enum SICONOS_FRICTION_3D_NSN_LINESEARCH>(params,
                                                     "SICONOS_FRICTION_3D_NSN_LINESEARCH_enum")
      .value("SICONOS_FRICTION_3D_NSN_LINESEARCH_GOLDSTEINPRICE",
             SICONOS_FRICTION_3D_NSN_LINESEARCH_GOLDSTEINPRICE)
      .value("SICONOS_FRICTION_3D_NSN_LINESEARCH_ARMIJO",
             SICONOS_FRICTION_3D_NSN_LINESEARCH_ARMIJO)
      .value("SICONOS_FRICTION_3D_NSN_LINESEARCH_NO", SICONOS_FRICTION_3D_NSN_LINESEARCH_NO)
      .export_values();

  py::enum_<SICONOS_FRICTION_3D_NSN_HYBRID>(params, "SICONOS_FRICTION_3D_NSN_HYBRID_enum")
      .value("SICONOS_FRICTION_3D_NSN_HYBRID_STRATEGY_NO",
             SICONOS_FRICTION_3D_NSN_HYBRID_STRATEGY_NO)
      .value("SICONOS_FRICTION_3D_NSN_HYBRID_STRATEGY_PLI_NSN_LOOP",
             SICONOS_FRICTION_3D_NSN_HYBRID_STRATEGY_PLI_NSN_LOOP)
      .value("SICONOS_FRICTION_3D_NSN_HYBRID_STRATEGY_NSN_AND_PLI_NSN_LOOP",
             SICONOS_FRICTION_3D_NSN_HYBRID_STRATEGY_NSN_AND_PLI_NSN_LOOP)
      .value("SICONOS_FRICTION_3D_NSN_HYBRID_STRATEGY_VI_EG_NSN",
             SICONOS_FRICTION_3D_NSN_HYBRID_STRATEGY_VI_EG_NSN)
      .export_values();

  py::enum_<SICONOS_FRICTION_2D_NSN_IPARAM>(params, "SICONOS_FRICTION_2D_NSN_IPARAM_enum")
      .value("SICONOS_FRICTION_2D_NSN_NEWTON_FACTORIZATION",
             SICONOS_FRICTION_2D_NSN_NEWTON_FACTORIZATION)
      .value("SICONOS_FRICTION_2D_NSN_WARM_START_STRATEGY",
             SICONOS_FRICTION_2D_NSN_WARM_START_STRATEGY)
      .value("SICONOS_FRICTION_2D_NSN_WARM_START_MAX_ITER",
             SICONOS_FRICTION_2D_NSN_WARM_START_MAX_ITER)
      .value("SICONOS_FRICTION_2D_NSN_REGULARIZATION", SICONOS_FRICTION_2D_NSN_REGULARIZATION)
      .value("SICONOS_FRICTION_2D_NSN_FORMULATION", SICONOS_FRICTION_2D_NSN_FORMULATION)
      .export_values();

  py::enum_<enum SICONOS_FRICTION_2D_NSN_WARM_START>(params,
                                                     "SICONOS_FRICTION_2D_NSN_WARM_START_enum")
      .value("SICONOS_FRICTION_2D_NSN_WARM_START_NO", SICONOS_FRICTION_2D_NSN_WARM_START_NO)
      .value("SICONOS_FRICTION_2D_NSN_WARM_START_YES", SICONOS_FRICTION_2D_NSN_WARM_START_YES)
      .value("SICONOS_FRICTION_2D_NSN_WARM_START_AUTO",
             SICONOS_FRICTION_2D_NSN_WARM_START_AUTO)
      .value("SICONOS_FRICTION_2D_NSN_WARM_START_RHO_FROM_DIAGONAL",
             SICONOS_FRICTION_2D_NSN_WARM_START_RHO_FROM_DIAGONAL)
      .export_values();

  py::enum_<enum SICONOS_FRICTION_2D_NSN_FORMULATION>(
      params, "SICONOS_FRICTION_2D_NSN_FORMULATION_enum")
      .value("SICONOS_FRICTION_2D_NSN_FORMULATION_ALART_CURNIER",
             SICONOS_FRICTION_2D_NSN_FORMULATION_ALART_CURNIER)
      .value("SICONOS_FRICTION_2D_NSN_FORMULATION_JEAN_MOREAU",
             SICONOS_FRICTION_2D_NSN_FORMULATION_JEAN_MOREAU)
      .export_values();

  py::enum_<enum SICONOS_FRICTION_2D_NSN_REGULARIZATION>(
      params, "SICONOS_FRICTION_2D_NSN_REGULARIZATION_enum")
      .value("SICONOS_FRICTION_2D_NSN_REGULARIZATION_NO",
             SICONOS_FRICTION_2D_NSN_REGULARIZATION_NO)
      .value("SICONOS_FRICTION_2D_NSN_REGULARIZATION_YES",
             SICONOS_FRICTION_2D_NSN_REGULARIZATION_YES)
      .value("SICONOS_FRICTION_2D_NSN_REGULARIZATION_ZERO_DIAGONAL",
             SICONOS_FRICTION_2D_NSN_REGULARIZATION_ZERO_DIAGONAL)
      .export_values();

  py::enum_<SICONOS_FRICTION_2D_NSN_DPARAM>(params, "SICONOS_FRICTION_2D_NSN_DPARAM_enum")
      .value("SICONOS_FRICTION_2D_NSN_REGUL", SICONOS_FRICTION_2D_NSN_REGUL)
      .value("SICONOS_FRICTION_2D_SCALING_ALPHA", SICONOS_FRICTION_2D_SCALING_ALPHA)
      .export_values();

  py::enum_<SICONOS_FRICTION_3D_PROXIMAL_IPARAM>(params,
                                                 "SICONOS_FRICTION_3D_PROXIMAL_IPARAM_enum")
      .value("SICONOS_FRICTION_3D_FP_ERROR_STRATEGY", SICONOS_FRICTION_3D_FP_ERROR_STRATEGY)
      .value("SICONOS_FRICTION_3D_PROXIMAL_IPARAM_CUMULATIVE_ITER_DONE",
             SICONOS_FRICTION_3D_PROXIMAL_IPARAM_CUMULATIVE_ITER_DONE)
      .value("SICONOS_FRICTION_3D_PROXIMAL_IPARAM_RELAXATION",
             SICONOS_FRICTION_3D_PROXIMAL_IPARAM_RELAXATION)
      .value("SICONOS_FRICTION_3D_PROXIMAL_IPARAM_STRATEGY",
             SICONOS_FRICTION_3D_PROXIMAL_IPARAM_STRATEGY)
      .export_values();

  py::enum_<SICONOS_FRICTION_3D_PROXIMAL_DPARAM>(params,
                                                 "SICONOS_FRICTION_3D_PROXIMAL_DPARAM_enum")
      .value("SICONOS_FRICTION_3D_PROXIMAL_DPARAM_ALPHA",
             SICONOS_FRICTION_3D_PROXIMAL_DPARAM_ALPHA)
      .value("SICONOS_FRICTION_3D_PROXIMAL_DPARAM_SIGMA",
             SICONOS_FRICTION_3D_PROXIMAL_DPARAM_SIGMA)
      .value("SICONOS_FRICTION_3D_PROXIMAL_DPARAM_NU", SICONOS_FRICTION_3D_PROXIMAL_DPARAM_NU)
      .value("SICONOS_FRICTION_3D_PROXIMAL_DPARAM_RELAXATION",
             SICONOS_FRICTION_3D_PROXIMAL_DPARAM_RELAXATION)
      .export_values();

  py::enum_<SICONOS_FRICTION_3D_PROXIMAL>(params, "SICONOS_FRICTION_3D_PROXIMAL_enum")
      .value("SICONOS_FRICTION_3D_PROXIMAL_PROX", SICONOS_FRICTION_3D_PROXIMAL_PROX)
      .value("SICONOS_FRICTION_3D_PROXIMAL_REGULARIZATION",
             SICONOS_FRICTION_3D_PROXIMAL_REGULARIZATION)
      .export_values();

  py::enum_<SICONOS_FRICTION_3D_NSGS_ACCELERATION_IPARAM>(
      params, "SICONOS_FRICTION_3D_NSGS_ACCELERATION_IPARAM_enum")
      .value("SICONOS_FRICTION_3D_NSGS_IPARAM_ACCELERATION",
             SICONOS_FRICTION_3D_NSGS_IPARAM_ACCELERATION)
      .value("SICONOS_FRICTION_3D_NSGS_IPARAM_ANDERSON_MEMORY",
             SICONOS_FRICTION_3D_NSGS_IPARAM_ANDERSON_MEMORY)
      .value("SICONOS_FRICTION_3D_NSGS_IPARAM_ACCELERATION_COUNT",
             SICONOS_FRICTION_3D_NSGS_IPARAM_ACCELERATION_COUNT)
      .value("SICONOS_FRICTION_3D_NSGS_IPARAM_ACCELERATION_WINDOW",
             SICONOS_FRICTION_3D_NSGS_IPARAM_ACCELERATION_WINDOW)
      .value("SICONOS_FRICTION_3D_NSGS_IPARAM_ACCELERATION_FALLBACK",
             SICONOS_FRICTION_3D_NSGS_IPARAM_ACCELERATION_FALLBACK)
      .export_values();

  py::enum_<SICONOS_FRICTION_3D_NSGS_ACCELERATION>(
      params, "SICONOS_FRICTION_3D_NSGS_ACCELERATION_enum")
      .value("SICONOS_FRICTION_3D_NSGS_ACCELERATION_NONE",
             SICONOS_FRICTION_3D_NSGS_ACCELERATION_NONE)
      .value("SICONOS_FRICTION_3D_NSGS_ACCELERATION_NESTEROV",
             SICONOS_FRICTION_3D_NSGS_ACCELERATION_NESTEROV)
      .value("SICONOS_FRICTION_3D_NSGS_ACCELERATION_ANDERSON",
             SICONOS_FRICTION_3D_NSGS_ACCELERATION_ANDERSON)
      .value("SICONOS_FRICTION_3D_NSGS_ACCELERATION_AUTO",
             SICONOS_FRICTION_3D_NSGS_ACCELERATION_AUTO)
      .export_values();

  py::enum_<SICONOS_FRICTION_3D_APGD_IPARAM>(params, "SICONOS_FRICTION_3D_APGD_IPARAM_enum")
      .value("SICONOS_FRICTION_3D_APGD_IPARAM_VARIANT",
             SICONOS_FRICTION_3D_APGD_IPARAM_VARIANT)
      .value("SICONOS_FRICTION_3D_APGD_IPARAM_RESTART",
             SICONOS_FRICTION_3D_APGD_IPARAM_RESTART)
      .value("SICONOS_FRICTION_3D_APGD_IPARAM_MAX_OUTER",
             SICONOS_FRICTION_3D_APGD_IPARAM_MAX_OUTER)
      .value("SICONOS_FRICTION_3D_APGD_IPARAM_OUTER_DONE",
             SICONOS_FRICTION_3D_APGD_IPARAM_OUTER_DONE)
      .value("SICONOS_FRICTION_3D_APGD_IPARAM_PRODUCTS_DONE",
             SICONOS_FRICTION_3D_APGD_IPARAM_PRODUCTS_DONE)
      .export_values();

  py::enum_<SICONOS_FRICTION_3D_APGD_DPARAM>(params, "SICONOS_FRICTION_3D_APGD_DPARAM_enum")
      .value("SICONOS_FRICTION_3D_APGD_DPARAM_L_SHRINK",
             SICONOS_FRICTION_3D_APGD_DPARAM_L_SHRINK)
      .value("SICONOS_FRICTION_3D_APGD_DPARAM_L0", SICONOS_FRICTION_3D_APGD_DPARAM_L0)
      .export_values();

  py::enum_<SICONOS_FRICTION_3D_APGD_VARIANT>(params, "SICONOS_FRICTION_3D_APGD_VARIANT_enum")
      .value("SICONOS_FRICTION_3D_APGD_CONVEX", SICONOS_FRICTION_3D_APGD_CONVEX)
      .value("SICONOS_FRICTION_3D_APGD_DE_SAXCE", SICONOS_FRICTION_3D_APGD_DE_SAXCE)
      .value("SICONOS_FRICTION_3D_APGD_DE_SAXCE_OUTER",
             SICONOS_FRICTION_3D_APGD_DE_SAXCE_OUTER)
      .export_values();

  py::enum_<SICONOS_FRICTION_3D_ADMM_IPARAM>(params, "SICONOS_FRICTION_3D_ADMM_IPARAM_enum")
      .value("SICONOS_FRICTION_3D_ADMM_IPARAM_RHO_STRATEGY",
             SICONOS_FRICTION_3D_ADMM_IPARAM_RHO_STRATEGY)
      .value("SICONOS_FRICTION_3D_ADMM_IPARAM_INITIAL_RHO",
             SICONOS_FRICTION_3D_ADMM_IPARAM_INITIAL_RHO)
      .value("SICONOS_FRICTION_3D_ADMM_IPARAM_FACTORIZATION_CACHE",
             SICONOS_FRICTION_3D_ADMM_IPARAM_FACTORIZATION_CACHE)
      .value("SICONOS_FRICTION_3D_ADMM_IPARAM_SPECTRAL_PERIOD",
             SICONOS_FRICTION_3D_ADMM_IPARAM_SPECTRAL_PERIOD)
      .value("SICONOS_FRICTION_3D_ADMM_IPARAM_ANDERSON_MEMORY",
             SICONOS_FRICTION_3D_ADMM_IPARAM_ANDERSON_MEMORY)
      .value("SICONOS_FRICTION_3D_ADMM_IPARAM_ANDERSON_COOLDOWN",
             SICONOS_FRICTION_3D_ADMM_IPARAM_ANDERSON_COOLDOWN)
      .value("SICONOS_FRICTION_3D_ADMM_IPARAM_ACCELERATION",
             SICONOS_FRICTION_3D_ADMM_IPARAM_ACCELERATION)
      .value("SICONOS_FRICTION_3D_ADMM_IPARAM_SYMMETRY",
             SICONOS_FRICTION_3D_ADMM_IPARAM_SYMMETRY)
      .value("SICONOS_FRICTION_3D_ADMM_IPARAM_GET_PROBLEM_INFO",
             SICONOS_FRICTION_3D_ADMM_IPARAM_GET_PROBLEM_INFO)
      .value("SICONOS_FRICTION_3D_ADMM_IPARAM_UPDATE_S",
             SICONOS_FRICTION_3D_ADMM_IPARAM_UPDATE_S)
      .value("SICONOS_FRICTION_3D_ADMM_IPARAM_FULL_H", SICONOS_FRICTION_3D_ADMM_IPARAM_FULL_H)
      .value("SICONOS_FRICTION_3D_ADMM_IPARAM_RHO_UPDATE",
             SICONOS_FRICTION_3D_ADMM_IPARAM_RHO_UPDATE)
      .export_values();

  py::enum_<SICONOS_FRICTION_3D_ADMM_DPARAM>(params, "SICONOS_FRICTION_3D_ADMM_DPARAM_enum")
      .value("SICONOS_FRICTION_3D_ADMM_RHO", SICONOS_FRICTION_3D_ADMM_RHO)
      .value("SICONOS_FRICTION_3D_ADMM_RESTART_ETA", SICONOS_FRICTION_3D_ADMM_RESTART_ETA)
      .value("SICONOS_FRICTION_3D_ADMM_BALANCING_RESIDUAL_TAU",
             SICONOS_FRICTION_3D_ADMM_BALANCING_RESIDUAL_TAU)
      .value("SICONOS_FRICTION_3D_ADMM_BALANCING_RESIDUAL_PHI",
             SICONOS_FRICTION_3D_ADMM_BALANCING_RESIDUAL_PHI)
      .value("SICONOS_FRICTION_3D_ADMM_RHO_UPDATE_COST_FRACTION",
             SICONOS_FRICTION_3D_ADMM_RHO_UPDATE_COST_FRACTION)
      .value("SICONOS_FRICTION_3D_ADMM_RHO_DELASSUS_FACTOR",
             SICONOS_FRICTION_3D_ADMM_RHO_DELASSUS_FACTOR)
      .value("SICONOS_FRICTION_3D_ADMM_SPECTRAL_CORRELATION",
             SICONOS_FRICTION_3D_ADMM_SPECTRAL_CORRELATION)
      .value("SICONOS_FRICTION_3D_ADMM_SPECTRAL_MAX_FACTOR",
             SICONOS_FRICTION_3D_ADMM_SPECTRAL_MAX_FACTOR)
      .export_values();

  py::enum_<SICONOS_FRICTION_3D_ADMM_RHO_UPDATE>(params,
                                                 "SICONOS_FRICTION_3D_ADMM_RHO_UPDATE_enum")
      .value("SICONOS_FRICTION_3D_ADMM_RHO_UPDATE_EVERY_ITERATION",
             SICONOS_FRICTION_3D_ADMM_RHO_UPDATE_EVERY_ITERATION)
      .value("SICONOS_FRICTION_3D_ADMM_RHO_UPDATE_FACTORIZATION_COST",
             SICONOS_FRICTION_3D_ADMM_RHO_UPDATE_FACTORIZATION_COST)
      .export_values();

  py::enum_<enum SICONOS_FRICTION_3D_ADMM_ACCELERATION>(
      params, "SICONOS_FRICTION_3D_ADMM_ACCELERATION")
      .value("SICONOS_FRICTION_3D_ADMM_NO_ACCELERATION_enum",
             SICONOS_FRICTION_3D_ADMM_NO_ACCELERATION)
      .value("SICONOS_FRICTION_3D_ADMM_ACCELERATION", SICONOS_FRICTION_3D_ADMM_ACCELERATION)
      .value("SICONOS_FRICTION_3D_ADMM_ACCELERATION_AND_RESTART",
             SICONOS_FRICTION_3D_ADMM_ACCELERATION_AND_RESTART)
      .value("SICONOS_FRICTION_3D_ADMM_ANDERSON", SICONOS_FRICTION_3D_ADMM_ANDERSON)
      .value("SICONOS_FRICTION_3D_ADMM_ACCELERATION_AUTO",
             SICONOS_FRICTION_3D_ADMM_ACCELERATION_AUTO)
      .export_values();

  py::enum_<SICONOS_FRICTION_3D_ADMM_SYMMETRY>(params,
                                               "SICONOS_FRICTION_3D_ADMM_SYMMETRY_enum")
      .value("SICONOS_FRICTION_3D_ADMM_CHECK_SYMMETRY",
             SICONOS_FRICTION_3D_ADMM_CHECK_SYMMETRY)
      .value("SICONOS_FRICTION_3D_ADMM_FORCED_SYMMETRY",
             SICONOS_FRICTION_3D_ADMM_FORCED_SYMMETRY)
      .value("SICONOS_FRICTION_3D_ADMM_FORCED_ASYMMETRY",
             SICONOS_FRICTION_3D_ADMM_FORCED_ASYMMETRY)
      .value("SICONOS_FRICTION_3D_ADMM_SYMMETRIZE", SICONOS_FRICTION_3D_ADMM_SYMMETRIZE)
      .value("SICONOS_FRICTION_3D_ADMM_ASSUME_SYMMETRY",
             SICONOS_FRICTION_3D_ADMM_ASSUME_SYMMETRY)
      .export_values();

  py::enum_<SICONOS_FRICTION_3D_ADMM_GET_PROBLEM_INFO>(
      params, "SICONOS_FRICTION_3D_ADMM_GET_PROBLEM_INFO_enum")
      .value("SICONOS_FRICTION_3D_ADMM_GET_PROBLEM_INFO_NO",
             SICONOS_FRICTION_3D_ADMM_GET_PROBLEM_INFO_NO)
      .value("SICONOS_FRICTION_3D_ADMM_GET_PROBLEM_INFO_YES",
             SICONOS_FRICTION_3D_ADMM_GET_PROBLEM_INFO_YES)
      .export_values();

  py::enum_<SICONOS_FRICTION_3D_ADMM_UPDATE_S>(params,
                                               "SICONOS_FRICTION_3D_ADMM_UPDATE_S_enum")
      .value("SICONOS_FRICTION_3D_ADMM_UPDATE_S_YES", SICONOS_FRICTION_3D_ADMM_UPDATE_S_YES)
      .value("SICONOS_FRICTION_3D_ADMM_UPDATE_S_NO", SICONOS_FRICTION_3D_ADMM_UPDATE_S_NO)
      .export_values();

  py::enum_<SICONOS_FRICTION_3D_ADMM_FULL_H>(params, "SICONOS_FRICTION_3D_ADMM_FULL_H_enum")
      .value("SICONOS_FRICTION_3D_ADMM_FULL_H_NO", SICONOS_FRICTION_3D_ADMM_FULL_H_NO)
      .value("SICONOS_FRICTION_3D_ADMM_FULL_H_YES", SICONOS_FRICTION_3D_ADMM_FULL_H_YES)
      .export_values();

  py::enum_<SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY>(
      params, "SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY_enum")
      .value("SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY_CONSTANT",
             SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY_CONSTANT)
      .value("SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY_RESIDUAL_BALANCING",
             SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY_RESIDUAL_BALANCING)
      .value("SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY_SCALED_RESIDUAL_BALANCING",
             SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY_SCALED_RESIDUAL_BALANCING)
      .value("SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY_AUTO",
             SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY_AUTO)
      .value("SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY_SPECTRAL",
             SICONOS_FRICTION_3D_ADMM_RHO_STRATEGY_SPECTRAL)
      .export_values();

  py::enum_<SICONOS_FRICTION_3D_ADMM_INITIAL_RHO>(params,
                                                  "SICONOS_FRICTION_3D_ADMM_INITIAL_RHO_enum")
      .value("SICONOS_FRICTION_3D_ADMM_INITIAL_RHO_GIVEN",
             SICONOS_FRICTION_3D_ADMM_INITIAL_RHO_GIVEN)
      .value("SICONOS_FRICTION_3D_ADMM_INITIAL_RHO_NORM_INF",
             SICONOS_FRICTION_3D_ADMM_INITIAL_RHO_NORM_INF)
      .value("SICONOS_FRICTION_3D_ADMM_INITIAL_RHO_EIGENVALUES",
             SICONOS_FRICTION_3D_ADMM_INITIAL_RHO_EIGENVALUES)
      .value("SICONOS_FRICTION_3D_ADMM_INITIAL_RHO_DELASSUS",
             SICONOS_FRICTION_3D_ADMM_INITIAL_RHO_DELASSUS)
      .value("SICONOS_FRICTION_3D_ADMM_INITIAL_RHO_AUTO",
             SICONOS_FRICTION_3D_ADMM_INITIAL_RHO_AUTO)
      .export_values();

  // Exposer l'énumération SICONOS_FRICTION_3D_IPM_IPARAM
  py::enum_<SICONOS_FRICTION_3D_IPM_IPARAM>(params, "SICONOS_FRICTION_3D_IPM_IPARAM")
      .value("SICONOS_FRICTION_3D_IPM_IPARAM_NESTEROV_TODD_SCALING_enum",
             SICONOS_FRICTION_3D_IPM_IPARAM_NESTEROV_TODD_SCALING)
      .value("SICONOS_FRICTION_3D_IPM_IPARAM_GET_PROBLEM_INFO",
             SICONOS_FRICTION_3D_IPM_IPARAM_GET_PROBLEM_INFO)
      .value("SICONOS_FRICTION_3D_IPM_IPARAM_ITERATES_MATLAB_FILE",
             SICONOS_FRICTION_3D_IPM_IPARAM_ITERATES_MATLAB_FILE)
      .value("SICONOS_FRICTION_3D_IPM_IPARAM_REDUCED_SYSTEM",
             SICONOS_FRICTION_3D_IPM_IPARAM_REDUCED_SYSTEM)
      .value("SICONOS_FRICTION_3D_IPM_IPARAM_FINISH_WITHOUT_SCALING",
             SICONOS_FRICTION_3D_IPM_IPARAM_FINISH_WITHOUT_SCALING)
      .value("SICONOS_FRICTION_3D_IPM_IPARAM_UPDATE_S",
             SICONOS_FRICTION_3D_IPM_IPARAM_UPDATE_S)
      .value("SICONOS_FRICTION_3D_IPM_IPARAM_NESTEROV_TODD_SCALING_METHOD",
             SICONOS_FRICTION_3D_IPM_IPARAM_NESTEROV_TODD_SCALING_METHOD)
      .value("SICONOS_FRICTION_3D_IPM_IPARAM_REDUCED_SYSTEM_METHOD",
             SICONOS_FRICTION_3D_IPM_IPARAM_REDUCED_SYSTEM_METHOD)
      .value("SICONOS_FRICTION_3D_IPM_IPARAM_LS_FORM", SICONOS_FRICTION_3D_IPM_IPARAM_LS_FORM)
      .value("SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT",
             SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT)
      .value("SICONOS_FRICTION_3D_IPM_IPARAM_CHOLESKY",
             SICONOS_FRICTION_3D_IPM_IPARAM_CHOLESKY)
      .value("SICONOS_FRICTION_3D_IPM_IPARAM_ITERATES_PYTHON_FILE",
             SICONOS_FRICTION_3D_IPM_IPARAM_ITERATES_PYTHON_FILE)
      .value("SICONOS_FRICTION_3D_IPM_IPARAM_MEHROTRA",
             SICONOS_FRICTION_3D_IPM_IPARAM_MEHROTRA)
      .value("SICONOS_FRICTION_3D_IPM_IPARAM_POLISH", SICONOS_FRICTION_3D_IPM_IPARAM_POLISH)
      .value("SICONOS_FRICTION_3D_IPM_IPARAM_POLISH_ITER_DONE",
             SICONOS_FRICTION_3D_IPM_IPARAM_POLISH_ITER_DONE)
      .value("SICONOS_FRICTION_3D_IPM_IPARAM_NEWTON_FACTORIZATION",
             SICONOS_FRICTION_3D_IPM_IPARAM_NEWTON_FACTORIZATION)
      .export_values();

  py::enum_<SICONOS_FRICTION_3D_IPM_ANM_IPARAM>(params,
                                                "SICONOS_FRICTION_3D_IPM_ANM_IPARAM_enum")
      .value("SICONOS_FRICTION_3D_IPM_ANM_IPARAM_DEGREE",
             SICONOS_FRICTION_3D_IPM_ANM_IPARAM_DEGREE)
      .value("SICONOS_FRICTION_3D_IPM_ANM_IPARAM_NEWTON_SYSTEM",
             SICONOS_FRICTION_3D_IPM_ANM_IPARAM_NEWTON_SYSTEM)
      .value("SICONOS_FRICTION_3D_IPM_ANM_IPARAM_SOLVE_REFINEMENT",
             SICONOS_FRICTION_3D_IPM_ANM_IPARAM_SOLVE_REFINEMENT)
      .value("SICONOS_FRICTION_3D_IPM_ANM_IPARAM_PATH_FOLLOWING",
             SICONOS_FRICTION_3D_IPM_ANM_IPARAM_PATH_FOLLOWING)
      .value("SICONOS_FRICTION_3D_IPM_ANM_IPARAM_PC_STEPS",
             SICONOS_FRICTION_3D_IPM_ANM_IPARAM_PC_STEPS)
      .export_values();

  py::enum_<SICONOS_FRICTION_3D_IPM_ANM_PATH_FOLLOWING>(
      params, "SICONOS_FRICTION_3D_IPM_ANM_PATH_FOLLOWING_enum")
      .value("SICONOS_FRICTION_3D_IPM_ANM_PATH_FOLLOWING_ANM",
             SICONOS_FRICTION_3D_IPM_ANM_PATH_FOLLOWING_ANM)
      .value("SICONOS_FRICTION_3D_IPM_ANM_PATH_FOLLOWING_HYBRID",
             SICONOS_FRICTION_3D_IPM_ANM_PATH_FOLLOWING_HYBRID)
      .export_values();

  py::enum_<SICONOS_FRICTION_3D_IPM_ANM_NEWTON_SYSTEM>(
      params, "SICONOS_FRICTION_3D_IPM_ANM_NEWTON_SYSTEM_enum")
      .value("SICONOS_FRICTION_3D_IPM_ANM_NEWTON_SYSTEM_FULL",
             SICONOS_FRICTION_3D_IPM_ANM_NEWTON_SYSTEM_FULL)
      .value("SICONOS_FRICTION_3D_IPM_ANM_NEWTON_SYSTEM_SCHUR_V",
             SICONOS_FRICTION_3D_IPM_ANM_NEWTON_SYSTEM_SCHUR_V)
      .export_values();

  py::enum_<SICONOS_FRICTION_3D_IPM_ANM_DPARAM>(params,
                                                "SICONOS_FRICTION_3D_IPM_ANM_DPARAM_enum")
      .value("SICONOS_FRICTION_3D_IPM_ANM_DPARAM_TOL_SERIES",
             SICONOS_FRICTION_3D_IPM_ANM_DPARAM_TOL_SERIES)
      .value("SICONOS_FRICTION_3D_IPM_ANM_DPARAM_ARC_LENGTH",
             SICONOS_FRICTION_3D_IPM_ANM_DPARAM_ARC_LENGTH)
      .value("SICONOS_FRICTION_3D_IPM_ANM_DPARAM_STARTING_POINT",
             SICONOS_FRICTION_3D_IPM_ANM_DPARAM_STARTING_POINT)
      .value("SICONOS_FRICTION_3D_IPM_ANM_DPARAM_TOL_REFINEMENT",
             SICONOS_FRICTION_3D_IPM_ANM_DPARAM_TOL_REFINEMENT)
      .value("SICONOS_FRICTION_3D_IPM_ANM_DPARAM_PADE_TOL",
             SICONOS_FRICTION_3D_IPM_ANM_DPARAM_PADE_TOL)
      .value("SICONOS_FRICTION_3D_IPM_ANM_DPARAM_PC_SWITCH_ERROR",
             SICONOS_FRICTION_3D_IPM_ANM_DPARAM_PC_SWITCH_ERROR)
      .value("SICONOS_FRICTION_3D_IPM_ANM_DPARAM_PC_MU_END",
             SICONOS_FRICTION_3D_IPM_ANM_DPARAM_PC_MU_END)
      .value("SICONOS_FRICTION_3D_IPM_ANM_DPARAM_PC_SMOOTHING",
             SICONOS_FRICTION_3D_IPM_ANM_DPARAM_PC_SMOOTHING)
      .export_values();

  py::enum_<SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION>(
      params, "SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_enum")
      .value("SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_NEW",
             SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_NEW)
      .value("SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_REFACTORIZE",
             SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_REFACTORIZE)
      .value("SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_KLU_REFACTORIZE",
             SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_KLU_REFACTORIZE)
      .value("SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_SCHUR_CHOLMOD",
             SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_SCHUR_CHOLMOD)
      .value("SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_AUTO",
             SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_AUTO)
      .value("SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_MUMPS",
             SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_MUMPS)
      .export_values();

  py::enum_<SICONOS_FRICTION_3D_IPM_POLISH>(params, "SICONOS_FRICTION_3D_IPM_POLISH_enum")
      .value("SICONOS_FRICTION_3D_IPM_POLISH_NO", SICONOS_FRICTION_3D_IPM_POLISH_NO)
      .value("SICONOS_FRICTION_3D_IPM_POLISH_YES", SICONOS_FRICTION_3D_IPM_POLISH_YES)
      .export_values();

  // Exposer l'énumération SICONOS_FRICTION_3D_IPM_DPARAM
  py::enum_<SICONOS_FRICTION_3D_IPM_DPARAM>(params, "SICONOS_FRICTION_3D_IPM_DPARAM_enum")
      .value("SICONOS_FRICTION_3D_IPM_SIGMA_PARAMETER_1",
             SICONOS_FRICTION_3D_IPM_SIGMA_PARAMETER_1)
      .value("SICONOS_FRICTION_3D_IPM_SIGMA_PARAMETER_2",
             SICONOS_FRICTION_3D_IPM_SIGMA_PARAMETER_2)
      .value("SICONOS_FRICTION_3D_IPM_SIGMA_PARAMETER_3",
             SICONOS_FRICTION_3D_IPM_SIGMA_PARAMETER_3)
      .value("SICONOS_FRICTION_3D_IPM_GAMMA_PARAMETER_1",
             SICONOS_FRICTION_3D_IPM_GAMMA_PARAMETER_1)
      .value("SICONOS_FRICTION_3D_IPM_GAMMA_PARAMETER_2",
             SICONOS_FRICTION_3D_IPM_GAMMA_PARAMETER_2)
      .export_values();

  // Exposer l'énumération SICONOS_FRICTION_3D_IPM_GET_PROBLEM_INFO
  py::enum_<SICONOS_FRICTION_3D_IPM_GET_PROBLEM_INFO>(
      params, "SICONOS_FRICTION_3D_IPM_GET_PROBLEM_INFO_enum")
      .value("SICONOS_FRICTION_3D_IPM_GET_PROBLEM_INFO_NO",
             SICONOS_FRICTION_3D_IPM_GET_PROBLEM_INFO_NO)
      .value("SICONOS_FRICTION_3D_IPM_GET_PROBLEM_INFO_YES",
             SICONOS_FRICTION_3D_IPM_GET_PROBLEM_INFO_YES)
      .export_values();

  // Exposer l'énumération SICONOS_FRICTION_3D_IPM_NESTEROV_TODD_SCALING_METHOD
  py::enum_<SICONOS_FRICTION_3D_IPM_NESTEROV_TODD_SCALING_METHOD>(
      params, "SICONOS_FRICTION_3D_IPM_NESTEROV_TODD_SCALING_METHOD_enum")
      .value("SICONOS_FRICTION_3D_IPM_NESTEROV_TODD_SCALING_WITH_QP",
             SICONOS_FRICTION_3D_IPM_NESTEROV_TODD_SCALING_WITH_QP)
      .value("SICONOS_FRICTION_3D_IPM_NESTEROV_TODD_SCALING_WITH_F",
             SICONOS_FRICTION_3D_IPM_NESTEROV_TODD_SCALING_WITH_F)
      .export_values();

  // Exposer l'énumération SICONOS_FRICTION_3D_IPM_IPARAM_REDUCED_SYSTEM_METHOD
  py::enum_<enum SICONOS_FRICTION_3D_IPM_IPARAM_REDUCED_SYSTEM_METHOD>(
      params, "SICONOS_FRICTION_3D_IPM_IPARAM_REDUCED_SYSTEM_METHOD_enum")
      .value("SICONOS_FRICTION_3D_IPM_IPARAM_REDUCED_SYSTEM_WITH_QP2",
             SICONOS_FRICTION_3D_IPM_IPARAM_REDUCED_SYSTEM_WITH_QP2)
      .value("SICONOS_FRICTION_3D_IPM_IPARAM_REDUCED_SYSTEM_WITH_QPH",
             SICONOS_FRICTION_3D_IPM_IPARAM_REDUCED_SYSTEM_WITH_QPH)
      .export_values();

  // Exposer l'énumération SICONOS_FRICTION_3D_IPM_IPARAM_LS_FORM
  py::enum_<enum SICONOS_FRICTION_3D_IPM_IPARAM_LS_FORM>(
      params, "SICONOS_FRICTION_3D_IPM_IPARAM_LS_FORM_enum")
      .value("SICONOS_FRICTION_3D_IPM_IPARAM_LS_3X3_NOSCAL",
             SICONOS_FRICTION_3D_IPM_IPARAM_LS_3X3_NOSCAL)
      .value("SICONOS_FRICTION_3D_IPM_IPARAM_LS_3X3_QP2",
             SICONOS_FRICTION_3D_IPM_IPARAM_LS_3X3_QP2)
      .value("SICONOS_FRICTION_3D_IPM_IPARAM_LS_3X3_QPH",
             SICONOS_FRICTION_3D_IPM_IPARAM_LS_3X3_QPH)
      .value("SICONOS_FRICTION_3D_IPM_IPARAM_LS_2X2_QP2",
             SICONOS_FRICTION_3D_IPM_IPARAM_LS_2X2_QP2)
      .value("SICONOS_FRICTION_3D_IPM_IPARAM_LS_2X2_QPH",
             SICONOS_FRICTION_3D_IPM_IPARAM_LS_2X2_QPH)
      .value("SICONOS_FRICTION_3D_IPM_IPARAM_LS_1X1_QPH",
             SICONOS_FRICTION_3D_IPM_IPARAM_LS_1X1_QPH)
      .value("SICONOS_FRICTION_3D_IPM_IPARAM_LS_1X1_JQJ",
             SICONOS_FRICTION_3D_IPM_IPARAM_LS_1X1_JQJ)
      .value("SICONOS_FRICTION_3D_IPM_IPARAM_LS_2X2_JQJ",
             SICONOS_FRICTION_3D_IPM_IPARAM_LS_2X2_JQJ)
      .value("SICONOS_FRICTION_3D_IPM_IPARAM_LS_2X2_invPH",
             SICONOS_FRICTION_3D_IPM_IPARAM_LS_2X2_invPH)
      .value("SICONOS_FRICTION_3D_IPM_IPARAM_LS_3X3_JQinv",
             SICONOS_FRICTION_3D_IPM_IPARAM_LS_3X3_JQinv)
      .export_values();

  // Exposer l'énumération SICONOS_FRICTION_3D_IPM_IPARAM_FINISH_WITHOUT_SCALING
  py::enum_<enum SICONOS_FRICTION_3D_IPM_IPARAM_FINISH_WITHOUT_SCALING>(
      params, "SICONOS_FRICTION_3D_IPM_IPARAM_FINISH_WITHOUT_SCALING_enum")
      .value("SICONOS_FRICTION_3D_IPM_IPARAM_FINISH_WITHOUT_SCALING_NO",
             SICONOS_FRICTION_3D_IPM_IPARAM_FINISH_WITHOUT_SCALING_NO)
      .value("SICONOS_FRICTION_3D_IPM_IPARAM_FINISH_WITHOUT_SCALING_YES",
             SICONOS_FRICTION_3D_IPM_IPARAM_FINISH_WITHOUT_SCALING_YES)
      .export_values();

  // Exposer l'énumération SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT
  py::enum_<enum SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT>(
      params, "SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT_enum")
      .value("SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT_NO",
             SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT_NO)
      .value("SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT_YES",
             SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT_YES)
      .value("SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT_AFTER",
             SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT_AFTER)
      .export_values();

  // Exposer l'énumération SICONOS_FRICTION_3D_IPM_IPARAM_CHOLESKY
  py::enum_<enum SICONOS_FRICTION_3D_IPM_IPARAM_CHOLESKY>(
      params, "SICONOS_FRICTION_3D_IPM_IPARAM_CHOLESKY_enum")
      .value("SICONOS_FRICTION_3D_IPM_IPARAM_CHOLESKY_NO",
             SICONOS_FRICTION_3D_IPM_IPARAM_CHOLESKY_NO)
      .value("SICONOS_FRICTION_3D_IPM_IPARAM_CHOLESKY_YES",
             SICONOS_FRICTION_3D_IPM_IPARAM_CHOLESKY_YES)
      .export_values();
}
