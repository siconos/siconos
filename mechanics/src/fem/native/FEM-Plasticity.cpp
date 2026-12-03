// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "FEM-Plasticity.hpp"

#include <Eigen/Dense>
#include <Eigen/SparseLU>
#include <algorithm>
#include <cstdio>
#include <iostream>  // DEBUG_EXPR
#include <memory>
#include <string>
#include <vector>

#include "CSparseMatrix.h"
#include "DruckerPragerPlasticityNSL.hpp"
#include "Interaction.hpp"
#include "MixedProblem.h"
#include "MixedProblem_nsgs.h"
#include "MixedProblem_nsn.h"
#include "NewtonImpactFrictionNSL.hpp"
#include "NonSmoothDrivers.h"  // plasticity_2d_driver
#include "NumericsMatrix.h"
#include "OSNSMatrix.hpp"
#include "PlasticityProblem.h"
#include "Simulation.hpp"
#include "SimulationGraphs.hpp"
#include "SolverOptions.h"
#include "StressLinearTIR.hpp"
#include "VonMisesPlasticityNSL.hpp"
#include "siconos_debug.h"

namespace {
using SpMat = Eigen::SparseMatrix<double, Eigen::ColMajor, int>;
using Vec = Eigen::VectorXd;

/* NumericsMatrix (NM_SPARSE) -> Eigen sparse */
SpMat to_eigen(NumericsMatrix* nm) {
  CSparseMatrix* csc = NM_csc(nm);
  std::vector<Eigen::Triplet<double, int>> triplets;
  triplets.reserve(static_cast<size_t>(csc->p[csc->n]));
  for (CS_INT j = 0; j < csc->n; j++)
    for (CS_INT k = csc->p[j]; k < csc->p[j + 1]; k++)
      triplets.emplace_back(static_cast<int>(csc->i[k]), static_cast<int>(j), csc->x[k]);
  SpMat A(static_cast<int>(csc->m), static_cast<int>(csc->n));
  A.setFromTriplets(triplets.begin(), triplets.end());
  return A;
}

/* selection matrix (rows idx of an n-vector) */
SpMat selection(const std::vector<int>& idx, int n) {
  std::vector<Eigen::Triplet<double, int>> t;
  t.reserve(idx.size());
  for (size_t k = 0; k < idx.size(); k++) t.emplace_back(static_cast<int>(k), idx[k], 1.0);
  SpMat P(static_cast<int>(idx.size()), n);
  P.setFromTriplets(t.begin(), t.end());
  return P;
}

/* columns cols of A */
SpMat columns(const SpMat& A, const std::vector<int>& cols) {
  return A * selection(cols, static_cast<int>(A.cols())).transpose();
}

/* NumericsMatrix (NM_SPARSE) from an Eigen sparse matrix */
NumericsMatrix* to_numerics(const SpMat& A) {
  NumericsMatrix* nm =
      NM_create(NM_SPARSE, static_cast<int>(A.rows()), static_cast<int>(A.cols()));
  NM_triplet_alloc(nm, std::max<CS_INT>(1, A.nonZeros()));
  for (int j = 0; j < A.outerSize(); ++j)
    for (SpMat::InnerIterator it(A, j); it; ++it)
      NM_zentry(nm, static_cast<int>(it.row()), j, it.value(), 0.0);
  return nm;
}

/* true if A is square diagonal with a non-zero diagonal */
bool is_invertible_diagonal(const SpMat& A) {
  if (A.rows() != A.cols()) return false;
  std::vector<bool> has_diag(static_cast<size_t>(A.rows()), false);
  for (int j = 0; j < A.outerSize(); ++j)
    for (SpMat::InnerIterator it(A, j); it; ++it) {
      if (it.row() != it.col()) {
        if (it.value() != 0.0) return false;
      } else if (it.value() != 0.0)
        has_diag[static_cast<size_t>(j)] = true;
    }
  for (bool d : has_diag)
    if (!d) return false;
  return true;
}
/* inverse of H_c, a permutation of a block-diagonal matrix with 3x3 blocks (each group of 3
   columns, one interaction, has its non-zeros in 3 rows not shared with the other groups):
   inverted block by block. Otherwise (general C), sparse LU with an identity right-hand
   side (expensive: dense columns). */
SpMat block_inverse(const SpMat& Hc) {
  int m = static_cast<int>(Hc.cols());
  std::vector<Eigen::Triplet<double, int>> t;
  t.reserve(static_cast<size_t>(3 * m));
  bool blocks = (m % 3 == 0);
  for (int k = 0; blocks && k < m / 3; k++) {
    std::vector<int> rows;
    for (int j = 3 * k; j < 3 * k + 3; j++)
      for (SpMat::InnerIterator it(Hc, j); it; ++it)
        if (it.value() != 0.0 && std::find(rows.begin(), rows.end(), it.row()) == rows.end())
          rows.push_back(static_cast<int>(it.row()));
    if (rows.size() != 3) {
      blocks = false;
      break;
    }
    Eigen::Matrix3d B = Eigen::Matrix3d::Zero();
    for (int j = 0; j < 3; j++)
      for (SpMat::InnerIterator it(Hc, 3 * k + j); it; ++it)
        for (int i = 0; i < 3; i++)
          if (it.row() == rows[static_cast<size_t>(i)]) B(i, j) = it.value();
    Eigen::FullPivLU<Eigen::Matrix3d> lu(B);
    if (!lu.isInvertible())
      THROW_EXCEPTION("fem::nonsmooth_formulations::Plasticity: H_c is not invertible");
    Eigen::Matrix3d Binv = lu.inverse();
    // Hc(rows, cols_k) = B  =>  Hc^{-1}(cols_k, rows) = B^{-1}
    for (int a = 0; a < 3; a++)
      for (int i = 0; i < 3; i++)
        if (Binv(a, i) != 0.0)
          t.emplace_back(3 * k + a, rows[static_cast<size_t>(i)], Binv(a, i));
  }
  if (blocks) {
    SpMat Hinv(m, m);
    Hinv.setFromTriplets(t.begin(), t.end());
    return Hinv;
  }
  Eigen::SparseLU<SpMat> lu_h(Hc);
  if (lu_h.info() != Eigen::Success)
    THROW_EXCEPTION("fem::nonsmooth_formulations::Plasticity: H_c is not invertible");
  SpMat I(m, m);
  I.setIdentity();
  SpMat Hinv = lu_h.solve(I);
  Hinv.prune(0.0);
  return Hinv;
}
}  // namespace

siconos::mechanics::fem::nonsmooth_formulations::Plasticity::Plasticity(int numericsSolverId,
                                                                        int mixedSolverId)
    : GlobalFrictionContact(
          3, std::shared_ptr<SolverOptions>(solver_options_create(numericsSolverId),
                                            solver_options_delete)) {
  if (mixedSolverId != SICONOS_MIXED_NSN && mixedSolverId != SICONOS_MIXED_NSGS)
    THROW_EXCEPTION(
        "fem::nonsmooth_formulations::Plasticity: mixed solver SICONOS_MIXED_NSN or "
        "SICONOS_MIXED_NSGS");
  // the default options do not depend on the problem (an empty one is given)
  MixedProblem* empty = mixedProblem_new();
  auto* options = static_cast<SolverOptions*>(malloc(sizeof(SolverOptions)));
  if (mixedSolverId == SICONOS_MIXED_NSN)
    mixedProblem_NSN_set_default_solver_options(empty, options);
  else
    mixedProblem_NSGS_set_default_solver_options(empty, options);
  mixedProblem_free(empty);
  _mixed_solver_options = std::shared_ptr<SolverOptions>(options, solver_options_delete);
}

/* Condensation of the global problem. The plasticity part is built once (the iteration
   matrix and the plasticity relations are time-invariant) and reused at each step: only q
   and b change. The contact part (problems with contacts) is rebuilt at each step. */
struct siconos::mechanics::fem::nonsmooth_formulations::PlasticityCondensation {
  int n = 0, m_size = 0, nc = 0;
  size_t n_interactions = 0;
  std::vector<const void*> signature;  // plasticity interactions, column order
  std::vector<int> p_cols;             // columns of H (rows of z, w) of the plasticity
  SpMat Pc, Pr, Wcr, Wrc, Wrr_inv_Wrc, Hc_inv, Hc_inv_t, Mp;
  bool diagonal_rr = false;
  Vec dinv;  // inverse diagonal of W_rr (diagonal case)
  Eigen::SparseLU<SpMat> lu_rr;
  NumericsMatrix* nm = nullptr;  // Mp for the numerics
  // block structure Mp = C - B2 A^-1 B1 (A = W_rr, B1 = W_rc H_c^-T, B2 = H_c^-1 W_cr,
  // C = H_c^-1 W_cc H_c^-T), given to PLASTICITY_2D_NSN for its Newton systems condensed on
  // the velocities; only when C is block diagonal (3x3 per element)
  NumericsMatrix *nm_A = nullptr, *nm_B1 = nullptr, *nm_B2 = nullptr;
  std::vector<double> schur_C;
  PlasticitySchurStructure schur{};
  PlasticityProblem problem{};
  Plasticity_VonMises_model von_mises{};
  Plasticity_DruckerPrager_model drucker_prager{};
  bool is_von_mises = true;
  std::vector<double> sigma_y, eta, theta, cohesion;  // per cone (column order of H)
  Vec qp;

  // ---- contacts (rebuilt at each step)
  int nk = 0, k_dim = 0;    // number of contact components, size of a contact (2 or 3)
  std::vector<int> k_cols;  // columns of H of the contacts
  std::vector<double> mu;   // per contact
  SpMat Hkr, X, Bkp;        // H_k,r, W_rr^-1 H_k,r, H_k,r^T W_rr^-1 W_rc H_c^-T
  NumericsMatrix* nm_mixed = nullptr;
  MixedProblem* mixed = nullptr;
  Vec q_mixed;

  void free_contacts() {
    if (mixed) mixedProblem_free(mixed);  // does not own M, q, mu
    mixed = nullptr;
    if (nm_mixed) NM_free(nm_mixed);
    nm_mixed = nullptr;
  }
  ~PlasticityCondensation() {
    free_contacts();
    if (nm) NM_free(nm);
    if (nm_A) NM_free(nm_A);
    if (nm_B1) NM_free(nm_B1);
    if (nm_B2) NM_free(nm_B2);
  }
  Vec Wrr_solve(const Vec& v) const {
    if (diagonal_rr) return dinv.cwiseProduct(v);
    if (v.size() == 0) return Vec(0);
    return lu_rr.solve(v);
  }
  SpMat Wrr_solve(const SpMat& A) const {
    if (diagonal_rr) return dinv.asDiagonal() * A;
    if (A.rows() == 0) return A;
    SpMat X = lu_rr.solve(A);
    X.prune(0.0);
    return X;
  }
};

namespace {
/* Block structure of Mp for the Newton systems of PLASTICITY_2D_NSN condensed on the
   velocities (numerics PlasticitySchurStructure). Not set (nm_A null) when
   C = H_c^-1 W_cc H_c^-T has entries outside its 3x3 diagonal blocks. */
void set_schur_structure(
    siconos::mechanics::fem::nonsmooth_formulations::PlasticityCondensation& cond,
    const SpMat& Wrr, const SpMat& Wcc) {
  SpMat C = cond.Hc_inv * Wcc * cond.Hc_inv_t;
  int p_size = static_cast<int>(C.rows());
  std::vector<double> blocks(static_cast<size_t>(3 * p_size), 0.0);
  for (int j = 0; j < C.outerSize(); ++j)
    for (SpMat::InnerIterator it(C, j); it; ++it) {
      int i = static_cast<int>(it.row());
      if (it.value() == 0.0) continue;
      if (i / 3 != j / 3) return;  // not block diagonal
      blocks[static_cast<size_t>(9 * (i / 3) + i % 3 + 3 * (j % 3))] = it.value();
    }
  SpMat B1 = cond.Wrc * cond.Hc_inv_t;
  SpMat B2 = cond.Hc_inv * cond.Wcr;
  B1.prune(0.0);
  B2.prune(0.0);
  cond.nm_A = to_numerics(Wrr);
  cond.nm_B1 = to_numerics(B1);
  cond.nm_B2 = to_numerics(B2);
  cond.schur_C = std::move(blocks);
  cond.schur.n_r = static_cast<int>(Wrr.rows());
  cond.schur.A = cond.nm_A;
  cond.schur.B1 = cond.nm_B1;
  cond.schur.B2 = cond.nm_B2;
  cond.schur.C = cond.schur_C.data();
}
}  // namespace

siconos::mechanics::fem::nonsmooth_formulations::Plasticity::~Plasticity() noexcept = default;

bool siconos::mechanics::fem::nonsmooth_formulations::Plasticity::preCompute(double time) {
  if (indexSetLevel() == siconos::internal::LEVELMAX) return false;
  auto& indexSet = *simulation()->indexSet(indexSetLevel());
  // full assembly (W, H, q, b) at the first call, when the interactions change or when there
  // are contacts (H and the active contacts change); afterwards only the right-hand sides
  // q and b. assemble() reuses the plasticity part of the condensation when possible.
  if (!_condensation || _condensation->n_interactions != indexSet.size() ||
      _condensation->nk > 0) {
    if (!GlobalFrictionContact::preCompute(time)) return false;
    assemble();
    return true;
  }
  compute_q();
  _mu->clear();
  compute_nslaw_contribution(indexSet);
  return true;
}

int siconos::mechanics::fem::nonsmooth_formulations::Plasticity::compute(double time) {
  if (!preCompute(time)) return 0;
  int info = (_condensation->nk > 0) ? solve_mixed() : solve_condensed();
  postCompute();
  return info;
}

void siconos::mechanics::fem::nonsmooth_formulations::Plasticity::assemble() {
  auto& indexSet = *simulation()->indexSet(indexSetLevel());

  // --- Interactions: plasticity law and its parameters (one model for all the plasticity
  // interactions), frictional contacts
  auto m_size = static_cast<int>(_sizeOutput);
  enum class Model { none, von_mises, drucker_prager } model = Model::none;
  struct Cone {
    int position;
    const void* inter;
    double sigma_y, eta, theta, cohesion;
  };
  struct Contact {
    int position, dim;
    double mu;
  };
  std::vector<Cone> cones;
  std::vector<Contact> contacts;
  auto hypothesis = siconos::modeling::VonMisesPlasticityNSL::Hypothesis::plane_stress;
  siconos::graphs::InteractionsGraph::VIterator ui, uiend;
  for (std::tie(ui, uiend) = indexSet.vertices(); ui != uiend; ++ui) {
    auto inter = indexSet.bundle(*ui);
    auto position = static_cast<int>(indexSet.properties(*ui).absolute_position);
    if (auto friction = std::dynamic_pointer_cast<siconos::modeling::NewtonImpactFrictionNSL>(
            inter->nonSmoothLaw())) {
      int dim = static_cast<int>(inter->dimension());
      if (dim != 2 && dim != 3)
        THROW_EXCEPTION("fem::nonsmooth_formulations::Plasticity: contacts of size 2 or 3");
      contacts.push_back({position, dim, friction->mu()});
      continue;
    }
    if (inter->dimension() != 3)
      THROW_EXCEPTION(
          "fem::nonsmooth_formulations::Plasticity: plasticity interactions of size 3 only");
    if (inter->relation()->getSubType() != siconos::modeling::RelationSubType::StressLinearTIR)
      THROW_EXCEPTION(
          "fem::nonsmooth_formulations::Plasticity: only StressLinearTIR relations are "
          "supported for the plasticity");
    auto vm = std::dynamic_pointer_cast<siconos::modeling::VonMisesPlasticityNSL>(
        inter->nonSmoothLaw());
    auto dp = std::dynamic_pointer_cast<siconos::modeling::DruckerPragerPlasticityNSL>(
        inter->nonSmoothLaw());
    Model m = vm ? Model::von_mises : dp ? Model::drucker_prager : Model::none;
    if (m == Model::none)
      THROW_EXCEPTION(
          "fem::nonsmooth_formulations::Plasticity: only VonMisesPlasticityNSL, "
          "DruckerPragerPlasticityNSL and NewtonImpactFrictionNSL are supported");
    if (model == Model::none) {
      model = m;
      if (vm) hypothesis = vm->hypothesis();
    } else if (m != model || (vm && vm->hypothesis() != hypothesis))
      THROW_EXCEPTION(
          "fem::nonsmooth_formulations::Plasticity: all the plasticity interactions must "
          "have the same model (and the same Von Mises hypothesis)");
    if (vm)
      cones.push_back({position, inter.get(), vm->sigma_y(), 0., 0., 0.});
    else
      cones.push_back({position, inter.get(), 0., dp->eta(), dp->theta(), dp->cohesion()});
  }
  // cones and contacts in the column order of H (z)
  std::sort(cones.begin(), cones.end(),
            [](const Cone& a, const Cone& b) { return a.position < b.position; });
  std::sort(contacts.begin(), contacts.end(),
            [](const Contact& a, const Contact& b) { return a.position < b.position; });
  int nc = static_cast<int>(cones.size());
  int k_dim = contacts.empty() ? 0 : contacts.front().dim;
  for (const auto& c : contacts)
    if (c.dim != k_dim)
      THROW_EXCEPTION(
          "fem::nonsmooth_formulations::Plasticity: all the contacts must have the same size");
  if (3 * nc + k_dim * static_cast<int>(contacts.size()) != m_size)
    THROW_EXCEPTION("fem::nonsmooth_formulations::Plasticity: inconsistent problem size");
  std::vector<const void*> signature;
  std::vector<int> p_cols, k_cols;
  for (const auto& c : cones) {
    signature.push_back(c.inter);
    for (int i = 0; i < 3; i++) p_cols.push_back(c.position + i);
  }
  for (const auto& c : contacts)
    for (int i = 0; i < k_dim; i++) k_cols.push_back(c.position + i);

  SpMat H = to_eigen(_H->numericsMatrix().get());

  // --- plasticity part: reused if the plasticity interactions are the same
  bool reuse = _condensation && _condensation->signature == signature &&
               _condensation->is_von_mises == (model != Model::drucker_prager) &&
               _condensation->n == static_cast<int>(H.rows());
  if (!reuse) {
    auto cond = std::make_shared<PlasticityCondensation>();
    cond->signature = signature;
    cond->nc = nc;
    _condensation = cond;
  } else
    _condensation->free_contacts();
  auto cond = _condensation;
  cond->n_interactions = indexSet.size();
  cond->m_size = m_size;
  cond->p_cols = p_cols;
  cond->k_cols = k_cols;
  cond->nk = static_cast<int>(k_cols.size());
  cond->k_dim = k_dim;
  cond->mu.clear();
  for (const auto& c : contacts) cond->mu.push_back(c.mu);
  if (nc == 0) {
    if (cond->nk > 0)
      THROW_EXCEPTION(
          "fem::nonsmooth_formulations::Plasticity: contacts without plasticity "
          "interactions: use GlobalFrictionContact");
    return;
  }
  if (reuse) {
    if (cond->nk > 0) assemble_contacts();
    return;
  }

  // --- Global problem W x = q + H z, y = H^T x + b
  SpMat W = to_eigen(_W->numericsMatrix().get());
  SpMat Hp = columns(H, p_cols);
  int n = static_cast<int>(W.rows());
  cond->n = n;
  int p_size = 3 * nc;

  // rows of x touched by the plasticity interactions (constrained stresses) and the others
  std::vector<char> constrained(static_cast<size_t>(n), 0);
  for (int j = 0; j < Hp.outerSize(); ++j)
    for (SpMat::InnerIterator it(Hp, j); it; ++it)
      if (it.value() != 0.0) constrained[static_cast<size_t>(it.row())] = 1;
  std::vector<int> c_idx, r_idx;
  for (int i = 0; i < n; i++)
    (constrained[static_cast<size_t>(i)] ? c_idx : r_idx).push_back(i);
  if (static_cast<int>(c_idx.size()) != p_size)
    THROW_EXCEPTION(
        "fem::nonsmooth_formulations::Plasticity: the plasticity interactions must constrain "
        "as many unknowns as their dimension (one interaction per stress block): " +
        std::to_string(c_idx.size()) + " constrained unknowns for " + std::to_string(p_size) +
        " interaction components");

  SpMat& Pc = cond->Pc;
  SpMat& Pr = cond->Pr;
  Pc = selection(c_idx, n);
  Pr = selection(r_idx, n);
  SpMat Wcc = Pc * W * Pc.transpose();
  cond->Wcr = Pc * W * Pr.transpose();
  cond->Wrc = Pr * W * Pc.transpose();
  SpMat Wrr = Pr * W * Pr.transpose();
  SpMat Hc = Pc * Hp;

  // --- Schur complement on the constrained stresses
  cond->diagonal_rr = is_invertible_diagonal(Wrr);
  if (cond->diagonal_rr) {
    cond->dinv = Wrr.diagonal().cwiseInverse();
    cond->Wrr_inv_Wrc = cond->dinv.asDiagonal() * cond->Wrc;
  } else if (Wrr.rows() > 0) {
    cond->lu_rr.compute(Wrr);
    if (cond->lu_rr.info() != Eigen::Success)
      THROW_EXCEPTION("fem::nonsmooth_formulations::Plasticity: LU of W_rr failed");
    cond->Wrr_inv_Wrc = cond->lu_rr.solve(cond->Wrc);
  } else {
    cond->Wrr_inv_Wrc = SpMat(0, p_size);
  }
  SpMat Wred = Wcc - cond->Wcr * cond->Wrr_inv_Wrc;

  // --- Change of variables x_c = Hc^{-T} (y - b)
  cond->Hc_inv = block_inverse(Hc);
  cond->Hc_inv_t = cond->Hc_inv.transpose();
  SpMat& Mp = cond->Mp;
  Mp = cond->Hc_inv * Wred * cond->Hc_inv_t;
  Mp.prune(0.0);

  // --- numerics problem 0 in Mp y + qp + N_K(y), y in Mandel coordinates
  cond->nm = to_numerics(Mp);
  set_schur_structure(*cond, Wrr, Wcc);
  for (const auto& c : cones) {
    cond->sigma_y.push_back(c.sigma_y);
    cond->eta.push_back(c.eta);
    cond->theta.push_back(c.theta);
    cond->cohesion.push_back(c.cohesion);
  }
  bool has_cohesion = std::any_of(cond->cohesion.begin(), cond->cohesion.end(),
                                  [](double c) { return c != 0.0; });
  cond->qp = Vec::Zero(p_size);
  auto& von_mises = cond->von_mises;
  auto& drucker_prager = cond->drucker_prager;
  auto& problem = cond->problem;
  problem.dimension = 3;
  problem.numberOfCones = nc;
  problem.M = cond->nm;
  problem.q = cond->qp.data();
  cond->is_von_mises = (model == Model::von_mises);
  if (model == Model::von_mises) {
    von_mises.sigma_y = cond->sigma_y.data();
    von_mises.hypothesis =
        (hypothesis == siconos::modeling::VonMisesPlasticityNSL::Hypothesis::plane_stress)
            ? PLASTICITY_VONMISES_PLANE_STRESS
            : PLASTICITY_VONMISES_PLANE_STRAIN;
    problem.model_type = PLASTICITY_MODEL_VON_MISES;
    problem.model.von_mises = &von_mises;
  } else {
    drucker_prager.eta = cond->eta.data();
    drucker_prager.theta = cond->theta.data();
    drucker_prager.cohesion = has_cohesion ? cond->cohesion.data() : nullptr;
    problem.model_type = PLASTICITY_MODEL_DRUCKER_PRAGER;
    problem.model.drucker_prager = &drucker_prager;
  }
  problem.stress_coordinates = PLASTICITY_STRESS_COORDINATES_CARTESIAN_MANDEL;
  problem.schur = cond->nm_A ? &cond->schur : nullptr;
  if (cond->nk > 0) assemble_contacts();
}

void siconos::mechanics::fem::nonsmooth_formulations::Plasticity::assemble_contacts() {
  auto& cond = *_condensation;
  int nk = cond.nk, np = 3 * cond.nc;
  SpMat H = to_eigen(_H->numericsMatrix().get());
  SpMat Hk = columns(H, cond.k_cols);
  if ((cond.Pc * Hk).norm() != 0.0)
    THROW_EXCEPTION(
        "fem::nonsmooth_formulations::Plasticity: the contacts must not act on the "
        "constrained stresses");
  cond.Hkr = cond.Pr * Hk;
  cond.X = cond.Wrr_solve(cond.Hkr);
  SpMat Hkr_t = cond.Hkr.transpose();
  SpMat A = Hkr_t * cond.X;
  cond.Bkp = Hkr_t * cond.Wrr_inv_Wrc * cond.Hc_inv_t;
  SpMat G = cond.Hc_inv * cond.Wcr * cond.X;

  // M = [A, -Bkp; G, Mp], unknowns [r; y], outputs [u; z_p]
  std::vector<Eigen::Triplet<double, int>> t;
  auto add = [&t](const SpMat& B, int r0, int c0, double s) {
    for (int j = 0; j < B.outerSize(); ++j)
      for (SpMat::InnerIterator it(B, j); it; ++it)
        if (it.value() != 0.0)
          t.emplace_back(r0 + static_cast<int>(it.row()), c0 + j, s * it.value());
  };
  add(A, 0, 0, 1.0);
  add(cond.Bkp, 0, nk, -1.0);
  add(G, nk, 0, 1.0);
  add(cond.Mp, nk, nk, 1.0);
  SpMat Mm(nk + np, nk + np);
  Mm.setFromTriplets(t.begin(), t.end());
  cond.nm_mixed = to_numerics(Mm);
  cond.q_mixed = Vec::Zero(nk + np);

  MixedProblem* mixed = mixedProblem_new_with_data(2, cond.nm_mixed, cond.q_mixed.data());
  cond.mixed = mixed;
  int n_contacts = nk / cond.k_dim;
  if (cond.k_dim == 2) {
    mixedProblem_set_block(mixed, 0, 0, 2, n_contacts, MIXED_MODEL_FRICTION_2D);
    mixedProblem_set_friction2d_params(mixed, 0, cond.mu.data());
  } else {
    mixedProblem_set_block(mixed, 0, 0, 3, n_contacts, MIXED_MODEL_FRICTION_3D);
    mixedProblem_set_friction3d_params(mixed, 0, cond.mu.data());
  }
  if (cond.is_von_mises) {
    mixedProblem_set_block(mixed, 1, nk, 3, cond.nc, MIXED_MODEL_VON_MISES);
    mixedProblem_set_vonmises_params(mixed, 1, cond.sigma_y.data());
    mixedProblem_set_vonmises_hypothesis(mixed, 1, cond.von_mises.hypothesis);
  } else {
    mixedProblem_set_block(mixed, 1, nk, 3, cond.nc, MIXED_MODEL_DRUCKER_PRAGER);
    mixedProblem_set_druckerprager_params(mixed, 1, cond.eta.data(), cond.theta.data());
    if (cond.drucker_prager.cohesion)
      mixedProblem_set_druckerprager_cohesion(mixed, 1, cond.cohesion.data());
  }
  mixedProblem_set_stress_coordinates(mixed, 1,
                                      PLASTICITY_STRESS_COORDINATES_CARTESIAN_MANDEL);
}

/* write the numerics problem of the current step if asked (setProblemDump) */
static void dump_problem(const std::string& prefix, const std::vector<unsigned int>& steps,
                         unsigned int n_compute, PlasticityProblem* plasticity,
                         MixedProblem* mixed) {
  if (prefix.empty() ||
      (!steps.empty() && std::find(steps.begin(), steps.end(), n_compute) == steps.end()))
    return;
  std::string filename = prefix + "_" + std::to_string(n_compute) + ".dat";
  FILE* file = fopen(filename.c_str(), "w");
  if (!file)
    THROW_EXCEPTION("fem::nonsmooth_formulations::Plasticity: cannot open " + filename);
  if (mixed)
    mixedProblem_printInFile(mixed, file);
  else
    plasticity_printInFile(plasticity, file);
  fclose(file);
}

int siconos::mechanics::fem::nonsmooth_formulations::Plasticity::solve_condensed() {
  auto& cond = *_condensation;
  int m_size = cond.m_size;
  if (cond.nc == 0) {
    _globalVelocities->setZero();
    return 0;
  }
  // right-hand sides of the step: q_tilde = q_c - W_cr W_rr^{-1} q_r, q_p = -M_p b - H_c^{-1}
  // q_tilde
  Vec q = *_q;
  Vec b = _b->head(m_size);
  Vec qc = cond.Pc * q, qr = cond.Pr * q;
  Vec Wrr_inv_qr = cond.Wrr_solve(qr);
  Vec qt = qc - cond.Wcr * Wrr_inv_qr;
  cond.qp = -(cond.Mp * b) - cond.Hc_inv * qt;
  auto& problem = cond.problem;
  problem.q = cond.qp.data();

  _n_compute++;
  dump_problem(_dump_prefix, _dump_steps, _n_compute, &problem, nullptr);

  // warm start with the previous y (_w_previous: _w is reset by the kernel at each step)
  Vec y = (static_cast<int>(_w_previous.size()) == m_size)
              ? Vec(Eigen::Map<const Vec>(_w_previous.data(), m_size))
              : Vec::Zero(m_size);
  Vec z = Vec::Zero(m_size);
  int info = plasticity_2d_driver(&problem, y.data(), z.data(), &*_numerics_solver_options);

  // --- back to the global unknowns: x_c = H_c^{-T} (y - b), x_r = W_rr^{-1}(q_r - W_rc x_c)
  Vec xc = cond.Hc_inv_t * (y - b);
  Vec xr = Wrr_inv_qr - cond.Wrr_inv_Wrc * xc;
  Vec x = cond.Pc.transpose() * xc + cond.Pr.transpose() * xr;
  int n = cond.n;
  if (_globalVelocities->size() != n) _globalVelocities->resize(n);
  *_globalVelocities = x;
  _z->resize(m_size);
  *_z = z;
  _w->resize(m_size);
  *_w = y;
  _w_previous.assign(y.data(), y.data() + m_size);

  return info;
}

int siconos::mechanics::fem::nonsmooth_formulations::Plasticity::solve_mixed() {
  auto& cond = *_condensation;
  int m_size = cond.m_size, nk = cond.nk, np = 3 * cond.nc;
  Vec q = *_q;
  Vec b = _b->head(m_size);
  Vec bp(np), bk(nk);
  for (int i = 0; i < np; i++) bp(i) = b(cond.p_cols[static_cast<size_t>(i)]);
  for (int i = 0; i < nk; i++) bk(i) = b(cond.k_cols[static_cast<size_t>(i)]);
  Vec qc = cond.Pc * q, qr = cond.Pr * q;
  Vec Wrr_inv_qr = cond.Wrr_solve(qr);
  Vec qt = qc - cond.Wcr * Wrr_inv_qr;
  // q_k = H_kr^T W_rr^-1 q_r + H_kr^T W_rr^-1 W_rc H_c^-T b_p + b_k, q_p = -M_p b_p - H_c^-1
  // qt
  cond.q_mixed.head(nk) = cond.Hkr.transpose() * Wrr_inv_qr + cond.Bkp * bp + bk;
  cond.q_mixed.tail(np) = -(cond.Mp * bp) - cond.Hc_inv * qt;
  cond.mixed->q = cond.q_mixed.data();

  _n_compute++;
  dump_problem(_dump_prefix, _dump_steps, _n_compute, nullptr, cond.mixed);

  // warm start: previous reactions (z) and stresses (w, kept in _w_previous: _w is reset by
  // the kernel at each step) when the sizes match
  Vec zm = Vec::Zero(nk + np), wm = Vec::Zero(nk + np);
  if (_z->size() == m_size && static_cast<int>(_w_previous.size()) == m_size) {
    for (int i = 0; i < nk; i++) zm(i) = (*_z)(cond.k_cols[static_cast<size_t>(i)]);
    for (int i = 0; i < np; i++) zm(nk + i) = _w_previous[cond.p_cols[static_cast<size_t>(i)]];
  }
  auto& options = *_mixed_solver_options;
  options.dparam[SICONOS_MIXED_DPARAM_TOL] =
      _numerics_solver_options->dparam[SICONOS_DPARAM_TOL];
  options.iparam[SICONOS_MIXED_IPARAM_MAX_ITER] =
      _numerics_solver_options->iparam[SICONOS_IPARAM_MAX_ITER];
  int info = mixedProblem_driver(cond.mixed, zm.data(), wm.data(), &options);
  // iterations and error reported through numericsSolverOptions() (kernel warnings)
  _numerics_solver_options->iparam[SICONOS_IPARAM_ITER_DONE] =
      options.iparam[SICONOS_MIXED_IPARAM_ITER_DONE];
  _numerics_solver_options->dparam[SICONOS_DPARAM_RESIDU] =
      options.dparam[SICONOS_MIXED_DPARAM_RESIDU];

  // --- back to the global unknowns: x_c = H_c^{-T} (y - b_p),
  // x_r = W_rr^{-1}(q_r + H_kr r - W_rc x_c)
  Vec r = zm.head(nk), y = zm.tail(np);
  Vec xc = cond.Hc_inv_t * (y - bp);
  Vec xr = Wrr_inv_qr + cond.X * r - cond.Wrr_inv_Wrc * xc;
  Vec x = cond.Pc.transpose() * xc + cond.Pr.transpose() * xr;
  if (_globalVelocities->size() != cond.n) _globalVelocities->resize(cond.n);
  *_globalVelocities = x;
  // z: contact reactions and plastic multipliers; w: local velocities and stresses
  _z->resize(m_size);
  _w->resize(m_size);
  for (int i = 0; i < nk; i++) {
    (*_z)(cond.k_cols[static_cast<size_t>(i)]) = r(i);
    (*_w)(cond.k_cols[static_cast<size_t>(i)]) = wm(i);
  }
  for (int i = 0; i < np; i++) {
    (*_z)(cond.p_cols[static_cast<size_t>(i)]) = wm(nk + i);
    (*_w)(cond.p_cols[static_cast<size_t>(i)]) = y(i);
  }
  _w_previous.assign(_w->data(), _w->data() + m_size);
  return info;
}
