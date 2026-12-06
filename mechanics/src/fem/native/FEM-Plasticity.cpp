// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "FEM-Plasticity.hpp"

#include <algorithm>
#include <array>
#include <cstdio>
#include <memory>
#include <string>
#include <vector>

#include "CSparseMatrix.h"
#include "DruckerPragerPlasticityNSL.hpp"
#include "GlobalMixedProblem.h"
#include "GlobalPlasticityProblem.h"
#include "Interaction.hpp"
#include "MixedProblem.h"
#include "MixedProblem_nsgs.h"
#include "MixedProblem_nsn.h"
#include "NewtonImpactFrictionNSL.hpp"
#include "NonSmoothDrivers.h"  // globalPlasticity_driver, globalMixedProblem_driver
#include "NumericsMatrix.h"
#include "OSNSMatrix.hpp"
#include "Simulation.hpp"
#include "SimulationGraphs.hpp"
#include "SolverOptions.h"
#include "StressLinearTIR.hpp"
#include "VonMisesPlasticityNSL.hpp"

namespace {
/* columns cols of H (NM_SPARSE) */
NumericsMatrix* select_columns(NumericsMatrix* H, const std::vector<int>& cols) {
  CSparseMatrix* csc = NM_csc(H);
  CS_INT nz = 0;
  for (int c : cols) nz += csc->p[c + 1] - csc->p[c];
  NumericsMatrix* nm = NM_create(NM_SPARSE, H->size0, static_cast<int>(cols.size()));
  NM_triplet_alloc(nm, std::max<CS_INT>(1, nz));
  for (size_t k = 0; k < cols.size(); k++)
    for (CS_INT p = csc->p[cols[k]]; p < csc->p[cols[k] + 1]; p++)
      NM_zentry(nm, static_cast<int>(csc->i[p]), static_cast<int>(k), csc->x[p], 0.0);
  return nm;
}
}  // namespace

/* Data of the numerics GlobalPlasticityProblem: the parameters of the interactions in the
   column order of the problem (contacts first, then the plasticity elements) and the
   problem, whose condensation (built by numerics at the first solve) is kept as long as
   the plasticity interactions are the same. */
struct siconos::mechanics::fem::nonsmooth_formulations::GlobalPlasticityData {
  size_t n_interactions = 0;
  int n = 0, m = 0, nk = 0, k_dim = 0, nc = 0;
  std::vector<const void*> signature;  // plasticity interactions, column order
  bool is_von_mises = true;
  std::vector<int> cols;            // column of H of each column of the problem
  std::vector<const void*> blocks;  // interaction of each block, problem order (contacts,
                                    // then plasticity elements)
  bool identity_order =
      true;  // no contact, cols = 0..m-1: the H of the kernel is the plasticity part
  NumericsMatrix* Hp = nullptr;  // plasticity columns of H (unless identity_order)
  NumericsMatrix* Hk = nullptr;  // contact columns of H
  std::vector<double> mu, sigma_y, eta, theta, cohesion;
  Plasticity_VonMises_model von_mises{};
  Plasticity_DruckerPrager_model drucker_prager{};
  GlobalPlasticityProblem problem{};                     // the plasticity elements
  GlobalMixedProblem* mixed = globalMixedProblem_new();  // + the contacts (data not owned)
  std::vector<double> b, z, y;                           // problem order

  void free_H() {
    if (Hp) NM_free(Hp);
    if (Hk) NM_free(Hk);
    Hp = Hk = nullptr;
  }
  ~GlobalPlasticityData() {
    globalMixedProblem_free(mixed);                 // its contact part only
    globalPlasticity_reset_condensation(&problem);  // W, H, q, b, model are not owned
    free_H();
  }
};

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

siconos::mechanics::fem::nonsmooth_formulations::Plasticity::~Plasticity() noexcept = default;

bool siconos::mechanics::fem::nonsmooth_formulations::Plasticity::preCompute(double time) {
  if (indexSetLevel() == siconos::internal::LEVELMAX) return false;
  auto& indexSet = *simulation()->indexSet(indexSetLevel());
  // full assembly (W, H, q, b) at the first call, when the interactions change or when there
  // are contacts (H and the active contacts change); afterwards only the right-hand sides
  // q and b. assemble() reuses the plasticity part of the condensation when possible.
  if (!_data || _data->n_interactions != indexSet.size() || _data->nk > 0) {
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
  int info = solve();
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
    const void* inter;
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
      contacts.push_back({position, dim, friction->mu(), inter.get()});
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

  NumericsMatrix* H = _H->numericsMatrix().get();
  NumericsMatrix* W = _W->numericsMatrix().get();
  if (H->size1 != m_size || H->size0 != W->size0)
    THROW_EXCEPTION("fem::nonsmooth_formulations::Plasticity: inconsistent sizes of W and H");

  // --- the condensation (numerics) is kept if the plasticity interactions are the same
  bool reuse = _data && _data->signature == signature &&
               _data->is_von_mises == (model != Model::drucker_prager) && _data->n == W->size0;
  if (!reuse) _data = std::make_shared<GlobalPlasticityData>();
  auto& d = *_data;
  d.signature = signature;
  d.n_interactions = indexSet.size();
  d.n = W->size0;
  d.m = m_size;
  d.nc = nc;
  d.nk = static_cast<int>(contacts.size());
  d.k_dim = k_dim;
  if (nc == 0) {
    if (d.nk > 0)
      THROW_EXCEPTION(
          "fem::nonsmooth_formulations::Plasticity: contacts without plasticity "
          "interactions: use GlobalFrictionContact");
    return;
  }
  d.cols = k_cols;
  d.cols.insert(d.cols.end(), p_cols.begin(), p_cols.end());
  d.blocks.clear();
  for (const auto& c : contacts) d.blocks.push_back(c.inter);
  for (const auto& c : cones) d.blocks.push_back(c.inter);
  d.identity_order = (d.nk == 0);
  for (int k = 0; k < m_size; k++)
    if (d.cols[static_cast<size_t>(k)] != k) d.identity_order = false;
  d.free_H();
  if (!d.identity_order) d.Hp = select_columns(H, p_cols);
  if (d.nk > 0) d.Hk = select_columns(H, k_cols);
  d.mu.clear();
  for (const auto& c : contacts) d.mu.push_back(c.mu);
  d.b.assign(static_cast<size_t>(m_size), 0.0);

  auto& problem = d.problem;
  problem.dimension = 3;
  problem.numberOfCones = nc;
  problem.W = W;
  problem.H = d.identity_order ? H : d.Hp;
  int mk = d.nk * k_dim;
  problem.b = d.b.data() + mk;
  GlobalMixedProblem* mixed = d.mixed;
  mixed->plasticity = &problem;
  mixed->numberOfContacts = d.nk;
  mixed->contactDimension = k_dim;
  mixed->Hk = d.Hk;
  mixed->bk = d.b.data();
  mixed->mu = d.mu.empty() ? nullptr : d.mu.data();
  if (reuse) return;  // same model parameters, condensation kept

  d.is_von_mises = (model != Model::drucker_prager);
  for (const auto& c : cones) {
    d.sigma_y.push_back(c.sigma_y);
    d.eta.push_back(c.eta);
    d.theta.push_back(c.theta);
    d.cohesion.push_back(c.cohesion);
  }
  bool has_cohesion =
      std::any_of(d.cohesion.begin(), d.cohesion.end(), [](double c) { return c != 0.0; });
  if (model == Model::von_mises) {
    d.von_mises.sigma_y = d.sigma_y.data();
    d.von_mises.hypothesis =
        (hypothesis == siconos::modeling::VonMisesPlasticityNSL::Hypothesis::plane_stress)
            ? PLASTICITY_VONMISES_PLANE_STRESS
            : PLASTICITY_VONMISES_PLANE_STRAIN;
    problem.model_type = PLASTICITY_MODEL_VON_MISES;
    problem.model.von_mises = &d.von_mises;
  } else {
    d.drucker_prager.eta = d.eta.data();
    d.drucker_prager.theta = d.theta.data();
    d.drucker_prager.cohesion = has_cohesion ? d.cohesion.data() : nullptr;
    problem.model_type = PLASTICITY_MODEL_DRUCKER_PRAGER;
    problem.model.drucker_prager = &d.drucker_prager;
  }
  problem.stress_coordinates = PLASTICITY_STRESS_COORDINATES_CARTESIAN_MANDEL;
}

/* write the numerics problem of the current step if asked (setProblemDump): the
 * GlobalPlasticityProblem without contacts, the GlobalMixedProblem with contacts */
static void dump_problem(const std::string& prefix, const std::vector<unsigned int>& steps,
                         unsigned int n_compute, GlobalMixedProblem* mixed) {
  if (prefix.empty() ||
      (!steps.empty() && std::find(steps.begin(), steps.end(), n_compute) == steps.end()))
    return;
  std::string filename = prefix + "_" + std::to_string(n_compute) + ".dat";
  int info = mixed->numberOfContacts > 0
                 ? globalMixedProblem_printInFilename(mixed, filename.c_str())
                 : globalPlasticity_printInFilename(mixed->plasticity, filename.c_str());
  if (info)
    THROW_EXCEPTION("fem::nonsmooth_formulations::Plasticity: cannot write " + filename);
}

int siconos::mechanics::fem::nonsmooth_formulations::Plasticity::solve() {
  auto& d = *_data;
  int m = d.m, nk = d.nk * d.k_dim;
  if (d.nc == 0) {
    _globalVelocities->setZero();
    return 0;
  }
  auto& problem = d.problem;
  problem.W = _W->numericsMatrix().get();
  if (d.identity_order) problem.H = _H->numericsMatrix().get();
  problem.q = _q->data();
  for (int k = 0; k < m; k++)
    d.b[static_cast<size_t>(k)] = (*_b)(d.cols[static_cast<size_t>(k)]);

  _n_compute++;
  dump_problem(_dump_prefix, _dump_steps, _n_compute, d.mixed);

  // warm start, per interaction (the columns of an interaction change when the active
  // contacts change): the previous contact reactions and stresses (_w is reset by the kernel
  // at each step); zero for a new interaction
  d.z.assign(static_cast<size_t>(m), 0.0);
  d.y.assign(static_cast<size_t>(m), 0.0);
  for (size_t b = 0, k = 0; b < d.blocks.size(); b++) {
    bool contact = static_cast<int>(b) < d.nk;
    size_t dim = contact ? static_cast<size_t>(d.k_dim) : 3;
    auto it = _warm_start.find(d.blocks[b]);
    if (it != _warm_start.end())
      for (size_t i = 0; i < dim; i++) (contact ? d.z : d.y)[k + i] = it->second[i];
    k += dim;
  }
  if (_globalVelocities->size() != d.n) _globalVelocities->resize(d.n);

  int info;
  if (nk == 0)
    info = globalPlasticity_driver(&problem, d.z.data(), d.y.data(), _globalVelocities->data(),
                                   &*_numerics_solver_options);
  else {
    auto& options = *_mixed_solver_options;
    options.dparam[SICONOS_MIXED_DPARAM_TOL] =
        _numerics_solver_options->dparam[SICONOS_DPARAM_TOL];
    options.iparam[SICONOS_MIXED_IPARAM_MAX_ITER] =
        _numerics_solver_options->iparam[SICONOS_IPARAM_MAX_ITER];
    info = globalMixedProblem_driver(d.mixed, d.z.data(), d.y.data(),
                                     _globalVelocities->data(), &options);
    // iterations and error reported through numericsSolverOptions() (kernel warnings)
    _numerics_solver_options->iparam[SICONOS_IPARAM_ITER_DONE] =
        options.iparam[SICONOS_MIXED_IPARAM_ITER_DONE];
    _numerics_solver_options->dparam[SICONOS_DPARAM_RESIDU] =
        options.dparam[SICONOS_MIXED_DPARAM_RESIDU];
  }

  // z: contact reactions and plastic multipliers; w: local velocities and stresses
  _z->resize(m);
  _w->resize(m);
  for (int k = 0; k < m; k++) {
    auto col = d.cols[static_cast<size_t>(k)];
    (*_z)(col) = d.z[static_cast<size_t>(k)];
    (*_w)(col) = d.y[static_cast<size_t>(k)];
  }
  _warm_start.clear();
  for (size_t b = 0, k = 0; b < d.blocks.size(); b++) {
    bool contact = static_cast<int>(b) < d.nk;
    size_t dim = contact ? static_cast<size_t>(d.k_dim) : 3;
    std::array<double, 3> v{0.0, 0.0, 0.0};
    for (size_t i = 0; i < dim; i++) v[i] = (contact ? d.z : d.y)[k + i];
    _warm_start[d.blocks[b]] = v;
    k += dim;
  }
  return info;
}
