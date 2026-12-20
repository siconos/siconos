// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "CvodeOSI.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <exception>
#include <iostream>
#include <limits>
#include <string>

#include "BlockVector.hpp"
#include "EventDriven.hpp"
#include "Interaction.hpp"
#include "LagrangianDS.hpp"
#include "LagrangianR.hpp"  // for LagrangianR::p2
#include "LagrangianRheonomousR.hpp"
#include "LagrangianScleronomousR.hpp"
#include "LagrangianSparseDS.hpp"
#include "NewtonImpactNSL.hpp"  // For the visitor
#include "OneStepNSProblem.hpp"
#include "Relation.hpp"
#include "SecondOrderDS.hpp"
#include "SiconosAlgebraAddons.hpp"
#include "SiconosException.hpp"
#include "SiconosMatrix.hpp"
#include "SiconosVector.hpp"
#include "Tools.hpp"

// #define DEBUG_NOCOLOR
// #define DEBUG_STDOUT
// #define DEBUG_MESSAGES
#include "siconos_debug.h"

#if defined(SICONOS_HAS_SUNDIALS)
#include <cvode/cvode.h>
#include <nvector/nvector_serial.h>
#include <sundials/sundials_config.h>
#include <sundials/sundials_context.h>

// CvodeOSI needs SUNDIALS >= 6 (SUNContext), in double precision (the default).
#if !defined(SUNDIALS_DOUBLE_PRECISION)
#error "CvodeOSI: SUNDIALS must be built in double precision"
#endif
#include <sunlinsol/sunlinsol_dense.h>
#include <sunmatrix/sunmatrix_dense.h>
#include <sunnonlinsol/sunnonlinsol_fixedpoint.h>
#endif

namespace siconos::integrators {

#if defined(SICONOS_HAS_SUNDIALS)

struct CvodeOSI::Solver {
  SUNContext context{nullptr};
  void* memory{nullptr};
  N_Vector y{nullptr};
  N_Vector atol{nullptr};
  SUNMatrix jacobian{nullptr};
  SUNLinearSolver linearSolver{nullptr};
  SUNNonlinearSolver nonlinearSolver{nullptr};
  // counters of CVODE since the last (re)initialization
  long nst{0};
  long nfe{0};
  long nge{0};
  // CV_TOO_CLOSE at the first call after a (re)initialization: no step done, the next call
  // must reinitialize from the state of the dynamical systems (changed by an event at tinit)
  bool restart_pending{false};

  Solver() = default;
  Solver(const Solver&) = delete;
  Solver& operator=(const Solver&) = delete;
  ~Solver() {
    if (memory) CVodeFree(&memory);  // before the solvers attached to it
    if (nonlinearSolver) SUNNonlinSolFree(nonlinearSolver);
    if (linearSolver) SUNLinSolFree(linearSolver);
    if (jacobian) SUNMatDestroy(jacobian);
    if (atol) N_VDestroy(atol);
    if (y) N_VDestroy(y);
    if (context) SUNContext_Free(&context);
  }
};

namespace {

// An exception thrown by Siconos in a callback must not cross the C code of CVODE: it is
// stored, the callback returns an unrecoverable error (-1), and it is rethrown when CVODE
// returns.
thread_local std::exception_ptr callback_error{nullptr};

// Right-hand side of x' = f(t, x), computed by EventDriven::computef.
int cvode_rhs(double t, N_Vector y, N_Vector ydot, void* user_data) {
  auto& osi = *static_cast<CvodeOSI*>(user_data);
  try {
    int n = static_cast<int>(N_VGetLength(y));
    double time = t;
    osi.f(&n, &time, N_VGetArrayPointer(y), N_VGetArrayPointer(ydot));
  } catch (...) {
    callback_error = std::current_exception();
    return -1;
  }
  return 0;
}

// Root functions g(t, x) (gaps of the open contacts, normal forces of the closed ones),
// computed by EventDriven::computeg.
int cvode_roots(double t, N_Vector y, double* gout, void* user_data) {
  auto& osi = *static_cast<CvodeOSI*>(user_data);
  try {
    int n = static_cast<int>(N_VGetLength(y));
    int ng = osi.numberOfRootFunctions();
    double time = t;
    osi.g(&n, &time, N_VGetArrayPointer(y), &ng, gout);
  } catch (...) {
    callback_error = std::current_exception();
    return -1;
  }
  return 0;
}

// Jacobian of f with respect to x (dense, column-major as SUNDenseMatrix), computed by
// the dynamical systems.
int cvode_jacobian(double t, N_Vector y, N_Vector /*fy*/, SUNMatrix J, void* user_data,
                   N_Vector /*tmp1*/, N_Vector /*tmp2*/, N_Vector /*tmp3*/) {
  auto& osi = *static_cast<CvodeOSI*>(user_data);
  try {
    int n = static_cast<int>(N_VGetLength(y));
    double time = t;
    // CVODE calls the Jacobian at a state where f has been evaluated, but not
    // necessarily last: set the state of the dynamical systems first.
    osi.fillXWork(static_cast<std::size_t>(n), N_VGetArrayPointer(y));
    osi.jacobianfx(&n, &time, N_VGetArrayPointer(y), SM_DATA_D(J));
  } catch (...) {
    callback_error = std::current_exception();
    return -1;
  }
  return 0;
}

std::string cvode_flag_name(long flag) {
  char* name = CVodeGetReturnFlagName(flag);
  std::string result(name ? name : "unknown");
  free(name);
  return result;
}

void check(int flag, const char* function) {
  if (flag < 0)
    THROW_EXCEPTION(std::string("CvodeOSI: ") + function + " failed (" +
                    cvode_flag_name(flag) + ")");
}

}  // namespace

#else

struct CvodeOSI::Solver {};

#endif

// ===== Coupling with EventDriven =====

void CvodeOSI::fillXWork(std::size_t sizeOfX, double* x) { _xWork->fill(sizeOfX, x); }

void CvodeOSI::computeRhs(double t) {
  DEBUG_BEGIN(
      "CvodeOSI::computeRhs(double t, "
      "DynamicalSystemsGraph& DSG0)\n")
  siconos::graphs::DynamicalSystemsGraph::VIterator dsi, dsend;
  for (std::tie(dsi, dsend) = _dynamicalSystemsGraph->vertices(); dsi != dsend; ++dsi) {
    if (!checkOSI(dsi)) continue;
    auto ds = _dynamicalSystemsGraph->bundle(*dsi);
    // compute standard rhs stored in the dynamical system
    ds->computeRhs(t);
    DEBUG_EXPR(std::cout << ds->rhs() << "\n";);
    /* This next line is a good protection  */
    assert(_dynamicalSystemsGraph->properties(*dsi).workVectors);
    auto& workVectors = *_dynamicalSystemsGraph->properties(*dsi).workVectors;
    if (auto lds = std::dynamic_pointer_cast<siconos::modeling::LagrangianDS>(ds)) {
      auto& free = *workVectors[CvodeOSI::FREE];
      // we assume that inverseMass and forces are updated after call of
      // ds->computeRhs(t);
      free = lds->totalForces();
      if (lds->LUMass()) {
        // lds->init_lu_mass();
        free = lds->LUMass()->solve(free);
      }
      DEBUG_EXPR(siconos::algebra::print(free););
    } else if (auto lds =
                   std::dynamic_pointer_cast<siconos::modeling::LagrangianSparseDS>(ds)) {
      auto& free = *workVectors[CvodeOSI::FREE];
      // we assume that inverseMass and forces are updated after call of
      // ds->computeRhs(t);
      free = lds->totalForces();
      if (lds->LUMass()) {
        // lds->init_lu_mass();
        free = lds->LUMass()->solve(free);
      }
      DEBUG_EXPR(siconos::algebra::print(free););
    }

    if (_extraAdditionalTerms) {
      auto dsgVD = _dynamicalSystemsGraph->descriptor(ds);
      _extraAdditionalTerms->addSmoothTerms(*_dynamicalSystemsGraph, dsgVD, t, *ds->rhs());
    }
  }
  DEBUG_END(
      "CvodeOSI::computeRhs(double t, "
      "DynamicalSystemsGraph& DSG0)\n")
}

void CvodeOSI::computeJacobianRhs(double t, siconos::graphs::DynamicalSystemsGraph& DSG0) {
  siconos::graphs::DynamicalSystemsGraph::VIterator dsi, dsend;
  for (std::tie(dsi, dsend) = _dynamicalSystemsGraph->vertices(); dsi != dsend; ++dsi) {
    if (!checkOSI(dsi)) continue;
    auto ds = _dynamicalSystemsGraph->bundle(*dsi);
    ds->computeJacobianRhsOver_x(t);
    if (_extraAdditionalTerms) {
      auto dsgVD = DSG0.descriptor(ds);
      _extraAdditionalTerms->addJacobianRhsContribution(DSG0, dsgVD, t,
                                                        ds->jacobianRhsOver_x_readwrite());
    }
  }
}

void CvodeOSI::f(int* sizeOfX, double* time, double* x, double* xdot) {
  std::static_pointer_cast<siconos::simulation::EventDriven>(simulation())
      ->computef(*this, sizeOfX, time, x, xdot);
}

void CvodeOSI::g(int* nEq, double* time, double* x, int* ng, double* gOut) {
  std::static_pointer_cast<siconos::simulation::EventDriven>(simulation())
      ->computeg(shared_from_this(), nEq, time, x, ng, gOut);
}

void CvodeOSI::jacobianfx(int* sizeOfX, double* time, double* x, double* jacob) {
  std::static_pointer_cast<siconos::simulation::EventDriven>(simulation())
      ->computeJacobianfx(*this, sizeOfX, time, x, jacob);
}

void CvodeOSI::initializeWorkVectorsForDS(
    double t, std::shared_ptr<siconos::modeling::DynamicalSystem> ds) {
  DEBUG_BEGIN(
      "CvodeOSI::initializeWorkVectorsForDS( double t, "
      "std::shared_ptr<siconos::modeling::DynamicalSystem> ds)\n");
  // Get work buffers from the graph
  auto& ds_work_vectors = *_initializeDSWorkVectors(ds);

  ds->initRhs(t);  // This will create p[2] and other required vectors/buffers
  // TODO FP: use buffer in graph for xWork?
  if (!_xWork) _xWork = std::make_shared<siconos::algebra::BlockVector>();

  if (auto lds = std::dynamic_pointer_cast<siconos::modeling::LagrangianDS>(ds)) {
    _xWork->insertPtr(lds->q());
    _xWork->insertPtr(lds->velocity());
    ds_work_vectors.resize(CvodeOSI::WORK_LENGTH);
    ds_work_vectors[CvodeOSI::FREE] =
        std::make_shared<siconos::algebra::SiconosVector>(lds->dimension());
  } else if (auto lds = std::dynamic_pointer_cast<siconos::modeling::LagrangianSparseDS>(ds)) {
    _xWork->insertPtr(lds->q());
    _xWork->insertPtr(lds->velocity());
    ds_work_vectors.resize(CvodeOSI::WORK_LENGTH);
    ds_work_vectors[CvodeOSI::FREE] =
        std::make_shared<siconos::algebra::SiconosVector>(lds->dimension());
  } else {
    _xWork->insertPtr(ds->x());
  }
  ds->swapInMemory();

  // number of equations: size of the state of all the DS of the OSI
  _neq = static_cast<int>(_xWork->size());
  computeRhs(t);

  DEBUG_END(
      "CvodeOSI::initializeWorkVectorsForDS( double t, "
      "std::shared_ptr<siconos::modeling::DynamicalSystem> ds)\n");
}

void CvodeOSI::initializeWorkVectorsForInteraction(
    siconos::modeling::Interaction& inter, siconos::graphs::InteractionProperties& interProp,
    siconos::graphs::DynamicalSystemsGraph& DSG) {
  auto ds1 = interProp.source;
  auto ds2 = interProp.target;
  assert(ds1);
  assert(ds2);

  if (!interProp.workVectors) {
    interProp.workVectors = std::make_shared<siconos::algebra::blocks::SharedVector>(
        CvodeOSI::WORK_INTERACTION_LENGTH);
  }

  if (!interProp.workBlockVectors) {
    interProp.workBlockVectors =
        std::make_shared<std::vector<std::shared_ptr<siconos::algebra::BlockVector>>>();
    interProp.workBlockVectors->resize(CvodeOSI::BLOCK_WORK_LENGTH);
  }

  auto& inter_work = *interProp.workVectors;
  auto& inter_work_block = *interProp.workBlockVectors;

  auto& relation = *inter.relation();
  auto relationType = relation.getType();

  inter_work[CvodeOSI::OSNSP_RHS] =
      std::make_shared<siconos::algebra::SiconosVector>(inter.dimension());

  auto& nslaw = *inter.nonSmoothLaw();

  auto nslType = siconos::types::type_value(nslaw);

  if (nslType == siconos::modeling::Type::NewtonImpactNSL ||
      nslType == siconos::modeling::Type::MultipleImpactNSL) {
    _levelMinForOutput = 0;
    _levelMaxForOutput = 2;
    _levelMinForInput = 1;
    _levelMaxForInput = 2;
  } else if (nslType == siconos::modeling::Type::NewtonImpactFrictionNSL) {
    _levelMinForOutput = 0;
    _levelMaxForOutput = 4;
    _levelMinForInput = 1;
    _levelMaxForInput = 2;
    THROW_EXCEPTION(
        "CvodeOSI::initializeWorkVectorsForInteraction  "
        "not yet "
        "implemented for nonsmooth law of type NewtonImpactFrictionNSL");
  } else
    THROW_EXCEPTION(
        "CvodeOSI::initializeWorkVectorsForInteraction "
        "not yet "
        "implemented  for this type of nonsmoothlaw");

  // Check if interations levels (i.e. y and lambda sizes) are compliant with
  // the current osi.
  _check_and_update_interaction_levels(inter);
  // Initialize/allocate memory buffers in interaction.
  inter.initializeMemory(_steps);

  /* allocate and set work vectors for the osi */

  if (!(checkOSI(DSG.descriptor(ds1)) && checkOSI(DSG.descriptor(ds2)))) {
    THROW_EXCEPTION(
        "CvodeOSI::initializeWorkVectorsForInteraction. "
        "The "
        "implementation is not correct for two different OSI for one "
        "interaction");
  }

  auto& workVds1 = *DSG.properties(DSG.descriptor(ds1)).workVectors;

  if (relationType == siconos::modeling::RelationType::Lagrangian) {
    auto& lds = *std::static_pointer_cast<siconos::modeling::SecondOrderDS>(ds1);
    inter_work_block[CvodeOSI::xfree] = std::make_shared<siconos::algebra::BlockVector>();
    inter_work_block[CvodeOSI::xfree]->insertPtr(workVds1[CvodeOSI::FREE]);
    inter.append_to_dynamical_systems_variables(modeling::LagrangianR::ds_var::p2, 0,
                                                lds.p(2));
    inter.append_to_dynamical_systems_variables(modeling::LagrangianR::ds_var::q2, 0,
                                                lds.acceleration());

    if (ds1 != ds2) {
      auto& workVds2 = *DSG.properties(DSG.descriptor(ds2)).workVectors;
      inter_work_block[CvodeOSI::xfree]->insertPtr(workVds2[CvodeOSI::FREE]);
      auto& lds2 = *std::static_pointer_cast<siconos::modeling::SecondOrderDS>(ds2);
      inter.append_to_dynamical_systems_variables(modeling::LagrangianR::ds_var::p2, 1,
                                                  lds2.p(2));
      inter.append_to_dynamical_systems_variables(modeling::LagrangianR::ds_var::q2, 1,
                                                  lds2.acceleration());
    }
  }
}

void CvodeOSI::updateState(const unsigned int level) {
  // Compute all required (ie time-dependent) data for the DS of the OSI.
  siconos::graphs::DynamicalSystemsGraph::VIterator dsi, dsend;
  if (level == 1)  // ie impact case: compute velocity
  {
    for (std::tie(dsi, dsend) = _dynamicalSystemsGraph->vertices(); dsi != dsend; ++dsi) {
      if (!checkOSI(dsi)) continue;
      if (auto lds = std::static_pointer_cast<siconos::modeling::LagrangianDS>(
              _dynamicalSystemsGraph->bundle(*dsi)))

        lds->computePostImpactVelocity();
      else if (auto lds = std::static_pointer_cast<siconos::modeling::LagrangianSparseDS>(
                   _dynamicalSystemsGraph->bundle(*dsi)))
        lds->computePostImpactVelocity();
    }
  } else if (level == 2) {
    auto time = simulation()->nextTime();
    for (std::tie(dsi, dsend) = _dynamicalSystemsGraph->vertices(); dsi != dsend; ++dsi) {
      if (!checkOSI(dsi)) continue;
      {
        auto ds = _dynamicalSystemsGraph->bundle(*dsi);
        ds->update(time);
      }
    }
  } else
    THROW_EXCEPTION(
        "CvodeOSI::updateState(index), index is out of "
        "range. Index "
        "= " +
        std::to_string(level));
}

struct CvodeOSI::_NSLEffectOnFreeOutput : public siconos::modeling::nonsmooth_laws::Visitor {
  using siconos::modeling::nonsmooth_laws::Visitor::visit;

  siconos::nonsmooth_formulations::OneStepNSProblem& _osnsp;
  std::shared_ptr<siconos::modeling::Interaction> _inter{nullptr};
  siconos::graphs::InteractionProperties& _interProp;

  _NSLEffectOnFreeOutput(siconos::nonsmooth_formulations::OneStepNSProblem& p,
                         std::shared_ptr<siconos::modeling::Interaction> inter,
                         siconos::graphs::InteractionProperties& interProp)
      : _osnsp(p), _inter(inter), _interProp(interProp) {};

  _NSLEffectOnFreeOutput() = delete;
  _NSLEffectOnFreeOutput(const _NSLEffectOnFreeOutput&) = delete;
  _NSLEffectOnFreeOutput(const _NSLEffectOnFreeOutput&&) = delete;
  _NSLEffectOnFreeOutput& operator=(const _NSLEffectOnFreeOutput&) = delete;
  _NSLEffectOnFreeOutput& operator=(const _NSLEffectOnFreeOutput&&) = delete;

  void visit(const siconos::modeling::NewtonImpactNSL& nslaw) override {
    double e;
    e = nslaw.e();
    auto& osnsp_rhs = *(*_interProp.workVectors)[CvodeOSI::OSNSP_RHS];
    osnsp_rhs += e * _inter->y_k(_osnsp.inputOutputLevel());
  }

  // visit function added by Son (9/11/2010)
  void visit(const siconos::modeling::MultipleImpactNSL& nslaw) override {}

  // note : no NewtonImpactFrictionNSL
};

void CvodeOSI::computeFreeOutput(siconos::graphs::InteractionsGraph::VDescriptor& vertex_inter,
                                 siconos::nonsmooth_formulations::OneStepNSProblem* osnsp) {
  auto allOSNS = simulation()->oneStepNSProblems();
  auto indexSet = osnsp->simulation()->indexSet(osnsp->indexSetLevel());
  auto inter = indexSet->bundle(vertex_inter);
  const auto& ds_vars = inter->read_dynamical_systems_variables();
  auto& inter_work_block = *indexSet->properties(vertex_inter).workBlockVectors;

  // Get relation and non smooth law types
  auto relationType = inter->relation()->getType();
  auto relationSubType = inter->relation()->getSubType();
  unsigned int sizeY = inter->nonSmoothLaw()->size();

  auto mainInteraction = inter;
  std::shared_ptr<siconos::algebra::SiconosMatrix> C;
  //   std::shared_ptr<siconos::algebra::SiconosMatrix>  D;
  //   std::shared_ptr<siconos::algebra::SiconosMatrix>  F;
  auto& osnsp_rhs = *(*indexSet->properties(vertex_inter).workVectors)[CvodeOSI::OSNSP_RHS];

  std::shared_ptr<siconos::algebra::BlockVector> Xfree;

  // All of these values should be stored in the node corrseponding to the
  // Interactionwhen a CvodeOSI scheme is used.

  /* V.A. 10/10/2010
   * Following the type of OSNS  we need to retrieve the velocity or the
   * acceleration This tricks is not very nice but for the moment the OSNS do
   * not known if it is in accelaration of not
   */

  // auto  allOSNS  = simulation()->oneStepNSProblems();
  if (((*allOSNS)[siconos::simulation::SICONOS_OSNSP_ED_SMOOTH_ACC]).get() == osnsp) {
    if (relationType == siconos::modeling::RelationType::Lagrangian) {
      Xfree = inter_work_block[CvodeOSI::xfree];
      DEBUG_EXPR(siconos::algebra::print(*Xfree););
    }
    // else if  (relationType == siconos::modeling::RelationType::NewtonEuler)
    // {
    //   Xfree = inter->data(::FREE);
    // }
    assert(Xfree);
    //        std::cout << "Computeqblock Xfree (Gamma)========" << std::endl;
    //       siconos::algebra::print(*Xfree);
  } else if (((*allOSNS)[siconos::simulation::SICONOS_OSNSP_ED_IMPACT]).get() == osnsp) {
    Xfree = ds_vars[tools::enum_to_index(modeling::LagrangianR::ds_var::q1)];
    //        std::cout << "Computeqblock Xfree (Velocity)========" <<
    //        std::endl;
    //       siconos::algebra::print(*Xfree);
  } else
    THROW_EXCEPTION(" computeqBlock for Event Event-driven is wrong ");

  if (relationType == siconos::modeling::RelationType::Lagrangian) {
    auto lagr = std::static_pointer_cast<siconos::modeling::LagrangianR>(inter->relation());
    auto C = lagr->contactMatrix();
    assert(Xfree);
    siconos::algebra::matrixBlockVector_prod(C, *Xfree, osnsp_rhs, true);

    auto ID = std::make_shared<siconos::algebra::SiconosMatrix>(sizeY, sizeY);
    ID->setIdentity();

    // For the relation of type LagrangianRheonomousR
    if (relationSubType == siconos::modeling::RelationSubType::RheonomousR) {
      if (((*allOSNS)[siconos::simulation::SICONOS_OSNSP_ED_SMOOTH_ACC]).get() == osnsp) {
        THROW_EXCEPTION(
            "CvodeOSI::computeFreeOutput not yet "
            "implemented for LCP "
            "at acceleration level with LagrangianRheonomousR");
      } else if (((*allOSNS)[siconos::simulation::SICONOS_OSNSP_TS_VELOCITY]).get() == osnsp) {
        auto rheoR = std::static_pointer_cast<siconos::modeling::LagrangianRheonomousR>(
            inter->relation());

        rheoR->computedhdt(*ds_vars[tools::enum_to_index(modeling::LagrangianR::ds_var::q0)],
                           simulation()->getTkp1());
        osnsp_rhs += *ID * rheoR->dhdt();
      } else
        THROW_EXCEPTION(
            "CvodeOSI::computeFreeOutput not "
            "implemented for "
            "SICONOS_OSNSP ");
    }
    // For the relation of type LagrangianScleronomousR
    if (relationSubType == siconos::modeling::RelationSubType::ScleronomousR) {
      if (((*allOSNS)[siconos::simulation::SICONOS_OSNSP_ED_SMOOTH_ACC]).get() == osnsp) {
        auto scleR = std::static_pointer_cast<siconos::modeling::LagrangianScleronomousR>(
            inter->relation());
        scleR->computeContactMatrixDotV(simulation()->getTkp1(), *inter);
        osnsp_rhs += *ID * scleR->contactMatrixDotV();
      }
    }
  } else
    THROW_EXCEPTION(
        "CvodeOSI::computeFreeOutput not yet "
        "implemented for Relation "
        "of type " +
        std::to_string(
            static_cast<std::underlying_type<siconos::modeling::RelationType>::type>(
                relationType)));
  if (((*allOSNS)[siconos::simulation::SICONOS_OSNSP_ED_IMPACT]).get() == osnsp) {
    if (inter->relation()->getType() == siconos::modeling::RelationType::Lagrangian ||
        inter->relation()->getType() == siconos::modeling::RelationType::NewtonEuler) {
      _NSLEffectOnFreeOutput nslEffectOnFreeOutput(*osnsp, inter,
                                                   indexSet->properties(vertex_inter));

      inter->nonSmoothLaw()->accept(nslEffectOnFreeOutput);
    }
  }
}

CvodeOSI::CvodeOSI() : OneStepIntegrator(IntegratorType::CVODEOSI, 1, 0, 2, 1, 2) {
  _sizeMem = 2;
#if !defined(SICONOS_HAS_SUNDIALS)
  THROW_EXCEPTION(
      "CvodeOSI: Siconos was built without SUNDIALS. Configure Siconos with "
      "WITH_SUNDIALS=ON to use CvodeOSI.");
#endif
}

CvodeOSI::~CvodeOSI() noexcept = default;

void CvodeOSI::setMethod(Method method) {
  if (_solver)
    THROW_EXCEPTION("CvodeOSI::setMethod: the method must be set before the integration.");
  _method = method;
}

void CvodeOSI::setJacobian(Jacobian jacobian) {
  if (_solver)
    THROW_EXCEPTION("CvodeOSI::setJacobian: the Jacobian must be set before the integration.");
  _jacobian = jacobian;
}

void CvodeOSI::setTol(int newItol, std::vector<double>&& newRtol,
                      std::vector<double>&& newAtol) {
  _itol = newItol;
  _rtol = std::move(newRtol);
  _atol = std::move(newAtol);
}

void CvodeOSI::setTol(int newItol, double newRtol, double newAtol) {
  _itol = newItol;
  _rtol = {newRtol};
  _atol = {newAtol};
}

void CvodeOSI::setMaxNstep(int maxNumberSteps) { _maxSteps = maxNumberSteps; }

void CvodeOSI::setMinMaxStepSizes(double minStep, double maxStep) {
  _hmin = minStep;
  _hmax = maxStep;
}

void CvodeOSI::setMaxOrder(int maxorderNonStiff, int maxorderStiff) {
  _maxOrderAdams = maxorderNonStiff;
  _maxOrderBDF = maxorderStiff;
}

void CvodeOSI::initialize() {
  OneStepIntegrator::initialize();
  // number of root functions (one per component of the nonsmooth laws)
  auto sizeofg = std::static_pointer_cast<siconos::simulation::EventDriven>(simulation())
                     ->computeSizeOfg();
  assert(sizeofg <= std::numeric_limits<int>::max());
  _ng = static_cast<int>(sizeofg);
  // A new simulation (or a second initialization) starts a new CVODE problem.
  _solver.reset();
}

#if defined(SICONOS_HAS_SUNDIALS)

void CvodeOSI::createSolver(double t0) {
  const auto neq = static_cast<sunindextype>(_neq);
  const int ng = _ng;
  _solver = std::make_unique<Solver>();
  auto& s = *_solver;

#if SUNDIALS_VERSION_MAJOR >= 7
  check(SUNContext_Create(SUN_COMM_NULL, &s.context), "SUNContext_Create");
#else
  check(SUNContext_Create(nullptr, &s.context), "SUNContext_Create");
#endif
  s.y = N_VNew_Serial(neq, s.context);
  if (!s.y) THROW_EXCEPTION("CvodeOSI: N_VNew_Serial failed");
  const auto x0 = _xWork->toSiconosVector();
  std::copy(x0.data(), x0.data() + _neq, N_VGetArrayPointer(s.y));

  s.memory = CVodeCreate(_method == Method::BDF ? CV_BDF : CV_ADAMS, s.context);
  if (!s.memory) THROW_EXCEPTION("CvodeOSI: CVodeCreate failed");
  check(CVodeInit(s.memory, cvode_rhs, t0, s.y), "CVodeInit");
  check(CVodeSetUserData(s.memory, this), "CVodeSetUserData");

  // Tolerances (setTol): itol = 1 scalar rtol and atol, itol = 2 scalar rtol and one atol
  // per component. CVODE has no vector rtol (itol = 3, 4).
  const auto& rtol = _rtol;
  const auto& atol = _atol;
  const int itol = _itol;
  if (itol == 1) {
    check(CVodeSStolerances(s.memory, rtol[0], atol[0]), "CVodeSStolerances");
  } else if (itol == 2) {
    if (atol.size() != static_cast<std::size_t>(neq))
      THROW_EXCEPTION("CvodeOSI: itol = 2 needs one absolute tolerance per state component.");
    s.atol = N_VNew_Serial(neq, s.context);
    std::copy(atol.begin(), atol.end(), N_VGetArrayPointer(s.atol));
    check(CVodeSVtolerances(s.memory, rtol[0], s.atol), "CVodeSVtolerances");
  } else {
    THROW_EXCEPTION("CvodeOSI: itol = " + std::to_string(itol) +
                    " (one relative tolerance per component) is not supported by CVODE.");
  }

  if (_method == Method::ADAMS) {
    // Adams: fixed-point (functional) iterations, no Jacobian.
    s.nonlinearSolver = SUNNonlinSol_FixedPoint(s.y, 0, s.context);
    if (!s.nonlinearSolver) THROW_EXCEPTION("CvodeOSI: SUNNonlinSol_FixedPoint failed");
    check(CVodeSetNonlinearSolver(s.memory, s.nonlinearSolver), "CVodeSetNonlinearSolver");
  } else {
    // BDF: Newton iterations (CVODE default nonlinear solver), dense linear solver, Jacobian
    // of the dynamical systems or difference quotients (no Jacobian function).
    s.jacobian = SUNDenseMatrix(neq, neq, s.context);
    s.linearSolver = SUNLinSol_Dense(s.y, s.jacobian, s.context);
    if (!s.jacobian || !s.linearSolver)
      THROW_EXCEPTION("CvodeOSI: dense linear solver failed");
    check(CVodeSetLinearSolver(s.memory, s.linearSolver, s.jacobian), "CVodeSetLinearSolver");
    if (_jacobian == Jacobian::DYNAMICAL_SYSTEMS)
      check(CVodeSetJacFn(s.memory, cvode_jacobian), "CVodeSetJacFn");
  }

  if (ng > 0) check(CVodeRootInit(s.memory, ng, cvode_roots), "CVodeRootInit");

  if (_maxSteps != 0) check(CVodeSetMaxNumSteps(s.memory, _maxSteps), "CVodeSetMaxNumSteps");
  if (_hmin > 0.) check(CVodeSetMinStep(s.memory, _hmin), "CVodeSetMinStep");
  if (_hmax > 0.) check(CVodeSetMaxStep(s.memory, _hmax), "CVodeSetMaxStep");
  const int maxOrder = _method == Method::BDF ? _maxOrderBDF : _maxOrderAdams;
  if (maxOrder > 0) check(CVodeSetMaxOrd(s.memory, maxOrder), "CVodeSetMaxOrd");
}

void CvodeOSI::updateCounters() {
  auto& s = *_solver;
  long nst = 0, nfe = 0, nge = 0;
  CVodeGetNumSteps(s.memory, &nst);
  CVodeGetNumRhsEvals(s.memory, &nfe);
  CVodeGetNumGEvals(s.memory, &nge);
  // the counters of CVODE are reset by CVodeReInit: s.nst ... are their values at the
  // previous call since the last (re)initialization.
  _nst += nst - s.nst;
  _nfe += nfe - s.nfe;
  _nge += nge - s.nge;
  count_NST += static_cast<int>(nst - s.nst);
  count_NFE += static_cast<int>(nfe - s.nfe);
  s.nst = nst;
  s.nfe = nfe;
  s.nge = nge;
}

void CvodeOSI::integrate(double& tinit, double& tend, double& tout, int& ioparam) {
  bool restart = (ioparam == 1 || ioparam == 3 || (_solver && _solver->restart_pending));
  if (!_solver) {
    createSolver(tinit);
    restart = false;  // just initialized at tinit with the current state
    ++_nrestarts;
  } else if (restart) {
    auto& s = *_solver;
    const auto x = _xWork->toSiconosVector();
    std::copy(x.data(), x.data() + _neq, N_VGetArrayPointer(s.y));
    check(CVodeReInit(s.memory, tinit, s.y), "CVodeReInit");
    s.nst = s.nfe = s.nge = 0;
    s.restart_pending = false;
    ++_nrestarts;
  }
  auto& s = *_solver;

  // First call after a (re)initialization with tend within a few ulps of tinit (e.g. an
  // impact at the initial time): CVODE would fail with CV_TOO_CLOSE (same test as its
  // cvInitialSetup, done here to avoid its error message). No step, the state is unchanged
  // (LSODAR also returned at once when tout = t on its first call). The event processed at
  // tend may change the state: the next call reinitializes CVODE from the state of the
  // dynamical systems.
  const double tdist = std::abs(tend - tinit);
  const double tround =
      std::numeric_limits<double>::epsilon() * std::max(std::abs(tinit), std::abs(tend));
  if (s.nst == 0 && (tdist == 0. || tdist < 2. * tround)) {
    s.restart_pending = true;
    ioparam = 2;
    tout = tend;
    return;
  }

  double treached = tinit;
  callback_error = nullptr;
  int flag = CVode(s.memory, tend, s.y, &treached, CV_NORMAL);
  updateCounters();
  if (callback_error) {
    auto error = callback_error;
    callback_error = nullptr;
    std::rethrow_exception(error);
  }
  if (flag < 0) {
    std::cout << "CvodeOSI::integrate failed at t = " << treached << " ("
              << cvode_flag_name(flag) << ")\n"
              << " CV_TOO_MUCH_WORK: increase the maximum number of steps (setMaxNstep) "
                 "or the tolerances (setTol).\n"
              << " CV_TOO_MUCH_ACC: the tolerances are too small.\n"
              << " CV_ERR_FAILURE, CV_CONV_FAILURE: repeated error test or Newton "
                 "failures (tolerances, Jacobian, method).\n"
              << " CV_RHSFUNC_FAIL, CV_RTFUNC_FAIL: the right-hand side or the root "
                 "functions failed (see the message above).\n";
    THROW_EXCEPTION("CvodeOSI, integration failed (" + cvode_flag_name(flag) + ")");
  }

  // state of the dynamical systems at the time reached
  fillXWork(static_cast<std::size_t>(_neq), N_VGetArrayPointer(s.y));
  ioparam = (flag == CV_ROOT_RETURN) ? 3 : 2;
  tout = treached;
}

void CvodeOSI::display() const {
  OneStepIntegrator::display();
  std::cout << " --- > CvodeOSI specific values: \n";
  std::cout << "Method: "
            << (_method == Method::ADAMS ? "Adams, fixed-point iterations"
                : _jacobian == Jacobian::DYNAMICAL_SYSTEMS
                    ? "BDF, Newton iterations (Jacobian of the DS)"
                    : "BDF, Newton iterations (difference-quotient Jacobian)")
            << "\n";
  std::cout << "Number of equations: " << _neq << "\n";
  std::cout << "Number of root functions: " << _ng << "\n";
  std::cout << "rtol, atol[0], itol: " << _rtol[0] << ", " << _atol[0] << ", " << _itol
            << "\n";
  std::cout << "Steps, rhs evaluations, root evaluations, (re)starts: " << _nst << ", " << _nfe
            << ", " << _nge << ", " << _nrestarts << "\n";
  std::cout << "====================================\n";
}

#else

void CvodeOSI::createSolver(double) {}
void CvodeOSI::updateCounters() {}
void CvodeOSI::integrate(double&, double&, double&, int&) {
  THROW_EXCEPTION("CvodeOSI: Siconos was built without SUNDIALS.");
}
void CvodeOSI::display() const { OneStepIntegrator::display(); }

#endif

}  // namespace siconos::integrators
