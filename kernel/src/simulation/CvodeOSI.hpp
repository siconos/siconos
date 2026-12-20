// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*! \file
  CvodeOSI: event-driven integrator based on CVODE (SUNDIALS)
*/

#ifndef CvodeOSI_H
#define CvodeOSI_H

#include <memory>
#include <vector>

#include "OneStepIntegrator.hpp"
#include "SiconosConst.hpp"  // MACHINE_PREC

namespace siconos::integrators {

/**
   Event-driven one-step integrator based on CVODE (SUNDIALS, LLNL, BSD-3-Clause, >= 6.0).

   CvodeOSI integrates the smooth dynamics of an EventDriven simulation between two events
   and locates the next non-smooth event as a root of the g functions. It replaces
   LsodarOSI (odepack LSODAR, Fortran, removed): same coupling with EventDriven and same
   interface (setTol, ...).

   - state x: (q, v) for a Lagrangian DS, x otherwise, all the DS of the OSI stacked;
   - right-hand side f(t, x) (EventDriven::computef): LCP at acceleration level on the
     closed contacts, then x' = (v, M^{-1}(F + p[2]));
   - root functions g(t, x) (EventDriven::computeg): gap of the open contacts, normal
     force of the closed ones;
   - linear multistep method: Adams-Moulton (default, non-stiff problems) solved by
     fixed-point iterations, which need no Jacobian (as LSODAR, which starts with Adams
     and functional iterations), or BDF (stiff problems) solved by Newton iterations with
     a dense linear solver and the Jacobian of the dynamical systems or a
     difference-quotient Jacobian (setJacobian). LSODAR switched automatically between
     Adams and BDF; CVODE does not.
   - error control: rtol scalar and atol scalar (itol = 1) or one per state component
     (itol = 2), see setTol;
   - a root stops the integration at the time of the root (ioparam = 3);
   - after a non-smooth event (ioparam = 1 or 3 on input), CVODE restarts from the current
     state of the dynamical systems (CVodeReInit, order 1). Otherwise (ioparam = 2), the
     integration continues from the history of CVODE, so that a time-discretisation event
     does not restart the method;
   - a first call after a (re)start with tend within a few ulps of tinit (CV_TOO_CLOSE,
     e.g. an impact at the initial time) does no step and leaves the state unchanged; the
     next call restarts CVODE from the state of the dynamical systems (changed by the event).

   Requires Siconos configured with WITH_SUNDIALS=ON (default); the constructor throws
   otherwise. See docs/devel/EVENT_DRIVEN_INTEGRATORS.md.
*/
class CvodeOSI : public OneStepIntegrator {
 public:
  /** linear multistep method used by CVODE: Adams-Moulton with fixed-point iterations
   *  (non-stiff, default) or BDF with Newton iterations (stiff) */
  enum class Method { ADAMS, BDF };

  /** Jacobian of the right-hand side used by the Newton iterations (BDF): computed by
   *  the dynamical systems (computeJacobianRhsOver_x, default) or approximated by CVODE
   *  by difference quotients (when the DS or the additional terms provide none) */
  enum class Jacobian { DYNAMICAL_SYSTEMS, DIFFERENCE_QUOTIENT };

  enum CvodeOSI_ds_workVector_id { FREE, WORK_LENGTH };

  enum CvodeOSI_interaction_workVector_id { OSNSP_RHS, WORK_INTERACTION_LENGTH };

  enum CvodeOSI_interaction_workBlockVector_id { xfree, BLOCK_WORK_LENGTH };

  /** Counter: number of steps taken for the problem so far (all CvodeOSI). */
  inline static int count_NST = 0;

  /** Counter: number of right-hand side evaluations so far (all CvodeOSI). */
  inline static int count_NFE = 0;

  /** Default and only constructor */
  CvodeOSI();

  /** destructor (frees the CVODE memory) */
  ~CvodeOSI() noexcept override;

  CvodeOSI(const CvodeOSI&) = delete;
  CvodeOSI& operator=(const CvodeOSI&) = delete;

  /** set the linear multistep method (before the first integration step)
   *
   *  \param method ADAMS (default) or BDF
   */
  void setMethod(Method method);

  /** \return the linear multistep method */
  inline Method method() const { return _method; }

  /** set the Jacobian used by the Newton iterations of BDF (before the first step)
   *
   *  \param jacobian DYNAMICAL_SYSTEMS (default) or DIFFERENCE_QUOTIENT
   */
  void setJacobian(Jacobian jacobian);

  /** set itol, rtol and atol (tolerance parameters): the weight of the local error of
   *  component i is 1 / (rtol |x_i| + atol_i)
   *
   *  \param newItol 1: scalar rtol and atol, 2: scalar rtol and one atol per component
   *  \param newRtol rtol value (one value)
   *  \param newAtol atol values (one value if itol = 1, one per component if itol = 2)
   */
  void setTol(int newItol, std::vector<double>&& newRtol, std::vector<double>&& newAtol);

  /** set itol, rtol and atol (scalar tolerances)
   *
   *  \param newItol itol value (1)
   *  \param newRtol rtol value
   *  \param newAtol atol value
   */
  void setTol(int newItol, double newRtol, double newAtol);

  /** \return relative tolerance */
  inline const std::vector<double>& getRtol() const { return _rtol; }

  /** \return absolute tolerance */
  inline const std::vector<double>& getAtol() const { return _atol; }

  /** set the maximum number of internal steps for one call to integrate (CVODE default:
   *  500)
   *
   *  \param maxNumberSteps the maximum number of steps
   */
  void setMaxNstep(int maxNumberSteps);

  /** set the minimum and maximum step sizes (0: no bound)
   *
   *  \param minStep minimum step size
   *  \param maxStep maximum step size
   */
  void setMinMaxStepSizes(double minStep, double maxStep);

  /** set the maximum order of the methods (0: CVODE default, 12 for Adams, 5 for BDF)
   *
   *  \param maxorderNonStiff maximum order of the Adams method
   *  \param maxorderStiff maximum order of the BDF method
   */
  void setMaxOrder(int maxorderNonStiff, int maxorderStiff);

  /** \return the number of equations (size of the state of all the DS of the OSI) */
  inline int numberOfEquations() const { return _neq; }

  /** \return the number of root functions */
  inline int numberOfRootFunctions() const { return _ng; }

  /** fill the state of the DS of the OSI from an array
   *
   *  \param size size of x array
   *  \param array x array of double
   */
  void fillXWork(std::size_t size, double* array);

  /** compute rhs(t) for all dynamical systems in the set
   *
   *  \param t current time of simulation
   */
  void computeRhs(double t);

  /** compute jacobian of the rhs at time t for all dynamical systems in the set
   *
   *  \param t current time of simulation
   *  \param DSG0 the graph of DynamicalSystem
   */
  void computeJacobianRhs(double t, siconos::graphs::DynamicalSystemsGraph& DSG0);

  /** right-hand side x' = f(t, x) (EventDriven::computef) */
  void f(int* sizeOfX, double* time, double* x, double* xdot);

  /** root functions g(t, x) (EventDriven::computeg) */
  void g(int* nEq, double* time, double* x, int* ng, double* gOut);

  /** Jacobian of f with respect to x, column-major (EventDriven::computeJacobianfx) */
  void jacobianfx(int* sizeOfX, double* time, double* x, double* jacob);

  /** initialization of the integrator
   */
  void initialize() override;

  /** initialization of the work vectors and matrices (properties) related to
   *  one dynamical system on the graph and needed by the osi
   *
   *  \param t time of initialization
   *  \param ds the dynamical system
   */
  void initializeWorkVectorsForDS(
      double t, std::shared_ptr<siconos::modeling::DynamicalSystem> ds) override;

  /** initialization of the work vectors and matrices (properties) related to
   *  one interaction on the graph and needed by the osi
   *
   *  \param inter the interaction
   *  \param interProp the properties on the graph
   *  \param DSG the dynamical systems graph
   */
  void initializeWorkVectorsForInteraction(
      siconos::modeling::Interaction& inter, siconos::graphs::InteractionProperties& interProp,
      siconos::graphs::DynamicalSystemsGraph& DSG) override;

  /** get the number of index sets required for the simulation
   *
   *  \return unsigned int
   */
  unsigned int numberOfIndexSets() const override { return 3; };

  /** integrate the system, between tinit and tend, with possible stop at a root tout
   *
   *  \param tinit initial time
   *  \param tend end time
   *  \param tout real end time (tend, or the time of the first root found)
   *  \param ioparam in-out parameter, input: 1 or 3 to (re)start CVODE from the current
   *  state, 2 to continue. Output: 2 if no root was found, else 3.
   */
  void integrate(double& tinit, double& tend, double& tout, int& ioparam) override;

  /** update the state of the DynamicalSystems attached to this Integrator
   *
   *  \param level level of interest for the dynamics
   */
  void updateState(const unsigned int level) override;

  /** compute the current iteration (not used by an event-driven integrator)
   */
  void computeIteration() override { assert(0); };

  void prepareNewtonIteration(double) override { assert(0); };

  /** integrates the Interaction linked to this integrator, without taking
   *  non-smooth effects into account
   *
   *  \param vertex_descr descriptor vertex of the interaction graph
   *  \param osnsp pointer to OneStepNSProblem
   */
  void computeFreeOutput(siconos::graphs::InteractionsGraph::VDescriptor& vertex_descr,
                         siconos::nonsmooth_formulations::OneStepNSProblem* osnsp) override;

  /** return the workVector corresponding to the right hand side of the OneStepNonsmooth
   * problem */
  siconos::algebra::SiconosVector& osnsp_rhs(
      siconos::graphs::InteractionsGraph::VDescriptor& vertex_inter,
      siconos::graphs::InteractionsGraph& indexSet) override {
    return *(*indexSet.properties(vertex_inter).workVectors)[CvodeOSI::OSNSP_RHS];
  };

  /** print the data to the screen
   */
  void display() const override;

  /** \return the number of internal steps of CVODE since the beginning of the simulation */
  inline long numberOfSteps() const { return _nst; }

  /** \return the number of evaluations of the right-hand side since the beginning */
  inline long numberOfRhsEvaluations() const { return _nfe; }

  /** \return the number of evaluations of the root functions since the beginning */
  inline long numberOfRootEvaluations() const { return _nge; }

  /** \return the number of (re)starts of CVODE (one per non-smooth event, plus the first)
   */
  inline long numberOfRestarts() const { return _nrestarts; }

  /** \return the current number of rhs call (for all CvodeOSI) */
  auto count_rhs_call() const { return count_NFE; }

  /** \return the number of steps already done (for all CvodeOSI) */
  auto count_steps() const { return count_NST; }

  /** opaque CVODE data (SUNDIALS context, memory, vectors, linear solver) */
  struct Solver;

 private:
  ACCEPT_SERIALIZATION(CvodeOSI);

  static constexpr double ATOL_DEFAULT = 100 * siconos::internal::MACHINE_PREC;
  static constexpr double RTOL_DEFAULT = 10 * siconos::internal::MACHINE_PREC;

  /** create the CVODE memory and the linear solver, and apply the options */
  void createSolver(double t0);

  /** read the counters of CVODE and update the totals */
  void updateCounters();

  /** nslaw effects */
  struct _NSLEffectOnFreeOutput;
  friend struct _NSLEffectOnFreeOutput;

  /** state of all the DS of the OSI (q, v for second-order DS, x otherwise) */
  std::shared_ptr<siconos::algebra::BlockVector> _xWork{nullptr};

  /** number of equations, of root functions */
  int _neq{0};
  int _ng{0};

  /** tolerances: itol (1: scalar atol, 2: one atol per component), rtol, atol */
  int _itol{1};
  std::vector<double> _rtol = {RTOL_DEFAULT};
  std::vector<double> _atol = {ATOL_DEFAULT};

  std::unique_ptr<Solver> _solver;

  Method _method{Method::ADAMS};
  Jacobian _jacobian{Jacobian::DYNAMICAL_SYSTEMS};
  long _maxSteps{0};
  double _hmin{0.};
  double _hmax{0.};
  int _maxOrderAdams{0};
  int _maxOrderBDF{0};

  long _nst{0};
  long _nfe{0};
  long _nge{0};
  long _nrestarts{0};
};

}  // namespace siconos::integrators

#endif  // CvodeOSI_H
