// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*! \file
  Primal Fricton-Contact Non-Smooth Problem
*/
#ifndef GlobalFrictionContact_H
#define GlobalFrictionContact_H

#include <cstdint>
#include <string>

#include "FrictionContact_options.h"  // contains only enum. Ok.
#include "LinearOSNS.hpp"

struct GlobalFrictionContactProblem;
struct SolverOptions;

namespace siconos::nonsmooth_formulations {

/**
   Formalization and Resolution of a Friction-Contact Problem

   This class is devoted to the formalization and the resolution of
   primal friction contact problems defined by :

   \f[

   M velocity =  q + H reaction \\
   globalVelocities = H^T velocity + tildeGlobalVelocities
   \f]

   and \f$ globalVelocities, reaction \f$ belongs to the Coulomb friction law with unilateral
   contact.

   With:
   - \f$ M \in R^{n \times n } \f$  and \f$ q \in R^{n} \f$
   - \f$ globalVelocities \in R^{m} and \f$ reaction \in R^{m} \f$ the unknowns,
   - \f$ tildeGlobalVelocities \in R^{m} \f$ is the modified local velocity (\f$ e U_{N,k} \f$)
   - \f$ H \in R^{n \times m } \f$

   n is given by the DS graph (sum of all dynamical systems sizes)
   m is given by the Interaction graph (sum of all interactions sizes)

   The dimension of the problem (2D or 3D) is given by the variable contactProblemDim and the
   right Numerics driver will be called according to this value.

   \b Construction:
   - Constructor from data (inputs = Simulations*, id, shared_ptr<NonSmoothSolver>) - The
   solver is optional. Main functions:

   \b Main functions:
   - formalization of the problem: computes M,q using the set of "active" Interactions from the
   simulation and the interactionBlock-matrices saved in the field interactionBlocks.
   Functions: initialize(), computeInteractionBlock(), preCompute()
   - solving of the GlobalFrictionContact problem: function compute(), used to call solvers
   from Numerics through the frictionContact2D_driver() or frictionContact3D_driver() interface
   of Numerics.
   - post-treatment of data: set values of y/lambda variables of the active Interaction (ie
   Interactions) using ouput results from the solver (velocity,reaction); function
   postCompute().

   For details regarding the available options, see Nonsmooth problems formulations and
   available solvers in users' guide.


*/
class GlobalFrictionContact : public LinearOSNS {
 protected:
  // /** default constructor */
  // GlobalFrictionContact() = default;

  /** Pointer to function of the type used for drivers for GlobalFrictionContact problems in
   * Numerics */
  typedef int (*GFC3D_Driver)(GlobalFrictionContactProblem*, double*, double*, double*,
                              SolverOptions*);

 protected:
  ACCEPT_SERIALIZATION(GlobalFrictionContact);

  /** Type (dimension) of the contact problem (2D or 3D) */
  int _contactProblemDim = 3;

  /** size of the local problem to solve */
  siconos::algebra::Index _sizeGlobalOutput = 0;

  /** contains the vector globalVelocities of a GlobalFrictionContact system */
  std::shared_ptr<siconos::algebra::SiconosVector> _globalVelocities{nullptr};

  /** contains the impact contributions */
  std::shared_ptr<siconos::algebra::SiconosVector> _b{nullptr};

  /** friction coefficients */
  std::shared_ptr<std::vector<double>> _mu{nullptr};

  /** Pointer to the function used to call the Numerics driver to solve the problem */
  GFC3D_Driver _gfc_driver;

  /** update the rhs of the ns problem with nonsmooth laws contributions
   *
   *  @param indexSet set of active interactions
   */
  virtual void compute_nslaw_contribution(siconos::graphs::InteractionsGraph& indexSet);

  /** FCLIB dump of the problems (see setProblemDump): file prefix (empty: no dump) */
  std::string _fclib_dump_prefix{};
  /** dump only the problems solved in at least this number of iterations */
  int _fclib_dump_min_iterations{0};
  /** probability of dumping a problem that passes the other conditions */
  double _fclib_dump_probability{1.0};
  /** FCLIB title, description and mathematical information of the dumped problems */
  std::string _fclib_dump_title{}, _fclib_dump_description{}, _fclib_dump_math_info{};
  /** state of the pseudo-random generator (splitmix64) of the dump probability */
  std::uint64_t _fclib_dump_rng_state{0};
  /** number of dumped problems (the index in the file names) */
  unsigned int _fclib_dump_count{0};

  /** write the current problem, the guess (v0, u0, r0) and the computed solution in an
   *  FCLIB file when the dump conditions hold
   *
   *  \param v0 initial guess of the global velocities
   *  \param u0 initial guess of the local velocities
   *  \param r0 initial guess of the reactions
   */
  void dump_fclib_problem(const siconos::algebra::SiconosVector& v0,
                          const siconos::algebra::SiconosVector& u0,
                          const siconos::algebra::SiconosVector& r0);

 public:
  /** dump the problems solved by compute() in FCLIB files (requires Siconos built with
   *  WITH_FCLIB, else an exception is thrown)
   *
   *  Each problem with at least one contact, solved in at least min_iterations iterations
   *  (iparam[SICONOS_IPARAM_ITER_DONE] of the solver options) and drawn with the given
   *  probability, is written in prefix-ndof-<n>-nc-<nc>-<count>.hdf5: the problem (M, H, q,
   *  b, mu), the initial guess (the warm start (v, u, r) given to the solver) and the solution
   *  computed by the solver. An existing file of the same name is replaced.
   *
   *  \param prefix file prefix (directory included); empty to stop dumping
   *  \param min_iterations minimum number of iterations of the solver
   *  \param probability probability of dumping a problem passing the other conditions
   *  \param title FCLIB title
   *  \param description FCLIB description
   *  \param math_info FCLIB mathematical information
   *  \param seed seed of the pseudo-random draws (reproducible selection)
   */
  void setProblemDump(const std::string& prefix, int min_iterations = 0,
                      double probability = 1.0, const std::string& title = "",
                      const std::string& description = "", const std::string& math_info = "",
                      std::uint64_t seed = 0);

  /** \return the number of problems dumped so far */
  unsigned int problemDumpCount() const { return _fclib_dump_count; }

  /** constructor (solver id and dimension)
   *
   *  @param dimPb dimension (2D or 3D) of the friction-contact problem
   *  @param numericsSolverId id of the solver to be used, optional,
   *  default : SICONOS_GLOBAL_FRICTION_3D_NSGS
   */
  GlobalFrictionContact(int dimPb, int numericsSolverId = SICONOS_GLOBAL_FRICTION_3D_NSGS);

  /** constructor from a pre-defined solver options set
   *
   *  @param options the options set
   */
  GlobalFrictionContact(int dimPb, std::shared_ptr<SolverOptions> options);

  /** destructor
   */
  virtual ~GlobalFrictionContact() noexcept = default;

  /** get the type of GlobalFrictionContact problem (2D or 3D)
   *
   *  @return an int (2 or 3)
   */
  inline int getGlobalFrictionContactDim() const { return _contactProblemDim; }

  /** get dimension of the problem
   *
   *  @return an unsigned ing
   */
  inline size_t getGlobalSizeOutput() const { return _sizeGlobalOutput; }

  /** get globalVelocities
   *
   *  @return pointer on a siconos::algebra::SiconosVector
   */
  inline std::shared_ptr<siconos::algebra::SiconosVector> globalVelocities() const {
    return _globalVelocities;
  }

  /** \return the constant term b of the local velocities u = H^T v + b (impact laws) */
  inline std::shared_ptr<siconos::algebra::SiconosVector> b() const { return _b; }

  /** set globalVelocities to pointer newPtr
   *
   *  @param newPtr the new vector
   */
  inline void setGlobalVelocities(std::shared_ptr<siconos::algebra::SiconosVector> newPtr) {
    _globalVelocities = newPtr;
  }

  /** get a pointer to mu, the list of the friction coefficients
   *
   *  @return pointer on a std::vector<double>
   */
  inline std::shared_ptr<std::vector<double>> mu() const { return _mu; }

  /** get the value of the component number i of mu, the vector of the friction coefficients
   *
   *  @return the friction coefficient for the ith contact
   */
  inline double getMu(unsigned int i) const { return (*_mu)[i]; }

  // --- Others functions ---

  /** Memory allocation or resizing for z,w,q,b, globalVelocities */
  void initVectorsMemory();

  /** initialize the GlobalFrictionContact problem(compute topology ...)
   *
   *  @param sim the simulation, owner of this OSNSPB
   */
  virtual void initialize(std::shared_ptr<siconos::simulation::Simulation> sim) override;

  /** @return the friction contact problem from Numerics
   */
  std::shared_ptr<GlobalFrictionContactProblem> globalFrictionContactProblem();

  // /** @return the friction contact problem from Numerics (raw ptr, do not f
  // ree)
  //  */
  // GlobalFrictionContactProblem* globalFrictionContactProblemPtr();

  /** solve a friction contact problem
   *
   *  @return info solver information result
   */
  int solve();
  //  int solve(std::shared_ptr<GlobalFrictionContactProblem> problem = nullptr);

  /** compute vector q */
  virtual void compute_q() override;

  /** Construction of the problem
   *
   *  @param time current time
   */
  virtual bool preCompute(double time) override;

  /** Compute the unknown reaction and velocity and update the Interaction (y and lambda )
   *
   *  @param time current time
   */
  virtual int compute(double time) override;

  /** update dynamical systems state with the current global velocity values */
  virtual void update_dynamicalsystems_state();

  /** post-treatment of output from Numerics solver:
   *  set values of the unknowns of Interactions using (velocity,reaction)
   */
  virtual void postCompute() override;

  /* Check the compatibility fol the nslaw with the targeted OSNSP */
  bool checkCompatibleNSLaw(siconos::modeling::NonSmoothLaw& nslaw) override;

  void updateMu();

  /** print the data to the screen */
  void display() const override;
};
}  // namespace siconos::nonsmooth_formulations

#endif  // GlobalFrictionContact_H
