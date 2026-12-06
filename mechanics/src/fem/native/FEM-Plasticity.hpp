// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*! @file FEM-Plasticity.hpp
  One-step plasticity problem for SolidLinearTIDS integrated with
  fem::integrators::MoreauJeanGOSI, given to numerics as a GlobalPlasticityProblem
  (W, H, q, b), or a GlobalMixedProblem with frictional contacts, which numerics condenses
  for its solvers.
*/
#ifndef FEMPlasticity_H
#define FEMPlasticity_H

#include <array>
#include <string>
#include <unordered_map>
#include <vector>

#include "FEM-GlobalFrictionContact.hpp"
#include "MixedProblems_options.h"  // for SICONOS_MIXED_NSN
#include "Plasticity_options.h"     // for PLASTICITY_2D_NSN

namespace siconos::mechanics::fem::nonsmooth_formulations {

/** data of the numerics problem, kept between the steps (FEM-Plasticity.cpp) */
struct GlobalPlasticityData;

/** One-step plasticity problem of solids with stress unknowns.

    The global problem assembled by GlobalFrictionContact (iteration matrix W of
    fem::integrators::MoreauJeanGOSI, boundary conditions included) reads

    \f[ W x = q + H z, \quad y = H^T x + b, \quad 0 \in z + N_K(y) \f]

    with \f$ x = [v; \sigma] \f$, y the stresses seen by the plasticity interactions
    (fem::StressLinearTIR, \f$ y = C\sigma \f$), K the elastic domain of their law and
    \f$ z = \lambda \f$ (\f$ C^T\lambda = -h\dot\epsilon_p \f$, associated flow rule).

    It is given as such to numerics (GlobalPlasticityProblem, globalPlasticity_driver; with
    contacts GlobalMixedProblem, globalMixedProblem_driver), which performs the condensation
    below for its solvers and returns x, z and y.

    Let \f$ x = [x_v; x_\sigma] \f$, \f$ \sigma \f$ the rows of x touched by H (the
    constrained stresses) and v the others (the velocities, and the stresses without a cone
    if any), with the blocks \f$ W_{vv}, W_{v\sigma}, W_{\sigma v}, W_{\sigma\sigma} \f$ of
    W and \f$ q_v, q_\sigma \f$ of q. \f$ H_\sigma = H(\sigma, :) \f$ must be square and
    invertible (each constrained stress belongs to exactly one interaction, with an
    invertible C block). Eliminating \f$ x_v \f$,

    \f[ W_{red} = W_{\sigma\sigma} - W_{\sigma v} W_{vv}^{-1} W_{v\sigma},\quad
        \tilde q = q_\sigma - W_{\sigma v} W_{vv}^{-1} q_v,\quad
        W_{red}\, x_\sigma = \tilde q + H_\sigma z, \f]

    and with \f$ x_\sigma = H_\sigma^{-T}(y - b) \f$:

    \f[ z = M_p\, y + q_p,\quad M_p = H_\sigma^{-1} W_{red} H_\sigma^{-T},\quad
        q_p = -M_p b - H_\sigma^{-1}\tilde q, \f]

    which is the numerics PlasticityProblem \f$ 0 \in M_p y + q_p + N_K(y) \f$ (y plays
    the role of the stress, z of the strain rate), solved by default by the global
    semi-smooth Newton PLASTICITY_2D_NSN. When \f$ W_{vv} \f$ is diagonal (lumped
    mass and all stresses constrained) it is inverted entry-wise and \f$ W_{red} \f$ is
    sparse; otherwise a sparse LU of \f$ W_{vv} \f$ is used.

    Supported laws (one model for all the interactions; y in Mandel notation, numerics
    PLASTICITY_STRESS_COORDINATES_CARTESIAN_MANDEL):
    VonMisesPlasticityNSL (the hypothesis of the law, shared by all the interactions) and
    DruckerPragerPlasticityNSL (cone slope, dilatancy and cohesion per interaction). y is the
   physical stress when C is the selection of the element stresses divided by sqrt(area *
   thickness) (see SolidLinearTIDS::elementStressSelection).

    **Frictional contacts** (NewtonImpactFrictionNSL interactions of size 2 or 3, all of the
    same size, acting on the velocities, e.g. LagrangianLinearTIR on the nodes) can be added.
    The contacts act on the velocities only and the plasticity interactions on the stresses
    only: with the contact reactions \f$ r \f$ first,
    \f$ H = \begin{bmatrix} H_v & 0 \\ 0 & H_\sigma \end{bmatrix} \f$ in the rows
    \f$ [x_v; x_\sigma] \f$ (the contact columns must be zero on the rows \f$ \sigma \f$).
    The contact reactions are kept, with \f$ X = W_{vv}^{-1} H_v \f$:

    \f[ \begin{bmatrix} u \\ z_p \end{bmatrix} =
        \begin{bmatrix} H_v^T X & -H_v^T W_{vv}^{-1} W_{v\sigma} H_\sigma^{-T} \\
                        H_\sigma^{-1} W_{\sigma v} X & M_p \end{bmatrix}
        \begin{bmatrix} r \\ y \end{bmatrix} + \begin{bmatrix} q_k \\ q_p \end{bmatrix},\f]

    \f$ q_k = H_v^T W_{vv}^{-1}(q_v + W_{v\sigma} H_\sigma^{-T} b_p) + b_k \f$, with \f$ q_p
   \f$ as above. This is a numerics MixedProblem: FRICTION_2D/3D block (u: local velocity, r in
   the Coulomb cone), then the plasticity block (Mandel coordinates). It is solved by the mixed
   solver given to the constructor (default SICONOS_MIXED_NSN), with the tolerance and the
   maximum number of iterations of numericsSolverOptions(). The matrix is non-symmetric (skew
   coupling of the contacts and the stresses). The plasticity part of the condensation is built
   once (kept by numerics as long as the plasticity interactions are the same); the contact
   part is rebuilt at each step (the active contacts change). The contact columns of H
   and the plasticity columns are given to numerics as two matrices (n rows each).

    See docs/devel/FEM_PLASTICITY_SCHEME.md.
*/
class Plasticity : public GlobalFrictionContact {
 protected:
  ACCEPT_SERIALIZATION(Plasticity);

  /** solve the numerics problem, fill _globalVelocities, _z (multipliers,
   *  contact reactions) and _w (stresses, local velocities of the contacts)
   *  \return the numerics solver info
   */
  int solve();

  /** build the numerics problem from the assembled W, H (GlobalFrictionContact::preCompute):
   *  order of the columns, model parameters */
  void assemble();

  /** the numerics problem and its parameters, kept between the steps with the
   *  condensation built by numerics (the iteration matrix and the relations are
   *  time-invariant); rebuilt when the plasticity interactions change */
  std::shared_ptr<GlobalPlasticityData> _data{nullptr};

  /** number of calls of compute with a non-empty problem (one per time step) */
  unsigned int _n_compute{0};

  /** prefix of the files of the dumped numerics problems (no dump if empty) */
  std::string _dump_prefix{};

  /** calls of compute (1, 2, ...) whose problem is dumped (all if empty) */
  std::vector<unsigned int> _dump_steps{};

  /** options of the numerics mixed solver (problems with contacts) */
  std::shared_ptr<SolverOptions> _mixed_solver_options{nullptr};

  /** warm start of the next solve, per interaction: the contact reactions (z) of the
   *  contacts and the stresses (y) of the plasticity elements of the previous solve. Keyed by
   *  interaction since the columns of an interaction change with the active contacts; _w
   *  cannot be used, the kernel sets it to zero at each step
   *  (TimeStepping::initializeNewtonSolve -> LinearOSNS::initVectorsMemory) */
  std::unordered_map<const void*, std::array<double, 3>> _warm_start{};

 public:
  /** constructor
   *  \param numericsSolverId id of the numerics plasticity solver: PLASTICITY_2D_NSN
   *  (global semi-smooth Newton, default: tens of iterations whatever the conditioning of
   *  the condensed matrix) or PLASTICITY_2D_NSGS (cost O(cond) sweeps in quasi-static
   *  regimes)
   */
  Plasticity(int numericsSolverId = PLASTICITY_2D_NSN, int mixedSolverId = SICONOS_MIXED_NSN);

  /** options of the numerics mixed solver used when there are contacts (SICONOS_MIXED_NSN
   *  or SICONOS_MIXED_NSGS); the tolerance and the maximum number of iterations are taken
   *  from numericsSolverOptions() at each solve */
  std::shared_ptr<SolverOptions> mixedSolverOptions() { return _mixed_solver_options; }

  /** destructor */
  virtual ~Plasticity() noexcept;

  /** assembly: the full problem (W, H, q, b) at the first call (or when the interactions
   *  change, or at each step with contacts), then only the right-hand sides q and b
   *  \param time current time
   *  \return false if there is nothing to solve
   */
  bool preCompute(double time) override;

  /** write the numerics problem of the step into <prefix>_<n>.dat (numerics .dat format):
   *  the GlobalPlasticityProblem passed to globalPlasticity_driver without contacts
   *  (globalPlasticity_printInFile), the GlobalMixedProblem passed to
   *  globalMixedProblem_driver with contacts (globalMixedProblem_printInFile); n being
   *  the number of the call of compute (1 for the first time step)
   *  \param prefix prefix of the file names (empty: no dump)
   *  \param steps the calls whose problem is written (all if empty)
   */
  void setProblemDump(const std::string& prefix, const std::vector<unsigned int>& steps = {}) {
    _dump_prefix = prefix;
    _dump_steps = steps;
  }

  /** compute the one-step problem (assembly by GlobalFrictionContact::preCompute,
   *  numerics solve with its condensation, postCompute)
   *  \param time current time
   *  \return the numerics solver info
   */
  int compute(double time) override;
};

}  // namespace siconos::mechanics::fem::nonsmooth_formulations

#endif
