// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*! \file Lagrangian2d#DR.hpp

 */
#ifndef NodeFem1d2DR_H
#define NodeFem1d2DR_H

#include "LagrangianScleronomousR.hpp"

/** NodeFem1d2DR
 *
 * This class is an interface for a relation with impact.  It
 * implements the computation of the jacoboian of h from the points of
 * contacts and the normal.  Use this class consists in overloading
 * the method computeh, by setting the member pc1, pc2, nc and y.  The
 * matrix jachq is used both for the building of the OSNSP
 * and for the predictor of activation of deactivation of the Interaction.
 *
 */
namespace siconos::mechanics::fem {

class FENode;

class NodeFem1d2DR : public siconos::modeling::LagrangianScleronomousR {
 protected:
  /** node of the Fem cable involved in this relation */
  std::shared_ptr<FENode> node_{nullptr};

  /* Current Contact Points */

  siconos::algebra::SiconosVector2 contactPoint1_ = siconos::algebra::SiconosVector2::Zero();
  siconos::algebra::SiconosVector2 contactPoint2_ = siconos::algebra::SiconosVector2::Zero();

  /* Normal vector at contact.
   */
  siconos::algebra::SiconosVector2 nc_ = siconos::algebra::SiconosVector2::Zero();

 public:
  /** constructor
   */
  NodeFem1d2DR(std::shared_ptr<FENode> node) : LagrangianScleronomousR(), node_(node) {}

  /** constructor
   */
  NodeFem1d2DR(std::shared_ptr<FENode> node, const siconos::algebra::SiconosVector& pc2,
               const siconos::algebra::SiconosVector& normal)
      : LagrangianScleronomousR(), node_(node), contactPoint2_{pc2}, nc_(normal) {}

  /** destructor
   */
  virtual ~NodeFem1d2DR() noexcept = default;

  void initialize(siconos::modeling::Interaction& inter) override;

  /**
     to compute the output y = h(q) of the Relation

     \param q coordinates of the dynamical systems involved in the relation
     \param y the resulting vector
   */
  void computeh(const siconos::algebra::BlockVector& q,
                Eigen::Ref<siconos::algebra::SiconosVector> y) override;

  /** Computes \f$ \nabla^\top_q h(q) \f$
   * \param q coordinates of the dynamical systems involved in the relation
   */
  void computeContactMatrix(const siconos::algebra::BlockVector& q) override;

  /** signed distance of pc1 (node) to pc2 along the normal: n . (pc1 - pc2), positive
   *  when the node is on the side of the normal (the normal must be a unit vector) */
  double distance() const;

  inline std::shared_ptr<FENode> node() const { return node_; }
  inline const siconos::algebra::SiconosVector2& pc1() const { return contactPoint1_; }

  inline const siconos::algebra::SiconosVector2& pc2() const { return contactPoint2_; }

  inline const siconos::algebra::SiconosVector2& nc() const { return nc_; }

  /** update the contact points from references
   */
  void updateContactPoint(const siconos::algebra::SiconosVector2& pc2,
                          const siconos::algebra::SiconosVector2& normal);

  /** update the contact points from array
   */
  void updateContactPoint(double pc2[2], double normal[2]);

  void display() const override;

  // ACCEPT_STD_VISITORS();
};
}  // namespace siconos::mechanics::fem
#endif  // NodeFem1d2DR_H
