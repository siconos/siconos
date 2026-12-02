// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*! \file NodeRigidEdge2DR.hpp
 */
#ifndef NodeRigidEdge2DR_H
#define NodeRigidEdge2DR_H

#include "LagrangianScleronomousR.hpp"

namespace siconos::mechanics::fem {

class FENode;

/** Unilateral contact (with or without friction) between a node of a 2D finite element
 *  solid and a straight edge of a 2D rigid body, or of a fixed obstacle.
 *
 *  Dynamical systems: the finite element solid (displacements u, the node is at
 *  P = X + u_node, X its reference position) and, optionally, a rigid body with
 *  q_b = (x_b, y_b, theta) (a LagrangianDS of size 3, e.g. a LagrangianLinearTIDS). Without
 *  a body the edge is fixed in the world frame.
 *
 *  Edge: segment [a, b] given in the body frame (world frame for a fixed edge). The edges
 *  of a body are given counterclockwise along its boundary, so the outward normal is on the
 *  right of a -> b:
 *  \f[ t_0 = (b - a)/\|b - a\|, \quad n_0 = (t_{0,y}, -t_{0,x}). \f]
 *  In the world frame, with R(theta) the rotation of the body,
 *  \f$ A = x_b + R a \f$, \f$ t = R t_0 \f$, \f$ n = R n_0 \f$.
 *
 *  Output (size 1 for NewtonImpactNSL, 2 for NewtonImpactFrictionNSL):
 *  \f[ y_0 = g = n \cdot (P - A), \quad y_1 = s = t \cdot (P - A), \f]
 *  the signed distance of the node to the line of the edge (positive outside the body) and
 *  the position of its projection C = A + s t along the edge (0 <= s <= L inside the
 *  edge). y_1 is informative only (the friction law works on velocities).
 *
 *  Jacobian H (rows: normal, tangent; columns: dofs of the solid, then x_b, y_b, theta):
 *  \f[ H_N = [\, n^T \text{ at the node dofs} \;|\; -n^T,\ -r \times n \,], \quad
 *      H_T = [\, t^T \text{ at the node dofs} \;|\; -t^T,\ -r \times t \,], \f]
 *  with r = C - x_b the lever arm of the contact point and \f$ r \times n = r_x n_y - r_y
 *  n_x \f$. H_N is the exact gradient of g (the extra term of the rotating normal cancels:
 *  P - C is along n); H_T v is the relative tangential velocity of the node with respect to
 *  the material point of the body at C.
 *
 *  The edge (and so the frame) is chosen by the user or by RigidEdgeContactDetection (see
 *  FemTools.hpp), which assigns each candidate node to an edge of a convex polygon and
 *  removes the contact when the projection leaves the edge.
 */
class NodeRigidEdge2DR : public modeling::LagrangianScleronomousR {
 public:
  using Vector2 = siconos::algebra::SiconosVector2;

 protected:
  /** node of the finite element solid */
  std::shared_ptr<FENode> node_{nullptr};

  /** edge in the body frame (world frame without body) */
  Vector2 a_ = Vector2::Zero(), t0_ = Vector2::UnitX(), n0_ = -Vector2::UnitY();
  double length_{1.};

  /** frame at the last evaluation (world frame) */
  Vector2 position_ = Vector2::Zero();      // P, node position
  Vector2 contactPoint_ = Vector2::Zero();  // C, projection of P on the edge line
  Vector2 nc_ = -Vector2::UnitY();          // n
  Vector2 tangent_ = Vector2::UnitX();      // t
  Vector2 leverArm_ = Vector2::Zero();      // r = C - x_b
  double gap_{0.}, abscissa_{0.};

  /** world frame of the edge and projection of the node for the positions q */
  void updateFrame(const siconos::algebra::BlockVector& q);

 public:
  /** constructor
   *  @param node node of the finite element solid (first dynamical system)
   *  @param a first end of the edge (body frame, world frame for a fixed edge)
   *  @param b second end, the outward normal is on the right of a -> b
   */
  NodeRigidEdge2DR(std::shared_ptr<FENode> node, const Vector2& a, const Vector2& b);

  virtual ~NodeRigidEdge2DR() noexcept = default;

  /** change the edge (same conventions as the constructor) */
  void setEdge(const Vector2& a, const Vector2& b);

  void computeh(const siconos::algebra::BlockVector& q,
                Eigen::Ref<siconos::algebra::SiconosVector> y) override;

  void computeContactMatrix(const siconos::algebra::BlockVector& q) override;

  inline std::shared_ptr<FENode> node() const { return node_; }
  /** node position P at the last evaluation */
  inline const Vector2& position() const { return position_; }
  /** projection C of the node on the edge line at the last evaluation */
  inline const Vector2& contactPoint() const { return contactPoint_; }
  /** outward normal n of the edge at the last evaluation */
  inline const Vector2& nc() const { return nc_; }
  /** tangent t of the edge at the last evaluation */
  inline const Vector2& tangent() const { return tangent_; }
  /** signed distance g at the last evaluation */
  inline double gap() const { return gap_; }
  /** abscissa s of C along the edge at the last evaluation */
  inline double abscissa() const { return abscissa_; }
  /** edge length L */
  inline double length() const { return length_; }

  void display() const override;
};
}  // namespace siconos::mechanics::fem
#endif  // NodeRigidEdge2DR_H
