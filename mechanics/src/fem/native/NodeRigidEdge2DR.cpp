// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "NodeRigidEdge2DR.hpp"

#include <cmath>
#include <iostream>

#include "BlockVector.hpp"
#include "FENode.hpp"
#include "SiconosException.hpp"
#include "SiconosMatrix.hpp"
#include "SiconosVector.hpp"

namespace {
// 2D cross product r x n = r_x n_y - r_y n_x
double cross(const siconos::algebra::SiconosVector2& r,
             const siconos::algebra::SiconosVector2& n) {
  return r.x() * n.y() - r.y() * n.x();
}
}  // namespace

siconos::mechanics::fem::NodeRigidEdge2DR::NodeRigidEdge2DR(std::shared_ptr<FENode> node,
                                                            const Vector2& a, const Vector2& b)
    : LagrangianScleronomousR(), node_(node) {
  if (!node_) THROW_EXCEPTION("NodeRigidEdge2DR: null node");
  setEdge(a, b);
}

void siconos::mechanics::fem::NodeRigidEdge2DR::setEdge(const Vector2& a, const Vector2& b) {
  Vector2 ab = b - a;
  length_ = ab.norm();
  if (!(length_ > 0.)) THROW_EXCEPTION("NodeRigidEdge2DR: edge of zero length");
  a_ = a;
  t0_ = ab / length_;
  n0_ << t0_.y(), -t0_.x();  // on the right of a -> b: outward for counterclockwise edges
}

void siconos::mechanics::fem::NodeRigidEdge2DR::updateFrame(
    const siconos::algebra::BlockVector& q) {
  const auto& u = *q.vector(0);
  auto dofs = node_->global_dof_index();
  position_ << node_->x() + u(dofs[0]), node_->y() + u(dofs[1]);

  Vector2 origin = Vector2::Zero();
  if (q.numberOfBlocks() > 1) {
    const auto& qb = *q.vector(1);
    if (qb.size() != 3)
      THROW_EXCEPTION("NodeRigidEdge2DR: the rigid body must have 3 dofs (x, y, theta)");
    double c = std::cos(qb(2)), s = std::sin(qb(2));
    origin << qb(0), qb(1);
    tangent_ << c * t0_.x() - s * t0_.y(), s * t0_.x() + c * t0_.y();
    nc_ << c * n0_.x() - s * n0_.y(), s * n0_.x() + c * n0_.y();
    Vector2 A;
    A << qb(0) + c * a_.x() - s * a_.y(), qb(1) + s * a_.x() + c * a_.y();
    Vector2 d = position_ - A;
    gap_ = nc_.dot(d);
    abscissa_ = tangent_.dot(d);
    contactPoint_ = A + abscissa_ * tangent_;
  } else {
    tangent_ = t0_;
    nc_ = n0_;
    Vector2 d = position_ - a_;
    gap_ = nc_.dot(d);
    abscissa_ = tangent_.dot(d);
    contactPoint_ = a_ + abscissa_ * tangent_;
  }
  leverArm_ = contactPoint_ - origin;
}

void siconos::mechanics::fem::NodeRigidEdge2DR::computeh(
    const siconos::algebra::BlockVector& q, Eigen::Ref<siconos::algebra::SiconosVector> y) {
  updateFrame(q);
  y(0) = gap_;
  if (y.size() > 1) y(1) = abscissa_;
}

void siconos::mechanics::fem::NodeRigidEdge2DR::computeContactMatrix(
    const siconos::algebra::BlockVector& q) {
  updateFrame(q);
  auto& H = *contactMatrix_view_;
  auto dofs = node_->global_dof_index();
  H(0, dofs[0]) = nc_.x();
  H(0, dofs[1]) = nc_.y();
  bool friction = H.rows() > 1;
  if (friction) {
    H(1, dofs[0]) = tangent_.x();
    H(1, dofs[1]) = tangent_.y();
  }
  if (q.numberOfBlocks() > 1) {
    auto nf = q.vector(0)->size();
    H(0, nf) = -nc_.x();
    H(0, nf + 1) = -nc_.y();
    H(0, nf + 2) = -cross(leverArm_, nc_);
    if (friction) {
      H(1, nf) = -tangent_.x();
      H(1, nf + 1) = -tangent_.y();
      H(1, nf + 2) = -cross(leverArm_, tangent_);
    }
  }
}

void siconos::mechanics::fem::NodeRigidEdge2DR::display() const {
  LagrangianR::display();
  std::cout << " node position: " << position_.transpose()
            << "\n contact point: " << contactPoint_.transpose()
            << "\n normal: " << nc_.transpose() << "\n tangent: " << tangent_.transpose()
            << "\n gap: " << gap_ << ", abscissa: " << abscissa_ << " / " << length_ << "\n";
}
