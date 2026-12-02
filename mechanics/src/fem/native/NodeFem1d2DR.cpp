// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "NodeFem1d2DR.hpp"

#include "BlockVector.hpp"
#include "FENode.hpp"
#include "Interaction.hpp"
#include "SiconosException.hpp"
#include "SiconosMatrix.hpp"
#include "SiconosVector.hpp"

// #define DEBUG_NOCOLOR
// #define DEBUG_STDOUT
// #define DEBUG_MESSAGES
#include "siconos_debug.h"

void siconos::mechanics::fem::NodeFem1d2DR::initialize(modeling::Interaction& inter) {
  auto sizeDS = inter.getSizeOfDS();

  if (!contactMatrix_storage_) {
    contactMatrix_storage_ = std::make_unique<std::vector<double>>(1 * sizeDS);
  }
  contactMatrix_view_ =
      std::make_shared<siconos::algebra::MapType>(contactMatrix_storage_->data(), 1, sizeDS);
  contactMatrix_view_->setZero();
}

void siconos::mechanics::fem::NodeFem1d2DR::computeContactMatrix(
    const siconos::algebra::BlockVector& q) {
  DEBUG_BEGIN(
      "NodeFem1d2DR::computeContactMatrix(const siconos::algebra::BlockVector& q, "
      "siconos::algebra::BlockVector& z \n");

  contactMatrix_view_->setValue(0, node_->global_dof_index()[0], nc_.x());
  contactMatrix_view_->setValue(0, node_->global_dof_index()[1], nc_.y());

  if (q.size() == 6) {
    DEBUG_PRINT("take into account second ds\n");
    THROW_EXCEPTION("NodeFem1d2DR is not implemented for node/node contact");
  }
  DEBUG_EXPR(siconos::algebra::print(*jacobianhOver_q_););
  DEBUG_END(
      "NodeFem1d2DR::computeContactMatrix(const siconos::algebra::BlockVector& q, "
      "siconos::algebra::BlockVector& z) \n");
}

double siconos::mechanics::fem::NodeFem1d2DR::distance() const {
  DEBUG_BEGIN("NodeFem1d2DR::distance(...)\n")
  siconos::algebra::SiconosVector dpc = contactPoint2_ - contactPoint1_;
  DEBUG_EXPR(siconos::algebra::print(contactPoint1_););
  DEBUG_EXPR(siconos::algebra::print(contactPoint2_););
  DEBUG_EXPR(siconos::algebra::print(dpc););
  DEBUG_END("NodeFem1d2DR::distance(...)\n")
  // signed distance along the normal (n points from the obstacle to the solid): exact when
  // the node slides along a flat obstacle, unlike the signed norm of pc2 - pc1
  return -nc_.dot(dpc);
}

void siconos::mechanics::fem::NodeFem1d2DR::computeh(
    const siconos::algebra::BlockVector& q, Eigen::Ref<siconos::algebra::SiconosVector> y) {
  DEBUG_BEGIN("NodeFem1d2DR::computeh(...)\n");

  LagrangianScleronomousR::computeh(q, y);
  siconos::algebra::SiconosVector& displacement = *((q.getAllVect())[0]);
  contactPoint1_(0) = displacement(node_->global_dof_index()[0]) + node_->x();
  contactPoint1_(1) = displacement(node_->global_dof_index()[1]) + node_->y();
  y(0) = distance();

  DEBUG_EXPR(siconos::algebra::print(y););
  DEBUG_EXPR(display(););
  DEBUG_END("NodeFem1d2DR::computeh(...)\n")
}

void siconos::mechanics::fem::NodeFem1d2DR::updateContactPoint(
    const siconos::algebra::SiconosVector2& pc2,
    const siconos::algebra::SiconosVector2& normal) {
  contactPoint2_ = pc2;
  nc_ = normal;
};

void siconos::mechanics::fem::NodeFem1d2DR::updateContactPoint(double pc2[2],
                                                               double normal[2]) {
  contactPoint2_(0) = pc2[0];
  contactPoint2_(1) = pc2[1];
  nc_(0) = normal[0];
  nc_(1) = normal[1];
};

void siconos::mechanics::fem::NodeFem1d2DR::display() const {
  LagrangianR::display();

  std::cout << " Node :\n";
  if (node_)
    node_->display();
  else
    std::cout << " nullptr :\n";

  std::cout << " _Pc1 :\n";
  siconos::algebra::print(contactPoint1_);
  std::cout << " _Pc2 :\n";
  siconos::algebra::print(contactPoint2_);

  std::cout << " _Normal :\n";
  siconos::algebra::print(nc_);
}
