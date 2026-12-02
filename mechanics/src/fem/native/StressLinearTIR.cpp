// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "StressLinearTIR.hpp"

#include <condition_variable>
#include <iostream>
#include <memory>

#include "BlockVector.hpp"
#include "DynamicalSystem.hpp"
#include "Interaction.hpp"
#include "SecondOrderDS.hpp"
#include "SiconosAlgebraAddons.hpp"  // matrixBlockVector_prod
#include "SolidLinearTIDS.hpp"
#include "Tools.hpp"  // enum_to_index
// #define DEBUG_NOCOLOR
// #define DEBUG_STDOUT
// #define DEBUG_MESSAGES
#include "siconos_debug.h"

siconos::mechanics::fem::StressLinearTIR::StressLinearTIR(
    Eigen::Ref<siconos::algebra::SiconosMatrix> newC)
    : LagrangianLinearTIR(newC) {
  _subType = siconos::modeling::RelationSubType::StressLinearTIR;
}

siconos::mechanics::fem::StressLinearTIR::StressLinearTIR(
    siconos::algebra::Index offset, const siconos::algebra::SiconosMatrix& D)
    : LagrangianLinearTIR(), _offset(offset), _D(D) {
  _subType = siconos::modeling::RelationSubType::StressLinearTIR;
  if (_D.size() == 0) THROW_EXCEPTION("StressLinearTIR: empty block D");
}

std::shared_ptr<siconos::mechanics::fem::StressLinearTIR>
siconos::mechanics::fem::StressLinearTIR::element(const SolidLinearTIDS& solid,
                                                  std::size_t element) {
  siconos::algebra::SiconosMatrix D(3, 3);
  D.setIdentity();
  D /= solid.elementStressScaling(element);
  return std::make_shared<StressLinearTIR>(static_cast<siconos::algebra::Index>(3 * element),
                                           D);
}

void siconos::mechanics::fem::StressLinearTIR::checkSize(
    const siconos::modeling::Interaction& inter) const {
  auto sizeY = inter.dimension();
  const auto& ds_vars = inter.read_dynamical_systems_variables();

  if (isColumnBlock()) {
    if (_D.rows() != sizeY ||
        _offset + _D.cols() > ds_vars[tools::enum_to_index(ds_var::sigma)]->size())
      THROW_EXCEPTION(
          "siconos::mechanics::fem::StressLinearTIR::checkSize inconsistent sizes between "
          "the block D (and its offset) and the interaction or the stresses.");
    if ((eVector_view_) && eVector_view_->size() != sizeY)
      THROW_EXCEPTION(
          "siconos::mechanics::fem::StressLinearTIR::checkSize inconsistent sizes "
          "between e vector and the dimension of the interaction.");
    return;
  }

  if (!(contactMatrix_view_) ||
      contactMatrix_view_->cols() != ds_vars[tools::enum_to_index(ds_var::sigma)]->size() ||
      contactMatrix_view_->rows() != sizeY)
    THROW_EXCEPTION(
        "siconos::mechanics::fem::StressLinearTIR::checkSize inconsistent sizes between H "
        "matrix and the interaction.");

  if ((eVector_view_) && eVector_view_->size() != sizeY)
    THROW_EXCEPTION(
        "siconos::mechanics::fem::StressLinearTIR::checkSize inconsistent sizes "
        "between e vector and the dimension of the interaction.");
}

void siconos::mechanics::fem::StressLinearTIR::computeOutput(
    double time, siconos::modeling::Interaction& inter,
    siconos::algebra::blocks::size_type derivativeNumber) {
  DEBUG_BEGIN("siconos::mechanics::fem::StressLinearTIR::computeOutput(...)\n");
  // get y and lambda of the interaction
  auto& y = *inter.y(derivativeNumber);
  const auto& ds_vars = inter.read_dynamical_systems_variables();
  if (isColumnBlock()) {
    // y[i] = D * sigma_i[offset : offset + D.cols()]
    const auto& sigma = *ds_vars[tools::enum_to_index(ds_var::sigma) + derivativeNumber];
    y.setZero();
    for (siconos::algebra::Index j = 0; j < _D.cols(); j++)
      y += _D.col(j) * sigma(_offset + j);
    if (derivativeNumber == 0 && eVector_view_) y += *eVector_view_;
    DEBUG_END("siconos::mechanics::fem::StressLinearTIR::computeOutput(...)\n");
    return;
  }
  // y[i] = C * sigma_i (i=0 or 1)
  siconos::algebra::matrixBlockVector_prod(
      *contactMatrix_view_, *ds_vars[tools::enum_to_index(ds_var::sigma) + derivativeNumber],
      y);
  // y[0] = C * sigma_0 + e
  if (derivativeNumber == 0) {
    if (eVector_view_) y += *eVector_view_;
  }
  DEBUG_END("siconos::mechanics::fem::StressLinearTIR::computeOutput(...)\n");
}
void siconos::mechanics::fem::StressLinearTIR::computeInput(
    double time, siconos::modeling::Interaction& inter,
    siconos::algebra::blocks::size_type level) {
  // get lambda of the concerned interaction
  // Here lambda = plastic Rate

  siconos::algebra::SiconosVector& lambda = *inter.lambda(level);
  const auto& ds_vars = inter.read_dynamical_systems_variables();

  if (isColumnBlock()) {
    // p[offset : offset + D.cols()] += D^T lambda (accumulated, as below)
    auto& p = *ds_vars[tools::enum_to_index(ds_var::epsilon_p) + level];
    for (siconos::algebra::Index j = 0; j < _D.cols(); j++)
      p(_offset + j) += _D.col(j).dot(lambda);
    return;
  }
  // computation of p = Ht lambda
  siconos::algebra::transposeMatrixVector_prod_toBlock(
      lambda, *contactMatrix_view_, *ds_vars[tools::enum_to_index(ds_var::epsilon_p) + level],
      false);
}

void siconos::mechanics::fem::StressLinearTIR::display() const {
  std::cout << "======= StressLinearTIR display ======= \n";
  if (isColumnBlock()) {
    std::cout << "C = [0, D, 0], D in the columns from " << _offset << ", D =\n"
              << _D << std::endl;
    return;
  }
  LagrangianLinearTIR::display();
}

void siconos::mechanics::fem::StressLinearTIR::allocate_read_dynamical_systems_var_vectors(
    std::vector<std::shared_ptr<siconos::algebra::BlockVector>>& ds_vars,
    modeling::DynamicalSystem& ds1, modeling::DynamicalSystem& ds2) const {
  // Put q, velocity of each DS into a block. (Pointers links, no copy!!)
  if (ds_vars.empty()) ds_vars.resize(tools::enum_to_index(StressLinearTIR::ds_var::size));

  // Default ds_vars.
  // We need:
  // - sigma, sigma1 to compute output (y)
  // - epsilon_p, epsilon_p1 to compute input (lambda)
  bool has_two_ds = &ds1 != &ds2;

  // if (!ds_vars[tools::enum_to_index(StressLinearTIR::ds_var::sigma)])
  ds_vars[tools::enum_to_index(StressLinearTIR::ds_var::sigma)] =
      std::make_shared<siconos::algebra::BlockVector>();
  // if (!ds_vars[tools::enum_to_index(StressLinearTIR::ds_var::sigma1)])
  ds_vars[tools::enum_to_index(StressLinearTIR::ds_var::sigma1)] =
      std::make_shared<siconos::algebra::BlockVector>();
  // if (!ds_vars[tools::enum_to_index(StressLinearTIR::ds_var::epsilon_p)])
  ds_vars[tools::enum_to_index(StressLinearTIR::ds_var::epsilon_p)] =
      std::make_shared<siconos::algebra::BlockVector>();
  // if (!ds_vars[tools::enum_to_index(StressLinearTIR::ds_var::epsilon_p1)])
  ds_vars[tools::enum_to_index(StressLinearTIR::ds_var::epsilon_p1)] =
      std::make_shared<siconos::algebra::BlockVector>();

  auto* solid1 = dynamic_cast<SolidLinearTIDS*>(&ds1);
  ds_vars[tools::enum_to_index(StressLinearTIR::ds_var::sigma)]->insertPtr(solid1->stress());
  ds_vars[tools::enum_to_index(StressLinearTIR::ds_var::sigma1)]->insertPtr(
      solid1->stressRate());
  ds_vars[tools::enum_to_index(StressLinearTIR::ds_var::epsilon_p)]->insertPtr(
      solid1->plasticDeformation());
  ds_vars[tools::enum_to_index(StressLinearTIR::ds_var::epsilon_p1)]->insertPtr(
      solid1->plasticRate());

  if (has_two_ds) {
    auto* solid2 = dynamic_cast<SolidLinearTIDS*>(&ds2);
    ds_vars[tools::enum_to_index(StressLinearTIR::ds_var::sigma)]->insertPtr(solid2->stress());
    ds_vars[tools::enum_to_index(StressLinearTIR::ds_var::sigma1)]->insertPtr(
        solid2->stressRate());
    ds_vars[tools::enum_to_index(StressLinearTIR::ds_var::epsilon_p)]->insertPtr(
        solid2->plasticDeformation());
    ds_vars[tools::enum_to_index(StressLinearTIR::ds_var::epsilon_p1)]->insertPtr(
        solid2->plasticRate());
  }
}
