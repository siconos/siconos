// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "SolidLinearTIDSTest.hpp"

#include <cmath>
#include <set>

#include "DruckerPragerPlasticityNSL.hpp"
#include "FEM-MoreauJeanGOSI.hpp"
#include "FEM-Plasticity.hpp"
#include "FENode.hpp"
#include "FemTools.hpp"
#include "FiniteElementModel.hpp"
#include "GlobalFrictionContact.hpp"
#include "Interaction.hpp"
#include "LagrangianLinearTIDS.hpp"
#include "Material.hpp"
#include "MeshUtils.hpp"
#include "NewtonImpactFrictionNSL.hpp"
#include "NodeRigidEdge2DR.hpp"
#include "NonSmoothDynamicalSystem.hpp"
#include "SolidLinearTIDS.hpp"
#include "StressLinearTIR.hpp"
#include "TimeDiscretisation.hpp"
#include "TimeStepping.hpp"
#include "VonMisesPlasticityNSL.hpp"
#include "io.hpp"

#define CPPUNIT_ASSERT_NOT_EQUAL(message, alpha, omega) \
  if ((alpha) == (omega)) CPPUNIT_FAIL(message);

// test suite registration
CPPUNIT_TEST_SUITE_REGISTRATION(SolidLinearTIDSTest);

void SolidLinearTIDSTest::setUp() {
  mesh = siconos::mechanics::fem::createMeshFromGMSH2("square_6.msh");
  auto sd = siconos::algebra::io::readDenseMatrix("S.dat");
  double tol = 1e-14;
  S = sd.sparseView(tol);
  B = siconos::algebra::io::readSparseMatrix("B.dat");
}

void SolidLinearTIDSTest::tearDown() {}

// Mass, K, C
void SolidLinearTIDSTest::testBuildSolidLinearTIDS1() {
  std::cout << "--> Test: constructor 1." << std::endl;
  std::map<int, const siconos::mechanics::fem::Material> materials = {{1, mat}};
  siconos::mechanics::fem::SolidLinearTIDS solid{mesh, materials};

  CPPUNIT_ASSERT_EQUAL_MESSAGE("testBuildSolidLinearTIDS1 : ", solid.dimension() == 10, true);
  CPPUNIT_ASSERT_EQUAL_MESSAGE("testBuildSolidLinearTIDS1 : ", solid.dimension() == 10, true);
  CPPUNIT_ASSERT_EQUAL_MESSAGE("testBuildSolidLinearTIDS1 : ", solid.stressDimension() == 12,
                               true);
  CPPUNIT_ASSERT_EQUAL_MESSAGE(
      "testBuildSolidLinearTIDS1 : ", solid.FEModel()->elements().size() == 4, true);
  CPPUNIT_ASSERT_EQUAL_MESSAGE("testBuildSolidLinearTIDS1 : ", solid.stress_read()(0) == 0.0,
                               true);
  // S.dat and B.dat are in Voigt notation; the solid uses the Mandel notation:
  // S_M = T^-1 S_V T^-1, B_M = T^-1 B_V, T = diag(1, 1, sqrt2) per element
  Eigen::VectorXd tinv = Eigen::VectorXd::Ones(solid.stressDimension());
  for (Eigen::Index i = 2; i < tinv.size(); i += 3) tinv(i) = M_SQRT1_2;
  siconos::algebra::SiconosSparseMatrix S_M = tinv.asDiagonal() * S * tinv.asDiagonal();
  siconos::algebra::SiconosSparseMatrix B_M = tinv.asDiagonal() * B;
  auto norm = (solid.elasticityMatrix() - S_M).norm();
  CPPUNIT_ASSERT_EQUAL_MESSAGE("testS : ", norm < 1.0e-16, true);
  norm = (solid.BMatrix() - B_M).norm();
  CPPUNIT_ASSERT_EQUAL_MESSAGE("testB: ", norm < 1.0e-16, true);
  std::cout << "✅ Basic constructor test ended with success." << std::endl;
}

// S = D^{-1} per element for plane strain and plane stress, and K = B^T S^{-1} B
void SolidLinearTIDSTest::testPlaneStressCompliance() {
  std::cout << "--> Test: plane strain / plane stress compliance." << std::endl;
  using siconos::mechanics::fem::AnalysisType2D;
  const double E = 210e9, nu = 0.3;
  for (auto type : {AnalysisType2D::plane_strain, AnalysisType2D::plane_stress}) {
    siconos::mechanics::fem::Material m{7800, E, nu, type, 2.0};
    std::map<int, const siconos::mechanics::fem::Material> materials = {{1, m}};
    siconos::mechanics::fem::SolidLinearTIDS solid{mesh, materials};

    Eigen::Matrix3d D = Eigen::Matrix3d::Zero();
    if (type == AnalysisType2D::plane_strain) {
      double c = E / ((1 + nu) * (1 - 2 * nu));
      D << c * (1 - nu), c * nu, 0, c * nu, c * (1 - nu), 0, 0, 0, c * (1 - 2 * nu) / 2;
    } else {
      double c = E / (1 - nu * nu);
      D << c, c * nu, 0, c * nu, c, 0, 0, 0, c * (1 - nu) / 2;
    }
    Eigen::MatrixXd S_dense(solid.elasticityMatrix());
    // Mandel notation: D_M = T D T, T = diag(1, 1, sqrt2)
    const Eigen::Vector3d T{1.0, 1.0, std::sqrt(2.0)};
    Eigen::Matrix3d Dinv = (T.asDiagonal() * D * T.asDiagonal()).inverse();
    auto nel = static_cast<Eigen::Index>(solid.FEModel()->elements().size());
    double err = 0.0;
    for (Eigen::Index e = 0; e < nel; e++)
      err = std::max(err, (S_dense.block<3, 3>(3 * e, 3 * e) - Dinv).cwiseAbs().maxCoeff());
    CPPUNIT_ASSERT_MESSAGE("S blocks = D^-1", err <= 1e-14 * Dinv.cwiseAbs().maxCoeff());
    // no coupling between elements
    double offdiag = 0.0;
    for (Eigen::Index e = 0; e < nel; e++) S_dense.block<3, 3>(3 * e, 3 * e).setZero();
    offdiag = S_dense.cwiseAbs().maxCoeff();
    CPPUNIT_ASSERT_MESSAGE("S block diagonal", offdiag == 0.0);

    // K (thickness included) = B^T S^{-1} B (B scaled by sqrt(area * thickness))
    siconos::algebra::SiconosSparseMatrix K(solid.dimension(), solid.dimension());
    solid.FEModel()->computeStiffnessMatrix(K, materials);
    Eigen::MatrixXd Bd(solid.BMatrix());
    Eigen::MatrixXd Sinv = Eigen::MatrixXd(solid.elasticityMatrix()).inverse();
    Eigen::MatrixXd K_from_BS = Bd.transpose() * Sinv * Bd;
    double errK = (Eigen::MatrixXd(K) - K_from_BS).cwiseAbs().maxCoeff();
    CPPUNIT_ASSERT_MESSAGE("K = B^T S^-1 B", errK <= 1e-12 * K_from_BS.cwiseAbs().maxCoeff());
  }
  std::cout << "✅ plane strain / plane stress compliance test ended with success."
            << std::endl;
}

// lumped mass = row sums of the consistent mass, total mass = rho * thickness * area
void SolidLinearTIDSTest::testLumpedMass() {
  std::cout << "--> Test: lumped mass." << std::endl;
  using siconos::mechanics::fem::MassType;
  const double rho = 7800, thickness = 2.0;
  siconos::mechanics::fem::Material m{
      rho, 210e9, 0.3, siconos::mechanics::fem::AnalysisType2D::plane_stress, thickness};
  std::map<int, const siconos::mechanics::fem::Material> materials = {{1, m}};
  siconos::mechanics::fem::SolidLinearTIDS solid{mesh, materials, MassType::lumped};
  auto fem = solid.FEModel();
  auto n = solid.dimension();
  siconos::algebra::SiconosSparseMatrix Mc(n, n), Ml(n, n);
  fem->computeMassMatrix(Mc, materials);
  fem->computeMassMatrix(Ml, materials, MassType::lumped);
  Eigen::MatrixXd Mcd(Mc), Mld(Ml);
  Eigen::VectorXd rowsum = Mcd.rowwise().sum();
  double scale = rowsum.cwiseAbs().maxCoeff();
  CPPUNIT_ASSERT_MESSAGE("lumped diagonal = row sums",
                         (Mld.diagonal() - rowsum).cwiseAbs().maxCoeff() <= 1e-14 * scale);
  Mld.diagonal().setZero();
  CPPUNIT_ASSERT_MESSAGE("lumped mass diagonal", Mld.cwiseAbs().maxCoeff() == 0.0);
  // the DS uses the lumped mass
  Eigen::MatrixXd Mds(solid.mass());
  CPPUNIT_ASSERT_MESSAGE("DS lumped mass",
                         (Mds.diagonal() - rowsum).cwiseAbs().maxCoeff() <= 1e-14 * scale);
  // total mass (2 dofs per node): 2 rho thickness area, area from the B scaling sum
  double area = 0.0;
  for (auto& fe : fem->elements()) {
    const auto& nd = fe->nodes();
    area += 0.5 * std::abs((nd[1]->x() - nd[0]->x()) * (nd[2]->y() - nd[0]->y()) -
                           (nd[2]->x() - nd[0]->x()) * (nd[1]->y() - nd[0]->y()));
  }
  double total = rowsum.sum();
  CPPUNIT_ASSERT_MESSAGE("total mass",
                         std::abs(total - 2 * rho * thickness * area) <= 1e-12 * total);
  std::cout << "✅ lumped mass test ended with success." << std::endl;
}

// Plane stress uniaxial tension of square_6.msh (left edge: u_x = 0, right edge: v_x = v)
// with Von Mises plasticity solved by fem::nonsmooth_formulations::Plasticity. With T3
// elements the uniform uniaxial state is exact: sigma_xx = E eps while elastic, then
// sigma_xx = sigma_y in every element, sigma_yy = sigma_xy = 0.
// Run with C stored densely and as a column block (StressLinearTIR::element): same stresses.
void SolidLinearTIDSTest::testVonMisesTension() {
  std::cout << "--> Test: Von Mises uniaxial tension." << std::endl;
  auto dense = vonMisesTension(false);
  auto block = vonMisesTension(true);
  double diff = (dense - block).lpNorm<Eigen::Infinity>() / dense.lpNorm<Eigen::Infinity>();
  std::cout << "dense / column block C: max relative difference of the stresses " << diff
            << std::endl;
  CPPUNIT_ASSERT_MESSAGE("dense and column block C", diff <= 1e-14);
}

Eigen::VectorXd SolidLinearTIDSTest::vonMisesTension(bool column_block) {
  using namespace siconos::mechanics::fem;
  const double E = 210e3, nu = 0.3, rho = 7.8e-9, sigma_y = 210., v = 100., h = 1e-6;
  const int n_steps = 20;  // yield at eps = sigma_y / E = 1e-3, i.e. step 10
  std::map<int, const Material> materials = {
      {1, Material(rho, E, nu, AnalysisType2D::plane_stress)}};
  auto solid = std::make_shared<SolidLinearTIDS>(mesh, materials, MassType::lumped);
  solid->applyDirichletBoundaryConditions(2, {0});
  solid->applyDirichletBoundaryConditions(3, {0}, v);
  auto nsds = std::make_shared<siconos::modeling::NonSmoothDynamicalSystem>(0., n_steps * h);
  nsds->insertDynamicalSystem(solid);
  auto nslaw = std::make_shared<siconos::modeling::VonMisesPlasticityNSL>(sigma_y);
  auto nel = solid->FEModel()->elements().size();
  std::vector<siconos::algebra::SiconosMatrix> C(column_block ? 0 : nel);
  for (size_t e = 0; e < nel; e++) {
    std::shared_ptr<StressLinearTIR> relation;
    if (column_block) {
      relation = StressLinearTIR::element(*solid, e);
    } else {
      C[e] = solid->elementStressSelection(e);
      relation = std::make_shared<StressLinearTIR>(C[e]);
    }
    nsds->link(std::make_shared<siconos::modeling::Interaction>(nslaw, relation), solid);
  }
  auto osi = std::make_shared<integrators::MoreauJeanGOSI>(1.0);
  auto td = std::make_shared<siconos::simulation::TimeDiscretisation>(0., h);
  auto osnspb = std::make_shared<nonsmooth_formulations::Plasticity>();
  osnspb->numericsSolverOptions()->dparam[SICONOS_DPARAM_TOL] = 1e-10;
  osnspb->numericsSolverOptions()->iparam[SICONOS_IPARAM_MAX_ITER] = 100000;
  auto s = std::make_shared<siconos::simulation::TimeStepping>(nsds, td, osi, osnspb);

  // The prescribed velocity jumps from 0 to v at the first step, and the yield starts at
  // step 10: the inertia gives transients (relative error ~1e-3) that decay in 3 steps.
  auto sigma = solid->stress_read();
  int k = 0;
  double max_err = 0.0, max_err_transient = 0.0, max_vm = 0.0;
  while (s->hasNextEvent()) {
    s->computeOneStep();
    k++;
    double sxx_expected = std::min(E * v * k * h, sigma_y);  // length 1
    double step_err = 0.0;
    for (size_t e = 0; e < nel; e++) {
      Eigen::Vector3d se = sigma.segment<3>(3 * e) / solid->elementStressScaling(e);
      step_err = std::max(step_err, std::abs(se(0) - sxx_expected) / sigma_y);
      step_err = std::max(step_err, std::max(std::abs(se(1)), std::abs(se(2))) / sigma_y);
      // Mandel notation: se(2) = sqrt2 sxy
      double vm =
          std::sqrt(se(0) * se(0) + se(1) * se(1) - se(0) * se(1) + 1.5 * se(2) * se(2));
      max_vm = std::max(max_vm, vm / sigma_y);
    }
    bool transient = (k <= 3) || (k >= 11 && k <= 13);
    (transient ? max_err_transient : max_err) =
        std::max(transient ? max_err_transient : max_err, step_err);
    s->nextStep();
  }
  std::cout << "max relative error on the stresses: " << max_err
            << " (transients: " << max_err_transient << "), max VM / sigma_y: " << max_vm
            << std::endl;
  CPPUNIT_ASSERT_MESSAGE("uniaxial Von Mises tension", max_err <= 1e-6);
  CPPUNIT_ASSERT_MESSAGE("uniaxial Von Mises tension, transients", max_err_transient <= 1e-3);
  CPPUNIT_ASSERT_MESSAGE("yield condition", max_vm <= 1.0 + 1e-10);
  std::cout << "✅ Von Mises uniaxial tension test ended with success (C "
            << (column_block ? "column block" : "dense") << ")." << std::endl;
  return Eigen::VectorXd(sigma);
}

// DruckerPragerPlasticityNSL::mohrCoulombPlaneStrain: the cone ||sigma_T|| <= eta sigma_N + c'
// of the numerics (sigma_N = -(sxx + syy)/sqrt2, sigma_T = ((sxx - syy)/sqrt2, sqrt2 sxy)) is
// the Mohr-Coulomb criterion R <= -p sin(phi) + c cos(phi) of the plane
void SolidLinearTIDSTest::testDruckerPragerLaw() {
  std::cout << "--> Test: Drucker-Prager / Mohr-Coulomb law." << std::endl;
  const double c = 2e3, phi = 0.4363323129985824, psi = 0.17453292519943295;
  auto law =
      siconos::modeling::DruckerPragerPlasticityNSL::mohrCoulombPlaneStrain(c, phi, psi);
  CPPUNIT_ASSERT_DOUBLES_EQUAL(std::sin(phi), law->eta(), 1e-15);
  CPPUNIT_ASSERT_DOUBLES_EQUAL(std::sin(phi) - std::sin(psi), law->theta(), 1e-15);
  CPPUNIT_ASSERT_DOUBLES_EQUAL(std::sqrt(2.0) * c * std::cos(phi), law->cohesion(), 1e-9);
  // random stresses: both criteria give the same yield function up to the factor sqrt2
  for (int k = 0; k < 100; k++) {
    double sxx = 5e3 * std::sin(1.0 + 3 * k), syy = 5e3 * std::cos(2.0 + 5 * k),
           sxy = 3e3 * std::sin(0.5 + 7 * k);
    double sN = -(sxx + syy) / std::sqrt(2.0);
    double sT = std::hypot((sxx - syy) / std::sqrt(2.0), std::sqrt(2.0) * sxy);
    double f_cone = sT - law->eta() * sN - law->cohesion();
    double p = 0.5 * (sxx + syy), R = std::hypot(0.5 * (sxx - syy), sxy);
    double f_mc = R + p * std::sin(phi) - c * std::cos(phi);
    CPPUNIT_ASSERT_DOUBLES_EQUAL(std::sqrt(2.0) * f_mc, f_cone, 1e-9 * c);
  }
  std::cout << "✅ Drucker-Prager / Mohr-Coulomb law test ended with success." << std::endl;
}

// NodeRigidEdge2DR between node 3 (1, 1) of square_6.msh (displaced) and an edge of a
// translated and rotated rigid body: y = (g, s) against the position of the node in the
// body frame, the normal row of H against finite differences of g (solid and body dofs),
// the tangent row against the relative velocity of the node and of the material point of
// the body at the contact point.
void SolidLinearTIDSTest::testNodeRigidEdgeRelation() {
  std::cout << "--> Test: NodeRigidEdge2DR." << std::endl;
  using namespace siconos::mechanics::fem;
  using Vector2 = siconos::algebra::SiconosVector2;
  std::map<int, const Material> materials = {{1, mat}};
  auto solid = std::make_shared<SolidLinearTIDS>(mesh, materials);
  auto n = solid->dimension();
  for (siconos::algebra::Index i = 0; i < n; i++) (*solid->q())(i) = 1e-2 * std::sin(i + 1.);
  siconos::algebra::SiconosVector qb(3), vb(3);
  qb << 0.3, 1.2, 0.4;
  vb << 0.7, -0.3, 1.1;
  auto body = std::make_shared<siconos::modeling::LagrangianLinearTIDS>(
      qb, vb, siconos::algebra::SiconosDenseMatrix::Identity(3, 3), siconos::algebra::copy_t);
  auto node = solid->FEModel()->nodes()[2];
  const Vector2 a(-0.5, -0.1), b(1.5, 0.2);
  auto relation = std::make_shared<NodeRigidEdge2DR>(node, a, b);
  auto nslaw = std::make_shared<siconos::modeling::NewtonImpactFrictionNSL>(0., 0., 0.3, 2);
  auto inter = std::make_shared<siconos::modeling::Interaction>(nslaw, relation);
  inter->setHas2Bodies(true);
  inter->setDSSizes(n + 3);
  inter->initialize_read_access_to_ds_variables(*solid, *body);

  siconos::algebra::BlockVector q(2);
  q.setVectorPtr(0, solid->q());
  q.setVectorPtr(1, body->q());
  siconos::algebra::SiconosVector y(2);
  relation->computeh(q, y);
  relation->computeContactMatrix(q);
  siconos::algebra::SiconosMatrix H = relation->contactMatrix();

  // node in the body frame: p = R^T (P - x_b); the edge in the body frame
  auto dofs = node->global_dof_index();
  Vector2 P(node->x() + (*solid->q())(dofs[0]), node->y() + (*solid->q())(dofs[1]));
  Eigen::Matrix2d R;
  R << std::cos(qb(2)), -std::sin(qb(2)), std::sin(qb(2)), std::cos(qb(2));
  Vector2 p = R.transpose() * (P - Vector2(qb(0), qb(1)));
  Vector2 t0 = (b - a).normalized(), n0(t0.y(), -t0.x());
  double err_y = std::max(std::abs(y(0) - n0.dot(p - a)), std::abs(y(1) - t0.dot(p - a)));

  // H_N: gradient of g
  double err_hn = 0., eps = 1e-6;
  auto gap = [&](siconos::algebra::Index j, double d) {
    auto& v = j < n ? *solid->q() : *body->q();
    auto k = j < n ? j : j - n;
    v(k) += d;
    siconos::algebra::SiconosVector yy(2);
    relation->computeh(q, yy);
    v(k) -= d;
    return yy(0);
  };
  for (siconos::algebra::Index j = 0; j < n + 3; j++)
    err_hn = std::max(err_hn, std::abs((gap(j, eps) - gap(j, -eps)) / (2 * eps) - H(0, j)));

  // H_T: t . (v_P - v_b - omega k x r), r = C - x_b, with a velocity of the solid
  siconos::algebra::SiconosVector v(n + 3);
  for (siconos::algebra::Index i = 0; i < n; i++) v(i) = std::cos(3. * i);
  v.tail(3) = vb;
  relation->computeh(q, y);
  Vector2 vP(v(dofs[0]), v(dofs[1]));
  Vector2 r = relation->contactPoint() - Vector2(qb(0), qb(1));
  Vector2 vC = Vector2(vb(0), vb(1)) + vb(2) * Vector2(-r.y(), r.x());
  double err_ht = std::abs(H.row(1).dot(v) - relation->tangent().dot(vP - vC));
  double err_hn_v = std::abs(H.row(0).dot(v) - relation->nc().dot(vP - vC));
  std::cout << "errors: y " << err_y << ", H_N (finite differences) " << err_hn << ", H_N v "
            << err_hn_v << ", H_T v " << err_ht << std::endl;
  CPPUNIT_ASSERT_MESSAGE("NodeRigidEdge2DR: y", err_y < 1e-14);
  CPPUNIT_ASSERT_MESSAGE("NodeRigidEdge2DR: H_N", err_hn < 1e-8);
  CPPUNIT_ASSERT_MESSAGE("NodeRigidEdge2DR: H_N v", err_hn_v < 1e-14);
  CPPUNIT_ASSERT_MESSAGE("NodeRigidEdge2DR: H_T v", err_ht < 1e-14);
  std::cout << "✅ NodeRigidEdge2DR test ended with success." << std::endl;
}

// RigidEdgeContactDetection: a rigid rectangle (body frame [-0.5, 0.5] x [0, 0.2],
// counterclockwise) above the square_6.msh square [0, 1]^2, activation distance 0.05.
// Its bottom edge covers the top nodes 3 (1, 1) and 4 (0, 1), then only node 3 when the
// body moves right, then none when it is lifted; a rotated body changes the gap of node 3.
void SolidLinearTIDSTest::testRigidEdgeContactDetection() {
  std::cout << "--> Test: RigidEdgeContactDetection." << std::endl;
  using namespace siconos::mechanics::fem;
  using Vector2 = siconos::algebra::SiconosVector2;
  std::map<int, const Material> materials = {{1, mat}};
  auto solid = std::make_shared<SolidLinearTIDS>(mesh, materials);
  siconos::algebra::SiconosVector qb(3), vb = siconos::algebra::SiconosVector::Zero(3);
  qb << 0.5, 1.01, 0.;
  auto body = std::make_shared<siconos::modeling::LagrangianLinearTIDS>(
      qb, vb, siconos::algebra::SiconosDenseMatrix::Identity(3, 3), siconos::algebra::copy_t);
  auto nsds = std::make_shared<siconos::modeling::NonSmoothDynamicalSystem>(0., 1.);
  nsds->insertDynamicalSystem(solid);
  nsds->insertDynamicalSystem(body);
  auto osi = std::make_shared<integrators::MoreauJeanGOSI>(1.0);
  auto td = std::make_shared<siconos::simulation::TimeDiscretisation>(0., 1e-3);
  auto osnspb = std::make_shared<siconos::nonsmooth_formulations::GlobalFrictionContact>(2);
  auto s = std::make_shared<siconos::simulation::TimeStepping>(nsds, td, osi, osnspb);
  auto nslaw = std::make_shared<siconos::modeling::NewtonImpactFrictionNSL>(0., 0., 0.3, 2);
  std::vector<std::shared_ptr<FENode>> nodes(solid->FEModel()->nodes().begin(),
                                             solid->FEModel()->nodes().end());
  std::vector<Vector2> rectangle = {Vector2(-0.5, 0.), Vector2(0.5, 0.), Vector2(0.5, 0.2),
                                    Vector2(-0.5, 0.2)};
  auto detection = std::make_shared<RigidEdgeContactDetection>(solid);
  detection->addObstacle(nodes, rectangle, true, body, nslaw, 0.05, 1e-12);
  auto contact_nodes = [&]() {
    std::set<std::pair<double, double>> xy;
    for (const auto& [k, c] : detection->contacts()) xy.insert({c.node->x(), c.node->y()});
    return xy;
  };
  using XY = std::set<std::pair<double, double>>;
  detection->updateInteractions(s);
  CPPUNIT_ASSERT_MESSAGE("two top nodes", (contact_nodes() == XY{{0., 1.}, {1., 1.}}));
  CPPUNIT_ASSERT_EQUAL(static_cast<size_t>(2), nsds->getNumberOfInteractions());
  (*body->q())(0) = 1.2;  // bottom edge on [0.7, 1.7]
  detection->updateInteractions(s);
  CPPUNIT_ASSERT_MESSAGE("node (1, 1)", (contact_nodes() == XY{{1., 1.}}));
  CPPUNIT_ASSERT_EQUAL(static_cast<size_t>(1), nsds->getNumberOfInteractions());
  // rotation about the body origin: node 3 at x - x_b = -0.2 in the bottom edge frame
  double theta = 0.05;
  (*body->q())(2) = theta;
  detection->updateInteractions(s);
  CPPUNIT_ASSERT_MESSAGE("node (1, 1), rotated", (contact_nodes() == XY{{1., 1.}}));
  auto relation = std::static_pointer_cast<NodeRigidEdge2DR>(
      detection->contacts().begin()->second.interaction->relation());
  siconos::algebra::BlockVector q(2);
  q.setVectorPtr(0, solid->q());
  q.setVectorPtr(1, body->q());
  siconos::algebra::SiconosVector y(2);
  relation->computeh(q, y);
  // node in the body frame: p = R^T (P - x_b), gap below the bottom edge = -p_y
  double py = -std::sin(theta) * (1. - 1.2) + std::cos(theta) * (1. - 1.01);
  std::cout << "gap of node (1, 1), rotated body: " << y(0) << " (expected " << -py << ")"
            << std::endl;
  CPPUNIT_ASSERT_MESSAGE("gap, rotated body", std::abs(y(0) + py) < 1e-15);
  (*body->q())(1) = 1.1;  // lifted: gap ~0.08 > 0.05
  detection->updateInteractions(s);
  CPPUNIT_ASSERT_MESSAGE("no contact", contact_nodes().empty());
  CPPUNIT_ASSERT_EQUAL(static_cast<size_t>(0), nsds->getNumberOfInteractions());
  std::cout << "✅ RigidEdgeContactDetection test ended with success." << std::endl;
}
