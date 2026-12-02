// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "FemTools.hpp"

#include <FiniteElementModel.hpp>
#include <Material.hpp>
#include <MeshUtils.hpp>
#include <NodeFem1d2DR.hpp>
#include <NodeFem2d2DR.hpp>
#include <NodeRigidEdge2DR.hpp>
#include <SiconosKernel.hpp>
#include <SiconosVector.hpp>
#include <Simulation.hpp>
#include <TimeStepping.hpp>
#include <Tools.hpp>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <limits>
#include <memory>
#include <optional>

std::shared_ptr<siconos::mechanics::fem::FiniteElementLinearTIDS>
siconos::mechanics::fem::build_dynamicalsystem_from_gmsh(
    std::string gmsh_filename, Tags& tags, const Material& material,
    const siconos::algebra::SiconosVector& nodal_forces,
    const std::vector<int>& bc_dof_index) {
  // Read mesh from input file
  auto mesh = siconos::mechanics::fem::createMeshFromGMSH2(gmsh_filename);

  std::filesystem::path fname(gmsh_filename);
  auto basename = fname.stem();
  siconos::mechanics::fem::writeMeshforPython(*mesh, basename);

  std::map<int, const siconos::mechanics::fem::Material> materials = {
      {tags[MeshTags::bulk_material], material}};

  auto start = std::chrono::system_clock::now();
  auto FEsolid =
      std::make_shared<siconos::mechanics::fem::FiniteElementLinearTIDS>(mesh, materials);
  auto end = std::chrono::system_clock::now();
  auto elapsed = std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count();
  std::cout << "FiniteElementLinearTIDS - Assembly time: " << elapsed << " ms\n";

  //  Applied forces
  if (tags.find(MeshTags::applied_forces) != tags.end())
    FEsolid->applyNodalForces(tags[MeshTags::applied_forces], nodal_forces);

  // Boundary Conditions  */
  /* This part should be hidden in a new BC function for a node number
   * and a dof index. */
  if (tags.find(MeshTags::boundary_conditions) != tags.end()) {
    FEsolid->applyDirichletBoundaryConditions(tags[MeshTags::boundary_conditions],
                                              bc_dof_index);
    //    FEsolid->boundaryConditions()->display();
  }
  return FEsolid;  // RVO
}

siconos::mechanics::fem::ContactDetection::ContactDetection(
    double initial_gap, const siconos::algebra::SiconosVector& normal,
    std::shared_ptr<siconos::modeling::NonSmoothLaw> nslaw,
    std::shared_ptr<siconos::mechanics::fem::FiniteElementLinearTIDS> fesolid,
    const siconos::mechanics::fem::ContactConditionFunction& func,
    const std::optional<int>& contact_condition_tag)
    : InteractionManager(),
      initial_gap_{initial_gap},
      normal_{normal},
      nslaw_{nslaw},
      fesolid_(fesolid),
      contact_condition_{func} {
  femodel_ = fesolid_->FEModel();

  auto nslaw_with_friction =
      std::dynamic_pointer_cast<siconos::modeling::NewtonImpactFrictionNSL>(nslaw);
  if (nslaw_with_friction) contact_frame_dimension_ = 2;

  // Set the list of nodes potentially concerned by a contact
  if (contact_condition_tag)
    contacting_node_zone_ = femodel_->contactingNodes(*contact_condition_tag);
  else  // all nodes
  {
    contacting_node_zone_.assign(femodel_->nodes().begin(), femodel_->nodes().end());
  }

  if (contact_frame_dimension_ == 2)  // create tangent vertor
  {
    tangent_.resize(2);
    tangent_(0) = -normal_(1);
    tangent_(1) = normal_(0);
  }
}

std::shared_ptr<siconos::mechanics::fem::ContactDetection::ContactingNode>
siconos::mechanics::fem::ContactDetection::find_contacting_node(size_t node_index) {
  auto it = std::find_if(contacting_nodes_.begin(), contacting_nodes_.end(),
                         [node_index](std::shared_ptr<ContactingNode> node) {
                           return node_index == node->node_index;
                         });
  if (it != contacting_nodes_.end())
    return *it;
  else
    return nullptr;
}

void siconos::mechanics::fem::ContactDetection::updateInteractions(
    std::shared_ptr<siconos::simulation::Simulation> simulation) {
  // std::cout<< "\nCall to updateInteractions in ContactDetection" <<
  // std::endl;

  auto displacement = fesolid_->q_read();
  auto solid = simulation->nonSmoothDynamicalSystem();

  // Update the list of contacting node by brute contact detection
  // contacting_nodes_.clear();
  for (auto node : contacting_node_zone_) {
    if (contact_condition_(*node)) {
      auto dof_index = node->global_dof_index()[0];
      if (!find_contacting_node(dof_index)) {
        auto cn = std::make_shared<ContactingNode>(node, node->global_dof_index()[0]);
        contacting_nodes_.insert(cn);
      }
    } else {  // No contact -> remove not if present in the vector of contacting nodes
      auto cn = find_contacting_node(node->global_dof_index()[0]);
      if (cn) {
        if (cn->inter_) simulation->unlink(cn->inter_);
        contacting_nodes_.erase(cn);
      }
    }
  }

  // update/create Interaction for contacting points
  for (auto cn : contacting_nodes_) {
    auto node = cn->node_;
    auto node_idx = node->global_dof_index()[0];
    // contact point: projection of the node on the plane n . x = -initial_gap
    siconos::algebra::SiconosVector2 position, normal;
    position << node->x() + displacement(node_idx),
        node->y() + displacement(node->global_dof_index()[1]);
    normal << normal_(0), normal_(1);
    siconos::algebra::SiconosVector2 pc2 =
        position - (normal.dot(position) + initial_gap_) * normal;
    if (cn->inter_)  // update interaction->relation
    {
      // std::cout << "update interaction" << std::endl;

      if (contact_frame_dimension_ == 2) {
        auto r = std::dynamic_pointer_cast<siconos::mechanics::fem::NodeFem2d2DR>(
            cn->inter_->relation());
        assert(r);
        r->updateContactPoint(pc2, normal_, tangent_);
      } else {
        auto r = std::dynamic_pointer_cast<siconos::mechanics::fem::NodeFem1d2DR>(
            cn->inter_->relation());
        assert(r);
        r->updateContactPoint(pc2, normal_);
      }

    } else  // create an interaction and link
    {
      // std::cout << "create interaction" << std::endl;
      std::shared_ptr<siconos::modeling::Relation> relation;
      if (contact_frame_dimension_ == 2) {
        relation = std::make_shared<siconos::mechanics::fem::NodeFem2d2DR>(cn->node_, pc2,
                                                                           normal_, tangent_);
      } else {
        relation =
            std::make_shared<siconos::mechanics::fem::NodeFem1d2DR>(cn->node_, pc2, normal_);
      }
      auto inter = std::make_shared<siconos::modeling::Interaction>(nslaw_, relation);
      cn->inter_ = inter;
      // link the interaction and the dynamical system
      solid->link(inter, fesolid_);
    }
  }
}

siconos::mechanics::fem::RigidEdgeContactDetection::RigidEdgeContactDetection(
    std::shared_ptr<siconos::mechanics::fem::FiniteElementLinearTIDS> fesolid)
    : InteractionManager(), fesolid_(fesolid) {
  if (!fesolid_) THROW_EXCEPTION("RigidEdgeContactDetection: null solid");
}

std::size_t siconos::mechanics::fem::RigidEdgeContactDetection::addObstacle(
    const std::vector<std::shared_ptr<siconos::mechanics::fem::FENode>>& candidates,
    const std::vector<Vector2>& polygon, bool closed,
    std::shared_ptr<siconos::modeling::LagrangianDS> body,
    std::shared_ptr<siconos::modeling::NonSmoothLaw> nslaw, double activation_distance,
    double edge_tolerance) {
  if (!nslaw) THROW_EXCEPTION("RigidEdgeContactDetection: null nonsmooth law");
  if (body && body->dimension() != 3)
    THROW_EXCEPTION(
        "RigidEdgeContactDetection: the rigid body must have 3 dofs (x, y, theta)");
  auto nv = polygon.size();
  if (nv < 2 || (closed && nv < 3))
    THROW_EXCEPTION("RigidEdgeContactDetection: not enough vertices");
  Obstacle o;
  o.candidates = candidates;
  o.body = body;
  o.nslaw = nslaw;
  o.activation_distance = activation_distance;
  o.edge_tolerance = edge_tolerance;
  for (std::size_t i = 0; i + 1 < nv; i++) o.edges.emplace_back(polygon[i], polygon[i + 1]);
  if (closed) o.edges.emplace_back(polygon[nv - 1], polygon[0]);
  obstacles_.push_back(std::move(o));
  return obstacles_.size() - 1;
}

std::pair<double, double> siconos::mechanics::fem::RigidEdgeContactDetection::edgeCoordinates(
    const Vector2& P, const Vector2& a, const Vector2& b,
    const siconos::algebra::SiconosVector& qb) {
  Vector2 t = (b - a).normalized();
  Vector2 n(t.y(), -t.x());
  Vector2 A = a;
  if (qb.size() == 3) {
    double c = std::cos(qb(2)), s = std::sin(qb(2));
    Eigen::Matrix2d R;
    R << c, -s, s, c;
    A = Vector2(qb(0), qb(1)) + R * a;
    t = R * t;
    n = R * n;
  }
  Vector2 d = P - A;
  return {n.dot(d), t.dot(d)};
}

void siconos::mechanics::fem::RigidEdgeContactDetection::updateInteractions(
    std::shared_ptr<siconos::simulation::Simulation> simulation) {
  auto u = fesolid_->q_read();
  for (auto& o : obstacles_) {
    siconos::algebra::SiconosVector qb =
        o.body ? siconos::algebra::SiconosVector(o.body->q_read())
               : siconos::algebra::SiconosVector(0);
    for (const auto& node : o.candidates) {
      auto dofs = node->global_dof_index();
      Vector2 P(node->x() + u(dofs[0]), node->y() + u(dofs[1]));
      // the edges on which the projection of the node falls (with the tolerance)
      auto key = static_cast<std::size_t>(dofs[0]);
      auto it = o.contacts.find(key);
      std::size_t best = 0;
      bool contact = false;
      double g_best = -std::numeric_limits<double>::infinity();
      for (std::size_t i = 0; i < o.edges.size(); i++) {
        auto [g, s] = edgeCoordinates(P, o.edges[i].first, o.edges[i].second, qb);
        double length = (o.edges[i].second - o.edges[i].first).norm();
        if (s < -o.edge_tolerance || s > length + o.edge_tolerance) continue;
        // a contact keeps its edge while its projection stays on it: at a vertex the two
        // edges have nearly the same gap, and a switch decided by round-off would rotate
        // the contact frame under the (warm-started) reaction
        if (it != o.contacts.end() && it->second.edge == i) {
          best = i;
          g_best = g;
          contact = g < o.activation_distance;
          break;
        }
        if (g > g_best) {  // otherwise: largest signed distance (convex polygon)
          g_best = g;
          best = i;
          contact = g < o.activation_distance;
        }
      }

      if (contact) {
        if (it == o.contacts.end()) {
          auto relation = std::make_shared<siconos::mechanics::fem::NodeRigidEdge2DR>(
              node, o.edges[best].first, o.edges[best].second);
          auto inter = std::make_shared<siconos::modeling::Interaction>(o.nslaw, relation);
          simulation->link(inter, fesolid_, o.body);
          o.contacts[key] = {node, inter, best};
        } else if (it->second.edge != best) {
          auto relation = std::static_pointer_cast<siconos::mechanics::fem::NodeRigidEdge2DR>(
              it->second.interaction->relation());
          relation->setEdge(o.edges[best].first, o.edges[best].second);
          it->second.edge = best;
        }
      } else if (it != o.contacts.end()) {
        simulation->unlink(it->second.interaction);
        o.contacts.erase(it);
      }
    }
  }
}
