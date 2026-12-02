// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef FEMTOOLS
#define FEMTOOLS

#include <FENode.hpp>
#include <FiniteElementLinearTIDS.hpp>
#include <SiconosKernel.hpp>
#include <functional>
#include <optional>
#include <set>

/** @file FemTools.hpp toolbox of functions to handle finite element model with Siconos
 */

namespace siconos::mechanics::fem {

/** Names to identify properly gmsh tags*/
enum class MeshTags : int {
  bulk_material,
  boundary_conditions,
  applied_forces,
};

/** Map between explicit names (enum) and gmsh tag value (ing)*/
using Tags = std::map<MeshTags, int>;

/** A default conf for tags and their associated values*/
const inline Tags default_tags = {{siconos::mechanics::fem::MeshTags::bulk_material, 1},
                                  {siconos::mechanics::fem::MeshTags::boundary_conditions, 2},
                                  {siconos::mechanics::fem::MeshTags::applied_forces, 3}};

/** Function type used to activate (or not) contact at a given node */
using ContactConditionFunction = std::function<bool(const siconos::mechanics::fem::FENode&)>;

/** @brief Build a dynamical system (Lagrangian linear) from a gmsh file
 *
 *  @param[in] gmsh_filename input file name (must be gmsh 2)
 *  @param[in] tags tags map (must fit with MeshTags allowed values).
 *  @param[in] material description of material properties of the elements
 *   (those tagged with tags[bulk_material])
 *  @param nodal_forces a vector of forces values to be applied on nodes listed with tag
 *   MeshTags::applied_forces. usefull only if applied_forces key is present in tags.
 *   Use {} if  not.
 *  @param bc_dof_index a vector of dof for which dirichlet BC must be applied (nodes with tag
 *   MeshTags::boundary_conditions) usefull only if boundary_conditions key is present in tags.
 *   Use {} if not.
 */
std::shared_ptr<siconos::mechanics::fem::FiniteElementLinearTIDS>
build_dynamicalsystem_from_gmsh(std::string gmsh_filename, Tags& tags,
                                const Material& material,
                                const siconos::algebra::SiconosVector& nodal_forces,
                                const std::vector<int>& bc_dof_index);

/** @brief A class dedicated to automatic contact detection
 *   for a pre-defined FiniteElementLinearTIDS and its associated FiniteElementModel
 *
 */
class ContactDetection : public siconos::simulation::InteractionManager {
 protected:
  double initial_gap_{0.};

  /** Normal vector at contact */
  siconos::algebra::SiconosVector normal_;

  /** Tangent vector at contact */
  siconos::algebra::SiconosVector tangent_;

  /** Non smooth law  */
  std::shared_ptr<siconos::modeling::NonSmoothLaw> nslaw_{nullptr};

  /** Dimension */
  unsigned int contact_frame_dimension_ = 1;

  /** Associated finite element model */
  std::shared_ptr<siconos::mechanics::fem::FiniteElementModel> femodel_{nullptr};

  /** Associated dynamical system */
  std::shared_ptr<siconos::mechanics::fem::FiniteElementLinearTIDS> fesolid_{nullptr};

  /** Set of nodes (from finite element model) that may be in contact */
  std::vector<std::shared_ptr<siconos::mechanics::fem::FENode>> contacting_node_zone_ = {};

  /** Function used to activate or not a contact */
  ContactConditionFunction contact_condition_{nullptr};

  /** Internal structure used to define an active contact node */
  struct ContactingNode {
    std::shared_ptr<siconos::mechanics::fem::FENode> node_{nullptr};
    std::shared_ptr<siconos::modeling::Interaction> inter_{nullptr};
    std::size_t node_index{0};

    ContactingNode(std::shared_ptr<siconos::mechanics::fem::FENode> node, size_t index)
        : node_(node), node_index(index) {}
  };

  /** Set of nodes where contact is currently active */
  std::set<std::shared_ptr<ContactingNode>> contacting_nodes_ = {};

 public:
  /** @brief constructor
   *  @param[in] initial_gap
   *  @param[in] normal normal vector
   *  @param[in] nslaw nonsmooth law
   *  @param[in] fesolid dynamical system
   *  @param[in] func lambda function used to activate (or not) the contact for a node
   *  @param[in, optional] contact_condition_tag tag (in gmsh file) to identify nodes where
   *   contact could occur If not set, use all nodes of the FE model.
   */
  ContactDetection(double initial_gap, const siconos::algebra::SiconosVector& normal,
                   std::shared_ptr<siconos::modeling::NonSmoothLaw> nslaw,
                   std::shared_ptr<siconos::mechanics::fem::FiniteElementLinearTIDS> fesolid,
                   const ContactConditionFunction& func,
                   const std::optional<int>& contact_condition_tag = std::nullopt);

  virtual ~ContactDetection() noexcept = default;

  // shoud be done with find and a lambda function
  std::shared_ptr<ContactingNode> find_contacting_node(std::size_t node_index);

  /** Called by Simulation after updating positions prior to starting
   * the Newton loop. */
  void updateInteractions(std::shared_ptr<siconos::simulation::Simulation> simulation);
};

/** @brief Contact detection between nodes of a finite element solid and the edges of rigid
 *  convex polygons (obstacles): 2D rigid bodies with q = (x, y, theta), or fixed obstacles.
 *
 *  One manager per simulation (Simulation takes a single InteractionManager): the obstacles
 *  are added with addObstacle. The polygon of an obstacle is given by its vertices in the
 *  body frame (world frame for a fixed obstacle), counterclockwise, so that the outward
 *  normal of each edge is on the right of its direction (see NodeRigidEdge2DR). Closed
 *  polygon: edges v_i -> v_{i+1} and v_{n-1} -> v_0; open polyline (e.g. a floor, the
 *  obstacle below it: vertices from right to left): edges v_i -> v_{i+1} only.
 *
 *  At each step (positions at the beginning of the step), for each obstacle and each of its
 *  candidate nodes P:
 *  - for every edge i: g_i = n_i . (P - A_i), s_i = t_i . (P - A_i); only the edges with
 *    -edge_tolerance <= s_i <= L_i + edge_tolerance (the projection of the node falls on
 *    the edge) are considered;
 *  - a node already in contact keeps its edge while it is considered: at a vertex two
 *    edges have nearly the same gap, and a switch decided by round-off would rotate the
 *    contact frame under the (warm-started) reaction;
 *  - otherwise the edge of the node is i* = argmax g_i over the considered edges (for a
 *    convex polygon, the signed distance to the boundary);
 *  - the node is a contact if g_{i*} < activation_distance.
 *  The edge tolerance extends the edges at their ends: a node that slides past a vertex
 *  stays in contact with the edge while it is within the tolerance (node-to-segment
 *  contacts do not see the penetration of a vertex of the polygon into the solid).
 *  A contact gets an Interaction (NodeRigidEdge2DR, the nonsmooth law of the obstacle)
 *  linking the solid and the body; its edge is updated when the node changes edge, and the
 *  Interaction is unlinked when the node is no longer a contact (it leaves the edge, or the
 *  gap exceeds the activation distance). Contacts at a vertex of the polygon (projection
 *  outside every edge) are not detected.
 *
 *  The activation distance must be larger than the largest gap that can close within a
 *  step (|relative normal velocity| h), so that a contact exists before it closes; the
 *  one-step integrator then decides whether it is active.
 */
class RigidEdgeContactDetection : public siconos::simulation::InteractionManager {
 public:
  using Vector2 = siconos::algebra::SiconosVector2;

  /** a detected contact */
  struct Contact {
    std::shared_ptr<siconos::mechanics::fem::FENode> node{nullptr};
    std::shared_ptr<siconos::modeling::Interaction> interaction{nullptr};
    std::size_t edge{0};
  };

  /** an obstacle and its contacts */
  struct Obstacle {
    std::vector<std::shared_ptr<siconos::mechanics::fem::FENode>> candidates = {};
    /** rigid body (q = (x, y, theta)), nullptr for a fixed obstacle */
    std::shared_ptr<siconos::modeling::LagrangianDS> body{nullptr};
    /** edges (a, b) in the body frame */
    std::vector<std::pair<Vector2, Vector2>> edges = {};
    std::shared_ptr<siconos::modeling::NonSmoothLaw> nslaw{nullptr};
    double activation_distance{0.};
    double edge_tolerance{0.};
    /** contacts, by node (first dof index of the node) */
    std::map<std::size_t, Contact> contacts = {};
  };

 protected:
  std::shared_ptr<siconos::mechanics::fem::FiniteElementLinearTIDS> fesolid_{nullptr};
  std::vector<Obstacle> obstacles_ = {};

 public:
  /** @brief constructor
   *  @param fesolid finite element solid
   */
  explicit RigidEdgeContactDetection(
      std::shared_ptr<siconos::mechanics::fem::FiniteElementLinearTIDS> fesolid);

  virtual ~RigidEdgeContactDetection() noexcept = default;

  /** @brief add an obstacle
   *  @param candidates nodes of the solid that may come into contact with it
   *  @param polygon vertices, counterclockwise, in the body frame (world frame without
   *   body)
   *  @param closed true: closed polygon, false: open polyline
   *  @param body rigid body with q = (x, y, theta), nullptr for a fixed obstacle
   *  @param nslaw nonsmooth law of the contacts (NewtonImpactNSL: size 1,
   *   NewtonImpactFrictionNSL of size 2)
   *  @param activation_distance a contact is created when the gap is below this distance
   *  @param edge_tolerance extension of the edges at both ends for the projection test
   *  @return index of the obstacle
   */
  std::size_t addObstacle(
      const std::vector<std::shared_ptr<siconos::mechanics::fem::FENode>>& candidates,
      const std::vector<Vector2>& polygon, bool closed,
      std::shared_ptr<siconos::modeling::LagrangianDS> body,
      std::shared_ptr<siconos::modeling::NonSmoothLaw> nslaw, double activation_distance,
      double edge_tolerance = 0.);

  /** gap g and abscissa s of the point P with respect to the edge (a, b) (body frame) of a
   *  body at q_b = (x, y, theta) (q_b empty: fixed edge) */
  static std::pair<double, double> edgeCoordinates(const Vector2& P, const Vector2& a,
                                                   const Vector2& b,
                                                   const siconos::algebra::SiconosVector& qb);

  /** current contacts of an obstacle, by node (first dof index of the node) */
  inline const std::map<std::size_t, Contact>& contacts(std::size_t obstacle = 0) const {
    return obstacles_.at(obstacle).contacts;
  }

  /** Called by Simulation after updating positions prior to starting
   * the Newton loop. */
  void updateInteractions(
      std::shared_ptr<siconos::simulation::Simulation> simulation) override;
};
}  // namespace siconos::mechanics::fem
#endif
