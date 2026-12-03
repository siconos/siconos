// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef MIXEDPROBLEM_H
#define MIXEDPROBLEM_H

/*!\file MixedProblem.h
  Definition of a structure to handle mixed problems combining
  friction-contact (2D) and plasticity models.
*/

#include <stdio.h>

#include "MixedProblems_options.h"
#include "NumericsFwd.h"
#include "NumericsMatrix.h"
#include "PlasticityProblem.h"  // PlasticityStressCoordinates, PlasticityVonMisesHypothesis
#include "SiconosConfig.h"

/**
 * Enum to identify the type of model for each block in the mixed problem.
 */
enum MixedModelType {
  MIXED_MODEL_UNKNOWN = 0,
  MIXED_MODEL_FRICTION_2D,
  MIXED_MODEL_FRICTION_3D,
  MIXED_MODEL_ROLLING_FRICTION_2D,
  MIXED_MODEL_ROLLING_FRICTION_3D,
  MIXED_MODEL_VON_MISES,
  MIXED_MODEL_DRUCKER_PRAGER
};
typedef enum MixedModelType MixedModelType;

/**
 * Structure for Friction-Contact 2D model parameters.
 */
struct Mixed_Friction2D_model {
  double* mu;
};
typedef struct Mixed_Friction2D_model Mixed_Friction2D_model;

/**
 * Structure for Friction-Contact 3D model parameters.
 */
struct Mixed_Friction3D_model {
  double* mu;
};
typedef struct Mixed_Friction3D_model Mixed_Friction3D_model;

/**
 * Structure for Rolling Friction-Contact 2D model parameters.
 */
struct Mixed_RollingFriction2D_model {
  double* mu;  /* friction coefficient */
  double* mur; /* rolling friction coefficient */
};
typedef struct Mixed_RollingFriction2D_model Mixed_RollingFriction2D_model;

/**
 * Structure for Rolling Friction-Contact 3D model parameters.
 */
struct Mixed_RollingFriction3D_model {
  double* mu;  /* friction coefficient */
  double* mur; /* rolling friction coefficient */
};
typedef struct Mixed_RollingFriction3D_model Mixed_RollingFriction3D_model;

/**
 * Structure for Von Mises plasticity model parameters (see Plasticity_VonMises_model):
 * yield stress per element and hypothesis of the block (plane strain cylinder by default,
 * plane stress ellipsoid, ball). The array is not owned by the MixedProblem.
 */
struct Mixed_VonMises_model {
  double* sigma_y;
  /** yield set (default PLASTICITY_VONMISES_PLANE_STRAIN); PLASTICITY_VONMISES_PLANE_STRESS
      is rewritten as a ball by mixedProblem_driver (see PlasticityVonMisesHypothesis) */
  PlasticityVonMisesHypothesis hypothesis;
};
typedef struct Mixed_VonMises_model Mixed_VonMises_model;

/**
 * Structure for Drucker-Prager plasticity model parameters (see
 * Plasticity_DruckerPrager_model): K = { ||sigma_T|| <= eta sigma_N + c } for each cone, theta
 * the dilatancy coefficient. The arrays are not owned by the MixedProblem.
 */
struct Mixed_DruckerPrager_model {
  double* eta;
  double* theta;
  double* cohesion; /**< cohesion c per cone, NULL: no cohesion */
};
typedef struct Mixed_DruckerPrager_model Mixed_DruckerPrager_model;

/**
 * Union to hold model-specific parameters.
 */
union MixedModelUnion {
  Mixed_Friction2D_model* friction2d;
  Mixed_Friction3D_model* friction3d;
  Mixed_RollingFriction2D_model* rolling_friction2d;
  Mixed_RollingFriction3D_model* rolling_friction3d;
  Mixed_VonMises_model* von_mises;
  Mixed_DruckerPrager_model* drucker_prager;
  void* generic;
};
typedef union MixedModelUnion MixedModelUnion;

/**
 * Structure describing a single block/sub-problem in the mixed problem.
 * Each block has its own model type and parameters.
 */
struct MixedProblemBlock {
  /** Start index in the global vector (0-based) */
  int start_index;

  /** Dimension of this block (2 for friction 2D, 3 for plasticity 2D) */
  int dimension;

  /** Number of elements (contacts/cones) in this block */
  int num_elements;

  /** Model type for this block */
  MixedModelType model_type;

  /** Model-specific parameters */
  MixedModelUnion model;

  /** Coordinates of the stresses (and strain rates) of a plasticity block (Drucker-Prager,
      Von Mises): cone coordinates (default) or Cartesian (Mandel, Voigt), see
      PlasticityStressCoordinates. mixedProblem_driver writes the problem once in cone
      coordinates. Ignored for the friction blocks. */
  PlasticityStressCoordinates stress_coordinates;
};
typedef struct MixedProblemBlock MixedProblemBlock;

/**
 * The main structure that defines a Mixed problem.
 *
 * This structure combines multiple physical models (friction-contact and plasticity)
 * sharing a common matrix M and vector q.
 */
struct MixedProblem {
  /** Total dimension of the problem (sum of all block dimensions) */
  int total_dimension;

  /** Number of blocks/sub-problems */
  int num_blocks;

  /** Array of blocks describing each sub-problem */
  MixedProblemBlock* blocks;

  /**
   * Matrix M shared by all blocks.
   * Size: total_dimension x total_dimension
   */
  RawNumericsMatrix* M;

  /**
   * Vector q shared by all blocks.
   * Size: total_dimension
   */
  double* q;

  /** 1: mixedProblem_free also frees M, q and the parameter arrays of the blocks (problems
      read from a file, Python); 0 (default): they belong to the caller */
  int owns_data;

  /** optional block structure of M (NULL if none), owned by the caller, never freed by
      mixedProblem_free: \f$ M = C - B_2 A^{-1} B_1 \f$ (see PlasticitySchurStructure), with
      C block diagonal on the elements: schur->C holds 9 values per element in the order of
      the blocks (column-major 3x3, the dim x dim part used; zero for frictional contacts).
      For the FEM problems (globalMixedProblem_driver): A = W_rr,
      B_1 = [-H_kr, W_rc H_c^{-T}], B_2 = [H_kr^T; H_c^{-1} W_cr].
      Built by globalMixedProblem_driver; used by SICONOS_MIXED_NSN to solve its Newton
      systems on the velocities (SICONOS_MIXED_NSN_IPARAM_NEWTON_SYSTEM, see
      MixedProblem_nsn.c) and
      mapped by the change of variables of mixedProblem_driver. */
  PlasticitySchurStructure* schur;
};
/* typedef MixedProblem: NumericsFwd.h */

#if defined(__cplusplus) && !defined(BUILD_AS_CPP)
extern "C" {
#endif

/**
 * Create an empty MixedProblem.
 * \return a pointer to a new empty MixedProblem
 */
MixedProblem* mixedProblem_new(void);

/**
 * Create a MixedProblem with given data.
 *
 * \param[in] num_blocks number of blocks
 * \param[in] M the NumericsMatrix (shared)
 * \param[in] q the q vector (shared)
 * \return a pointer to a new MixedProblem
 */
MixedProblem* mixedProblem_new_with_data(int num_blocks, NumericsMatrix* M, double* q);

/**
 * Free a MixedProblem.
 *
 * \param[in,out] problem the problem to free
 */
void mixedProblem_free(MixedProblem* problem);

/**
 * Display a MixedProblem.
 *
 * \param[in] problem the problem to display
 */
void mixedProblem_display(MixedProblem* problem);

/**
 * Add a block to the mixed problem.
 *
 * \param[in,out] problem the mixed problem
 * \param[in] block_index index of the block to set (0 to num_blocks-1)
 * \param[in] start_index start index in global vector
 * \param[in] dimension dimension of this block
 * \param[in] num_elements number of elements
 * \param[in] model_type type of model
 * \return 0 if successful
 */
int mixedProblem_set_block(MixedProblem* problem, int block_index, int start_index,
                           int dimension, int num_elements, MixedModelType model_type);

/**
 * Set Friction-Contact 2D parameters for a block.
 *
 * \param[in,out] problem the mixed problem
 * \param[in] block_index index of the block
 * \param[in] mu array of friction coefficients (size: num_elements)
 * \return 0 if successful
 */
int mixedProblem_set_friction2d_params(MixedProblem* problem, int block_index, double* mu);

/**
 * Set Friction-Contact 3D parameters for a block.
 *
 * \param[in,out] problem the mixed problem
 * \param[in] block_index index of the block
 * \param[in] mu array of friction coefficients (size: num_elements)
 * \return 0 if successful
 */
int mixedProblem_set_friction3d_params(MixedProblem* problem, int block_index, double* mu);

/**
 * Set Rolling Friction-Contact 2D parameters for a block.
 *
 * \param[in,out] problem the mixed problem
 * \param[in] block_index index of the block
 * \param[in] mu array of friction coefficients (size: num_elements)
 * \param[in] mur array of rolling friction coefficients (size: num_elements)
 * \return 0 if successful
 */
int mixedProblem_set_rolling_friction2d_params(MixedProblem* problem, int block_index,
                                               double* mu, double* mur);

/**
 * Set Rolling Friction-Contact 3D parameters for a block.
 *
 * \param[in,out] problem the mixed problem
 * \param[in] block_index index of the block
 * \param[in] mu array of friction coefficients (size: num_elements)
 * \param[in] mur array of rolling friction coefficients (size: num_elements)
 * \return 0 if successful
 */
int mixedProblem_set_rolling_friction3d_params(MixedProblem* problem, int block_index,
                                               double* mu, double* mur);

/**
 * Set Von Mises parameters for a block.
 *
 * \param[in,out] problem the mixed problem
 * \param[in] block_index index of the block
 * \param[in] sigma_y array of yield stresses (size: num_elements)
 * \return 0 if successful
 */
int mixedProblem_set_vonmises_params(MixedProblem* problem, int block_index, double* sigma_y);

/**
 * Set Drucker-Prager parameters for a block.
 *
 * \param[in,out] problem the mixed problem
 * \param[in] block_index index of the block
 * \param[in] eta array of cone coefficients (size: num_elements)
 * \param[in] theta array of dilatancy coefficients (size: num_elements)
 * \return 0 if successful
 */
int mixedProblem_set_druckerprager_params(MixedProblem* problem, int block_index, double* eta,
                                          double* theta);

/**
 * Set the cohesion of a Drucker-Prager block (after mixedProblem_set_druckerprager_params).
 * The cone of element e is then { ||sigma_T|| <= eta_e sigma_N + c_e } (eta_e > 0 if
 * c_e != 0).
 *
 * \param[in,out] problem the mixed problem
 * \param[in] block_index index of the block
 * \param[in] cohesion array of cohesions (size: num_elements, not owned), NULL: no cohesion
 * \return 0 if successful
 */
int mixedProblem_set_druckerprager_cohesion(MixedProblem* problem, int block_index,
                                            double* cohesion);

/**
 * Set the hypothesis of a Von Mises block (plane strain cylinder by default, plane stress
 * ellipsoid, ball; see PlasticityVonMisesHypothesis).
 *
 * \param[in,out] problem the mixed problem
 * \param[in] block_index index of the block (Von Mises model with parameters set)
 * \param[in] hypothesis the hypothesis
 * \return 0 if successful
 */
int mixedProblem_set_vonmises_hypothesis(MixedProblem* problem, int block_index,
                                         PlasticityVonMisesHypothesis hypothesis);

/**
 * Set the coordinates of the stresses of a plasticity block (Drucker-Prager or Von Mises):
 * cone coordinates (default) or Cartesian, Mandel or Voigt notation (see
 * PlasticityStressCoordinates). The strain rates are in the dual coordinates.
 *
 * \param[in,out] problem the mixed problem
 * \param[in] block_index index of the block
 * \param[in] coordinates the coordinates
 * \return 0 if successful
 */
int mixedProblem_set_stress_coordinates(MixedProblem* problem, int block_index,
                                        PlasticityStressCoordinates coordinates);

/**
 * Change of variables of the elements of a block, s_e = T y_e (see
 * plasticity_2d_change_of_variables): for a plasticity block in Cartesian coordinates and/or
 * a Von Mises block in plane stress, y_e are the variables of the solvers (cone
 * coordinates, ball). The same T for all the elements of the block.
 *
 * \param[in] block the block
 * \param[out] T the 3x3 map (row-major)
 * \param[out] Tinv its inverse (row-major)
 * \return 1 if T != I, 0 otherwise (friction blocks, cone coordinates without plane stress)
 */
int mixedProblem_block_change_of_variables(const MixedProblemBlock* block, double T[9],
                                           double Tinv[9]);

/**
 * Write a MixedProblem in a text file (format "MIXED_PROBLEM 1", see MixedProblem_io.c):
 * blocks (model, rows, coordinates, hypothesis, cohesion), M (NM_write_in_file), q and the
 * parameters of the blocks, with %.17g.
 *
 * \param[in] problem the problem
 * \param[in,out] file the file
 * \return 0 if successful
 */
int mixedProblem_printInFile(MixedProblem* problem, FILE* file);

/** mixedProblem_printInFile into a file given by its name. \return 0 if successful */
int mixedProblem_printInFilename(MixedProblem* problem, const char* filename);

/**
 * Read a MixedProblem written by mixedProblem_printInFile. The problem owns its data
 * (owns_data = 1: freed by mixedProblem_free).
 *
 * \param[in] file the file
 * \return the problem, NULL on error
 */
MixedProblem* mixedProblem_newFromFile(FILE* file);

/** mixedProblem_newFromFile from a file given by its name. \return the problem or NULL */
MixedProblem* mixedProblem_new_from_filename(const char* filename);

/**
 * \return 1 if some block of the problem needs a change of variables
 * (mixedProblem_block_change_of_variables), 0 otherwise
 */
int mixedProblem_has_change_of_variables(MixedProblem* problem);

/**
 * Solve the problem written once in the variables of the solvers (see mixedProblem_driver):
 * y = T^{-1} z (warm start), M_y = T^T M T, q_y = T^T q, then z = T y, w = T^{-T} w_y.
 * Called by mixedProblem_driver.
 *
 * \param[in] problem the problem (blocks in Cartesian coordinates / plane stress)
 * \param[in,out] z initial guess / solution, in the coordinates of the problem
 * \param[out] w w = M z + q, in the coordinates of the problem
 * \param[in,out] options solver options
 * \return the info of the solver
 */
int mixedProblem_driver_change_of_variables(MixedProblem* problem, double* z, double* w,
                                            SolverOptions* options);

/**
 * Get the string representation of a model type.
 *
 * \param[in] model_type the model type
 * \return string description
 */
const char* mixedModelType_to_string(MixedModelType model_type);

/**
 * General driver for Mixed Problems.
 *
 * Plasticity blocks in Cartesian coordinates and Von Mises blocks in plane stress are
 * rewritten once in the variables of the solvers, y = T^{-1} s on each element of these
 * blocks (T = I elsewhere): M_y = T^T M T, q_y = T^T q (storage of M kept), the problem is
 * solved and the solution mapped back, s = T y, w = T^{-T} w_y (see
 * mixedProblem_block_change_of_variables).
 *
 * \param[in] problem the MixedProblem to solve
 * \param[in,out] z initial guess (warm start; z = 0 for a cold start) / solution
 *   (size: problem->total_dimension)
 * \param[out] w w = M z + q (size: problem->total_dimension)
 * \param[in,out] options solver options structure
 * \return 0 if successful, error code otherwise
 */
int mixedProblem_driver(MixedProblem* problem, double* z, double* w, SolverOptions* options);

/**
 * Diagonal block (dim x dim) of element `elem` (global element number, i.e. block row number
 * in a sparse-block M) starting at row `row` of M. The specialised
 * NM_extract_diag_block{2,3,5} assume row = dim * elem, which holds when all the previous
 * elements have the same dimension; otherwise the generic NM_extract_diag_block is used. For
 * a NM_SPARSE M whose sparse_block holds the diagonal blocks of the elements
 * (mixedProblem_extract_diagonal_blocks, set by mixedProblem_driver), the block is read there
 * without copy. Used by the NSGS (local problems), the NSN (rho of the natural map) and
 * mixedProblem_compute_error (rho of the error).
 *
 * \param[in] M the matrix
 * \param[in] elem element number
 * \param[in] row first row of the element
 * \param[in] dim dimension of the element
 * \param[in] buffer dim x dim buffer
 * \return the block (column-major): for a sparse-block M (or the extracted diagonal blocks)
 *   the block of the SBM (no copy), otherwise `buffer`, filled
 */
double* mixedProblem_extract_diag_block(NumericsMatrix* M, int elem, size_t row, int dim,
                                        double* buffer);

/**
 * Diagonal blocks of the elements of a problem with a NM_SPARSE M, extracted once: a
 * sparse-block matrix with one block per element (sizes of the elements, which must tile the
 * rows of M in order). mixedProblem_driver sets it as M->sparse_block during the solve (as
 * the FrictionContact and Plasticity NSGS with NM_extract_diagonal_blocks), so that the
 * solvers read the diagonal blocks without extracting them at each sweep.
 *
 * \param[in] problem the problem
 * \return the matrix (to be freed with SBM_free(., SBM_FREE_ALL)), NULL if M is not NM_SPARSE
 *   or the elements do not tile its rows
 */
SparseBlockStructuredMatrix* mixedProblem_extract_diagonal_blocks(MixedProblem* problem);

#if defined(__cplusplus) && !defined(BUILD_AS_CPP)
}
#endif

#endif /* MIXEDPROBLEM_H */
