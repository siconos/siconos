// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef PLASTICITYPROBLEM_H
#define PLASTICITYPROBLEM_H

/*!\file PlasticityProblem.h
  Definition of a structure to handle Plasticity problems.
*/
#include <stdio.h>  // for FILE

#include "NumericsFwd.h"     // for NumericsMatrix
#include "NumericsMatrix.h"  // for RawNumericsMatrix

/**
    Enum to identify the type of plasticity model.
*/
enum PlasticityModelType {
  PLASTICITY_MODEL_UNKNOWN = 0,    /**< Unknown or uninitialized model */
  PLASTICITY_MODEL_DRUCKER_PRAGER, /**< Drucker-Prager model (eta, theta) */
  PLASTICITY_MODEL_VON_MISES       /**< Von Mises model (yield stress) */
};

typedef enum PlasticityModelType PlasticityModelType;

/**
    Coordinates in which the stress sigma (and the strain rate w = M sigma + q) of each
    element are given (see docs/devel/PLASTICITY.md).

    The solvers work in cone coordinates sigma_c = (sigma_N, sigma_T1, sigma_T2), with
    sigma_N = -(sxx + syy)/sqrt(2) (compression positive), sigma_T1 = (sxx - syy)/sqrt(2),
    sigma_T2 = sqrt(2) sxy (orthonormal basis of the 2x2 symmetric tensors).
    In mechanics terms these are hydrostatic-deviatoric coordinates: sigma_N is the
    hydrostatic (spherical) part, (sigma_T1, sigma_T2) the components of the deviator; the
    basis is the 2D Cartesian form of the Haigh-Westergaard frame. The name "cone" comes from
    the second-order cone of the Drucker-Prager model (N/T as in friction); the coordinates
    themselves do not depend on the model (the Von Mises yield set is a cylinder).
    With Cartesian coordinates, sigma_c = P s on each element and the strain rate is mapped
    with the dual map, w_c = P^{-T} w_s (the power s.w_s = sigma_c.w_c is preserved):
    plasticity_2d_driver solves once for all the problem in cone coordinates,
    M_c = P^{-T} M P^{-1}, q_c = P^{-T} q, and maps the solution back.
*/
enum PlasticityStressCoordinates {
  /** cone coordinates (sigma_N, sigma_T1, sigma_T2), i.e. hydrostatic-deviatoric
      coordinates (default) */
  PLASTICITY_STRESS_COORDINATES_CONE = 0,
  /** Cartesian, Mandel notation: s = (sxx, syy, sqrt(2) sxy), w = (exx, eyy, sqrt(2) exy);
      P is orthogonal (M_c = P M P^T) */
  PLASTICITY_STRESS_COORDINATES_CARTESIAN_MANDEL = 1,
  /** Cartesian, Voigt notation: s = (sxx, syy, sxy), w = (exx, eyy, 2 exy) */
  PLASTICITY_STRESS_COORDINATES_CARTESIAN_VOIGT = 2
};

typedef enum PlasticityStressCoordinates PlasticityStressCoordinates;

/**
    Drucker-Prager plasticity model parameters.
    This structure contains the model-specific parameters for Drucker-Prager
    plasticity (which includes Mohr-Coulomb as a special case).

    For each cone, with sigma = (sigma_N, sigma_T), the yield set is
      K = { ||sigma_T|| <= eta sigma_N + c },
    c the cohesion (0 if cohesion == NULL). With a = c / eta (eta > 0), K is the cone
    K_eta = { ||sigma_T|| <= eta sigma_N } translated by -a e_N: the problem in
    sigma~ = sigma + a e_N is the problem without cohesion with q~ = q - M a (w is unchanged).
    plasticity_2d_driver performs this translation (see
    plasticity_DruckerPrager_cohesion_shift); the solvers themselves work without cohesion.
*/
struct Plasticity_DruckerPrager_model {
  /** \f$ {\eta} \in {{\mathrm{I\!R}}}^{n_c} \f$, vector of cone coefficients
      (\f$ n_c = \f$ numberOfCones) */
  double* eta;
  /** \f$ {\theta} \in {{\mathrm{I\!R}}}^{n_c} \f$, vector of dilatancy coefficients
      (\f$ n_c = \f$ numberOfCones) */
  double* theta;
  /** \f$ c \in {{\mathrm{I\!R}}}^{n_c} \f$, vector of cohesions (may be NULL: no
      cohesion). Owned by the problem (freed by plasticityProblem_free). */
  double* cohesion;
};

typedef struct Plasticity_DruckerPrager_model Plasticity_DruckerPrager_model;

/**
    Von Mises (J2) yield set of the elements, in cone (hydrostatic-deviatoric) coordinates
    (sigma_N, sigma_T), sigma_y the uniaxial yield stress (see docs/devel/PLASTICITY.md).
*/
enum PlasticityVonMisesHypothesis {
  /** plane strain with szz = (sxx + syy)/2 (incompressible flow): cylinder
      ||sigma_T|| <= sqrt(2/3) sigma_y (default) */
  PLASTICITY_VONMISES_PLANE_STRAIN = 0,
  /** plane stress (szz = 0): ellipsoid sigma_N^2/2 + 3/2 ||sigma_T||^2 <= sigma_y^2.
      plasticity_2d_driver rewrites it once for all as a BALL problem with
      sigma = D y, D = diag(sqrt(2), sqrt(2/3), sqrt(2/3)) (M_y = D M D, q_y = D q,
      w_y = D w); the solvers called directly do not accept it. */
  PLASTICITY_VONMISES_PLANE_STRESS = 1,
  /** ball ||sigma|| <= sigma_y (plane stress in the scaled variables y) */
  PLASTICITY_VONMISES_BALL = 2
};

typedef enum PlasticityVonMisesHypothesis PlasticityVonMisesHypothesis;

/**
    Von Mises plasticity model parameters.
    This structure contains the model-specific parameters for Von Mises
    plasticity (J2 plasticity with associative flow rule).
*/
struct Plasticity_VonMises_model {
  /** \f$ {\sigma_y} \in {{\mathrm{I\!R}}}^{n_c} \f$, vector of yield stresses
      (\f$ n_c = \f$ numberOfCones) */
  double* sigma_y;
  /** yield set: plane strain cylinder (default), plane stress ellipsoid or ball. Saved by
      plasticity_printInFile after sigma_y; files without it are read as plane strain. */
  PlasticityVonMisesHypothesis hypothesis;
};

typedef struct Plasticity_VonMises_model Plasticity_VonMises_model;

/**
    Union to hold model-specific parameters for different plasticity models.
    Use the model_type field in PlasticityProblem to determine which member is active.
*/
union PlasticityModelUnion {
  Plasticity_DruckerPrager_model* drucker_prager; /**< Drucker-Prager model parameters */
  Plasticity_VonMises_model* von_mises;           /**< Von Mises model parameters */
  void* generic;                                  /**< Generic pointer for future models */
};

typedef union PlasticityModelUnion PlasticityModelUnion;

/**
    Optional block structure of the matrix of a PlasticityProblem: M is the Schur complement

    \f[ M = C - B_2 A^{-1} B_1, \f]

    A (n_r x n_r) sparse and invertible, B_1 (n_r x 3 n_c), B_2 (3 n_c x n_r), C block
    diagonal with one 3x3 block per element. For the FEM problems condensed on the element
    stresses (globalPlasticity_driver, GlobalPlasticityProblem.h), with the global iteration
    matrix W = [W_rr, W_rc; W_cr, W_cc] (r: velocities, c: stresses) and y = H_c^T x_c + b:
    A = W_rr, B_1 = W_rc H_c^{-T}, B_2 = H_c^{-1} W_cr, C = H_c^{-1} W_cc H_c^{-T}.

    PLASTICITY_2D_NSN uses it to solve its Newton systems on the r unknowns (velocities)
    after the elimination of the 3x3 stress block of each element, instead of a sparse LU of
    the Jacobian on the stresses (PLASTICITY_NSN_NEWTON_SYSTEM,
    docs/devel/PLASTICITY_NEWTON_LINEAR_SYSTEMS.tex). M must be given as well (it is used by
    the error, the merit functions and the other solvers).

    Ownership: the structure and its matrices belong to the caller (not freed by
    plasticityProblem_free, not copied by plasticity_copy, not saved by
    plasticity_printInFile). The solver keeps work data in it between its calls (workspace:
    PLASTICITY_2D_NSN keeps the pattern of its Newton matrix on the velocities and its
    factorization, reused by the next calls on the same structure); the creator sets
    workspace and workspace_free to NULL and calls plasticitySchurStructure_clear_workspace
    before freeing the structure or changing A, B_1 or B_2.
*/
struct PlasticitySchurStructure {
  /** \f$ n_r \f$, size of A */
  int n_r;
  /** \f$ A \in {\mathrm{I\!R}}^{n_r \times n_r} \f$ (NM_SPARSE) */
  NumericsMatrix* A;
  /** \f$ B_1 \in {\mathrm{I\!R}}^{n_r \times 3 n_c} \f$ (NM_SPARSE) */
  NumericsMatrix* B1;
  /** \f$ B_2 \in {\mathrm{I\!R}}^{3 n_c \times n_r} \f$ (NM_SPARSE) */
  NumericsMatrix* B2;
  /** diagonal blocks of C, 9 values per element (column-major) */
  double* C;
  /** work data of the solver kept between its calls (NULL at creation) */
  void* workspace;
  /** frees workspace (set by the solver that creates it) */
  void (*workspace_free)(void*);
};

typedef struct PlasticitySchurStructure PlasticitySchurStructure;

/**
    The structure that defines a Plasticity problem.
    This is a generic structure that can be used with different plasticity models.
*/
struct PlasticityProblem {
  /** dimension of the stress space */
  int dimension;
  /** the number of  \f$ n_c \f$ */
  int numberOfCones;
  /** \f$ {M} \in {{\mathrm{I\!R}}}^{n \times n} \f$,
     a matrix with \f$ n = d  n_c \f$ stored in NumericsMatrix structure */
  RawNumericsMatrix* M;
  /** \f$ {q} \in {{\mathrm{I\!R}}}^{n} \f$ */
  double* q;
  /** Type of plasticity model (determines which union member is active) */
  PlasticityModelType model_type;
  /** Union containing model-specific parameters.
      Access via: model.drucker_prager, model.von_mises, etc.
      Only valid if model_type != PLASTICITY_MODEL_UNKNOWN */
  PlasticityModelUnion model;
  /** coordinates of the stress and of the strain rate (default: cone coordinates). The
      change of variables is performed by plasticity_2d_driver and
      plasticity_2d_compute_error only; the solvers called directly require cone
      coordinates. Not saved by plasticity_printInFile. */
  PlasticityStressCoordinates stress_coordinates;
  /** optional block structure of M (NULL if none), owned by the caller */
  PlasticitySchurStructure* schur;
};

typedef struct PlasticityProblem PlasticityProblem;

/* Backward compatibility: Plasticity2DProblem is now PlasticityProblem */
typedef PlasticityProblem Plasticity2DProblem;

#if defined(__cplusplus)
extern "C" {
#endif

/**
    Free the work data kept by the solvers in a Schur structure (see PlasticitySchurStructure)
    and set it to NULL; nothing if there is none.

    \param[in,out] schur the structure (NULL: nothing)
*/
void plasticitySchurStructure_clear_workspace(PlasticitySchurStructure* schur);

/**
    Create a new Drucker-Prager model with given parameters.

    \param[in] eta vector of cone coefficients
    \param[in] theta vector of dilatancy coefficients
    \return a pointer to a new Plasticity_DruckerPrager_model structure
*/
Plasticity_DruckerPrager_model* plasticity_DruckerPrager_model_new(double* eta, double* theta);

/**
    Shift of the stress due to the cohesion of a Drucker-Prager problem: a vector of size
    3 n_c with a_N = c / eta and a_T = 0 for each cone, such that sigma + a is in the cone
    without cohesion.

    \param[in] problem the problem
    \param[out] shift newly allocated vector (to be freed by the caller), NULL if the problem
    has no (non-zero) cohesion
    \return 0 if successful, an error code if a cone has eta <= 0 and c != 0
*/
int plasticity_DruckerPrager_cohesion_shift(const PlasticityProblem* problem, double** shift);

/**
    Free a Drucker-Prager model.

    \param[in] model the model to free
*/
void plasticity_DruckerPrager_model_free(Plasticity_DruckerPrager_model* model);

/**
    Create a new Von Mises model with given parameters.

    \param[in] sigma_y vector of yield stresses
    \return a pointer to a new Plasticity_VonMises_model structure
*/
Plasticity_VonMises_model* plasticity_VonMises_model_new(double* sigma_y);

/**
    Free a Von Mises model.

    \param[in] model the model to free
*/
void plasticity_VonMises_model_free(Plasticity_VonMises_model* model);

/**
    Get a string representation of the model type.

    \param[in] model_type the model type enum
    \return a string describing the model type
*/
const char* plasticity_model_type_to_string(PlasticityModelType model_type);

/* create an empty PlasticityProblem
 * \return an empty problem */
PlasticityProblem* plasticityProblem_new(void);

/** new PlasticityProblem from minimal set of data (Drucker-Prager model)
 *
 *  \param[in] dim the problem dimension
 *  \param[in] nc the number of contact
 *  \param[in] M the NumericsMatrix
 *  \param[in] q the q vector
 *  \param[in] model pointer to Drucker-Prager model parameters (can be NULL)
 *  \return a pointer to a PlasticityProblem structure
 */
PlasticityProblem* plasticityProblem_new_with_data(int dim, int nc, NumericsMatrix* M,
                                                   double* q,
                                                   Plasticity_DruckerPrager_model* model);

/** free a PlasticityProblem
 *
 *  \param problem the problem to free
 */
void plasticityProblem_free(PlasticityProblem* problem);

/** display a PlasticityProblem
 *
 *  \param problem the problem to display
 */
void plasticity_display(PlasticityProblem* problem);

/** print a PlasticityProblem in a file (numerics .dat format)
 *
 *  \param problem the problem to print out
 *  \param file the dest file
 *  \return 0 if successfull
 */
int plasticity_printInFile(PlasticityProblem* problem, FILE* file);

/** print the model part of a PlasticityProblem (parameters of the cones, then the optional
 *  keyword lines: stress coordinates, Von Mises hypothesis, cohesion), as written by
 *  plasticity_printInFile after M and q. Also used by globalPlasticity_printInFile.
 *
 *  \param problem the problem (numberOfCones, model_type, model, stress_coordinates)
 *  \param file the dest file
 *  \return 0 if successful
 */
int plasticity_model_printInFile(const PlasticityProblem* problem, FILE* file);

/** read the model part written by plasticity_model_printInFile
 *
 *  \param problem the problem: numberOfCones and model_type must be set; the model is
 *  allocated (freed by plasticityProblem_free) and stress_coordinates is set
 *  \param file the source file
 *  \return 0 if successful
 */
int plasticity_model_newFromFile(PlasticityProblem* problem, FILE* file);

/** print a PlasticityProblem in a file (numerics dat format)
 *
 *  \param problem the problem to print out
 *  \param filename the dest file
 *  \return 0 if successfull
 */
int plasticity_printInFilename(PlasticityProblem* problem, char* filename);

/** read a PlasticityProblem from a file descriptor
 *
 *  \param file descriptor
 *  \return problem the problem to read
 */
PlasticityProblem* plasticity_newFromFile(FILE* file);

/** read a PlasticityProblem from a file (.dat or hdf5 if fclib is on) from
 *  its filename
 *
 *  \param filename the name of the input file
 *  \return problem the problem to read
 */
PlasticityProblem* plasticity_new_from_filename(const char* filename);

/**
    Creates a new Plasticity problem and initialize its content by copying
    an existing problem.

    \param problem the source problem to be copied
    \return a pointer to a new PlasticityProblem
*/
PlasticityProblem* plasticity_copy(PlasticityProblem* problem);

/**
    Rescales M matrix and q vector of a given PlasticityProblem.

    \f[
    :math:`M = \alpha\gamma^2 M, q=\alpha\gamma q`
    \f]

    \param problem to be rescaled
    \param alpha rescaling factor
    \param gamma rescaling factor
*/
void plasticity_rescaling(PlasticityProblem* problem, double alpha, double gamma);

/* Backward compatibility function names (deprecated) */
Plasticity2DProblem* plasticity2DProblem_new(void);
Plasticity2DProblem* plasticity2DProblem_new_with_data(int dim, int nc, NumericsMatrix* M,
                                                       double* q, double* eta, double* theta);
void plasticity2DProblem_free(Plasticity2DProblem* problem);
void plasticity2D_display(Plasticity2DProblem* problem);
int plasticity2D_printInFile(Plasticity2DProblem* problem, FILE* file);
int plasticity2D_printInFilename(Plasticity2DProblem* problem, char* filename);
Plasticity2DProblem* plasticity2D_newFromFile(FILE* file);
Plasticity2DProblem* plasticity2D_new_from_filename(const char* filename);
Plasticity2DProblem* plasticity2D_copy(Plasticity2DProblem* problem);
void plasticity2D_rescaling(Plasticity2DProblem* problem, double alpha, double gamma);

#if defined(__cplusplus)
}
#endif

#endif
