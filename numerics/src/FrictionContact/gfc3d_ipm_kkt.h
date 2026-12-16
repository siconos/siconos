// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef GFC3D_IPM_KKT_H
#define GFC3D_IPM_KKT_H

/*!\file gfc3d_ipm_kkt.h
  \brief Newton matrix of GFC3D_IPM_FP (form LS_2X2_QPH) with a fixed pattern.

  The reduced Newton matrix of the form SICONOS_FRICTION_3D_IPM_IPARAM_LS_2X2_QPH is

      JR = [ -M   B^T ]     B = Qp H  (nd x m),
           [  B    I  ]

  where Qp is the quadratic representation of the Nesterov-Todd scaling point (one 3x3 block
  per contact). Only the values of B change from one iteration to the next: its pattern is the
  pattern of H with each column filled to whole contacts (a column of H that touches a contact
  gets the three rows of this contact in B). This object builds the compressed-column forms of
  B and JR once, and then

  - gfc3d_ipm_kkt_update() computes the values of B in place and copies them to the two places
    of JR (no allocation, no triplet, no compression);
  - gfc3d_ipm_kkt_factorize() factorizes JR by NM_LDLT_refactorize(): with the LDL package the
    AMD ordering and the symbolic factorization are those of the first iteration, only the
    numeric factorization is done.

  For M in NM_SPARSE storage, the arrays of JR (column pointers, row indices, order of the
  entries in each column) are those of the matrix assembled before by NM_insert (-M, B, B^T,
  I) and cs_compress, so that the ordering, the factors and the iterates of the solver are
  unchanged. For M in dense or sparse block storage, NM_insert put the m^2 entries of M in
  JR, zeros included; only the nonzero entries are kept here (other ordering: the iterates
  change at round-off level). See docs/devel/GLOBAL_FRICTION_CONTACT.md#ipm-fixed-pattern.
*/

#include "NumericsFwd.h"  // for NumericsMatrix
#include "SiconosConfig.h"

/** Newton matrix JR = [-M, B^T; B, I], B = Qp H, with a fixed pattern */
typedef struct gfc3d_ipm_kkt gfc3d_ipm_kkt;

#if defined(__cplusplus) && !defined(BUILD_AS_CPP)
extern "C" {
#endif

/** builds the patterns of B = Qp H and of JR = [-M, B^T; B, I]; the blocks -M and I of JR are
 *  set, the values of B are not (gfc3d_ipm_kkt_update).
 *
 *  \param minus_M the matrix -M (m x m); its values are copied (for a dense or sparse block
 *  storage, without the zero entries)
 *  \param H the matrix H of the IPM (nd x m, NM_SPARSE, nd = 3 n); only its pattern is kept
 *  \param n the number of contacts
 *  \return the object, NULL if H is not NM_SPARSE or the memory is missing
 */
gfc3d_ipm_kkt* gfc3d_ipm_kkt_new(NumericsMatrix* minus_M, NumericsMatrix* H, int n);

/** frees the object, with its matrices and the factors of JR */
gfc3d_ipm_kkt* gfc3d_ipm_kkt_free(gfc3d_ipm_kkt* kkt);

/** values of B = Qp H and of JR for the scaling point of this iteration.
 *
 *  \param kkt the object
 *  \param H the matrix H given to gfc3d_ipm_kkt_new (same pattern)
 *  \param p2 the Nesterov-Todd vector a such that Qp z = Qx50y(a, z)
 *  (Nesterov_Todd_vector(3, u, r, nd, n, a)), size nd
 */
void gfc3d_ipm_kkt_update(gfc3d_ipm_kkt* kkt, NumericsMatrix* H, const double* p2);

/** LDL^T factorization of JR for its current values (NM_LDLT_refactorize: the symbolic
 *  analysis of the first call is kept by the LDL package). NM_LDLT_solve(JR) then uses it.
 *
 *  \return 0 on success
 */
int gfc3d_ipm_kkt_factorize(gfc3d_ipm_kkt* kkt);

/** the matrix B = Qp H (nd x m, compressed columns), owned by the object */
NumericsMatrix* gfc3d_ipm_kkt_QpH(gfc3d_ipm_kkt* kkt);

/** the matrix JR (m + nd, compressed columns), owned by the object */
NumericsMatrix* gfc3d_ipm_kkt_JR(gfc3d_ipm_kkt* kkt);

/** 1 if a value of JR is NaN */
int gfc3d_ipm_kkt_isnan(gfc3d_ipm_kkt* kkt);

#if defined(__cplusplus) && !defined(BUILD_AS_CPP)
}
#endif

#endif
