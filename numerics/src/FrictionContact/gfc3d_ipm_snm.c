// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/* GFC3D_IPM_SNM: interior point method with a semismooth Newton treatment of the De Saxce
 *  term s = |u_T|, for the global friction-contact problem.
 *
 *  Reference:
 *  V. Acary, P. Armand, H. M. Nguyen. Solving contact problems with Coulomb friction using an
 *  interior point algorithm and path following techniques. Computer Methods in Applied
 *  Mechanics and Engineering 461:119227, 2026. doi:10.1016/j.cma.2026.119227,
 *  https://hal.science/hal-05551912
 */

#include <assert.h>
#include <float.h>
#include <limits.h>  // For LLONG_MAX
#include <math.h>
#include <stdarg.h>  // for va_list, va_start, va_end
#include <stdio.h>
#include <string.h>
#include <time.h>

#include "FrictionContact_options.h"
#include "JordanAlgebra.h"
#include "NumericsMatrix.h"
#include "NumericsMatrix_internal.h"
#include "NumericsSparseMatrix.h"
#include "NumericsVector.h"
#include "SiconosBlas.h"
#include "float.h"
#include "gfc3d_Solvers.h"
#include "gfc3d_compute_error.h"
#include "gfc3d_ipm_internal.h"
#include "gfc3d_ipm_tools.h"
#include "io_tools.h"
#include "natural_map_error.h"  // for natural_map_error_cache_begin
#include "numerics_errors.h"
#include "numerics_verbose.h"
#include "safe_casts.h"
#include "solver_registry.h"
/* #define DEBUG_MESSAGES */
/* #define DEBUG_STDOUT */
#include "siconos_debug.h"

#if defined(WITH_FCLIB) && defined(WITH_HDF5)
#include <fclib.h>
#include <hdf5.h>
#include <hdf5_hl.h>

#endif

/* read n doubles separated by white space (debug loader of a starting point); 0 on success */
static int gfc3d_ipm_snm_read_doubles(FILE* f, double* x, int n) {
  for (int i = 0; i < n; i++)
    if (fscanf(f, "%lf ", x + i) != 1) return 1;
  return 0;
}

#define NUM_BLOCKS 0
#define CONTACT_INDEX 1
#define BODY_INDEX 2
#define RANK_Hc 3

/* ------------------------- Helper functions implementation ------------------------------ */
/* Writing problem data under a Matlab format in a file  */
/* The data are printed under the form of a dense format */
/* problem: min .5 v'*M*v + f'*v, s.t. H*v + w \in K (Lorentz cone)
   d = dimenion
   n = number of contact points
   m = number of degrees of freedom
   M = m x m matrix
   f = m-vector
   H = n*d x m matrix
   w = n*d-vector */
static void print_data_prob_matlab_file(NumericsMatrix* M, double* f, NumericsMatrix* H,
                                        double* w, int d, int n, int m, double* mu,
                                        FILE* file) {
  fprintf(file, "d = %3i;\n", d);
  fprintf(file, "n = %6i;\n", n);
  fprintf(file, "m = %6i;\n", m);

  fprintf(file, "M = [\n");
  CSparseMatrix_print_in_Matlab_file(NM_triplet(M), 0, file);
  fprintf(file, "];\n");
  fprintf(file, "M = sparse(int32(M(:,1)), int32(M(:,2)), M(:,3));\n");

  fprintf(file, "H = [\n");
  CSparseMatrix_print_in_Matlab_file(NM_triplet(H), 0, file);
  fprintf(file, "];\n");
  fprintf(file, "H = sparse(int32(H(:,1)), int32(H(:,2)), H(:,3));\n");

  fprintf(file, "f = [");
  for (int i = 0; i < m; i++) {
    fprintf(file, "%8.20e; ", f[i]);
  }
  fprintf(file, "];\n");

  fprintf(file, "w = [");
  for (int i = 0; i < n * d; i++) {
    fprintf(file, "%8.20e; ", w[i]);
  }
  fprintf(file, "];\n");

  fprintf(file, "mu = [");
  for (int i = 0; i < n; i++) {
    fprintf(file, "%8.20e; ", mu[i]);
  }
  fprintf(file, "];\n");
}

/* print iteres under a Matlab format in a file */
/* iteration = index of the iteration
   v = global velocity
   u = velocity
   r = reaction
   d = dimenion
   n = number of contact points
   m = number of degrees of freedom
*/

// static void printIteresProbMatlabFile(int iteration, double* v, double* u, double* r,
//                                       double* s, double* dv, double* du, double* dr,
//                                       double* ds, int d, int n, int m, FILE* file)
// // static void printIteresProbMatlabFile(int iteration, double pinfeas, double dinfeas,
// double
// // udotr, double smub, int d, int n, int m, FILE * file)
// {
//   // fprintf(file,"v(%3i,:) = [",iteration+1);
//   // for(int i = 0; i < m; i++)
//   // {
//   //   fprintf(file, "%8.20e, ", v[i]);
//   // }
//   // fprintf(file,"];\n");

//   fprintf(file, "u(%3i,:) = [", iteration + 1);
//   for (int i = 0; i < n * d; i++) {
//     fprintf(file, "%8.20e, ", u[i]);
//   }
//   fprintf(file, "];\n");

//   fprintf(file, "r(%3i,:) = [", iteration + 1);
//   for (int i = 0; i < n * d; i++) {
//     fprintf(file, "%8.20e, ", r[i]);
//   }
//   fprintf(file, "];\n");

//   fprintf(file, "s(%3i,:) = [", iteration + 1);
//   for (int i = 0; i < n; i++) {
//     fprintf(file, "%8.20e, ", s[i]);
//   }
//   fprintf(file, "];\n");

//   // fprintf(file,"dv(%3i,:) = [",iteration+1);
//   // for(int i = 0; i < m; i++)
//   // {
//   //   fprintf(file, "%8.20e, ", dv[i]);
//   // }
//   // fprintf(file,"];\n");

//   fprintf(file, "du(%3i,:) = [", iteration + 1);
//   for (int i = 0; i < n * d; i++) {
//     fprintf(file, "%8.20e, ", du[i]);
//   }
//   fprintf(file, "];\n");

//   fprintf(file, "dr(%3i,:) = [", iteration + 1);
//   for (int i = 0; i < n * d; i++) {
//     fprintf(file, "%8.20e, ", dr[i]);
//   }
//   fprintf(file, "];\n");

//   // fprintf(file,"ds(%3i,:) = [",iteration+1);
//   // for(int i = 0; i < n; i++)
//   // {
//   //   fprintf(file, "%8.20e, ", ds[i]);
//   // }
//   // fprintf(file,"];\n");

//   // fprintf(file,"pinfeas(%3i) = %20.16e;\n",iteration+1,pinfeas);
//   // fprintf(file,"dinfeas(%3i) = %20.16e;\n",iteration+1,dinfeas);
//   // fprintf(file,"udotr(%3i) = %20.16e;\n",iteration+1,udotr);
//   // // fprintf(file,"residu(%3i) = %20.16e;\n",iteration+1,totalresidual);
//   // fprintf(file,"smub(%3i) = %20.16e;\n",iteration+1,smub);

//   return;
// }

// static void printVectorMatlabFile(int iteration, double* vec, int vecSize, FILE* file) {
//   fprintf(file, "vector(%4i,:) = [", iteration + 1);
//   for (int i = 0; i < vecSize; i++) {
//     fprintf(file, "%24.16e, ", vec[i]);
//   }
//   fprintf(file, "];\n");
//   return;
// }

// static float randomFloat(float min, float max) {
//   return min + (float)rand() / ((float)RAND_MAX / (max - min));
// }

// [OLD FUNCTION] This function is used to read blocks info stored each FCLIB problem test
// Need the FCLIB dataset with blocks info stored inside
int* read_fricprob_block(const char* path, int type, int blk_index) {
  int* out = NULL;

  if (type < NUM_BLOCKS || type > RANK_Hc) {
    fprintf(stderr, "ERROR: out of \"type\"\n");
    return NULL;
  }

  int is_hdf5 = check_hdf5_file(path);
  if (is_hdf5) {
#if defined(WITH_FCLIB) && defined(WITH_HDF5)
    hid_t file_id, group_id, subgroup_id, dataset_id, dataspace_id;
    hssize_t num_elements;
    if ((file_id = H5Fopen(path, H5F_ACC_RDONLY, H5P_DEFAULT)) < 0) {
      fprintf(stderr, "ERROR: opening file failed\n");
      return NULL;
    }

    // Get number of blocks
    int numBlk = 0;
    group_id = H5Gopen(file_id, "/fclib_global/blocks", H5P_DEFAULT);
    H5LTread_dataset_int(file_id, "/fclib_global/blocks/N", &numBlk);

    if (type == NUM_BLOCKS) {
      out = (int*)calloc(1, sizeof(int));
      *out = numBlk;
    }

    else {
      if (blk_index < 0) {
        fprintf(stderr, "ERROR: block index must not be negative\n");
        return NULL;
      } else if (blk_index >= numBlk) {
        fprintf(stderr, "ERROR: block index must be in range [0, %d)\n", numBlk);
        return NULL;
      }

      char block_X[20] = "block_";
      char dest_path[50] = "";
      sprintf(block_X + strlen(block_X), "%d", blk_index);
      sprintf(dest_path + strlen(dest_path), "%s%s", "/fclib_global/blocks/", block_X);
      subgroup_id = H5Gopen(file_id, dest_path, H5P_DEFAULT);

      if (type == CONTACT_INDEX) {
        sprintf(dest_path + strlen(dest_path), "%s", "/contact");
        dataset_id = H5Dopen1(file_id, dest_path);
        dataspace_id = H5Dget_space(dataset_id);
        num_elements = H5Sget_simple_extent_npoints(
            dataspace_id);  // Get the number of elements of contact vector

        out = (int*)calloc((size_t)(num_elements + 1), sizeof(int));
        out[0] = (int)num_elements;  // 1st element of returned vector is the number of data
                                     // elements that the vector contains
        H5LTread_dataset_int(file_id, dest_path, out + 1);  // Get data
      }

      else if (type == BODY_INDEX) {
        sprintf(dest_path + strlen(dest_path), "%s", "/body");
        dataset_id = H5Dopen1(file_id, dest_path);
        dataspace_id = H5Dget_space(dataset_id);
        num_elements = H5Sget_simple_extent_npoints(dataspace_id);

        out = (int*)calloc((size_t)(num_elements + 1), sizeof(int));
        out[0] = (int)num_elements;
        H5LTread_dataset_int(file_id, dest_path, out + 1);
      }

      else if (type == RANK_Hc) {
        sprintf(dest_path + strlen(dest_path), "%s", "/rank_H_blk");
        out = (int*)calloc(1, sizeof(int));
        H5LTread_dataset_int(file_id, dest_path, out);
      }

      H5Gclose(subgroup_id);
    }

    H5Gclose(group_id);
    H5Fclose(file_id);

#else
    numerics_error_log(
        "gfc3d_IPM_SNM",
        "Try to read an hdf5 file, while fclib interface is not active. Recompile "
        "Siconos with fclib.",
        path);
    return NULL;
#endif
  } else {
    numerics_error_log("gfc3d_IPM_SNM", "Not a hdf5 file ", path);
    return NULL;
  }
  return out;
}

static int nm_insert_arrow_to_triplet(CSparseMatrix* triplet, const int start_i,
                                      const int start_j, const double* const vec,
                                      const int vecSize, const int varsCount) {
  int dimension = vecSize / varsCount;
  int pos;
  CS_INT total_element = (CS_INT)(dimension * 3 - 2) * varsCount;

  if (triplet->nzmax < total_element + triplet->nz) {
    return numerics_error("nm_insert_arrow_to_triplet",
                          " Size of allocated triplet memory is not sufficient.");
  }

  for (int i = 0; i < varsCount; ++i) {
    pos = i * dimension;

    triplet->x[triplet->nz] = vec[pos];
    triplet->i[triplet->nz] = (start_i + pos);
    triplet->p[triplet->nz++] = (start_j + pos);

    for (int j = 1; j < dimension; ++j) {
      triplet->x[triplet->nz] = vec[pos + j];
      triplet->i[triplet->nz] = (start_i + pos);
      triplet->p[triplet->nz++] = (start_j + pos + j);

      triplet->x[triplet->nz] = vec[pos + j];
      triplet->i[triplet->nz] = (start_i + pos + j);
      triplet->p[triplet->nz++] = (start_j + pos);

      triplet->x[triplet->nz] = vec[pos];
      triplet->i[triplet->nz] = (start_i + pos + j);
      triplet->p[triplet->nz++] = (start_j + pos + j);
    }
  }
  return 0;
}

/* Appends to the triplet the blocks of the quadratic representation Q_vec (the values of
   QRmat(vec, vecSize, varsCount)), one dense block of size dimension per variable, at
   (start_i, start_j). All the entries of the blocks are written, zeros included: the pattern
   does not depend on vec (in-place updates of the Newton matrix of LS_4X4_QP2). */
static int nm_insert_quad_repr_to_triplet(CSparseMatrix* triplet, const int start_i,
                                          const int start_j, const double* const vec,
                                          const int vecSize, const int varsCount) {
  const int dimension = vecSize / varsCount;
  if (triplet->nzmax < (CS_INT)dimension * dimension * varsCount + triplet->nz) {
    return numerics_error("nm_insert_quad_repr_to_triplet",
                          " Size of allocated triplet memory is not sufficient.");
  }
  for (int i = 0; i < vecSize; i += dimension) {
    const float_type nvec = dnrm2l(dimension, vec + i);
    const float_type nvecb = dnrm2l(dimension - 1, vec + i + 1);
    const float_type dvec = (vec[i] + nvecb) * (vec[i] - nvecb);
    for (int k = 0; k < dimension; ++k) {
      for (int j = 0; j < dimension; ++j) {
        double x = 2.0 * vec[i + j] * vec[i + k];
        if (j == k) x = j == 0 ? (double)(nvec * nvec) : x + (double)dvec;
        triplet->x[triplet->nz] = x;
        triplet->i[triplet->nz] = start_i + i + j;
        triplet->p[triplet->nz++] = start_j + i + k;
      }
    }
  }
  return 0;
}

/* --------------------------- Interior-point method implementation
 * ------------------------------ */

/* Prepare the problem matrices: if requested, convert M and H to sparse storage. Outputs M
 * (may point to problem->M or a fresh copy) and H_tilde (a transpose or a sparse copy of the
 * transpose). M is not symmetrized: the Newton systems are solved by LU and hold M itself
 * (the derivative of M v - H r - f), so a non-symmetric M (e.g. rotational terms) is the
 * problem solved; only the solves with M of the starting point and of the projection error
 * use LU instead of Cholesky for it (data->cholesky_failed set by the caller). */
static void gfc3d_ipm_snm_prepare_problem(GlobalFrictionContactProblem* problem,
                                          SolverOptions* options, int m, int nd,
                                          NumericsMatrix** M_out,
                                          NumericsMatrix** H_tilde_out) {
  /* if SICONOS_FRICTION_3D_FORCED_SPARSE_STORAGE is set, force a copy into NM_SPARSE
   * storageType */
  DEBUG_PRINTF("problem->M->storageType : %i\n", problem->M->storageType);
  if (options->iparam[SICONOS_FRICTION_3D_IPARAM_SPARSE_STORAGE] ==
          SICONOS_FRICTION_3D_FORCED_SPARSE_STORAGE &&
      problem->M->storageType == NM_SPARSE_BLOCK) {
    DEBUG_PRINT("Force a copy to sparse storage type\n");
    numerics_printf_verbose(1, "gfc3d_ipm_snm: force sparse storage");
    *M_out = NM_copy_to_sparse(problem->M, DBL_EPSILON);
  } else {
    *M_out = problem->M;
  }

  DEBUG_PRINTF("problem->M->storageType : %i\n", problem->H->storageType);
  if (options->iparam[SICONOS_FRICTION_3D_IPARAM_SPARSE_STORAGE] ==
          SICONOS_FRICTION_3D_FORCED_SPARSE_STORAGE &&
      problem->H->storageType == NM_SPARSE_BLOCK) {
    DEBUG_PRINT("Force a copy to sparse storage type\n");
    *H_tilde_out = NM_copy_to_sparse(NM_transpose(problem->H), DBL_EPSILON);
  } else {
    *H_tilde_out = NM_transpose(problem->H);
  }

  numerics_printf_verbose(
      1, "nnz M = %8zu density = %9.4f, \t size = (%i, %i)", NM_nnz(problem->M),
      (double)NM_nnz(problem->M) / 1.0 / problem->M->size0 / problem->M->size1,
      problem->M->size0, problem->M->size1);
  numerics_printf_verbose(1, "nnz H = %8zu density = %9.4f, \t mu = %.2e", NM_nnz(problem->H),
                          (double)NM_nnz(problem->H) / 1.0 / nd / m, problem->mu[0]);
}

/* Apply the friction-coefficient scaling (P_mu) to H_tilde and w, then build the derived
 * matrices needed by the IPM iterations (-H, -H^T, H^T, -M). */
static void gfc3d_ipm_snm_scale_problem(NumericsMatrix* M, NumericsMatrix* H_tilde,
                                        GlobalFrictionContactProblem* problem,
                                        Gfc3d_IPM_init_data* data, int nd,
                                        NumericsMatrix** H_out, double** w_out,
                                        double** w_ori_out, NumericsMatrix** minus_H_out,
                                        NumericsMatrix** minus_Ht_out, NumericsMatrix** Ht_out,
                                        NumericsMatrix** minus_M_out) {
  NumericsMatrix* P_mu = data->P_mu->mat;

  double* w_tilde = problem->b;
  double* w = data->tmp_vault_nd[0];

  NumericsMatrix* H = NM_multiply(P_mu, H_tilde);
  NM_gemv(1.0, P_mu, w_tilde, 0.0, w);

  double* w_ori = NV_calloc(nd);
  NV_copy(nd, w, w_ori);

  NumericsMatrix* minus_H = NM_copy(H);
  NM_scal(-1.0, minus_H);
  NumericsMatrix* minus_Ht = NM_transpose(minus_H);
  NumericsMatrix* Ht = NM_transpose(H);

  NumericsMatrix* minus_M = NM_copy(M);
  NM_scal(-1.0, minus_M);

  *H_out = H;
  *w_out = w;
  *w_ori_out = w_ori;
  *minus_H_out = minus_H;
  *minus_Ht_out = minus_Ht;
  *Ht_out = Ht;
  *minus_M_out = minus_M;
}

/* Initialize the IPM iterate (reaction, velocity, globalVelocity, s) with a default interior
 * point and, if load_starting_point is enabled, overwrite it from a solution file. */
static void gfc3d_ipm_snm_compute_starting_point(int m, int nd, int d, int n,
                                                 NumericsMatrix* M, NumericsMatrix* H,
                                                 const double* f, const char* strToken,
                                                 double* reaction, double* velocity,
                                                 double* globalVelocity, double* s,
                                                 Gfc3d_IPM_init_data* data) {
  int load_starting_point = 0, pertu_point = 0;

  // Reset vars
  for (int i = 0; i < nd; i++)
    if (i % d == 0)
      reaction[i] = 1.;
    else
      reaction[i] = 0.1;

  NV_copy(m, f, globalVelocity);
  NM_tgemv(1.0, H, reaction, 1.0, globalVelocity);
  int info_cholesky = 1;
  if (!data->cholesky_failed) {
    info_cholesky = NM_Cholesky_solve(NM_preserve(M), globalVelocity, 1);
    if (info_cholesky) {
      data->cholesky_failed = 1;
      numerics_printf_verbose(1,
                              "Cholesky failed. We continue as if M is the identity matrix");
    }
  } else {
    numerics_printf_verbose(
        2, "gfc3d_ipm_snm_compute_starting_point: using LU after previous Cholesky failure");
    int info_lu = NM_LU_solve(NM_preserve(M), globalVelocity, 1);
    if (info_lu) {
      numerics_printf_verbose(1, "LU failed. We continue as if M is the identity matrix");
    }
  }

  for (int i = 0; i < nd; i++)
    if (i % d == 0)
      velocity[i] = 1.;
    else
      velocity[i] = 0.1;

  for (int i = 0; i < n; i++) {
    double nub = NV_nrm2(2, velocity + i * d + 1);
    s[i] = nub;
  }

  if (load_starting_point) {
    FILE* sol_file = fopen("sol_data_copy.res", "r");
    if (!sol_file)
      numerics_printf_verbose(1, "gfc3d_ipm_snm: solution data file is not available");
    else {
      char read_prob_name[200];
      int load_v = 0, load_u = 0, load_r = 0, c = 0, len_prob_name = 0, newlineCount = 0;

      // Traverse the problem names in data file for a match
      for (int i = 0; i < 1091; i++) {
        if (fgets(read_prob_name, sizeof(read_prob_name), sol_file) != NULL) {
          len_prob_name = (int)strlen(read_prob_name);
          if (len_prob_name > 0 && read_prob_name[len_prob_name - 1] == '\n') {
            read_prob_name[len_prob_name - 1] =
                '\0';  // Replace the newline character with null terminator
          }
          if (strcmp(read_prob_name, strToken) == 0)  // Problem names are matched
          {
            load_v = load_u = load_r = 1;
            break;
          }
        }

        // Go to the next problem name
        newlineCount = 0;
        while ((c = fgetc(sol_file)) != EOF) {
          if (c == '\n') {
            newlineCount++;
            if (newlineCount == 3) break;  // Stop reading after 2 lines
          }
        }
      }

      // load v
      if (load_v) {
        if (gfc3d_ipm_snm_read_doubles(sol_file, globalVelocity, m))
          numerics_printf_verbose(
              0, "gfc3d_ipm_snm: cannot read globalVelocity in the starting point file");
      }

      // load u
      if (load_u) {
        if (gfc3d_ipm_snm_read_doubles(sol_file, velocity, nd))
          numerics_printf_verbose(
              0, "gfc3d_ipm_snm: cannot read velocity in the starting point file");
      }

      // load r
      if (load_r) {
        if (gfc3d_ipm_snm_read_doubles(sol_file, reaction, nd))
          numerics_printf_verbose(
              0, "gfc3d_ipm_snm: cannot read reaction in the starting point file");
      }

      numerics_printf_verbose(1, "gfc3d_ipm_snm: starting point loaded");
    }
    fclose(sol_file);

    // Sol perturbation
    if (pertu_point) {
      for (int i = 0; i < m; i++) {
        globalVelocity[i] *= 1.1;
      }

      for (int i = 0; i < nd; i++) {
        if (i % d == 0) {
          velocity[i] *= 1.2;
          reaction[i] *= 1.1;
        } else {
          velocity[i] *= 0.9;
          reaction[i] *= 0.8;
        }
      }

      for (int i = 0; i < n; i++) {
        s[i] *= 1.05;
      }
      numerics_printf_verbose(1, "gfc3d_ipm_snm: starting point perturbed");
    }
  }
}

/* Bundle of resources that must be released at the end of gfc3d_IPM_SNM.  Keeping them in one
 * place guarantees a single cleanup path and makes future error propagation easier. */
typedef struct {
  GlobalFrictionContactProblem* problem;
  SolverOptions* options;
  Gfc3d_IPM_init_data* data;
  int internal_allocation;
  int hasNotConverged;
  int iteration; /* iterations done */
  double error;  /* error of the original problem (gfc3d_compute_error) */
  double* globalVelocity;
  int nd;
  int n;
  double* velocity;
  double* reaction;
  double totalresidual;
  double projerr;

  NumericsMatrix* M;
  NumericsMatrix* H_tilde;
  NumericsMatrix* H;
  NumericsMatrix* minus_H;
  NumericsMatrix* minus_Ht;
  NumericsMatrix* Ht;
  NumericsMatrix* minus_M;
  NumericsMatrix* eye_nd;
  NumericsMatrix* eye_n;
  NumericsMatrix* subdiff_u;
  NumericsMatrix* minus_e;
  NumericsMatrix* arrow_r;
  NumericsMatrix* arrow_u;
  NumericsMatrix* J;
  NumericsMatrix* J_dense;

  double* w_ori;
  double* diff_fixp_vec;
  double* fixpConstraint;
  double* arr_norm_theta;
  double* d_globalVelocity;
  double* d_velocity;
  double* d_reaction;
  double* d_s;
  double* s;
  double* velocity_inv;
  double* rhs_2;
  double* rhs_tmp;
  double* sol;
  double* nub_vec;
  int* setR;
  char* str;
  char* blk_num_name;
  FILE* iterates;
  FILE* iterates_2;
} gfc3d_IPM_SNM_cleanup_data;

/* Single cleanup routine for gfc3d_IPM_SNM.  Restores the original scaling, frees memory, and
 * writes back convergence info. */
static void gfc3d_ipm_snm_cleanup(gfc3d_IPM_SNM_cleanup_data* cd, int* info) {
  /* ----- return to original variables ------ */
  NM_gemv(1.0, cd->data->P_mu->inv_mat, cd->velocity, 0.0, cd->data->tmp_point->t_velocity);
  NV_copy(cd->nd, cd->data->tmp_point->t_velocity, cd->velocity);

  NM_gemv(1.0, cd->data->P_mu->mat, cd->reaction, 0.0, cd->data->tmp_point->t_reaction);
  NV_copy(cd->nd, cd->data->tmp_point->t_reaction, cd->reaction);

  /* returned local velocity u = H^T v + b, as the other global solvers (the IPM works with the
     modified velocity u + mu ||u_T|| e_N) */
  NV_copy(cd->nd, cd->problem->b, cd->velocity);
  NM_tgemv(1.0, cd->problem->H, cd->globalVelocity, 1.0, cd->velocity);

  cd->options->dparam[SICONOS_DPARAM_RESIDU] = cd->error;
  cd->options->iparam[SICONOS_IPARAM_ITER_DONE] = cd->iteration;

  if (cd->internal_allocation) {
    gfc3d_IPM_free(cd->problem, cd->options);
  }

  cd->options->solverData = (double*)malloc(sizeof(double));
  double* projerr_ptr = (double*)cd->options->solverData;
  *projerr_ptr = cd->projerr;

  /* Free any working copy of M that is not the problem's own matrix (e.g. a
   * sparse-storage copy). */
  if (cd->M && cd->M != cd->problem->M) {
    cd->M = NM_free(cd->M);
  }

  if (cd->H_tilde) cd->H_tilde = NM_free(cd->H_tilde);
  if (cd->minus_H) cd->minus_H = NM_free(cd->minus_H);
  if (cd->H) cd->H = NM_free(cd->H);
  if (cd->minus_M) cd->minus_M = NM_free(cd->minus_M);
  if (cd->minus_Ht) cd->minus_Ht = NM_free(cd->minus_Ht);
  if (cd->eye_nd) cd->eye_nd = NM_free(cd->eye_nd);
  if (cd->eye_n) cd->eye_n = NM_free(cd->eye_n);
  if (cd->Ht) cd->Ht = NM_free(cd->Ht);
  if (cd->subdiff_u) cd->subdiff_u = NM_free(cd->subdiff_u);
  if (cd->minus_e) cd->minus_e = NM_free(cd->minus_e);
  if (cd->arrow_r) cd->arrow_r = NM_free(cd->arrow_r);
  if (cd->arrow_u) cd->arrow_u = NM_free(cd->arrow_u);
  if (cd->J) cd->J = NM_free(cd->J);
  if (cd->blk_num_name) {
    free(cd->blk_num_name);
    cd->blk_num_name = NULL;
  }

  if (cd->iterates) {
    fclose(cd->iterates);
    if (cd->iterates_2) fclose(cd->iterates_2);
  }

  if (cd->rhs_tmp) free(cd->rhs_tmp);
  if (cd->rhs_2) free(cd->rhs_2);
  if (cd->sol) free(cd->sol);

  if (cd->d_globalVelocity) free(cd->d_globalVelocity);
  if (cd->d_velocity) free(cd->d_velocity);
  if (cd->d_reaction) free(cd->d_reaction);
  if (cd->s) free(cd->s);
  if (cd->d_s) free(cd->d_s);
  if (cd->w_ori) free(cd->w_ori);
  if (cd->fixpConstraint) free(cd->fixpConstraint);
  if (cd->velocity_inv) free(cd->velocity_inv);
  if (cd->arr_norm_theta) free(cd->arr_norm_theta);
  if (cd->nub_vec) free(cd->nub_vec);
  if (cd->setR) free(cd->setR);
  if (cd->diff_fixp_vec) free(cd->diff_fixp_vec);
  if (cd->str) {
    free(cd->str);
    cd->str = NULL;
  }

  *info = cd->hasNotConverged;
}

/* Workspace used by gfc3d_IPM_SNM.  Grouping the state in one struct lets us split the
 * per-linear-system-formulation switch bodies into separate functions without passing dozens
 * of arguments. */
typedef struct {
  /* problem dimensions */
  int m, nd, d, n, mp2nd;
  int type;
  double tol;
  int max_iter;

  /* algorithm parameters */
  double sgmp1, sgmp2, sgmp3;
  double gmmp1, gmmp2;
  double gmm;
  double scale_sub_diff;

  /* handles */
  GlobalFrictionContactProblem* problem;
  SolverOptions* options;
  Gfc3d_IPM_init_data* data;

  /* matrices */
  NumericsMatrix *M, *H_tilde, *H, *minus_H, *minus_Ht, *Ht, *minus_M;
  NumericsMatrix *eye_nd, *eye_n, *minus_e;
  NumericsMatrix *J, *J_dense, *arrow_r, *arrow_u, *subdiff_u, *Qp2;

  /* vectors */
  double *w, *w_ori, *f;
  double *reaction, *velocity, *globalVelocity, *s;
  double *primalConstraint, *dualConstraint, *complemConstraint, *fixpConstraint;
  double *nub_vec, *diff_fixp_vec;
  double *d_globalVelocity, *d_velocity, *d_reaction, *d_s;
  double *u_plus_du, *r_plus_dr, *dudr_jprod;
  double *p2, *Qp_u, *Qp_du, *Qpinv_dr, *ududr, *Qp_ududr, *velocity_inv;
  double *rhs, *rhs_2, *rhs_tmp, *sol;
  double* rhs_row; /* work vector of gfc3d_ipm_snm_solve, size m + 2 nd + n */
  double* arr_norm_theta;
  int* setR;

  /* iteration state */
  int internal_allocation;
  int hasNotConverged;
  int iteration;
  int jacobian_is_nan;
  double pinfeas, dinfeas, complem, udotr, uor_mu, projerr, diff_fixp;
  double totalresidual, totalresidual_Jor;
  double barr_param, sigma, alpha_primal, alpha_dual;
  double LS_norm_p, LS_norm_d, LS_norm_c, LS_norm_f;
  long J_nzmax, J_nz_captured;
  /* pattern (column pointers, then row indices) of the last factorized J
     (gfc3d_ipm_snm_factorize_J), size J_pattern_size */
  CS_INT* J_pattern;
  size_t J_pattern_size;
  /* map from the entries of the triplet of J to the entries of its compressed-column form
     (CSparseMatrix_compress_map), set at the first iteration that rewrites the triplet in
     place (gfc3d_ipm_snm_factorize_J): the next iterations write the new values of the
     triplet and copy them to the compressed columns, kept with their pattern (no new
     compression, no comparison of patterns); NULL: not available */
  CS_INT* J_map;
  /* 1 when the triplet of J has the layout of the in-place updates, 2 once J_map has been
     asked for */
  int J_layout_fixed;
  /* MUMPS for J (gfc3d_ipm_use_mumps): 0 not decided yet, 1 yes, -1 no */
  int J_mumps;
  /* 1: J refactorized without KLU's pivot growth test (NM_LU_refactorize_unchecked), the
     residuals of the solves (iterative refinement) checked instead (gfc3d_ipm_snm_solve) */
  int J_check_residual;
  /* 1-norm of J for the residual check, computed when needed (< 0: not yet for these
     values) */
  double J_norm;
  size_t subdiff_u_nzmax, H_nzmax, M_nzmax;

  /* file / string handles */
  FILE* iterates;
  FILE* iterates_2;
  char* strToken;
  char* str;
  char fws;
} gfc3d_IPM_SNM_workspace;

/* ---- per-linear-system-formulation step helpers ---- */
/* Block row order of the Newton matrix J of the 4x4 forms: equilibrium rows (0 .. m-1), primal
   rows (m .. m+nd-1), complementarity rows (m+nd .. m+2nd-1), fixed-point rows. With the
   unknowns (v, u, r, t), the diagonal blocks are M, I, Arrow(u) (I with the Qp2 scaling), I:
   no block of the diagonal is structurally zero, so the sparse LU pivots on the diagonal and
   keeps its fill-reducing order (with the complementarity rows before the primal rows, the (r,
   primal) diagonal block was zero and the LU filled 2 to 3 times more, see
   docs/devel/GLOBAL_FRICTION_CONTACT.md#ipm-linear-systems). The right-hand sides and the
   residuals keep the order of the equations (equilibrium, complementarity, primal, fixed
   point): the two blocks are swapped by gfc3d_ipm_snm_to_row_order, an involution. */
static void gfc3d_ipm_snm_to_row_order(const double* x, double* y, int m, int nd, int size) {
  NV_copy(m, x, y);
  NV_copy(nd, x + m, y + m + nd);
  NV_copy(nd, x + m + nd, y + m);
  NV_copy((size - m - 2 * nd), x + m + 2 * nd, y + m + 2 * nd);
}

/* Largest normwise backward error |J sol - rhs| / (|J|_1 |sol| + |rhs|) accepted after the
   iterative refinement of gfc3d_ipm_snm_solve, with J_check_residual. Measured with
   refinement on 40 rigid-body FCLIB problems (Capsules, KaplasTower, PrimitiveSoup, Spheres,
   BoxStacks; 4245 solves, without the pivot growth test): at most 8e-12, median 3e-16;
   unstable pivots give relative residuals of 1e-2 and more (NM_KLU.c). */
#define GFC3D_IPM_SNM_BACKWARD_ERROR_MAX 1e-8

/* Solve J sol = rhs (rhs in the order of the equations) with the LU of J and iterative
   refinement, at most max_refine solves. The refinement stops when the residual is below
   1e-14 (absolute) or when a correction no longer halves it: the residual is then at its
   round-off level (rule of NM_LU_solve_refined; before, the absolute test alone gave the
   max_refine = 10 solves for most systems of the FEM problems, where it cannot be met, with
   a residual that no longer decreased after the second one). rhs_tmp and rhs_row are work
   vectors of the size of rhs. With J_norm (1-norm of J, computed into *J_norm when it is
   negative and needed) and max_refine > 1, returns 1 when the final residual exceeds
   GFC3D_IPM_SNM_BACKWARD_ERROR_MAX (|J|_1 |sol| + |rhs|): the factorization is not accurate
   enough. Returns 0 otherwise. */
static int gfc3d_ipm_snm_solve(NumericsMatrix* J, const double* rhs, double* rhs_tmp,
                               double* rhs_row, double* sol, int m, int nd, int size,
                               int max_refine, double* J_norm) {
  gfc3d_ipm_snm_to_row_order(rhs, rhs_row, m, nd, size);
  NV_copy(size, rhs_row, rhs_tmp);
  for (int k = 0; k < size; k++) sol[k] = 0.0;
  double residual_before = INFINITY;
  for (int itr = 0; itr < max_refine; itr++) {
    NM_LU_solve(J, rhs_tmp, 1);
    NV_axpy(size, 1.0, rhs_tmp, sol);
    if (max_refine == 1) break; /* no refinement: the residual is not needed */
    NV_copy(size, rhs_row, rhs_tmp);
    NM_gemv(-1.0, J, sol, 1.0, rhs_tmp);
    const double residual = NV_nrm2(size, rhs_tmp);
    if (residual <= 1e-14 || !(residual < 0.5 * residual_before)) {
      residual_before = residual;
      break;
    }
    residual_before = residual;
  }
  if (!J_norm || max_refine == 1) return 0;
  /* residual_before: residual of sol. The 1-norm of J (one pass over its entries) only when
     the residual is not small compared with rhs */
  const double nrm_rhs = NV_nrm2(size, rhs_row);
  if (residual_before <= GFC3D_IPM_SNM_BACKWARD_ERROR_MAX * nrm_rhs) return 0;
  if (*J_norm < 0.0) *J_norm = cs_norm(NM_csc(J));
  return !(residual_before <=
           GFC3D_IPM_SNM_BACKWARD_ERROR_MAX * (*J_norm * NV_nrm2(size, sol) + nrm_rhs));
}

/* Factorization of the Newton matrix J of the forms LS_4X4_NOSCAL and LS_4X4_QP2 for this
   iteration, with
   SICONOS_FRICTION_3D_IPM_IPARAM_NEWTON_FACTORIZATION = REFACTORIZE, KLU_REFACTORIZE, AUTO or
   MUMPS. With MUMPS (MUMPS, or AUTO on a mesh-like problem, when numerics is built with it),
   a new MUMPS factorization at each iteration. Otherwise J keeps its sparse linear solver data
   from one iteration to the next. When the pattern of J (CSC column pointers and row indices)
   is the one of the last factorization, the pivot order is kept (NM_LU_refactorize: KLU
   refactorization, with a new factorization when it is unstable; CSparse: symbolic analysis
   kept); otherwise (first iterations, where J is assembled by NM_insert, which may skip zero
   entries) J is factorized again and its pattern stored. The solves (gfc3d_ipm_snm_solve) then
   use this factorization. With J_check_residual (iterative refinement on), the KLU
   refactorization skips the pivot growth test (NM_LU_refactorize_unchecked): the residuals
   of the solves are checked instead (gfc3d_ipm_snm_solve_checked). */
static int gfc3d_ipm_snm_refactorize(gfc3d_IPM_SNM_workspace* ws, NumericsMatrix* J) {
  return ws->J_check_residual ? NM_LU_refactorize_unchecked(J) : NM_LU_refactorize(J);
}

/* new factorization of J (new pivots), dropping the kept one */
static int gfc3d_ipm_snm_new_factorization(gfc3d_IPM_SNM_workspace* ws, NumericsMatrix* J) {
  NSM_linear_solver_params* p = NSM_linearSolverParams(J);
  if (p->linear_solver_data && p->solver_free_hook) p->solver_free_hook(p);
  p->linear_solver_data = NULL;
  p->solver_free_hook = NULL;
  NM_set_LU_factorized(J, false);
  const int mode = ws->options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_NEWTON_FACTORIZATION];
  /* AUTO (and MUMPS when it is not built): KLU for LS_4X4_NOSCAL (1.5 times faster than
     CSparse per factorization on the FEM problems); for LS_4X4_QP2 the default sparse solver,
     KLU being slower on its J with the dense blocks Qp2 (Cattaneo-Mindlin hc 0.02: 169 s with
     KLU, 148 s with CSparse) */
  const int noscal = ws->options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_LS_FORM] ==
                     SICONOS_FRICTION_3D_IPM_IPARAM_LS_4X4_NOSCAL;
  if ((mode == SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_KLU_REFACTORIZE ||
       (noscal && (mode == SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_AUTO ||
                   mode == SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_MUMPS))) &&
      NSM_linear_solver_is_available(NSM_KLU))
    p->solver = NSM_KLU;
  return NM_LU_factorize(J);
}

static void gfc3d_ipm_snm_factorize_J(gfc3d_IPM_SNM_workspace* ws, NumericsMatrix* J) {
  CSparseMatrix* C = NM_csc(J);
  NSM_linear_solver_params* p = NSM_linearSolverParams(J);
  ws->J_norm = -1.0;    /* new values */
  if (!C || !p) return; /* NM_LU_solve factorizes */
  /* AUTO / MUMPS: MUMPS on mesh-like problems, a new factorization at each iteration (the LU
     of MUMPS is not refactorized); minus_H is H^T of the problem (nd x m) */
  if (ws->J_mumps == 0)
    ws->J_mumps = gfc3d_ipm_use_mumps(ws->options, ws->M, ws->minus_H) ? 1 : -1;
  if (ws->J_mumps > 0) {
    if (p->linear_solver_data && p->solver_free_hook) p->solver_free_hook(p);
    p->linear_solver_data = NULL;
    p->solver_free_hook = NULL;
    NM_set_LU_factorized(J, false);
    p->solver = NSM_MUMPS;
    NM_LU_factorize(J);
    return;
  }
  const size_t ncol = (size_t)C->n;
  const size_t nnz = (size_t)C->p[ncol];
  const size_t size = ncol + 1 + nnz;
  const int had_map = ws->J_map != NULL;
  /* once the triplet of J is rewritten in place with the same entries at each iteration
     (J_layout_fixed), its values can be copied to the compressed columns: map computed once,
     from the columns compressed at this iteration (NULL if they are not cs_compress of the
     triplet, e.g. with UMFPACK: they are then compressed and compared at each iteration) */
  if (!had_map && ws->J_layout_fixed == 1) {
    ws->J_layout_fixed = 2; /* tried */
    if (J->sparse->origin == NSM_TRIPLET && J->sparse->triplet)
      ws->J_map = CSparseMatrix_compress_map(J->sparse->triplet, C);
  }
  if (had_map) {
    /* the compressed columns of J were updated in place: same pattern by construction */
    if (p->linear_solver_data && !gfc3d_ipm_snm_refactorize(ws, J)) return;
  } else if (ws->J_pattern && ws->J_pattern_size == size && p->linear_solver_data &&
             !memcmp(ws->J_pattern, C->p, (ncol + 1) * sizeof(CS_INT)) &&
             !memcmp(ws->J_pattern + ncol + 1, C->i, nnz * sizeof(CS_INT))) {
    if (!gfc3d_ipm_snm_refactorize(ws, J)) return;
  }
  /* new pattern (or failed refactorization): new factorization */
  if (gfc3d_ipm_snm_new_factorization(ws, J)) return;
  if (had_map) return; /* pattern unchanged */
  if (ws->J_pattern_size != size) {
    free(ws->J_pattern);
    ws->J_pattern = (CS_INT*)malloc(size * sizeof(CS_INT));
    ws->J_pattern_size = ws->J_pattern ? size : 0;
  }
  if (!ws->J_pattern) return;
  memcpy(ws->J_pattern, C->p, (ncol + 1) * sizeof(CS_INT));
  memcpy(ws->J_pattern + ncol + 1, C->i, nnz * sizeof(CS_INT));
}

/* gfc3d_ipm_snm_solve with the residual check of J_check_residual: when it fails (the kept
   pivots inaccurate for these values), new factorization of J and solve again. */
static void gfc3d_ipm_snm_solve_checked(gfc3d_IPM_SNM_workspace* ws, NumericsMatrix* J,
                                        const double* rhs, double* rhs_tmp, double* sol, int m,
                                        int nd, int size, int max_refine) {
  /* MUMPS factorizes J anew at each iteration (gfc3d_ipm_snm_factorize_J): no check */
  double* J_norm = ws->J_check_residual && ws->J_mumps <= 0 ? &ws->J_norm : NULL;
  if (!gfc3d_ipm_snm_solve(J, rhs, rhs_tmp, ws->rhs_row, sol, m, nd, size, max_refine, J_norm))
    return;
  numerics_printf_verbose(1,
                          "IPM_SNM: inaccurate solve with the kept pivots, new factorization");
  if (gfc3d_ipm_snm_new_factorization(ws, J)) return;
  gfc3d_ipm_snm_solve(J, rhs, rhs_tmp, ws->rhs_row, sol, m, nd, size, max_refine, NULL);
}

/* rhs := J sol - rhs, rhs and the result in the order of the equations */
static void gfc3d_ipm_snm_residual(NumericsMatrix* J, const double* sol, double* rhs,
                                   double* rhs_tmp, int m, int nd, int size) {
  gfc3d_ipm_snm_to_row_order(rhs, rhs_tmp, m, nd, size);
  NM_gemv(1.0, J, sol, -1.0, rhs_tmp);
  gfc3d_ipm_snm_to_row_order(rhs_tmp, rhs, m, nd, size);
}

static void gfc3d_ipm_snm_step_noscal(gfc3d_IPM_SNM_workspace* ws) {
  /* locals not carried in the workspace struct */
  /* -Wunused-variable is ignored up to the end of the function: gcc emits it at the end of
     the scope (clang at the declaration) */
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wunused-variable"
  int jacobian_is_nan = 0;
  int pos = 0;
  double nub = 0.0;
  int max_refine = 1;
  double barr_param_a = 0.0, e = 0.0;

  /* problem dimensions and parameters */
  const int m = ws->m;
  const int nd = ws->nd;
  const int d = ws->d;
  const int n = ws->n;
  const int mp2nd = ws->mp2nd;
  const int type = ws->type;
  const double tol = ws->tol;
  const double sgmp1 = ws->sgmp1;
  const double sgmp2 = ws->sgmp2;
  const double sgmp3 = ws->sgmp3;
  const double gmmp1 = ws->gmmp1;
  const double gmmp2 = ws->gmmp2;
  SolverOptions* options = ws->options;
  const int reuse_factorization =
      options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_NEWTON_FACTORIZATION] !=
      SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_NEW;

  /* handles and matrices */
  NumericsMatrix* M = ws->M;
  NumericsMatrix* H = ws->H;
  NumericsMatrix* minus_H = ws->minus_H;
  NumericsMatrix* minus_Ht = ws->minus_Ht;
  NumericsMatrix* minus_M = ws->minus_M;
  NumericsMatrix* eye_nd = ws->eye_nd;
  NumericsMatrix* eye_n = ws->eye_n;
  NumericsMatrix* minus_e = ws->minus_e;
  NumericsMatrix* J = ws->J;
  NumericsMatrix* J_dense = ws->J_dense;
  NumericsMatrix* arrow_r = ws->arrow_r;
  NumericsMatrix* arrow_u = ws->arrow_u;
  NumericsMatrix* subdiff_u = ws->subdiff_u;
  NumericsMatrix* Qp2 = ws->Qp2;

  /* vectors */
  double* w = ws->w;
  double* f = ws->f;
  double* reaction = ws->reaction;
  double* velocity = ws->velocity;
  double* globalVelocity = ws->globalVelocity;
  double* s = ws->s;
  double* primalConstraint = ws->primalConstraint;
  double* dualConstraint = ws->dualConstraint;
  double* complemConstraint = ws->complemConstraint;
  double* fixpConstraint = ws->fixpConstraint;
  double* nub_vec = ws->nub_vec;
  double* diff_fixp_vec = ws->diff_fixp_vec;
  double* d_globalVelocity = ws->d_globalVelocity;
  double* d_velocity = ws->d_velocity;
  double* d_reaction = ws->d_reaction;
  double* d_s = ws->d_s;
  double* u_plus_du = ws->u_plus_du;
  double* r_plus_dr = ws->r_plus_dr;
  double* dudr_jprod = ws->dudr_jprod;
  double* rhs = ws->rhs;
  double* rhs_2 = ws->rhs_2;
  double* rhs_tmp = ws->rhs_tmp;
  double* sol = ws->sol;

  /* iteration state scalars - local copies, copied back at the end */
  int iteration = ws->iteration;
  int hasNotConverged = ws->hasNotConverged;
  double pinfeas = ws->pinfeas;
  double dinfeas = ws->dinfeas;
  double complem = ws->complem;
  double udotr = ws->udotr;
  double uor_mu = ws->uor_mu;
  double projerr = ws->projerr;
  double diff_fixp = ws->diff_fixp;
  double totalresidual = ws->totalresidual;
  double totalresidual_Jor = ws->totalresidual_Jor;
  double barr_param = ws->barr_param;
  double sigma = ws->sigma;
  double alpha_primal = ws->alpha_primal;
  double alpha_dual = ws->alpha_dual;
  double gmm = ws->gmm;
  double scale_sub_diff = ws->scale_sub_diff;
  double LS_norm_p = ws->LS_norm_p;
  double LS_norm_d = ws->LS_norm_d;
  double LS_norm_c = ws->LS_norm_c;
  double LS_norm_f = ws->LS_norm_f;

  /* integer/long bookkeeping */
  long J_nzmax = ws->J_nzmax;
  long J_nz_captured = ws->J_nz_captured;
  size_t subdiff_u_nzmax = ws->subdiff_u_nzmax;

  /* misc */
  FILE* iterates = ws->iterates;
  char fws = ws->fws;

  switch (0) {
    case 0: {
      // Stopping test using norm type
      primalResidual_s_type(velocity, H, globalVelocity, w, s, primalConstraint, &pinfeas, tol,
                            type);
      dualResidual_type(M, globalVelocity, H, reaction, f, dualConstraint, &dinfeas, tol,
                        type);
      // udotr = xdoty_type(n, nd, velocity, reaction, type);
      udotr = xdoty_type(n, nd, velocity, reaction, NORM_2_INF);
      // complem = complemResidualNorm(velocity, reaction, nd, n);
      complem = complemResidualNorm_type(velocity, reaction, nd, n, NORM_2_INF);
      barr_param = NV_dot(nd, reaction, velocity) / n;

      diff_fixp = 0.;
      for (int i = 0; i < n; i++) {
        pos = i * d;

        nub_vec[i] = NV_nrm2(2, velocity + pos + 1);
        diff_fixp_vec[i] = s[i] - nub_vec[i];
      }

      // Stopping test using norm type
      if (type == NORM_2)
        diff_fixp = NV_nrm2(n, diff_fixp_vec);
      else if (type == NORM_INF) {
        diff_fixp = fabs(diff_fixp_vec[0]);
        for (int i = 1; i < n; i++) {
          diff_fixp = fmax(diff_fixp, fabs(diff_fixp_vec[i]));
        }
      } else {
        assert(0);
      }

      // totalresidual = fmax(fmax(fmax(pinfeas, dinfeas),diff_fixp),complem);
      totalresidual = fmax(fmax(fmax(pinfeas, dinfeas), diff_fixp), udotr);
      totalresidual_Jor = fmax(fmax(fmax(pinfeas, dinfeas), diff_fixp), complem);

      // // compute Projection Error

      // projerr = projectionError(velocity, reaction, n, tol);
      /* only for the log (one solve with M): with the log off it is computed once at the end
         of gfc3d_IPM_SNM */
      if (verbose >= 1)
        projerr = projectionError_based_reaction_norm_infinity_conic(
            H, M, f, w, reaction, n, NOT_ON_DUAL_CONE, ws->data);

      // if (total_time > max_time)
      if (0 == 1) {
        // FP: add comment to be able to compile when -Werror,-Wunreachable-code
        //   hasNotConverged = 5;
        //   numerics_printf_verbose(
        //       -1, "| %3i%c| %.1e | %.1e | %.1e | %.1e | %.1e | %.1e | %.1e | %.1e ||",
        //       iteration, fws, pinfeas, dinfeas, diff_fixp, udotr, complem, projerr,
        //       barr_param, sigma);
        //   printf("\nREQUEST TIMEOUT\n");
        //   break;
        // } else if (alpha_primal <= 1e-13) {
        //   hasNotConverged = 6;
        //   numerics_printf_verbose(
        //       -1, "| %3i%c| %.1e | %.1e | %.1e | %.1e | %.1e | %.1e | %.1e | %.1e ||",
        //       iteration, fws, pinfeas, dinfeas, diff_fixp, udotr, complem, projerr,
        //       barr_param, sigma);
        //   printf("\nTiny step-length\n\n");
        //   break;
      }

      // if ( projerr <= tol && totalresidual_Jor <= tol )
      // if ( projerr <= tol )
      if (totalresidual_Jor <= tol) {
        double unitur;
        for (int i = 0; i < n; i++) {
          unitur = NV_dot(3, velocity + 3 * i, reaction + 3 * i);
          if (unitur < 0) numerics_printf_verbose(1, "gfc3d_ipm_snm: u.r < 0: %9.2e", unitur);
        }

        numerics_printf_verbose(
            1, "| %3i%c| %.1e | %.1e | %.1e | %.1e | %.1e | %.1e | %.1e | %.1e ||", iteration,
            fws, pinfeas, dinfeas, diff_fixp, udotr, complem, projerr, barr_param, sigma);

        hasNotConverged = 0;
        break;
      }

      // scale_sub_diff = fmax(0.9, alpha_primal);
      scale_sub_diff = 1.;
      if (iteration == 0) {
        // First linear linear system
        // Create Jac
        J = NM_create(NM_SPARSE, m + 2 * nd + n, m + 2 * nd + n);
        NM_triplet_alloc(J, J_nzmax);
        J->sparse->origin = NSM_TRIPLET;

        // Insert fixed data
        // (block rows: equilibrium, primal, complementarity, fixed point; see
        // gfc3d_ipm_snm_to_row_order)
        NM_insert(J, M, 0, 0);
        NM_insert(J, minus_H, m, 0);
        NM_insert(J, minus_Ht, 0, m + nd);
        NM_insert(J, eye_nd, m, m);
        NM_insert(J, minus_e, m, m + 2 * nd);
        NM_insert(J, eye_n, m + 2 * nd, m + 2 * nd);

        J_nz_captured = J->sparse->triplet
                            ->nz;  // Save nz at this moment for resetting not fixed data after

        // Compute NOT fixed data
        arrow_r = Arrow_repr(reaction, nd, n);  // Allocation is done in Arrow_repr
        arrow_u = Arrow_repr(velocity, nd, n);

        subdiff_u = NM_create(NM_SPARSE, n, nd);  // Allocation of subdiff_u
        NM_triplet_alloc(subdiff_u, (CS_INT)subdiff_u_nzmax);

        for (int i = 0; i < n; ++i) {
          pos = i * d;
          nub = nub_vec[i];

          NM_entry(subdiff_u, i, pos + 1, -1. * scale_sub_diff * velocity[pos + 1] / nub);
          NM_entry(subdiff_u, i, pos + 2, -1. * scale_sub_diff * velocity[pos + 2] / nub);

          fixpConstraint[i] = diff_fixp_vec[i];
        }

        // Insert NOT fixed data to Jac
        NM_insert(J, arrow_r, m + nd, m);
        NM_insert(J, subdiff_u, m + 2 * nd, m);
        NM_insert(J, arrow_u, m + nd, m + nd);

        // J_nz_final = J->sparse->triplet->nz;
      }  // end if iter == 0

      else {
        // Clear memory no longer used
        if (arrow_r) {
          arrow_r = NM_free(arrow_r);
        }
        if (arrow_u) {
          arrow_u = NM_free(arrow_u);
        }
        if (subdiff_u) {
          subdiff_u = NM_free(subdiff_u);
        }

        // Clear internal data
        /* the compressed columns are kept when the new values are copied to them (J_map) */
        const int csc_in_place = reuse_factorization && ws->J_map && J->sparse->csc;
        if (!csc_in_place) NM_clearCSC(J);
        NM_clearDense(J);
        NM_clearCSCTranspose(J);
        NM_clearCSR(J);
        /* the sparse solver data are kept when the factorization is reused
           (gfc3d_ipm_snm_factorize_J) */
        if (!reuse_factorization && J->sparse->linearSolverParams) {
          NSM_linearSolverParams_free(J->sparse->linearSolverParams);
          J->sparse->linearSolverParams = NULL;
        }
        NM_internalData_free(J);
        if (!NM_destructible(J)) {
          NM_clear(J->destructible);
          J->destructible = J;
        }
        J->sparse->triplet->nz = J_nz_captured;  // nz goes back the end point of fixed data

        // Replace the matrix content, without reallocation
        nm_insert_arrow_to_triplet(J->sparse->triplet, m + nd, m, reaction, nd, n);
        nm_insert_arrow_to_triplet(J->sparse->triplet, m + nd, m + nd, velocity, nd, n);

        CSparseMatrix* J_cs = J->sparse->triplet;

        for (int i = 0; i < n; i++) {
          pos = i * d;
          // nub = NV_nrm2(2, velocity+pos+1);
          nub = nub_vec[i];

          for (int j = 1; j < d; j++) {
            J_cs->x[J_cs->nz] = -1. * scale_sub_diff * velocity[pos + j] / nub;
            J_cs->i[J_cs->nz] = mp2nd + i;
            J_cs->p[J_cs->nz++] = m + pos + j;
          }

          // fixpConstraint[i] = s[i] - nub;  // fixpConstraint = s - |u_bar|
          fixpConstraint[i] = diff_fixp_vec[i];
        }
        if (!ws->J_layout_fixed) ws->J_layout_fixed = 1;
        if (csc_in_place) {
          const CS_INT* map = ws->J_map;
          double* Cx = J->sparse->csc->x;
          for (CS_INT k = (CS_INT)J_nz_captured; k < J_cs->nz; k++) Cx[map[k]] = J_cs->x[k];
        }
      }

      jacobian_is_nan = NM_isnan(J);
      if (jacobian_is_nan) {
        numerics_printf_verbose(1, "The Jacobian matrix J contains NaN");
        break;
      }
      if (reuse_factorization) gfc3d_ipm_snm_factorize_J(ws, J);

      // Compute rhs
      NV_copy(m, dualConstraint, rhs);
      JA_prod(velocity, reaction, nd, n, complemConstraint);
      NV_copy(nd, complemConstraint, rhs + m);
      NV_copy(nd, primalConstraint, rhs + m + nd);
      NV_copy(n, fixpConstraint, rhs + m + 2 * nd);

      NV_scal(m + 2 * nd + n, -1.0, rhs);
      NV_copy(m + 2 * nd + n, rhs, rhs_2);  // rhs_2 = old rhs (already had minus sign)

      if (NV_nrm2(n, fixpConstraint) > complemResidualNorm(velocity, reaction, nd, n)) {
        sigma = 0.499;
      } else {
        // Solve
        max_refine = 1;
        if (options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT] ==
            SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT_YES)
          max_refine = 10;
        gfc3d_ipm_snm_solve_checked(ws, J, rhs_2, rhs_tmp, sol, m, nd, m + 2 * nd + n,
                                    max_refine);

        // Compute direction
        NV_copy(m, sol, d_globalVelocity);
        NV_copy(nd, sol + m, d_velocity);
        NV_copy(nd, sol + m + nd, d_reaction);
        NV_copy(n, sol + m + 2 * nd, d_s);

        // Compute step-length
        alpha_primal = getStepLength(velocity, d_velocity, nd, n, 0.999);
        alpha_dual = getStepLength(reaction, d_reaction, nd, n, 0.999);
        alpha_primal = alpha_dual = fmin(alpha_primal, alpha_dual);

        // gmm = gmmp1 + gmmp2 * alpha_primal;

        /* ----- Corrector step of Mehrotra ----- */
        NV_copy(nd, velocity, u_plus_du);
        NV_copy(nd, reaction, r_plus_dr);
        NV_axpy(nd, alpha_primal, d_velocity, u_plus_du);
        NV_axpy(nd, alpha_dual, d_reaction, r_plus_dr);

        barr_param_a = NV_dot(nd, u_plus_du, r_plus_dr) / n;
        e = barr_param > sgmp1 ? fmax(1.0, sgmp2 * pow(alpha_primal, 2)) : sgmp3;
        // sigma = 0.49*fmin(1.0, pow(barr_param_a / barr_param, e));
        sigma = 0.499 * fmin(1., pow(barr_param_a / barr_param, e));

        // Compute rhs for 2nd linear system
        NV_copy(m + 2 * nd + n, rhs_2, rhs);  // Get back value for rhs

        if (sigma < 0.25) {
          JA_prod(d_velocity, d_reaction, nd, n, dudr_jprod);
          NV_axpy(nd, -1., dudr_jprod, rhs + m);
        }
      }

      for (int k = 0; k < nd; rhs[m + k] += 2 * sigma * barr_param, k += d);
      NV_copy(m + 2 * nd + n, rhs, rhs_2);  // rhs_2 = old rhs

      // SOLVE
      // NM_LU_solve(J, rhs, 1);

      max_refine = 1;
      if (options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT] ==
          SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT_YES)
        max_refine = 10;
      gfc3d_ipm_snm_solve_checked(ws, J, rhs_2, rhs_tmp, sol, m, nd, m + 2 * nd + n,
                                  max_refine);

      /* residuals of the second system, for the log only */
      if (verbose >= 1) {
        gfc3d_ipm_snm_residual(J, sol, rhs_2, rhs_tmp, m, nd, m + 2 * nd + n);

        LS_norm_d = NV_nrm2(m, rhs_2);
        LS_norm_c = NV_nrm2(nd, rhs_2 + m);
        LS_norm_p = NV_nrm2(nd, rhs_2 + m + nd);
        LS_norm_f = NV_nrm2(n, rhs_2 + m + 2 * nd);
      }

      NV_copy(m, sol, d_globalVelocity);
      NV_copy(nd, sol + m, d_velocity);
      NV_copy(nd, sol + m + nd, d_reaction);
      NV_copy(n, sol + m + 2 * nd, d_s);

      /* computing the step-length */
      alpha_primal = getStepLength(velocity, d_velocity, nd, n, gmm);
      alpha_dual = getStepLength(reaction, d_reaction, nd, n, gmm);
      alpha_primal = alpha_dual = fmin(alpha_primal, alpha_dual);
      gmm = gmmp1 + gmmp2 * alpha_primal;

      NV_axpy(m, alpha_primal, d_globalVelocity, globalVelocity);
      NV_axpy(nd, alpha_primal, d_velocity, velocity);
      NV_axpy(nd, alpha_primal, d_reaction, reaction);
      NV_axpy(n, alpha_primal, d_s, s);

      // total_time += (double)(t2 - t1) / (double)clk_tck;

      if (NV_isnan(globalVelocity, m) | NV_isnan(velocity, nd) | NV_isnan(reaction, nd) |
          NV_isnan(s, n)) {
        hasNotConverged = 2;
        break;
      }

      break;
    }

      /*  Build the Jacobian matrix without reducing the linear system.
      *
      *  NT scaling is used, the matrix to factorize is the following:
      *
      *         m        nd        nd      s
      *      |  M        0        -H^T     0 | m
      *      |                               |
      *  J = |  0       Qp2         I      0 | nd
      *      |                               |
      *      | -H        I          0     -e | nd
      *      |                               |
      *      |  0  [0 -ub'/|ub|]    0      I | n
      *
      *
      * Case of a non-reduced system. Building the right-hand side related to the first
      system

        with NT scaling
        rhs = -
        [      M*v - H'*r - f      ]  m         dualConstraint
        [            r             ]  nd        complemConstraint    r - 2 mu u^-1
        [   u - H*v - w - phi(s)   ]  nd        primalConstraint
        [         s - |ub|         ]  n
     */
  }
  /* ---- copy back modified state ---- */
  ws->hasNotConverged = hasNotConverged;
  ws->jacobian_is_nan = jacobian_is_nan;
  ws->pinfeas = pinfeas;
  ws->dinfeas = dinfeas;
  ws->complem = complem;
  ws->udotr = udotr;
  ws->uor_mu = uor_mu;
  ws->projerr = projerr;
  ws->diff_fixp = diff_fixp;
  ws->totalresidual = totalresidual;
  ws->totalresidual_Jor = totalresidual_Jor;
  ws->barr_param = barr_param;
  ws->sigma = sigma;
  ws->alpha_primal = alpha_primal;
  ws->alpha_dual = alpha_dual;
  ws->gmm = gmm;
  ws->scale_sub_diff = scale_sub_diff;
  ws->LS_norm_p = LS_norm_p;
  ws->LS_norm_d = LS_norm_d;
  ws->LS_norm_c = LS_norm_c;
  ws->LS_norm_f = LS_norm_f;
  ws->J_nzmax = J_nzmax;
  ws->J_nz_captured = J_nz_captured;

  ws->J = J;
  ws->J_dense = J_dense;
  ws->arrow_r = arrow_r;
  ws->arrow_u = arrow_u;
  ws->subdiff_u = subdiff_u;
  ws->Qp2 = Qp2;
}
#pragma GCC diagnostic pop

static void gfc3d_ipm_snm_step_qp2(gfc3d_IPM_SNM_workspace* ws) {
  /* locals not carried in the workspace struct */
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wunused-variable"
  int jacobian_is_nan = 0;
  int pos = 0;
  double nub = 0.0;
  int max_refine = 1;
  double barr_param_a = 0.0, e = 0.0;

  /* problem dimensions and parameters */
  const int m = ws->m;
  const int nd = ws->nd;
  const int d = ws->d;
  const int n = ws->n;
  const int mp2nd = ws->mp2nd;
  const int type = ws->type;
  const double tol = ws->tol;
  const double sgmp1 = ws->sgmp1;
  const double sgmp2 = ws->sgmp2;
  const double sgmp3 = ws->sgmp3;
  const double gmmp1 = ws->gmmp1;
  const double gmmp2 = ws->gmmp2;
  SolverOptions* options = ws->options;
  const int reuse_factorization =
      options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_NEWTON_FACTORIZATION] !=
      SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_NEW;

  /* handles and matrices */
  NumericsMatrix* M = ws->M;
  NumericsMatrix* H = ws->H;
  NumericsMatrix* minus_H = ws->minus_H;
  NumericsMatrix* minus_Ht = ws->minus_Ht;
  NumericsMatrix* minus_M = ws->minus_M;
  NumericsMatrix* eye_nd = ws->eye_nd;
  NumericsMatrix* eye_n = ws->eye_n;
  NumericsMatrix* minus_e = ws->minus_e;
  NumericsMatrix* J = ws->J;
  NumericsMatrix* J_dense = ws->J_dense;
  NumericsMatrix* arrow_r = ws->arrow_r;
  NumericsMatrix* arrow_u = ws->arrow_u;
  NumericsMatrix* subdiff_u = ws->subdiff_u;

  /* vectors */
  double* w = ws->w;
  double* f = ws->f;
  double* reaction = ws->reaction;
  double* velocity = ws->velocity;
  double* globalVelocity = ws->globalVelocity;
  double* s = ws->s;
  double* primalConstraint = ws->primalConstraint;
  double* dualConstraint = ws->dualConstraint;
  double* complemConstraint = ws->complemConstraint;
  double* fixpConstraint = ws->fixpConstraint;
  double* nub_vec = ws->nub_vec;
  double* diff_fixp_vec = ws->diff_fixp_vec;
  double* d_globalVelocity = ws->d_globalVelocity;
  double* d_velocity = ws->d_velocity;
  double* d_reaction = ws->d_reaction;
  double* d_s = ws->d_s;
  double* u_plus_du = ws->u_plus_du;
  double* r_plus_dr = ws->r_plus_dr;
  double* dudr_jprod = ws->dudr_jprod;
  double* rhs = ws->rhs;
  double* rhs_2 = ws->rhs_2;
  double* rhs_tmp = ws->rhs_tmp;
  double* sol = ws->sol;

  /* iteration state scalars - local copies, copied back at the end */
  int iteration = ws->iteration;
  int hasNotConverged = ws->hasNotConverged;
  double pinfeas = ws->pinfeas;
  double dinfeas = ws->dinfeas;
  double complem = ws->complem;
  double udotr = ws->udotr;
  double uor_mu = ws->uor_mu;
  double projerr = ws->projerr;
  double diff_fixp = ws->diff_fixp;
  double totalresidual = ws->totalresidual;
  double totalresidual_Jor = ws->totalresidual_Jor;
  double barr_param = ws->barr_param;
  double sigma = ws->sigma;
  double alpha_primal = ws->alpha_primal;
  double alpha_dual = ws->alpha_dual;
  double gmm = ws->gmm;
  double scale_sub_diff = ws->scale_sub_diff;
  double LS_norm_p = ws->LS_norm_p;
  double LS_norm_d = ws->LS_norm_d;
  double LS_norm_c = ws->LS_norm_c;
  double LS_norm_f = ws->LS_norm_f;

  /* integer/long bookkeeping */
  long J_nzmax = ws->J_nzmax;
  long J_nz_captured = ws->J_nz_captured;

  /* misc */
  FILE* iterates = ws->iterates;
  char fws = ws->fws;

  NumericsMatrix* Qp2 = ws->Qp2;
  double* p2 = ws->p2;
  double* Qp_u = ws->Qp_u;
  double* Qp_du = ws->Qp_du;
  double* Qpinv_dr = ws->Qpinv_dr;
  double* ududr = ws->ududr;
  double* Qp_ududr = ws->Qp_ududr;
  double* velocity_inv = ws->velocity_inv;
  size_t H_nzmax = ws->H_nzmax;
  size_t M_nzmax = ws->M_nzmax;

  switch (0) {
    case 0: {
      // Stopping test using norm type
      primalResidual_s_type(velocity, H, globalVelocity, w, s, primalConstraint, &pinfeas, tol,
                            type);
      dualResidual_type(M, globalVelocity, H, reaction, f, dualConstraint, &dinfeas, tol,
                        type);
      // udotr = xdoty_type(n, nd, velocity, reaction, type);
      udotr = xdoty_type(n, nd, velocity, reaction, NORM_2_INF);
      complem = complemResidualNorm(velocity, reaction, nd, n);
      barr_param = NV_dot(nd, reaction, velocity) / n;

      diff_fixp = 0.;
      for (int i = 0; i < nd; i += d) {
        nub = NV_nrm2(2, velocity + i + 1);
        diff_fixp_vec[i / d] = fabs(s[i / d] - nub);
      }

      // Stopping test using norm type
      if (type == NORM_2)
        diff_fixp = NV_nrm2(n, diff_fixp_vec);
      else if (type == NORM_INF) {
        int maxIndex = NV_iamax(n, diff_fixp_vec);
        diff_fixp = fabs(diff_fixp_vec[maxIndex]);
      } else {
        assert(0);
      }

      // totalresidual = fmax(fmax(fmax(pinfeas, dinfeas),diff_fixp),complem);
      totalresidual = fmax(fmax(fmax(pinfeas, dinfeas), diff_fixp), udotr);

      // compute Projection Error
      // projerr = projectionError(velocity, reaction, n, tol);
      /* only for the log (one solve with M): with the log off it is computed once at the end
         of gfc3d_IPM_SNM */
      if (verbose >= 1)
        projerr = projectionError_based_reaction_norm_infinity_conic(
            H, M, f, w, reaction, n, NOT_ON_DUAL_CONE, ws->data);

      if (totalresidual <= tol) {
        double unitur;
        for (int i = 0; i < n; i++) {
          unitur = NV_dot(3, velocity + 3 * i, reaction + 3 * i);
          if (unitur < 0) numerics_printf_verbose(1, "gfc3d_ipm_snm: u.r < 0: %9.2e", unitur);
        }

        if (options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_ITERATES_MATLAB_FILE]) {
          fprintf(iterates,
                  "%d %.10e %.10e %.10e %.10e %.10e %.10e %.10e %.10e %.10e %.10e %.10e "
                  "%.10e %.10e %.10e %.10e %.10e;\n",
                  iteration, pinfeas, dinfeas, diff_fixp, uor_mu, udotr, projerr, barr_param,
                  alpha_primal, fabs(d_globalVelocity[NV_iamax(m, d_globalVelocity)]),
                  fabs(d_velocity[NV_iamax(nd, d_velocity)]),
                  fabs(d_reaction[NV_iamax(nd, d_reaction)]), fabs(d_s[NV_iamax(n, d_s)]),
                  LS_norm_p, LS_norm_d, LS_norm_c, LS_norm_f);
        }

        numerics_printf_verbose(
            1, "| %3i%c| %.1e | %.1e | %.1e | %.1e | %.1e | %.1e | %.1e | %.1e ||", iteration,
            fws, pinfeas, dinfeas, diff_fixp, udotr, complem, projerr, barr_param, sigma);

        hasNotConverged = 0;
        break;
      }

      // First linear linear system
      /* J is assembled once with its fixed blocks (M, H, identities, e); the blocks that
         depend on the iterate, Qp2 = Q_{p^2} (NT scaling) and the subdifferential of |u_T|,
         are then written in its triplet at each iteration, always with the same entries
         (zeros included): the pattern of J does not change and its factorization keeps the
         pivot order (gfc3d_ipm_snm_factorize_J), as for LS_4X4_NOSCAL. */
      if (!J) {
        J = NM_create(NM_SPARSE, m + 2 * nd + n, m + 2 * nd + n);
        J_nzmax = (long)(M_nzmax + 2 * H_nzmax + (size_t)(2 * nd) + (size_t)(2 * n) +
                         (size_t)(d * d * n) + (size_t)((d - 1) * n));
        NM_triplet_alloc(J, J_nzmax);
        J->sparse->origin = NSM_TRIPLET;
        // (block rows: equilibrium, primal, complementarity, fixed point; see
        // gfc3d_ipm_snm_to_row_order)
        NM_insert(J, M, 0, 0);
        NM_insert(J, minus_H, m, 0);
        NM_insert(J, eye_nd, m, m);
        NM_insert(J, minus_Ht, 0, m + nd);
        NM_insert(J, eye_nd, m + nd, m + nd);
        NM_insert(J, minus_e, m, m + 2 * nd);
        NM_insert(J, eye_n, m + 2 * nd, m + 2 * nd);
        J_nz_captured = J->sparse->triplet->nz; /* end of the fixed data */
      } else {
        /* the compressed columns are kept when the new values are copied to them (J_map) */
        const int csc_in_place = reuse_factorization && ws->J_map && J->sparse->csc;
        if (!csc_in_place) NM_clearCSC(J);
        NM_clearDense(J);
        NM_clearCSCTranspose(J);
        NM_clearCSR(J);
        /* the sparse solver data are kept when the factorization is reused */
        if (!reuse_factorization && J->sparse->linearSolverParams) {
          NSM_linearSolverParams_free(J->sparse->linearSolverParams);
          J->sparse->linearSolverParams = NULL;
        }
        NM_internalData_free(J);
        if (!NM_destructible(J)) {
          NM_clear(J->destructible);
          J->destructible = J;
        }
        J->sparse->triplet->nz = J_nz_captured; /* back to the end of the fixed data */
      }

      /* Matrix filling: Qp2 in the (complementarity, u) block, the subdifferential of |u_T|
         in the (fixed point, u) block */
      scale_sub_diff = fmax(0.9, alpha_primal);
      Nesterov_Todd_vector(2, velocity, reaction, nd, n, p2);
      CSparseMatrix* J_cs = J->sparse->triplet;
      nm_insert_quad_repr_to_triplet(J_cs, m + nd, m, p2, nd, n);
      for (int i = 0; i < n; ++i) {
        pos = i * d;
        nub = NV_nrm2(2, velocity + pos + 1);
        for (int j = 1; j < d; j++) {
          J_cs->x[J_cs->nz] = -1. * scale_sub_diff * velocity[pos + j] / nub;
          J_cs->i[J_cs->nz] = mp2nd + i;
          J_cs->p[J_cs->nz++] = m + pos + j;
        }
        fixpConstraint[i] = s[i] - nub;  // fixpConstraint = s - |u_bar|
      }
      if (!ws->J_layout_fixed) ws->J_layout_fixed = 1;
      if (reuse_factorization && ws->J_map && J->sparse->csc) {
        const CS_INT* map = ws->J_map;
        double* Cx = J->sparse->csc->x;
        for (CS_INT k = (CS_INT)J_nz_captured; k < J_cs->nz; k++) Cx[map[k]] = J_cs->x[k];
      }

      jacobian_is_nan = NM_isnan(J);
      if (jacobian_is_nan) {
        numerics_printf_verbose(1, "The Jacobian matrix J contains NaN");
        break;
      }
      if (reuse_factorization) gfc3d_ipm_snm_factorize_J(ws, J);

      // Compute rhs
      NV_copy(m, dualConstraint, rhs);
      NV_copy(nd, reaction, rhs + m);
      NV_copy(nd, primalConstraint, rhs + m + nd);
      NV_copy(n, fixpConstraint, rhs + m + 2 * nd);

      NV_scal(m + 2 * nd + n, -1.0, rhs);
      NV_copy(m + 2 * nd + n, rhs, rhs_2);  // rhs_2 = old rhs

      // Solve
      // rhs_tmp = NV_calloc(m + 2 * nd + n);
      max_refine = 1;
      if (options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT] ==
          SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT_YES)
        max_refine = 10;
      gfc3d_ipm_snm_solve_checked(ws, J, rhs_2, rhs_tmp, sol, m, nd, m + 2 * nd + n,
                                  max_refine);

      // Compute direction
      NV_copy(m, sol, d_globalVelocity);
      NV_copy(nd, sol + m, d_velocity);
      NV_copy(nd, sol + m + nd, d_reaction);
      NV_copy(n, sol + m + 2 * nd, d_s);

      // Compute step-length
      alpha_primal = getStepLength(velocity, d_velocity, nd, n, 0.999);
      alpha_dual = getStepLength(reaction, d_reaction, nd, n, 0.999);
      alpha_primal = alpha_dual = fmin(alpha_primal, alpha_dual);

      gmm = gmmp1 + gmmp2 * alpha_primal;

      /* ----- Corrector step of Mehrotra ----- */
      NV_copy(nd, velocity, u_plus_du);
      NV_copy(nd, reaction, r_plus_dr);
      NV_axpy(nd, alpha_primal, d_velocity, u_plus_du);
      NV_axpy(nd, alpha_dual, d_reaction, r_plus_dr);

      barr_param_a = NV_dot(nd, u_plus_du, r_plus_dr) / n;
      e = barr_param > sgmp1 ? fmax(1.0, sgmp2 * pow(alpha_primal, 2)) : sgmp3;
      sigma = 0.5 * fmin(1.0, pow(barr_param_a / barr_param, e));

      // if (diff_fixp > 10.*udotr)
      if (NV_nrm2(n, diff_fixp_vec) > 1. * complem) {
        sigma = 0.5;
      }

      // Compute rhs for 2nd linear system
      NV_copy(m + 2 * nd + n, rhs_2,
              rhs);  // Get back value for rhs (already had minus sign inside)

      QNTpz(velocity, reaction, d_velocity, nd, n, Qp_du);  // Qp_du = du_affine_hat
      QNTpinvz(velocity, reaction, d_reaction, nd, n,
               Qpinv_dr);                                // Qpinv_dr = dr_affine_check
      JA_prod(Qp_du, Qpinv_dr, nd, n, dudr_jprod);       // dudr_jprod = Qp_du o Qpinv_dr
      QNTpz(velocity, reaction, velocity, nd, n, Qp_u);  // Qp_u = u_hat
      Jxinvprody(Qp_u, dudr_jprod, nd, n, ududr);  // ududr = u_hat_inv o (Qp_du o Qpinv_dr)
      QNTpz(velocity, reaction, ududr, nd, n,
            Qp_ududr);  // Qp_ududr = Qp * [ u_hat_inv o (Qp_du o Qpinv_dr) ]

      JA_inv(velocity, nd, n, velocity_inv);  // velocity_inv = u^-1
      NV_scal(nd, 2. * sigma * barr_param,
              velocity_inv);  // velocity_inv = 2 * sigma * mu * u^-1

      NV_axpy(nd, -1.0, Qp_ududr, rhs + m);
      NV_axpy(nd, 1.0, velocity_inv, rhs + m);

      NV_copy(m + 2 * nd + n, rhs, rhs_2);  // rhs_2 = old rhs

      // SOLVE
      // NM_LU_solve(J, rhs, 1);

      max_refine = 1;
      if (options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT] ==
          SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT_YES)
        max_refine = 10;
      gfc3d_ipm_snm_solve_checked(ws, J, rhs_2, rhs_tmp, sol, m, nd, m + 2 * nd + n,
                                  max_refine);

      gfc3d_ipm_snm_residual(J, sol, rhs_2, rhs_tmp, m, nd, m + 2 * nd + n);

      LS_norm_d = NV_nrm2(m, rhs_2);
      LS_norm_c = NV_nrm2(nd, rhs_2 + m);
      LS_norm_p = NV_nrm2(nd, rhs_2 + m + nd);
      LS_norm_f = NV_nrm2(n, rhs_2 + m + 2 * nd);

      NV_copy(m, sol, d_globalVelocity);
      NV_copy(nd, sol + m, d_velocity);
      NV_copy(nd, sol + m + nd, d_reaction);
      NV_copy(n, sol + m + 2 * nd, d_s);

      /* computing the step-length */
      alpha_primal = getStepLength(velocity, d_velocity, nd, n, gmm);
      alpha_dual = getStepLength(reaction, d_reaction, nd, n, gmm);
      alpha_primal = alpha_dual = fmin(alpha_primal, alpha_dual);

      NV_axpy(m, alpha_primal, d_globalVelocity, globalVelocity);
      NV_axpy(nd, alpha_primal, d_velocity, velocity);
      NV_axpy(nd, alpha_primal, d_reaction, reaction);
      NV_axpy(n, alpha_primal, d_s, s);

      if (NV_isnan(globalVelocity, m) | NV_isnan(velocity, nd) | NV_isnan(reaction, nd) |
          NV_isnan(s, n)) {
        hasNotConverged = 2;
        break;
      }

      break;
    }
  }
  /* ---- copy back modified state ---- */
  ws->hasNotConverged = hasNotConverged;
  ws->jacobian_is_nan = jacobian_is_nan;
  ws->pinfeas = pinfeas;
  ws->dinfeas = dinfeas;
  ws->complem = complem;
  ws->udotr = udotr;
  ws->uor_mu = uor_mu;
  ws->projerr = projerr;
  ws->diff_fixp = diff_fixp;
  ws->totalresidual = totalresidual;
  ws->totalresidual_Jor = totalresidual_Jor;
  ws->barr_param = barr_param;
  ws->sigma = sigma;
  ws->alpha_primal = alpha_primal;
  ws->alpha_dual = alpha_dual;
  ws->gmm = gmm;
  ws->scale_sub_diff = scale_sub_diff;
  ws->LS_norm_p = LS_norm_p;
  ws->LS_norm_d = LS_norm_d;
  ws->LS_norm_c = LS_norm_c;
  ws->LS_norm_f = LS_norm_f;
  ws->J_nzmax = J_nzmax;
  ws->J_nz_captured = J_nz_captured;

  ws->J = J;
  ws->J_dense = J_dense;
  ws->arrow_r = arrow_r;
  ws->arrow_u = arrow_u;
  ws->subdiff_u = subdiff_u;
  ws->Qp2 = Qp2;
}
#pragma GCC diagnostic pop

/*
 * Implementation contains the following functions:
 *  - init ---> same routine as for gfc3d_IPM
 *  - free ---> deallocate memory, same routine as for gfc3d_ipm
 *  - gfc3d_IPM_SNM_setDefaultSolverOptions - setup default solver parameters
 *  - gfc3d_IPM_SNM - optimization method
 */
void gfc3d_IPM_SNM(GlobalFrictionContactProblem* restrict problem, double* restrict reaction,
                   double* restrict velocity, double* restrict globalVelocity,
                   int* restrict info, SolverOptions* restrict options) {
  if (gfc3d_ipm_refuse_frictionless(problem->mu, problem->numberOfContacts, "gfc3d_IPM_SNM",
                                    info, options))
    return;
  // verbose = 3;

  // int type = NORM_2;
  int type = NORM_INF;

  char* blk_num_name = NULL;

  // the size of the problem detection
  int m = problem->M->size0;
  int nd = problem->H->size1;
  int d = problem->dimension;
  int n = problem->numberOfContacts;

  int mp2nd = m + 2 * nd;
  int no_m = 0, no_nd = 0;

  NumericsMatrix* M = NULL;
  NumericsMatrix* H_tilde = NULL;

  /* globalFrictionContactProblem_display(problem); */

  gfc3d_ipm_snm_prepare_problem(problem, options, m, nd, &M, &H_tilde);

  // initialize solver if it is not set
  int internal_allocation = 0;
  size_t work_size = (size_t)(m + nd + nd + nd / d);
  if (!options->dWork || (options->dWorkSize < work_size)) {
    gfc3d_IPM_init(problem, options, work_size);
    internal_allocation = 1;
  }

  Gfc3d_IPM_init_data* data = (Gfc3d_IPM_init_data*)options->solverData;
  /* the solves with M (starting point, projection error) use Cholesky, LU for a non-symmetric
     M (the Newton systems are always solved by LU) */
  data->cholesky_failed = !NM_is_symmetric(problem->M);
  if (data->cholesky_failed)
    numerics_printf_verbose(1, "gfc3d_ipm_snm: M is not symmetric, solves with M by LU");

  double* f = problem->q;

  NumericsMatrix* H = NULL;
  double* w = NULL;
  double* w_ori = NULL;
  NumericsMatrix* minus_H = NULL;
  NumericsMatrix* minus_Ht = NULL;
  NumericsMatrix* Ht = NULL;
  NumericsMatrix* minus_M = NULL;
  gfc3d_ipm_snm_scale_problem(M, H_tilde, problem, data, nd, &H, &w, &w_ori, &minus_H,
                              &minus_Ht, &Ht, &minus_M);
  no_nd++;

  double alpha_primal = data->internal_params->alpha_primal;
  double alpha_dual = data->internal_params->alpha_dual;
  double barr_param = data->internal_params->barr_param;
  double sigma = data->internal_params->sigma;
  sigma = 0.3;
  // double alpha_complem = 0., alpha_diffixP = 0.;
  // double min_alpha_primal = 1.;

  // /* COMPUTATION OF A NEW STARTING POINT */
  // // set the reaction vector to an arbitrary value in the interior of the cone
  // for (int  i = 0; i<nd; i++)
  //     if (i % d == 0) reaction[i] = 0.1;
  //     else reaction[i] = 0.01;

  // // computation of the global velocity vector: v = M\(H'*r+f)
  // for (int  i = 0; i<m; i++) globalVelocity[i] = f[i];
  // NM_tgemv(1.0, H, reaction, 1.0, globalVelocity);
  // NM_Cholesky_solve(NM_preserve(M), globalVelocity, 1);

  // for (int  i = 0; i<nd; i++)
  //     if (i % d == 0) velocity[i] = 0.1;
  //     else velocity[i] = 0.01;

  double tol = options->dparam[SICONOS_DPARAM_TOL];
  int max_iter = options->iparam[SICONOS_IPARAM_MAX_ITER];

  double sgmp1 = options->dparam[SICONOS_FRICTION_3D_IPM_SIGMA_PARAMETER_1];
  double sgmp2 = options->dparam[SICONOS_FRICTION_3D_IPM_SIGMA_PARAMETER_2];
  double sgmp3 = options->dparam[SICONOS_FRICTION_3D_IPM_SIGMA_PARAMETER_3];
  double gmmp1 = options->dparam[SICONOS_FRICTION_3D_IPM_GAMMA_PARAMETER_1];
  double gmmp2 = options->dparam[SICONOS_FRICTION_3D_IPM_GAMMA_PARAMETER_2];

  int hasNotConverged = 1;
  int iteration = 0;
  double pinfeas = 1e300;
  //  double pinfeas_new = 1e300;
  double dinfeas = 1e300;
  double complem = 1e300;
  // double complem_p = 1e300;
  // double dualgap = 1e300;
  double udotr = 1e300, uor_mu = 1e300;
  double projerr = 1e300;  //, projerr_u = 1e300;
  // double error[6];
  double totalresidual = 1e300, /*totalresidual_mu = 1e300,*/ totalresidual_Jor = 1e300;

  double diff_fixp = 1e300;
  double* diff_fixp_vec = NV_calloc(n);

  double* primalConstraint = data->tmp_vault_nd[no_nd++];
  double* dualConstraint = data->tmp_vault_m[no_m++];
  double* complemConstraint = data->tmp_vault_nd[no_nd++];
  // double* complemConstraint_mu = data->tmp_vault_nd[no_nd++];
  double* fixpConstraint = NV_calloc(n);
  double* arr_norm_theta = NV_calloc(max_iter);
  //  double norm_theta = 1e300;

  double gmm = gmmp1 + gmmp2;
  double norm_f = NV_nrm2(m, f);
  double norm_w = NV_nrm2(nd, w);

  double* velocity_inv = NV_calloc(nd);
  double* d_globalVelocity = NV_calloc(m);
  double* d_velocity = NV_calloc(nd);
  double* d_reaction = NV_calloc(nd);
  double* d_s = NV_calloc(n);
  double* s = NV_calloc(n);

  double* u_plus_du = data->tmp_vault_nd[no_nd++];   // for Mehrotra
  double* r_plus_dr = data->tmp_vault_nd[no_nd++];   // for Mehrotra
  double* dudr_jprod = data->tmp_vault_nd[no_nd++];  // for Mehrotra
  // double* s_plus_ds = data->tmp_vault_nd[no_n++];    // for Mehrotra
  // double diff_fixp_plus = 1e300;

  double* rhs = options->dWork;
  double* rhs_2 = NV_calloc(m + 2 * nd + n);
  double* rhs_tmp = NV_calloc(m + 2 * nd + n);
  double* sol = NV_calloc(m + 2 * nd + n);

  double* nub_vec = NV_calloc(n);

  char fws = ' '; /* finish without scaling */

  /* norm of the residuals of teh second linear system */
  double LS_norm_p = 0.;  // primal feasibility
  double LS_norm_d = 0.;  // dual feaqsibility
  double LS_norm_c = 0.;  // complementarity
  double LS_norm_f = 0.;  // fixed point

  NumericsMatrix *J = NULL, *J_dense = NULL;
  NumericsMatrix *arrow_r = NULL, *arrow_u = NULL;

  long J_nzmax;
  size_t H_nzmax = NM_nnz(H);
  size_t M_nzmax = NM_nnz(M);
  //  size_t arrow_nzmax = 0;
  size_t subdiff_u_nzmax = 0;
  /* For CLASSIFICATION BNRT */
  int nB, nN, nR, nT;
  nB = nN = nR = nT = 0;
  int* setR = (int*)calloc((size_t)n, sizeof(int));

  size_t J_nz_captured = 0;

  // For QP2
  double* Qp_u = data->tmp_vault_nd[no_nd++];
  double* Qp_du = data->tmp_vault_nd[no_nd++];
  double* Qpinv_dr = data->tmp_vault_nd[no_nd++];
  double* ududr = data->tmp_vault_nd[no_nd++];
  double* Qp_ududr = data->tmp_vault_nd[no_nd++];

  if (options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_GET_PROBLEM_INFO] ==
      SICONOS_FRICTION_3D_IPM_GET_PROBLEM_INFO_YES) {
    numerics_printf_verbose(1, "---- GFC3D - IPM - Problem information");
    numerics_printf_verbose(1, "---- GFC3D - IPM - 1-norm of M = %g norm of f = %g ",
                            NM_norm_1(M), norm_f);
    numerics_printf_verbose(1, "---- GFC3D - IPM - inf-norm of M = %g ", NM_norm_inf(M));

    numerics_printf_verbose(1, "---- GFC3D - IPM - 1-norm of H = %g norm of w = %g ",
                            NM_norm_1(problem->H), norm_w);
    numerics_printf_verbose(1, "---- GFC3D - IPM - inf-norm of H = %g ",
                            NM_norm_inf(problem->H));
    numerics_printf_verbose(1, "---- GFC3D - IPM - M is symmetric = %i ", NM_is_symmetric(M));

    numerics_printf_verbose(1, "---- GFC3D - IPM - M size = (%i, %i) ", M->size0, M->size1);
    numerics_printf_verbose(1, "---- GFC3D - IPM - H size = (%i, %i) ", problem->H->size0,
                            problem->H->size1);
  }

  /* ---- IPM iterations ---- */
  numerics_printf_verbose(1, "problem dimensions n, nd x m: %1i, %6i x %-6i", n, nd, m);
  switch (options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_LS_FORM]) {
    case SICONOS_FRICTION_3D_IPM_IPARAM_LS_4X4_NOSCAL: {
      numerics_printf_verbose(1,
                              "Global friction contact problem - LS solution: 4x4 no scaling");
      // arrow_nzmax = (d * 3 - 2) * n;
      subdiff_u_nzmax = (size_t)(2 * n);
      J_nzmax = (long)(M_nzmax + H_nzmax + (size_t)(2 * (d * 3 - 2) * n) + H_nzmax +
                       (size_t)nd + (size_t)n + (size_t)(2 * n) + (size_t)n);
      break;
    }
    case SICONOS_FRICTION_3D_IPM_IPARAM_LS_4X4_QP2: {
      numerics_printf_verbose(1,
                              "Global friction contact problem - LS solution: 4x4 NT scaling "
                              "with Qp2 and Mehrotra\n");
      break;
    }

    default: {
      printf("ERROR\n");
    }
  }

  numerics_printf_verbose(1,
                          "| it  | pinfeas | dinfeas |  |s-ub| |Ma|ui'ri||  |uor|  | prj err "
                          "| barpram |  sigma  ||  alpha  |  |dv|   |  |du|   |  |dr|   |  "
                          "|ds|   | ls prim | ls dual | ls comp | ls fixP |");
  numerics_printf_verbose(1,
                          "-------------------------------------------------------------------"
                          "-------------------------------------------------------------------"
                          "--------------------------------------------");

  double* p2 = data->tmp_vault_nd[no_nd++];
  NumericsMatrix* Qp2 = NULL;
  NumericsMatrix* eye_nd = NM_eye(nd);
  NumericsMatrix* eye_n = NM_eye(n);
  NumericsMatrix* subdiff_u = NULL;

  NumericsMatrix* minus_e = NULL;
  minus_e = NM_create(NM_SPARSE, nd, n);
  size_t minus_e_nzmax = (size_t)n;
  NM_triplet_alloc(minus_e, (CS_INT)minus_e_nzmax);
  for (int i = 0; i < n; ++i) {
    NM_entry(minus_e, i * d, i, -1.);
  }

  FILE* iterates = NULL;
  FILE* iterates_2 = NULL;
  FILE* sol_file = NULL;

  char* strToken = NULL;
  char* str = (char*)malloc(200);
  if (problem->name) {
    strcpy(str, problem->name);
  } else {
    strcpy(str, "foo_");
  }
  const char* separators = "/";
  strToken = strtok(str, separators);
  for (int i = 0; i < 5; i++) {
    if (strToken != NULL) strToken = strtok(NULL, separators);
  }

  strToken = strtok(strToken, ".");
  // for(int i=0; i<strlen(strToken); i++)
  // {
  //   if(strToken[i] == '-') strToken[i] = '_';
  // }

  char matlab_name[100];
  snprintf(matlab_name, sizeof(matlab_name), "iterates_Spheres_no_s.m");

  /* writing data in a Matlab file */
  if (options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_ITERATES_MATLAB_FILE]) {
    iterates = fopen(matlab_name, "w");
    print_data_prob_matlab_file(M, f, H, w, d, n, m, problem->mu, iterates);
  }

  /* check the full criterion */
  // double norm_q = NV_nrm2(m, problem->q);
  // double norm_b = NV_nrm2(nd, problem->b);

  // double tmp_barr_param = 0.;
  // double max_uor_2mu = 0.;       //, tmp_uor_2mu = 0.;
  double scale_sub_diff = 0.91;  // 1.05;
  // double max_val_old = 0, scale_sigma = 0, old_sigma = 0;

  //  ComputeErrorGlobalPtr computeError = NULL;
  // computeError = (ComputeErrorGlobalPtr)&gfc3d_compute_error;

  gfc3d_ipm_snm_compute_starting_point(m, nd, d, n, M, H, f, strToken, reaction, velocity,
                                       globalVelocity, s, data);

  // Reset params
  iteration = 0;
  hasNotConverged = 1;
  pinfeas = dinfeas = complem = udotr = projerr = diff_fixp = totalresidual = 1e300;
  alpha_primal = alpha_dual = 1.;
  barr_param = 1.;
  sigma = 0.1;

  /* ---- Pack all workspace into a single struct for the per-LS-form step functions ---- */
  gfc3d_IPM_SNM_workspace ws = {0};
  ws.m = m;
  ws.nd = nd;
  ws.d = d;
  ws.n = n;
  ws.mp2nd = mp2nd;
  ws.type = type;
  ws.tol = tol;

  /* stopping test on the original problem (gfc3d_compute_error): the test of the IPM (absolute
     residuals of its scaled, symmetrized problem) is then a necessary condition only */
  SolverOptions* error_options = gfc3d_ipm_error_options_new(options);
  const double norm_q = NV_nrm2(m, problem->q);
  const double norm_b = NV_nrm2(nd, problem->b);
  double* error_r = NV_alloc(2 * nd);
  double* error_u = error_r + nd;
  double error = INFINITY;
  int checking = 0; /* the IPM test was met once but not the error of the original problem */
  double best_error = INFINITY;
  int since_best = 0;
  /* iterate of smallest error (IPM variables), returned if the error is not met */
  double* best_point = NV_alloc(2 * nd + m);
  ws.max_iter = max_iter;
  ws.sgmp1 = sgmp1;
  ws.sgmp2 = sgmp2;
  ws.sgmp3 = sgmp3;
  ws.gmmp1 = gmmp1;
  ws.gmmp2 = gmmp2;
  ws.gmm = gmm;
  ws.scale_sub_diff = scale_sub_diff;
  ws.problem = problem;
  ws.options = options;
  /* refactorization without KLU's pivot growth test when the solves are refined: their
     residuals are checked instead (gfc3d_ipm_snm_solve_checked) */
  ws.J_check_residual = options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT] ==
                        SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT_YES;
  ws.J_norm = -1.0;
  ws.data = data;
  ws.M = M;
  ws.H_tilde = H_tilde;
  ws.H = H;
  ws.minus_H = minus_H;
  ws.minus_Ht = minus_Ht;
  ws.Ht = Ht;
  ws.minus_M = minus_M;
  ws.eye_nd = eye_nd;
  ws.eye_n = eye_n;
  ws.minus_e = minus_e;
  ws.J = J;
  ws.J_dense = J_dense;
  ws.arrow_r = arrow_r;
  ws.arrow_u = arrow_u;
  ws.subdiff_u = subdiff_u;
  ws.Qp2 = Qp2;
  ws.w = w;
  ws.w_ori = w_ori;
  ws.f = f;
  ws.reaction = reaction;
  ws.velocity = velocity;
  ws.globalVelocity = globalVelocity;
  ws.s = s;
  ws.primalConstraint = primalConstraint;
  ws.dualConstraint = dualConstraint;
  ws.complemConstraint = complemConstraint;
  ws.fixpConstraint = fixpConstraint;
  ws.nub_vec = nub_vec;
  ws.diff_fixp_vec = diff_fixp_vec;
  ws.d_globalVelocity = d_globalVelocity;
  ws.d_velocity = d_velocity;
  ws.d_reaction = d_reaction;
  ws.d_s = d_s;
  ws.u_plus_du = u_plus_du;
  ws.r_plus_dr = r_plus_dr;
  ws.dudr_jprod = dudr_jprod;
  ws.p2 = p2;
  ws.Qp_u = Qp_u;
  ws.Qp_du = Qp_du;
  ws.Qpinv_dr = Qpinv_dr;
  ws.ududr = ududr;
  ws.Qp_ududr = Qp_ududr;
  ws.velocity_inv = velocity_inv;
  ws.rhs = rhs;
  ws.rhs_2 = rhs_2;
  ws.rhs_tmp = rhs_tmp;
  ws.rhs_row = NV_calloc(m + 2 * nd + n);
  ws.sol = sol;
  ws.arr_norm_theta = arr_norm_theta;
  ws.setR = setR;
  ws.internal_allocation = internal_allocation;
  ws.hasNotConverged = hasNotConverged;
  ws.iteration = iteration;
  ws.pinfeas = pinfeas;
  ws.dinfeas = dinfeas;
  ws.complem = complem;
  ws.udotr = udotr;
  ws.uor_mu = uor_mu;
  ws.projerr = projerr;
  ws.diff_fixp = diff_fixp;
  ws.totalresidual = totalresidual;
  ws.totalresidual_Jor = totalresidual_Jor;
  ws.barr_param = barr_param;
  ws.sigma = sigma;
  ws.alpha_primal = alpha_primal;
  ws.alpha_dual = alpha_dual;
  ws.LS_norm_p = LS_norm_p;
  ws.LS_norm_d = LS_norm_d;
  ws.LS_norm_c = LS_norm_c;
  ws.LS_norm_f = LS_norm_f;
  ws.J_nzmax = J_nzmax;
  ws.J_nz_captured = (long)J_nz_captured;
  ws.subdiff_u_nzmax = subdiff_u_nzmax;
  ws.H_nzmax = H_nzmax;
  ws.M_nzmax = M_nzmax;
  ws.iterates = iterates;
  ws.iterates_2 = iterates_2;
  ws.strToken = strToken;
  ws.str = str;
  ws.fws = fws;

  while (iteration < max_iter) {
    int jacobian_is_nan = 0;
    /* the steps build the Jacobian at iteration 0 and update it in place afterwards: they
     * must see the current iteration (with ws.iteration left at 0, the Jacobian and the
     * arrow matrices were rebuilt at each iteration and the previous ones leaked) */
    ws.iteration = iteration;
    switch (options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_LS_FORM]) {
      /*  Build the Jacobian matrix without reducing the linear system.
       *
       *
       *  In the case where the NT scaling is not used, the matrix to factorize is the
       following:
       *
       *         m        nd        nd      n
       *      |  M        0        -H^T     0 | m
       *      |                               |
       *  J = |  0      Arw(r)    Arw(u)    0 | nd
       *      |                               |
       *      | -H        I          0     -E | nd
       *      |                               |
       *      |  0  [0 -ub'/|ub|]    0      I | n
       *
       *
       * Case of a non-reduced system. Building the right-hand side related to the first system

         without NT scaling
         rhs = -
         [      M*v - H'*r - f      ]  m         dualConstraint
         [      u o r - 2 mu e      ]  nd        complemConstraint
         [     u - H*v - w - Es     ]  nd        primalConstraint
         [         s - |ub|         ]  n
      */
      case SICONOS_FRICTION_3D_IPM_IPARAM_LS_4X4_NOSCAL:
        gfc3d_ipm_snm_step_noscal(&ws);
        break;

        /*  Build the Jacobian matrix without reducing the linear system.
        *
        *  NT scaling is used, the matrix to factorize is the following:
        *
        *         m        nd        nd      s
        *      |  M        0        -H^T     0 | m
        *      |                               |
        *  J = |  0       Qp2         I      0 | nd
        *      |                               |
        *      | -H        I          0     -e | nd
        *      |                               |
        *      |  0  [0 -ub'/|ub|]    0      I | n
        *
        *
        * Case of a non-reduced system. Building the right-hand side related to the first
        system

          with NT scaling
          rhs = -
          [      M*v - H'*r - f      ]  m         dualConstraint
          [            r             ]  nd        complemConstraint    r - 2 mu u^-1
          [   u - H*v - w - phi(s)   ]  nd        primalConstraint
          [         s - |ub|         ]  n
       */
      case SICONOS_FRICTION_3D_IPM_IPARAM_LS_4X4_QP2:
        gfc3d_ipm_snm_step_qp2(&ws);
        break;

      default: {
        printf("ERROR\n");
      }
    }

    /* ---- sync main-loop locals from workspace ---- */
    jacobian_is_nan = ws.jacobian_is_nan;
    hasNotConverged = ws.hasNotConverged;
    J = ws.J;
    J_dense = ws.J_dense;
    arrow_r = ws.arrow_r;
    arrow_u = ws.arrow_u;
    subdiff_u = ws.subdiff_u;
    Qp2 = ws.Qp2;
    pinfeas = ws.pinfeas;
    dinfeas = ws.dinfeas;
    complem = ws.complem;
    udotr = ws.udotr;
    uor_mu = ws.uor_mu;
    projerr = ws.projerr;
    diff_fixp = ws.diff_fixp;
    totalresidual = ws.totalresidual;
    totalresidual_Jor = ws.totalresidual_Jor;
    barr_param = ws.barr_param;
    sigma = ws.sigma;
    alpha_primal = ws.alpha_primal;
    alpha_dual = ws.alpha_dual;
    gmm = ws.gmm;
    scale_sub_diff = ws.scale_sub_diff;
    LS_norm_p = ws.LS_norm_p;
    LS_norm_d = ws.LS_norm_d;
    LS_norm_c = ws.LS_norm_c;
    LS_norm_f = ws.LS_norm_f;
    J_nzmax = ws.J_nzmax;
    J_nz_captured = (size_t)ws.J_nz_captured;

    if (jacobian_is_nan) {
      hasNotConverged = 2;
      if (J) {
        J = NM_free(J);
      }
      break;
    }

    if (NV_isnan(globalVelocity, m) | NV_isnan(velocity, nd) | NV_isnan(reaction, nd) |
        NV_isnan(s, n)) {
      hasNotConverged = 2;
      break;
    }

    {
      /* error of the original problem at each iteration: the solver stops when it is <= tol,
         or when it stalls (GFC3D_IPM_STALL_ITERATIONS once the IPM test has been met,
         GFC3D_IPM_STALL_ITERATIONS_BEFORE_TEST before: an IPM that jams far from the solution
         would otherwise run to max_iter) */
      const int ipm_test_met = (hasNotConverged == 0);
      error =
          gfc3d_ipm_original_error(problem, NULL, data->P_mu->mat, reaction, globalVelocity,
                                   nd, tol, error_options, norm_q, norm_b, error_r, error_u);
      if (error <= tol) {
        hasNotConverged = 0;
        break;
      }
      if (ipm_test_met && !checking) {
        checking = 1; /* the IPM test is met for the first time: new stall window */
        since_best = 0;
      }
      if (error < GFC3D_IPM_STALL_DECREASE * best_error) {
        best_error = error;
        since_best = 0;
        if (best_point) {
          NV_copy(nd, reaction, best_point);
          NV_copy(nd, velocity, best_point + nd);
          NV_copy(m, globalVelocity, best_point + 2 * nd);
        }
      } else {
        since_best++;
      }
      if (since_best >= (checking ? GFC3D_IPM_STALL_ITERATIONS
                                  : GFC3D_IPM_STALL_ITERATIONS_BEFORE_TEST) ||
          (ipm_test_met && ws.tol <= GFC3D_IPM_MIN_INTERNAL_TOL)) {
        numerics_printf_verbose(1, "gfc3d_ipm_snm: error %.2e > tol %.2e, stalled", error,
                                tol);
        hasNotConverged = 1;
        break;
      }
      if (ipm_test_met) {
        /* no step was made: continue with a smaller tolerance for the IPM test */
        ws.tol = fmax(ws.tol * 0.1, GFC3D_IPM_MIN_INTERNAL_TOL);
        numerics_printf_verbose(1, "gfc3d_ipm_snm: error %.2e > tol %.2e, IPM tolerance %.1e",
                                error, tol, ws.tol);
        hasNotConverged = 1;
        ws.hasNotConverged = 1;
        if (J_dense) J_dense = NM_free(J_dense);
        ws.J_dense = J_dense;
        continue;
      }
    }

    if (hasNotConverged == 0 || hasNotConverged >= 2) break;

    numerics_printf_verbose(
        1,
        "| %3i%c| %.1e | %.1e | %.1e | %.1e | %.1e | %.1e | %.1e | %.1e || %.1e | %.1e | %.1e "
        "| %.1e | %.1e | %.1e | %.1e | %.1e | %.1e |",
        iteration, fws, pinfeas, dinfeas, diff_fixp, udotr, complem, projerr, barr_param,
        sigma, alpha_primal, fabs(d_globalVelocity[NV_iamax(m, d_globalVelocity)]),
        fabs(d_velocity[NV_iamax(nd, d_velocity)]), fabs(d_reaction[NV_iamax(nd, d_reaction)]),
        fabs(d_s[NV_iamax(n, d_s)]), LS_norm_p, LS_norm_d, LS_norm_c, LS_norm_f);

    classify_BNRT(velocity, reaction, nd, n, &nB, &nN, &nR, &nT);
    // printf("B/N/R/T = %d %d %d %d\n", nB, nN, nR, nT);

    if (J_dense) {
      J_dense = NM_free(J_dense);
    }

    iteration++;

  }  // while loop
  free(ws.J_pattern); /* pattern of the factorized J (gfc3d_ipm_snm_factorize_J) */
  ws.J_pattern = NULL;
  free(ws.J_map);
  ws.J_map = NULL;
  free(ws.rhs_row);
  ws.rhs_row = NULL;
  /* projection error returned in options->solverData: with the log off it is not computed
     in the iterations (one solve with M each), but once here for the last iterate */
  if (verbose < 1 && !(NV_isnan(reaction, nd)))
    projerr = projectionError_based_reaction_norm_infinity_conic(H, M, f, w, reaction, n,
                                                                 NOT_ON_DUAL_CONE, data);

  /* Checking strict complementarity */
  classify_BNRT(velocity, reaction, nd, n, &nB, &nN, &nR, &nT);
  if (nT > 0)
    numerics_printf_verbose(
        1, "Ratio of Strict complementarity solutions: %4d / %4d = %4.2f \t %4i %4i %4i",
        n - nT, n, (double)(n - nT) / (double)n, nB, nN, nR);
  else
    numerics_printf_verbose(1, "Strict complementarity satisfied: %4i %4i %4i", nB, nN, nR);

  // Store solution into file
  int save_sol_point = 0;
  if (save_sol_point) {
    sol_file = fopen("sol_data.res", "w");
    // store v
    for (int i = 0; i < m; i++) {
      fprintf(sol_file, "%8.20e ", globalVelocity[i]);
    }
    fprintf(sol_file, "\n");

    // store u
    for (int i = 0; i < nd; i++) {
      fprintf(sol_file, "%8.20e ", velocity[i]);
    }
    fprintf(sol_file, "\n");

    // store r
    for (int i = 0; i < nd; i++) {
      fprintf(sol_file, "%8.20e ", reaction[i]);
    }
    fprintf(sol_file, "\n");

    // store s
    for (int i = 0; i < n; i++) {
      fprintf(sol_file, "%8.20e ", s[i]);
    }
    fprintf(sol_file, "\n");

    fclose(sol_file);
  }

  /* ----- cleanup: restore scaling and free memory ------ */
  gfc3d_IPM_SNM_cleanup_data cd = {0};
  cd.problem = problem;
  cd.options = options;
  cd.data = data;
  cd.internal_allocation = internal_allocation;
  if (hasNotConverged != 0 && best_point && isfinite(best_error)) {
    /* not converged: return the iterate of smallest error of the original problem */
    NV_copy(nd, best_point, reaction);
    NV_copy(nd, best_point + nd, velocity);
    NV_copy(m, best_point + 2 * nd, globalVelocity);
    error = best_error;
  }
  free(best_point);
  if (hasNotConverged != 0 || !isfinite(error))
    error = gfc3d_ipm_original_error(problem, NULL, data->P_mu->mat, reaction, globalVelocity,
                                     nd, tol, error_options, norm_q, norm_b, error_r, error_u);
  free(error_r);
  gfc3d_ipm_error_options_free(error_options, options);
  cd.hasNotConverged = hasNotConverged;
  cd.iteration = iteration;
  cd.error = error;
  cd.globalVelocity = globalVelocity;
  cd.nd = nd;
  cd.n = n;
  cd.velocity = velocity;
  cd.reaction = reaction;
  cd.totalresidual = totalresidual;
  cd.projerr = projerr;
  cd.M = M;
  cd.H_tilde = H_tilde;
  cd.H = H;
  cd.minus_H = minus_H;
  cd.minus_Ht = minus_Ht;
  cd.Ht = Ht;
  cd.minus_M = minus_M;
  cd.eye_nd = eye_nd;
  cd.eye_n = eye_n;
  cd.subdiff_u = subdiff_u;
  cd.minus_e = minus_e;
  cd.arrow_r = arrow_r;
  cd.arrow_u = arrow_u;
  cd.J = J;
  cd.J_dense = J_dense;
  cd.w_ori = w_ori;
  cd.diff_fixp_vec = diff_fixp_vec;
  cd.fixpConstraint = fixpConstraint;
  cd.arr_norm_theta = arr_norm_theta;
  cd.d_globalVelocity = d_globalVelocity;
  cd.d_velocity = d_velocity;
  cd.d_reaction = d_reaction;
  cd.d_s = d_s;
  cd.s = s;
  cd.velocity_inv = velocity_inv;
  cd.rhs_2 = rhs_2;
  cd.rhs_tmp = rhs_tmp;
  cd.sol = sol;
  cd.nub_vec = nub_vec;
  cd.setR = setR;
  cd.str = str;
  cd.blk_num_name = blk_num_name;
  iterates = NULL;
  iterates_2 = NULL;
  cd.iterates = iterates;
  cd.iterates_2 = iterates_2;

  gfc3d_ipm_snm_cleanup(&cd, info);
  /* NSN polishing when the error is above tol (the problem holds the user's data again) */
  gfc3d_ipm_polish(problem, reaction, velocity, globalVelocity, info, options);
}

void gfc3d_IPM_SNM_set_default(SolverOptions* options) {
  options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_GET_PROBLEM_INFO] =
      SICONOS_FRICTION_3D_IPM_GET_PROBLEM_INFO_NO;

  options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_LS_FORM] =
      SICONOS_FRICTION_3D_IPM_IPARAM_LS_4X4_NOSCAL;
  // options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_LS_FORM] =
  // SICONOS_FRICTION_3D_IPM_IPARAM_LS_4X4_QP2;

  options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_ITERATES_MATLAB_FILE] = 0;

  options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT] =
      SICONOS_FRICTION_3D_IPM_IPARAM_REFINEMENT_YES;
  options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_NEWTON_FACTORIZATION] =
      SICONOS_FRICTION_3D_IPM_NEWTON_FACTORIZATION_AUTO;

  options->iparam[SICONOS_IPARAM_MAX_ITER] = 500;
  options->dparam[SICONOS_DPARAM_TOL] = 1e-14;
  options->dparam[SICONOS_FRICTION_3D_IPM_SIGMA_PARAMETER_1] = 1e-10;
  options->dparam[SICONOS_FRICTION_3D_IPM_SIGMA_PARAMETER_2] = 3.;
  options->dparam[SICONOS_FRICTION_3D_IPM_SIGMA_PARAMETER_3] = 1.;
  options->dparam[SICONOS_FRICTION_3D_IPM_GAMMA_PARAMETER_1] = 0.9;
  options->dparam[SICONOS_FRICTION_3D_IPM_GAMMA_PARAMETER_2] = 0.09;  // 0.095
  gfc3d_ipm_polish_set_default(options);
}

static int gfc3d_ipm_snm_init_wrap(void* problem, SolverOptions* options) {
  /* set_default is now called by the registry before init_wrap */
  (void)problem;
  (void)options;
  return NUMERICS_OK;
}

static int gfc3d_ipm_snm_solve_wrap(void* problem, double* reaction, double* velocity,
                                    double* globalVelocity, SolverOptions* options) {
  int info = NUMERICS_OK;
  gfc3d_IPM_SNM((GlobalFrictionContactProblem*)problem, reaction, velocity, globalVelocity,
                &info, options);
  return info;
}

static void gfc3d_ipm_snm_free_wrap(void* problem, SolverOptions* options) {
  /* Cleanup if needed */
  (void)problem;
  (void)options;
}
REGISTER_SOLVER_3VAR(
    SICONOS_GLOBAL_FRICTION_3D_IPM_SNM, "GFC3D_IPM_SNM",
    "Interior Point Method with Smoothing and Newton for Global 3D Friction Contact",
    gfc3d_ipm_snm_init_wrap, gfc3d_ipm_snm_solve_wrap, gfc3d_ipm_snm_free_wrap, NULL,
    gfc3d_IPM_SNM_set_default, /* set_default */
    500,                       /* default_max_iter - from set_default */
    1e-10,                     /* default_tol - from set_default */
    0 /* is_local_solver */);

/* GFC3D_IPM_SNM_PROX: GFC3D_IPM_SNM, then the proximal point method (FC3D_PROX, Newton
   inside) on the reduced problem from the IPM end point (gfc3d_driver). The proximal stage
   replaces the NSN polishing of GFC3D_IPM_SNM, which is off: internalSolvers[0] holds the
   FC3D_PROX options, at the tolerance of the IPM. */
static void gfc3d_IPM_SNM_PROX_set_default(SolverOptions* options) {
  gfc3d_IPM_SNM_set_default(options);
  options->iparam[SICONOS_FRICTION_3D_IPM_IPARAM_POLISH] = SICONOS_FRICTION_3D_IPM_POLISH_NO;
  solver_options_delete(options->internalSolvers[0]);
  options->internalSolvers[0] = solver_options_create(SICONOS_FRICTION_3D_PROX);
  if (options->internalSolvers[0])
    options->internalSolvers[0]->dparam[SICONOS_DPARAM_TOL] =
        options->dparam[SICONOS_DPARAM_TOL];
}
/* no solve function: gfc3d_driver runs the two stages */
REGISTER_SOLVER_3VAR(
    SICONOS_GLOBAL_FRICTION_3D_IPM_SNM_PROX, "GFC3D_IPM_SNM_PROX",
    "GFC3D_IPM_SNM followed by the proximal point method on the reduced problem", NULL, NULL,
    NULL, NULL,                     /* error function */
    gfc3d_IPM_SNM_PROX_set_default, /* set_default */
    500,                            /* default_max_iter */
    1e-10,                          /* default_tol */
    0 /* is_local_solver */);
