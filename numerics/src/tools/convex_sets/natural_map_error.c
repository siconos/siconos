// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "natural_map_error.h"

#include <float.h>   // for DBL_MIN
#include <math.h>    // for sqrt, fabs
#include <stddef.h>  // for NULL
#include <stdlib.h>  // for malloc, free
#include <string.h>  // for memcpy

#include "CSparseMatrix.h"      // for CSparseMatrix
#include "NumericsMatrix.h"     // for NM_extract_diag_block, NM_get_value
#include "NumericsVector.h"     // for NV_alloc, NV_memcpy...
#include "SolverOptions.h"      // for SolverOptions
#include "SparseBlockMatrix.h"  // for SparseBlockStructuredMatrix

static inline double safeguard(double s, double smin) { return (s > smin) ? s : smin; }

/* the norms are accumulated block by block: sums of squares for the Euclidean and
   weighted norms, sums for the cone norms */
static inline int norm_is_quadratic(int norm) {
  return norm == NATURAL_MAP_ERROR_NORM_EUCLIDEAN ||
         norm == NATURAL_MAP_ERROR_NORM_CONE_WEIGHTED;
}

/* contribution of one block x = (x_N, x_T) to the accumulated norm */
static inline double block_norm_term(int norm, const double* x, int dim, double mu,
                                     double alpha) {
  double t2 = 0.0;
  for (int k = 1; k < dim; k++) t2 += x[k] * x[k];
  switch (norm) {
    case NATURAL_MAP_ERROR_NORM_EUCLIDEAN:
      return x[0] * x[0] + t2;
    case NATURAL_MAP_ERROR_NORM_CONE:
      return fabs(x[0]) + sqrt(t2);
    case NATURAL_MAP_ERROR_NORM_CONE_MU:
      return fabs(x[0]) + mu * sqrt(t2);
    case NATURAL_MAP_ERROR_NORM_CONE_WEIGHTED:
      return x[0] * x[0] + ((alpha > 0.0) ? alpha : 0.0) * t2;
    default:
      return 0.0;
  }
}

static inline double finish_norm(int norm, double acc) {
  return norm_is_quadratic(norm) ? sqrt(acc) : acc;
}

static inline double reduce(int reduction, double nr, double nv, double smin) {
  switch (reduction) {
    case NATURAL_MAP_ERROR_REDUCTION_MEAN:
      return sqrt(safeguard(nr, smin) * safeguard(nv, smin));
    case NATURAL_MAP_ERROR_REDUCTION_MAX: {
      const double sr = safeguard(nr, smin), sv = safeguard(nv, smin);
      return (sr < sv) ? sr : sv;
    }
    case NATURAL_MAP_ERROR_REDUCTION_MIXED:
    default:
      return safeguard(nr + nv, smin);
  }
}

/* safeguard of the scales: delta * (max of the block scales), 1 for delta < 0 */
static inline double safeguard_value(const NaturalMapErrorScaling* s,
                                     const NaturalMapErrorSum* sum) {
  if (s->delta < 0.0) return 1.0;
  const double delta = (s->delta > 0.0) ? s->delta : NATURAL_MAP_ERROR_DEFAULT_DELTA;
  /* floor sqrt(DBL_MIN): the squared scales of the per-block error must not underflow */
  const double floor = sqrt(DBL_MIN);
  const double smin = delta * sum->smax;
  return (smin > floor) ? smin : floor;
}

/* coefficient of a block for the CONE_MU norm: mu for the cones, 1 otherwise */
static inline double cone_coefficient(const ConvexSet* K, int i) {
  return ((K->type == CONVEX_SET_SOC || K->type == CONVEX_SET_ROLLING_CONE) && K->p1)
             ? K->p1[i]
             : 1.0;
}

/* default scope of the errors: per vector for the users, per block in the tests
   (docs/devel/NATURAL_MAP_ERROR.md#default-scope) */
static int natural_map_error_default_scope_value = NATURAL_MAP_ERROR_SCOPE_PER_VECTOR;

void natural_map_error_set_default_scope(int scope) {
  natural_map_error_default_scope_value = (scope == NATURAL_MAP_ERROR_SCOPE_PER_BLOCK)
                                              ? NATURAL_MAP_ERROR_SCOPE_PER_BLOCK
                                              : NATURAL_MAP_ERROR_SCOPE_PER_VECTOR;
}

int natural_map_error_default_scope(void) { return natural_map_error_default_scope_value; }

NaturalMapErrorScaling natural_map_error_scaling(const SolverOptions* options,
                                                 NaturalMapErrorScaling defaults) {
  if (!options) {
    defaults.scope = natural_map_error_default_scope_value;
    return defaults;
  }
  NaturalMapErrorScaling s;
  s.norm = options->iparam[NATURAL_MAP_ERROR_IPARAM_NORM];
  s.scope = options->iparam[NATURAL_MAP_ERROR_IPARAM_SCOPE];
  s.reduction = options->iparam[NATURAL_MAP_ERROR_IPARAM_REDUCTION];
  s.alpha = options->dparam[NATURAL_MAP_ERROR_DPARAM_ALPHA];
  s.rho_mode = (options->iSize > NATURAL_MAP_ERROR_IPARAM_RHO)
                   ? options->iparam[NATURAL_MAP_ERROR_IPARAM_RHO]
                   : defaults.rho_mode;
  s.delta = (options->dSize > NATURAL_MAP_ERROR_DPARAM_SAFEGUARD)
                ? options->dparam[NATURAL_MAP_ERROR_DPARAM_SAFEGUARD]
                : defaults.delta;
  return s;
}

double natural_map_error_norm(int norm, const double* x, int m, int dim, const double* mu,
                              double alpha) {
  if (norm == NATURAL_MAP_ERROR_NORM_NO) return 1.0;
  if (m <= 0 || dim <= 0 || x == NULL) return 0.0;
  double acc = 0.0;
  for (int i = 0; i < m; i++)
    acc += block_norm_term(norm, x + i * dim, dim, mu ? mu[i] : 1.0, alpha);
  return finish_norm(norm, acc);
}

double natural_map_error_scale(int norm, int reduction, const double* x, const double* y,
                               int m, int dim, const double* mu, double alpha) {
  if (norm == NATURAL_MAP_ERROR_NORM_NO) return 1.0;
  return reduce(reduction, natural_map_error_norm(norm, x, m, dim, mu, alpha),
                natural_map_error_norm(norm, y, m, dim, mu, alpha), 1.0);
}

void natural_map_error_init(NaturalMapErrorSum* sum) {
  sum->F2 = 0.0;
  sum->nr = 0.0;
  sum->nv = 0.0;
  sum->nvref = 0.0;
  sum->smax = 0.0;
}

/* ||r - P_K(r - v)||^2 for a cone of R^3, inlined (hot path of fc3d, gfc3d, Drucker-Prager):
   same arithmetic as soc_projection_3d. */
static inline double soc3_natural_map_F2(const double* r, const double* v, double mu) {
  const double w0 = r[0] - v[0], w1 = r[1] - v[1], w2 = r[2] - v[2];
  const double t = sqrt(w1 * w1 + w2 * w2);
  double p0, p1, p2;
  if (mu * t <= -w0) {
    p0 = p1 = p2 = 0.0;
  } else if (t <= mu * w0) {
    p0 = w0;
    p1 = w1;
    p2 = w2;
  } else {
    p0 = (mu * t + w0) / (mu * mu + 1.0);
    p1 = mu * p0 * w1 / t;
    p2 = mu * p0 * w2 / t;
  }
  const double f0 = r[0] - p0, f1 = r[1] - p1, f2 = r[2] - p2;
  return f0 * f0 + f1 * f1 + f2 * f2;
}

/* Loop over the blocks; F2_BLOCK(i, ri, vi) gives ||F_i||^2. Written as a macro so that the
   SOC 3D loop is compiled with the inlined projection and the generic one with the call. */
#define NATURAL_MAP_ERROR_LOOP(F2_BLOCK, DIM)                                               \
  for (int i = 0; i < K->nblocks; i++) {                                                    \
    const double* ri = r + i * (DIM);                                                       \
    const double* vi = v + i * (DIM);                                                       \
    const double* vrefi = vref ? vref + i * (DIM) : NULL;                                   \
    if (rho) { /* v and vref in the units of r */                                           \
      for (int k = 0; k < (DIM); k++) vbuf[k] = rho[i] * vi[k];                             \
      vi = vbuf;                                                                            \
      if (vrefi) {                                                                          \
        for (int k = 0; k < (DIM); k++) vrefbuf[k] = rho[i] * vrefi[k];                     \
        vrefi = vrefbuf;                                                                    \
      }                                                                                     \
    }                                                                                       \
    double F2 = F2_BLOCK(i, ri, vi);                                                        \
    if (scaled) {                                                                           \
      const double mu = cone_coefficient(K, i);                                             \
      const double tr = block_norm_term(norm, ri, (DIM), mu, s->alpha);                     \
      const double tv = block_norm_term(norm, vi, (DIM), mu, s->alpha);                     \
      const double tvref = vrefi ? block_norm_term(norm, vrefi, (DIM), mu, s->alpha) : 0.0; \
      if (per_block) {                                                                      \
        const double nv = fmax(finish_norm(norm, tv), finish_norm(norm, tvref));            \
        const double sc = reduce(s->reduction, finish_norm(norm, tr), nv, smin);            \
        if (F2 > 0.0) F2 /= sc * sc;                                                        \
      } else {                                                                              \
        sum->nr += tr;                                                                      \
        sum->nv += tv;                                                                      \
        sum->nvref += tvref;                                                                \
      }                                                                                     \
    }                                                                                       \
    sum->F2 += F2;                                                                          \
  }

#define SOC3_F2(i, ri, vi) soc3_natural_map_F2(ri, vi, K->p1[i])
#define GENERIC_F2(i, ri, vi) convex_set_natural_map_block(K, i, ri, vi, NULL)

void natural_map_error_scale_add(const NaturalMapErrorScaling* s, const ConvexSet* K,
                                 const double* r, const double* v, const double* vref,
                                 const double* rho, NaturalMapErrorSum* sum) {
  if (s->norm == NATURAL_MAP_ERROR_NORM_NO || s->delta < 0.0) return; /* not needed */
  const int dim = K->dim;
  for (int i = 0; i < K->nblocks; i++) {
    const double mu = cone_coefficient(K, i);
    const double rh = rho ? rho[i] : 1.0;
    const double nr =
        finish_norm(s->norm, block_norm_term(s->norm, r + i * dim, dim, mu, s->alpha));
    double nv = finish_norm(s->norm, block_norm_term(s->norm, v + i * dim, dim, mu, s->alpha));
    if (vref)
      nv = fmax(nv, finish_norm(s->norm,
                                block_norm_term(s->norm, vref + i * dim, dim, mu, s->alpha)));
    const double si = nr + rh * nv;
    if (si > sum->smax) sum->smax = si;
  }
}

void natural_map_error_add(const NaturalMapErrorScaling* s, const ConvexSet* K,
                           const double* r, const double* v, const double* vref,
                           const double* rho, NaturalMapErrorSum* sum) {
  const int dim = K->dim;
  const int norm = s->norm;
  const int scaled = (norm != NATURAL_MAP_ERROR_NORM_NO);
  const int per_block = scaled && (s->scope == NATURAL_MAP_ERROR_SCOPE_PER_BLOCK);
  const double smin = safeguard_value(s, sum);
  /* buffers for rho v and rho vref (rho != NULL) */
  double vbuf_stack[2 * CONVEX_SET_STACK_DIM];
  const int heap = (rho && dim > CONVEX_SET_STACK_DIM);
  double* vbuf = heap ? NV_alloc(2 * (size_t)dim) : vbuf_stack;
  double* vrefbuf = vbuf + (heap ? dim : CONVEX_SET_STACK_DIM);

  if (K->type == CONVEX_SET_SOC && dim == 3) {
    /* literal dimension: the norm loops are unrolled */
    NATURAL_MAP_ERROR_LOOP(SOC3_F2, 3)
  } else {
    NATURAL_MAP_ERROR_LOOP(GENERIC_F2, dim)
  }
  if (heap) free(vbuf);
}

#undef SOC3_F2
#undef GENERIC_F2
#undef NATURAL_MAP_ERROR_LOOP

double natural_map_error_value(const NaturalMapErrorScaling* s,
                               const NaturalMapErrorSum* sum) {
  double e = sqrt(sum->F2);
  if (s->norm != NATURAL_MAP_ERROR_NORM_NO && s->scope == NATURAL_MAP_ERROR_SCOPE_PER_VECTOR)
    e /= reduce(s->reduction, finish_norm(s->norm, sum->nr),
                fmax(finish_norm(s->norm, sum->nv), finish_norm(s->norm, sum->nvref)),
                safeguard_value(s, sum));
  return e;
}

double natural_map_error_local_smin_of_sum(const NaturalMapErrorScaling* s,
                                           const NaturalMapErrorSum* sum) {
  if (s->norm == NATURAL_MAP_ERROR_NORM_NO) return 0.0;
  if (s->delta < 0.0) return 0.0; /* absolute error: no scale */
  /* delta max_j s_j in both scopes: the scale S of the vectors (per vector) made the local
     errors of the lightly loaded contacts tiny, and the hybrid local solver then accepted
     loose local solutions (KaplasTower 294 -> 583 sweeps; NATURAL_MAP_ERROR.md section 7) */
  return safeguard_value(s, sum);
}

double natural_map_error_with_local_smin(const NaturalMapErrorScaling* s, const ConvexSet* K,
                                         const double* r, const double* v, const double* vref,
                                         const double* rho, double* local_smin) {
  NaturalMapErrorSum sum;
  natural_map_error_init(&sum);
  natural_map_error_scale_add(s, K, r, v, vref, rho, &sum);
  natural_map_error_add(s, K, r, v, vref, rho, &sum);
  if (local_smin) *local_smin = natural_map_error_local_smin_of_sum(s, &sum);
  return natural_map_error_value(s, &sum);
}

double natural_map_error(const NaturalMapErrorScaling* s, const ConvexSet* K, const double* r,
                         const double* v, const double* vref, const double* rho) {
  return natural_map_error_with_local_smin(s, K, r, v, vref, rho, NULL);
}

void natural_map_error_affine_terms(int n, double* Mz, const double* q, double* w) {
  for (int k = 0; k < n; k++) {
    w[k] = Mz[k] + q[k];
    Mz[k] = fabs(Mz[k]) + fabs(q[k]);
  }
}

const double* natural_map_error_rho(NumericsMatrix* M, int nblocks, int dim, const int* index,
                                    int rho_mode, double* rho) {
  if (rho_mode == NATURAL_MAP_ERROR_RHO_ONE || nblocks <= 0) return NULL;
  if (M->storageType == NM_SPARSE && M->sparse_block &&
      (int)M->sparse_block->blocknumber0 == nblocks) {
    /* the diagonal blocks already extracted by the solver (NM_extract_diagonal_blocks, built
       once per solve by the NSGS solvers): read them if they are the blocks of the error */
    const SparseBlockStructuredMatrix* B = M->sparse_block;
    int aligned = 1;
    for (int i = 0; i < nblocks && aligned; i++) {
      const int start = index ? index[i] : i * dim;
      const int size = index ? index[i + 1] - index[i] : dim;
      const int s0 = (i == 0) ? 0 : (int)B->blocksize0[i - 1];
      aligned = (s0 == start && (int)B->blocksize0[i] - s0 == size);
    }
    if (aligned) {
      for (int i = 0; i < nblocks; i++) {
        const int size = (int)B->blocksize0[i] - ((i == 0) ? 0 : (int)B->blocksize0[i - 1]);
        const double* Bi = B->block[SBM_diagonal_block_index(M->sparse_block, i)];
        double n2 = 0.0;
        for (int k = 0; k < size * size; k++) n2 += Bi[k] * Bi[k];
        rho[i] = (n2 > 0.0) ? 1.0 / sqrt(n2) : 1.0;
      }
      goto global;
    }
  }
  if (M->storageType == NM_SPARSE) {
    /* one pass over the compressed columns: squared Frobenius norms of the diagonal blocks
       (O(nnz), instead of one block extraction per block) */
    CSparseMatrix* A = NM_csc(M);
    int* block_of_row = (int*)malloc((size_t)M->size0 * sizeof(int));
    if (A && block_of_row) {
      for (int i = 0; i < M->size0; i++) block_of_row[i] = -1;
      for (int b = 0; b < nblocks; b++) {
        const int start = index ? index[b] : b * dim;
        const int size = index ? index[b + 1] - index[b] : dim;
        for (int k = 0; k < size; k++) block_of_row[start + k] = b;
        rho[b] = 0.0;
      }
      for (CS_INT j = 0; j < A->n; j++) {
        const int bj = block_of_row[j];
        if (bj < 0) continue;
        for (CS_INT p = A->p[j]; p < A->p[j + 1]; p++)
          if (block_of_row[A->i[p]] == bj) rho[bj] += A->x[p] * A->x[p];
      }
      for (int b = 0; b < nblocks; b++) rho[b] = (rho[b] > 0.0) ? 1.0 / sqrt(rho[b]) : 1.0;
      free(block_of_row);
      goto global;
    }
    free(block_of_row);
  }
  /* the block rows of a sparse-block matrix must be the blocks */
  const int sbm = (M->storageType == NM_SPARSE_BLOCK);
  double buffer[CONVEX_SET_STACK_DIM * CONVEX_SET_STACK_DIM];
  for (int i = 0; i < nblocks; i++) {
    const int start = index ? index[i] : i * dim;
    const int size = index ? index[i + 1] - index[i] : dim;
    double n2 = 0.0;
    int extract = (size > 1 && size <= CONVEX_SET_STACK_DIM);
    if (extract && sbm) {
      /* aligned block row (cumulated sizes in blocksize0); the error may have more blocks
         than M has block rows (GenericMechanical): bound checked before reading blocksize0 */
      const SparseBlockStructuredMatrix* B = M->sparse_block;
      extract = (i < (int)B->blocknumber0);
      if (extract) {
        const int s0 = (i == 0) ? 0 : (int)B->blocksize0[i - 1];
        extract = (s0 == start && (int)B->blocksize0[i] - s0 == size);
      }
    }
    if (extract) {
      double* B = buffer;
      if (NM_extract_diag_block(M, i, start, size, &B) == 0)
        for (int k = 0; k < size * size; k++) n2 += B[k] * B[k];
      else
        extract = 0;
    }
    if (!extract) {
      for (int a = 0; a < size; a++)
        for (int b = 0; b < size; b++) {
          const double x = NM_get_value(M, start + a, start + b);
          n2 += x * x;
        }
    }
    rho[i] = (n2 > 0.0) ? 1.0 / sqrt(n2) : 1.0;
  }
global:
  if (rho_mode == NATURAL_MAP_ERROR_RHO_GLOBAL) {
    double rmin = rho[0];
    for (int i = 1; i < nblocks; i++) rmin = fmin(rmin, rho[i]);
    for (int i = 0; i < nblocks; i++) rho[i] = rmin;
  }
  return rho;
}

/* cache of rho in SolverOptions.errorData */
typedef struct {
  int depth;        /* nesting of the driver calls */
  const void* key1; /* matrix M */
  const void* key2; /* matrix H (global problems) or NULL */
  int nblocks;
  int rho_mode;
  double* rho;            /* NULL: empty */
  const void* ref_key[3]; /* keys of the reference vector (M, H, q for the global problems) */
  int ref_size;
  double* ref;       /* reference vector of the error (H^T M^{-1} q), NULL: empty */
  double local_smin; /* s_min of the local errors from the last global evaluation, 0: none */
} NaturalMapErrorCache;

void natural_map_error_cache_begin(SolverOptions* options) {
  if (!options) return;
  NaturalMapErrorCache* c = (NaturalMapErrorCache*)options->errorData;
  if (!c) {
    c = (NaturalMapErrorCache*)calloc(1, sizeof(NaturalMapErrorCache));
    if (!c) return;
    options->errorData = c;
  }
  c->depth++;
}

void natural_map_error_cache_free(SolverOptions* options) {
  if (!options || !options->errorData) return;
  NaturalMapErrorCache* c = (NaturalMapErrorCache*)options->errorData;
  free(c->rho);
  free(c->ref);
  free(c);
  options->errorData = NULL;
}

void natural_map_error_cache_end(SolverOptions* options) {
  if (!options || !options->errorData) return;
  NaturalMapErrorCache* c = (NaturalMapErrorCache*)options->errorData;
  if (--c->depth <= 0) natural_map_error_cache_free(options);
}

const double* natural_map_error_cache_lookup(const SolverOptions* options, const void* key1,
                                             const void* key2, int nblocks, int rho_mode) {
  if (!options || !options->errorData) return NULL;
  const NaturalMapErrorCache* c = (const NaturalMapErrorCache*)options->errorData;
  if (c->rho && c->key1 == key1 && c->key2 == key2 && c->nblocks == nblocks &&
      c->rho_mode == rho_mode)
    return c->rho;
  return NULL;
}

const double* natural_map_error_cache_store(SolverOptions* options, const void* key1,
                                            const void* key2, int nblocks, int rho_mode,
                                            const double* rho) {
  if (!options || !options->errorData || !rho || nblocks <= 0) return rho;
  NaturalMapErrorCache* c = (NaturalMapErrorCache*)options->errorData;
  if (c->nblocks != nblocks || !c->rho) {
    free(c->rho);
    c->rho = NV_alloc(nblocks);
    if (!c->rho) return rho;
  }
  NV_memcpy(c->rho, rho, nblocks);
  c->key1 = key1;
  c->key2 = key2;
  c->nblocks = nblocks;
  c->rho_mode = rho_mode;
  return c->rho;
}

const double* natural_map_error_cache_lookup_reference(const SolverOptions* options,
                                                       const void* key1, const void* key2,
                                                       const void* key3, int size) {
  if (!options || !options->errorData) return NULL;
  const NaturalMapErrorCache* c = (const NaturalMapErrorCache*)options->errorData;
  if (c->ref && c->ref_key[0] == key1 && c->ref_key[1] == key2 && c->ref_key[2] == key3 &&
      c->ref_size == size)
    return c->ref;
  return NULL;
}

const double* natural_map_error_cache_store_reference(SolverOptions* options, const void* key1,
                                                      const void* key2, const void* key3,
                                                      int size, const double* ref) {
  if (!options || !options->errorData || !ref || size <= 0) return ref;
  NaturalMapErrorCache* c = (NaturalMapErrorCache*)options->errorData;
  if (c->ref_size != size || !c->ref) {
    free(c->ref);
    c->ref = (double*)malloc((size_t)size * sizeof(double));
    if (!c->ref) {
      c->ref_size = 0;
      return ref;
    }
  }
  memcpy(c->ref, ref, (size_t)size * sizeof(double));
  c->ref_key[0] = key1;
  c->ref_key[1] = key2;
  c->ref_key[2] = key3;
  c->ref_size = size;
  return c->ref;
}

void natural_map_error_cache_copy(SolverOptions* to, const SolverOptions* from) {
  if (!to || !to->errorData || !from || !from->errorData || to == from) return;
  const NaturalMapErrorCache* c = (const NaturalMapErrorCache*)from->errorData;
  if (c->rho)
    natural_map_error_cache_store(to, c->key1, c->key2, c->nblocks, c->rho_mode, c->rho);
  if (c->ref)
    natural_map_error_cache_store_reference(to, c->ref_key[0], c->ref_key[1], c->ref_key[2],
                                            c->ref_size, c->ref);
}

const double* natural_map_error_rho_cached(SolverOptions* options, NumericsMatrix* M,
                                           int nblocks, int dim, const int* index,
                                           int rho_mode, double* work) {
  if (rho_mode == NATURAL_MAP_ERROR_RHO_ONE || nblocks <= 0) return NULL;
  const double* cached = natural_map_error_cache_lookup(options, M, NULL, nblocks, rho_mode);
  if (cached) return cached;
  const double* rho = natural_map_error_rho(M, nblocks, dim, index, rho_mode, work);
  return natural_map_error_cache_store(options, M, NULL, nblocks, rho_mode, rho);
}

double natural_map_error_local_terms(int n, const double* W, const double* q, const double* r,
                                     double* v, double* vref) {
  double nW = 0.0;
  for (int i = 0; i < n; i++) {
    double Wr = 0.0;
    for (int j = 0; j < n; j++) Wr += W[i + n * j] * r[j];
    v[i] = Wr + q[i];
    vref[i] = fabs(Wr) + fabs(q[i]);
  }
  for (int k = 0; k < n * n; k++) nW += W[k] * W[k];
  return (nW > 0.0) ? 1.0 / sqrt(nW) : 1.0;
}

int natural_map_error_local_residual_requested(const SolverOptions* o) {
  return o && o->iSize > NATURAL_MAP_ERROR_IPARAM_LOCAL_RESIDUAL &&
         o->iparam[NATURAL_MAP_ERROR_IPARAM_LOCAL_RESIDUAL];
}

void natural_map_error_request_local_residual(SolverOptions* o, int requested) {
  if (o && o->iSize > NATURAL_MAP_ERROR_IPARAM_LOCAL_RESIDUAL)
    o->iparam[NATURAL_MAP_ERROR_IPARAM_LOCAL_RESIDUAL] = requested ? 1 : 0;
}

void natural_map_error_cache_set_local_smin(SolverOptions* options, double local_smin) {
  if (!options || !options->errorData) return;
  ((NaturalMapErrorCache*)options->errorData)->local_smin = local_smin;
}

double natural_map_error_cache_local_smin(const SolverOptions* options) {
  if (!options || !options->errorData) return 0.0;
  return ((const NaturalMapErrorCache*)options->errorData)->local_smin;
}

void natural_map_error_pass_local_smin(const SolverOptions* options,
                                       SolverOptions* local_options) {
  if (local_options && local_options->dSize > NATURAL_MAP_ERROR_DPARAM_LOCAL_SMIN)
    local_options->dparam[NATURAL_MAP_ERROR_DPARAM_LOCAL_SMIN] =
        natural_map_error_cache_local_smin(options);
}

double natural_map_error_local_smin(const SolverOptions* o) {
  return (o && o->dSize > NATURAL_MAP_ERROR_DPARAM_LOCAL_SMIN)
             ? o->dparam[NATURAL_MAP_ERROR_DPARAM_LOCAL_SMIN]
             : 0.0;
}

double natural_map_error_block(const NaturalMapErrorScaling* s, const ConvexSet* K,
                               const double* r, const double* v, const double* vref,
                               double rho, double smin) {
  const int dim = K->dim;
  double buffer[2 * CONVEX_SET_STACK_DIM];
  const int heap = (dim > CONVEX_SET_STACK_DIM);
  double* rv = heap ? NV_alloc(2 * (size_t)dim) : buffer;
  double* rvref = rv + dim;
  for (int k = 0; k < dim; k++) {
    rv[k] = rho * v[k];
    rvref[k] = vref ? rho * vref[k] : 0.0;
  }
  const double F2 = convex_set_natural_map_block(K, 0, r, rv, NULL);
  double e = sqrt(F2);
  if (s->norm != NATURAL_MAP_ERROR_NORM_NO && F2 > 0.0) {
    const double mu = cone_coefficient(K, 0);
    const double nr = finish_norm(s->norm, block_norm_term(s->norm, r, dim, mu, s->alpha));
    double nv = finish_norm(s->norm, block_norm_term(s->norm, rv, dim, mu, s->alpha));
    if (vref)
      nv = fmax(nv, finish_norm(s->norm, block_norm_term(s->norm, rvref, dim, mu, s->alpha)));
    const double floor = sqrt(DBL_MIN);
    e /= reduce(s->reduction, nr, nv, (smin > floor) ? smin : floor);
  }
  if (heap) free(rv);
  return e;
}

double natural_map_error_newton_residual(int n, const double* F, const double* r,
                                         const double* v, const double* q, const double* rho,
                                         int rho_per_component, double shift, double smin) {
  double nF2 = 0.0, nr2 = 0.0, nv2 = 0.0, nvref2 = 0.0;
  for (int i = 0; i < n; i++) {
    double rh = rho_per_component ? rho[i] : rho[0];
    double vs = rh * (v[i] + (i == 0 ? shift : 0.0));
    double vref = rh * (fabs(v[i] - q[i]) + fabs(q[i]));
    nF2 += F[i] * F[i];
    nr2 += r[i] * r[i];
    nv2 += vs * vs;
    nvref2 += vref * vref;
  }
  double scale = sqrt(nr2) + sqrt(fmax(nv2, nvref2));
  if (smin <= 0.0) smin = sqrt(DBL_MIN);
  return sqrt(nF2) / fmax(scale, smin);
}
