/* Siconos is a program dedicated to modeling, simulation and control
 * of non smooth dynamical systems.
 *
 * SPDX-FileCopyrightText: 2013 Claude Lemarechal, 2013 Eliane Panier,  2013 J. Charles Gilbert
 * SPDX-License-Identifier: Apache-2.0
 *
 * C translation (2026-12) of qnb.f (n2qn1, version 2.1.a, May 2004: bound-constrained
 * quasi-Newton minimization, reverse communication), same authors and license as qnb.f
 * (see externals/optim_misc/copyright). The translation keeps the structure of the Fortran
 * code (labels, saved variables, 1-based indexing through decremented pointers) so that
 * it gives the same iterates; it is not reentrant (static state, as the SAVE statements of
 * qnb.f). fcube, nqhess, f1qhes and f2qhes of qnb.f, not used by n2qn1, are not
 * translated.
 *
 * n2qn1() at the end of the file is the C interface of Siconos (formerly the Fortran
 * binding n2qn12c of siconos_fortran2c_optim.f90): imp = 3, io = 16 (output in fort.16),
 * reverse communication, at most iter = 500 iterations and nsim = 1500 simulations per
 * minimization. (In the Fortran binding, iter and nsim were saved variables that n2qn1
 * overwrites with the numbers of iterations and simulations done: a minimization was limited
 * by the counts of the previous one. They are reset at each new minimization here.)
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#define DMIN(a, b) ((a) < (b) ? (a) : (b))
#define DMAX(a, b) ((a) > (b) ? (a) : (b))

/* Fortran output units: 6 = stdout, 0 = stderr, other units in the file fort.<unit>
 * (opened at the first write, as gfortran does). */
static FILE* n2qn1_units[100];
static FILE* n2qn1_unit(int io) {
  if (io == 6) return stdout;
  if (io == 0) return stderr;
  if (io < 0 || io >= 100) return stdout;
  if (!n2qn1_units[io]) {
    char name[32];
    snprintf(name, sizeof(name), "fort.%d", io);
    n2qn1_units[io] = fopen(name, "w");
    if (!n2qn1_units[io]) return stdout;
  }
  return n2qn1_units[io];
}
static void n2qn1_flush(int io) {
  if (io == 6)
    fflush(stdout);
  else if (io >= 0 && io < 100 && n2qn1_units[io])
    fflush(n2qn1_units[io]);
}

/* Fortran Dw.d edit descriptor without scale factor: 0.ddddddd(d digits)E+xx, right
 * justified in w characters (used once, format 1022 of n2qn1a, D15.7). */
static const char* n2qn1_fmt_d(char* buf, size_t size, int w, int d, double v) {
  char e[64], digits[32];
  int k, j, p = 0;
  if (v == 0.0) {
    snprintf(e, sizeof(e), "0.%0*dE+00", d, 0);
  } else {
    snprintf(e, sizeof(e), "%.*E", d - 1, fabs(v)); /* m.mmmmmmE+kk */
    for (j = 0; e[j] && e[j] != 'E'; j++)
      if (e[j] != '.') digits[p++] = e[j];
    digits[p] = 0;
    k = atoi(&e[j + 1]) + 1;
    snprintf(e, sizeof(e), "%s0.%sE%c%02d", v < 0 ? "-" : "", digits, k < 0 ? '-' : '+',
             k < 0 ? -k : k);
  }
  snprintf(buf, size, "%*s", w, e);
  return buf;
}

static double n2qn1_sqrt_int(int n) { return sqrt((double)(float)n); }

/* ---------------------------------------------------------------------------------- */
/* linear algebra on the packed factors (fmc11*, fmani1, fmlag1, fajc1, fretc1)         */
/* ---------------------------------------------------------------------------------- */

static void fmani1(int mode, int n, double* d, double* w, int* indi) {
  int i;
  --d;
  --w;
  --indi;
  if (mode == -1) {
    for (i = 1; i <= n; i++) w[i] = d[indi[i]];
  } else {
    for (i = 1; i <= n; i++) w[indi[i]] = d[i];
  }
}

static void fmlag1(int n, int nr, double* a, double* z, double* w) {
  int i, j, nr1, nrr, nh1, nh, nj;
  double u;
  --a;
  --z;
  --w;
  if (nr == n) return;
  if (nr == 0) {
    for (i = 1; i <= n; i++) w[i] = 0.0;
    return;
  }
  nr1 = nr + 1;
  nrr = n - nr;
  nh1 = nr * nr1 / 2;
  nh = nh1 + 1;
  for (j = nr1; j <= n; j++) {
    u = 0.0;
    nj = nh;
    for (i = 1; i <= nr; i++) {
      u = u + a[nj] * z[i];
      nj = nj + nrr;
    }
    nh = nh + 1;
    w[j] = u;
  }
}

static double fuclid(int n, double* x, double* y) {
  int i;
  double ps = 0.0;
  --x;
  --y;
  for (i = 1; i <= n; i++) ps = ps + x[i] * y[i];
  return ps;
}

static void fmc11a(double* a, int n, double* z, double sig, double* w, int* ir, int mk,
                   double eps) {
  int i, j, ij = 0, ip, np, mm;
  double ti, v, tim, al, r, b, gm, y;
  --a;
  --z;
  --w;
  if (n <= 1) {
    a[1] = a[1] + sig * (z[1] * z[1]);
    *ir = 1;
    if (a[1] > 0.0) return;
    a[1] = 0.0;
    *ir = 0;
    return;
  }
  np = n + 1;
  if (sig > 0.0) goto L40;
  if (sig == 0.0 || *ir == 0) return;
  ti = 1.0 / sig;
  ij = 1;
  if (mk == 0) goto L10;
  for (i = 1; i <= n; i++) {
    if (a[ij] != 0.0) ti = ti + (w[i] * w[i]) / a[ij];
    ij = ij + np - i;
  }
  goto L20;
L10:
  for (i = 1; i <= n; i++) w[i] = z[i];
  for (i = 1; i <= n; i++) {
    ip = i + 1;
    v = w[i];
    if (a[ij] > 0.0) {
      ti = ti + (v * v) / a[ij];
      if (i != n) {
        for (j = ip; j <= n; j++) {
          ij = ij + 1;
          w[j] = w[j] - v * a[ij];
        }
      }
      ij = ij + 1;
    } else {
      w[i] = 0.0;
      ij = ij + np - i;
    }
  }
L20:
  if (*ir <= 0) goto L21;
  if (ti > 0.0) goto L22;
  if (mk - 1 <= 0)
    goto L40;
  else
    goto L23;
L21:
  ti = 0.0;
  *ir = -(*ir) - 1;
  goto L23;
L22:
  ti = eps / sig;
  if (eps == 0.0) *ir = *ir - 1;
L23:
  mm = 1;
  tim = ti;
  for (i = 1; i <= n; i++) {
    j = np - i;
    ij = ij - i;
    if (a[ij] != 0.0) tim = ti - (w[j] * w[j]) / a[ij];
    w[j] = ti;
    ti = tim;
  }
  goto L41;
L40:
  mm = 0;
  tim = 1.0 / sig;
L41:
  ij = 1;
  for (i = 1; i <= n; i++) {
    ip = i + 1;
    v = z[i];
    if (a[ij] > 0.0) goto L53;
    if (*ir > 0 || sig < 0.0 || v == 0.0) goto L52;
    *ir = 1 - *ir;
    a[ij] = (v * v) / tim;
    if (i == n) return;
    for (j = ip; j <= n; j++) {
      ij = ij + 1;
      a[ij] = z[j] / v;
    }
    return;
  L52:
    ti = tim;
    ij = ij + np - i;
    continue;
  L53:
    al = v / a[ij];
    if (mm <= 0)
      ti = tim + v * al;
    else
      ti = w[i];
    r = ti / tim;
    a[ij] = a[ij] * r;
    if (r == 0.0) goto L70;
    if (i == n) goto L70;
    b = al / ti;
    if (r > 4.0) {
      gm = tim / ti;
      for (j = ip; j <= n; j++) {
        ij = ij + 1;
        y = a[ij];
        a[ij] = b * z[j] + y * gm;
        z[j] = z[j] - v * y;
      }
    } else {
      for (j = ip; j <= n; j++) {
        ij = ij + 1;
        z[j] = z[j] - v * a[ij];
        a[ij] = a[ij] + b * z[j];
      }
    }
    tim = ti;
    ij = ij + 1;
  }
L70:
  if (*ir < 0) *ir = -(*ir);
}

static void fmc11b(double* a, int n, int* ir) {
  int i, ii, ni, ip, jk, ij, ik, np;
  double aa, v;
  --a;
  *ir = n;
  if (n > 1) goto L100;
  if (a[1] > 0.0) return;
  a[1] = 0.0;
  *ir = 0;
  return;
L100:
  np = n + 1;
  ii = 1;
  for (i = 2; i <= n; i++) {
    aa = a[ii];
    ni = ii + np - i;
    if (!(aa > 0.0)) {
      a[ii] = 0.0;
      *ir = *ir - 1;
      ii = ni + 1;
      continue;
    }
    ip = ii + 1;
    ii = ni + 1;
    jk = ii;
    for (ij = ip; ij <= ni; ij++) {
      v = a[ij] / aa;
      for (ik = ij; ik <= ni; ik++) {
        a[jk] = a[jk] - a[ik] * v;
        jk = jk + 1;
      }
      a[ij] = v;
    }
  }
  if (a[ii] > 0.0) return;
  a[ii] = 0.0;
  *ir = *ir - 1;
}

static void fmc11e(double* a, int n, double* z, double* w, int ir) {
  int i, j, ij = 0, i1, np, nip, ii, ip;
  double v;
  --a;
  --z;
  --w;
  if (ir < n) return;
  w[1] = z[1];
  if (n <= 1) {
    z[1] = z[1] / a[1];
    return;
  }
  for (i = 2; i <= n; i++) {
    ij = i;
    i1 = i - 1;
    v = z[i];
    for (j = 1; j <= i1; j++) {
      v = v - a[ij] * z[j];
      ij = ij + n - j;
    }
    w[i] = v;
    z[i] = v;
  }
  z[n] = z[n] / a[ij];
  np = n + 1;
  for (nip = 2; nip <= n; nip++) {
    i = np - nip;
    ii = ij - nip;
    v = z[i] / a[ii];
    ip = i + 1;
    ij = ii;
    for (j = ip; j <= n; j++) {
      ii = ii + 1;
      v = v - a[ii] * z[j];
    }
    z[i] = v;
  }
}

static void fmc11z(double* a, int n, int nr, double* z, double sig, double* w, int* ir, int mk,
                   double eps) {
  int i, j, nr1, nh;
  --a;
  --z;
  --w;
  if (nr == n) goto L45;
  nr1 = nr + 1;
  nh = nr * (nr1) / 2 + 1;
  if (nr != 0) {
    for (i = 1; i <= nr; i++) {
      for (j = nr1; j <= n; j++) {
        a[nh] = a[nh] + sig * z[i] * z[j];
        nh = nh + 1;
      }
    }
  }
  for (j = nr1; j <= n; j++) {
    for (i = j; i <= n; i++) {
      a[nh] = a[nh] + sig * z[i] * z[j];
      nh = nh + 1;
    }
  }
  if (nr == 0) return;
L45:
  fmc11a(&a[1], nr, &z[1], sig, &w[1], ir, mk, eps);
}

static void fajc1(int n, int nc, int* nr, double* h, double* w, int* indi) {
  int i, j, k, inc, nr1, nr2, nrr, nkk, ik, ij, ii, ko, kom1, nk, inc1, nh, nh1, nkkmj, nsaut,
      nj, nw, incm1;
  double v, a, b, di, di1, ai, c, h1, h2, u;
  --h;
  --w;
  --indi;
  inc = indi[nc];
  nr1 = *nr + 1;
  nr2 = *nr - 1;
  nrr = n - *nr;
  nkk = *nr - inc;
  for (i = 1; i <= *nr; i++) {
    ik = i;
    ij = inc;
    ii = 1;
    ko = ik < inc ? ik : inc;
    v = 0.0;
    if (ko != 1) {
      kom1 = ko - 1;
      for (k = 1; k <= kom1; k++) {
        nk = nr1 - k;
        v = v + h[ij] * h[ik] * h[ii];
        ij = ij + nk - 1;
        ii = ii + nk;
        ik = ik + nk - 1;
      }
    }
    a = 1;
    b = 1;
    if (ko != i) a = h[ik];
    if (ko != inc) b = h[ij];
    w[i] = v + a * b * h[ii];
  }
  if (inc == *nr) goto L315;
  inc1 = inc - 1;
  nh = inc1 * nr1 - inc1 * inc / 2 + 2;
  nh1 = nh + nkk;
  di = h[nh - 1];
  for (j = 1; j <= nkk; j++) {
    di1 = h[nh1];
    nh1 = nh1 + 1;
    a = h[nh];
    ai = a * di;
    c = (a * a) * di + di1;
    h[nh] = c;
    nh = nh + 1;
    if (j == nkk) goto L315;
    nkkmj = nkk - j;
    for (i = 1; i <= nkkmj; i++) {
      h1 = h[nh];
      h2 = h[nh1];
      u = ai * h1 + h2 * di1;
      h[nh] = u / c;
      h[nh1] = -h1 + a * h2;
      nh = nh + 1;
      nh1 = nh1 + 1;
    }
    nh = nh + 1;
    di = di * di1 / c;
  }
L315:
  nh = inc + 1;
  nsaut = 1;
  nj = *nr - 2;
  if (inc == 1) nj = nj + 1;
  if (*nr == 1) goto L440;
  for (i = 1; i <= nr2; i++) {
    for (j = 1; j <= nj; j++) {
      h[nh - nsaut] = h[nh];
      nh = nh + 1;
    }
    nsaut = nsaut + 1;
    nh = nh + 1;
    if (i == inc - 1) continue;
    nj = nj - 1;
    if (nj == 0) goto L440;
  }
L440:
  nh = ((*nr * nr2) / 2) + 1;
  nw = 1;
  nsaut = *nr;
  if (inc == 1) goto L470;
  incm1 = inc - 1;
  for (i = 1; i <= incm1; i++) {
    h[nh] = w[nw];
    nw = nw + 1;
    nsaut = nsaut - 1;
    if (n != *nr) {
      for (j = 1; j <= nrr; j++) h[nh + j] = h[nh + nsaut + j];
    }
    nh = nh + nrr + 1;
  }
L470:
  nw = nw + 1;
  if (*nr == n) goto L485;
  for (i = 1; i <= nrr; i++) w[*nr + i] = h[nh + nsaut + i - 1];
  nsaut = nsaut + nrr;
L485:
  if (inc == *nr) goto L510;
  for (i = 1; i <= nkk; i++) {
    nsaut = nsaut - 1;
    h[nh] = w[nw];
    nw = nw + 1;
    if (*nr != n) {
      for (j = 1; j <= nrr; j++) h[nh + j] = h[nh + nsaut + j];
    }
    nh = nh + nrr + 1;
  }
L510:
  h[nh] = w[inc];
  if (*nr != n) {
    for (i = 1; i <= nrr; i++) h[nh + i] = w[*nr + i];
  }
  for (i = 1; i <= n; i++) {
    ii = indi[i];
    if (ii <= inc || ii > *nr) continue;
    indi[i] = ii - 1;
  }
  indi[nc] = *nr;
  *nr = *nr - 1;
}

static void fretc1(int* mode, int n, int nc, int* nr, double* h, double* w, int* indi,
                   int indic2) {
  int i, j, inc, nr1, nr2, nii, incmr, nsaut, nh, nw, nl, nrm1, ij, i1, nr1p1, nh1, nmr1, ii;
  double v, wi, hij;
  --h;
  --w;
  --indi;
  inc = indi[nc];
  nr1 = *nr + 1;
  nr2 = *nr - 1;
  nii = n - inc;
  incmr = inc - nr1;
  nsaut = nii + 1;
  nh = inc * (n + 1) - inc * (inc + 1) / 2;
  nw = n;
  if (inc == n) goto L20;
  for (i = 1; i <= nii; i++) {
    w[nw] = h[nh];
    nw = nw - 1;
    nh = nh - 1;
  }
L20:
  w[nr1] = h[nh];
  nh = nh - 1;
  if (inc == nr1) goto L60;
  for (i = 1; i <= incmr; i++) {
    nl = nii + i - 1;
    if (nl != 0) {
      for (j = 1; j <= nl; j++) {
        h[nh + nsaut] = h[nh];
        nh = nh - 1;
      }
    }
    w[nw] = h[nh];
    nw = nw - 1;
    nh = nh - 1;
    nsaut = nsaut + 1;
  }
  for (j = 1; j <= incmr; j++) {
    h[nh + nsaut] = h[nh];
    nh = nh - 1;
  }
L60:
  nw = nw - 1;
  nsaut = 1;
  if (*nr == 0) goto L125;
  if (inc == n) goto L80;
  for (i = 1; i <= nii; i++) {
    h[nh + nsaut] = h[nh];
    nh = nh - 1;
  }
L80:
  if (*nr == 1) goto L110;
  for (i = 1; i <= nr2; i++) {
    w[nw] = h[nh];
    nw = nw - 1;
    nh = nh - 1;
    nsaut = nsaut + 1;
    if (n == nr1) continue;
    nrm1 = n - nr1;
    for (j = 1; j <= nrm1; j++) {
      h[nh + nsaut] = h[nh];
      nh = nh - 1;
    }
  }
L110:
  w[nw] = h[nh];
  nh = nh - 1;
  nsaut = nsaut + 1;
  if (inc == nr1) goto L125;
  incmr = inc - nr1;
  for (i = 1; i <= incmr; i++) {
    h[nh + nsaut] = h[nh];
    nh = nh - 1;
  }
L125:
  if (*nr != 0) goto L130;
  if (w[1] > 0.0) goto L220;
  *mode = -1;
  return;
L130:
  if (*nr == 1) goto L160;
  for (i = 2; i <= *nr; i++) {
    ij = i;
    i1 = i - 1;
    v = w[i];
    for (j = 1; j <= i1; j++) {
      v = v - h[ij] * w[j];
      ij = ij + *nr - j;
    }
    w[i] = v;
  }
L160:
  ij = 1;
  v = w[nr1];
  for (i = 1; i <= *nr; i++) {
    wi = w[i];
    hij = h[ij];
    v = v - (wi * wi) / hij;
    w[i] = wi / hij;
    ij = ij + nr1 - i;
  }
  if (v > 0.0) goto L180;
  *mode = -1;
  return;
L180:
  w[nr1] = v;
  if (indic2 != 1) goto L190;
  for (i = 1; i <= *nr; i++) w[i] = 0.0;
  if (n == nr1) goto L190;
  nr1p1 = nr1 + 1;
  for (i = nr1p1; i <= n; i++) w[i] = 0.0;
L190:
  nh = *nr * (*nr + 1) / 2;
  nw = nr1;
  nsaut = nw;
  h[nh + nsaut] = w[nw];
  nw = nw - 1;
  nsaut = nsaut - 1;
  if (*nr == 1) goto L220;
  for (i = 1; i <= nr2; i++) {
    h[nh + nsaut] = w[nw];
    nw = nw - 1;
    nsaut = nsaut - 1;
    for (j = 1; j <= i; j++) {
      h[nh + nsaut] = h[nh];
      nh = nh - 1;
    }
  }
L220:
  h[nr1] = w[1];
  if (n == nr1) goto L233;
  nh1 = *nr * (n + 1) - *nr * (*nr + 1) / 2 + 1;
  nw = nr1;
  nmr1 = n - nr1;
  for (i = 1; i <= nmr1; i++) h[nh1 + i] = w[nw + i];
L233:
  for (i = 1; i <= n; i++) {
    ii = indi[i];
    if (ii <= *nr || ii >= inc) continue;
    indi[i] = ii + 1;
  }
  *nr = *nr + 1;
  indi[nc] = *nr;
  *mode = 0;
}

static void n2qn1_init_diag(int n, int nr, double* h, double* diag) {
  int i, k, n1, nr1;
  --h;
  --diag;
  n1 = n + 1;
  nr1 = nr + 1;
  if (nr > 0) {
    k = 1;
    for (i = 1; i <= nr; i++) {
      h[k] = diag[i];
      k = k + nr1 - i;
    }
  }
  if (nr < n) {
    k = nr * nr1 / 2 + nr * (n - nr) + 1;
    for (i = nr1; i <= n; i++) {
      h[k] = diag[i];
      k = k + n1 - i;
    }
  }
}

static void n2qn1_mult_diagh(int n, int nr, double* h, double r) {
  int i, k, n1, nr1;
  --h;
  n1 = n + 1;
  nr1 = nr + 1;
  if (nr > 0) {
    k = 1;
    for (i = 1; i <= nr; i++) {
      h[k] = h[k] * r;
      k = k + nr1 - i;
    }
  }
  if (nr < n) {
    k = nr * nr1 / 2 + nr * (n - nr) + 1;
    for (i = nr1; i <= n; i++) {
      h[k] = h[k] * r;
      k = k + n1 - i;
    }
  }
}

/* choice of the bound to release (fcomp1 of qnb.f) */
static void fcomp1(int indic2, int* ibloc, int* indi, double* h, double* g, double* d,
                   double* w, double* w1, int n, int nr, int* ncs, double dga, double* delta,
                   double prop, double acc, double* dxmin) {
  int i, j, k, ibi, inc, inc1, inr, nh, nrr, nh1;
  double zm, gi, winc, dmu, am, dmu1, z;
  --ibloc;
  --indi;
  --h;
  --g;
  --d;
  --w;
  --w1;
  --dxmin;
  *ncs = 0;
  if (nr == n) return;
  zm = 0.0;
  if (indic2 == 1) goto L900;
  *delta = 0.0;
  nh = nr * (nr + 1) / 2;
  nrr = n - nr;
  fmlag1(n, nr, &h[1], &d[1], &w[1]);
  for (i = 1; i <= n; i++) {
    ibi = ibloc[i];
    if (ibi == 0) continue;
    gi = g[i];
    inc = indi[i];
    inc1 = inc - 1;
    inr = inc - nr;
    winc = w[inc];
    dmu = winc + gi;
    am = DMIN(fabs(gi), fabs(dmu));
    if (2.0 * fabs(winc) >= am) continue;
    if (ibi == -1 && dmu >= 0.0) continue;
    if (ibi == 1 && dmu <= 0.0) continue;
    dmu = fabs(dmu);
    if (dmu * dxmin[i] <= acc) continue;
    dmu1 = dmu * dmu;
    k = inr;
    nh1 = (inc1) * (n + 1) - (inc1)*inc / 2 + 1;
    z = h[nh1];
    if (nr != 0) {
      for (j = 1; j <= nr; j++) {
        w1[j] = h[nh + k];
        k = k + nrr;
      }
      fmc11e(&h[1], nr, &w1[1], &w1[1], nr);
      k = inr;
      for (j = 1; j <= nr; j++) {
        z = z - w1[j] * h[nh + k];
        k = k + nrr;
      }
    }
    dmu1 = dmu1 / z;
    if (dmu1 <= *delta) continue;
    *delta = dmu1;
    *ncs = i;
    zm = dmu;
  }
  if (*ncs == 0) return;
  if (*delta <= -prop * dga) *ncs = 0;
  return;
L900:
  for (i = 1; i <= n; i++) {
    ibi = ibloc[i];
    if (ibi == 0) continue;
    dmu = g[i];
    if (ibi == -1 && dmu >= 0.0) continue;
    if (ibi == 1 && dmu <= 0.0) continue;
    dmu = fabs(dmu) * dxmin[i];
    if (dmu <= zm) continue;
    zm = dmu;
    *ncs = i;
  }
  if (zm <= acc) *ncs = 0;
}

/* ---------------------------------------------------------------------------------- */
/* line search (nlis0 of qnb.f, with prosca = fuclid)                                   */
/* ---------------------------------------------------------------------------------- */

static void nlis0(int n, double* x, double* f, double fpn, double* t, double* tmin,
                  double tmax, double* d, double* g, double amd, double amf, int imp, int io,
                  int* logic, int* nap, int napmax, double* xn, int* mode, int reverse) {
  static int i, indic, indica, indicd, moda;
  static double tesf, tesd, tg, fg, fpg, td, ta, fa, fpa, d2, fp, ffn, fd, fpd, z, z1, test,
      fn;
  FILE* out;
  --x;
  --d;
  --g;
  --xn;
  if (reverse) indic = 4;
  if (*mode == 9) goto L9999;
  if (n > 0 && fpn < 0.0 && *t > 0.0 && tmax > 0.0 && amf > 0.0 && amd > amf && amd < 1.0)
    goto L5;
  *logic = 2;
  goto L999;
L5:
  fn = *f;
  for (i = 1; i <= n; i++) xn[i] = x[i];
  tesf = amf * fpn;
  tesd = amd * fpn;
  td = 0.0;
  tg = 0.0;
  fg = fn;
  fpg = fpn;
  ta = 0.0;
  fa = fn;
  fpa = fpn;
  d2 = fuclid(n, &d[1], &d[1]);
  if (*t < *tmin) {
    *t = *tmin;
    if (*t > tmax) {
      if (imp > 0)
        fprintf(n2qn1_unit(io), "\n     nlis0          tmin = %12.5E force a tmax = %12.5E\n",
                *tmin, tmax);
      *tmin = tmax;
    }
  }
L20:
  if (fn + *t * fpn < fn + 0.9 * *t * fpn) goto L30;
  *t = 2.0 * *t;
  goto L20;
L30:
  indica = 1;
  *logic = 0;
  if (*t > tmax) {
    *t = tmax;
    *logic = 1;
  }
  if (imp >= 4)
    fprintf(n2qn1_unit(io), "     nlis0       fpn=%10.3E d2=%9.2E  tmin=%9.2E tmax=%9.2E\n", fpn,
            d2, *tmin, tmax);
  for (i = 1; i <= n; i++) x[i] = xn[i] + *t * d[i];
L100:
  *nap = *nap + 1;
  if (*nap > napmax) {
    *logic = 4;
    fn = fg;
    for (i = 1; i <= n; i++) xn[i] = xn[i] + tg * d[i];
    goto L999;
  }
  moda = *mode;
  if (reverse) {
    *mode = 9;
    return;
  }
L9999:
  *mode = moda;
  if (indic == 0) {
    *logic = 5;
    if (imp >= 3) fprintf(n2qn1_unit(io), "\n >>> n2qn1: stop required by the simulator\n");
    fn = *f;
    for (i = 1; i <= n; i++) xn[i] = x[i];
    goto L999;
  }
  if (indic < 0) {
    td = *t;
    indicd = indic;
    *logic = 0;
    if (imp >= 4)
      fprintf(n2qn1_unit(io), "     nlis0%37s%10.3E indic=%3d\n", "", *t, indic);
    *t = tg + 0.1 * (td - tg);
    goto L905;
  }
  fp = fuclid(n, &d[1], &g[1]);
  ffn = *f - fn;
  if (ffn > *t * tesf) {
    td = *t;
    fd = *f;
    fpd = fp;
    indicd = indic;
    *logic = 0;
    if (imp >= 4)
      fprintf(n2qn1_unit(io), "     nlis0%37s%10.3E%11.3E%11.3E\n", "", *t, ffn, fp);
    goto L500;
  }
  if (imp >= 4) fprintf(n2qn1_unit(io), "     nlis0%14.3E%11.3E%11.3E\n", *t, ffn, fp);
  if (fp > tesd) {
    *logic = 0;
    goto L320;
  }
  if (*logic == 0) goto L350;
L320:
  fn = *f;
  for (i = 1; i <= n; i++) xn[i] = x[i];
  goto L999;
L350:
  tg = *t;
  fg = *f;
  fpg = fp;
  if (td != 0.0) goto L500;
  ta = *t;
  *t = 9.0 * tg;
  z = fpn + 3.0 * fp - 4.0 * ffn / tg;
  if (z > 0.0) *t = DMIN(*t, tg * DMAX(1.0, -fp / z));
  *t = tg + *t;
  if (*t < tmax) goto L900;
  *logic = 1;
  *t = tmax;
  goto L900;
L500:
  if (indica <= 0) {
    ta = *t;
    *t = 0.9 * tg + 0.1 * td;
    goto L900;
  }
  z = fp + fpa - 3.0 * (fa - *f) / (ta - *t);
  z1 = z * z - fp * fpa;
  if (z1 < 0.0) {
    ta = *t;
    *t = 0.5 * (td + tg);
    goto L900;
  }
  if (*t < ta) z1 = z - sqrt(z1);
  if (*t > ta) z1 = z + sqrt(z1);
  z = fp / (fp + z1);
  z = *t + z * (ta - *t);
  ta = *t;
  test = 0.1 * (td - tg);
  *t = DMAX(z, tg + test);
  *t = DMIN(*t, td - test);
L900:
  fa = *f;
  fpa = fp;
L905:
  indica = indic;
  if (td == 0.0) goto L950;
  if (td - tg < *tmin) goto L920;
  for (i = 1; i <= n; i++) {
    z = xn[i] + *t * d[i];
    if (z != xn[i] && z != x[i]) goto L950;
  }
L920:
  *logic = 6;
  if (indicd < 0) *logic = indicd;
  if (tg == 0.0) goto L940;
  fn = fg;
  for (i = 1; i <= n; i++) x[i] = xn[i] + tg * d[i];
L940:
  if (imp <= 0) goto L999;
  out = n2qn1_unit(io);
  fprintf(out, "\n     nlis0   fin sur tmin        pas            fonctions     derivees\n");
  fprintf(out, "     nlis0%14s%18.8E%18.8E%11.3E\n", "", tg, fg, fpg);
  if (*logic == 6) fprintf(out, "     nlis0%14s%18.8E%18.8E%11.3E\n", "", td, fd, fpd);
  if (*logic == 7) fprintf(out, "     nlis0%14s%18.8E      indic=%3d\n", "", td, indicd);
  goto L999;
L950:
  for (i = 1; i <= n; i++) x[i] = xn[i] + *t * d[i];
  goto L100;
L999:
  fn = *f;
  for (i = 1; i <= n; i++) xn[i] = x[i];
}

/* ---------------------------------------------------------------------------------- */
/* n2qn1a: the minimization algorithm                                                   */
/* ---------------------------------------------------------------------------------- */

static void n2qn1a(int n, double* x, double* f, double* g, double* dxmin, double* acc,
                   double* gpmopt, double* df1, int* mode, int* niter, int* nsim, int iprint,
                   int lp, double* h, double* d, double* w, double* w1, double* ga,
                   double* binf, double* bsup, int* indi, int* ibloc, int reverse, int* iz) {
  static const double zero = 0.0, one = 1.0, pi = 3.1415927;
  static int i, nfun, iecri, itr, np, indic2, logic, nr, nr1, k1, k2, nh, modbnd, k, nc, ncs,
      indic1, nrp1, nca, i1, isign, ii, ir, moda, indic;
  static int oltodo;
  static double alfa, beta, prop, df, r, c, dnr, acc1, gi, gdxmin, gpm1, gpm, opt, dga, delta,
      sc, fa, wii, wi, wiii, romax, di, bi, xi, rocand, gg, dd, ro, roa, romin, z, theta, ys,
      shs, ol;
  FILE* out;
  --x;
  --g;
  --dxmin;
  --h;
  --d;
  --w;
  --w1;
  --ga;
  --binf;
  --bsup;
  --indi;
  --ibloc;
  --iz;
  if (reverse) indic = 4;
  if (reverse && *mode == 8) goto L8888;
  if (reverse && *mode == 9) goto L9999;
  for (i = 1; i <= n; i++) ga[i] = g[i];
  alfa = 0.99;
  beta = 1.e-4;
  prop = one;
  nfun = 1;
  iecri = 0;
  itr = 0;
  np = n + 1;
  indic2 = 1;
  logic = 0;
  df = *df1;
  oltodo = 0;
  if (*mode == 1) oltodo = 1;
  if (*mode == 4) {
    nr = iz[1];
    goto L400;
  }
  nr = 0;
  if (*mode == 1) {
    for (i = 1; i <= n; i++) {
      if (x[i] >= bsup[i] - dxmin[i] && ga[i] < 0.) {
        ibloc[i] = 1;
      } else if (x[i] <= binf[i] + dxmin[i] && ga[i] > 0.) {
        ibloc[i] = -1;
      } else {
        nr = nr + 1;
        ibloc[i] = 0;
      }
    }
  } else {
    for (i = 1; i <= n; i++) {
      if (x[i] >= bsup[i] - dxmin[i]) {
        ibloc[i] = 1;
      } else if (x[i] <= binf[i] + dxmin[i]) {
        ibloc[i] = -1;
      } else {
        nr = nr + 1;
        ibloc[i] = 0;
      }
    }
  }
  nr1 = nr + 1;
  r = zero;
  c = zero;
  dnr = n2qn1_sqrt_int(nr);
  acc1 = *acc * dnr;
  for (i = 1; i <= n; i++) {
    if (ibloc[i] != 0) continue;
    gi = ga[i];
    gdxmin = gi * dxmin[i];
    r = r + gi * gi;
    c = c + gdxmin * gdxmin;
  }
  r = sqrt(r);
  c = sqrt(c);
  if (iprint >= 1) {
    gpm1 = c;
    gpm = c;
    if (nr != 0) {
      r = r / dnr;
      gpm1 = c / dnr;
      gpm = one;
    }
    if (gpm1 > zero) opt = *acc / gpm1;
    fprintf(n2qn1_unit(lp),
            "\n Conditions initiales:\n     |gradient projete| moyen:       %11.4E\n     "
            "|gradient_dxmin projete| moyen: %11.4E\n     optimalite relative demandee:   "
            "%11.4E\n\n",
            r, gpm1, opt);
  }
  if (c <= acc1) {
    fcomp1(indic2, &ibloc[1], &indi[1], &h[1], &ga[1], &d[1], &w[1], &w1[1], n, nr, &ncs, dga,
           &delta, prop, *acc, &dxmin[1]);
    if (ncs == 0) {
      itr = 1;
      *mode = 1;
      goto L900;
    }
    ibloc[ncs] = 0;
    nr = nr + 1;
  }
  /* computed goto (300, 310, 320), mode: out of range continues at 300 */
  if (*mode == 2) goto L310;
  if (*mode == 3) goto L320;
L300:
  c = zero;
  for (i = 1; i <= n; i++) {
    if (ibloc[i] == 0) {
      gdxmin = ga[i] * dxmin[i];
      c = c + gdxmin * gdxmin;
    }
  }
  c = 0.5 * c / *df1;
  for (i = 1; i <= n; i++) {
    sc = dxmin[i];
    w[i] = c / (sc * sc);
  }
  nh = n * (n + 1) / 2;
  for (i = 1; i <= nh; i++) h[i] = zero;
  k1 = 1;
  k2 = nr + 1;
  for (i = 1; i <= n; i++) {
    if (ibloc[i] == 0) {
      indi[i] = k1;
      k1 = k1 + 1;
    } else {
      indi[i] = k2;
      k2 = k2 + 1;
    }
  }
  modbnd = 1;
  fmani1(modbnd, n, &w[1], &d[1], &indi[1]);
  n2qn1_init_diag(n, nr, &h[1], &d[1]);
  goto L400;
L310:
  fmc11b(&h[1], n, &k);
  if (k < n) {
    if (iprint != 0)
      fprintf(n2qn1_unit(lp),
              " n2qn1: remplace le hessien initial (qui n'est pas defini positif)\n par une "
              "diagonale positive\n");
    goto L300;
  }
L312:
  nr = n;
  for (i = 1; i <= n; i++) indi[i] = i;
  for (i = 1; i <= n; i++) {
    if (ibloc[i] == 0) continue;
    nc = i;
    fajc1(n, nc, &nr, &h[1], &w[1], &indi[1]);
  }
  goto L400;
L320:
  k = 1;
  for (i = 1; i <= n; i++) {
    if (h[k] <= zero) {
      if (iprint != 0)
        fprintf(n2qn1_unit(lp),
                " n2qn1: remplace le hessien initial (qui n'est pas defini positif)\n par une "
                "diagonale positive\n");
      goto L300;
    }
    k = k + np - i;
  }
  goto L312;
L400:
  indic2 = 0;
  if (iprint > 0) {
    if (iprint < 3) {
      fprintf(n2qn1_unit(lp), "\n");
    } else if (iprint == 4) {
      out = n2qn1_unit(lp);
      fprintf(out, "     bornes (0: inactive, -1: binf active, +1: bsup active)\n");
      for (i = 1; i <= n; i++) {
        if ((i - 1) % 5 == 0) fprintf(out, "         | ");
        fprintf(out, "%5d: %2d |", i, ibloc[i]);
        if (i % 5 == 0 || i == n) fprintf(out, "\n");
      }
      fprintf(out, "\n");
    }
  }
  dnr = n2qn1_sqrt_int(nr);
  acc1 = *acc * dnr;
L500:
  itr = itr + 1;
  if (itr != 1) df = fa - *f;
  fa = *f;
  indic1 = 0;
  if (itr <= *niter) goto L502;
  *mode = 4;
  goto L900;
L502:
  n2qn1_flush(lp);
  if (iprint == 3) {
    out = n2qn1_unit(lp);
    if ((itr - 1) % 40 == 0)
      fprintf(out,
              "\n  iters  simuls  nactiv       f       |gp|_2/|gp0|_2\n  ^^^^^  ^^^^^^  ^^^^^^  "
              "^^^^^^^^^^^^  ^^^^^^^^^^^^\n");
    fprintf(out, " %6d  %6d  %6d  %12.5E  %12.5E\n", itr, nfun, n - nr, *f, gpm);
  } else if (iprint >= 4) {
    fprintf(n2qn1_unit(lp),
            " -------------------------------------------------------------------------------"
            "\n n2qn1:%4d iters%6d simuls   f=%15.7E\n\n",
            itr, nfun, *f);
  }
  iecri = iecri + 1;
L510:
  if (nr != 0) goto L511;
  indic2 = 1;
  goto L540;
L511:
  modbnd = 1;
  fmani1(modbnd, n, &ga[1], &w[1], &indi[1]);
  wii = zero;
  for (i = 1; i <= nr; i++) {
    wi = w[i];
    wiii = wi * dxmin[i];
    wii = wii + wiii * wiii;
    w[i] = -wi;
  }
  wii = sqrt(wii);
  gpm = wii;
  if (wii > acc1) goto L513;
  indic2 = 1;
  goto L540;
L513:
  fmc11e(&h[1], nr, &w[1], &w1[1], nr);
  if (nr < n) {
    nrp1 = nr + 1;
    for (i = nrp1; i <= n; i++) w[i] = zero;
  }
  modbnd = -1;
  fmani1(modbnd, n, &w[1], &d[1], &indi[1]);
  dga = zero;
  for (i = 1; i <= n; i++) dga = dga + ga[i] * d[i];
  if (dga < zero) goto L522;
  indic2 = 1;
  goto L540;
L522:
  if (indic1 == 1) goto L550;
L540:
  fcomp1(indic2, &ibloc[1], &indi[1], &h[1], &ga[1], &w[1], &d[1], &g[1], n, nr, &ncs, dga,
         &delta, prop, *acc, &dxmin[1]);
  if (ncs != 0) goto L543;
  if (indic2 != 1) goto L541;
  *mode = 1;
  goto L900;
L541:
  modbnd = -1;
  fmani1(modbnd, n, &w[1], &d[1], &indi[1]);
  goto L550;
L543:
  if (iprint >= 2) {
    char buf[64];
    fprintf(n2qn1_unit(lp), " n2qn1:%4d iters%6d simuls   f=%s   borne%4d  desactivee\n", itr,
            nfun, n2qn1_fmt_d(buf, sizeof(buf), 15, 7, *f), ncs);
  }
  indic1 = 1;
  logic = 6;
  ibloc[ncs] = 0;
  fretc1(&modbnd, n, ncs, &nr, &h[1], &w[1], &indi[1], indic2);
  indic2 = 0;
  dnr = n2qn1_sqrt_int(nr);
  acc1 = *acc * dnr;
  if (modbnd == 0) goto L511;
  *mode = 7;
  if (iprint != 0) fprintf(n2qn1_unit(lp), "\n >>> n2qn1: error in the update of L\n\n");
  goto L900;
L550:
  romax = 1.e50;
  nca = 0;
  for (i = 1; i <= n; i++) {
    di = d[i];
    if (di == zero) continue;
    if (di < zero) {
      bi = binf[i];
      xi = bi - x[i];
      if (!(-one >= di) && xi <= (di * 1.e20)) continue;
      rocand = xi / di;
      i1 = -1;
    } else {
      bi = bsup[i];
      xi = bi - x[i];
      if (!(di >= one) && xi > (di * 1.e20)) continue;
      rocand = xi / di;
      i1 = 1;
    }
    if (rocand < romax) {
      nca = i;
      romax = rocand;
      isign = i1;
    }
  }
  if ((nca > 0) && (fabs(romax * d[nca]) <= dxmin[nca])) {
    ibloc[nca] = isign;
    indic1 = 1;
    fajc1(n, nca, &nr, &h[1], &w[1], &indi[1]);
    dnr = n2qn1_sqrt_int(nr);
    acc1 = *acc * dnr;
    if (iprint >= 2) {
      if (isign < 0)
        fprintf(n2qn1_unit(lp), " n2qn1: binf%4d activated\n\n", nca);
      else
        fprintf(n2qn1_unit(lp), " n2qn1: bsup%4d activated\n\n", nca);
    }
    goto L510;
  }
  if (iprint >= 3) {
    if (nr > 0) gpm = wii / n2qn1_sqrt_int(nr);
    if (gpm1 > zero) gpm = gpm / gpm1;
    if (iprint >= 4) {
      fprintf(n2qn1_unit(lp), " n2qn1: optimalite relative: %11.4E\n", gpm);
      gg = zero;
      dd = zero;
      for (i = 1; i <= n; i++) {
        if (ibloc[i] == 0) {
          gg = gg + ga[i] * ga[i];
          dd = dd + d[i] * d[i];
        }
      }
      dd = dga / sqrt(gg) / sqrt(dd);
      dd = DMIN(-dd, 1.0);
      dd = acos(dd) * 180.0 / pi;
      fprintf(n2qn1_unit(lp), "\n n2qn1: angle(-gp,d) = %5.1f degrees\n", (double)(float)dd);
    }
  }
  if ((itr <= n && itr != 1) && *mode == 1) goto L571;
  ro = one;
  goto L573;
L571:
  if (logic == 1) goto L573;
  if (logic != 6) goto L572;
  ro = one;
  goto L573;
L572:
  ro = -2.0 * df / dga;
L573:
  roa = ro;
  ro = DMIN(ro, romax);
  romin = zero;
  for (i = 1; i <= n; i++) {
    z = d[i];
    romin = DMAX(romin, fabs(z / dxmin[i]));
  }
  romin = one / romin;
  if (iprint >= 4) fprintf(n2qn1_unit(lp), "\n n2qn1: linesearch\n");
L9999:
  nlis0(n, &x[1], f, dga, &ro, &romin, romax, &d[1], &g[1], alfa, beta, iprint, lp, &logic,
        &nfun, *nsim, &w[1], mode, reverse);
  if (*mode == 9) return;
  if (logic <= 1) goto L575;
  if (logic == 4) *mode = 5;
  if (logic == 5) *mode = 0;
  if (logic == 6) *mode = 6;
  if (logic == 7) *mode = indic;
  goto L900;
L575:
  theta = one;
  if (logic != 0) {
    if (iprint > 0) fprintf(n2qn1_unit(lp), "\n n2qn1: BFGS update skipped\n");
    for (i = 1; i <= n; i++) ga[i] = g[i];
    goto L500;
  }
  if (oltodo && nr > 0) {
    ys = zero;
    ii = 1;
    for (i = 1; i <= n; i++) {
      ys = ys + (g[i] - ga[i]) * d[i];
      ii = ii + np - i;
    }
    fmani1(1, n, &d[1], &w[1], &indi[1]);
    shs = zero;
    k = 1;
    for (i = 1; i <= nr; i++) {
      shs = shs + h[k] * w[i] * w[i];
      k = k + nr1 - i;
    }
    if (ys <= zero || shs <= zero) {
      *mode = 3;
      if (iprint > 0)
        fprintf(n2qn1_unit(lp),
                "\n >>> n2qn1: unsafe vectors y and s for BFGS update\n            y'*s = "
                "%12.5E\n            s'*H*s = %12.5E\n",
                ys * ro, shs * ro * ro);
      goto L900;
    }
    ol = ys / shs / ro;
    if (iprint >= 4)
      fprintf(n2qn1_unit(lp), "\n n2qn1: OL factor for matrix initialization %8.2E\n", ol);
    if (oltodo) n2qn1_mult_diagh(n, nr, &h[1], ol);
    oltodo = 0;
  }
  modbnd = 1;
  fmani1(modbnd, n, &d[1], &w[1], &indi[1]);
  ir = -nr;
  fmani1(modbnd, n, &ga[1], &d[1], &indi[1]);
  for (i = 1; i <= nr; i++) d[i] = -d[i];
  fmlag1(n, nr, &h[1], &w[1], &d[1]);
  dga = zero;
  for (i = 1; i <= nr; i++) dga = dga - w[i] * d[i];
  fmc11z(&h[1], n, nr, &d[1], one / dga, &w1[1], &ir, 1, zero);
  ir = -ir;
  for (i = 1; i <= n; i++) {
    gi = g[i];
    g[i] = theta * gi - ga[i];
    ga[i] = gi;
  }
  fmani1(modbnd, n, &g[1], &d[1], &indi[1]);
  dga = zero;
  for (i = 1; i <= nr; i++) dga = dga + w[i] * d[i];
  dga = dga * ro;
  ro = roa;
  fmc11z(&h[1], n, nr, &d[1], one / dga, &w1[1], &ir, 0, zero);
  if (ir < nr) {
    *mode = 3;
    if (iprint > 0)
      fprintf(n2qn1_unit(lp), "\n >>> n2qn1: the updated BFGS matrix is rank deficient\n\n");
    goto L900;
  }
  goto L500;
L900:
  if (*mode != 5 && *mode != 3 && *mode >= 0 && *mode <= 7) goto L910;
  moda = *mode;
  if (reverse) {
    *mode = 8;
    return;
  }
L8888:
  *mode = moda;
L910:
  iz[1] = nr;
  *acc = zero;
  *gpmopt = zero;
  for (i = 1; i <= n; i++) {
    if (ibloc[i] != 0) continue;
    gi = ga[i];
    gdxmin = ga[i] * dxmin[i];
    *acc = *acc + gi * gi;
    *gpmopt = *gpmopt + gdxmin * gdxmin;
  }
  if (dnr > zero) {
    *acc = sqrt(*acc) / dnr;
    *gpmopt = sqrt(*gpmopt) / dnr;
  }
  *niter = itr;
  *nsim = nfun;
  for (i = 1; i <= n; i++) ga[i] = g[i];
}

/* ---------------------------------------------------------------------------------- */
/* n2qn1: entry point (argument checks, work arrays)                                    */
/* ---------------------------------------------------------------------------------- */

static void n2qn1_full(int n, double* x, double* f, double* g, double* dxmin, double* df1,
                       double* epsabs, int imp, int io, int* mode, int* iter, int* nsim,
                       double* binf, double* bsup, int* iz, double* rz, int reverse) {
  static int i, nw, ni, nd, nww, nww1, nga, nindi, nibloc;
  static double s, gpmopt;
  static int plantage, modifx;
  FILE* out;
  --x;
  --g;
  --dxmin;
  --binf;
  --bsup;
  --iz;
  --rz;
  if (reverse && *mode > 7) goto L1111;
  if (imp > 0) {
    nw = n * (9 + n) / 2;
    ni = 2 * n + 1;
    fprintf(n2qn1_unit(io),
            "\n N2QN1 (Version 2.1.a, May, 2004): point d'entree\n     dimension du probleme "
            "(n):%9d\n     mode d'entree (mode):     %9d\n     max iterations (iter):    %9d\n "
            "    max simulation (nsim):    %9d\n     niveau d'impression (imp):%9d\n     "
            "decroissance attendue de f (df1):%9.2E\n     precision absolue (epsabs):      "
            "%9.2E\n",
            n, *mode, *iter, *nsim, imp, *df1, *epsabs);
  }
  if (imp >= 4)
    fprintf(n2qn1_unit(io), "\n Working zone:\n     integer:          %6d\n     double precision: "
            "%6d\n",
            ni, nw);
  if (n <= 0 || (*mode == 1 && *df1 <= 0.0) || *epsabs < 0.0 || imp < 0 || imp > 5 ||
      *mode < 1 || *mode > 4 || *iter <= 0 || *nsim <= 0) {
    fprintf(n2qn1_unit(io),
            "\n >>> m2qn1: appel incoherent (n, df1, epsabs, imp, mode, iter ou nsim)\n\n");
    *mode = 2;
    return;
  }
  modifx = 0;
  plantage = 0;
  for (i = 1; i <= n; i++) {
    if (dxmin[i] <= 0.0) {
      out = n2qn1_unit(io);
      if (!(modifx || plantage)) fprintf(out, "\n");
      fprintf(out, "\n >>> n2qn1: dxmin(i) = %12.5E est negatif, i = %4d\n\n", dxmin[i], i);
      plantage = 1;
      *mode = 2;
    } else if (bsup[i] - binf[i] < -2.0 * dxmin[i]) {
      out = n2qn1_unit(io);
      if (!(modifx || plantage)) fprintf(out, "\n");
      fprintf(out, "\n >>> n2qn1: binf(i) = %12.5E  > bsup(i) = %12.5E, i = %4d\n\n", binf[i],
              bsup[i], i);
      plantage = 1;
      *mode = 2;
    } else if (x[i] < binf[i] - dxmin[i]) {
      plantage = 1;
      *mode = 2;
      out = n2qn1_unit(io);
      fprintf(out, "\n >>> n2qn1: x(i) = %12.5E  < binf(i) = %12.5E, i = %4d\n\n", x[i],
              binf[i], i);
    } else if (x[i] > bsup[i] + dxmin[i]) {
      plantage = 1;
      *mode = 2;
      out = n2qn1_unit(io);
      fprintf(out, "\n >>> n2qn1: x(i) = %12.5E  > bsup(i) = %12.5E, i = %4d\n\n", x[i],
              bsup[i], i);
    }
  }
  if (plantage) return;
  nd = 1 + (n * (n + 1)) / 2;
  nww = nd + n;
  nww1 = nww + n;
  nga = nww1 + n;
  nindi = 1;
  nibloc = nindi + n;
  ni = nibloc + n;
  s = 0.0;
  for (i = 1; i <= n; i++) s = s + dxmin[i] * dxmin[i];
  *epsabs = *epsabs * sqrt(s / (double)(float)n);
L1111:
  n2qn1a(n, &x[1], f, &g[1], &dxmin[1], epsabs, &gpmopt, df1, mode, iter, nsim, imp, io,
         &rz[1], &rz[nd], &rz[nww], &rz[nww1], &rz[nga], &binf[1], &bsup[1], &iz[nindi],
         &iz[nibloc], reverse, &iz[ni]);
  if (*mode == 8 || *mode == 9) return;
  if (imp >= 2)
    fprintf(n2qn1_unit(io),
            " -------------------------------------------------------------------------------"
            "\n");
  if (imp >= 1)
    fprintf(n2qn1_unit(io),
            "\n N2QN1: sortie en mode %2d\n     nombre d'iterations   = %4d\n     nombre de "
            "simulations = %4d\n     |gradient projete| moyen       = %10.3E\n     "
            "|gradient_dxmin projete| moyen = %10.3E\n",
            *mode, *iter, *nsim, *epsabs, gpmopt);
  if (imp >= 4) {
    out = n2qn1_unit(io);
    fprintf(out, "     bornes (0: inactive, -1: binf active, +1: bsup active)\n");
    for (i = 1; i <= n; i++) {
      if ((i - 1) % 5 == 0) fprintf(out, "         | ");
      fprintf(out, "%5d: %2d |", i, iz[nibloc + i - 1]);
      if (i % 5 == 0 || i == n) fprintf(out, "\n");
    }
  }
}

/* C interface of Siconos (SiconosFortran.h), formerly n2qn12c of siconos_fortran2c_optim.f90:
 * reverse communication. On return with mode = 8 or 9, compute f and g at x and call again. */
void n2qn1(const int* n, double* x, double* f, double* g, double* dxmin, double* df1,
           double* epsabs, int* mode, const double* binf, const double* bsup, int* iz,
           double* rz) {
  static int imp = 3, io = 16, iter = 500, nsim = 3 * 500;
  if (*mode <= 7) { /* new minimization */
    iter = 500;
    nsim = 3 * 500;
  }
  n2qn1_full(*n, x, f, g, dxmin, df1, epsabs, imp, io, mode, &iter, &nsim, (double*)binf,
             (double*)bsup, iz, rz, 1);
}
