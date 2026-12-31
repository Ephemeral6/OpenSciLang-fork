/* explore.c -- float numerics only.  Maximise -2E over 3-atom layered cells (12 params)
   with Bai lattice L=(a,b,m,s1,s2,H) constrained to S3 and to sup-distance >= DW from window W.
   -2E = S(L) + (2/3)(X(f1)+X(f2)+X(f3)),  f3 = -f1-f2 (heights z1,z2,1-z1-z2).
   usage: explore seed DW [ngen]  */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

#define MAXP 40000
static double RC = 6.5;
static double B[3][3], vol;
static double P[MAXP][3]; static int NP;
static const double WLO[6] = {0.90, 1.80, 0.0, 0.455, 0.455, 1.39}, WHI[6] = {0.99, 1.98, 0.045, 0.545, 0.545, 1.53};

static int set_lat(const double *L) {
  double a = L[0], b = L[1], m = L[2], s1 = L[3], s2 = L[4], H = L[5];
  if (a <= 0 || b - m * m / a <= 0 || H <= 0) return 0;
  double ux = sqrt(a), vx = m / ux, vy = sqrt(b - m * m / a);
  double w[3] = {s1 * ux + s2 * vx, s2 * vy, H};
  B[0][0] = ux; B[1][0] = 0; B[2][0] = 0; B[0][1] = vx; B[1][1] = vy; B[2][1] = 0;
  B[0][2] = w[0]; B[1][2] = w[1]; B[2][2] = H;
  vol = ux * vy * H;
  double rmax = RC + sqrt(a) + sqrt(b) + sqrt(w[0] * w[0] + w[1] * w[1] + H * H) + 0.5;
  int n3 = (int)(rmax / H) + 2; NP = 0;
  for (int k = -n3; k <= n3; k++) {
    double zx = k * w[0], zy = k * w[1], zz = k * H;
    int n2 = (int)((rmax + fabs(zy)) / vy) + 2;
    for (int j = -n2; j <= n2; j++) {
      double yx = zx + j * vx, yy = zy + j * vy;
      if (fabs(yy) > rmax) continue;
      int n1 = (int)((rmax + fabs(yx)) / ux) + 2;
      for (int i = -n1; i <= n1; i++) {
        double x = yx + i * ux, q = x * x + yy * yy + zz * zz;
        if (q < rmax * rmax) { if (NP >= MAXP) return -1; P[NP][0] = x; P[NP][1] = yy; P[NP][2] = zz; NP++; }
      }
    }
  }
  return 1;
}
/* X(f) with continuum tail beyond RC; also min squared distance */
static double xval(const double *f, double *mq) {
  double t[3], g[3];
  for (int i = 0; i < 3; i++) g[i] = f[i] - floor(f[i] + 0.5);
  for (int i = 0; i < 3; i++) t[i] = B[i][0] * g[0] + B[i][1] * g[1] + B[i][2] * g[2];
  double s = 0, m = 1e300; int cnt = 0;
  for (int p = 0; p < NP; p++) {
    double dx = t[0] + P[p][0], dy = t[1] + P[p][1], dz = t[2] + P[p][2], q = dx * dx + dy * dy + dz * dz;
    if (q < RC * RC) { cnt++; if (q < m) m = q; if (q < 1e-14) continue; double s3 = 1.0 / (q * q * q); s += 2 * s3 - s3 * s3; }
  }
  if (mq) *mq = m;
  double R = cbrt(cnt * vol / (4.0 / 3.0 * M_PI));
  return s + 8 * M_PI / (3 * R * R * R * vol);
}
static double sval(void) { double f[3] = {0, 0, 0}; double s = 0; int cnt = 0;
  for (int p = 0; p < NP; p++) { double q = P[p][0] * P[p][0] + P[p][1] * P[p][1] + P[p][2] * P[p][2];
    if (q < RC * RC) { cnt++; if (q < 1e-14) continue; double s3 = 1.0 / (q * q * q); s += 2 * s3 - s3 * s3; } }
  (void)f; double R = cbrt(cnt * vol / (4.0 / 3.0 * M_PI)); return s + 8 * M_PI / (3 * R * R * R * vol); }

/* ---- N_F of 9e3c (156d group-b rows, natural correspondence to G_F) ---- */
static int USENF = 0;
static const double NFR[5][2] = {{0.0457, 0.0457}, {0.06855, 0.01713}, {0.01951, 0.07804}, {0.08015, 0.002}, {0.002, 0.10019}};
static void jacobi3(double A[3][3], double ev[3]) {
  for (int sw = 0; sw < 50; sw++) {
    double off = fabs(A[0][1]) + fabs(A[0][2]) + fabs(A[1][2]); if (off < 1e-15) break;
    for (int p = 0; p < 2; p++) for (int q = p + 1; q < 3; q++) {
      if (fabs(A[p][q]) < 1e-18) continue;
      double th = 0.5 * atan2(2 * A[p][q], A[q][q] - A[p][p]), cs = cos(th), sn = sin(th);
      for (int k = 0; k < 3; k++) { double akp = A[k][p], akq = A[k][q]; A[k][p] = cs * akp - sn * akq; A[k][q] = sn * akp + cs * akq; }
      for (int k = 0; k < 3; k++) { double apk = A[p][k], aqk = A[q][k]; A[p][k] = cs * apk - sn * aqk; A[q][k] = sn * apk + cs * aqk; }
    }
  }
  for (int i = 0; i < 3; i++) ev[i] = A[i][i];
}
/* returns depth inside N_F (>0 inside), also sigma, tau */
static double nfdepth(const double *L, const double *f1, const double *f2, double *sg, double *ta) {
  double d = 0.971230848, a = L[0], b = L[1], m = L[2], s1 = L[3], s2 = L[4], H = L[5];
  double ux = sqrt(a), vx = m / ux, vy = sqrt(b - m * m / a);
  double Bm[3][3] = {{ux, vx, (s1 + 1) * ux + (s2 + 1) * vx}, {0, vy, (s2 + 1) * vy}, {0, 0, H}};
  double r2 = sqrt(2.0);
  double B0i[3][3] = {{1 / d, 0, -1 / d}, {0, 1 / (r2 * d), -1 / d}, {0, 0, 1 / (1.5 * d)}}; /* inverse of [[d,0,1.5d],[0,r2 d,1.5 r2 d],[0,0,1.5d]] */
  double T[3][3], TT[3][3], ev[3];
  for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) { T[i][j] = 0; for (int k = 0; k < 3; k++) T[i][j] += Bm[i][k] * B0i[k][j]; }
  for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) { TT[i][j] = 0; for (int k = 0; k < 3; k++) TT[i][j] += T[k][i] * T[k][j]; }
  jacobi3(TT, ev);
  double s = 0; for (int i = 0; i < 3; i++) { double sv = sqrt(fmax(ev[i], 0)); if (fabs(sv - 1) > s) s = fabs(sv - 1); }
  /* e_j = t_j - j w'/3, minimal representatives; t1 = B f1, t2 = B (f1+f2) in the (u,v,w) basis */
  double Bw[3][3] = {{ux, vx, s1 * ux + s2 * vx}, {0, vy, s2 * vy}, {0, 0, H}};
  double e[2][3];
  for (int j = 1; j <= 2; j++) {
    double fr[3]; for (int k = 0; k < 3; k++) fr[k] = (j == 1 ? f1[k] : f1[k] + f2[k]);
    double t[3]; for (int i = 0; i < 3; i++) t[i] = Bw[i][0] * fr[0] + Bw[i][1] * fr[1] + Bw[i][2] * fr[2];
    double wp[3] = {Bm[0][2], Bm[1][2], Bm[2][2]};
    double best = 1e9, bv[3] = {0, 0, 0};
    for (int i1 = -3; i1 <= 3; i1++) for (int i2 = -3; i2 <= 3; i2++) for (int i3 = -2; i3 <= 2; i3++) {
      double v[3]; for (int i = 0; i < 3; i++) v[i] = t[i] - j * wp[i] / 3 + Bw[i][0] * i1 + Bw[i][1] * i2 + Bw[i][2] * i3;
      double nn = v[0] * v[0] + v[1] * v[1] + v[2] * v[2]; if (nn < best) { best = nn; memcpy(bv, v, sizeof v); }
    }
    memcpy(e[j - 1], bv, sizeof bv);
  }
  double n1 = sqrt(e[0][0] * e[0][0] + e[0][1] * e[0][1] + e[0][2] * e[0][2]), n2 = sqrt(e[1][0] * e[1][0] + e[1][1] * e[1][1] + e[1][2] * e[1][2]);
  double dx = e[0][0] - e[1][0], dy = e[0][1] - e[1][1], dz = e[0][2] - e[1][2], n12 = sqrt(dx * dx + dy * dy + dz * dz);
  double t = fmax(n1, fmax(n2, n12));
  *sg = s; *ta = t;
  double dep = -1e9;
  for (int r = 0; r < 5; r++) { double dd = fmin(NFR[r][0] - 1e-6 - s, NFR[r][1] - 1e-6 - t); if (dd > dep) dep = dd; }
  return dep;
}

static double DW = 0;static double wdist(const double *L) { /* sup distance to W, s taken mod symmetry s->1-s handled since W symmetric */
  double d = 0;
  for (int i = 0; i < 6; i++) { double x = L[i]; double e = fmax(WLO[i] - x, x - WHI[i]); if (e > d) d = e; }
  return d;
}
/* z = (a,b,m,s1,s2,H, x1,y1,z1, x2,y2,z2); returns penalised -2E and sets feas */
static double objv(const double *z, int *feas, double *e2) {
  const double *L = z; double pen = 0;
  double a = L[0], b = L[1], m = L[2], H = L[5];
  pen += fmax(0, 0.735 - a) + fmax(0, a - b) + fmax(0, b - 2.95) + fmax(0, -m) + fmax(0, m - a / 2);
  for (int i = 3; i < 5; i++) pen += fmax(0, -L[i]) + fmax(0, L[i] - 1);
  pen += fmax(0, 0.3 - H) + fmax(0, H - 3.2);
  double dw = wdist(L); pen += fmax(0, DW - dw);
  double z1 = z[8], z2 = z[11], z3 = 1 - z1 - z2;
  double hh[3] = {z1 * H, z2 * H, z3 * H};
  double hmin = 1e9;
  for (int i = 0; i < 3; i++) { pen += fmax(0, -hh[i]) + fmax(0, hh[i] - 1.3); if (hh[i] < hmin) hmin = hh[i]; }
  pen += fmax(0, hmin - 0.54);
  if (pen > 0.5) { *feas = 0; return -100 - 100 * pen; }
  if (set_lat(L) != 1) { *feas = 0; return -1e3; }
  /* reduction: H^2 + dist^2(sigma,P) >= b */
  double sx = B[0][2], sy = B[1][2], dmin = 1e9;
  for (int i = -2; i <= 2; i++) for (int j = -2; j <= 2; j++) { double x = sx + i * B[0][0] + j * B[0][1], y = sy + j * B[1][1]; double q = x * x + y * y; if (q < dmin) dmin = q; }
  pen += fmax(0, b - H * H - dmin);
  double f1[3] = {z[6], z[7], z[8]}, f2[3] = {z[9], z[10], z[11]}, f3[3];
  for (int i = 0; i < 3; i++) f3[i] = -f1[i] - f2[i];
  double q1, q2, q3;
  double v = sval() + (2.0 / 3.0) * (xval(f1, &q1) + xval(f2, &q2) + xval(f3, &q3));
  pen += fmax(0, 0.735 - q1) + fmax(0, 0.735 - q2) + fmax(0, 0.735 - q3);
  if (USENF) { double sg, ta, dep = nfdepth(L, f1, f2, &sg, &ta); if (dep > -1e-7) pen += dep + 1e-7; }
  *e2 = v;
  *feas = pen < 1e-9;
  return v - 200 * pen - 2000 * pen * pen;
}

static double urand(void) { return rand() / (RAND_MAX + 1.0); }

int main(int argc, char **argv) {
  if (!strcmp(argv[1], "pt")) { double z[12]; for (int i = 0; i < 12; i++) z[i] = atof(argv[2 + i]); DW = -1;
    int feas; double e2; double v = objv(z, &feas, &e2); printf("obj %.9f feas %d -2E %.9f", v, feas, e2); { double sg, ta, f1[3] = {z[6], z[7], z[8]}, f2[3] = {z[9], z[10], z[11]}; double dep = nfdepth(z, f1, f2, &sg, &ta); printf("  sig %.6f tau %.6f nfdep %.6f\n", sg, ta, dep); } return 0; }
  if (getenv("USENF")) USENF = atoi(getenv("USENF"));
  int seed = atoi(argv[1]); DW = atof(argv[2]); int ngen = argc > 3 ? atoi(argv[3]) : 3000;
  srand(seed);
  const int D = 12, NPOP = 80;
  double lo[12] = {0.735, 0.735, 0, 0, 0, 0.6, 0, 0, 0, 0, 0, 0}, hi[12] = {2.0, 2.95, 1.0, 1, 1, 3.2, 1, 1, 0.6, 1, 1, 1};
  static double pop[80][12], val[80];
  for (int p = 0; p < NPOP; p++) {
    int feas; double e2;
    do {
      for (int d = 0; d < D; d++) pop[p][d] = lo[d] + (hi[d] - lo[d]) * urand();
      if (pop[p][1] < pop[p][0]) { double t = pop[p][0]; pop[p][0] = pop[p][1]; pop[p][1] = t; }
      pop[p][2] = pop[p][0] / 2 * urand();
      double H = pop[p][5]; pop[p][8] = urand() * fmin(0.54 / H, 1); pop[p][11] = urand() * (1 - pop[p][8]);
      val[p] = objv(pop[p], &feas, &e2);
    } while (val[p] < -50);
  }
  for (int g = 0; g < ngen; g++) {
    for (int p = 0; p < NPOP; p++) {
      int r1, r2, r3; do r1 = rand() % NPOP; while (r1 == p); do r2 = rand() % NPOP; while (r2 == p || r2 == r1); do r3 = rand() % NPOP; while (r3 == p || r3 == r1 || r3 == r2);
      double tr[12]; int jr = rand() % D; double F = 0.5 + 0.3 * urand();
      for (int d = 0; d < D; d++) tr[d] = (urand() < 0.9 || d == jr) ? pop[r1][d] + F * (pop[r2][d] - pop[r3][d]) : pop[p][d];
      for (int d = 6; d < 12; d++) if (d != 8 && d != 11) tr[d] -= floor(tr[d]);
      int feas; double e2; double v = objv(tr, &feas, &e2);
      if (v >= val[p]) { val[p] = v; memcpy(pop[p], tr, sizeof tr); }
    }
  }
  int bi = 0; for (int p = 1; p < NPOP; p++) if (val[p] > val[bi]) bi = p;
  int feas; double e2; double v = objv(pop[bi], &feas, &e2);
  printf("seed %d DW %.3f best %.6f feas %d -2E %.6f dW %.4f  L=", seed, DW, v, feas, e2, wdist(pop[bi]));
  for (int d = 0; d < 6; d++) printf(" %.12f", pop[bi][d]);
  printf("  f=");
  for (int d = 6; d < 12; d++) printf(" %.12f", pop[bi][d]);
  { double sg, ta; double f1[3] = {pop[bi][6], pop[bi][7], pop[bi][8]}, f2[3] = {pop[bi][9], pop[bi][10], pop[bi][11]}; double dep = nfdepth(pop[bi], f1, f2, &sg, &ta); printf("  sig %.8f tau %.8f nfdep %.8f", sg, ta, dep); }
  printf("  h=%.4f %.4f %.4f\n", pop[bi][8] * pop[bi][5], pop[bi][11] * pop[bi][5], (1 - pop[bi][8] - pop[bi][11]) * pop[bi][5]);
  return 0;
}
