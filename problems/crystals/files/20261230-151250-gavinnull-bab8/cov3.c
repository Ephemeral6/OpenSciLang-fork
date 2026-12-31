/* cov3.c -- rigorous (interval) bound for 3-atom layered cells, small-gap region outside a window W.

   Setting (Bai coordinates as in 9e3c / b87a): lattice basis u=(ux,0,0), v=(vx,vy,0),
   w = s1 u + s2 v + (0,0,H);  a=ux^2, b=vx^2+vy^2, m=ux*vx.  Taylor variables
   p = (ux, vx, vy, s1, s2, H).  Atoms 0, t1, t2; steps f1, f2, f3 (fractional, f1+f2+f3 in Z^3,
   third components z_i = h_i/H summing to 1).  With x(q) = 2q^-3 - q^-6 (= -V(sqrt q)):
       -2E = S(L) + (2/3) [X(f1) + X(f2) + X(f3)],
       S = sum_{n != 0} x(|Bn|^2),  X(f) = sum_n x(|B(f+n)|^2).
   Target: -2E < 17.222 (E > -8.611 > E_HCP).  Two routes per (f1,f2)-box:
     direct:  upper bound of S + (2/3) sum X  < 17.222;
     D-route: -2E = [S + 2X(g)] + (2/3) D,  D = sum X(f_i) - 3X(g),  g = (1/3,1/3,1/3);
              S + 2X(g) = -2E of the Bravais lattice L + Z Bg < 17.22044 (record 0691), so
              D < 0.00234 suffices; near (g,g) D <= 0 is certified by negative definiteness of the
              (f1,f2)-Hessian of D on a box containing (g,g) (D and grad_f D vanish there).
   X is evaluated with an Ewald split of 2q^-3 (parameter AL): real-space terms
   t(q) = 2 q^-3 phi(AL^2 q) - q^-6, phi(x) = e^-x (1 + x + x^2/2), |y| < RR; mean-field
   K0 = 2 pi^1.5 AL^3 / (3 vol); reciprocal terms K0 G(pi|k|/AL) cos(2 pi m.f), |k| < KC,
   G(b) = (1-2b^2) e^-b^2 + 2 sqrt(pi) b^3 erfc(b) = (3/2) int_0^1 s^1/2 e^{-b^2/s} ds in [0, e^-b^2];
   omitted terms are bounded by shell counting with covering radii.
   Box bounds: second-order Taylor form in the 9 variables (p, f) about the box centre,
   with a rigorous per-term bound of the quadratic remainder over the box.
   Interval arithmetic: IEEE double, every result widened outward (dn/up).  libm exp, erfc, cos
   are assumed accurate to 1e-14 relative / 1e-13 absolute (they are widened by more than that);
   libm pow (normalisation and shell counts) is assumed accurate to 2^-50 relative, the widening
   applied to it by up() or by the factor (1 +- 1e-14).  sqrt is IEEE correctly rounded.
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

typedef struct { double l, u; } I;
static inline double dn(double x) { return x - (fabs(x) * 0x1p-50 + 0x1p-1060); }
static inline double up(double x) { return x + (fabs(x) * 0x1p-50 + 0x1p-1060); }
static inline I ip(double x) { I r = {x, x}; return r; }
static inline I iv(double l, double u) { I r = {l, u}; return r; }
static inline I iadd(I a, I b) { I r = {dn(a.l + b.l), up(a.u + b.u)}; return r; }
static inline I isub(I a, I b) { I r = {dn(a.l - b.u), up(a.u - b.l)}; return r; }
static inline I ineg(I a) { I r = {-a.u, -a.l}; return r; }
static inline I imul(I a, I b) {
  double p1 = a.l * b.l, p2 = a.l * b.u, p3 = a.u * b.l, p4 = a.u * b.u;
  I r = {dn(fmin(fmin(p1, p2), fmin(p3, p4))), up(fmax(fmax(p1, p2), fmax(p3, p4)))}; return r;
}
static inline I isqr(I a) {
  double l = a.l * a.l, u = a.u * a.u;
  if (a.l >= 0) { I r = {dn(l), up(u)}; return r; }
  if (a.u <= 0) { I r = {dn(u), up(l)}; return r; }
  I r = {0, up(fmax(l, u))}; return r;
}
static inline I isc(I a, double s) { I r; if (s >= 0) { r.l = dn(a.l * s); r.u = up(a.u * s); } else { r.l = dn(a.u * s); r.u = up(a.l * s); } return r; }
static inline I iinv(I a) {
  if (a.l <= 0 && a.u >= 0) { fprintf(stderr, "iinv: 0 in interval\n"); exit(3); }
  I r = {dn(1.0 / a.u), up(1.0 / a.l)}; return r;
}
static inline I idiv(I a, I b) { return imul(a, iinv(b)); }
static inline I isqrt_(I a) { I r = {a.l > 0 ? dn(sqrt(a.l)) : 0, up(sqrt(fmax(a.u, 0)))}; return r; }
static inline double mag(I a) { return fmax(fabs(a.l), fabs(a.u)); }
/* exp(-x) for interval x >= 0 (decreasing); libm exp widened by 2^-46 relative */
static inline I iexpm(I x) {
  double hi = exp(-x.l), lo = exp(-x.u);
  I r = {lo * (1 - 0x1p-46), hi * (1 + 0x1p-46)}; return r;
}
/* print x with dig decimals, rounded down (upw = 0) or up (upw = 1): the printed decimal is <= x (>= x) */
static void pdec(double x, int dig, int upw) {
  double sc = 1; for (int i = 0; i < dig; i++) sc *= 10;  /* exact */
  double y = x * sc, k = upw ? ceil(up(y)) : floor(dn(y));  /* k integer, k <= x*sc (>=), |k| < 2^53 */
  char buf[64]; snprintf(buf, sizeof buf, "%0*.0f", dig + 1, fabs(k));  /* at least dig+1 digits */
  int len = (int)strlen(buf);
  printf("%s%.*s.%s", k < 0 ? "-" : "", len - dig, buf, buf + len - dig);
}
static void pint(I a, int dig) { printf("["); pdec(a.l, dig, 0); printf(", "); pdec(a.u, dig, 1); printf("]"); }
static inline double uadd(double a, double b) { return up(a + b); }
static inline double umul(double a, double b) { return up(a * b); } /* a,b >= 0 */

/* ---------------- parameters ---------------- */
static double AL = 1.0, RR = 4.4, KC = 1.6;
static const double SEP = 0.735, THR = 17.222, DTHR = 0.00234, HSG = 0.54, HMAX = 1.3, BMAX = 2.95;
static int VERB = 0;

/* ---------------- lattice box ---------------- */
typedef struct {
  double lo[6], hi[6], c[6], r[6];  /* p = ux vx vy s1 s2 H */
  I P[6];                            /* box intervals */
  I B[6], B0[6];                     /* Bxx Bxy Bxz Byy Byz Bzz over box / at centre */
  I K0box, K0c;                      /* kappa/vol over box / centre */
  int nm; int M[400][3]; I Am[400];  /* reciprocal terms with |k| < KC somewhere on box */
  double trealUp, t6Up, trecUp;      /* tails */
} Lat;

static I Gfun(double b) { /* G(b) enclosure for a point b >= 0 */
  double e = exp(-b * b);
  double v = (1 - 2 * b * b) * e + 2 * sqrt(M_PI) * b * b * b * erfc(b);
  double err = 1e-13 * (1 + 4 * b * b) * e + 1e-300;
  I r = {fmax(0.0, v - err), fmin(e * (1 + 1e-12), v + err)}; return r;
}

static int setup_lat(Lat *L, const double *lo, const double *hi) {
  for (int i = 0; i < 6; i++) {
    L->lo[i] = lo[i]; L->hi[i] = hi[i]; L->c[i] = 0.5 * (lo[i] + hi[i]);
    L->r[i] = up(fmax(hi[i] - L->c[i], L->c[i] - lo[i])); L->P[i] = iv(lo[i], hi[i]);
  }
  I ux = L->P[0], vx = L->P[1], vy = L->P[2], s1 = L->P[3], s2 = L->P[4], H = L->P[5];
  L->B[0] = ux; L->B[1] = vx; L->B[2] = iadd(imul(s1, ux), imul(s2, vx)); L->B[3] = vy; L->B[4] = imul(s2, vy); L->B[5] = H;
  I cux = ip(L->c[0]), cvx = ip(L->c[1]), cvy = ip(L->c[2]), cs1 = ip(L->c[3]), cs2 = ip(L->c[4]), cH = ip(L->c[5]);
  L->B0[0] = cux; L->B0[1] = cvx; L->B0[2] = iadd(imul(cs1, cux), imul(cs2, cvx)); L->B0[3] = cvy; L->B0[4] = imul(cs2, cvy); L->B0[5] = cH;
  double kap = 2.0 * pow(M_PI, 1.5) * AL * AL * AL / 3.0; I ikap = iv(kap * (1 - 1e-14), kap * (1 + 1e-14));
  L->K0box = idiv(ikap, imul(imul(ux, vy), H));
  L->K0c = idiv(ikap, imul(imul(cux, cvy), cH));
  /* reciprocal list: k = (m1/ux, (m2 - m1 vx/ux)/vy, (m3 - s1 m1 - s2 m2)/H) */
  L->nm = 0;
  int M1 = (int)ceil(KC * hi[0]) + 1;
  for (int m1 = -M1; m1 <= M1; m1++) {
    I kx = isc(iinv(ux), m1);
    if (isqr(kx).l >= KC * KC) continue;
    I t2 = imul(ip(m1), idiv(vx, ux));
    double c2 = 0.5 * (t2.l + t2.u); int M2 = (int)ceil(KC * hi[2] + 0.5 * (t2.u - t2.l)) + 1;
    for (int m2 = (int)floor(c2) - M2; m2 <= (int)ceil(c2) + M2; m2++) {
      I ky = idiv(isub(ip(m2), t2), vy);
      I q2 = iadd(isqr(kx), isqr(ky)); if (q2.l >= KC * KC) continue;
      I t3 = iadd(isc(s1, m1), isc(s2, m2)); double c3 = 0.5 * (t3.l + t3.u);
      int M3 = (int)ceil(KC * hi[5] + 0.5 * (t3.u - t3.l)) + 1;
      for (int m3 = (int)floor(c3) - M3; m3 <= (int)ceil(c3) + M3; m3++) {
        if (m1 == 0 && m2 == 0 && m3 == 0) continue;
        I kz = idiv(isub(ip(m3), t3), H);
        I k2 = iadd(q2, isqr(kz)); if (k2.l >= KC * KC) continue;
        if (L->nm >= 400) { fprintf(stderr, "too many recip\n"); exit(4); }
        I bk = isc(isqrt_(k2), M_PI / AL); bk.l = dn(bk.l); bk.u = up(bk.u);
        I G1 = Gfun(bk.u), G2 = Gfun(bk.l); /* G decreasing */
        L->M[L->nm][0] = m1; L->M[L->nm][1] = m2; L->M[L->nm][2] = m3;
        L->Am[L->nm] = imul(L->K0box, iv(G1.l, G2.u)); L->nm++;
      }
    }
  }
  /* covering radii: rho <= (|u|+|v|+|w|)/2, rho* similarly for reciprocal basis */
  I lu = ux, lv = isqrt_(iadd(isqr(vx), isqr(vy))), lw = isqrt_(iadd(iadd(isqr(L->B[2]), isqr(L->B[4])), isqr(H)));
  double rho = up(0.5 * up(up(lu.u + lv.u) + lw.u));
  I b1 = isqrt_(iadd(iadd(isqr(iinv(ux)), isqr(idiv(vx, imul(ux, vy)))), isqr(idiv(s1, H))));
  I b2 = isqrt_(iadd(isqr(iinv(vy)), isqr(idiv(s2, H)))); I b3 = iinv(H);
  double rhos = up(0.5 * up(up(b1.u + b2.u) + b3.u));
  I vol = imul(imul(ux, vy), H);
  /* real-space tail: sum_{|y|>=RR} 2q^-3 phi(AL^2 q) <= sum_j N(RR+(j+1)d) A((RR+j d)^2), N(r) <= 4pi/3 (r+rho)^3/vol */
  double d = 0.25, tr = 0, t6 = 0;
  for (int j = 0; j < 400; j++) {
    double r0 = RR + j * d, r1 = RR + (j + 1) * d;
    double N = up(up(4.0 / 3.0 * M_PI * up(pow(up(r1 + rho), 3))) / vol.l);
    I q = ip(r0 * r0); q.l = dn(q.l); q.u = up(q.u);
    I x = isc(q, AL * AL); I e = iexpm(x);
    I ph = imul(e, iadd(iadd(ip(1), x), isc(isqr(x), 0.5)));
    I iq = iinv(q), iq3 = imul(isqr(iq), iq);
    double A = isc(imul(iq3, ph), 2.0).u;  /* A is decreasing in q: value at r0 bounds the shell */
    tr = uadd(tr, umul(N, A));
    t6 = uadd(t6, umul(N, isqr(iq3).u));
  }
  /* beyond the loop (|y| >= R = RR + 400 d): sum_{|y|>=R} |y|^-12 <= int_R^inf 12 r^-13 N(r) dr
     <= (16 pi/9) (1 + rho/R)^3 R^-9 / vol  (N(r) <= 4pi/3 (r+rho)^3/vol, (r+rho) <= r (1+rho/R)).
     For AL >= 0.5 and AL R >= 10 (x = AL^2 q >= 100): 2 q^-3 phi(x) <= 2 q^-3 x^2 e^-x <= q^-6, so the same
     bound covers the remaining real-space Ewald terms. */
  double R = RR + 400 * d;
  if (AL < 0.5 || AL * R < 10) { fprintf(stderr, "tail bound needs AL >= 0.5, AL*R >= 10\n"); exit(5); }
  double T = up(up(up(16.0 * M_PI / 9.0 * up(pow(up(1 + up(rho / R)), 3))) * up(pow(dn(R), -9) * (1 + 1e-14))) / vol.l);
  L->trealUp = uadd(tr, T); L->t6Up = uadd(t6, T);
  /* reciprocal tail: sum_{|k|>=KC} K0 e^{-pi^2 k^2/AL^2}, N*(r) <= 4pi/3 (r+rhos)^3 vol */
  double trc = 0;
  for (int j = 0; j < 400; j++) {
    double k0 = KC + j * d, k1 = KC + (j + 1) * d;
    double N = up(up(4.0 / 3.0 * M_PI * up(pow(up(k1 + rhos), 3))) * vol.u);
    double e = exp(-M_PI * M_PI * k0 * k0 / (AL * AL)) * (1 + 1e-12) * (1 + 1e-14) + 1e-300;
    trc = uadd(trc, umul(N, umul(L->K0box.u, e)));
  }
  /* beyond: |k| >= K = KC + 400 d, e^{-pi^2 k^2/AL^2} <= |k|^-12 (AL <= 10), same counting with vol* = 1/vol */
  double K = KC + 400 * d;
  if (AL > 10) { fprintf(stderr, "tail bound needs AL <= 10\n"); exit(5); }
  double Tk = up(up(up(16.0 * M_PI / 9.0 * up(pow(up(1 + up(rhos / K)), 3))) * up(pow(dn(K), -9) * (1 + 1e-14))) * vol.u);
  L->trecUp = uadd(trc, umul(L->K0box.u, Tk));
  return 1;
}

/* ---------------- per-term functions ---------------- */
/* t, t' at interval q (point-like) */
static inline void tval(I q, I *t, I *t1) {
  I x = isc(q, AL * AL), e = iexpm(x);
  I ph = imul(e, iadd(iadd(ip(1), x), isc(isqr(x), 0.5)));
  I r = iinv(q), r2 = isqr(r), r3 = imul(r2, r), r4 = isqr(r2), r6 = isqr(r3), r7 = imul(r6, r);
  if (t) *t = isub(isc(imul(r3, ph), 2.0), r6);
  if (t1) *t1 = iadd(isub(isc(imul(r4, ph), -6.0), isc(imul(r, e), AL * AL * AL * AL * AL * AL)), isc(r7, 6.0));
}
/* t', t'' over interval q */
static inline void tder(I q, I *t1, I *t2) {
  I x = isc(q, AL * AL), e = iexpm(x);
  I ph = imul(e, iadd(iadd(ip(1), x), isc(isqr(x), 0.5)));
  I r = iinv(q), r2 = isqr(r), r3 = imul(r2, r), r4 = isqr(r2), r5 = imul(r4, r), r6 = isqr(r3), r7 = imul(r6, r), r8 = isqr(r4);
  double a6 = AL * AL * AL * AL * AL * AL, a8 = a6 * AL * AL;
  *t1 = iadd(isub(isc(imul(r4, ph), -6.0), isc(imul(r, e), a6)), isc(r7, 6.0));
  /* t'' = 24 q^-5 phi + 4 a6 q^-2 e + a8 q^-1 e - 42 q^-8 */
  *t2 = isub(iadd(iadd(isc(imul(r5, ph), 24.0), isc(imul(r2, e), 4 * a6)), isc(imul(r, e), a8)), isc(r8, 42.0));
}

/* ---------------- X-box ---------------- */
typedef struct {
  int infeas, blow;
  I V;          /* value at centre (real-space + K0) */
  I G[9];       /* gradient at centre (real-space + K0) */
  double Rhi, Rlo; /* quadratic remainder bounds over box (real-space + K0) */
  double recUp, recLo; /* reciprocal part + tails, upper/lower bound over box */
  I Hf[6];      /* f-f Hessian over box (xx xy xz yy yz zz), if requested */
  double qmin;  /* lower bound of the smallest squared distance over the box (terms with q < RR^2) */
} XB;

static long NTERMS = 0, NXB = 0;

/* f0, rf: f-box; self: exclude n=0 (S); wantH: compute Hf */
static void xbox(const Lat *L, const double *f0, const double *rf, int self, int wantH, XB *o) {
  NXB++;
  memset(o, 0, sizeof *o);
  const I *Bb = L->B, *B0 = L->B0; const double *r = L->r;
  double rz[9] = {r[0], r[1], r[2], r[3], r[4], r[5], rf[0], rf[1], rf[2]};
  I fb[3], fc[3];
  for (int k = 0; k < 3; k++) { fb[k] = iv(dn(f0[k] - rf[k]), up(f0[k] + rf[k])); fc[k] = ip(f0[k]); }
  I ux = L->P[0], vx = L->P[1], vy = L->P[2], s1 = L->P[3], s2 = L->P[4], H = L->P[5];
  I cux = ip(L->c[0]), cvx = ip(L->c[1]), cvy = ip(L->c[2]), cs1 = ip(L->c[3]), cs2 = ip(L->c[4]), cH = ip(L->c[5]);
  I V = ip(0), G[9]; for (int k = 0; k < 9; k++) G[k] = ip(0);
  double Rhi = 0, Rlo = 0;
  I Hf[6]; for (int k = 0; k < 6; k++) Hf[k] = ip(0);
  double RR2 = RR * RR, qmin = RR * RR;
  /* loops */
  int n3a = (int)floor((-RR / H.l) - fb[2].u) - 1, n3b = (int)ceil(RR / H.l - fb[2].l) + 1;
  for (int n3 = n3a; n3 <= n3b; n3++) {
    I g3 = iadd(fb[2], ip(n3));
    I yz = imul(H, g3); I yz2 = isqr(yz); if (yz2.l >= RR2) continue;
    double rem2 = RR2 - yz2.l; double ry = sqrt(rem2) * (1 + 1e-12);
    I s2g3 = imul(s2, g3);
    I cy = iadd(fb[1], s2g3); /* g2 + s2 g3 = cy + n2 */
    int n2a = (int)floor(-ry / vy.l - cy.u) - 1, n2b = (int)ceil(ry / vy.l - cy.l) + 1;
    for (int n2 = n2a; n2 <= n2b; n2++) {
      I Bt = iadd(cy, ip(n2));
      I yy = imul(vy, Bt); I yy2 = isqr(yy); I q2 = iadd(yz2, yy2); if (q2.l >= RR2) continue;
      double rx = sqrt(fmax(RR2 - q2.l, 0)) * (1 + 1e-12);
      I s1g3 = imul(s1, g3);
      I cx0 = iadd(fb[0], s1g3); /* A = g1 + s1 g3 = cx0 + n1 */
      I vB = imul(vx, Bt);
      /* yx = ux (cx0 + n1) + vB */
      I base = iadd(imul(ux, cx0), vB);
      int n1a = (int)floor((-rx - base.u) / ux.l) - 1, n1b = (int)ceil((rx - base.l) / ux.l) + 1;
      for (int n1 = n1a; n1 <= n1b; n1++) {
        if (self && n1 == 0 && n2 == 0 && n3 == 0) continue;
        I A = iadd(cx0, ip(n1));
        I yx = iadd(imul(ux, A), vB);
        I q = iadd(isqr(yx), q2);
        if (q.l >= RR2) continue;
        if (!self && q.u < SEP) { o->infeas = 1; return; }
        if (q.l < 0.3) { o->blow = 1; return; }
        if (q.l < qmin) qmin = q.l;
        NTERMS++;
        /* ---- centre ---- */
        I g1c = iadd(ip(f0[0]), ip(n1)), g2c = iadd(ip(f0[1]), ip(n2)), g3c = iadd(ip(f0[2]), ip(n3));
        I Ac = iadd(g1c, imul(cs1, g3c)), Btc = iadd(g2c, imul(cs2, g3c));
        I yxc = iadd(imul(cux, Ac), imul(cvx, Btc)), yyc = imul(cvy, Btc), yzc = imul(cH, g3c);
        I qc = iadd(iadd(isqr(yxc), isqr(yyc)), isqr(yzc));
        I tc, t1c; tval(qc, &tc, &t1c);
        V = iadd(V, tc);
        /* dy at centre: x: [A,Bt,0,ux g3,vx g3,0,ux,vx,ux s1+vx s2]; y: [0,0,Bt,0,vy g3,0,0,vy,vy s2]; z: [0,0,0,0,0,g3,0,0,H] */
        {
          I w = isc(t1c, 2.0);
          I ex = imul(w, yxc), ey = imul(w, yyc), ez = imul(w, yzc);
          G[0] = iadd(G[0], imul(ex, Ac));
          G[1] = iadd(G[1], imul(ex, Btc));
          G[2] = iadd(G[2], imul(ey, Btc));
          G[3] = iadd(G[3], imul(ex, imul(cux, g3c)));
          G[4] = iadd(G[4], iadd(imul(ex, imul(cvx, g3c)), imul(ey, imul(cvy, g3c))));
          G[5] = iadd(G[5], imul(ez, g3c));
          G[6] = iadd(G[6], imul(ex, cux));
          G[7] = iadd(G[7], iadd(imul(ex, cvx), imul(ey, cvy)));
          G[8] = iadd(G[8], iadd(iadd(imul(ex, B0[2]), imul(ey, B0[4])), imul(ez, cH)));
        }
        /* ---- box: remainder ---- */
        I t1b, t2b; tder(q, &t1b, &t2b);
        I dyx[9] = {A, Bt, ip(0), imul(ux, g3), imul(vx, g3), ip(0), ux, vx, Bb[2]};
        I dyy[9] = {ip(0), ip(0), Bt, ip(0), imul(vy, g3), ip(0), ip(0), vy, Bb[4]};
        double Ylx = 0, Yly = 0, P = 0;
        double mdq[9];
        for (int k = 0; k < 9; k++) {
          I dq = imul(yx, dyx[k]); dq = iadd(dq, imul(yy, dyy[k]));
          if (k == 5) dq = iadd(dq, imul(yz, g3));
          if (k == 8) dq = iadd(dq, imul(yz, H));
          mdq[k] = up(2 * mag(dq));
          P = uadd(P, umul(mdq[k], rz[k]));
          Ylx = uadd(Ylx, umul(mag(dyx[k]), rz[k]));
          Yly = uadd(Yly, umul(mag(dyy[k]), rz[k]));
        }
        double Ylz = uadd(umul(mag(g3), rz[5]), umul(H.u, rz[8]));
        double ag3 = mag(g3);
        double Y2x = 2 * (ag3 * rz[0] * rz[3] + rz[0] * rz[6] + mag(s1) * rz[0] * rz[8] + ag3 * rz[1] * rz[4] + rz[1] * rz[7] + mag(s2) * rz[1] * rz[8] + ux.u * rz[3] * rz[8] + mag(vx) * rz[4] * rz[8]);
        double Y2y = 2 * (ag3 * rz[2] * rz[4] + rz[2] * rz[7] + mag(s2) * rz[2] * rz[8] + vy.u * rz[4] * rz[8]);
        double Y2z = 2 * rz[5] * rz[8];
        Y2x = up(up(Y2x) * (1 + 1e-15)); Y2y = up(up(Y2y) * (1 + 1e-15)); Y2z = up(Y2z);
        double P2 = umul(P, P);
        double Qhi = 2 * (Ylx * Ylx + Yly * Yly + Ylz * Ylz + mag(yx) * Y2x + mag(yy) * Y2y + mag(yz) * Y2z);
        Qhi = up(up(Qhi) * (1 + 1e-14));
        double Qlo = -up(up(2 * (mag(yx) * Y2x + mag(yy) * Y2y + mag(yz) * Y2z)) * (1 + 1e-14));
        I quad = iadd(iv(fmin(0, t2b.l) * P2, fmax(0, t2b.u) * P2), imul(t1b, iv(Qlo, Qhi)));
        quad.l = dn(dn(quad.l) * (1 + 1e-14)); quad.u = up(up(quad.u) * (1 + 1e-14));
        Rhi = uadd(Rhi, 0.5 * quad.u); Rlo = dn(Rlo + 0.5 * quad.l);
        if (wantH) {
          /* d q / d f_j = 2 (yx Bx_j + yy By_j + yz Bz_j), f-columns: (ux,0,0), (vx,vy,0), (Bxz,Byz,H) */
          I dqf[3] = {isc(imul(yx, ux), 2), isc(iadd(imul(yx, vx), imul(yy, vy)), 2), isc(iadd(iadd(imul(yx, Bb[2]), imul(yy, Bb[4])), imul(yz, H)), 2)};
          I col[3][3] = {{ux, ip(0), ip(0)}, {vx, vy, ip(0)}, {Bb[2], Bb[4], H}};
          int id = 0;
          for (int j = 0; j < 3; j++) for (int k = j; k < 3; k++) {
            I d2 = isc(iadd(iadd(imul(col[j][0], col[k][0]), imul(col[j][1], col[k][1])), imul(col[j][2], col[k][2])), 2);
            Hf[id] = iadd(Hf[id], iadd(imul(t2b, imul(dqf[j], dqf[k])), imul(t1b, d2))); id++;
          }
        }
      }
    }
  }
  /* K0 term: value, gradient (-K/ux, -K/vy, -K/H), remainder in [0, K/2((sum r/x)^2 + sum (r/x)^2)] */
  {
    I K = L->K0c;
    V = iadd(V, K);
    G[0] = isub(G[0], idiv(K, cux)); G[2] = isub(G[2], idiv(K, cvy)); G[5] = isub(G[5], idiv(K, cH));
    double e0 = up(r[0] / L->lo[0]), e2 = up(r[2] / L->lo[2]), e5 = up(r[5] / L->lo[5]);
    double s = up(e0 + e2 + e5); double qd = up(up(s * s) + up(up(e0 * e0 + e2 * e2) + e5 * e5));
    Rhi = uadd(Rhi, up(0.5 * up(L->K0box.u * qd)));
  }
  /* reciprocal part over the box: sum_m A_m cos(2 pi m.f); cos in cos(th0) + [-1,1] dth */
  double ru = 0, rl = 0;
  for (int i = 0; i < L->nm; i++) {
    const int *m = L->M[i];
    double mf = m[0] * f0[0] + m[1] * f0[1] + m[2] * f0[2]; /* exact for dyadic f0 */
    mf -= floor(mf); /* exact */
    double c = cos(2 * M_PI * mf);
    double dth = up(2 * M_PI * up(fabs(m[0]) * rf[0] + fabs(m[1]) * rf[1] + fabs(m[2]) * rf[2]) * (1 + 1e-15));
    /* rounding of the dot product mf (<= 3u sum|m_i f0_i|) and of 2 pi mf (<= 2pi 2u), u = 2^-53 */
    double em = up(0x1p-50 * up(fabs(m[0] * f0[0]) + fabs(m[1] * f0[1]) + fabs(m[2] * f0[2]) + 1));
    dth = up(dth + up(2 * M_PI * em * (1 + 1e-15)));
    double cl = fmax(-1.0, c - 1e-13 - dth), cu = fmin(1.0, c + 1e-13 + dth);
    I Am = L->Am[i];
    ru = uadd(ru, cu >= 0 ? umul(Am.u, cu) : -dn(Am.l * (-cu)));
    rl = dn(rl + (cl >= 0 ? dn(Am.l * cl) : -up(Am.u * (-cl))));
    if (wantH) { /* -4 pi^2 A cos m m^T */
      I ac = imul(Am, iv(cl, cu)); I f = isc(ac, -4 * M_PI * M_PI * (1 + 1e-15)); f = iv(fmin(f.l, isc(ac, -4 * M_PI * M_PI * (1 - 1e-15)).l), fmax(f.u, isc(ac, -4 * M_PI * M_PI * (1 - 1e-15)).u));
      int id = 0;
      for (int j = 0; j < 3; j++) for (int k = j; k < 3; k++) { Hf[id] = iadd(Hf[id], isc(f, (double)m[j] * m[k])); id++; }
    }
  }
  o->recUp = uadd(uadd(ru, L->trealUp), L->trecUp);
  o->recLo = dn(dn(rl - L->t6Up) - L->trecUp);
  if (self) { /* S: + sum_{k!=0} A_k (cos 0 = 1) already in ru; minus AL^6/3 */
    double c = AL * AL * AL * AL * AL * AL / 3.0;
    o->recUp = up(o->recUp - c * (1 - 1e-15)); o->recLo = dn(o->recLo - c * (1 + 1e-15));
  }
  o->V = V; memcpy(o->G, G, sizeof G); o->Rhi = Rhi; o->Rlo = Rlo; o->qmin = qmin;
  if (wantH) memcpy(o->Hf, Hf, sizeof Hf);
}

/* upper bound of the value of the X-box function over the box (for diagnostics) */
static double xb_up(const XB *o, const double *rz) {
  double s = o->V.u; for (int k = 0; k < 9; k++) s = uadd(s, umul(mag(o->G[k]), rz[k]));
  return uadd(uadd(s, o->Rhi), o->recUp);
}

/* ---------------- interval Cholesky for -H (6x6) ---------------- */
static int negdef6(I Hm[6][6]) {
  I A[6][6];
  for (int i = 0; i < 6; i++) for (int j = 0; j < 6; j++) A[i][j] = ineg(Hm[i][j]);
  for (int k = 0; k < 6; k++) {
    if (A[k][k].l <= 0) return 0;
    I d = A[k][k];
    for (int i = k + 1; i < 6; i++) {
      I lik = idiv(A[i][k], d);
      for (int j = k + 1; j <= i; j++) { A[i][j] = isub(A[i][j], imul(lik, A[j][k])); A[j][i] = A[i][j]; }
    }
  }
  return 1;
}

/* ---------------- pair branch and bound for one lattice box ---------------- */
typedef struct { double f1[3], r1[3], f2[3], r2[3]; } Node;
static long NNODE = 0;
static double ZRMAX = 0; /* unused */

/* cache of X-boxes keyed by exact centre/radius */
#define HSZ (1 << 16)
typedef struct { double k[6]; int used, wantH; XB x; } HE;
static HE *htab; static int hcount;
static unsigned long hkey(const double *k) { unsigned long h = 1469598103934665603UL; const unsigned char *p = (const unsigned char *)k; for (int i = 0; i < 48; i++) { h ^= p[i]; h *= 1099511628211UL; } return h; }
static const XB *getxb(const Lat *L, const double *f0, const double *rf, int wantH) {
  double k[6] = {f0[0], f0[1], f0[2], rf[0], rf[1], rf[2]};
  unsigned long h = hkey(k) & (HSZ - 1);
  for (int t = 0; t < HSZ; t++) {
    HE *e = &htab[(h + t) & (HSZ - 1)];
    if (!e->used) {
      if (hcount > HSZ * 3 / 4) { memset(htab, 0, sizeof(HE) * HSZ); hcount = 0; e = &htab[h]; }
      e->used = 1; memcpy(e->k, k, sizeof k); e->wantH = wantH; xbox(L, f0, rf, 0, wantH, &e->x); hcount++; return &e->x;
    }
    if (!memcmp(e->k, k, sizeof k)) {
      if (wantH && !e->wantH) { xbox(L, f0, rf, 0, 1, &e->x); e->wantH = 1; }
      return &e->x;
    }
  }
  return NULL;
}

static double G3[3] = {1.0 / 3, 1.0 / 3, 1.0 / 3};
typedef struct { long nodes, xbs; double worst; int fail; } BBres;
static long MAXNODE = 2000000;
static double MINR = 1.0 / 4096;

/* returns 1 if certified */
static int bb_lattice(const Lat *L, BBres *res, int usegD) {
  XB S, Xg;
  double zero[3] = {0, 0, 0};
  xbox(L, zero, zero, 1, 0, &S);
  xbox(L, G3, zero, 0, 0, &Xg);
  int gfeas = !Xg.infeas && !Xg.blow;
  const double *r = L->r;
  double Hlo = L->lo[5];
  double z1max = fmin(HSG / Hlo, 1.0 / 3.0), zmax = fmin(1.0, HMAX / Hlo);
  /* concavity box around (g,g) */
  double rc = 0; int conc = 0;
  if (usegD && gfeas && 1.0 / 3.0 <= z1max) {
    for (double t = 0.125; t >= 1.0 / 512; t /= 2) {
      double rr[3] = {t, t, t}, rr3[3] = {2 * t, 2 * t, 2 * t};
      /* copy by value: a later getxb call may reset the cache and invalidate earlier pointers */
      XB av = *getxb(L, G3, rr, 1), c3v = *getxb(L, G3, rr3, 1); const XB *a = &av, *c3 = &c3v;
      if (a->infeas || a->blow || c3->infeas || c3->blow) continue;
      I Hm[6][6]; I h1[3][3], h3[3][3];
      int id = 0; for (int j = 0; j < 3; j++) for (int k = j; k < 3; k++) { h1[j][k] = h1[k][j] = a->Hf[id]; h3[j][k] = h3[k][j] = c3->Hf[id]; id++; }
      for (int j = 0; j < 3; j++) for (int k = 0; k < 3; k++) {
        Hm[j][k] = iadd(h1[j][k], h3[j][k]); Hm[j + 3][k + 3] = iadd(h1[j][k], h3[j][k]);
        Hm[j][k + 3] = h3[j][k]; Hm[j + 3][k] = h3[j][k];
      }
      if (negdef6(Hm)) { rc = t; conc = 1; break; }
    }
  }
  Node *stk = malloc(sizeof(Node) * 200000); int sp = 0;
  /* initial nodes: f1 xy [0,1]^2 split 4x4, z [0, z1max]; f2 xy split 4x4, z [0, zmax] split */
  int NX = 4;
  double z1hi = z1max, z2hi = zmax;
  /* dyadic z ranges: use [0, Z] with Z = power-of-2 multiple covering */
  double Z1 = 1.0 / 1024; while (Z1 < z1hi) Z1 *= 2; double Z2 = 1.0 / 1024; while (Z2 < z2hi) Z2 *= 2;
  for (int i = 0; i < NX; i++) for (int j = 0; j < NX; j++) for (int k = 0; k < NX; k++) for (int l = 0; l < NX; l++) {
    Node n; double h = 0.5 / NX;
    n.f1[0] = (2 * i + 1) * h; n.f1[1] = (2 * j + 1) * h; n.f1[2] = Z1 / 2; n.r1[0] = h; n.r1[1] = h; n.r1[2] = Z1 / 2;
    n.f2[0] = (2 * k + 1) * h; n.f2[1] = (2 * l + 1) * h; n.f2[2] = Z2 / 2; n.r2[0] = h; n.r2[1] = h; n.r2[2] = Z2 / 2;
    stk[sp++] = n;
  }
  res->nodes = 0; res->worst = -1e9; res->fail = 0;
  long x0 = NXB;
  int ok = 1;
  while (sp > 0) {
    Node n = stk[--sp];
    res->nodes++;
    if (res->nodes > MAXNODE) { ok = 0; res->fail = 1; break; }
    /* z constraints: z1 in [0,z1max], z1 <= z2, z1 <= z3, z2 <= zmax, z3 = 1 - z1 - z2 in [0, zmax] */
    double z1l = n.f1[2] - n.r1[2], z1u = n.f1[2] + n.r1[2], z2l = n.f2[2] - n.r2[2], z2u = n.f2[2] + n.r2[2];
    if (z1l > z1max || z2l > zmax) continue;
    double z3l = 1 - z1u - z2u, z3u = 1 - z1l - z2l;
    if (z3u < 0 || z3l > zmax) continue;
    if (z1l > z2u || z1l > z3u) continue;
    /* concavity box */
    if (conc) {
      int in = 1;
      for (int k = 0; k < 3; k++) {
        if (n.f1[k] - n.r1[k] < G3[k] - rc || n.f1[k] + n.r1[k] > G3[k] + rc) in = 0;
        if (n.f2[k] - n.r2[k] < G3[k] - rc || n.f2[k] + n.r2[k] > G3[k] + rc) in = 0;
      }
      if (in) continue; /* D <= 0 on the node */
    }
    double f3[3], r3[3];
    for (int k = 0; k < 3; k++) { f3[k] = -n.f1[k] - n.f2[k]; r3[k] = n.r1[k] + n.r2[k]; }
    f3[2] += 1; f3[0] -= floor(f3[0]); f3[1] -= floor(f3[1]);
    XB x1v = *getxb(L, n.f1, n.r1, 0), x2v = *getxb(L, n.f2, n.r2, 0), x3v = *getxb(L, f3, r3, 0);
    const XB *x1 = &x1v, *x2 = &x2v, *x3 = &x3v;
    if (x1->infeas || x2->infeas || x3->infeas) continue;
    int blow = x1->blow || x2->blow || x3->blow;
    double bd = 1e9, bD = 1e9;
    if (!blow) {
      /* direct */
      I c23 = ip(2.0 / 3.0); c23.l = dn(c23.l); c23.u = up(c23.u);
      I v = iadd(S.V, imul(c23, iadd(iadd(x1->V, x2->V), x3->V)));
      double s = v.u;
      for (int k = 0; k < 6; k++) {
        I gk = iadd(S.G[k], imul(c23, iadd(iadd(x1->G[k], x2->G[k]), x3->G[k])));
        s = uadd(s, umul(mag(gk), r[k]));
      }
      double sf = 0;
      for (int k = 6; k < 9; k++) {
        sf = uadd(sf, umul(mag(isub(x1->G[k], x3->G[k])), n.r1[k - 6]));
        sf = uadd(sf, umul(mag(isub(x2->G[k], x3->G[k])), n.r2[k - 6]));
      }
      double rem = uadd(uadd(x1->Rhi, x2->Rhi), x3->Rhi), rec = uadd(uadd(x1->recUp, x2->recUp), x3->recUp);
      bd = uadd(uadd(s, S.Rhi), uadd(S.recUp, umul(c23.u, uadd(uadd(sf, rem), rec))));
      if (VERB > 1 && (res->nodes % 100000 == 1 || res->nodes < 20))
        fprintf(stderr, "node %ld bd=%.4f v=%.4f s=%.4f sf=%.4f rem=%.4f rec=%.4f S.R=%.4f r1=(%.4f %.4f %.4f) r2=(%.4f %.4f %.4f) f1=(%.4f %.4f %.4f) f2=(%.4f %.4f %.4f)\n",
                res->nodes, bd, v.u, s, sf, rem, rec, S.Rhi, n.r1[0], n.r1[1], n.r1[2], n.r2[0], n.r2[1], n.r2[2], n.f1[0], n.f1[1], n.f1[2], n.f2[0], n.f2[1], n.f2[2]);
      if (bd < THR) continue;
      if (usegD && gfeas) {
        I vD = isub(iadd(iadd(x1->V, x2->V), x3->V), isc(Xg.V, 3));
        double sD = vD.u;
        for (int k = 0; k < 6; k++) sD = uadd(sD, umul(mag(isub(iadd(iadd(x1->G[k], x2->G[k]), x3->G[k]), isc(Xg.G[k], 3))), r[k]));
        bD = uadd(uadd(sD, sf), uadd(uadd(rem, up(-3 * Xg.Rlo)), up(rec - dn(3 * Xg.recLo))));
        if (bD < DTHR) continue;
      }
    }
    /* split */
    double best = 0; int which = -1;
    for (int k = 0; k < 3; k++) {
      double c1 = n.r1[k] * (k == 0 ? L->hi[0] : k == 1 ? L->hi[2] : L->hi[5]);
      double c2 = n.r2[k] * (k == 0 ? L->hi[0] : k == 1 ? L->hi[2] : L->hi[5]);
      if (c1 > best) { best = c1; which = k; }
      if (c2 > best) { best = c2; which = k + 3; }
    }
    double rmin = which < 3 ? n.r1[which] : n.r2[which - 3];
    if (rmin < MINR) { ok = 0; res->fail = 2; if (VERB) fprintf(stderr, "minr fail bd=%.6f bD=%.6f f1=(%.5f %.5f %.5f) f2=(%.5f %.5f %.5f)\n", bd, bD, n.f1[0], n.f1[1], n.f1[2], n.f2[0], n.f2[1], n.f2[2]); if (bd > res->worst) res->worst = bd; break; }
    for (int s = -1; s <= 1; s += 2) {
      Node m = n;
      if (which < 3) { m.r1[which] *= 0.5; m.f1[which] += s * m.r1[which]; }
      else { m.r2[which - 3] *= 0.5; m.f2[which - 3] += s * m.r2[which - 3]; }
      if (sp >= 200000) { ok = 0; res->fail = 3; break; }
      stk[sp++] = m;
    }
    if (!ok) break;
  }
  free(stk);
  res->xbs = NXB - x0;
  (void)ZRMAX;
  return ok;
}

/* ---------------- float control: direct sum ---------------- */
static double xdirect(const double *p, const double *f, int self, double Rc) {
  double ux = p[0], vx = p[1], vy = p[2], s1 = p[3], s2 = p[4], H = p[5];
  double Bm[3][3] = {{ux, vx, s1 * ux + s2 * vx}, {0, vy, s2 * vy}, {0, 0, H}};
  int N = (int)(Rc / 0.6) + 3; double s = 0; long cnt = 0;
  for (int i = -N; i <= N; i++) for (int j = -N; j <= N; j++) for (int k = -N; k <= N; k++) {
    if (self && !i && !j && !k) continue;
    double g[3] = {f[0] + i, f[1] + j, f[2] + k};
    double y0 = Bm[0][0] * g[0] + Bm[0][1] * g[1] + Bm[0][2] * g[2], y1 = Bm[1][1] * g[1] + Bm[1][2] * g[2], y2 = H * g[2];
    double q = y0 * y0 + y1 * y1 + y2 * y2; if (q > Rc * Rc) continue; cnt++;
    double s3 = 1 / (q * q * q); s += 2 * s3 - s3 * s3;
  }
  double vol = ux * vy * H; return s + 8 * M_PI / (3 * Rc * Rc * Rc * vol);
}

int main(int argc, char **argv) {
  htab = calloc(HSZ, sizeof(HE));
  if (getenv("AL")) AL = atof(getenv("AL"));
  if (getenv("RR")) RR = atof(getenv("RR"));
  if (getenv("KC")) KC = atof(getenv("KC"));
  if (getenv("VERB")) VERB = atoi(getenv("VERB"));
  if (getenv("MINR")) MINR = atof(getenv("MINR"));
  if (argc > 1 && !strcmp(argv[1], "ctrl")) { /* ctrl ux vx vy s1 s2 H f1 f2 f3 : point value vs direct sum */
    double p[6], f[3]; for (int i = 0; i < 6; i++) p[i] = atof(argv[2 + i]); for (int i = 0; i < 3; i++) f[i] = atof(argv[8 + i]);
    Lat L; setup_lat(&L, p, p); XB o; double z[3] = {0, 0, 0}; int self = (f[0] == 0 && f[1] == 0 && f[2] == 0);
    xbox(&L, f, z, self, 0, &o);
    printf("nm=%d tails real %.3g t6 %.3g rec %.3g\n", L.nm, L.trealUp, L.t6Up, L.trecUp);
    printf("ewald: [%.10f, %.10f]   direct R=30: %.10f  R=45: %.10f\n", o.V.l + o.recLo, o.V.u + o.recUp, xdirect(p, f, self, 30), xdirect(p, f, self, 45));
    return 0;
  }
  if (argc > 1 && !strcmp(argv[1], "pt")) {
    /* pt ux vx vy s1 s2 H f1x f1y f1z f2x f2y f2z t : rigorous enclosure of -2E at the configuration given by the
       binary64 values of the arguments (lattice basis in p-coordinates, steps f1, f2 fractional, f3 = (0,0,1)-f1-f2),
       legality checks for S3 and the sup-distance of its Bai coordinates from W (>= t?) */
    /* Steps: the exact steps lie in boxes f1 +- RF, f2 +- RF, f3 +- 3RF (RF = 1e-15 covers the exact thirds when
       the arguments are the binary64 value of 1/3; f3 = (0,0,1) - f1 - f2).  All printed bounds are rounded outward
       (decimal lower ends <= the true bound, upper ends >=).  Decimal constants (0.735, W faces, t, ...) are compared
       via dn/up of their binary64 values, so the checks hold for the exact decimals. */
    double p[6], f1[3], f2[3]; for (int i = 0; i < 6; i++) p[i] = atof(argv[2 + i]);
    for (int i = 0; i < 3; i++) { f1[i] = atof(argv[8 + i]); f2[i] = atof(argv[11 + i]); }
    double tW = argc > 14 ? atof(argv[14]) : 0;
    double RF = getenv("RF") ? atof(getenv("RF")) : 1e-15;
    Lat L; setup_lat(&L, p, p);
    double zero[3] = {0, 0, 0}, f3[3], r1[3], r3[3];
    for (int k = 0; k < 3; k++) { f3[k] = -f1[k] - f2[k] + (k == 2 ? 1 : 0); r1[k] = RF; r3[k] = 3 * RF; }
    XB S, X1, X2, X3;
    xbox(&L, zero, zero, 1, 0, &S); xbox(&L, f1, r1, 0, 0, &X1); xbox(&L, f2, r1, 0, 0, &X2); xbox(&L, f3, r3, 0, 0, &X3);
    if (S.blow || X1.blow || X2.blow || X3.blow || X1.infeas || X2.infeas || X3.infeas) { printf("blow/infeasible\n"); return 1; }
    const XB *XX[3] = {&X1, &X2, &X3}; const double *RX[3] = {r1, r1, r3}; I xs[3];
    for (int j = 0; j < 3; j++) {
      double lo = XX[j]->V.l, hi = XX[j]->V.u;
      for (int k = 0; k < 3; k++) { double g = umul(mag(XX[j]->G[6 + k]), RX[j][k]); lo = dn(lo - g); hi = uadd(hi, g); }
      xs[j] = iv(dn(dn(lo + XX[j]->Rlo) + XX[j]->recLo), uadd(uadd(hi, XX[j]->Rhi), XX[j]->recUp));
    }
    I s = iv(dn(S.V.l + S.recLo), uadd(S.V.u, S.recUp));
    I c23 = iv(dn(2.0 / 3.0), up(2.0 / 3.0));
    I e2 = iadd(s, imul(c23, iadd(iadd(xs[0], xs[1]), xs[2])));
    const char *nm[5] = {"S", "X(f1)", "X(f2)", "X(f3)", "-2E"}; I vals[5] = {s, xs[0], xs[1], xs[2], e2};
    for (int j = 0; j < 5; j++) { printf("%s in ", nm[j]); pint(vals[j], 10); printf("\n"); }
    /* legality */
    I ux = ip(p[0]), vx = ip(p[1]), vy = ip(p[2]), s1 = ip(p[3]), s2 = ip(p[4]), H = ip(p[5]);
    I a = isqr(ux), b = iadd(isqr(vx), isqr(vy)), m = imul(ux, vx);
    printf("a in "); pint(a, 12); printf("  b in "); pint(b, 12); printf("  m in "); pint(m, 12); printf("\n");
    int ok = 1;
    if (!(a.l >= up(SEP))) { ok = 0; printf("FAIL a >= 0.735\n"); }
    if (!(b.u <= dn(BMAX) && a.u <= b.l)) { ok = 0; printf("FAIL a <= b <= 2.95\n"); }
    if (!(p[1] >= 0 && m.u <= isc(a, 0.5).l)) { ok = 0; printf("FAIL 0 <= m <= a/2\n"); }
    if (!(p[3] >= 0 && p[3] <= 1 && p[4] >= 0 && p[4] <= 1)) { ok = 0; printf("FAIL s in [0,1]^2\n"); }
    /* reduction: |k w + p|^2 >= b for k != 0: k = +-1 window |i|,|j| <= 6 (farther p give |sigma+p|^2 >= b, checked below); |k| >= 2: 4H^2 >= b */
    I wx = iadd(imul(s1, ux), imul(s2, vx)), wy = imul(s2, vy);
    double dmin = 1e9;
    for (int i = -6; i <= 6; i++) for (int j = -6; j <= 6; j++) {
      I x = iadd(iadd(wx, isc(ux, i)), isc(vx, j)), y = iadd(wy, isc(vy, j)); I q = iadd(isqr(x), isqr(y)); if (q.l < dmin) dmin = q.l;
    }
    I Hq = isqr(H);
    if (!(dn(Hq.l + dmin) >= b.u && isc(Hq, 4).l >= b.u)) { ok = 0; printf("FAIL reduction\n"); }
    /* window suffices: s in [0,1]^2; |j|>=7 gives |y| >= 6 vy; |j|<=6, |i|>=7 gives |x| >= 6 ux - 7 vx >= 2.5 ux (vx <= ux/2) */
    if (!(isqr(isc(vy, 6)).l >= b.u && isqr(isc(ux, 2.5)).l >= b.u && vx.u <= 0.5 * ux.l)) { ok = 0; printf("FAIL window argument\n"); }
    double qm = fmin(X1.qmin, fmin(X2.qmin, X3.qmin));
    printf("min squared distance between cosets >= "); pdec(qm, 9, 0); printf(", lattice min a >= "); pdec(a.l, 9, 0); printf("\n");
    if (!(qm >= up(SEP))) { ok = 0; printf("FAIL separation\n"); }
    I z[3] = {iv(dn(f1[2] - RF), up(f1[2] + RF)), iv(dn(f2[2] - RF), up(f2[2] + RF)), iv(dn(f3[2] - 3 * RF), up(f3[2] + 3 * RF))};
    double hmin = 1e9;
    for (int k = 0; k < 3; k++) {
      I h = imul(H, z[k]);
      printf("h%d in ", k + 1); pint(h, 9); printf("\n");
      if (!(h.l >= 0 && h.u <= dn(HMAX))) { ok = 0; printf("FAIL gap range\n"); }
      if (h.u < hmin) hmin = h.u;
    }
    if (!(hmin <= dn(HSG))) { ok = 0; printf("FAIL small gap\n"); }
    /* sup-distance of (a,b,m,s1,s2,H) from W = [0.90,0.99]x[1.80,1.98]x[0,0.045]x[0.455,0.545]^2x[1.39,1.53];
       lower faces enter through dn(), upper faces through up(), so dist bounds the exact-decimal distance */
    const double WL[6] = {0.90, 1.80, 0.0, 0.455, 0.455, 1.39}, WU[6] = {0.99, 1.98, 0.045, 0.545, 0.545, 1.53};
    I Bc[6] = {a, b, m, s1, s2, H}; double dist = 0;
    for (int k = 0; k < 6; k++) { double e = fmax(dn(dn(WL[k]) - Bc[k].u), dn(Bc[k].l - up(WU[k]))); if (e > dist) dist = e; }
    printf("sup-distance from W >= "); pdec(dist, 9, 0); printf(" (required t = %s)\n", argc > 14 ? argv[14] : "0");
    if (!(dist >= up(tW))) { ok = 0; printf("FAIL distance\n"); }
    printf("LEGAL %d\n", ok);
    return 0;
  }
  if (argc > 1 && !strcmp(argv[1], "conc")) { /* conc lo1 hi1 ... : largest dyadic t with -H_D > 0 on (g +- t)^2.
     DIAGNOSTIC ONLY: Hf contains the retained real-space and reciprocal terms; the f-derivatives of the omitted
     tails are not added, so negdef=1 here (and in bb_lattice) would not certify the full infinite sum. */
    double lo[6], hi[6]; for (int i = 0; i < 6; i++) { lo[i] = atof(argv[2 + 2 * i]); hi[i] = atof(argv[3 + 2 * i]); }
    Lat L; setup_lat(&L, lo, hi);
    for (double t = 0.25; t >= 1.0 / 1024 || t == 0; t = (t > 1.0 / 1024) ? t / 2 : (t > 0 ? 0 : -1)) {
      if (t < 0) break;
      double rr[3] = {t, t, t}, rr3[3] = {2 * t, 2 * t, 2 * t}; XB a, c3;
      xbox(&L, G3, rr, 0, 1, &a); xbox(&L, G3, rr3, 0, 1, &c3);
      if (a.infeas || a.blow || c3.infeas || c3.blow) { printf("t=%.5f infeasible/blow\n", t); continue; }
      I Hm[6][6], h1[3][3], h3[3][3]; int id = 0;
      for (int j = 0; j < 3; j++) for (int k = j; k < 3; k++) { h1[j][k] = h1[k][j] = a.Hf[id]; h3[j][k] = h3[k][j] = c3.Hf[id]; id++; }
      for (int j = 0; j < 3; j++) for (int k = 0; k < 3; k++) { Hm[j][k] = iadd(h1[j][k], h3[j][k]); Hm[j + 3][k + 3] = Hm[j][k]; Hm[j][k + 3] = h3[j][k]; Hm[j + 3][k] = h3[j][k]; }
      int ok = negdef6(Hm);
      printf("t=%.5f negdef=%d  Hg diag [%.1f,%.1f] [%.1f,%.1f] [%.1f,%.1f]\n", t, ok, h1[0][0].l, h1[0][0].u, h1[1][1].l, h1[1][1].u, h1[2][2].l, h1[2][2].u);
      if (ok && t > 0) break;
    }
    return 0;
  }
  if (argc > 1 && !strcmp(argv[1], "box")) { /* box lo1 hi1 ... lo6 hi6 : one lattice box */
    double lo[6], hi[6]; for (int i = 0; i < 6; i++) { lo[i] = atof(argv[2 + 2 * i]); hi[i] = atof(argv[3 + 2 * i]); }
    Lat L; setup_lat(&L, lo, hi); BBres res; clock_t t0 = clock();
    int ok = bb_lattice(&L, &res, 1);
    printf("ok=%d fail=%d nodes=%ld xbs=%ld terms=%ld time=%.2fs\n", ok, res.fail, res.nodes, res.xbs, NTERMS, (double)(clock() - t0) / CLOCKS_PER_SEC);
    return 0;
  }
  fprintf(stderr, "usage\n");
  return 1;
}
