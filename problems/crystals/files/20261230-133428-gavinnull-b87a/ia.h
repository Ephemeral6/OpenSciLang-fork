/* Minimal interval arithmetic with directed rounding.  The FPU is switched to round-upward once
   (ia_init); upper endpoints are computed directly, lower endpoints by negation.  Elementary
   functions from libm (exp, erfc, cos, sin) are widened by a relative 1e-13 plus 1e-300, far above
   their documented errors of a few ulp. */
#ifndef IA_H
#define IA_H
#include <fenv.h>
#include <math.h>
typedef struct { double l, u; } I;
static inline void ia_init(void) { fesetround(FE_UPWARD); }
static inline I ip(double x) { I r = {x, x}; return r; }
static inline I iv(double l, double u) { I r = {l, u}; return r; }
static inline double dn_add(double a, double b) { return -((-a) - b); }
static inline double dn_sub(double a, double b) { return -((-a) + b); }
static inline double dn_mul(double a, double b) { return -((-a) * b); }
static inline double dn_div(double a, double b) { return -((-a) / b); }
static inline I iadd(I a, I b) { I r = {dn_add(a.l, b.l), a.u + b.u}; return r; }
static inline I isub(I a, I b) { I r = {dn_sub(a.l, b.u), a.u - b.l}; return r; }
static inline I ineg(I a) { I r = {-a.u, -a.l}; return r; }
static inline I imul(I a, I b) {
  double p1 = a.l * b.l, p2 = a.l * b.u, p3 = a.u * b.l, p4 = a.u * b.u;
  double q1 = dn_mul(a.l, b.l), q2 = dn_mul(a.l, b.u), q3 = dn_mul(a.u, b.l), q4 = dn_mul(a.u, b.u);
  I r; r.u = fmax(fmax(p1, p2), fmax(p3, p4)); r.l = fmin(fmin(q1, q2), fmin(q3, q4)); return r;
}
static inline I isc(I a, double c) { return imul(a, ip(c)); }
static inline I isqr(I a) {
  if (a.l >= 0) { I r = {dn_mul(a.l, a.l), a.u * a.u}; return r; }
  if (a.u <= 0) { I r = {dn_mul(a.u, a.u), a.l * a.l}; return r; }
  double m = fmax(-a.l, a.u); I r = {0.0, m * m}; return r;
}
static inline I iinv(I a) { /* requires 0 not in a */
  I r = {dn_div(1.0, a.u), 1.0 / a.l}; return r;
}
static inline I idiv(I a, I b) { return imul(a, iinv(b)); }
static inline I isqrt_(I a) {
  double l = a.l > 0 ? a.l : 0.0; double sl = sqrt(l); sl = nextafter(sl, -1.0); if (sl < 0) sl = 0;
  I r = {sl, sqrt(a.u)}; return r;
}
static inline double wid_u(double x) { return x + fabs(x) * 1e-13 + 1e-300; }
static inline double wid_l(double x) { return x - fabs(x) * 1e-13 - 1e-300; }
static inline I iexp(I a) { I r = {wid_l(exp(a.l)), wid_u(exp(a.u))}; if (r.l < 0) r.l = 0; return r; }
static inline I ierfc(I a) { I r = {wid_l(erfc(a.u)), wid_u(erfc(a.l))}; if (r.l < 0) r.l = 0; return r; }
static inline I ihull(I a, I b) { I r = {fmin(a.l, b.l), fmax(a.u, b.u)}; return r; }
static inline double imag(I a) { return fmax(fabs(a.l), fabs(a.u)); }
static inline I iabs(I a) { if (a.l >= 0) return a; if (a.u <= 0) return ineg(a); I r = {0, fmax(-a.l, a.u)}; return r; }
/* cos on an interval */
static inline I icos(I a) {
  if (a.u - a.l >= 6.28) return iv(-1, 1);
  double cl = cos(a.l), cu = cos(a.u);
  double lo = fmin(cl, cu), hi = fmax(cl, cu);
  lo = lo - 1e-13 - fabs(lo) * 1e-13; hi = hi + 1e-13 + fabs(hi) * 1e-13;
  /* contains 2 pi k ? */
  double k1 = ceil(a.l / (2 * M_PI) - 1e-12), k2 = floor(a.u / (2 * M_PI) + 1e-12);
  if (k1 <= k2) hi = 1;
  double j1 = ceil((a.l - M_PI) / (2 * M_PI) - 1e-12), j2 = floor((a.u - M_PI) / (2 * M_PI) + 1e-12);
  if (j1 <= j2) lo = -1;
  if (hi > 1) hi = 1; if (lo < -1) lo = -1;
  return iv(lo, hi);
}
static inline I isin(I a) { return icos(isub(a, ip(M_PI / 2))); }
#endif
