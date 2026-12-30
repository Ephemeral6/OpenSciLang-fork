/* rig.c -- rigorous upper bound (interval arithmetic, Ewald splitting) for the penalised
   pair-decoupled bound on 3-atom cells, over boxes of Bai lattice parameters.

   Lattice L: u=(sqrt a,0,0), v=(m/sqrt a, sqrt(b-m^2/a),0), w=s1 u+s2 v+(0,0,H).
   For a 3-atom crystal with steps x1,x2,x3 (x1+x2+x3=w, heights h_i in (0,1.35], fractional f_i),
     -2E = S(L) + (2/3) sum_i X(L,f_i),   X(L,f) = sum_{n} w(|B(f+n)|^2),  w(q)=2q^-3-q^-6.
   With P(f)=sum_j c_j (cos 2pi n_j.f + 1/2), c_j>=0, sum_i P(f_i) >= 0, hence
     -2E <= S + (2/3) [F(f_1) + F(f_2) + F(f_3)],  F = X + P.
   Ewald (r^-6 part only): 2q^-3 = 2q^-3 phi(al^2 q) + (smooth part), phi(x)=e^-x(1+x+x^2/2);
     smooth part summed in reciprocal space: c_0 + sum_{k!=0} c_k cos(2pi n_k.f),
     c_k = pi^1.5/vol * J(pi^2|k|^2),  J(beta)=int_0^{al^2} s^{1/2} e^{-beta/s} ds = beta^1.5 Gamma(-3/2, beta/al^2),
     c_0 = (2/3) al^3 pi^1.5 / vol;  S additionally gets -al^6/3 (removal of the lattice origin).
   Real-space terms h(q)=2q^-3 phi(al^2 q) - q^-6 for all n with q < RC^2 somewhere on the box;
   omitted terms have q >= RC^2 everywhere: the 2q^-3 phi parts lie in [0, T_real] and the -q^-6
   parts in [-T6, 0] (Voronoi-cell argument with covering radius rho).
   Reciprocal terms with |k| >= KR are bounded by T_rec: in [0, T_rec] for S, in [-T_rec, T_rec] for X.
   Command-line numbers (decimal or p/q) are enclosed outward, so each run covers the exact inputs.

   Centred form in L: for a reference vector g* (any),
     S(L) + 2 g*.dL <= S(Lc) + sum_k sup_Q |dS/dL_k + 2 g*_k| r_k,
     X(L,f) - g*.dL <= X(Lc,f) + sum_k sup_{Q x R} |dX/dL_k - g*_k| r_k,
   so  -2E <= S(Lc) + sum|...| r + S_ns + (2/3) sum_i Ftilde(f_i).
   Non-smooth parts (c_k, k!=0, tails) are enclosed over the whole box (zeroth order).

   usage:
     rig box  a0 a1 b0 b1 m0 m1 s10 s11 s20 s21 H0 H1  [excl_tau2 excl_sig]   (single box, verbose)
     rig cover infile maxdepth thr                                         (B&B over L-boxes)
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "ia.h"

static double AL = 1.0;      /* Ewald alpha */
static double RC = 7.0;      /* real-space cutoff */
static double KR = 1.75;     /* reciprocal cutoff */
static double SEPQ = 0.735;  /* squared separation (179a) */
static double HMX = 1.35, HSG = 0.54;
static double THR = 17.222;
static int VERB = 0;
static long FBOX_LIMIT = 400000;
static int NOPEN_ = 0;

/* ---------------- penalty ---------------- */
static int NPEN = 9;
static double PN[9][3] = {{0,0,1},{0,1,0},{0,1,1},{1,0,0},{1,0,1},{1,1,0},{1,-1,-1},{1,-1,1},{1,1,-1}};
/* the 9 n with entries in {-1,0,1}, sum != 0 mod 3, up to sign */

/* ---------------- L-box data ---------------- */
typedef struct {
  I a, b, m, s1, s2, H;          /* box */
  double c[6], r[6];             /* centre and radii */
  I ux, vx, vy, wx, wy;          /* Cartesian over box */
  I cux, cvx, cvy, cwx, cwy, cH; /* at centre */
  I vol, cvol, rho;
  /* reciprocal */
  int nk; double kn[400][3]; I ck[400];
  I Tre, Trec;
  I c0c;            /* c_0 at centre */
  I dc0[6];         /* d c_0 / dL over box */
  /* S */
  I Sc;             /* smooth part of S at centre (real terms + c_0) */
  I dS[6];          /* gradient of smooth S over box */
  I Sns;            /* non-smooth S part (sup over box) */
  double pen[9];    /* penalty coefficients */
  double gst[6];    /* reference gradient g* */
  /* exclusion */
  double ex_t2; int ex_on; double dB;
} LB;

static I phi_i(I x) { /* phi(x) = e^-x (1+x+x^2/2), decreasing for x>=0 */
  I e = iexp(ineg(x));
  I p = iadd(iadd(ip(1.0), x), isc(isqr(x), 0.5));
  return imul(e, p);
}
/* h on a q-interval (natural extension, valid enclosure) */
static I h_i(I q) {
  I x = isc(q, AL * AL);
  I q3 = iinv(imul(q, isqr(q)));
  I t1 = isc(imul(q3, phi_i(x)), 2.0);
  I t2 = isqr(q3);
  return isub(t1, t2);
}
/* upper bound of sup h over [ql,qu] (both pieces monotone) */
static double hsup(double ql, double qu) {
  I a = h_i(ip(ql)), b = h_i(ip(qu));
  /* 2q^-3 phi decreasing -> take at ql ; -q^-6 increasing -> take at qu */
  I x = isc(ip(ql), AL * AL); I q3 = iinv(imul(ip(ql), isqr(ip(ql))));
  I t1 = isc(imul(q3, phi_i(x)), 2.0);
  I q3u = iinv(imul(ip(qu), isqr(ip(qu))));
  I t2 = isqr(q3u);
  (void)a; (void)b;
  return isub(t1, t2).u;
}
/* h'(q) */
static I hd_i(I q) {
  I x = isc(q, AL * AL);
  I qi = iinv(q); I q2 = isqr(qi); I q4 = isqr(q2); I q7 = imul(imul(q4, q2), qi);
  I t1 = isc(imul(q4, phi_i(x)), -6.0);
  I t2 = isc(imul(iexp(ineg(x)), qi), -pow(AL, 6));
  I t3 = isc(q7, 6.0);
  return iadd(iadd(t1, t2), t3);
}

/* J(beta) = beta^1.5 Gamma(-3/2, x), x = beta/al^2;  Gamma(-3/2,x) = (2/3)[x^-1.5 e^-x - 2 x^-.5 e^-x + 2 sqrt(pi) erfc(sqrt x)] */
static I J_i(I beta) {
  I x = isc(beta, 1.0 / (AL * AL)); /* AL*AL exact for AL=1 */
  I sx = isqrt_(x);
  I e = iexp(ineg(x));
  I t1 = imul(e, iinv(imul(x, sx)));
  I t2 = isc(imul(e, iinv(sx)), 2.0);
  I t3 = isc(ierfc(sx), 2.0 * sqrt(M_PI));
  I g = isc(isub(iadd(t1, t3), t2), 2.0 / 3.0);
  I r = imul(imul(beta, isqrt_(beta)), g);
  if (r.l < 0) r.l = 0;
  return r;
}
static const double PI15 = 5.568327996831708; /* pi^1.5 (rounded up later by widening) */

static void cart(const LB *L, I a, I b, I m, I s1, I s2, I *ux, I *vx, I *vy, I *wx, I *wy) {
  *ux = isqrt_(a);
  *vx = idiv(m, *ux);
  I t = isub(b, idiv(isqr(m), a)); if (t.l < 0) t.l = 0;
  *vy = isqrt_(t);
  *wx = iadd(imul(s1, *ux), imul(s2, *vx));
  *wy = imul(s2, *vy);
}

/* q and its derivatives for nu = (n1+f1, n2+f2, n3+f3) over (a,b,m,s1,s2,H) intervals */
typedef struct { I q, dq[6], df[3]; } QD;
static void qcalc(I a, I b, I m, I s1, I s2, I H, I ux, I vx, I vy, I n1, I n2, I n3, QD *o, int deriv) {
  I al = iadd(n1, imul(s1, n3)), be = iadd(n2, imul(s2, n3));
  I x = iadd(imul(al, ux), imul(be, vx)), y = imul(be, vy), z = imul(n3, H);
  o->q = iadd(iadd(isqr(x), isqr(y)), isqr(z));
  if (!deriv) return;
  I A1 = iadd(imul(a, al), imul(m, be)), A2 = iadd(imul(m, al), imul(b, be));
  o->dq[0] = isqr(al); o->dq[1] = isqr(be); o->dq[2] = isc(imul(al, be), 2.0);
  o->dq[3] = isc(imul(n3, A1), 2.0); o->dq[4] = isc(imul(n3, A2), 2.0); o->dq[5] = isc(imul(H, isqr(n3)), 2.0);
  o->df[0] = isc(A1, 2.0); o->df[1] = isc(A2, 2.0);
  o->df[2] = isc(iadd(iadd(imul(s1, A1), imul(s2, A2)), imul(isqr(H), n3)), 2.0);
}

static I iabsmax(I a) { return ip(imag(a)); }

/* ---------- set up an L-box ---------- */
static void lb_setup(LB *L) {
  double *c = L->c, *r = L->r;
  I Q[6] = {L->a, L->b, L->m, L->s1, L->s2, L->H};
  for (int k = 0; k < 6; k++) { c[k] = 0.5 * (Q[k].l + Q[k].u); r[k] = fmax(Q[k].u - c[k], c[k] - Q[k].l); }
  cart(L, L->a, L->b, L->m, L->s1, L->s2, &L->ux, &L->vx, &L->vy, &L->wx, &L->wy);
  I ca = ip(c[0]), cb = ip(c[1]), cm = ip(c[2]), cs1 = ip(c[3]), cs2 = ip(c[4]);
  L->cH = ip(c[5]);
  cart(L, ca, cb, cm, cs1, cs2, &L->cux, &L->cvx, &L->cvy, &L->cwx, &L->cwy);
  I D = isub(imul(L->a, L->b), isqr(L->m));
  L->vol = imul(isqrt_(D), L->H);
  I cD = isub(imul(ca, cb), isqr(cm));
  L->cvol = imul(isqrt_(cD), L->cH);
  /* covering radius <= 1/2 sqrt(a + (b - m^2/a) + H^2) (Gram-Schmidt lengths) */
  L->rho = isc(isqrt_(iadd(iadd(L->a, isub(L->b, idiv(isqr(L->m), L->a))), isqr(L->H))), 0.5);
  /* c_0 and gradient */
  double k0m = 2.0 / 3.0 * AL * AL * AL * PI15; I k0 = iv(k0m * (1 - 4e-15), k0m * (1 + 4e-15));
  L->c0c = imul(iinv(L->cvol), k0);
  I c0Q = imul(iinv(L->vol), k0);
  I dl[6];
  dl[0] = idiv(L->b, isc(D, 2.0)); dl[1] = idiv(L->a, isc(D, 2.0)); dl[2] = ineg(idiv(L->m, D));
  dl[3] = ip(0); dl[4] = ip(0); dl[5] = iinv(L->H);
  for (int k = 0; k < 6; k++) L->dc0[k] = ineg(imul(c0Q, dl[k]));
  /* reciprocal vectors */
  L->nk = 0;
  I Hinv = iinv(L->H);
  double K2R = 3.6; I trs = ip(0);
  int N1 = (int)(K2R * L->ux.u) + 2, N2 = (int)(K2R * (L->vy.u + fabs(L->vx.u) + 1)) + 3, N3 = (int)(K2R * L->H.u) + N1 + N2 + 2;
  for (int n1 = -N1; n1 <= N1; n1++) for (int n2 = -N2; n2 <= N2; n2++) for (int n3 = -N3; n3 <= N3; n3++) {
    if (!n1 && !n2 && !n3) continue;
    /* k = B^{-T} n */
    I kx = idiv(ip(n1), L->ux);
    I ky = isub(ip(0), idiv(imul(ip(n1), L->vx), imul(L->ux, L->vy))); ky = iadd(ky, idiv(ip(n2), L->vy));
    I kz = idiv(isub(imul(L->vx, L->wy), imul(L->vy, L->wx)), imul(imul(L->ux, L->vy), L->H));
    kz = imul(kz, ip(n1)); kz = isub(kz, idiv(imul(ip(n2), L->wy), imul(L->vy, L->H))); kz = iadd(kz, imul(ip(n3), Hinv));
    I k2 = iadd(iadd(isqr(kx), isqr(ky)), isqr(kz));
    if (k2.l >= K2R * K2R) continue;
    if (k2.l >= KR * KR) { I bt = isc(k2, M_PI * M_PI * (1 + 1e-15)); bt.l *= (1 - 3e-15); I Jq = J_i(ip(bt.l)); trs = iadd(trs, ip(Jq.u * PI15 * (1 + 1e-15) / L->vol.l)); continue; }
    if (L->nk >= 400) { fprintf(stderr, "too many k\n"); exit(2); }
    I beta = isc(k2, M_PI * M_PI * (1 + 1e-15)); beta.l = beta.l * (1 - 3e-15);
    I Jl = J_i(ip(beta.u)), Ju = J_i(ip(beta.l));
    I ck = iv(dn_div(Jl.l * PI15 * (1 - 1e-15), L->vol.u), Ju.u * PI15 * (1 + 1e-15) / L->vol.l);
    L->kn[L->nk][0] = n1; L->kn[L->nk][1] = n2; L->kn[L->nk][2] = n3; L->ck[L->nk] = ck; L->nk++;
  }
  /* reciprocal tail: c_k <= pi^1.5/vol * al^5 e^{-beta/al^2}/beta ; sum over |k|>=KR using the dual lattice
     (covolume 1/vol, covering radius rho* <= 1/2 sqrt(sum |b_i*|^2) with b_i* GS lengths of dual = 1/(GS of primal) reversed)
     rho* <= 1/2 sqrt(1/a + 1/(b-m^2/a) + 1/H^2) */
  {
    I rs = isc(isqrt_(iadd(iadd(iinv(L->a), iinv(isub(L->b, idiv(isqr(L->m), L->a)))), iinv(isqr(L->H)))), 0.5);
    double rhos = rs.u, u0 = K2R - 2 * rhos;
    if (u0 <= 0.3) { fprintf(stderr, "KR too small\n"); exit(2); }
    /* sum_{|k|>=KR} g(|k|) <= vol * 4pi int_{u0}^inf (u+rho*)^2 g(u) du, g(u) = pi^1.5/vol al^5 e^{-pi^2u^2/al^2}/(pi^2 u^2)
       <= 4pi pi^1.5 al^5/pi^2 (1+rhos/u0)^2 int e^{-pi^2 u^2/al^2} du <= ... e^{-pi^2u0^2/al^2} al^2/(2 pi^2 u0) */
    double A2 = AL * AL;
    double t = 4 * M_PI * PI15 * pow(AL, 5) / (M_PI * M_PI) * pow(1 + rhos / u0, 2) * exp(-M_PI * M_PI * u0 * u0 / A2) * A2 / (2 * M_PI * M_PI * u0);
    L->Trec = iv(0, t * 1.01 + 1e-300 + trs.u);
  }
  /* real tail: omitted terms have |y| >= RC; Voronoi cells of radius rho:
     T <= (4pi/vol) int_{u0}^inf (u+rho)^2 2u^-6 phi(al^2u^2) du, u0 = RC - 2rho
        <= (4pi/vol) (1+rho/u0)^2 2 (u0^-4 + al^2 u0^-2 + al^4/2) e^{-al^2u0^2}/(2 al^2 u0) */
  {
    double rho = L->rho.u, u0 = RC - 2 * rho;
    if (u0 <= 1.0) { fprintf(stderr, "RC too small for rho=%g\n", rho); exit(2); }
    double A2 = AL * AL;
    double t = 4 * M_PI / L->vol.l * pow(1 + rho / u0, 2) * 2 * (pow(u0, -4) + A2 * pow(u0, -2) + A2 * A2 / 2) * exp(-A2 * u0 * u0) / (2 * A2 * u0);
    /* the dropped -q^-6 parts: sum u^-12 <= (4pi/vol) (1+rho/u0)^2 int_{u0}^inf u^-10 du = (4pi/vol)(1+rho/u0)^2 u0^-9/9 */
    double t6 = 4 * M_PI / L->vol.l * pow(1 + rho / u0, 2) * pow(u0, -9) / 9;
    L->Tre = iv(-(t6 * 1.01 + 1e-300), t * 1.01 + 1e-300);
  }
  /* S */
  I Sc = L->c0c; I dS[6]; for (int k = 0; k < 6; k++) dS[k] = L->dc0[k];
  int M1 = (int)((RC + 1) / L->ux.l) + 2, M2 = (int)((RC + 1) / L->vy.l) + 2, M3 = (int)((RC + 1) / L->H.l) + 2;
  for (int n3 = -M3; n3 <= M3; n3++) for (int n2 = -M2 - 4 * abs(n3); n2 <= M2 + 4 * abs(n3); n2++) for (int n1 = -M1 - 4 * (abs(n2) + abs(n3)); n1 <= M1 + 4 * (abs(n2) + abs(n3)); n1++) {
    if (!n1 && !n2 && !n3) continue;
    QD o; qcalc(L->a, L->b, L->m, L->s1, L->s2, L->H, L->ux, L->vx, L->vy, ip(n1), ip(n2), ip(n3), &o, 1);
    if (o.q.l >= RC * RC) continue;
    QD oc; qcalc(ca, cb, cm, cs1, cs2, L->cH, L->cux, L->cvx, L->cvy, ip(n1), ip(n2), ip(n3), &oc, 0);
    Sc = iadd(Sc, h_i(oc.q));
    I hd = hd_i(o.q);
    for (int k = 0; k < 6; k++) dS[k] = iadd(dS[k], imul(hd, o.dq[k]));
  }
  L->Sc = Sc; for (int k = 0; k < 6; k++) L->dS[k] = dS[k];
  I sck = ip(0); for (int j = 0; j < L->nk; j++) sck = iadd(sck, L->ck[j]);
  L->Sns = isub(iadd(iadd(L->Tre, sck), L->Trec), iv(dn_div(pow(AL, 6), 3.0), pow(AL, 6) / 3.0));
}

/* ---------- f-box evaluation ---------- */
typedef struct { I f[3]; double ub, lb; } FB;

/* candidate n-list for X: enumerated per L-box from centre geometry with generous margin */
static int NC; static int CN[20000][3];
static void cand_setup(LB *L) {
  NC = 0;
  double ux = L->cux.u, vx = L->cvx.u, vy = L->cvy.u, wx = L->cwx.u, wy = L->cwy.u, H = L->cH.u;
  /* rigorous margin: |B(L)-B(Lc)| (Frobenius) over the box */
  double dB = 0; I dd[5] = {isub(L->ux, L->cux), isub(L->vx, L->cvx), isub(L->vy, L->cvy), isub(L->wx, L->cwx), isub(L->wy, L->cwy)};
  for (int i = 0; i < 5; i++) dB += imag(dd[i]) * imag(dd[i]); dB += imag(isub(L->H, L->cH)) * imag(isub(L->H, L->cH)); dB = sqrt(dB); L->dB = dB * (1 + 1e-12) + 1e-15;
  double hd = 0.5 * (ux + fabs(vx) + vy + fabs(wx) + fabs(wy) + H);
  double R0 = RC + hd + 0.01; double Rm = R0 + dB * (R0 / fmin(fmin(ux, vy), H) * 2 + 3);
  int M3 = (int)(Rm / H) + 2;
  for (int n3 = -M3 - 1; n3 <= M3 + 1; n3++) for (int n2 = -40; n2 <= 40; n2++) for (int n1 = -40; n1 <= 40; n1++) {
    double nu1 = n1 + 0.5, nu2 = n2 + 0.5, nu3 = n3 + 0.5;
    double x = nu1 * ux + nu2 * vx + nu3 * wx, y = nu2 * vy + nu3 * wy, z = nu3 * H;
    if (x * x + y * y + z * z < Rm * Rm) { if (NC >= 20000) { fprintf(stderr, "NC\n"); exit(2); } CN[NC][0] = n1; CN[NC][1] = n2; CN[NC][2] = n3; NC++; }
  }
}

/* evaluate Ftilde upper bound on f-box; returns 0 if box infeasible (discard).
   Side outputs for the pt control: MINQ = lower bound of all squared distances |B(f+n)|^2 over the
   box, LBX = lower bound of Ftilde over the whole box (smooth case only). */
static double MINQ, LBX;
static int feval(const LB *L, FB *B, int excl) {
  MINQ = 1e300; LBX = -1e300;
  I a = L->a, b = L->b, m = L->m, s1 = L->s1, s2 = L->s2, H = L->H;
  I ca = ip(L->c[0]), cb = ip(L->c[1]), cm = ip(L->c[2]), cs1 = ip(L->c[3]), cs2 = ip(L->c[4]), cH = L->cH;
  double fc[3], rf[3];
  for (int i = 0; i < 3; i++) { fc[i] = 0.5 * (B->f[i].l + B->f[i].u); rf[i] = fmax(B->f[i].u - fc[i], fc[i] - B->f[i].l); }
  /* exclusion balls: box inside B(+-g, t2) for all L in box -> discard (only for far-domain) */
  if (excl) {
    for (int sg = 0; sg < 2; sg++) {
      double g = sg ? 2.0 / 3.0 : 1.0 / 3.0;
      for (int i1 = -1; i1 <= 1; i1++) for (int i2 = -1; i2 <= 1; i2++) for (int i3 = -1; i3 <= 1; i3++) {
        I d1 = isub(B->f[0], ip(g + i1)), d2 = isub(B->f[1], ip(g + i2)), d3 = isub(B->f[2], ip(g + i3));
        I x = iadd(iadd(imul(d1, L->ux), imul(d2, L->vx)), imul(d3, L->wx));
        I y = iadd(imul(d2, L->vy), imul(d3, L->wy)), z = imul(d3, H);
        I q = iadd(iadd(isqr(x), isqr(y)), isqr(z));
        if (q.u < L->ex_t2 * L->ex_t2) return 0;
      }
    }
  }
  I val0 = L->c0c, zc = L->c0c, zQ = isc(iinv(L->vol), 2.0 / 3.0 * PI15 * (1 + 4e-15));
  I gf[3] = {ip(0), ip(0), ip(0)}, gL[6];
  double cux = L->cux.u, cvx = L->cvx.u, cvy = L->cvy.u, cwx = L->cwx.u, cwy = L->cwy.u, chh = L->cH.u;
  double hdf = rf[0] * cux + rf[1] * sqrt(cvx * cvx + cvy * cvy) + rf[2] * sqrt(cwx * cwx + cwy * cwy + chh * chh);
  for (int k = 0; k < 6; k++) gL[k] = L->dc0[k];
  int smooth = 1;
  double zsum_c = zc.u, zsum_Q = zQ.u;
  for (int t = 0; t < NC; t++) {
    { double p1 = fc[0] + CN[t][0], p2 = fc[1] + CN[t][1], p3 = fc[2] + CN[t][2];
      double x = p1 * cux + p2 * cvx + p3 * cwx, y = p2 * cvy + p3 * cwy, z = p3 * chh;
      double d0 = sqrt(x * x + y * y + z * z), nu = fabs(p1) + fabs(p2) + fabs(p3) + 3;
      if (d0 - hdf - L->dB * nu - 1e-6 >= RC) continue; }
    I n1 = iadd(B->f[0], ip(CN[t][0])), n2 = iadd(B->f[1], ip(CN[t][1])), n3 = iadd(B->f[2], ip(CN[t][2]));
    QD o; qcalc(a, b, m, s1, s2, H, L->ux, L->vx, L->vy, n1, n2, n3, &o, 1);
    if (o.q.l < MINQ) MINQ = o.q.l;
    if (o.q.l >= RC * RC) continue;
    if (o.q.u < SEPQ) return 0;          /* every point of the box violates separation */
    QD oc; qcalc(ca, cb, cm, cs1, cs2, cH, L->cux, L->cvx, L->cvy, n1, n2, n3, &oc, 1);
    I p1 = iadd(ip(fc[0]), ip(CN[t][0])), p2 = iadd(ip(fc[1]), ip(CN[t][1])), p3 = iadd(ip(fc[2]), ip(CN[t][2]));
    QD o0; qcalc(ca, cb, cm, cs1, cs2, cH, L->cux, L->cvx, L->cvy, p1, p2, p3, &o0, 0);
    zsum_Q += hsup(fmax(o.q.l, SEPQ), o.q.u);
    if (o.q.l < SEPQ) { smooth = 0; continue; }
    zsum_c += hsup(oc.q.l, oc.q.u);
    val0 = iadd(val0, h_i(o0.q));
    I hdc = hd_i(oc.q); for (int i = 0; i < 3; i++) gf[i] = iadd(gf[i], imul(hdc, oc.df[i]));
    I hdQ = hd_i(o.q); for (int k = 0; k < 6; k++) gL[k] = iadd(gL[k], imul(hdQ, o.dq[k]));
  }
  /* reciprocal (k != 0) and tails: zeroth order over Q x R */
  I xns = iadd(L->Tre, iv(-L->Trec.u, L->Trec.u));
  for (int j = 0; j < L->nk; j++) {
    I arg = iadd(iadd(imul(B->f[0], ip(L->kn[j][0])), imul(B->f[1], ip(L->kn[j][1]))), imul(B->f[2], ip(L->kn[j][2])));
    arg = isc(arg, 2 * M_PI);
    xns = iadd(xns, imul(L->ck[j], icos(arg)));
  }
  /* penalty */
  I Pc = ip(0), PR = ip(0), gP[3] = {ip(0), ip(0), ip(0)};
  for (int j = 0; j < NPEN; j++) {
    if (L->pen[j] <= 0) continue;
    I argR = isc(iadd(iadd(imul(B->f[0], ip(PN[j][0])), imul(B->f[1], ip(PN[j][1]))), imul(B->f[2], ip(PN[j][2]))), 2 * M_PI);
    I argc = isc(ip(fc[0] * PN[j][0] + 0.0), 1.0); /* placeholder, recomputed below */
    I a0 = isc(iadd(iadd(isc(ip(fc[0]), PN[j][0]), isc(ip(fc[1]), PN[j][1])), isc(ip(fc[2]), PN[j][2])), 2 * M_PI);
    (void)argc;
    I cj = ip(L->pen[j]);
    Pc = iadd(Pc, imul(cj, iadd(icos(a0), ip(0.5))));
    PR = iadd(PR, imul(cj, iadd(icos(argR), ip(0.5))));
    I sR = isin(argR);
    for (int i = 0; i < 3; i++) gP[i] = isub(gP[i], imul(cj, isc(sR, 2 * M_PI * PN[j][i])));
  }
  double ub;
  if (smooth) {
    double mv = iadd(val0, Pc).u;
    for (int i = 0; i < 3; i++) mv += imag(iadd(gf[i], gP[i])) * rf[i] * (1 + 1e-15);
    double z0 = zsum_c * (1 + 1e-14) + PR.u;
    double fcb = fmin(mv, z0);
    double res = 0;
    for (int k = 0; k < 6; k++) res += imag(isub(gL[k], ip(L->gst[k]))) * L->r[k] * (1 + 1e-15);
    ub = fcb + xns.u + res;
    B->lb = iadd(iadd(val0, Pc), xns).l;
    /* box-wide lower bound: centre value minus the same derivative terms */
    double lbx = B->lb;
    for (int i = 0; i < 3; i++) lbx = dn_sub(lbx, imag(iadd(gf[i], gP[i])) * rf[i] * (1 + 1e-15));
    for (int k = 0; k < 6; k++) lbx = dn_sub(lbx, imag(isub(gL[k], ip(L->gst[k]))) * L->r[k] * (1 + 1e-15));
    LBX = dn_sub(lbx, 1e-15);
  } else {
    double res = 0; for (int k = 0; k < 6; k++) res += fabs(L->gst[k]) * L->r[k] * (1 + 1e-15);
    ub = zsum_Q * (1 + 1e-14) + PR.u + xns.u + res;
    B->lb = -1e30;
  }
  B->ub = ub * (1 + 1e-15) + 1e-15;
  return 1;
}

/* ---------- f-B&B ---------- */
static FB *HP; static long HN, HCAP;
static void hpush(FB x) {
  if (HN >= HCAP) { HCAP = HCAP ? 2 * HCAP : 4096; HP = realloc(HP, HCAP * sizeof(FB)); }
  long i = HN++; HP[i] = x;
  while (i > 0) { long p = (i - 1) / 2; if (HP[p].ub >= HP[i].ub) break; FB t = HP[p]; HP[p] = HP[i]; HP[i] = t; i = p; }
}
static FB hpop(void) {
  FB top = HP[0]; HP[0] = HP[--HN]; long i = 0;
  for (;;) { long l = 2 * i + 1, r = l + 1, b = i;
    if (l < HN && HP[l].ub > HP[b].ub) b = l; if (r < HN && HP[r].ub > HP[b].ub) b = r;
    if (b == i) break; FB t = HP[b]; HP[b] = HP[i]; HP[i] = t; i = b; }
  return top;
}
/* returns an upper bound of sup Ftilde over the domain (f3 in [0,f3max]); stops when the bound <= need
   or when the best lower bound > need (then returns that lower bound flagged via *fail=1) */
static long FCOUNT;
static double fbb(const LB *L, double f3max, int excl, double need, int *fail, double *lbest) {
  HN = 0; *fail = 0; double best = -1e30;
  int G1 = 8, G3 = (int)ceil(8 * f3max) + 1;
  for (int i = 0; i < G1; i++) for (int j = 0; j < G1; j++) for (int k = 0; k < G3; k++) {
    FB B; B.f[0] = iv((double)i / G1, (double)(i + 1) / G1); B.f[1] = iv((double)j / G1, (double)(j + 1) / G1);
    B.f[2] = iv(f3max * k / G3, f3max * (k + 1) / G3); if (k == G3 - 1) B.f[2].u = f3max;
    if (feval(L, &B, excl)) { hpush(B); if (B.lb > best) best = B.lb; }
    FCOUNT++;
  }
  long it = 0;
  while (HN > 0) {
    if (HP[0].ub <= need) { double r = HP[0].ub; *lbest = best; return r; }
    if (best > need) { *fail = 1; *lbest = best; if (VERB) { for (long i = 0; i < HN; i++) if (HP[i].lb >= best) fprintf(stderr, "fail box f=[%g,%g]x[%g,%g]x[%g,%g] lb=%g ub=%g\n", HP[i].f[0].l, HP[i].f[0].u, HP[i].f[1].l, HP[i].f[1].u, HP[i].f[2].l, HP[i].f[2].u, HP[i].lb, HP[i].ub); } return HP[0].ub; }
    if (++it > FBOX_LIMIT) { *fail = 2; *lbest = best; return HP[0].ub; }
    FB B = hpop();
    /* split along largest Cartesian extent (approx with centre lattice lengths) */
    double ext[3] = {(B.f[0].u - B.f[0].l) * L->cux.u, (B.f[1].u - B.f[1].l) * sqrt(L->c[1]), (B.f[2].u - B.f[2].l) * L->cH.u};
    int d = 0; if (ext[1] > ext[d]) d = 1; if (ext[2] > ext[d]) d = 2;
    double mid = 0.5 * (B.f[d].l + B.f[d].u);
    FB C1 = B, C2 = B; C1.f[d].u = mid; C2.f[d].l = mid;
    if (feval(L, &C1, excl)) { hpush(C1); if (C1.lb > best) best = C1.lb; }
    if (feval(L, &C2, excl)) { hpush(C2); if (C2.lb > best) best = C2.lb; }
    FCOUNT += 2;
  }
  *lbest = best; return -1e30;
}

/* ---------- float helpers to choose penalty and g* ---------- */
static double fl_X(const LB *L, const double *f, double *grad6) {
  /* float evaluation at the box centre (smooth real part + c0 + reciprocal) and d/dL of the smooth part */
  double a = L->c[0], b = L->c[1], m = L->c[2], s1 = L->c[3], s2 = L->c[4], H = L->c[5];
  double ux = sqrt(a), vx = m / ux, vy = sqrt(b - m * m / a);
  double tot = L->c0c.u; double g[6]; for (int k = 0; k < 6; k++) g[k] = 0.5 * (L->dc0[k].l + L->dc0[k].u);
  for (int t = 0; t < NC; t++) {
    double n1 = f[0] + CN[t][0], n2 = f[1] + CN[t][1], n3 = f[2] + CN[t][2];
    double al = n1 + s1 * n3, be = n2 + s2 * n3;
    double x = al * ux + be * vx, y = be * vy, z = n3 * H, q = x * x + y * y + z * z;
    if (q >= RC * RC) continue;
    if (q < 0.3) return -1e30;
    double xx = AL * AL * q, ph = exp(-xx) * (1 + xx + xx * xx / 2), q3 = 1 / (q * q * q);
    tot += 2 * q3 * ph - q3 * q3;
    if (grad6) {
      double hd = -6 * q3 / q * ph - pow(AL, 6) * exp(-xx) / q + 6 * q3 * q3 / q;
      double A1 = a * al + m * be, A2 = m * al + b * be;
      double dq[6] = {al * al, be * be, 2 * al * be, 2 * n3 * A1, 2 * n3 * A2, 2 * H * n3 * n3};
      for (int k = 0; k < 6; k++) g[k] += hd * dq[k];
    }
  }
  for (int j = 0; j < L->nk; j++) tot += 0.5 * (L->ck[j].l + L->ck[j].u) * cos(2 * M_PI * (L->kn[j][0] * f[0] + L->kn[j][1] * f[1] + L->kn[j][2] * f[2]));
  if (grad6) for (int k = 0; k < 6; k++) grad6[k] = g[k];
  return tot;
}
static double fl_minq(const LB *L, const double *f) {
  double a = L->c[0], b = L->c[1], m = L->c[2], s1 = L->c[3], s2 = L->c[4], H = L->c[5];
  double ux = sqrt(a), vx = m / ux, vy = sqrt(b - m * m / a), mq = 1e9;
  for (int t = 0; t < NC; t++) {
    double n1 = f[0] + CN[t][0], n2 = f[1] + CN[t][1], n3 = f[2] + CN[t][2];
    double al = n1 + s1 * n3, be = n2 + s2 * n3;
    double x = al * ux + be * vx, y = be * vy, z = n3 * H, q = x * x + y * y + z * z;
    if (q < mq) mq = q;
  }
  return mq;
}
static double fl_P(const double *pen, const double *f) {
  double s = 0; for (int j = 0; j < NPEN; j++) s += pen[j] * (cos(2 * M_PI * (PN[j][0] * f[0] + PN[j][1] * f[1] + PN[j][2] * f[2])) + 0.5); return s;
}
#define GG 20
static double GXv[GG * GG * GG * 2]; static double GF[GG * GG * GG * 2][3]; static int NGX;
#define NCMAX 12000
static double CANDX[NCMAX]; static double CANDF[NCMAX][3]; static double CANDP[NCMAX][9]; static int NCAND;
static double fl_F(const LB *L, const double *pen, const double *f, double f3max) {
  if (f[2] < 0 || f[2] > f3max) return -1e30;
  if (fl_minq(L, f) < SEPQ) return -1e30;
  return fl_X(L, f, NULL) + fl_P(pen, f);
}
static double nm3(const LB *L, const double *pen, double *x0, double f3max, double step) {
  double S[4][3], V[4];
  for (int i = 0; i < 4; i++) { for (int k = 0; k < 3; k++) S[i][k] = x0[k]; if (i) S[i][i - 1] += step; V[i] = fl_F(L, pen, S[i], f3max); }
  for (int it = 0; it < 300; it++) {
    for (int i = 0; i < 4; i++) for (int j = i + 1; j < 4; j++) if (V[j] > V[i]) { double t = V[i]; V[i] = V[j]; V[j] = t; for (int k = 0; k < 3; k++) { t = S[i][k]; S[i][k] = S[j][k]; S[j][k] = t; } }
    if (V[0] - V[3] < 1e-12 && it > 10) break;
    double cen[3] = {0, 0, 0}; for (int i = 0; i < 3; i++) for (int k = 0; k < 3; k++) cen[k] += S[i][k] / 3;
    double xr[3], xe[3], xc[3];
    for (int k = 0; k < 3; k++) xr[k] = 2 * cen[k] - S[3][k];
    double vr = fl_F(L, pen, xr, f3max);
    if (vr > V[0]) { for (int k = 0; k < 3; k++) xe[k] = 3 * cen[k] - 2 * S[3][k]; double ve = fl_F(L, pen, xe, f3max);
      if (ve > vr) { memcpy(S[3], xe, sizeof xe); V[3] = ve; } else { memcpy(S[3], xr, sizeof xr); V[3] = vr; } }
    else if (vr > V[2]) { memcpy(S[3], xr, sizeof xr); V[3] = vr; }
    else { for (int k = 0; k < 3; k++) xc[k] = 0.5 * (cen[k] + S[3][k]); double vc = fl_F(L, pen, xc, f3max);
      if (vc > V[3]) { memcpy(S[3], xc, sizeof xc); V[3] = vc; }
      else for (int i = 1; i < 4; i++) { for (int k = 0; k < 3; k++) S[i][k] = 0.5 * (S[0][k] + S[i][k]); V[i] = fl_F(L, pen, S[i], f3max); } }
  }
  memcpy(x0, S[0], 3 * sizeof(double)); return V[0];
}
static double cand_max(const double *pen, int *arg) {
  double best = -1e30; int bi = -1;
  for (int i = 0; i < NCAND; i++) { double v = CANDX[i]; for (int j = 0; j < NPEN; j++) v += pen[j] * CANDP[i][j]; if (v > best) { best = v; bi = i; } }
  if (arg) *arg = bi; return best;
}
static void add_cand(const LB *L, const double *f) {
  if (NCAND >= NCMAX) return; CANDF[NCAND][0] = f[0]; CANDF[NCAND][1] = f[1]; CANDF[NCAND][2] = f[2]; CANDX[NCAND] = fl_X(L, f, NULL); for (int j = 0; j < NPEN; j++) CANDP[NCAND][j] = cos(2 * M_PI * (PN[j][0] * f[0] + PN[j][1] * f[1] + PN[j][2] * f[2])) + 0.5; NCAND++;
}
/* choose penalty minimising max over candidates (convex): coordinate + random-direction golden section */
static void choose_pen(LB *L, double f3max, double *fstar) {
  NCAND = 0;
  double tv[64]; double tf[64][3]; int nt = 0;
  for (int i = 0; i < GG; i++) for (int j = 0; j < GG; j++) for (int k = 0; k < GG; k++) {
    double f[3] = {(i + 0.5) / GG, (j + 0.5) / GG, f3max * (k + 0.5) / GG};
    if (fl_minq(L, f) < SEPQ) continue;
    add_cand(L, f);
  }
  (void)tv; (void)tf; (void)nt;
  double pen[9]; for (int j = 0; j < 9; j++) pen[j] = L->pen[j];
  unsigned int seed = 12345;
  for (int round = 0; round < 20; round++) {
    for (int ls = 0; ls < 60; ls++) {
      double d[9];
      if (ls < 18) { for (int j = 0; j < 9; j++) d[j] = 0; d[ls % 9] = 1; }
      else { for (int j = 0; j < 9; j++) { seed = seed * 1103515245u + 12345u; d[j] = ((seed >> 8) & 0xffff) / 65536.0 - 0.5; } }
      /* line t in [tmin,tmax] keeping pen + t d >= 0 */
      double tmin = -10, tmax = 10;
      for (int j = 0; j < 9; j++) { if (d[j] > 0) { tmin = fmax(tmin, -pen[j] / d[j]); } else if (d[j] < 0) { tmax = fmin(tmax, -pen[j] / d[j]); } }
      double lo = tmin, hi = tmax; double p2[9];
      for (int it = 0; it < 40; it++) {
        double t1 = lo + 0.382 * (hi - lo), t2 = lo + 0.618 * (hi - lo);
        for (int j = 0; j < 9; j++) p2[j] = fmax(0, pen[j] + t1 * d[j]); double v1 = cand_max(p2, NULL);
        for (int j = 0; j < 9; j++) p2[j] = fmax(0, pen[j] + t2 * d[j]); double v2 = cand_max(p2, NULL);
        if (v1 < v2) hi = t2; else lo = t1;
      }
      double t = 0.5 * (lo + hi); for (int j = 0; j < 9; j++) p2[j] = fmax(0, pen[j] + t * d[j]);
      if (cand_max(p2, NULL) <= cand_max(pen, NULL)) memcpy(pen, p2, sizeof pen);
    }
    /* refine: local maxima of F with this penalty from top candidates */
    int added = 0;
    double cur = cand_max(pen, NULL);
    /* top 4 candidates by penalised value */
    int top[4] = {-1, -1, -1, -1}; double topv[4] = {-1e300, -1e300, -1e300, -1e300};
    for (int i = 0; i < NCAND; i++) { double v = CANDX[i]; for (int j = 0; j < NPEN; j++) v += pen[j] * CANDP[i][j];
      if (v > topv[3]) { int p = 3; while (p > 0 && v > topv[p - 1]) { topv[p] = topv[p - 1]; top[p] = top[p - 1]; p--; } topv[p] = v; top[p] = i; } }
    for (int rep = 0; rep < 4; rep++) {
      if (top[rep] < 0) break; int bi = top[rep]; double cm = cur;
      double f[3] = {CANDF[bi][0], CANDF[bi][1], CANDF[bi][2]};
      double v = nm3(L, pen, f, f3max, 0.01);
      (void)cm;
      if (v > cur + 1e-9) { add_cand(L, f); added++; }
    }
    if (!added) break;
  }
  for (int j = 0; j < 9; j++) L->pen[j] = pen[j];
  int bi; cand_max(pen, &bi); double f[3] = {CANDF[bi][0], CANDF[bi][1], CANDF[bi][2]};
  nm3(L, pen, f, f3max, 0.005);
  memcpy(fstar, f, sizeof f);
}

/* ---------- full bound on one L-box ---------- */
typedef struct { double U, A, F1, F2; int fail; long nf; } RES;
static RES lbound(LB *L, int reuse_pen) {
  RES R; memset(&R, 0, sizeof R);
  lb_setup(L);
  cand_setup(L);
  double f3all = fmin(1.0, HMX / L->H.l), f3sg = fmin(1.0, HSG / L->H.l);
  double fs[3];
  if (!reuse_pen) for (int j = 0; j < 9; j++) L->pen[j] = 0;
  if (!NOPEN_) choose_pen(L, f3all, fs); else { NCAND = 0; double bv = -1e30; for (int i = 0; i < GG; i++) for (int j = 0; j < GG; j++) for (int k = 0; k < GG; k++) { double f[3] = {(i + .5) / GG, (j + .5) / GG, f3all * (k + .5) / GG}; double v = fl_F(L, L->pen, f, f3all); if (v > bv) { bv = v; memcpy(fs, f, sizeof f); } } nm3(L, L->pen, fs, f3all, 0.01); }
  double g6[6]; fl_X(L, fs, g6);
  for (int k = 0; k < 6; k++) L->gst[k] = g6[k];
  /* A = S(Lc) + sum |dS + 2 g*| r + Sns */
  double A = L->Sc.u + L->Sns.u;
  for (int k = 0; k < 6; k++) A += imag(iadd(L->dS[k], ip(2 * L->gst[k]))) * L->r[k];
  A *= (1 + 1e-15);
  R.A = A;
  long f0 = FCOUNT;
  int fail; double lb;
  int sgsame = (L->H.u <= 3 * HSG);   /* H <= 1.62: some gap <= 0.54 automatically */
  if (!L->ex_on) {
    double need = (THR - A) / 2;
    double F2 = fbb(L, f3all, 0, need, &fail, &lb);
    R.F2 = F2; R.F1 = F2;
    if (fail) { R.fail = fail; R.U = A + 2 * F2; R.nf = FCOUNT - f0; return R; }
    if (!sgsame) {
      double need1 = 1.5 * (THR - A) - 2 * F2;
      double F1 = fbb(L, f3sg, 0, need1, &fail, &lb); R.F1 = F1;
      R.U = A + (2.0 / 3.0) * (F1 + 2 * F2);
    } else R.U = A + 2 * F2;
    R.fail = fail; if (R.U >= THR) R.fail = R.fail ? R.fail : 3;
  } else {
    /* excision: one step is >= t2 from +-g (mod L); requires H <= 1.62 here */
    if (!sgsame) { R.fail = 9; R.U = 1e9; return R; }
    double need2 = (THR - A) / 2 + 0.006; /* aim: Fall a bit above, Ffar lower */
    double F2 = fbb(L, f3all, 0, need2, &fail, &lb);
    R.F2 = F2;
    if (fail == 2) { R.fail = 2; R.U = 1e9; R.nf = FCOUNT - f0; return R; }
    if (fail == 1) { /* Fall exceeds need2: compute it to tolerance anyway */ }
    double need1 = 1.5 * (THR - A) - 2 * F2;
    double F1 = fbb(L, f3all, 1, need1, &fail, &lb); R.F1 = F1;
    R.U = A + (2.0 / 3.0) * (F1 + 2 * F2);
    R.fail = fail; if (R.U >= THR) R.fail = R.fail ? R.fail : 3;
  }
  R.nf = FCOUNT - f0;
  return R;
}

/* ---------- sigma-hat test for excision: sigma_hat(L) <= sig for all L in box ----------
   natural correspondence: basis [u, v, w + u + v] vs FCC110 reference B0 at D0.  N = T^T T - I with
   T = B B0^{-1};  ||N|| <= rho(|N|) <= max row sum;  sigma_hat <= max(1 - sqrt(1-||N||), sqrt(1+||N||) - 1). */
static double D0 = 0.971230848;
static double sighat_ub(const LB *L) {
  I B[3][3] = {{L->ux, L->vx, iadd(iadd(L->wx, L->ux), L->vx)}, {ip(0), L->vy, iadd(L->wy, L->vy)}, {ip(0), ip(0), L->H}};
  I d = ip(D0), s2 = isqrt_(ip(2.0));
  I Bi[3][3] = {{iinv(d), ip(0), ineg(iinv(d))}, {ip(0), iinv(imul(s2, d)), ineg(iinv(d))}, {ip(0), ip(0), idiv(ip(2.0), isc(d, 3.0))}};
  I T[3][3];
  for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) { I s = ip(0); for (int k = 0; k < 3; k++) s = iadd(s, imul(B[i][k], Bi[k][j])); T[i][j] = s; }
  double mx = 0;
  for (int i = 0; i < 3; i++) { double rs = 0; for (int j = 0; j < 3; j++) { I s = ip(0); for (int k = 0; k < 3; k++) s = iadd(s, imul(T[k][i], T[k][j])); if (i == j) s = isub(s, ip(1)); rs += imag(s); } if (rs > mx) mx = rs; }
  if (mx >= 1) return 1e9;
  double a1 = 1 - sqrt(dn_sub(1, mx)), a2 = sqrt(1 + mx) - 1;
  return fmax(a1, a2) * (1 + 1e-12);
}

static void setbox(LB *L, const double *lo, const double *hi) {
  L->a = iv(lo[0], hi[0]); L->b = iv(lo[1], hi[1]); L->m = iv(lo[2], hi[2]);
  L->s1 = iv(lo[3], hi[3]); L->s2 = iv(lo[4], hi[4]); L->H = iv(lo[5], hi[5]);
}

/* printf follows the FPU rounding mode (glibc): print lower endpoints rounded downward;
   everything else is printed under the global upward mode */
static void prlo(const char *fmt, double x) { fesetround(FE_DOWNWARD); printf(fmt, x); fesetround(FE_UPWARD); }

/* outward enclosure of a decimal string or of p/q: the parsed double +- one ulp */
static I pnum_(const char *s) {
  const char *sl = strchr(s, '/');
  if (sl) { char buf[128]; size_t n = (size_t)(sl - s); if (n >= sizeof buf) exit(3); memcpy(buf, s, n); buf[n] = 0;
    return idiv(pnum_(buf), pnum_(sl + 1)); }
  double x = strtod(s, NULL);
  return iv(nextafter(x, -INFINITY), nextafter(x, INFINITY));
}

int main(int argc, char **argv) {
  ia_init();
  if (getenv("FBL")) FBOX_LIMIT = atol(getenv("FBL"));
  if (getenv("NOPEN")) NOPEN_ = 1;
  if (getenv("VERB")) VERB = 1;
  if (argc < 2) return 1;
  if (!strcmp(argv[1], "pt")) { /* control: S and X(f) enclosed over (outward-rounded) exact inputs */
    double lo[6], hi[6]; for (int k = 0; k < 6; k++) { I t = pnum_(argv[2 + k]); lo[k] = t.l; hi[k] = t.u; }
    LB *L = calloc(1, sizeof(LB)); setbox(L, lo, hi); lb_setup(L); cand_setup(L);
    I S = iadd(L->Sc, L->Sns);
    for (int k = 0; k < 6; k++) S = iadd(S, imul(L->dS[k], iv(-L->r[k], L->r[k])));
    printf("S in ["); prlo("%.10f", S.l); printf(", %.10f]  (real tail in [", S.u); prlo("%.2e", L->Tre.l);
    printf(", %.2e], rec tail <= %.2e)\n", L->Tre.u, L->Trec.u);
    for (int i = 8; i + 2 < argc; i += 3) { FB B; for (int d = 0; d < 3; d++) B.f[d] = pnum_(argv[i + d]);
      for (int j = 0; j < 9; j++) L->pen[j] = 0; for (int k = 0; k < 6; k++) L->gst[k] = 0;
      int ok = feval(L, &B, 0);
      if (!ok) { printf("f=(%s,%s,%s) infeasible (some squared distance < %.3f)\n", argv[i], argv[i + 1], argv[i + 2], SEPQ); continue; }
      printf("f=(%s,%s,%s) X in [", argv[i], argv[i + 1], argv[i + 2]); prlo("%.10f", LBX);
      printf(", %.10f]  min sq dist >= ", B.ub); prlo("%.6f", MINQ); printf("  height f3*H <= %.6f\n", imul(B.f[2], L->H).u); }
    return 0; }
  if (!strcmp(argv[1], "box")) {
    double lo[6], hi[6]; for (int k = 0; k < 6; k++) { lo[k] = pnum_(argv[2 + 2 * k]).l; hi[k] = pnum_(argv[3 + 2 * k]).u; }
    LB *L = calloc(1, sizeof(LB)); setbox(L, lo, hi);
    if (argc > 14) { L->ex_t2 = atof(argv[14]); double sig = atof(argv[15]); lb_setup(L); double sh = sighat_ub(L);
      printf("sigma_hat <= %.6f (need <= %.6f)\n", sh, sig); L->ex_on = (sh <= sig); }
    RES R = lbound(L, 0);
    printf("box: A=%.9f F2=%.9f F1=%.9f U=%.9f fail=%d fboxes=%ld\n", R.A, R.F2, R.F1, R.U, R.fail, R.nf);
    printf("  Sc=["); prlo("%.12f", L->Sc.l); printf(",%.12f] Sns.u=%.3e Tre=%.2e Trec=%.2e nk=%d NC=%d\n", L->Sc.u, L->Sns.u, L->Tre.u, L->Trec.u, L->nk, NC);
    printf("  pen:"); for (int j = 0; j < 9; j++) printf(" %.5f", L->pen[j]); printf("\n  g*:"); for (int k = 0; k < 6; k++) printf(" %.5f", L->gst[k]); printf("\n");
    /* exact penalty coefficients used (hexadecimal floating point, no rounding) */
    printf("  pen(hex):"); for (int j = 0; j < 9; j++) printf(" %a", L->pen[j]); printf("\n");
    return 0;
  }
  return 1;
}
