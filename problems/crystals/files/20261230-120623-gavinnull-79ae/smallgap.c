/*
 * Independent interval cover of the "small gap" region of the 2-atom-cell
 * Lennard-Jones problem (Bai, PROOF.md, section "Exclusion of the smaller gaps").
 *
 * Claim certified: for every 2-atom crystal Lambda u (Lambda+t) whose reduced
 * plane coordinates (a,b,m,h,h') lie in
 *     0.72 <= a <= b <= 2, 0 <= m <= a/2, 0 <= h <= 0.54, h <= h' <= 1.30,
 * and whose squared distances are all >= 0.72, the score satisfies
 *     -2E < 17.222   (i.e. -E < 8.611).
 *
 * -2E = C0 + C(p,h) + C(q,h') + 2C(p+q,H)
 *       + sum_{n>=1} [C(p+n s, nH+h) + C(q+n s, nH+h')] + 2 sum_{n>=2} C(n s, nH),
 * C(z,L) = sum_{y in P} w(|y-z|^2+L^2), w(s) = 2 s^-3 - s^-6, C0 = sum_{y!=0} w(|y|^2).
 *
 * Arithmetic: IEEE double, round-to-nearest, every result widened outwards by
 * |x|*2^-50 + 2^-1060 (dn/up), which dominates the rounding error of one
 * operation on exact operands.  Compile WITHOUT -ffast-math and with
 * -ffp-contract=off.
 *
 * Usage:
 *   smallgap cover NPROC RANK INITDEPTH MAXDEPTH      full cover, share RANK of NPROC
 *   smallgap point a b m h hp halfwidth [T]           bound on one small box (control)
 * Written for OpenSciLang record (CC BY 4.0).
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>

static inline double dn(double x) { return isfinite(x) ? x - (fabs(x) * 0x1p-50 + 0x1p-1060) : x; }
static inline double up(double x) { return isfinite(x) ? x + (fabs(x) * 0x1p-50 + 0x1p-1060) : x; }

static double THRESH = 17.222;   /* exclusion threshold for -2E */
#define KR 24                    /* ring/window half size for plane sums */
#define NFAR 10                  /* far layers summed explicitly */

typedef struct { double a0, a1, b0, b1, m0, m1, h0, h1, k0, k1; } Box;

typedef struct {
    double a0, a1, b0, b1, m0, m1;
    double L0, L1;      /* height interval */
    double smin;        /* admissibility: reject if some s_hi < smin */
    double Dlo;         /* require 4 s_z_hi >= Dlo (0: no restriction) */
    double ring;        /* upper bound of ring + tail terms (per box) */
    double ac, bc, mc, Lc; /* centre values for heuristic lower estimate */
    double sminc;
} Layer;

/* upper bound of max_{s in [slo,shi]} w(s), slo >= 0, shi > 0 */
static double wbar(double slo, double shi) {
    if (slo <= 1.0 && shi >= 1.0) return 1.0;
    if (shi < 1.0) {               /* w increasing on (0,1]: evaluate at shi */
        double s3 = up(up(shi * shi) * shi);
        double t = dn(1.0 / s3);   /* t <= shi^-3 */
        if (t <= 1.0) return 1.0;
        return up(2.0 * t - dn(t * t)); /* 2t-t^2 decreasing in t for t>1 */
    } else {                       /* slo > 1: w decreasing: evaluate at slo */
        double s3 = dn(dn(slo * slo) * slo);
        double t = up(1.0 / s3);   /* t >= slo^-3 */
        if (t >= 1.0) return 1.0;
        return up(2.0 * t - dn(t * t)); /* increasing in t for t<1 */
    }
}

/* lower bound of a X^2 + 2 r X Y + b Y^2 at a point; a,b,r >= 0 */
static double qlo_pt(double a, double r, double b, double X, double Y) {
    double t1 = dn(a * dn(X * X));
    double t2 = dn(2.0 * r * dn(X * Y));
    double t3 = dn(b * dn(Y * Y));
    return dn(dn(t1 + t2) + t3);
}
static double qhi_pt(double a, double r, double b, double X, double Y) {
    double t1 = up(a * up(X * X));
    double t2 = up(2.0 * r * up(X * Y));
    double t3 = up(b * up(Y * Y));
    return up(up(t1 + t2) + t3);
}
/* lower bound of min over Y in [Y0,Y1] of a Xs^2 + 2 r Xs Y + b Y^2 (b>0) */
static double edgemin(double a, double r, double b, double Xs, double Y0, double Y1) {
    double Yv = -r * Xs / b;
    if (Yv >= Y0 - 1e-9 && Yv <= Y1 + 1e-9) {
        double c = dn(a - up(up(r * r) / b)); /* <= a - r^2/b */
        if (c >= 0) return dn(dn(Xs * Xs) * c);
        return dn(up(Xs * Xs) * c);
    }
    double Y = (Yv < Y0) ? Y0 : Y1;
    return qlo_pt(a, r, b, Xs, Y);
}
/* lower bound of min over rectangle of the convex form (a,b>0, r>=0, r^2<ab) */
static double qmin_rect(double a, double r, double b, double X0, double X1, double Y0, double Y1) {
    /* origin inside: min is 0 for a semidefinite form, otherwise it is on the boundary and <= 0 */
    int orig = (X0 <= 0 && X1 >= 0 && Y0 <= 0 && Y1 >= 0);
    if (orig && up(r * r) <= dn(a * b)) return 0.0;
    double v = edgemin(a, r, b, X0, Y0, Y1);
    double t;
    t = edgemin(a, r, b, X1, Y0, Y1); if (t < v) v = t;
    t = edgemin(b, r, a, Y0, X0, X1); if (t < v) v = t;
    t = edgemin(b, r, a, Y1, X0, X1); if (t < v) v = t;
    if (orig && v > 0) v = 0;
    return v;
}
static double qmax_rect(double a, double r, double b, double X0, double X1, double Y0, double Y1) {
    double v = qhi_pt(a, r, b, X0, Y0), t;
    t = qhi_pt(a, r, b, X0, Y1); if (t > v) v = t;
    t = qhi_pt(a, r, b, X1, Y0); if (t > v) v = t;
    t = qhi_pt(a, r, b, X1, Y1); if (t > v) v = t;
    return v;
}

/* s-interval over box x cell for lattice index (i,j), X = i - x, Y = j - y */
static void s_range(const Layer *Ly, int i, int j, double x0, double x1, double y0, double y1,
                    double *slo, double *shi) {
    double X0 = i - x1, X1 = i - x0, Y0 = j - y1, Y1 = j - y0; /* exact (dyadic) */
    int sx = (i >= 1), sy = (j >= 1);            /* sign of X, Y is fixed on the cell */
    int pos = (sx == sy);                        /* XY >= 0 */
    double rl = pos ? Ly->m0 : Ly->m1;
    double rh = pos ? Ly->m1 : Ly->m0;
    double ql = qmin_rect(Ly->a0, rl, Ly->b0, X0, X1, Y0, Y1);
    double qh = qmax_rect(Ly->a1, rh, Ly->b1, X0, X1, Y0, Y1);
    *slo = dn(ql + dn(Ly->L0 * Ly->L0));
    *shi = up(qh + up(Ly->L1 * Ly->L1));
}

/* lower bound for A_P^2 / max(a,b)-type quantity: min(A^2/b, A^2/a) >= (a0 b0 - m1^2)/b1 */
static double lam_lo(double a0, double b0, double m1, double b1) {
    double A2 = dn(dn(a0 * b0) - up(m1 * m1));
    double A2b = dn(dn(0.75 * a0) * b0);
    if (A2b > A2) A2 = A2b;       /* A^2 >= 3ab/4 on the reduced domain */
    return dn(A2 / b1);
}
static double AP_lo(double a0, double b0, double m1) {
    double A2 = dn(dn(a0 * b0) - up(m1 * m1));
    double A2b = dn(dn(0.75 * a0) * b0);
    if (A2b > A2) A2 = A2b;
    return dn(sqrt(A2));
}
/* tail bound for sum over |y - z| >= R of 2 (|y-z|^2 + L^2)^-3:
 * (pi/A_P) (T^2+L^2)^-2 (1 + delta/T),  T = R - 2 delta > 0 */
static double tail_bound(double R, double delta, double AP, double L0) {
    double T = dn(R - up(2.0 * delta));
    if (T <= 0) return INFINITY;
    double q = dn(dn(T * T) + dn(L0 * L0));
    double q2 = dn(q * q);
    double f = up(1.0 + up(delta / T));
    return up(up(up(3.14159265358979324 * f) / q2) / AP);
}

typedef struct { double U, x0, y0, sz; } Cell;
typedef struct { Cell *c; int n, cap; } Heap;
static void hpush(Heap *h, Cell c) {
    if (h->n == h->cap) { h->cap = h->cap ? 2 * h->cap : 256; h->c = realloc(h->c, h->cap * sizeof(Cell)); }
    int k = h->n++;
    while (k > 0) { int p = (k - 1) / 2; if (h->c[p].U >= c.U) break; h->c[k] = h->c[p]; k = p; }
    h->c[k] = c;
}
static Cell hpop(Heap *h) {
    Cell top = h->c[0], last = h->c[--h->n];
    int k = 0;
    for (;;) {
        int l = 2 * k + 1, r = l + 1, b = k;
        double bu = last.U;
        if (l < h->n && h->c[l].U > bu) { b = l; bu = h->c[l].U; }
        if (r < h->n && h->c[r].U > bu) { b = r; }
        if (b == k) break;
        h->c[k] = h->c[b]; k = b;
    }
    if (h->n > 0) h->c[k] = last;
    return top;
}

static long long n_cells = 0;
static int g_debug = 0;

/* evaluate cell: returns 0 if rejected, else sets *U */
static int eval_cell(const Layer *Ly, double x0, double y0, double sz, double *U) {
    double x1 = x0 + sz, y1 = y0 + sz;
    n_cells++;
    /* upper bound of s_z = |z - (u+v)/2|^2 over box x cell (convex: corners; linear in a,b,m) */
    double szhi = 0;
    {
        double xs[2] = {x0 - 0.5, x1 - 0.5}, ys[2] = {y0 - 0.5, y1 - 0.5};
        for (int p = 0; p < 2; p++) for (int q = 0; q < 2; q++) {
            double r = (xs[p] * ys[q] >= 0) ? Ly->m1 : Ly->m0;
            double v = qhi_pt(Ly->a1, r, Ly->b1, xs[p], ys[q]);
            if (v > szhi) szhi = v;
        }
    }
    if (Ly->Dlo > 0 && up(4.0 * szhi) < Ly->Dlo) return 0; /* 4 s_z >= D impossible on the cell */
    double acc = Ly->ring;
    double wc[2][2];
    for (int i = -3; i <= 4; i++) for (int j = -3; j <= 4; j++) {
        double slo, shi;
        s_range(Ly, i, j, x0, x1, y0, y1, &slo, &shi);
        if (shi < Ly->smin) return 0;           /* inadmissible everywhere on box x cell */
        double wb = wbar(slo, shi);
        if ((i == 0 || i == 1) && (j == 0 || j == 1)) { wc[i][j] = wb; continue; }
        acc = up(acc + wb);
    }
    /* corner pairs: |z|^2+|z-u-v|^2 = 2 s_z + (a+b+2m)/2, |z-u|^2+|z-v|^2 = 2 s_z + (a+b-2m)/2.
       w~(d) = w(min(1,d)) is concave nondecreasing, so a pair sum is <= 2 w~(mean). */
    double L2 = up(Ly->L1 * Ly->L1);
    double mp = up(up(L2 + szhi) + up(0.25 * up(up(Ly->a1 + Ly->b1) + up(2.0 * Ly->m1))));
    double mm = up(up(L2 + szhi) + up(0.25 * up(up(Ly->a1 + Ly->b1) - dn(2.0 * Ly->m0))));
    double pp = (mp >= 1.0) ? 2.0 : up(2.0 * wbar(mp, mp));
    double pm = (mm >= 1.0) ? 2.0 : up(2.0 * wbar(mm, mm));
    double tp = up(wc[0][0] + wc[1][1]), tm = up(wc[1][0] + wc[0][1]);
    acc = up(acc + (pp < tp ? pp : tp));
    acc = up(acc + (pm < tm ? pm : tm));
    *U = acc;
    return 1;
}
/* plain double value at cell centre and centre parameters (heuristic only) */
static double centre_val(const Layer *Ly, double x, double y) {
    double v = 0;
    for (int i = -3; i <= 4; i++) for (int j = -3; j <= 4; j++) {
        double X = i - x, Y = j - y;
        double s = Ly->ac * X * X + 2 * Ly->mc * X * Y + Ly->bc * Y * Y + Ly->Lc * Ly->Lc;
        if (s < Ly->sminc) return -INFINITY;
        double t = 1.0 / (s * s * s);
        v += 2 * t - t * t;
    }
    return v;
}

/* ring (window [-KR,KR+1]^2 minus inner [-3,4]^2, over the whole shift square) + tail */
static double ring_bound(Layer *Ly) {
    double acc = 0;
    for (int i = -KR; i <= KR + 1; i++) for (int j = -KR; j <= KR + 1; j++) {
        if (i >= -3 && i <= 4 && j >= -3 && j <= 4) continue;
        double slo, shi;
        s_range(Ly, i, j, 0.0, 1.0, 0.0, 1.0, &slo, &shi);
        acc = up(acc + wbar(slo, shi));
    }
    /* points outside the window: max(|X|,|Y|) >= KR+1 */
    double lam = lam_lo(Ly->a0, Ly->b0, Ly->m1, Ly->b1);
    double R = dn(sqrt(dn(lam * (double)((KR + 1) * (KR + 1)))));
    double delta = up(0.5 * up(sqrt(up(up(Ly->a1 + Ly->b1) + up(2.0 * Ly->m1)))));
    double AP = AP_lo(Ly->a0, Ly->b0, Ly->m1);
    acc = up(acc + tail_bound(R, delta, AP, Ly->L0));
    return acc;
}

/* upper bound of max over admissible shifts in triangle x+y<=1 */
static double layer_max(Layer *Ly, int maxlev, double tol) {
    Ly->ring = ring_bound(Ly);
    Heap h = {0};
    double LB = -INFINITY;
    int n0 = 8;
    double sz0 = 1.0 / n0;
    for (int ix = 0; ix < n0; ix++) for (int iy = 0; iy < n0; iy++) {
        double x0 = ix * sz0, y0 = iy * sz0, U;
        if (x0 + y0 >= 1.0) continue;
        if (eval_cell(Ly, x0, y0, sz0, &U)) {
            Cell c = {U, x0, y0, sz0}; hpush(&h, c);
            double v = centre_val(Ly, x0 + sz0 / 2, y0 + sz0 / 2);
            if (v > LB) LB = v;
        }
    }
    double minsz = ldexp(1.0, -maxlev);
    while (h.n > 0) {
        Cell t = h.c[0];
        /* heuristic stop: LB + ring estimates the attained maximum; the returned value is always the heap top */
        if (t.U - (LB + Ly->ring) <= tol || t.sz <= minsz) break;
        hpop(&h);
        double s2 = t.sz / 2;
        for (int p = 0; p < 2; p++) for (int q = 0; q < 2; q++) {
            double x0 = t.x0 + p * s2, y0 = t.y0 + q * s2, U;
            if (x0 + y0 >= 1.0) continue;
            if (eval_cell(Ly, x0, y0, s2, &U)) {
                Cell c = {U, x0, y0, s2}; hpush(&h, c);
                double v = centre_val(Ly, x0 + s2 / 2, y0 + s2 / 2);
                if (v > LB) LB = v;
            }
        }
    }
    double res = (h.n > 0) ? h.c[0].U : -INFINITY;
    if (g_debug && h.n > 0)
        fprintf(stderr, "  layer L=[%.6f,%.6f] smin %.4f D %.4g: U %.9f LB %.9f ring %.9f top (%.6f,%.6f) sz %.3g heap %d\n",
                Ly->L0, Ly->L1, Ly->smin, Ly->Dlo, res, LB, Ly->ring, h.c[0].x0, h.c[0].y0, h.c[0].sz, h.n);
    free(h.c);
    return res;
}

/* sum over the plane lattice of 2(|y|^2+L^2)^-3 at shift 0 (upper bound of any shifted layer) */
static double far_layer(const double *Qlo, int nQ, double L0, double tailR, double delta, double AP) {
    double acc = 0, L2 = dn(L0 * L0);
    for (int k = 0; k < nQ; k++) {
        double s = dn(Qlo[k] + L2);
        double s3 = dn(dn(s * s) * s);
        acc = up(acc + up(2.0 / s3));
    }
    return up(acc + tail_bound(tailR, delta, AP, L0));
}

typedef struct { double total, C0, nh, nk, ndh, ndk, nb, far; int feasible; } Bound;

static int prune(Box *B, double *H0, double *H1, double *Dlo) {
    /* clip to the region; the doubles 0.72 < 0.72, 0.54 > 0.54, 1.3 > 1.30 give a superset */
    if (B->a0 < 0.72) B->a0 = 0.72;
    if (B->b0 < 0.72) B->b0 = 0.72;
    if (B->h1 > 0.54) B->h1 = 0.54;
    if (B->k1 > 1.3) B->k1 = 1.3;
    if (B->b1 > 2.0) B->b1 = 2.0;
    if (B->a1 < 0.72) return 0;
    if (B->b0 < B->a0) B->b0 = B->a0;
    if (B->a1 > B->b1) B->a1 = B->b1;
    if (B->a0 > B->a1 || B->b0 > B->b1) return 0;
    double mmax = B->a1 / 2;
    if (B->m1 > mmax) B->m1 = mmax;
    if (B->m0 > B->m1) return 0;
    if (B->k0 < B->h0) B->k0 = B->h0;
    if (B->h1 > B->k1) B->h1 = B->k1;
    if (B->h0 > B->h1 || B->k0 > B->k1) return 0;
    /* covering radius^2 upper bound */
    double rho1 = up(0.25 * up(B->a1 + B->b1));
    double den = dn(4.0 * dn(dn(B->a0 * B->b0) - up(B->m1 * B->m1)));
    if (den > 0) {
        double num = up(up(B->a1 * B->b1) * up(up(B->a1 + B->b1) - dn(2.0 * B->m0)));
        double r2 = up(num / den);
        if (r2 < rho1) rho1 = r2;
    }
    if (up(up(B->h1 * B->h1) + rho1) < 0.72) return 0;     /* h^2 + rho >= 0.72 */
    *H0 = dn(B->h0 + B->k0); *H1 = up(B->h1 + B->k1);
    double need = dn(B->b0 - rho1);                        /* H^2 >= b - rho */
    if (up(*H1 * *H1) < need) return 0;
    if (need > 0) { double hl = dn(sqrt(need)); if (hl > *H0) *H0 = hl; }
    double D = dn(B->b0 - up(*H1 * *H1));
    *Dlo = D > 0 ? D : 0;
    return 1;
}

static int g_maxlev = 7;
static double g_tol = 0.003;

static Bound box_bound(Box B) {
    Bound r; memset(&r, 0, sizeof r);
    double H0, H1, Dlo;
    if (!prune(&B, &H0, &H1, &Dlo)) { r.feasible = 0; r.total = -INFINITY; return r; }
    r.feasible = 1;
    double ac = (B.a0 + B.a1) / 2, bc = (B.b0 + B.b1) / 2, mc = (B.m0 + B.m1) / 2;
    /* C0 and far layers: Q_lo(i,j) = min over box of a i^2 + 2 m i j + b j^2 */
    static double Qlo[(2 * KR + 1) * (2 * KR + 1)];
    int nQ = 0;
    double C0 = 0;
    double lam = lam_lo(B.a0, B.b0, B.m1, B.b1);   /* |iu+jv|^2 >= lam max(|i|,|j|)^2 */
    for (int i = -KR; i <= KR; i++) for (int j = -KR; j <= KR; j++) {
        double r_lo = (i * j >= 0) ? B.m0 : B.m1, r_hi = (i * j >= 0) ? B.m1 : B.m0;
        double ql = qlo_pt(B.a0, r_lo, B.b0, i, j);
        int nn = abs(i) > abs(j) ? abs(i) : abs(j);
        double ql2 = dn(lam * (double)(nn * nn));
        if (ql2 > ql) ql = ql2;
        Qlo[nQ++] = (i == 0 && j == 0) ? 0.0 : ql;
        if (i == 0 && j == 0) continue;
        double qh = qhi_pt(B.a1, r_hi, B.b1, i, j);
        C0 = up(C0 + wbar(ql, qh));
    }
    double Rw =dn(sqrt(dn(lam * (double)((KR + 1) * (KR + 1)))));
    double delta = up(0.5 * up(sqrt(up(up(B.a1 + B.b1) + up(2.0 * B.m1)))));
    double AP = AP_lo(B.a0, B.b0, B.m1);
    {   /* C0 tail: sum_{|y|>=R} 2|y|^-6 <= (2pi/A_P) int_T^inf 2 t^-6 (t+delta) dt */
        double T = dn(Rw - up(2 * delta));
        double T4 = dn(dn(T * T) * dn(T * T));
        double tl = up(up(3.14159265358979324 * up(up(1.0 / T4) + up(up(0.8 * delta) / dn(T4 * T)))) / AP);
        C0 = up(C0 + tl);
    }
    r.C0 = C0;
    double far = 0;
    for (int n = 1; n <= NFAR; n++) {
        double Lh = dn(dn(n * H0) + B.h0), Lk = dn(dn(n * H0) + B.k0), LH = dn(n * H0);
        far = up(far + far_layer(Qlo, nQ, Lh, Rw, delta, AP));
        far = up(far + far_layer(Qlo, nQ, Lk, Rw, delta, AP));
        if (n >= 2) far = up(far + up(2.0 * far_layer(Qlo, nQ, LH, Rw, delta, AP)));
    }
    {   /* layers n > NFAR: each <= Ft(L) = (1/A_P)[2 pi delta^2 L^-6 + pi L^-4 + (3 pi^2 delta/4) L^-5],
           four layers per n (nH+h, nH+h', nH twice), all heights >= nH0; sum_{n>N} Ft(nH0) <= (1/H0) int_{N H0} Ft */
        double L = dn(NFAR * H0);
        double pi = 3.14159265358979324;
        double L3 = dn(dn(L * L) * L), L4 = dn(L3 * L), L5 = dn(L4 * L);
        double I = up(up(up(2 * pi * up(delta * delta)) / dn(5 * L5)) + up(pi / dn(3 * L3)));
        I = up(I + up(up(3 * pi * pi * delta) / dn(16 * L4)));
        far = up(far + up(4.0 * up(up(I / H0) / AP)));
    }
    r.far = far;
    Layer Ly;
    Ly.a0 = B.a0; Ly.a1 = B.a1; Ly.b0 = B.b0; Ly.b1 = B.b1; Ly.m0 = B.m0; Ly.m1 = B.m1;
    Ly.ac = ac; Ly.bc = bc; Ly.mc = mc;
    /* p layer at height h */
    Ly.L0 = B.h0; Ly.L1 = B.h1; Ly.Lc = (B.h0 + B.h1) / 2; Ly.smin = 0.72; Ly.sminc = 0.72;
    Ly.Dlo = 0;   r.nh = layer_max(&Ly, g_maxlev, g_tol);
    Ly.Dlo = Dlo; r.ndh = (Dlo > 0) ? layer_max(&Ly, g_maxlev, g_tol) : r.nh;
    Ly.L0 = B.k0; Ly.L1 = B.k1; Ly.Lc = (B.k0 + B.k1) / 2;
    Ly.Dlo = 0;   r.nk = layer_max(&Ly, g_maxlev, g_tol);
    Ly.Dlo = Dlo; r.ndk = (Dlo > 0) ? layer_max(&Ly, g_maxlev, g_tol) : r.nk;
    /* p+q layer at height H, squared distances >= b */
    Ly.L0 = H0; Ly.L1 = H1; Ly.Lc = (H0 + H1) / 2; Ly.smin = B.b0; Ly.sminc = bc; Ly.Dlo = 0;
    r.nb = layer_max(&Ly, g_maxlev, g_tol);
    if (r.nh == -INFINITY || r.nk == -INFINITY || r.nb == -INFINITY ||
        (r.ndh == -INFINITY && r.ndk == -INFINITY)) {
        r.feasible = 0; r.total = -INFINITY; return r;   /* no admissible shift: no crystal */
    }
    /* at least one of p, q satisfies 4 s_z >= D */
    double pair1 = (r.ndh == -INFINITY) ? -INFINITY : up(r.ndh + r.nk);
    double pair2 = (r.ndk == -INFINITY) ? -INFINITY : up(r.nh + r.ndk);
    double pair = pair1 > pair2 ? pair1 : pair2;
    r.total = up(up(up(C0 + far) + pair) + up(2.0 * r.nb));
    return r;
}

/* ---------- cover ---------- */
static long long n_box = 0, n_excl = 0, n_empty = 0, n_fail = 0, n_noshift = 0;
static double max_excl = -INFINITY;
static int max_depth_seen = 0;
static int MAXDEPTH = 60;
static int g_stop_at_fail = 0;

static double width_w(const Box *B, int d) {
    switch (d) {
        case 0: return B->a1 - B->a0;
        case 1: return B->b1 - B->b0;
        case 2: return 2 * (B->m1 - B->m0);
        case 3: return 2 * (B->h1 - B->h0);
        default: return 2 * (B->k1 - B->k0);
    }
}
static void split(const Box *B, Box *L, Box *R) {
    int best = 0; double bw = -1;
    for (int d = 0; d < 5; d++) { double w = width_w(B, d); if (w > bw) { bw = w; best = d; } }
    *L = *B; *R = *B;
    switch (best) {
        case 0: { double c = (B->a0 + B->a1) / 2; L->a1 = c; R->a0 = c; break; }
        case 1: { double c = (B->b0 + B->b1) / 2; L->b1 = c; R->b0 = c; break; }
        case 2: { double c = (B->m0 + B->m1) / 2; L->m1 = c; R->m0 = c; break; }
        case 3: { double c = (B->h0 + B->h1) / 2; L->h1 = c; R->h0 = c; break; }
        default: { double c = (B->k0 + B->k1) / 2; L->k1 = c; R->k0 = c; break; }
    }
}
static void cover(Box B, int depth) {
    n_box++;
    if (depth > max_depth_seen) max_depth_seen = depth;
    Box Bp = B; double H0, H1, Dlo;
    if (!prune(&Bp, &H0, &H1, &Dlo)) { n_empty++; return; }
    int lev = 3 + depth / 8; if (lev > 9) lev = 9;
    /* pass 1: coarse shift refinement; pass 2 only if pass 1 does not decide */
    g_maxlev = lev < 6 ? lev : 6; g_tol = 0.03;
    Bound r = box_bound(B);
    if (!r.feasible) { n_noshift++; return; }
    if (!(r.total < THRESH - 1e-9) && lev > 0) {
        g_maxlev = lev; g_tol = 0.003;
        r = box_bound(B);
        if (!r.feasible) { n_noshift++; return; }
    }
    if (r.total < THRESH - 1e-9) { n_excl++; if (r.total > max_excl) max_excl = r.total; return; }
    if (depth >= MAXDEPTH) {
        n_fail++;
        printf("FAIL %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g total %.6f\n",
               B.a0, B.a1, B.b0, B.b1, B.m0, B.m1, B.h0, B.h1, B.k0, B.k1, r.total);
        fflush(stdout);
        if (g_stop_at_fail) exit(3);
        return;
    }
    Box L, R; split(&B, &L, &R);
    cover(L, depth + 1); cover(R, depth + 1);
}

/* initial box: dyadic, contains the region */
static Box init_box(void) {
    Box B = {0.71875, 2.0, 0.71875, 2.0, 0.0, 1.0, 0.0, 0.5625, 0.0, 1.3125};
    return B;
}

int main(int argc, char **argv) {
    if (argc >= 2 && !strcmp(argv[1], "point")) {
        double a = atof(argv[2]), b = atof(argv[3]), m = atof(argv[4]), h = atof(argv[5]), k = atof(argv[6]);
        double e = atof(argv[7]);
        int lev = argc > 8 ? atoi(argv[8]) : 9;
        g_maxlev = lev;
        g_debug = 1;
        Box B = {a - e, a + e, b - e, b + e, m - e, m + e, h - e, h + e, k - e, k + e};
        if (B.m0 < 0) B.m0 = 0;
        if (B.h0 < 0) B.h0 = 0;
        Bound r = box_bound(B);
        printf("halfwidth %g lev %d feasible %d total %.9f C0 %.9f far %.9f Mh %.9f MDh %.9f Mk %.9f MDk %.9f Mb %.9f cells %lld\n",
               e, lev, r.feasible, r.total, r.C0, r.far, r.nh, r.ndh, r.nk, r.ndk, r.nb, n_cells);
        return 0;
    }
    if (argc >= 14 && !strcmp(argv[1], "box")) {   /* cover one given box (controls) */
        Box B = {atof(argv[2]), atof(argv[3]), atof(argv[4]), atof(argv[5]), atof(argv[6]),
                 atof(argv[7]), atof(argv[8]), atof(argv[9]), atof(argv[10]), atof(argv[11])};
        MAXDEPTH = atoi(argv[12]); THRESH = atof(argv[13]);
        g_stop_at_fail = 1;      /* report the first unresolved box and stop */
        clock_t t0 = clock();
        cover(B, 0);
        printf("BOX boxes %lld excluded %lld empty %lld noshift %lld fail %lld max_excluded_total %.9f maxdepth %d cells %lld cpu %.1f s\n",
               n_box, n_excl, n_empty, n_noshift, n_fail, max_excl, max_depth_seen, n_cells,
               (double)(clock() - t0) / CLOCKS_PER_SEC);
        return 0;
    }
    if (argc >= 6 && !strcmp(argv[1], "cover")) {
        int nproc = atoi(argv[2]), rank = atoi(argv[3]), d0 = atoi(argv[4]);
        MAXDEPTH = atoi(argv[5]);
        if (argc > 6) THRESH = atof(argv[6]);
        clock_t t0 = clock();
        /* enumerate the 2^d0 boxes of the initial bisection tree; take those with index % nproc == rank */
        Box *st = malloc(sizeof(Box) * (1 << (d0 + 1)));
        int *dep = malloc(sizeof(int) * (1 << (d0 + 1)));
        long long idx = 0;
        int sp = 0; st[sp] = init_box(); dep[sp++] = 0;
        while (sp > 0) {
            Box B = st[--sp]; int d = dep[sp];
            if (d == d0) {
                if ((unsigned long long)((idx * 2654435761ULL) & 0xffffffffULL) % nproc == (unsigned long long)rank)
                    cover(B, d0);
                idx++;
                continue;
            }
            Box L, R; split(&B, &L, &R);
            st[sp] = R; dep[sp++] = d + 1;
            st[sp] = L; dep[sp++] = d + 1;
        }
        printf("RANK %d/%d init_depth %d boxes %lld excluded %lld empty %lld noshift %lld fail %lld max_excluded_total %.9f maxdepth %d cells %lld cpu %.1f s\n",
               rank, nproc, d0, n_box, n_excl, n_empty, n_noshift, n_fail, max_excl, max_depth_seen,
               n_cells, (double)(clock() - t0) / CLOCKS_PER_SEC);
        return n_fail ? 1 : 0;
    }
    fprintf(stderr, "usage: smallgap point a b m h hp halfwidth [lev] | cover NPROC RANK INITDEPTH MAXDEPTH [T]\n");
    return 2;
}
