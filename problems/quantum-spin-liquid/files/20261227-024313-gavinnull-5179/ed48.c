/* Exact diagonalization of the spin-1/2 J1-J2 Heisenberg model on a 4 x LX cylinder:
   y periodic with length 4, x open with length LX (LX <= 8), site i = y + 4x, S = sigma/2.
   Bonds (each unordered pair once): (x,y)-(x,y+1 mod 4) and (x,y)-(x+1,y) with J1 = 1,
   (x,y)-(x+1,y+1 mod 4) and (x,y)-(x+1,y-1 mod 4) with J2 = g.
   Symmetry sectors at fixed number of up spins NUP:
     A-type: one-dimensional irreps of D4 (translation T_y, reflection R_y: y -> -y),
             times R_x (x -> LX-1-x), times spin flip F (only if NUP = N/2).
             characters sT, sRy, sRx, sF in {+1,-1}.
     E-type: the two-dimensional irrep of D4 (k_y = +-pi/2), handled in the abelian subgroup
             {T_y^2, R_y}, with T_y^2 = -1 and R_y = sRy; times R_x, F. Each E multiplet
             appears once for either choice of sRy.
   Off-diagonal matrix stored once (CSR, uint32 column + uint8 code), H = H1 + g H2.
   Eigenvalues by plain Lanczos (no reorthogonalization); alpha/beta written to a file.
   Usage: ed48 LX NUP A sT sRy sRx sF | E sRy sRx sF  -- maxit nev tol seed out_prefix g1 [g2 ...]
   (sF is ignored, use 0, when NUP != N/2). Env DUPBOND=1 adds bond (0,1) a second time
   (negative control).                                                                         */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>

static int LX, N, NUP, USEF;
static uint32_t FULL;
static int NB; static uint32_t BM[300]; static int BT[300];
static int NG; static int GT[64], GRY[64], GRX[64], GF[64], GCH[64];

static void die(const char *m) { fprintf(stderr, "error: %s\n", m); exit(1); }

static inline uint32_t opT(uint32_t s) { return ((s << 1) & 0xEEEEEEEEu) | ((s >> 3) & 0x11111111u); }
static inline uint32_t opRy(uint32_t s) { return (s & 0x55555555u) | ((s & 0x22222222u) << 2) | ((s & 0x88888888u) >> 2); }
static inline uint32_t opRx(uint32_t s) {
    s = ((s & 0x0F0F0F0Fu) << 4) | ((s >> 4) & 0x0F0F0F0Fu);
    s = __builtin_bswap32(s);
    return LX == 8 ? s : s >> (4 * (8 - LX));
}
static inline uint32_t gapply(int k, uint32_t s) {
    if (GRY[k]) s = opRy(s);
    for (int t = 0; t < GT[k]; t++) s = opT(s);
    if (GRX[k]) s = opRx(s);
    if (GF[k]) s ^= FULL;
    return s;
}
/* smallest image m of s and character of an element u with u s = m; *amb set if the
   minimum is reached by elements with different characters (then the orbit is absent). */
static inline uint32_t rep_of(uint32_t s, int *chi, int *amb) {
    uint32_t m = s; int c = 1, a = 0;
    for (int k = 1; k < NG; k++) {
        uint32_t u = gapply(k, s);
        if (u < m) { m = u; c = GCH[k]; a = 0; }
        else if (u == m && GCH[k] != c) a = 1;
    }
    *chi = c; *amb = a; return m;
}
/* norm factor n = sum of characters over the stabilizer; 0 if s is not a representative */
static inline int norm_of(uint32_t s) {
    int n = 0;
    for (int k = 0; k < NG; k++) {
        uint32_t u = gapply(k, s);
        if (u < s) return 0;
        if (u == s) n += GCH[k];
    }
    return n > 0 ? n : 0;
}

static void make_bonds(void) {
    NB = 0;
    for (int x = 0; x < LX; x++) for (int y = 0; y < 4; y++) {
        int i = y + 4 * x;
        int nb[4][2] = {{(y + 1) % 4 + 4 * x, 0}, {-1, 0}, {-1, 1}, {-1, 1}};
        if (x + 1 < LX) { nb[1][0] = y + 4 * (x + 1); nb[2][0] = (y + 1) % 4 + 4 * (x + 1); nb[3][0] = (y + 3) % 4 + 4 * (x + 1); }
        for (int q = 0; q < 4; q++) if (nb[q][0] >= 0) {
            uint32_t m = (1u << i) | (1u << nb[q][0]);
            for (int b = 0; b < NB; b++) if (BM[b] == m) die("duplicate pair");
            BM[NB] = m; BT[NB] = nb[q][1]; NB++;
        }
    }
    if (getenv("DUPBOND") && atoi(getenv("DUPBOND"))) { BM[NB] = 3u; BT[NB] = 0; NB++; }
}

static int popc(uint32_t x) { return __builtin_popcount(x); }
static double urand(uint64_t i, uint64_t seed) {
    uint64_t z = i * 0x9E3779B97F4A7C15ull + seed * 0xD1B54A32D192ED03ull + 0x632BE59BD9B4E019ull;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull; z = (z ^ (z >> 27)) * 0x94D049BB133111EBull; z ^= z >> 31;
    return (double)(z >> 11) / 9007199254740992.0 * 2.0 - 1.0;
}
/* number of eigenvalues of tridiagonal (a,b) below x */
static int sturm(const double *a, const double *b, int m, double x) {
    int c = 0; double q = a[0] - x;
    if (q < 0) c++;
    for (int i = 1; i < m; i++) {
        if (fabs(q) < 1e-300) q = 1e-300;
        q = a[i] - x - b[i - 1] * b[i - 1] / q;
        if (q < 0) c++;
    }
    return c;
}
static void low_eigs(const double *a, const double *b, int m, int k, double *ev) {
    double lo = 1e300, hi = -1e300;
    for (int i = 0; i < m; i++) {
        double r = (i > 0 ? fabs(b[i - 1]) : 0) + (i < m - 1 ? fabs(b[i]) : 0);
        if (a[i] - r < lo) lo = a[i] - r;
        if (a[i] + r > hi) hi = a[i] + r;
    }
    for (int j = 0; j < k && j < m; j++) {
        double l = lo, h = hi;
        for (int it = 0; it < 200 && h - l > 1e-15 * (fabs(l) + fabs(h) + 1e-300); it++) {
            double mid = 0.5 * (l + h);
            if (sturm(a, b, m, mid) > j) h = mid; else l = mid;
        }
        ev[j] = 0.5 * (l + h);
    }
}

int main(int argc, char **argv) {
    if (argc < 4) die("usage");
    LX = atoi(argv[1]); NUP = atoi(argv[2]); N = 4 * LX;
    if (LX < 2 || LX > 8) die("LX");
    FULL = N == 32 ? 0xFFFFFFFFu : ((1u << N) - 1u);
    USEF = (2 * NUP == N);
    int ai = 3, typeE = 0, sT = 1, sRy, sRx, sF;
    if (!strcmp(argv[ai], "A")) { sT = atoi(argv[ai + 1]); sRy = atoi(argv[ai + 2]); sRx = atoi(argv[ai + 3]); sF = atoi(argv[ai + 4]); ai += 5; }
    else if (!strcmp(argv[ai], "E")) { typeE = 1; sRy = atoi(argv[ai + 1]); sRx = atoi(argv[ai + 2]); sF = atoi(argv[ai + 3]); ai += 4; }
    else die("sector type");
    if (strcmp(argv[ai], "--")) die("expected --"); ai++;
    int maxit = atoi(argv[ai]), nev = atoi(argv[ai + 1]); double tol = atof(argv[ai + 2]);
    uint64_t seed = strtoull(argv[ai + 3], 0, 10); const char *outp = argv[ai + 4]; ai += 5;
    int ngv = argc - ai; if (ngv < 1) die("no g");

    NG = 0;
    for (int ry = 0; ry < 2; ry++) for (int t = 0; t < 4; t++) for (int rx = 0; rx < 2; rx++) for (int f = 0; f < (USEF ? 2 : 1); f++) {
        if (typeE && (t & 1)) continue;
        int ch = (ry ? sRy : 1) * (rx ? sRx : 1) * (f ? sF : 1);
        ch *= typeE ? (t == 2 ? -1 : 1) : ((t & 1) ? sT : 1);
        GT[NG] = t; GRY[NG] = ry; GRX[NG] = rx; GF[NG] = f; GCH[NG] = ch; NG++;
    }
    /* element 0 must be the identity */
    if (GT[0] || GRY[0] || GRX[0] || GF[0]) die("identity");
    make_bonds();
    int nJ1 = 0; for (int b = 0; b < NB; b++) nJ1 += BT[b] == 0;
    printf("# 4x%d cylinder N=%d NUP=%d bonds=%d (J1 %d, J2 %d) group=%d sector=%s sT=%d sRy=%d sRx=%d sF=%d threads=%d\n",
           LX, N, NUP, NB, nJ1, NB - nJ1, NG, typeE ? "E" : "A", typeE ? 0 : sT, sRy, sRx, USEF ? sF : 0, omp_get_max_threads());
    fflush(stdout);
    double t0 = omp_get_wtime();

    /* basis: split into high part (nhigh bits) and low part (nlow bits) */
    int nlow = N < 16 ? N : 16, nhigh = N - nlow;
    uint32_t H = 1u << nhigh;
    uint32_t *lowl[17]; int lown[17];
    for (int p = 0; p <= nlow; p++) { lown[p] = 0; lowl[p] = malloc(sizeof(uint32_t) * 13000); }
    for (uint32_t l = 0; l < (1u << nlow); l++) { int p = popc(l); lowl[p][lown[p]++] = l; }
    int64_t *cnt = calloc(H + 1, sizeof(int64_t));
    #pragma omp parallel for schedule(dynamic, 16)
    for (int64_t h = 0; h < (int64_t)H; h++) {
        int need = NUP - popc((uint32_t)h); int64_t c = 0;
        if (need >= 0 && need <= nlow)
            for (int q = 0; q < lown[need]; q++) if (norm_of(((uint32_t)h << nlow) | lowl[need][q])) c++;
        cnt[h + 1] = c;
    }
    for (uint32_t h = 0; h < H; h++) cnt[h + 1] += cnt[h];
    int64_t D = cnt[H];
    uint32_t *reps = malloc(sizeof(uint32_t) * (D + 1)); uint8_t *nrm = malloc(D + 1);
    #pragma omp parallel for schedule(dynamic, 16)
    for (int64_t h = 0; h < (int64_t)H; h++) {
        int need = NUP - popc((uint32_t)h); int64_t c = cnt[h];
        if (need >= 0 && need <= nlow)
            for (int q = 0; q < lown[need]; q++) {
                uint32_t s = ((uint32_t)h << nlow) | lowl[need][q]; int n = norm_of(s);
                if (n) { reps[c] = s; nrm[c] = (uint8_t)n; c++; }
            }
    }
    printf("# dim=%lld basis %.1fs\n", (long long)D, omp_get_wtime() - t0); fflush(stdout);
    if (D == 0) return 0;

    /* rows: number of antiparallel bonds */
    int64_t *rp = malloc(sizeof(int64_t) * (D + 1)); rp[0] = 0;
    #pragma omp parallel for schedule(static)
    for (int64_t r = 0; r < D; r++) { int c = 0; for (int b = 0; b < NB; b++) c += popc(reps[r] & BM[b]) == 1; rp[r + 1] = c; }
    for (int64_t r = 0; r < D; r++) rp[r + 1] += rp[r];
    int64_t nnz = rp[D];
    uint32_t *col = malloc(sizeof(uint32_t) * nnz); uint8_t *code = malloc(nnz);
    double *d1 = malloc(sizeof(double) * D), *d2 = malloc(sizeof(double) * D);
    if (!col || !code || !d1 || !d2) die("memory");
    int64_t missing = 0;
    #pragma omp parallel for schedule(dynamic, 4096) reduction(+:missing)
    for (int64_t r = 0; r < D; r++) {
        uint32_t s = reps[r]; double a1 = 0, a2 = 0; int64_t k = rp[r];
        int lr = __builtin_ctz(nrm[r]);
        for (int b = 0; b < NB; b++) {
            if (popc(s & BM[b]) == 1) {
                if (BT[b]) a2 -= 0.25; else a1 -= 0.25;
                int chi, amb; uint32_t m = rep_of(s ^ BM[b], &chi, &amb);
                int64_t idx = -1;
                if (!amb) {
                    uint32_t hh = m >> nlow; int64_t lo = cnt[hh], hi = cnt[hh + 1] - 1;
                    while (lo <= hi) { int64_t mid = (lo + hi) >> 1; if (reps[mid] < m) lo = mid + 1; else if (reps[mid] > m) hi = mid - 1; else { idx = mid; break; } }
                }
                if (idx < 0) { col[k] = (uint32_t)r; code[k] = 255; missing++; }
                else { col[k] = (uint32_t)idx; code[k] = (uint8_t)((BT[b] << 7) | ((chi < 0) << 6) | (__builtin_ctz(nrm[idx]) * 6 + lr)); }
                k++;
            } else { if (BT[b]) a2 += 0.25; else a1 += 0.25; }
        }
        d1[r] = a1; d2[r] = a2;
    }
    printf("# nnz=%lld (absent targets %lld) matrix %.1fs\n", (long long)nnz, (long long)missing, omp_get_wtime() - t0); fflush(stdout);

    double *v = malloc(sizeof(double) * D), *w = malloc(sizeof(double) * D), *u = malloc(sizeof(double) * D);
    double *al = malloc(sizeof(double) * (maxit + 1)), *be = malloc(sizeof(double) * (maxit + 1));
    double *ev = malloc(sizeof(double) * (nev + 8)), *evo = malloc(sizeof(double) * (nev + 8));
    for (int gi = 0; gi < ngv; gi++) {
        double g = atof(argv[ai + gi]); double val[256];
        for (int c = 0; c < 256; c++) {
            if (c == 255) { val[c] = 0; continue; }
            int typ = c >> 7, neg = (c >> 6) & 1, li = (c & 63) / 6, lr = (c & 63) % 6;
            val[c] = (typ ? g : 1.0) * 0.5 * (neg ? -1.0 : 1.0) * sqrt((double)(1 << li) / (double)(1 << lr));
        }
        double tg = omp_get_wtime(), nrm0 = 0;
        #pragma omp parallel for reduction(+:nrm0)
        for (int64_t i = 0; i < D; i++) { v[i] = urand(i, seed); u[i] = 0; nrm0 += v[i] * v[i]; }
        nrm0 = 1.0 / sqrt(nrm0);
        #pragma omp parallel for
        for (int64_t i = 0; i < D; i++) v[i] *= nrm0;
        double bprev = 0; int m = 0, stable = 0, nconv = nev; for (int j = 0; j < nev + 8; j++) evo[j] = 1e300;
        for (int j = 0; j < maxit; j++) {
            double a = 0;
            #pragma omp parallel for schedule(dynamic, 8192) reduction(+:a)
            for (int64_t r = 0; r < D; r++) {
                double s = (d1[r] + g * d2[r]) * v[r];
                for (int64_t k = rp[r]; k < rp[r + 1]; k++) s += val[code[k]] * v[col[k]];
                s -= bprev * u[r];
                w[r] = s; a += v[r] * s;
            }
            double bb = 0;
            #pragma omp parallel for reduction(+:bb)
            for (int64_t r = 0; r < D; r++) { w[r] -= a * v[r]; bb += w[r] * w[r]; }
            bb = sqrt(bb); al[j] = a; be[j] = bb; m = j + 1;
            if (bb < 1e-10) break;   /* invariant subspace reached (small sectors) */
            double ib = 1.0 / bb;
            #pragma omp parallel for
            for (int64_t r = 0; r < D; r++) { u[r] = v[r]; v[r] = w[r] * ib; }
            bprev = bb;
            if (m >= 20 && m % 10 == 0) {
                /* lowest distinct Ritz values (copies closer than 1e-9 counted once) */
                int kk = nev + 6 < m ? nev + 6 : m; low_eigs(al, be, m, kk, ev);
                int nd = 0; double dist[64];
                for (int q = 0; q < kk && nd < nev; q++) if (nd == 0 || ev[q] - dist[nd - 1] > 1e-9) dist[nd++] = ev[q];
                double ch = 0; for (int q = 0; q < nd; q++) { double dd = fabs(dist[q] - evo[q]); if (dd > ch) ch = dd; evo[q] = dist[q]; }
                nconv = nd;
                stable = (nd == nev && ch < tol) ? stable + 1 : 0;
                if (stable >= 3) break;
            }
        }
        char fn[512]; snprintf(fn, sizeof fn, "%s_g%.12f.ab", outp, g);
        FILE *f = fopen(fn, "w");
        fprintf(f, "# LX=%d NUP=%d %s sT=%d sRy=%d sRx=%d sF=%d g=%.15f dim=%lld m=%d seed=%llu\n", LX, NUP, typeE ? "E" : "A", typeE ? 0 : sT, sRy, sRx, USEF ? sF : 0, g, (long long)D, m, (unsigned long long)seed);
        for (int j = 0; j < m; j++) fprintf(f, "%.17e %.17e\n", al[j], be[j]);
        fclose(f);
        printf("g=%.12f m=%d stable=%d t=%.1fs E:", g, m, stable, omp_get_wtime() - tg);
        for (int q = 0; q < nconv; q++) printf(" %.13f", evo[q]);
        printf("\n"); fflush(stdout);
    }
    return 0;
}
