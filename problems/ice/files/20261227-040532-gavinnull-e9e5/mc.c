/* mc.c - Metropolis Monte Carlo of a rigid TIP4P-type water cluster in the classical canonical ensemble.
   Energy model identical to problems/ice/tools/water.py (no cutoff, full pair sums).
   Moves: one molecule at a time, uniform shift in a cube of half-width dr and rotation about O by a uniformly
   distributed angle in [-da, da] around a uniformly distributed axis (symmetric with respect to the Haar measure).
   usage: mc MODEL IN.xyz T SEED NEQUIL NSAMPLE NBLOCK NSNAP OUTPREFIX
   writes OUTPREFIX.blocks (one line per block: mean U, mean kept/new hydrogen bonds, max O distance from centre)
          OUTPREFIX.snap.xyz (NSNAP configurations taken evenly during sampling)
          summary on stdout */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAXN 400
#define RGAS 0.00831446262
#define COUL 1389.3526

static double Q, D, A12, C6;
static int N;
static double qt[MAXN][4];       /* orientation quaternions (w,x,y,z), body -> lab */
static double S[MAXN][4][3];     /* lab sites: O, H1, H2, M */
static double body[4][3];
static double chg[4];

static uint64_t rs[4];
static uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static uint64_t next64(void) {
    uint64_t r = rotl(rs[1] * 5, 7) * 9, t = rs[1] << 17;
    rs[2] ^= rs[0]; rs[3] ^= rs[1]; rs[1] ^= rs[2]; rs[0] ^= rs[3]; rs[2] ^= t; rs[3] = rotl(rs[3], 45);
    return r;
}
static double uni(void) { return (next64() >> 11) * 0x1.0p-53; }
static void seed(uint64_t s) {
    for (int i = 0; i < 4; i++) { s += 0x9e3779b97f4a7c15ULL; uint64_t z = s; z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL; z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL; rs[i] = z ^ (z >> 31); }
}

static void qrot(const double *q, const double *v, double *out) {
    double w = q[0], x = q[1], y = q[2], z = q[3];
    double R[3][3] = {{1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)},
                      {2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)},
                      {2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)}};
    for (int k = 0; k < 3; k++) out[k] = R[k][0] * v[0] + R[k][1] * v[1] + R[k][2] * v[2];
}
static void build(const double *o, const double *q, double s[4][3]) {
    for (int a = 0; a < 4; a++) { double v[3]; qrot(q, body[a], v); for (int k = 0; k < 3; k++) s[a][k] = o[k] + v[k]; }
}
static double pair(double a[4][3], double b[4][3]) {
    double dx = a[0][0] - b[0][0], dy = a[0][1] - b[0][1], dz = a[0][2] - b[0][2];
    double r2 = dx * dx + dy * dy + dz * dz, r6 = 1.0 / (r2 * r2 * r2), e = A12 * r6 * r6 - C6 * r6;
    for (int i = 1; i < 4; i++) for (int j = 1; j < 4; j++) {
        dx = a[i][0] - b[j][0]; dy = a[i][1] - b[j][1]; dz = a[i][2] - b[j][2];
        e += COUL * chg[i] * chg[j] / sqrt(dx * dx + dy * dy + dz * dz);
    }
    return e;
}
static double one(int i, double s[4][3]) { double e = 0; for (int j = 0; j < N; j++) if (j != i) e += pair(s, S[j]); return e; }
static double total(void) { double e = 0; for (int i = 0; i < N; i++) for (int j = 0; j < i; j++) e += pair(S[i], S[j]); return e; }

static void unit(double *v) { double n = sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]); for (int k = 0; k < 3; k++) v[k] /= n; }
static void mat2q(double R[3][3], double *q) {  /* R columns are body axes in lab frame */
    double t = R[0][0] + R[1][1] + R[2][2];
    if (t > 0) { double s = sqrt(t + 1) * 2; q[0] = s / 4; q[1] = (R[2][1] - R[1][2]) / s; q[2] = (R[0][2] - R[2][0]) / s; q[3] = (R[1][0] - R[0][1]) / s; }
    else if (R[0][0] > R[1][1] && R[0][0] > R[2][2]) { double s = sqrt(1 + R[0][0] - R[1][1] - R[2][2]) * 2; q[0] = (R[2][1] - R[1][2]) / s; q[1] = s / 4; q[2] = (R[0][1] + R[1][0]) / s; q[3] = (R[0][2] + R[2][0]) / s; }
    else if (R[1][1] > R[2][2]) { double s = sqrt(1 + R[1][1] - R[0][0] - R[2][2]) * 2; q[0] = (R[0][2] - R[2][0]) / s; q[1] = (R[0][1] + R[1][0]) / s; q[2] = s / 4; q[3] = (R[1][2] + R[2][1]) / s; }
    else { double s = sqrt(1 + R[2][2] - R[0][0] - R[1][1]) * 2; q[0] = (R[1][0] - R[0][1]) / s; q[1] = (R[0][2] + R[2][0]) / s; q[2] = (R[1][2] + R[2][1]) / s; q[3] = s / 4; }
    double n = sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]); for (int k = 0; k < 4; k++) q[k] /= n;
}

/* hydrogen bonds as in water.py: O-O < 3.5 and O-H...O angle > 150 degrees; bond id = donor*N + acceptor */
static int hbonds(int *list) {
    int n = 0; double c30 = cos(30 * M_PI / 180);
    for (int i = 0; i < N; i++) for (int h = 1; h <= 2; h++) for (int j = 0; j < N; j++) {
        if (i == j) continue;
        double d[3], u[3], v[3], r2 = 0;
        for (int k = 0; k < 3; k++) { d[k] = S[i][0][k] - S[j][0][k]; r2 += d[k] * d[k]; }
        if (r2 >= 3.5 * 3.5) continue;
        for (int k = 0; k < 3; k++) { u[k] = S[i][0][k] - S[i][h][k]; v[k] = S[j][0][k] - S[i][h][k]; }
        unit(u); unit(v);
        if (u[0] * v[0] + u[1] * v[1] + u[2] * v[2] < -c30) list[n++] = i * N + j;
    }
    return n;
}
static int cmpi(const void *a, const void *b) { return (*(int *)a > *(int *)b) - (*(int *)a < *(int *)b); }

static void writesnap(FILE *f, double e, double T, long sweep) {
    fprintf(f, "%d\nT=%g sweep=%ld U=%.6f\n", 3 * N, T, sweep, e);
    for (int i = 0; i < N; i++) for (int a = 0; a < 3; a++) fprintf(f, "%c %.10f %.10f %.10f\n", a ? 'H' : 'O', S[i][a][0], S[i][a][1], S[i][a][2]);
}

int main(int argc, char **argv) {
    if (argc != 10) { fprintf(stderr, "usage: mc MODEL IN.xyz T SEED NEQUIL NSAMPLE NBLOCK NSNAP OUTPREFIX\n"); return 1; }
    const char *model = argv[1];
    double T = atof(argv[3]);
    long neq = atol(argv[5]), nsam = atol(argv[6]); int nblock = atoi(argv[7]), nsnap = atoi(argv[8]);
    seed(strtoull(argv[4], 0, 10));
    double eps, sig;
    if (!strcmp(model, "tip4p")) { Q = 0.52; D = 0.15; A12 = 2510400.0; C6 = 2552.24; }
    else if (!strcmp(model, "tip4p-2005")) { Q = 0.5564; D = 0.1546; eps = 4 * 93.2 * RGAS; sig = 3.1589; A12 = eps * pow(sig, 12); C6 = eps * pow(sig, 6); }
    else if (!strcmp(model, "tip4p-ice")) { Q = 0.5897; D = 0.1577; eps = 4 * 106.1 * RGAS; sig = 3.1668; A12 = eps * pow(sig, 12); C6 = eps * pow(sig, 6); }
    else { fprintf(stderr, "unknown model\n"); return 1; }
    double OH = 0.9572, ang = 104.52 * M_PI / 180, c = OH * cos(ang / 2), s = OH * sin(ang / 2);
    double b0[4][3] = {{0, 0, 0}, {s, 0, c}, {-s, 0, c}, {0, 0, D}};
    memcpy(body, b0, sizeof body);
    chg[0] = 0; chg[1] = Q; chg[2] = Q; chg[3] = -2 * Q;

    FILE *f = fopen(argv[2], "r"); if (!f) { perror("input"); return 1; }
    int na; char line[512];
    if (fscanf(f, "%d", &na) != 1) return 1;
    fgets(line, sizeof line, f); fgets(line, sizeof line, f);
    N = na / 3; if (N > MAXN) return 1;
    double maxshift = 0;
    for (int i = 0; i < N; i++) {
        double p[3][3]; char el[8];
        for (int a = 0; a < 3; a++) if (fscanf(f, "%7s %lf %lf %lf", el, &p[a][0], &p[a][1], &p[a][2]) != 4) return 1;
        double u[3], v[3], z[3], x[3], y[3];
        for (int k = 0; k < 3; k++) { u[k] = p[1][k] - p[0][k]; v[k] = p[2][k] - p[0][k]; }
        unit(u); unit(v);
        for (int k = 0; k < 3; k++) { z[k] = u[k] + v[k]; x[k] = u[k] - v[k]; }
        unit(z); unit(x);
        y[0] = z[1] * x[2] - z[2] * x[1]; y[1] = z[2] * x[0] - z[0] * x[2]; y[2] = z[0] * x[1] - z[1] * x[0];
        double R[3][3]; for (int k = 0; k < 3; k++) { R[k][0] = x[k]; R[k][1] = y[k]; R[k][2] = z[k]; }
        mat2q(R, qt[i]);
        build(p[0], qt[i], S[i]);
        for (int a = 1; a < 3; a++) { double d2 = 0; for (int k = 0; k < 3; k++) d2 += (S[i][a][k] - p[a][k]) * (S[i][a][k] - p[a][k]); if (sqrt(d2) > maxshift) maxshift = sqrt(d2); }
    }
    fclose(f);
    double E0 = total(), E = E0, kT = RGAS * T;
    int *ref = malloc(sizeof(int) * 2 * N), *cur = malloc(sizeof(int) * 2 * N);
    int nref = hbonds(ref); qsort(ref, nref, sizeof(int), cmpi);
    printf("model %s N %d T %g E0 %.6f maxshift %.2e hbonds %d\n", model, N, T, E0, maxshift, nref);

    double dr = 0.02 * sqrt(T / 10.0), da = 0.06 * sqrt(T / 10.0);
    long acc = 0, tried = 0;
    char path[1024]; snprintf(path, sizeof path, "%s.blocks", argv[9]); FILE *fb = fopen(path, "w");
    snprintf(path, sizeof path, "%s.snap.xyz", argv[9]); FILE *fs = fopen(path, "w");
    long per = nsam / nblock, snapevery = nsnap ? nsam / nsnap : 0;
    double bsum = 0, bkept = 0, bnew = 0, bmax = 0; long bcnt = 0, hcnt = 0;
    double drift = 0;
    for (long sweep = 0; sweep < neq + nsam; sweep++) {
        for (int m = 0; m < N; m++) {
            int i = (int)(uni() * N);
            double o[3], q[4], ns[4][3], ax[3], r2;
            for (int k = 0; k < 3; k++) o[k] = S[i][0][k] + dr * (2 * uni() - 1);
            do { for (int k = 0; k < 3; k++) ax[k] = 2 * uni() - 1; r2 = ax[0] * ax[0] + ax[1] * ax[1] + ax[2] * ax[2]; } while (r2 > 1 || r2 < 1e-6);
            unit(ax);
            double th = da * (2 * uni() - 1), cw = cos(th / 2), sw = sin(th / 2);
            double dq[4] = {cw, sw * ax[0], sw * ax[1], sw * ax[2]}, *p = qt[i];
            q[0] = dq[0] * p[0] - dq[1] * p[1] - dq[2] * p[2] - dq[3] * p[3];
            q[1] = dq[0] * p[1] + dq[1] * p[0] + dq[2] * p[3] - dq[3] * p[2];
            q[2] = dq[0] * p[2] - dq[1] * p[3] + dq[2] * p[0] + dq[3] * p[1];
            q[3] = dq[0] * p[3] + dq[1] * p[2] - dq[2] * p[1] + dq[3] * p[0];
            double nq = sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]); for (int k = 0; k < 4; k++) q[k] /= nq;
            build(o, q, ns);
            double de = one(i, ns) - one(i, S[i]);
            tried++;
            if (de <= 0 || uni() < exp(-de / kT)) { memcpy(S[i], ns, sizeof ns); memcpy(qt[i], q, sizeof q); E += de; acc++; }
        }
        if (sweep < neq && (sweep + 1) % 100 == 0) {   /* adapt steps towards 40% acceptance during equilibration */
            double r = (double)acc / tried, f2 = r > 0.4 ? 1.05 : 0.95;
            dr *= f2; da *= f2; if (da > 1.0) da = 1.0; acc = tried = 0;
        }
        if (sweep == neq - 1) acc = tried = 0;
        if ((sweep + 1) % 1000 == 0) { double t = total(); if (fabs(t - E) > drift) drift = fabs(t - E); E = t; }
        if (sweep >= neq) {
            long k = sweep - neq;
            bsum += E; bcnt++;
            if (k % 20 == 0) {
                int nc = hbonds(cur), kept = 0;
                for (int a = 0; a < nc; a++) if (bsearch(&cur[a], ref, nref, sizeof(int), cmpi)) kept++;
                bkept += kept; bnew += nc - kept; hcnt++;
                double cm[3] = {0, 0, 0}; for (int a = 0; a < N; a++) for (int d = 0; d < 3; d++) cm[d] += S[a][0][d] / N;
                for (int a = 0; a < N; a++) { double d2 = 0; for (int d = 0; d < 3; d++) d2 += (S[a][0][d] - cm[d]) * (S[a][0][d] - cm[d]); if (sqrt(d2) > bmax) bmax = sqrt(d2); }
            }
            if (snapevery && (k + 1) % snapevery == 0) writesnap(fs, E, T, sweep + 1);
            if ((k + 1) % per == 0) {
                fprintf(fb, "%.6f %.3f %.3f %.3f\n", bsum / bcnt, bkept / hcnt, bnew / hcnt, bmax);
                bsum = bkept = bnew = bmax = 0; bcnt = hcnt = 0;
            }
        }
    }
    fclose(fb); fclose(fs);
    printf("dr %.5f da %.5f acceptance %.4f max_drift %.2e final_E %.6f\n", dr, da, (double)acc / tried, drift, E);
    return 0;
}
