"""Rigorous Brillouin-zone check  A(k) = P(k) - c' G(k) >= 0  outside the ball |k| <= KMIN.

Covers the wedge region T x [0, pi/(2h)], T = triangle Gamma(0,0), K(4pi/3a,0), M(pi/a, pi/(sqrt3 a)),
by an octree of axis-parallel boxes. A box passes if every vertex has a certified lower bound
lambda_min(A(k_v)) >= err = sum_i h_i^2/2 * B_i, B_i >= sup ||d^2 A / dk_i^2|| (trilinear interpolation).
Vertex bounds: Arb evaluation of A(k_v) and an Arb LDL^T of the 12x12 real form of A - tau I.
"""
import sys, os, time, json, math
import numpy as np
from multiprocessing import Pool
from flint import arb, acb, arb_mat, acb_mat, ctx
from rig import *

JF = sys.argv[1]; RFIX = float(sys.argv[2]); CP = arb(sys.argv[3]); KMIN = float(sys.argv[4])
NPROC = int(os.environ.get('NPROC', '16'))
delta, rho, fam, orbits = family(JF, RFIX)
AA = [(b, X, M) for (b, X, M, kd) in fam if b[2] % 2 == 0]
AB = [(b, X, M) for (b, X, M, kd) in fam if b[2] % 2 == 1]
isnn = lambda b: qfrac(*b) < Fr(1)
IDX6 = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]

def m6(M):
    return [M[i][j] for (i, j) in IDX6]
MAA6 = arb_mat([m6(M) for (_, _, M) in AA])
MAB6 = acb_mat([[acb(v) for v in m6(M)] for (_, _, M) in AB])
SAB6 = [sum((M[i][j] for (_, _, M) in AB), arb(0)) for (i, j) in IDX6]
nnAA = [n for n, (b, _, _) in enumerate(AA) if isnn(b)]
nnAB = [n for n, (b, _, _) in enumerate(AB) if isnn(b)]
assert len(nnAA) == 6 and len(nnAB) == 6

# float copies
XAAf = np.array([[float(x.mid()) for x in X] for (_, X, _) in AA]); XABf = np.array([[float(x.mid()) for x in X] for (_, X, _) in AB])
MAAf = np.array([[[float(M[i][j].mid()) for j in range(3)] for i in range(3)] for (_, _, M) in AA])
MABf = np.array([[[float(M[i][j].mid()) for j in range(3)] for i in range(3)] for (_, _, M) in AB])
cpf = float(CP.mid())

def fro(M):
    return sum((M[i][j] * M[i][j] for i in range(3) for j in range(3)), arb(0)).sqrt()
B = []
for i in range(3):
    s = sum((X[i] * X[i] * fro(M) for (_, X, M) in AA + AB), arb(0))
    s += CP * sum((AA[n][1][i] * AA[n][1][i] for n in nnAA), arb(0)) + CP * sum((AB[n][1][i] * AB[n][1][i] for n in nnAB), arb(0))
    B.append(float(s.upper()) * (1 + 1e-12))

def sym3(v):
    return [[v[0], v[3], v[4]], [v[3], v[1], v[5]], [v[4], v[5], v[2]]]

def A_float(k):
    k = np.asarray(k)
    c = 1 - np.cos(XAAf @ k); ph = np.exp(1j * (XABf @ k))
    D = np.einsum('b,bij->ij', c, MAAf) + MABf.sum(0); C = np.einsum('b,bij->ij', ph, MABf)
    Dg = (c[nnAA].sum() + 6) * np.eye(3); Cg = ph[nnAB].sum() * np.eye(3)
    D = D - cpf * Dg; C = C - cpf * Cg
    return np.block([[D, -C], [-C.conj().T, D]])

def A_arb(k):
    ka = [arb(float(x)) for x in k]
    cAA = []; cnn = arb(0)
    for n, (_, X, _) in enumerate(AA):
        th = ka[0] * X[0] + ka[1] * X[1] + ka[2] * X[2]
        v = 1 - th.cos(); cAA.append(v)
    phs = []
    for n, (_, X, _) in enumerate(AB):
        th = ka[0] * X[0] + ka[1] * X[1] + ka[2] * X[2]
        phs.append(acb(th.cos(), th.sin()))
    D6 = arb_mat([cAA]) * MAA6
    C6 = acb_mat([phs]) * MAB6
    D = sym3([D6[0, p] + SAB6[p] for p in range(6)])
    C = sym3([C6[0, p] for p in range(6)])
    dg = sum((cAA[n] for n in nnAA), arb(0)) + 6; cg = sum((phs[n] for n in nnAB), acb(0))
    for i in range(3):
        D[i][i] = D[i][i] - CP * dg
        C[i][i] = C[i][i] - CP * cg
    # Hermitian H = [[D, -C], [-C^*, D]] -> real 12x12 [[Re, -Im], [Im, Re]]
    Hm = [[None] * 6 for _ in range(6)]
    for i in range(3):
        for j in range(3):
            Hm[i][j] = acb(D[i][j]); Hm[i + 3][j + 3] = acb(D[i][j])
            Hm[i][j + 3] = -C[i][j]; Hm[i + 3][j] = -C[j][i].conjugate()
    Rm = [[arb(0)] * 12 for _ in range(12)]
    for i in range(6):
        for j in range(6):
            re, im = Hm[i][j].real, Hm[i][j].imag
            Rm[i][j] = re; Rm[i + 6][j + 6] = re; Rm[i][j + 6] = -im; Rm[i + 6][j] = im
    return Rm

def ldl_pd(Rm, tau):
    """True if Rm - tau I is certainly positive definite (all LDL pivots > 0)."""
    n = len(Rm)
    Mx = [[Rm[i][j] - (tau if i == j else 0) for j in range(n)] for i in range(n)]
    for j in range(n):
        d = Mx[j][j]
        if not d > 0:
            return False
        for i in range(j + 1, n):
            l = Mx[i][j] / d
            for kk in range(j + 1, i + 1):
                Mx[i][kk] = Mx[i][kk] - l * Mx[kk][j]
    return True

Kx = 4 * math.pi / (3 * float(A.mid())); My = math.pi / (math.sqrt(3) * float(A.mid())); KZ = math.pi / (2 * float(H.mid()))
TB = float((4 * arb.pi() / (S3 * A)).upper())     # sqrt3 x + y <= TB on T

def outside(bx):
    (x0, x1), (y0, y1), (z0, z1) = bx
    # certainly outside T (in-plane) if above the line y = x/sqrt3 or beyond sqrt3 x + y = TB
    if y0 > x1 / math.sqrt(3) * (1 + 1e-9) + 1e-12:
        return True
    if math.sqrt(3) * x0 * (1 - 1e-12) + y0 > TB * (1 + 1e-9):
        return True
    return False

def inside_ball(bx):
    far = math.sqrt(sum(max(abs(lo), abs(hi)) ** 2 for (lo, hi) in bx))
    return far * (1 + 1e-12) <= KMIN

def work(bx0):
    cache = {}
    stack = [(bx0, 0)]
    nbox = 0; nver = 0; fails = []; minslack = 1e9
    while stack:
        bx, dep = stack.pop()
        if outside(bx) or inside_ball(bx):
            continue
        nbox += 1
        h = [(hi - lo) / 2 for (lo, hi) in bx]
        err = sum(h[i] ** 2 / 2 * B[i] for i in range(3)) * (1 + 1e-9)
        verts = [(x, y, z) for x in bx[0] for y in bx[1] for z in bx[2]]
        lam = []
        for v in verts:
            if v not in cache:
                cache[v] = [float(np.linalg.eigvalsh(A_float(v))[0]), None]
            lam.append(cache[v][0])
        if min(lam) < err * 1.05 + 1e-12:
            if dep > 40:
                fails.append(bx); continue
            mids = [(lo + hi) / 2 for (lo, hi) in bx]
            for xs in ((bx[0][0], mids[0]), (mids[0], bx[0][1])):
                for ys in ((bx[1][0], mids[1]), (mids[1], bx[1][1])):
                    for zs in ((bx[2][0], mids[2]), (mids[2], bx[2][1])):
                        stack.append(((xs, ys, zs), dep + 1))
            continue
        ok = True
        for v in verts:
            ent = cache[v]
            if ent[1] is None or ent[1] < err:
                tau = ent[0] - 1e-7 * (1 + abs(ent[0]))
                if tau < err or not ldl_pd(A_arb(v), arb(tau)):
                    tau2 = max(err, ent[0] * 0.98)
                    if not ldl_pd(A_arb(v), arb(tau2)):
                        ok = False; break
                    tau = tau2
                ent[1] = tau; nver += 1
        if not ok:
            if dep > 40:
                fails.append(bx); continue
            mids = [(lo + hi) / 2 for (lo, hi) in bx]
            for xs in ((bx[0][0], mids[0]), (mids[0], bx[0][1])):
                for ys in ((bx[1][0], mids[1]), (mids[1], bx[1][1])):
                    for zs in ((bx[2][0], mids[2]), (mids[2], bx[2][1])):
                        stack.append(((xs, ys, zs), dep + 1))
            continue
        minslack = min(minslack, min(cache[v][1] for v in verts) - err)
    return nbox, nver, fails, minslack

if __name__ == '__main__':
    t0 = time.time()
    print('delta', delta, 'RFIX', RFIX, "c'", sys.argv[3], 'KMIN', KMIN, 'bonds', len(AA) + len(AB), 'B', ['%.1f' % x for x in B], flush=True)
    NX, NY, NZ = [int(x) for x in os.environ.get('ROOT', '16,8,8').split(',')]
    xs = np.linspace(0, Kx * (1 + 1e-9), NX + 1); ys = np.linspace(0, My * (1 + 1e-9), NY + 1); zs = np.linspace(0, KZ * (1 + 1e-9), NZ + 1)
    roots = [((float(xs[i]), float(xs[i + 1])), (float(ys[j]), float(ys[j + 1])), (float(zs[l]), float(zs[l + 1])))
             for i in range(NX) for j in range(NY) for l in range(NZ)]
    # pre-split boxes near the origin so that the work spreads over the pool
    changed = True
    while changed:
        changed = False; nr = []
        for bx in roots:
            dmin = math.sqrt(sum(lo ** 2 for (lo, hi) in bx)); size = max(hi - lo for (lo, hi) in bx)
            if dmin < 0.5 and size > 0.04 and not outside(bx) and not inside_ball(bx):
                mids = [(lo + hi) / 2 for (lo, hi) in bx]; changed = True
                for xs in ((bx[0][0], mids[0]), (mids[0], bx[0][1])):
                    for ys in ((bx[1][0], mids[1]), (mids[1], bx[1][1])):
                        for zs in ((bx[2][0], mids[2]), (mids[2], bx[2][1])):
                            nr.append((xs, ys, zs))
            elif not outside(bx) and not inside_ball(bx):
                nr.append(bx)
        roots = nr
    print('root boxes', len(roots), flush=True)
    roots.sort(key=lambda b: b[0][0] + b[1][0] + b[2][0])
    with Pool(NPROC) as pool:
        res = pool.map(work, roots, chunksize=1)
    nb = sum(r[0] for r in res); nv = sum(r[1] for r in res); fails = [f for r in res for f in r[2]]
    ms = min(r[3] for r in res)
    print('boxes checked', nb, 'vertices certified', nv, 'failures', len(fails), 'min slack %.4e' % ms, 'time %.0fs' % (time.time() - t0), flush=True)
    print('RESULT', 'PASS' if not fails else 'FAIL', flush=True)
    if fails:
        print(fails[:10])
