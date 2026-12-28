"""Rigorous small-k check (0 < |k| <= KMIN) and the k = 0 check, see proof Sec. 6.

With t = |k|, n = k/t and w_A = U/t - o/2, w_B = U/t + o/2 the scaled form of A = P - c'G is
  A^(k) = A0(n) + R,  |R| <= t^2 C2,   A0(n) = [[sum_all x^2 M, -i sum_AB x M], [i sum_AB x M, sum_AB M]] - c'(same, NN, M=I)
with x = n.X.  We certify lambda_min(A0(n)) >= KMIN^2 C2 for all n in the wedge 0<=phi<=30deg, theta in [0,90deg]
by bilinear interpolation on a (theta, phi) grid with second-derivative bound B_ang.
"""
import sys, os, math, time
import numpy as np
from flint import arb, acb, ctx
from rig import *
from bz import ldl_pd  # noqa  (bz builds the family on import; reuse its lists)
import bz

CP = bz.CP; KMIN = bz.KMIN; AA, AB, nnAA, nnAB = bz.AA, bz.AB, bz.nnAA, bz.nnAB
NT, NPH = [int(x) for x in os.environ.get('NANG', '240,80').split(',')]

def zero3():
    return [[arb(0)] * 3 for _ in range(3)]
# tensors: T[i][j] = sum_all X_i X_j M  (UU block = sum_ij n_i n_j T_ij), V[i] = sum_AB X_i M, S = sum_AB M
T = [[zero3() for _ in range(3)] for _ in range(3)]; V = [zero3() for _ in range(3)]; S = zero3()
TG = [[arb(0)] * 3 for _ in range(3)]; VG = [arb(0)] * 3
for lst, isab in ((AA, False), (AB, True)):
    for (b, X, M) in lst:
        for i in range(3):
            for j in range(3):
                Tij = X[i] * X[j]
                for p in range(3):
                    for q in range(3):
                        T[i][j][p][q] += Tij * M[p][q]
        if isab:
            for i in range(3):
                for p in range(3):
                    for q in range(3):
                        V[i][p][q] += X[i] * M[p][q]
            for p in range(3):
                for q in range(3):
                    S[p][q] += M[p][q]
for lst, nn, isab in ((AA, nnAA, False), (AB, nnAB, True)):
    for n in nn:
        X = lst[n][1]
        for i in range(3):
            for j in range(3):
                TG[i][j] += X[i] * X[j]
            if isab:
                VG[i] += X[i]

# remainder constant C2 and angular second-derivative bound
RF = arb(bz.RFIX)
ct = arb(1) / 2 + (arb(1) / 2 + arb(KMIN) * RF / 4) ** 2
C2 = arb(0); Bang = arb(0)
def rr(b):
    qf = qfrac(*b); return (arb(qf.numerator) / qf.denominator).sqrt()
for (b, X, M) in AB:
    r = rr(b); f = bz.fro(M)
    C2 += f * r * r * (r * r + 1) * ct; Bang += f * (4 * r * r + r)
for (b, X, M) in AA:
    r = rr(b); f = bz.fro(M)
    C2 += f * (r ** 4 / 12 + r * r / 4); Bang += f * 4 * r * r
for n in nnAB:
    r = rr(AB[n][0]); C2 += CP * r * r * (r * r + 1) * ct; Bang += CP * (4 * r * r + r)
for n in nnAA:
    r = rr(AA[n][0]); C2 += CP * (r ** 4 / 12 + r * r / 4); Bang += CP * 4 * r * r

def A0(nv):
    """12x12 real form of A0(n) (Arb), n given as 3 arb."""
    UU = [[sum((nv[i] * nv[j] * (T[i][j][p][q] - (CP * TG[i][j] if p == q else 0)) for i in range(3) for j in range(3)), arb(0))
           for q in range(3)] for p in range(3)]
    W = [[sum((nv[i] * (V[i][p][q] - (CP * VG[i] if p == q else 0)) for i in range(3)), arb(0)) for q in range(3)] for p in range(3)]
    OO = [[S[p][q] - (CP * 6 if p == q else 0) for q in range(3)] for p in range(3)]
    # Hermitian [[UU, -i W], [i W, OO]]  (W real symmetric)  -> real form [[Re, -Im], [Im, Re]]
    Re = [[UU[p][q] if (p < 3 and q < 3) else (OO[p - 3][q - 3] if (p >= 3 and q >= 3) else arb(0)) for q in range(6)] for p in range(6)]
    Im = [[arb(0)] * 6 for _ in range(6)]
    for p in range(3):
        for q in range(3):
            Im[p][q + 3] = -W[p][q]; Im[p + 3][q] = W[p][q]
    Rm = [[arb(0)] * 12 for _ in range(12)]
    for i in range(6):
        for j in range(6):
            Rm[i][j] = Re[i][j]; Rm[i + 6][j + 6] = Re[i][j]; Rm[i][j + 6] = -Im[i][j]; Rm[i + 6][j] = Im[i][j]
    return Rm

def A0_float(nv):
    Rm = A0([arb(x) for x in nv])
    return np.array([[float(x.mid()) for x in row] for row in Rm])

if __name__ == '__main__':
    t0 = time.time()
    need = arb(KMIN) ** 2 * C2
    print('KMIN', KMIN, 'C2 <=', C2.upper().str(6), 'need lambda_min(A0) >=', need.upper().str(6), 'B_ang <=', Bang.upper().str(6), flush=True)
    th = np.linspace(0, math.pi / 2 * (1 + 1e-9), NT + 1); ph = np.linspace(-1e-9, math.pi / 6 * (1 + 1e-9), NPH + 1)
    hth = float(np.max(np.diff(th))) / 2 * (1 + 1e-9); hph = float(np.max(np.diff(ph))) / 2 * (1 + 1e-9)
    err = Bang * (arb(hth) ** 2 / 2 + arb(hph) ** 2 / 2)
    thr = need + err
    print('interpolation error <=', err.upper().str(6), 'vertex threshold', thr.upper().str(6), flush=True)
    worst = 1e9; ok = True
    for a_ in th:
        for b_ in ph:
            ta, pa = arb(float(a_)), arb(float(b_))
            nv = [ta.sin() * pa.cos(), ta.sin() * pa.sin(), ta.cos()]
            Rm = A0(nv)
            lam = float(np.linalg.eigvalsh(np.array([[float(x.mid()) for x in row] for row in Rm]))[0])
            worst = min(worst, lam)
            if not ldl_pd(Rm, thr):
                ok = False; print('FAIL at', a_, b_, lam, flush=True)
    print('min float lambda_min(A0) on grid %.5f' % worst, 'grid', NT + 1, 'x', NPH + 1, flush=True)
    # k = 0: S - 6 c' I >= 0
    Sm = [[S[p][q] - (CP * 6 if p == q else 0) for q in range(3)] for p in range(3)]
    k0 = ldl_pd(Sm, arb(0))
    print('k=0 optical block PD:', k0, flush=True)
    print('RESULT', 'PASS' if (ok and k0) else 'FAIL', 'time %.0fs' % (time.time() - t0), flush=True)
