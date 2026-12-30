"""Rigorous (exact rational) bound for transferring R(sigma, tau) membership from the
exact FCC three-atom references (scale d = 0.971230848, exact sqrt 2) to the grid-rounded
references actually certified by 156d (p3cert.py: fcc_refs + ongrid, grid 2^-30).

If Y = Q[(I+S)B_e, (I+S)x_e,i + u_i] with ||S|| <= sig, |u_i - u_j| <= tau, then with
F = (B_e - B_r) B_r^{-1}-type error f >= ||F||, Y is in R(sig', tau') for the rounded
reference, where (see record, evidence 2)
  sig' <= sig + f (1 + sig),
  tau' <= tau + (1 + sig) (f (|x_1r| + |x_2r|) + |dx_1| + |dx_2|).
The reference construction below copies p3cert.py fcc_refs() / ongrid() verbatim
(numpy floats); everything after that is exact Fraction arithmetic.
Usage: python3 transfer_bound.py
"""
import math, itertools
from fractions import Fraction as Fr
import numpy as np

GRID = 2.0 ** 30
T = 0.971230848


def ongrid(a):
    return np.round(np.asarray(a, float) * GRID) / GRID


def fcc_refs(t):  # copied from 156d p3cert.py
    Bf = t * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]], float) / math.sqrt(2)
    out = []
    hnfs = []
    for a, d_, f in ((3, 1, 1), (1, 3, 1), (1, 1, 3)):
        for b in range(d_):
            for c in range(f):
                for e in range(f):
                    hnfs.append(np.array([[a, b, c], [0, d_, e], [0, 0, f]]))
    for Hm in hnfs:
        Bs = Hm @ Bf
        K = np.stack(np.meshgrid(*[np.arange(-3, 4)] * 3, indexing="ij"), -1).reshape(-1, 3)
        V = K @ Bs
        V = V[np.argsort(np.einsum("ij,ij->i", V, V), kind="stable")][1:]
        basis = []
        for v in V:
            M = np.array(basis + [v])
            if np.linalg.matrix_rank(M, tol=1e-9) == len(M):
                basis.append(v)
            if len(basis) == 3:
                break
        Bred = np.array(basis)
        Hinv = np.linalg.inv(Hm)
        gvec = None
        for m in range(3):
            e = np.zeros(3); e[m] = 1
            if np.any(np.abs((e @ Hinv) - np.round(e @ Hinv)) > 1e-9):
                gvec = Bf[m]; break
        X = np.array([0 * gvec, gvec, 2 * gvec])
        out.append(("fcc3-" + "".join(str(v) for v in Hm[np.triu_indices(3)]), Bred, X))
    return out


def sqrt_up(x):  # x Fraction >= 0
    s = 10 ** 30
    r = math.isqrt(x.numerator * s * s // x.denominator) + 1
    return Fr(r, s)


D = Fr("0.971230848")
S2LO = Fr(math.isqrt(2 * 10 ** 60), 10 ** 30)      # sqrt 2 in [S2LO, S2LO + 1e-30]
S2HI = S2LO + Fr(1, 10 ** 30)


def err_exact(vfloat):
    """|grid value - exact value| upper bound; exact value = D * n / sqrt2, n integer"""
    n = int(round(vfloat * math.sqrt(2) / T))
    g = Fr(float(ongrid(vfloat)))
    lo, hi = sorted((D * n / S2HI, D * n / S2LO))
    return max(abs(g - lo), abs(g - hi)), n


SIG = Fr("0.10019")   # >= every sigma radius used (rows of group b)
worst_s = worst_t = Fr(0)
for name, Bred, X in fcc_refs(T):
    Br = [[Fr(float(v)) for v in row] for row in ongrid(Bred)]
    xr = [[Fr(float(v)) for v in row] for row in ongrid(X)]
    dB = max(err_exact(v)[0] for v in Bred.ravel())
    dX = max(err_exact(v)[0] for v in X.ravel())
    det = (Br[0][0] * (Br[1][1] * Br[2][2] - Br[1][2] * Br[2][1])
           - Br[0][1] * (Br[1][0] * Br[2][2] - Br[1][2] * Br[2][0])
           + Br[0][2] * (Br[1][0] * Br[2][1] - Br[1][1] * Br[2][0]))
    cof = lambda r, c: (Br[(r + 1) % 3][(c + 1) % 3] * Br[(r + 2) % 3][(c + 2) % 3]
                        - Br[(r + 1) % 3][(c + 2) % 3] * Br[(r + 2) % 3][(c + 1) % 3])
    invF2 = sum(cof(r, c) ** 2 for r in range(3) for c in range(3)) / det ** 2
    f = 3 * dB * sqrt_up(invF2)                       # ||dB||_F ||B_r^-1||_F
    x1 = sqrt_up(sum(v * v for v in xr[1])); x2 = sqrt_up(sum(v * v for v in xr[2]))
    dx = sqrt_up(Fr(3)) * dX
    ds = f * (1 + SIG)
    dt = (1 + SIG) * (f * (x1 + x2) + 2 * dx)
    worst_s, worst_t = max(worst_s, ds), max(worst_t, dt)
    print('%-12s entry err B <= %.3e  X <= %.3e  ||B_r^-1||_F <= %.4f  f <= %.3e  dsig <= %.3e  dtau <= %.3e'
          % (name, dB, dX, float(sqrt_up(invF2)), f, ds, dt))
print('ALL 13: dsig <= %.3e, dtau <= %.3e ; both < 1e-6: %s' % (worst_s, worst_t, worst_s < Fr(1, 10 ** 6) and worst_t < Fr(1, 10 ** 6)))
