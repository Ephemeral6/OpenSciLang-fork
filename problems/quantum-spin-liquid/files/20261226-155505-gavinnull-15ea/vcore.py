"""Independent core for checking qsl-sharp. GavinNull with Claude Opus 5.5, CC BY 4.0.
Written from the definitions only; imports nothing from other records.
Open 4x4 square, sites x+4y, bonds = pairs at squared distance 1 (J=1) or 2 (J=g).
B_r = S_u.S_v = P_r/2 - 1/4. M=0 sector (12870 states), basis sorted by DESCENDING mask.
"""

import csv
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla

EPS = Q(1, 10**8)
G = {0: Q(0), 10: Q(1, 2), 11: Q(11, 20)}  # key = 20 g


def d2(i, j):
    return (i % 4 - j % 4) ** 2 + (i // 4 - j // 4) ** 2


BONDS = [(i, j) for i, j in combinations(range(16), 2) if d2(i, j) in (1, 2)]
NB = len(BONDS)
EDGE = [d2(i, j) == 1 for i, j in BONDS]
assert NB == 42 and sum(EDGE) == 24


def need(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def up(x, s=10**45):
    return Q(-((-x * s) // 1), s)


def down(x, s=10**45):
    return Q((x * s) // 1, s)


def sqrtup(x, s=10**45):
    need(x >= 0, "sqrt")
    return Q(isqrt(x.numerator * s * s // x.denominator) + 1, s)


def read_csv(path):
    out = {k: {} for k in G}
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            k = 20 * Q(row["g"])
            need(k.denominator == 1 and int(k) in out, "g")
            p = tuple(sorted((int(row["i"]), int(row["j"]))))
            need(p not in out[int(k)], "dup")
            out[int(k)][p] = Q(row["SiSj"])
    for k in out:
        need(set(out[k]) == set(BONDS), "bond set")
    return {k: [out[k][b] for b in BONDS] for k in out}


def ref_weights(k):
    """Reference J_r as Fractions."""
    return [Q(1) if e else G[k] for e in EDGE]


class Lattice:
    def __init__(self):
        states = sorted((m for m in range(1 << 16) if bin(m).count("1") == 8), reverse=True)
        idx = {m: h for h, m in enumerate(states)}
        self.n = len(states)
        need(self.n == 12870, "dim")
        self.perm = np.empty((NB, self.n), dtype=np.int64)
        for r, (i, j) in enumerate(BONDS):
            mask = (1 << i) | (1 << j)
            self.perm[r] = [idx[m ^ mask] if bin(m & mask).count("1") == 1 else idx[m] for m in states]
        # every permutation is an involution
        for r in range(NB):
            need((self.perm[r][self.perm[r]] == np.arange(self.n)).all(), "involution")
        self.rows = np.tile(np.arange(self.n), NB)
        self.cols = self.perm.ravel()
        self.bid = np.repeat(np.arange(NB), self.n)
        neel = [sum(1 << s for s in range(16) if (s % 4 + s // 4) % 2 == t) for t in (0, 1)]
        self.seed = np.zeros(self.n)
        for m in neel:
            self.seed[idx[m]] = 1.0

    def H(self, a):
        """Float sparse H(a) = sum a_r (P_r/2 - 1/4)."""
        a = np.asarray(a, dtype=float)
        P = sp.csr_matrix((a[self.bid] / 2, (self.rows, self.cols)), shape=(self.n, self.n))
        return P - sp.identity(self.n, format="csr") * (a.sum() / 4)

    # ---- exact integer arithmetic on object arrays ----
    def Kop(self, aint, v):
        """sum_r aint_r (2 P_r - I) v ; with a = aint/D this equals 4 D H(a) v."""
        out = np.zeros(self.n, dtype=object)
        for r in range(NB):
            if aint[r]:
                out += aint[r] * (2 * v[self.perm[r]] - v)
        return out

    def pvals(self, v):
        """p_r = v . P_r v  (exact)."""
        return [int(np.dot(v, v[self.perm[r]])) for r in range(NB)]


def ints(x, scale):
    return np.array([int(round(float(t) * scale)) for t in x], dtype=object)


def cg_perp(Hm, rho, v0, b, rtol=1e-14):
    """Solve (H - rho) x = b on the complement of unit vector v0 (float)."""
    op = sla.LinearOperator(Hm.shape, matvec=lambda x: Hm @ x - rho * x + v0 * (v0 @ x), dtype=float)
    b = b - v0 * (v0 @ b)
    x, info = sla.cg(op, b, rtol=rtol, maxiter=5000)
    need(info == 0, "cg")
    return x - v0 * (v0 @ x)


class Ground:
    """Integer trial ground state with rigorous enclosure.

    aint/D are the weights. c_second is a proven lower bound for the second
    full-space energy of H(a) (with multiplicity). Then for the unit trial v0:
    sin(angle to true ground state) <= sqrt(var)/(c_second - rho) =: eta,
    0 <= rho - E0 <= var/(c_second - rho), |C0_r - C_r| <= eta.
    """

    def __init__(self, lat, aint, D, vfloat, c_second, bits=60, refine=0, Hm=None):
        self.lat, self.aint, self.D = lat, list(aint), D
        v = ints(vfloat / np.linalg.norm(vfloat), 2**bits)
        for it in range(refine + 1):
            n = int(np.dot(v, v))
            Kv = lat.Kop(self.aint, v)
            x = int(np.dot(v, Kv))
            y = int(np.dot(Kv, Kv))
            rho = Q(x, 4 * D * n)
            var = Q(n * y - x * x, 16 * D * D * n * n)
            if it == refine:
                break
            # residual (H - rho) v0 in float, then Newton correction
            res = (Kv * n - x * v)
            resf = np.array([float(Q(int(t), 4 * D * n)) for t in res]) / np.sqrt(float(n))
            v0 = np.array([float(t) for t in v]) / np.sqrt(float(n))
            corr = cg_perp(Hm, float(rho), v0, resf)
            scale = np.sqrt(float(n))
            v = v - np.array([int(round(float(t) * scale)) for t in corr], dtype=object)
        self.v, self.n, self.rho, self.var = v, n, rho, var
        gam = c_second - rho
        need(gam > 0, "no gap")
        self.gap_raw = gam
        self.eta = sqrtup(var / (gam * gam))
        self.dE = up(var / gam)  # rho - E0 in [0, dE]
        self.p = lat.pvals(v)
        self.C0 = [Q(2 * p - n, 4 * n) for p in self.p]
        self.vf = np.array([float(t) for t in v]) / np.sqrt(float(n))
