"""Vectorised interval arithmetic on float64 with outward rounding.

Every basic operation (+, -, *, /, sqrt) is IEEE-754 round-to-nearest, so the
exact result lies within one ulp of the computed one; we widen by one ulp with
nextafter.  exp(-z) is built from these operations only (Taylor polynomial plus
explicit remainder, then repeated squaring), so no libm accuracy is assumed.
Sums of many terms use the classical bound |fl(sum x_i) - sum x_i| <=
gamma_{n} sum |x_i| (valid for any summation order and with FMA).
"""
import numpy as np
from math import factorial
from fractions import Fraction

INF = np.inf
UNIT = 2.0**-53


def dn(x):
    return np.nextafter(x, -INF)


def up(x):
    return np.nextafter(x, INF)


class I:
    __slots__ = ('lo', 'hi')

    def __init__(self, lo, hi=None):
        self.lo = np.asarray(lo, dtype=float)
        self.hi = np.asarray(lo if hi is None else hi, dtype=float)

    @staticmethod
    def c(x):
        return x if isinstance(x, I) else I(x)

    def __add__(a, b):
        b = I.c(b)
        return I(dn(a.lo + b.lo), up(a.hi + b.hi))
    __radd__ = __add__

    def __neg__(a):
        return I(-a.hi, -a.lo)

    def __sub__(a, b):
        b = I.c(b)
        return I(dn(a.lo - b.hi), up(a.hi - b.lo))

    def __rsub__(a, b):
        return I.c(b) - a

    def __mul__(a, b):
        b = I.c(b)
        p1, p2, p3, p4 = a.lo*b.lo, a.lo*b.hi, a.hi*b.lo, a.hi*b.hi
        return I(dn(np.minimum(np.minimum(p1, p2), np.minimum(p3, p4))),
                 up(np.maximum(np.maximum(p1, p2), np.maximum(p3, p4))))
    __rmul__ = __mul__

    def __truediv__(a, b):
        b = I.c(b)
        if not (np.all(b.lo > 0) or np.all(b.hi < 0)):
            raise ZeroDivisionError('interval division by interval containing 0')
        q1, q2, q3, q4 = a.lo/b.lo, a.lo/b.hi, a.hi/b.lo, a.hi/b.hi
        return I(dn(np.minimum(np.minimum(q1, q2), np.minimum(q3, q4))),
                 up(np.maximum(np.maximum(q1, q2), np.maximum(q3, q4))))

    def __rtruediv__(a, b):
        return I.c(b)/a

    def sq(a):
        lo2, hi2 = a.lo*a.lo, a.hi*a.hi
        mx = up(np.maximum(lo2, hi2))
        mn = np.where((a.lo <= 0) & (a.hi >= 0), 0.0, dn(np.minimum(lo2, hi2)))
        return I(mn, mx)

    def sqrt(a):
        assert np.all(a.lo >= 0)
        return I(dn(np.sqrt(a.lo)), up(np.sqrt(a.hi)))

    def abs_hi(a):
        return np.maximum(np.abs(a.lo), np.abs(a.hi))

    def __getitem__(a, k):
        return I(a.lo[k], a.hi[k])

    @property
    def mid(a):
        return 0.5*(a.lo + a.hi)

    def midrad(a):
        m = 0.5*(a.lo + a.hi)
        r = np.maximum(up(a.hi - m), up(m - a.lo))
        return m, r


def stack(lst, axis=-1):
    return I(np.stack([x.lo for x in lst], axis=axis), np.stack([x.hi for x in lst], axis=axis))


def gam(n):
    nu = n*UNIT
    return up(up(nu)/dn(1.0 - nu))


def frac_I(fr):
    """interval enclosing a Fraction."""
    f = float(fr)
    return I(dn(f), up(f))


# coefficients 1/j! as intervals
INVFACT = [frac_I(Fraction(1, factorial(j))) for j in range(40)]
EXP_J = 16
EXP_K = 12


def expneg(z):
    """enclosure of exp(-z) for exact float array z >= 0 (z <= 700 for nonzero lower bound)."""
    z = np.asarray(z, dtype=float)
    assert np.all(z >= 0)
    big = z > 700.0
    zz = np.where(big, 0.0, z)
    y = zz*2.0**-EXP_K          # exact (power of two scaling), y <= 700/4096 < 1
    lo = np.full_like(y, INVFACT[EXP_J].lo)
    hi = np.full_like(y, INVFACT[EXP_J].hi)
    for j in range(EXP_J-1, -1, -1):
        lo = dn(dn(lo*y) + INVFACT[j].lo)
        hi = up(up(hi*y) + INVFACT[j].hi)
    # remainder sum_{j>J} y^j/j! <= 2 y^{J+1}/(J+1)!  for 0 <= y <= 1
    r = y.copy()
    for _ in range(EXP_J):
        r = up(r*y)
    r = up(2.0*up(r*INVFACT[EXP_J+1].hi))
    hi = up(hi + r)
    for _ in range(EXP_K):
        lo = dn(lo*lo)
        hi = up(hi*hi)
    elo = dn(1.0/hi)
    ehi = up(1.0/lo)
    elo = np.where(big, 0.0, elo)
    ehi = np.where(big, 1e-300, ehi)
    return I(elo, ehi)


def poly_e(z, m):
    """e_m(z) = sum_{j<=m} z^j/j! for exact float z >= 0."""
    lo = np.full_like(z, INVFACT[m].lo)
    hi = np.full_like(z, INVFACT[m].hi)
    for j in range(m-1, -1, -1):
        lo = dn(dn(lo*z) + INVFACT[j].lo)
        hi = up(up(hi*z) + INVFACT[j].hi)
    return I(lo, hi)


def ipow_pos(q, m):
    """q^m for exact positive float array q (returns I)."""
    lo = q.copy()
    hi = q.copy()
    for _ in range(m-1):
        lo = dn(lo*q)
        hi = up(hi*q)
    return I(lo, hi)


def sum_pos(x, axis=-1):
    """enclosure of sum of nonnegative interval terms along axis."""
    n = x.lo.shape[axis]
    g = gam(n + 2)
    slo = np.sum(x.lo, axis=axis)
    shi = np.sum(x.hi, axis=axis)
    return I(dn(slo*(1 - 2*g)), up(shi*(1 + 2*g)))


def dot_I(x, M):
    """enclosure of x @ M where x is an interval array (..., N) and M an exact float matrix (N, k)."""
    n = M.shape[0]
    g = gam(n + 2)
    m, r = x.midrad()
    c = m @ M
    absM = np.abs(M)
    err = up(up((np.abs(m) @ absM)*(2*g)) + up((r @ absM)*(1 + 2*g)))
    return I(dn(c - err), up(c + err))


# ---------------------------------------------------------------------------
# Fast evaluation in plain float64 with an a-priori relative error bound.
# All operations below act on positive numbers (+, *, / of positives), so each
# rounding contributes a relative error <= UNIT and errors add up (no
# cancellation).  The bound EXP_REL for exp(-z) is computed exactly below.
# ---------------------------------------------------------------------------
INVFACT_F = [float(Fraction(1, factorial(j))) for j in range(40)]


def _exp_rel_bound():
    from fractions import Fraction as F
    u = F(1, 2**53)
    # Horner of degree J on positives with coefficient errors <= u: relative error <= (1+u)^(2J+1) - 1
    e = (1 + u)**(2*EXP_J + 1) - 1
    # Taylor truncation (one-sided): relative <= 2 y^(J+1)/(J+1)! with y <= 700/4096
    y = F(700, 4096)
    e = (1 + e)*(1 + 2*y**(EXP_J+1)/factorial(EXP_J+1)) - 1
    for _ in range(EXP_K):
        e = (1 + e)**2*(1 + u) - 1
    e = (1 + e)*(1 + u) - 1          # reciprocal
    return float(e)*1.0001


EXP_REL = _exp_rel_bound()


def expneg_fast(z):
    """float approximation E of exp(-z), z >= 0 exact; for z <= 700, |E - exp(-z)| <= EXP_REL*exp(-z)/(1-EXP_REL).
    For z > 700 returns 0 (caller adds an absolute slack 1e-300)."""
    zz = np.minimum(z, 700.0)
    y = zz*2.0**-EXP_K
    h = np.full_like(y, INVFACT_F[EXP_J])
    for j in range(EXP_J-1, -1, -1):
        h = h*y + INVFACT_F[j]
    for _ in range(EXP_K):
        h = h*h
    return np.where(z > 700.0, 0.0, 1.0/h)
