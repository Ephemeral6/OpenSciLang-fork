"""Vectorised interval helpers, a libm-free exp(-z) with a proved relative error
bound, and the Ewald constants.  Every +,-,*,/,sqrt on interval endpoints is
followed by one np.nextafter step outward (IEEE-754 double, round-to-nearest)."""
from fractions import Fraction as Fr
import numpy as np
import flint

U = Fr(1, 2**53)
INF = np.inf


def dn(x):
    return np.nextafter(x, -INF)


def up(x):
    return np.nextafter(x, INF)


def gam(n):
    """gamma_n = n u / (1 - n u) as an exact Fraction."""
    return n * U / (1 - n * U)


# ---------------------------------------------------------------- intervals
def iadd(a, b):
    return dn(a[0] + b[0]), up(a[1] + b[1])


def isub(a, b):
    return dn(a[0] - b[1]), up(a[1] - b[0])


def imul(a, b):
    p = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    lo = np.minimum(np.minimum(p[0], p[1]), np.minimum(p[2], p[3]))
    hi = np.maximum(np.maximum(p[0], p[1]), np.maximum(p[2], p[3]))
    return dn(lo), up(hi)


def isqr(a):
    s0, s1 = a[0] * a[0], a[1] * a[1]
    hi = np.maximum(s0, s1)
    lo = np.where((a[0] <= 0) & (a[1] >= 0), 0.0, np.minimum(s0, s1))
    return np.maximum(dn(lo), 0.0), up(hi)


def idivpos(a, b):
    """a / b with b > 0 (caller checks b.lo > 0)."""
    p = (a[0] / b[0], a[0] / b[1], a[1] / b[0], a[1] / b[1])
    lo = np.minimum(np.minimum(p[0], p[1]), np.minimum(p[2], p[3]))
    hi = np.maximum(np.maximum(p[0], p[1]), np.maximum(p[2], p[3]))
    return dn(lo), up(hi)


def iscal(c, a):
    """c * a for an exact float scalar c."""
    if c >= 0:
        return dn(c * a[0]), up(c * a[1])
    return dn(c * a[1]), up(c * a[0])


def imag(a):
    return np.maximum(np.abs(a[0]), np.abs(a[1]))


def pt(x):
    return (x, x)


# ---------------------------------------------------------------- exp(-z)
DEG = 20
ZCAP = 100.0
COEF = [float(Fr(1, 1)) for _ in range(DEG + 1)]
_f = Fr(1)
for _k in range(DEG + 1):
    if _k:
        _f *= _k
    COEF[_k] = float(Fr(1) / _f)   # each within relative u of 1/k!


def _rho_exp():
    # w = z/1024 <= ZCAP/1024 exact; Horner with positive data: rel err gamma_{2 DEG + 1}
    # (coefficients rounded included); truncation of e^w: w^(DEG+1)/(DEG+1)! relative;
    # 10 squarings (1024 = 2^10) amplify: (1+e0)^1024 (1+u)^1023; reciprocal: (1+u);
    # input z = beta*q rounded once: factor exp(z u) <= exp(ZCAP u) <= 1 + 2 ZCAP u.
    w = Fr(int(ZCAP)) / 1024
    tr = w ** (DEG + 1)
    f = Fr(1)
    for k in range(2, DEG + 2):
        f *= k
    e0 = gam(2 * DEG + 1) + tr / f
    n = 1024 * e0 + 1024 * U + 2 * int(ZCAP) * U
    return n / (1 - n)          # (1+x)^m - 1 <= m x / (1 - m x) style bound, generous


RHO_EXP = _rho_exp()
RHO_EXP_F = float(RHO_EXP) * 1.01


def exp_neg(z):
    """Return (lo, hi) with lo <= exp(-z_true) <= hi, where z (float array, >= 0) is
    within relative u of z_true.  For z > ZCAP: lo = 0, hi = bound of exp(-ZCAP)."""
    zc = np.minimum(z, ZCAP)
    w = zc * (1.0 / 1024.0)
    T = np.full_like(w, COEF[DEG])
    for k in range(DEG - 1, -1, -1):
        T = T * w + COEF[k]
    for _ in range(10):
        T = T * T
    E = 1.0 / T
    hi = E * (1.0 + RHO_EXP_F)
    lo = np.where(z > ZCAP, 0.0, E * (1.0 - RHO_EXP_F))
    return lo, hi, E


# ---------------------------------------------------------------- constants
flint.ctx.prec = 200
BETA_FR = Fr(3, 8)
BETA = 0.375


def arb_to_iv(x):
    lo = float(x.lower())
    hi = float(x.upper())
    return float(dn(lo)), float(up(hi))


def ewald_consts(s):
    b = flint.arb(3) / 8
    pi = flint.arb.pi()
    Cs = pi ** flint.arb(1.5) * b ** (flint.arb(s) - flint.arb(1.5)) / (
        flint.arb(s).gamma() * (flint.arb(s) - flint.arb(1.5)))
    hs = b ** s / flint.arb(s + 1).gamma()
    return arb_to_iv(Cs), arb_to_iv(hs)


PI2_OVER_BETA_LO = arb_to_iv(flint.arb.pi() ** 2 * 8 / 3)[0]
