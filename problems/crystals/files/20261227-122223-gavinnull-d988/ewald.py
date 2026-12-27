"""Rigorous Ewald sums for the standard ABAB HCP family (own code, python-flint / arb).

Geometry (in-plane edge 1, x = (c/(2a))^2 = (layer spacing)^2):
  layer k has offset e=k mod 2, squared distance s = rho^2 + k^2 x,
  3 rho^2 = 3(i^2+ij+j^2+e(i+j)) + e.
S_m(x) = sum over all points except the centre of s^{-m};  A=S_3, B=S_6, P=-A^2/(2B).

Ewald split at lambda (Gamma(m) r^{-2m} = int_0^inf t^{m-1} e^{-t r^2} dt):
  Gamma(m) S_m = sum_{p!=0} u^{-m} Gamma(m, lam u)                       (direct, u=|p|^2)
               + pi^{3/2}/V * [ 2 lam^{m-3/2}/(m-3/2)
                                + sum_{K!=0} W(K) (lam z)^{m-3/2} Gamma(3/2-m, z) ]  (z=K^2/(4 lam))
               - lam^m/m
  V = sqrt(3x) (cell of the Bravais lattice), W(K) = 1 + cos(K.b) for the basis vector b,
  K^2 = (16 pi^2/3)(m1^2 - m1 m2 + m2^2) + pi^2 n^2 / x,
  W = 1 + cos(2 pi (m1+m2)/3 + pi n).
x enters as a power series x = x0 + t (x0 may be a ball), so coefficient j encloses
f^{(j)}(xi)/j! for every xi in the ball.  Truncation tails are bounded analytically
(see tail_direct / tail_recip) and added to every coefficient.
"""
from flint import arb, arb_series, ctx
from fractions import Fraction
import math

PREC = 200
ctx.prec = PREC
NSER = 4            # series length: value, 1st, 2nd, 3rd derivative / j!
ctx.cap = NSER
PI = arb.pi()
LAM = PI            # Ewald parameter
RHO = Fraction(1, 8)  # Cauchy-disk radius ratio for reciprocal tails
TARGET = 85         # truncation exponent


def F(q):
    q = Fraction(q)
    return arb(q.numerator) / q.denominator


def ser(c0, c1=0):
    return arb_series([arb(c0), arb(c1)], prec=NSER)


def lower(a):
    return a.mid() - a.rad()


def upper(a):
    return a.mid() + a.rad()


def direct_groups(x1f, R2f):
    """Groups {(3 rho^2, k^2): multiplicity} with rho^2 + k^2 x1 <= R2 (floats used only for the
    enumeration box, with a safety margin; the inclusion test is exact rational)."""
    x1 = Fraction(x1f)
    R2 = Fraction(R2f)
    I = int(math.isqrt(int(4 * R2 / 3) + 1)) + 2
    K = int(math.isqrt(int(R2 / x1) + 1)) + 1
    g = {}
    for k in range(-K, K + 1):
        e = k % 2
        for i in range(-I, I + 1):
            for j in range(-I, I + 1):
                if k == 0 and i == 0 and j == 0:
                    continue
                q = 3 * (i * i + i * j + j * j + e * (i + j)) + e
                if Fraction(q, 3) + k * k * x1 <= R2:
                    key = (q, k * k)
                    g[key] = g.get(key, 0) + 1
    return g


def recip_groups(x2f, Kc2f):
    """Groups {(Q, n^2): sum of W} with (16pi^2/3)Q + pi^2 n^2/x2 <= Kc2, K != 0.
    The test uses a slightly enlarged bound (includes possibly more terms, which is harmless)."""
    pi2 = math.pi ** 2 * (1 + 1e-12)
    Qmax = 3 * Kc2f / (16 * math.pi ** 2) * (1 + 1e-12)
    M = int(math.isqrt(int(4 * Qmax / 3) + 1)) + 2
    N = int(math.isqrt(int(Kc2f * x2f / math.pi ** 2) + 1)) + 1
    g = {}
    for n in range(-N, N + 1):
        for m1 in range(-M, M + 1):
            for m2 in range(-M, M + 1):
                if n == 0 and m1 == 0 and m2 == 0:
                    continue
                Q = m1 * m1 - m1 * m2 + m2 * m2
                if 16 * math.pi ** 2 / 3 * Q + pi2 * n * n / x2f > Kc2f * (1 + 1e-12):
                    continue
                if (m1 + m2) % 3 == 0:
                    W = Fraction(1 + (-1) ** (n % 2))
                else:
                    W = 1 - Fraction((-1) ** (n % 2), 2)
                if W == 0:
                    continue
                key = (Q, n * n)
                g[key] = g.get(key, 0) + W
    return g


def gamma_int_upper(m, y):
    """Gamma(m, y) for integer m >= 1, y a series: (m-1)! e^{-y} sum_{k<m} y^k/k!."""
    ey = (-y).exp()
    poly = ser(0)
    term = ser(1)
    for k in range(m):
        if k > 0:
            term = term * y / k
        poly = poly + term
    return ey * poly * math.factorial(m - 1)


def recip_core(m, z):
    """(lam z)^{m-3/2} Gamma(3/2-m, z) for a series z, via Gamma(a,z)=(Gamma(a+1,z)-z^a e^{-z})/a."""
    sz = z.sqrt()
    ez = (-z).exp()
    G = PI.sqrt() * sz.erfc()          # Gamma(1/2, z)
    a = Fraction(1, 2)
    za = sz                             # z^{1/2}
    while a > Fraction(3, 2) - m:
        a -= 1
        za = za / z                     # z^a
        G = (G - za * ez) / arb(a.numerator) * arb(a.denominator)
    e = Fraction(2 * m - 3, 2)          # m - 3/2, half-integer
    lz = z * LAM
    pw = lz.sqrt()
    for _ in range(2 * m - 4):
        pw = pw * lz.sqrt()
    # pw = (lam z)^{(2m-3)/2}
    return pw * G


def dmin2(x):
    return min(Fraction(1), Fraction(1, 3) + x, 4 * x)


def tail_direct(m, x1, R2):
    """Bounds on |d^j/dx^j|/j! of the omitted direct terms (u(x1) > R2), j=0..NSER-1."""
    R = F(R2).sqrt()
    r0 = F(dmin2(x1)).sqrt() / 2
    out = []
    for j in range(NSER):
        n = m + j
        assert LAM * F(R2) > 2 * (n - 1)
        assert 8 * arb(4) ** max(j - 1, 0) * (-(LAM * (2 * R + 1))).exp() < arb(0.5)
        N = ((R + 1 + r0) / r0) ** 3
        g = 2 * LAM ** (n - 1) * F(R2) ** (j - 1) * (-(LAM * F(R2))).exp() / F(x1) ** j
        out.append(2 * N * g / math.factorial(j))
    return out


def tail_recip(m, x1, x2, Kc2):
    rho = F(RHO)
    gam = (1 - rho) / (1 + rho) ** 2
    Kc = arb(Kc2).sqrt()
    kap = min(4 * math.pi / math.sqrt(3), math.pi / math.sqrt(float(x2))) * (1 - 1e-9)
    r0 = arb(kap) / 2
    assert 8 * (-(gam * (2 * Kc + 1) / (4 * LAM))).exp() < arb(0.5)
    N = ((Kc + 1 + r0) / r0) ** 3
    out = []
    for j in range(NSER):
        C = (rho * F(x1)) ** (-j) * PI ** 1.5 / arb(3).sqrt() / ((1 - rho) * F(x1)).sqrt() \
            * 2 * LAM ** (m - 1.5) * (-(gam * arb(Kc2) / (4 * LAM))).exp()
        out.append(2 * N * C)
    return out


def S_series(m, x0, x1, x2, dg, rg, R2, Kc2):
    """Gamma(m) S_m as a series in t (x = x0 + t), enclosure valid for x0 in [x1,x2]."""
    X = arb_series([x0, arb(1)], prec=NSER)
    tot = ser(0)
    for (q, kk), mult in dg.items():
        u = X * kk + arb(q) / 3
        iu = 1 / u
        pw = iu
        for _ in range(m - 1):
            pw = pw * iu
        tot = tot + pw * gamma_int_upper(m, u * LAM) * mult
    iX = 1 / X
    rec = ser(0)
    for (Q, nn), W in rg.items():
        K2 = arb(16) * PI ** 2 / 3 * Q + PI ** 2 * nn * iX
        z = K2 / (4 * LAM)
        rec = rec + recip_core(m, z) * arb(W.numerator) / W.denominator
    rec = rec + 2 * LAM ** (arb(m) - 1.5) / (arb(m) - 1.5)
    V = (X * 3).sqrt()
    tot = tot + rec * PI ** 1.5 / V
    tot = tot - LAM ** m / m
    # add tails
    td = tail_direct(m, x1, R2)
    tr = tail_recip(m, x1, x2, Kc2)
    cs = tot.coeffs()
    cs = cs + [arb(0)] * (NSER - len(cs))
    cs = [cs[j] + arb(0, upper(td[j] + tr[j])) for j in range(NSER)]
    return arb_series(cs, prec=NSER) / math.factorial(m - 1)


def params():
    R2 = Fraction(TARGET + 8, 1) / Fraction(314159, 100000)   # lam R2 ~ TARGET+8
    gam = (1 - RHO) / (1 + RHO) ** 2
    Kc2 = 4 * 3.14159265358979 * (TARGET + 8) / float(gam)
    return R2, Kc2


_cache = {}


def AB_series(x1, x2, x0=None):
    """A, B series on the ball [x1,x2] (Fractions). If x0 given (Fraction), evaluate at that point
    with tails for [x1,x2]."""
    R2, Kc2 = params()
    dg = direct_groups(float(x1) * (1 - 1e-12), float(R2))
    # direct_groups uses Fraction(x1f) of the float; enlarge set is harmless; tails use exact x1
    rg = recip_groups(float(x2) * (1 + 1e-12), Kc2)
    if x0 is None:
        mid = (x1 + x2) / 2
        rad = (x2 - x1) / 2
        xb = arb(arb(mid.numerator) / mid.denominator, upper(arb(rad.numerator) / rad.denominator))
    else:
        xb = arb(x0.numerator) / x0.denominator
    A = S_series(3, xb, x1, x2, dg, rg, R2, Kc2)
    B = S_series(6, xb, x1, x2, dg, rg, R2, Kc2)
    return A, B


def P_series(x1, x2, x0=None):
    A, B = AB_series(x1, x2, x0)
    return -(A * A) / (B * 2), A, B
