# Independent exact recheck of legacy-d3ebb1a9c2b9 using Huang et al.,
# Remote Sens. 2021, 13, 344, Eqs. (4)-(10), (13a). Standard library only.
from fractions import Fraction as F
from math import isqrt

SSA, G, TAU = F(9, 10), F(2, 3), F(1, 20)   # inputs stated in the record
EPS, TOL = F(1, 10000), F(1, 100)           # reading error bound, target


def gamma_eq8(a, tau):
    # Eq. (8) divided by I0, i.e. gamma of Eq. (9)
    return (1 + a * a) * SSA * tau * (1 - G) / 2 + (1 - 2 * tau) * a \
        + SSA * tau * a * (1 + G)


def denom_eq10(a):
    # denominator of Eq. (10): AOD = (gamma - A) / denom
    return (1 + a * a) * SSA * (1 - G) / 2 + a * (SSA * (1 + G) - 2)


# 1. gamma is affine in tau with slope denom_eq10 (checked on several tau)
for a in [F(k, 50) for k in range(51)]:
    for tau in (F(0), F(1, 40), F(1, 20), F(1, 10)):
        assert gamma_eq8(a, tau) == a + denom_eq10(a) * tau
print("Eq.(8) == A + D(A)*tau on 51 A x 4 tau grid: ok")

# 2. Eq. (13a) roots for SSA=9/10, g=2/3 (radicand must be a perfect square)
rad = 1 + SSA * (G * (SSA - 1) - 1)
num, den = rad.numerator, rad.denominator
assert isqrt(num) ** 2 == num and isqrt(den) ** 2 == den
root = F(isqrt(num), isqrt(den))
roots = [(2 - SSA * (1 + G) + s * 2 * root) / (SSA * (1 - G)) for s in (1, -1)]
print("Eq.(13a) radicand", rad, "roots", roots)
assert denom_eq10(roots[1]) == 0 and denom_eq10(roots[0]) == 0

# 3. worst-case retrieval error for y = gamma + e, |e| <= EPS
print("A, D(A), tau(y-EPS), tau(y+EPS), worst |err|, <=0.01?")
for a in (F(1, 5), F(8, 25), F(17, 50)):
    d = denom_eq10(a)
    y = gamma_eq8(a, TAU)
    assert (y - a) / d == TAU                       # noise-free inversion
    taus = [(y + e - a) / d for e in (-EPS, EPS)]   # Eq. (10) inversion
    worst = max(abs(t - TAU) for t in taus)
    print(a, d, taus[0], taus[1], worst, float(worst), worst <= TOL)

# 4. at the critical albedo A = 1/3 every tau gives gamma = A
a = roots[1]
print("A=1/3: gamma(1/40), gamma(1/20), gamma(0.099) =",
      gamma_eq8(a, F(1, 40)), gamma_eq8(a, F(1, 20)), gamma_eq8(a, F(99, 1000)))

# 5. band of A in [0,1] where |D| < 0.01 (worst error > 0.01): solve
#    3A^2 - 10A + 3 = +-1/5 (D = (3A^2-10A+3)/20), print floats
from math import sqrt
lo = (10 - sqrt(100 - 12 * (3 - F(1, 5)))) / 6
hi = (10 - sqrt(100 - 12 * (3 + F(1, 5)))) / 6
print("worst error > 0.01 for A in (%.6f, %.6f)" % (lo, hi))
assert lo < 8 / 25 < 1 / 3 < 17 / 50 < hi and lo > 1 / 5

# 6. truncation control at A=1/3: keep products in Eq. (5) with Eqs. (4),(6)
def gamma_products(a, tau):
    r = SSA * tau * (1 - G) / 2
    t = (1 - tau) + SSA * tau * (1 + G) / 2
    return r + t * t * a + t * t * a * a * r     # Eqs. (2),(3),(5) / I0

for tau in (F(1, 40), F(1, 20)):
    diff = gamma_products(a, tau) - a
    assert diff == tau ** 2 / 80 + tau ** 3 / 960
    print("products kept, tau=%s: gamma-A = %s = %.6e" % (tau, diff, diff))
gap = gamma_products(a, F(1, 20)) - gamma_products(a, F(1, 40))
print("gamma(1/20)-gamma(1/40) =", gap, "=", float(gap), "< EPS:", gap < EPS)
