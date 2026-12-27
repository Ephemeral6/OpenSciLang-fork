# Independent check of the area-weighted bulk velocity claims (record legacy-c0e9a32ab98e)
# for Shapiro et al., Energies 14 (2021) 1410, Eqs. (1), (4)-(6), (16)-(18). Run: python -B check_annulus.py
import random
from fractions import Fraction as F
import sympy as sp

FAIL = []
def check(c, m):
    print(("PASS " if c else "FAIL ") + m)
    if not c: FAIL.append(m)

r, r0, r1, u0, u1, a, n, j, U, s = sp.symbols('r r0 r1 u0 u1 a n j U s', real=True)

# 1. Eq.(6) coefficient from Eqs.(1),(5): U*pi*a^2 = 2*pi*I  ->  (coef)*I = 1 with coef = 2/(a^2 U)
I = sp.Symbol('I')
coef = sp.solve(sp.Eq(U * sp.pi * a**2, 2 * sp.pi * I), I)[0]  # I = U a^2 / 2
check(sp.simplify(2 / (a**2 * U) * coef - 1) == 0, "Eqs.(1)+(5): coefficient is 2/(a^2 U_os)")
check(sp.simplify(2 * sp.pi / (a**2 * U) * coef - 1) != 0, "printed 2*pi/(a^2 U_os) gives pi, not 1 (neg control)")
print("   printed Eq.(6) LHS would equal", sp.simplify(2 * sp.pi / (a**2 * U) * coef))

# 2. exact linear-segment integral
ulin = u0 + (u1 - u0) * (r - r0) / (r1 - r0)
seg = sp.integrate(r * ulin, (r, r0, r1))
Nk = (r1 - r0) * ((2 * r0 + r1) * u0 + (r0 + 2 * r1) * u1)
check(sp.simplify(2 * seg / a**2 - Nk / (3 * a**2)) == 0, "segment: (2/a^2) int r u dr == N_k/(3a^2) symbolically")
wrong_trap = (r1 - r0) * (r0 * u0 + r1 * u1) / 2  # trapezoid of r*u
check(sp.simplify(seg - wrong_trap) != 0, "neg control: trapezoid of r*u differs from exact")
print("   exact - trapezoid =", sp.factor(sp.simplify(seg - wrong_trap)))

# weight bounds: coefficients of u0,u1 are nonnegative and sum to 3(r1^2-r0^2)
c0 = sp.expand(Nk).coeff(u0); c1 = sp.expand(Nk).coeff(u1)
check(sp.simplify(c0 + c1 - 3 * (r1**2 - r0**2)) == 0, "coefficients sum to 3(r1^2 - r0^2) -> |N_k| <= 3(r1^2-r0^2) max|u|")

def bulk(rad, vel):
    A = rad[-1]
    return sum(F((b - a_) * ((2 * a_ + b) * x + (a_ + 2 * b) * y)) for a_, b, x, y in zip(rad, rad[1:], vel, vel[1:])) / (3 * A * A)

# positive control: independent composite Simpson on random piecewise-linear profiles (exact for cubic per piece)
rng = random.Random(7)
ok = True
for _ in range(200):
    k = rng.randint(1, 6)
    rad = sorted(rng.sample(range(1, 1000), k)); rad = [0] + rad + [1000]
    vel = [rng.randint(-500, 500) for _ in rad[:-1]] + [0]
    tot = F(0)
    for a_, b, x, y in zip(rad, rad[1:], vel, vel[1:]):
        f = lambda rr: rr * (x + F(y - x, b - a_) * (rr - a_))
        m = F(a_ + b, 2)
        tot += F(b - a_, 6) * (f(F(a_)) + 4 * f(m) + f(F(b)))
    if 2 * tot / rad[-1] ** 2 != bulk(rad, vel):
        ok = False
check(ok, "positive control: Simpson (exact on each linear*r piece) equals bulk() on 200 random profiles")

# 3. synthetic example
rad, vel = (0, 1, 2), (2, 2, 0)
check(bulk(rad, vel) == F(7, 6), "a=2, u=(2,2,0): U = %s (expect 7/6)" % bulk(rad, vel))
check(F(sum(vel), 3) == F(4, 3), "sample mean = 4/3 (wrong method)")
trap = sum(F((b - a_) * (a_ * x + b * y), 2) for a_, b, x, y in zip(rad, rad[1:], vel, vel[1:])) * 2 / 4
check(trap == 1, "trapezoid of r*u normalised by area = %s (expect 1)" % trap)
check(bulk((0, 1, F(3, 2), 2), (2, 2, 1, 0)) == F(7, 6), "inserting collinear point (1.5, 1) leaves U unchanged")
check(bulk((0, 1, 4), (2, 2, 0)) != F(7, 6), "neg control: radius mistaken (wall moved to 4) changes U -> %s" % bulk((0, 1, 4), (2, 2, 0)))

# 4. parabola, n uniform segments, symbolic in n
uj = 1 - (j / n) ** 2
uj1 = 1 - ((j + 1) / n) ** 2
rj, rj1 = j / n, (j + 1) / n  # a = 1
term = (rj1 - rj) * ((2 * rj + rj1) * uj + (rj + 2 * rj1) * uj1) / 3
Usum = sp.simplify(sp.summation(sp.expand(term), (j, 0, n - 1)))
check(sp.simplify(Usum - (sp.Rational(1, 2) - 1 / (6 * n**2))) == 0, "parabola: U/u0 = 1/2 - 1/(6 n^2) for all n  (got %s)" % sp.factor(Usum))
check(sp.integrate(2 * r * (1 - r**2), (r, 0, 1)) == sp.Rational(1, 2), "parabola exact U/u0 = 1/2")
for nn in (1, 2, 4, 8, 16):
    rr = [F(i, nn) for i in range(nn + 1)]
    check(bulk(rr, [1 - x * x for x in rr]) == F(1, 2) - F(1, 6 * nn * nn), "  n=%d numeric check" % nn)

# 5. three-node formula and phase flip
x0, x1, x2 = sp.symbols('x0 x1 x2')
U3 = sp.simplify(sum((b - a_) * ((2 * a_ + b) * x + (a_ + 2 * b) * y) for a_, b, x, y in zip((0, 1, 2), (1, 2), (x0, x1), (x1, x2))) / 12)
check(sp.simplify(U3 - (x0 + 6 * x1 + 5 * x2) / 12) == 0, "grid (0,1,2): U = (u0 + 6u1 + 5u2)/12")
check(sp.simplify(U3.subs({x0: 6 * s, x1: s, x2: 0}) - s) == 0, "(6s, s, 0) -> U = s")
check(sp.simplify(U3.subs({x0: 6 * s, x1: -s, x2: 0})) == 0, "(6s, -s, 0) -> U = 0")
check((6 * s + s) / 2 == sp.Rational(7, 2) * s and (6 * s - s) / 2 == sp.Rational(5, 2) * s, "interp at r=0.5: 7s/2 and 5s/2")
# quarter-period fundamental: U(t)=0 for all t in flipped case, so FFT[U] fundamental = 0 -> Eq.(17) A undefined
import cmath, math
N = 64
sig = [math.sin(2 * math.pi * k / N) for k in range(N)]
Uflip = [float(U3.subs({x0: 6 * y, x1: -y, x2: 0})) for y in sig]
fund = abs(sum(u * cmath.exp(-2j * math.pi * k / N) for k, u in enumerate(Uflip)))
check(fund < 1e-12, "flipped case: |FFT_1[U]| = %.1e -> A(r) in Eq.(17) has zero denominator" % fund)

print("\nSUMMARY:", "all checks passed" if not FAIL else "FAILED: %s" % FAIL)
