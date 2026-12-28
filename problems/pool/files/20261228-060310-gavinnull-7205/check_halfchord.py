"""Independent check of the half-chord (Descartes) form of the refraction law.

h = R*sin(theta) is the half-chord on a circle of radius R centred at the point of
incidence (Descartes' AH, IG).  Law: n1*h1 = n2*h2.  A refracted ray exists iff
h2 <= R, i.e. n1*h1 <= n2*R.  Standard library + sympy only.
"""
import math
import random

import platform
import sys

import sympy as sp

# Section 4/5c results depend on the platform libm (sin/asin are not correctly rounded).
print("[0] Python", sys.version.split()[0], platform.system(), platform.libc_ver())
# 1. Algebra: half-chord law <=> Snell's law, and existence condition.
n1, n2, R, t1, t2 = sp.symbols("n1 n2 R theta1 theta2", positive=True)
h1, h2 = R * sp.sin(t1), R * sp.sin(t2)
print("[1] n1*h1 - n2*h2 =", sp.factor(n1 * h1 - n2 * h2), " (R*(Snell residual))")
h2_sol = sp.solve(sp.Eq(n1 * h1, n2 * sp.Symbol("h2")), sp.Symbol("h2"))[0]
print("    h2 =", h2_sol, "; h2 <= R  <=>  n1*R*sin(theta1) <= n2*R")

# 2. Glass -> air at 45 deg: threshold ratio and typical indices.
s45 = math.sin(math.radians(45))
print("[2] threshold n1/n2 for TIR at 45 deg = 1/sin45 =", repr(1 / s45))
for name, n in [("water", 1.333), ("fused silica", 1.458), ("crown BK7", 1.5168),
                ("generic glass", 1.5), ("flint SF11", 1.785)]:
    lhs = n * s45  # n1*h1 with R = 1, n2(air) = 1.000293 ~ 1
    for n_air in (1.0, 1.000293):
        print(f"    {name:13s} n1={n:<7} n2={n_air:<9} n1*h1={lhs:.6f}  "
              f"precondition n1*h1<=n2*R: {lhs <= n_air}")

# 3. Descartes' own ball example (Cousin t.V pp.21-23): speed halved below CBE,
#    so the horizontal advance doubles: h2 = 2*h1; FE misses the circle iff h1 > R/2.
print("[3] ball, speed halved: rebound iff sin(theta1) > 1/2, i.e. theta1 > "
      f"{math.degrees(math.asin(0.5)):.6f} deg from the normal HB")
for deg in (20, 30, 31, 45, 60):
    hh = 2 * math.sin(math.radians(deg))
    print(f"    theta1={deg:>2} deg  h2/R={hh:.6f}  passes={hh <= 1 + 1e-12}")

# 4. Floating point at the critical angle: exact value is 1, computed value may exceed 1.
random.seed(20261227)
trials, over, errors = 200000, 0, 0
example = None
for _ in range(trials):
    n = random.uniform(1.01, 3.0)
    tc = math.asin(1.0 / n)          # critical angle, n2 = 1
    x = n * math.sin(tc)             # exactly 1 in real arithmetic
    if x > 1.0:
        over += 1
        try:
            math.asin(x)
        except ValueError:
            errors += 1
            if example is None:
                example = (n, tc, x)
print(f"[4] {trials} random n in [1.01,3]: n*sin(asin(1/n)) > 1 in {over} cases, "
      f"math.asin ValueError in {errors}")
if example:
    print("    example n=%r theta_c=%r  n*sin(theta_c)=%r  (1+%.3e)" %
          (example[0], example[1], example[2], example[2] - 1))
print("    control: math.asin(1.0) =", math.asin(1.0))
print("    clamped: asin(min(1, x)) for the example =",
      math.asin(min(1.0, example[2])) if example else None)

# 5. Figures stated in the record (recomputed here from their verbal description).
from fractions import Fraction as F
print("[5a] air->water 3:4, R=100, h1=87: n1*h1 =", 3 * 87, "<= n2*R =", 4 * 100,
      "; h2 =", F(3 * 87, 4), "=", float(F(3 * 87, 4)),
      "; integer division 4*(261//4) =", 4 * (261 // 4))
s = 0.6525
print("     theta2(h1=87) = %.4f deg" % math.degrees(math.asin(s)))
s = 3 * math.sin(math.radians(60)) / 4
print("     exact 60 deg: sin theta2 = %.6f, theta2 = %.4f deg" % (s, math.degrees(math.asin(s))))
print("     h1 in 0..100 solvable:", sum(3 * h <= 400 for h in range(101)))
print("[5b] glass->air 3:2, 45 deg: 1.5*sin45 = %.4f; h1=71: 3*71=%d vs 2*100=%d"
      % (1.5 * s45, 3 * 71, 200))
print("     critical angle asin(2/3) = %.4f deg" % math.degrees(math.asin(2 / 3)))
ok = [h for h in range(101) if 3 * h <= 200]
print("     solvable h1: %d..%d (%d values), unsolvable %d" % (ok[0], ok[-1], len(ok), 101 - len(ok)))


def count(f):
    n = c = 0
    first = None
    for a in range(1, 400):
        for b in range(1, a):
            n += 1
            if f(a, b) > 1:
                c += 1
                if first is None:
                    first = (a, b)
    return n, c, first


print("[5c] (a/100)*sin(asin((b/100)/(a/100)))/(b/100) > 1:",
      count(lambda a, b: (a / 100) * math.sin(math.asin((b / 100) / (a / 100))) / (b / 100)))
print("     a*sin(asin(b/a))/b > 1:", count(lambda a, b: a * math.sin(math.asin(b / a)) / b))
v = 0.13 * math.sin(math.asin(0.11 / 0.13)) / 0.11
print("     n1=0.13, n2=0.11:", repr(v))
print("     exact rational: 13/100 * 11/13 == 11/100 ->", F(13, 100) * F(11, 13) == F(11, 100))
print("[5d] n=1.5 angle ratio vs sine ratio:")
for d in (10, 30, 60, 80):
    r = math.radians(d)
    t = math.asin(math.sin(r) / 1.5)
    print(f"     theta1={d:>2}  angle ratio={r / t:.4f}  sine ratio={math.sin(r) / math.sin(t):.4f}")
print("[5e] 255*255 =", 255 * 255, "<= 65535 (u16 max):", 255 * 255 <= 65535)
