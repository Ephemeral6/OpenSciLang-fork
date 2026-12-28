"""Independent exact check of the toy gamma example (Fraction arithmetic only).

gamma_hat = -OLS slope of OLR' on Lv*P' (with intercept, i.e. centred), dimensionless.
Lv cancels exactly, so P is kept in mm/d and OLR in "Lv * mm/d" units.
"""
from fractions import Fraction as F

G0 = F(75, 1000)  # gamma used to generate OLR'


def ols_gamma(p, olr):
    n = len(p)
    mp, mo = sum(p) / F(n), sum(olr) / F(n)
    cov = sum((a - mp) * (b - mo) for a, b in zip(p, olr))
    var = sum((a - mp) ** 2 for a in p)
    return -cov / var


def linear(p):
    return [-G0 * x for x in p]


def saturated(p, cap):
    return [-G0 * min(x, cap) for x in p]


def block_mean(x, k=5):
    return [sum(x[i:i + k]) / F(k) for i in range(0, len(x), k)]


A = [F(v) for v in [0, 0, 0, 30, 0, 0, 0, 0, 0, 0]]   # one day, 30 mm
B = [F(v) for v in [0, 0, 10, 10, 10, 0, 0, 0, 0, 0]]  # three days, 10 mm each
assert sum(A) == sum(B) == 30 and block_mean(A) == block_mean(B) == [6, 0]

print("5-day sums A, B:", [5 * v for v in block_mean(A)], [5 * v for v in block_mean(B)])
print("linear      A, B:", ols_gamma(A, linear(A)), ols_gamma(B, linear(B)))
print("sat cap 15  A, B:", ols_gamma(A, saturated(A, 15)), ols_gamma(B, saturated(B, 15)))
# daily saturation, then 5-day means of P and OLR
for name, s in (("A", A), ("B", B)):
    pm, om = block_mean(s), block_mean(saturated(s, 15))
    print(f"daily-sat then 5-day mean {name}: P={pm} OLR/G0={[o / G0 for o in om]} gamma={ols_gamma(pm, om)}")
# 5-day mean first, then saturation
print("5-day mean then sat A, B:", ols_gamma(block_mean(A), saturated(block_mean(A), 15)),
      ols_gamma(block_mean(B), saturated(block_mean(B), 15)))
# controls: dependence on the cap (gamma_A = G0*cap/30 for 10<=cap<=30)
for cap in (5, 10, 15, 20, 30, 40):
    print(f"cap {cap:>2}: A {ols_gamma(A, saturated(A, cap))}  B {ols_gamma(B, saturated(B, cap))}")
# control: series length / position does not matter for the linear case
import random
random.seed(1)
R = [F(random.randint(0, 50)) for _ in range(37)]
print("linear random series:", ols_gamma(R, linear(R)))

# Paper arithmetic. Inputs typed from Huang, Yang & Shi (2026) ERL 21 044003:
# Fig. 3b/3d/3f line labels, Section 4 constrained centres, fractional changes and warming.
LINES = {"HIST": (F("-504.15"), F("119.58"), F("81.92")),
         "SSP2-4.5": (F("-546.28"), F("133.82"), F("92.74")),
         "SSP5-8.5": (F("-547.20"), F("142.55"), F("101.36"))}
for k, (b, a, c) in LINES.items():
    pe = a + b * G0
    print(f"{k}: Pe(0.075) = {float(pe):.5f}  paper centre {float(c)}  diff {float(pe - c):+.5f}")
h, s2, s5 = (LINES[k][2] for k in LINES)
r2, r5 = (s2 - h) / h * 100, (s5 - h) / h * 100
print(f"ratio of centres: SSP2-4.5 {float(r2):.3f} % (paper 13.02), SSP5-8.5 {float(r5):.3f} % (paper 23.75)")
for lab, v, dT, paper in (("13.02/1.96", F("13.02"), F("1.96"), "6.73"), ("ratio2/1.96", r2, F("1.96"), "6.73"),
                          ("23.75/3.73", F("23.75"), F("3.73"), "6.36"), ("14.86/1.96", F("14.86"), F("1.96"), "7.58"),
                          ("28.85/3.73", F("28.85"), F("3.73"), "7.66")):
    print(f"{lab} = {float(v / dT):.4f} %/K (paper {paper})")
LV_W = F(2_500_000, 86_400)  # W m^-2 per (mm d^-1), Lv = 2.5e6 J kg^-1
g_bad = G0 * LV_W
print(f"Lv factor {float(LV_W):.4f}; 0.075*Lv = {float(g_bad):.4f}")
for k, (b, a, c) in LINES.items():
    print(f"{k}: Pe with gamma=0.075*Lv: {float(a + b * g_bad):.2f}; with 0.075/Lv: {float(a + b * G0 / LV_W):.3f}")
print("fixed point HIST: (11958*1000 - 50415*75) // 1000 =", (11958 * 1000 - 50415 * 75) // 1000)
print("basis points floor: H=3,F=2 ->", (10000 * (2 - 3)) // 3, "; H=1,F=2**32-1 ->", 10000 * (2**32 - 1 - 1))
# daily 95th percentile, nearest rank: k = ceil(0.95 * 10) = 10 -> the maximum
for name, s in (("A", A), ("B", B)):
    print(f"95% nearest-rank {name}:", sorted(s)[-(-95 * len(s) // 100) - 1])
