"""Independent check of Wiersma et al. (2022) HESS 26:5971, Sect. 2.2, Eqs. (1)-(2).

w_D = [1 + alpha*(T_D - Tbar)/Tbar] / N * 1(T_D > 268),  R_D = w_D * R_M,
Tbar, N = mean and count of daily T > 268 K in the month; alpha = 20.
Exact rational arithmetic (fractions) so that "zero" is exactly zero.
"""
from fractions import Fraction as F

ALPHA = F(20)


def weights(T, alpha=ALPHA):
    act = [t for t in T if t > 268]
    if not act:
        return [F(0)] * len(T)
    tbar = sum(act) / len(act)
    n = len(act)
    return [(1 + alpha * (t - tbar) / tbar) / n if t > 268 else F(0) for t in T]


def report(label, T, RM):
    w = weights(T)
    R = [x * RM for x in w]
    clipped = [max(r, 0) for r in R]
    print(f"{label}: Tbar={float(sum(t for t in T if t > 268) / sum(1 for t in T if t > 268)):.6f} K "
          f"R1={float(R[0]):.4f} m3 sum(R)-RM={float(sum(R) - RM):.3e} "
          f"min w={float(min(w)):.3e} clipped excess={float(sum(clipped) - RM):.4f} m3")
    return R


# 1) Analytic threshold: w_D < 0  <=>  T_D < (1 - 1/alpha) * Tbar = 0.95 Tbar.
print("threshold factor 1-1/alpha =", float(1 - 1 / ALPHA),
      "; minimum Tbar allowing a negative active day:", float(F(268) / (1 - 1 / ALPHA)), "K")

# 2) Own synthetic June (30 days): day 1 at 270 K, days 2-30 equal, chosen so that w_1 = 0 exactly.
T1 = F(270)
tbar0 = T1 / (1 - 1 / ALPHA)          # 284.2105... K
rest = (30 * tbar0 - T1) / 29
T = [T1] + [rest] * 29
RM = F(10**6)                          # 1e6 m3 monthly runoff (arbitrary scale)
R0 = report("base   ", T, RM)
Tw = T[:-1] + [T[-1] + F(1, 10)]       # warm last day by 0.1 K
R1 = report("warm+0.1", Tw, RM)
dR1_per_m3 = (R1[0] - R0[0]) / RM
print("dR_1 per m3 of R_M:", float(dR1_per_m3), "; R_M giving -19 m3:", float(F(-19) / dR1_per_m3), "m3")

# 3) Linearised sensitivity: dw_1/dT_30 = -alpha*T1/(N^2 * Tbar^2)
print("linear dw1 for +0.1 K:", float(-ALPHA * T1 / (30 * tbar0 ** 2) / 30 * F(1, 10)))

# 4) The record's June: 269.8 K, 28 x 284.5 K, last day 284.1/284.2/284.3 K, R_M = 2556030 m3.
RMr = F(2556030)
for last in ("284.1", "284.2", "284.3"):
    Tr = [F("269.8")] + [F("284.5")] * 28 + [F(last)]
    R = report(f"record last={last}", Tr, RMr)
    print("   exact R1 =", R[0], "; exact sum =", sum(R), "; clipped sum =", sum(max(r, 0) for r in R))

# 5) Paper formula, 30-day month, 28 days at 268.0 K (inactive), last two 268.1, 268.2 K.
w2 = weights([F(268)] * 28 + [F("268.1"), F("268.2")])
print("two active days: w(268.1 K) =", w2[-2], "; check 5343/10726:", w2[-2] == F(5343, 10726))
w1 = weights([F(268)] * 29 + [F("268.1")])
print("one active day: w(268.1 K) =", w1[-1])
