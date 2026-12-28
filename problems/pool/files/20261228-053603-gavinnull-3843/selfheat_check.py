"""Independent check: steady-state self-heating of a copper resistor vs the constant-R prediction V = I*R0.

Model (OpenStax University Physics Vol. 2, Sec. 9.3, Eq. 9.10, Table 9.1):
  R(T) = R0 * (1 + alpha*dT),  dT = theta * P,  P = I^2 * R(T)
  => R_ss = R0 / (1 - alpha*theta*I^2*R0)   (exists only if alpha*theta*I^2*R0 < 1)
Ambient = reference temperature (20 C), theta = 10 K/W, alpha(Cu) = 0.0039 /K.
"""
from fractions import Fraction as F
import math

ALPHA = F(39, 10000)   # 0.0039 per K (Table 9.1, copper)
THETA = F(10)          # K/W
THRESH = F(1, 100)     # 1 % relative error


def v_ss_exact(i, r0, alpha=ALPHA, theta=THETA):
    k = alpha * theta * i * i * r0
    if k >= 1:
        return None  # thermal runaway, no steady state
    return i * r0 / (1 - k)


def v_ss_iter(i, r0, alpha=0.0039, theta=10.0, n=200):
    # fixed-point iteration T -> R -> P -> T, independent of the closed form
    r = r0
    for _ in range(n):
        r = r0 * (1 + alpha * theta * i * i * r)
    return i * r


def rel_err(i, r0):
    v = v_ss_exact(i, r0)
    k = i * r0
    if v is None:
        return None
    return F(0) if k == 0 else (v - k) / k


print("alpha =", float(ALPHA), "/K, theta =", float(THETA), "K/W")
for (i, r1, r2) in [(1, 0, 1), (1, 1, 0), (1, 0, 5), (1, 2, 3)]:
    r0 = r1 + r2
    v = v_ss_exact(i, r0)
    print(f"circuit({i},{r1},{r2}): K={i*r0} V, V_ss={float(v):.6f} V (iter {v_ss_iter(i, r0):.6f}), "
          f"rel.err={float(rel_err(i, r0))*100:.4f} %, dT={float(THETA*i*i*v_ss_exact(i, r0)/i):.3f} K")

# first-order (P = I^2 R0, no feedback) for comparison
for r0 in (1, 5):
    print(f"first-order only, I=1 A, R0={r0}: +{float(ALPHA*THETA*r0)*100:.2f} %")

# sensitivity to alpha choice
for a in (F(39, 10000), F(393, 100000), F(386, 100000)):
    for r0 in (1, 5):
        k = a * THETA * r0
        print(f"alpha={float(a)}: R0={r0} -> +{float(k/(1-k))*100:.3f} %")

# lexicographic search over non-negative integers (i, r1, r2), bounded box
first = None
for i in range(0, 6):
    for r1 in range(0, 21):
        for r2 in range(0, 21):
            e = rel_err(i, r1 + r2)
            if e is None or e > THRESH:
                first = (i, r1, r2, e)
                break
        if first:
            break
    if first:
        break
print("lexicographic-first failure in box i<=5, r1,r2<=20:", first[:3],
      "rel.err %.4f %%" % (float(first[3]) * 100))
# all inputs with i=0 or r1+r2=0 give V=0 exactly; threshold in I^2*R0:
print("failure iff alpha*theta*I^2*R0 > 1/101, i.e. I^2*R0 >", float(F(1, 101) / (ALPHA * THETA)), "A^2*ohm")
print("runaway iff I^2*R0 >=", float(1 / (ALPHA * THETA)), "A^2*ohm")

# per-term rounding defect: 2 A, 0.5 + 0.5 ohm
i, r1, r2 = 2, 0.5, 0.5
print("true:", i * (r1 + r2), "V")
print("round-half-even each:", i * (round(r1) + round(r2)), "V")
print("round-half-up each:", i * (math.floor(r1 + 0.5) + math.floor(r2 + 0.5)), "V")
print("truncate each:", i * (int(r1) + int(r2)), "V")

# ---- second pass (added after reading the record): its extra numbers, recomputed with this model ----
NI, C = F(4, 10000), F(-5, 10000)


def r_ss(a, th, i, r):
    x = a * th * i * i * r
    return r / (1 - x) if x < 1 else None


def rel_sep(a, th, i, r1, r2):
    # each series resistor heats separately (same current)
    k = i * (r1 + r2)
    R1, R2 = r_ss(a, th, i, r1), r_ss(a, th, i, r2)
    if R1 is None or R2 is None:
        return None
    return (i * (R1 + R2) - k) / k


print("NiCr theta=1, 1 A, 12+18:", float(r_ss(NI, 1, 1, 12)), float(r_ss(NI, 1, 1, 18)),
      "P =", float(r_ss(NI, 1, 1, 12) + r_ss(NI, 1, 1, 18)), "err %.4f %%" % (float(rel_sep(NI, 1, 1, 12, 18)) * 100))
print("NiCr theta=1, 2 A, 12+18: P =", float(2 * (r_ss(NI, 1, 2, 12) + r_ss(NI, 1, 2, 18))),
      "err %.4f %%" % (float(rel_sep(NI, 1, 2, 12, 18)) * 100),
      "dT =", float(4 * r_ss(NI, 1, 2, 12)), float(4 * r_ss(NI, 1, 2, 18)), "K")
print("Cu theta=10, 1 A, single r=1..5 err %:", [round(float(rel_sep(ALPHA, 10, 1, r, 0)) * 100, 2) for r in range(1, 6)])
print("Cu theta=10, 1 A, 5+5 (separate heating) err %.4f %%" % (float(rel_sep(ALPHA, 10, 1, 5, 5)) * 100))
print("Cu theta=10, 1 A, 1+26: x2 =", float(ALPHA * 10 * 26), "->", rel_sep(ALPHA, 10, 1, 1, 26))
print("carbon theta=10, 1 A, 5 ohm: R =", round(float(r_ss(C, 10, 1, 5)), 4), "err %.4f %%" % (float(rel_sep(C, 10, 1, 5, 0)) * 100))


def first_sep(a, th, n=256):
    for i in range(n):
        for r1 in range(n):
            for r2 in range(n):
                if i * (r1 + r2) == 0:
                    continue
                e = rel_sep(a, th, i, r1, r2)
                if e is None or abs(e) > THRESH:
                    return i, r1, r2


print("first failure, separate heating, [0,255]^3: Cu/10 ->", first_sep(ALPHA, 10), " NiCr/1 ->", first_sep(NI, 1))
for name, a, th in (("Cu/10", ALPHA, 10), ("NiCr/1", NI, 1)):
    run = ok = 0
    for i in range(1, 256):
        for r in range(1, 256):
            R = r_ss(a, th, i, r)
            if R is None:
                run += 1
            elif R / r - 1 <= THRESH:
                ok += 1
    print(name, "single resistor i,r in [1,255]: runaway", run, "within 1 %", ok)

grid = [F(k, 10) for k in range(101)]
half_even = lambda q: round(q)                      # Fraction.__round__ is half-to-even
half_up = lambda q: math.floor(q + F(1, 2))
trunc = lambda q: math.floor(q)
for name, f in (("half-even", half_even), ("half-up", half_up), ("truncate", trunc)):
    print("grid 0..10 step 0.1, per-term", name, "worst |error| per A:",
          float(max(abs(f(a) + f(b) - a - b) for a in grid for b in grid)))
print("grid, sum-then-round half-even worst |error| per A:",
      float(max(abs(half_even(a + b) - a - b) for a in grid for b in grid)))
