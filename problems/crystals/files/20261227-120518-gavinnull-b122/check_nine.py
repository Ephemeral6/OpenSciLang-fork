# Independent exact check of the explicit configurations and hand lemmas of
# lj-nine-directions (as reported by 20261226-152246-ephemeral6-4a4a).
# Standard library fractions + mpmath only.  Run: python -I check_nine.py
from fractions import Fraction as Fr
from itertools import combinations, product
import mpmath as mp
from mpmath import iv

mp.mp.dps = 50
iv.dps = 50
A, B, C = Fr(469, 1000), Fr(530, 1000), Fr(-104, 1000)

def deg(x):
    return mp.degrees(mp.acos(x))

print("arccos B, A, C (deg):", *[mp.nstr(deg(mp.mpf(x.numerator) / x.denominator), 12) for x in (B, A, C)])

# rigorous enclosures of cos 58, 62, 96 degrees
def cos_iv(d):
    return iv.cos(iv.mpf(d) * iv.pi / 180)
c58, c62, c96 = cos_iv(58), cos_iv(62), cos_iv(96)

def ss(x):  # signed square, monotone
    return x * abs(x)

def classify(vs):
    near = far = bad_rat = 0
    bad_deg = 0
    angs_near, angs_far = [], []
    for x, y in combinations(vs, 2):
        D = sum(a * b for a, b in zip(x, y))
        nx = sum(a * a for a in x); ny = sum(a * a for a in y)
        z = Fr(D * abs(D), nx * ny)          # = cos|cos|
        ang = deg(mp.mpf(D) / mp.sqrt(mp.mpf(nx) * ny))
        in_near = ss(A) <= z <= ss(B)
        in_far = z <= ss(C)
        if in_near:
            near += 1
        elif in_far:
            far += 1
        else:
            bad_rat += 1
        (angs_near if D > 0 else angs_far).append(ang)
        # degree window [58,62] U [96,180], rigorous via interval cosines
        cosv = iv.mpf(D) / iv.sqrt(iv.mpf(nx) * ny)
        ok_n = (cosv <= c58) and (cosv >= c62)
        ok_f = cosv <= c96
        if not (ok_n is True or ok_f is True):
            bad_deg += 1
    return near, far, bad_rat, bad_deg, angs_near, angs_far

def signs(base):
    out = []
    for row in base:
        v, pat = row
        idx = [i for i, s in enumerate(pat) if s]
        for sg in product((1, -1), repeat=len(idx)):
            w = list(v)
            for i, s in zip(idx, sg):
                w[i] *= s
            out.append(tuple(w))
    return out

nine = [(20,-56,80),(-33,-94,8),(10,40,91),(6,86,-51),(4,2,-100),
        (83,26,-49),(-52,81,27),(-76,34,-55),(89,5,46)]
A10 = signs([((17,27,0),(0,1,0)), ((5,0,3),(0,0,1)), ((1,17,28),(0,1,1)), ((-7,15,0),(0,1,0))])
B10 = signs([((361,500,0),(0,1,0)), ((1633,0,1000),(0,0,1)), ((622,6135,10000),(0,1,1)), ((-9,20,0),(0,1,0))])
# C10, D10, E10: integer data copied from lj-nine-directions/directions.py (data only; CC BY 4.0 per RULES.md)
C10 = [(3361744,-159447,2161771),(1125213,3295587,1967994),(-2784515,2056743,2004068),
       (-2619746,-2054755,2216961),(1053637,-3265352,2056047),(3275440,2063854,-1005981),
       (3213101,-2050795,-1212526),(-3882627,-204267,-939936),(1333878,168898,-3767259),
       (-28323,205705,3994607)]
D10 = [(3419327,-153,2075620),(1185556,3297505,1928968),(-2559995,2297159,2041931),
       (-2868034,-1843443,2091912),(1032896,-3250392,2089994),(3172084,-2114477,-1211143),
       (-3794271,497602,-1164432),(-990959,3529769,-1599603),(1645959,958617,-3517367),
       (0,0,4000000)]
E10 = [(3358938,-108820,2169261),(1110493,3334203,1910470),(-2801684,2083183,1952156),
       (-2630022,-2023945,2233076),(1054817,-3228196,2113317),(3267687,2055163,-1048107),
       (3218227,-2062791,-1178097),(-3873374,-228376,-972016),(1318940,103319,-3774881),
       (-44170,271101,3990558)]

for name, vs in [("nine", nine), ("A10", A10), ("B10", B10), ("C10", C10), ("D10", D10), ("E10", E10)]:
    assert len(set(vs)) == len(vs)
    n, f, br, bd, an, af = classify(vs)
    print(f"{name}: N={len(vs)} positive_dots={len(an)} negative_dots={len(af)} in_rational_near={n} in_rational_far={f} outside_rational_window={br} "
          f"not_certified_in_[58,62]U[96,180]={bd} minnear={mp.nstr(min(an),11)} "
          f"maxnear={mp.nstr(max(an),11)} minfar={mp.nstr(min(af),11)}")

# --- Lemma 1: azimuth difference bounds (cos z monotone: up in t, down in u,v)
assert B * B - A < 0
def cz(t, u, v):
    return (t - u * v) / mp.sqrt((1 - u * u) * (1 - v * v))
f = lambda x: mp.mpf(x.numerator) / x.denominator
near_lo = deg(cz(f(B), f(A), f(A))); near_hi = deg(cz(f(A), f(B), f(B))); far_lo = deg(cz(f(C), f(A), f(A)))
print("azimuth near in [%s, %s], far >= %s" % (mp.nstr(near_lo, 9), mp.nstr(near_hi, 9), mp.nstr(far_lo, 9)))
assert near_lo > 66.5 and near_hi < 75 and far_lo > 114.5
assert 6 * 66.5 > 360 and 4 * 75 < 360 and 2 * (66.5 + 114.5) > 360 and 4 * 66.5 + 114.5 > 360 and 3 * 75 < 360
# brute-force random check of monotonicity extremes (sanity)
import random
random.seed(1)
lo, hi = mp.inf, -mp.inf
for _ in range(20000):
    t, u, v = [random.uniform(0.469, 0.530) for _ in range(3)]
    val = float(deg(cz(t, u, v))); lo = min(lo, val); hi = max(hi, val)
print("random near azimuth sample range", round(lo, 4), round(hi, 4))

# --- Lemma 2: cubic F(t)=(10t+1)(5t+4)^2
F = lambda t: (10 * t + 1) * (5 * t + 4) ** 2
lower = 100 * (16 + Fr(425, 3))
print("F(B) =", float(F(B)), " F(1) =", F(1), " sum lower bound =", float(lower),
      " d<=2 upper =", float(10 * F(1) + 20 * F(B)))
assert F(B) < 279 and 10 * 891 + 20 * 279 < lower and F(C) < 0
# edges needed: 10*891 + 2E*F(B) >= lower
import math
print("implied minimum near edges E >=", math.ceil((lower - 10 * F(1)) / (2 * F(B))))

# --- Lemma 3: no chordless 4-cycle; five mutually far impossible (standard)
assert 2 * (1 + C) < 4 * A
print("chordless C4: 2(1+C) =", float(2 * (1 + C)), "< 4A =", float(4 * A))

# --- Lemma 4: special graph
s0 = Fr(847, 1000)
assert s0 * s0 < 1 - B * B
a_lo, a_hi = 1 - 4 * B * B / (1 + A), 1 - 4 * A * A / (1 + B)
print("a range [%.6f, %.6f]" % (a_lo, a_hi)); assert Fr(235, 1000) < a_lo and a_hi < Fr(425, 1000)
sin47, cos47 = mp.sin(mp.radians(47)), mp.cos(mp.radians(47))
assert sin47 < 0.732 and cos47 > 0.6819
T = lambda a: B * (1 + a) / s0
def Zub(a):
    a = Fr(a); t = T(a); inner = 1 - a * a - t * t
    assert inner > 0
    return Fr(732, 1000) * f(t) - Fr(6819, 10000) * mp.sqrt(f(inner))
I = (Fr(235, 1000), Fr(425, 1000))
Ptab = {I[0]: Fr(27, 1000), I[1]: Fr(300, 1000)}
Qtab = {I[0]: Fr(958, 1000), I[1]: Fr(720, 1000)}
Ztab = {I[0]: Fr(164, 1000), I[1]: Fr(547, 1000)}
for a in I:
    z = Zub(a)
    print("a=%s Z=%s  (table %s) Z^2 table %s  sqrt(1-a^2-P)=%s (Q table %s)" % (
        float(a), mp.nstr(z, 8), float(Ztab[a]), float(Ztab[a] ** 2), mp.nstr(mp.sqrt(f(1 - a * a - Ptab[a])), 8), float(Qtab[a])))
    assert z <= f(Ztab[a]) and Ztab[a] ** 2 <= Ptab[a] and 1 - a * a - Ptab[a] >= Qtab[a] ** 2
assert (Qtab[I[1]] - Qtab[I[0]]) / (I[1] - I[0]) == Fr(-119, 95)
assert B - s0 * Fr(119, 95) < 0
assert 2 * I[1] ** 2 - 1 + Ptab[I[1]] < 0
def lin(tab, t):
    return tab[I[0]] + (tab[I[1]] - tab[I[0]]) * (t - I[0]) / (I[1] - I[0])
def G(t):
    return B * (2 * t * t - 1) - (1 - B) * lin(Ptab, t) + 2 * s0 * t * lin(Qtab, t)
g0, g1 = G(I[0]), G(I[1])
print("endpoint values", g0, g1, float(min(g0, g1)), "> C" if min(g0, g1) > C else "NOT > C")
# Z(a)^2 convex-chord check on a fine grid (sanity, not rigorous)
worst = min(f(lin(Ptab, Fr(a))) - Zub(Fr(a)) ** 2 for a in [I[0] + (I[1] - I[0]) * k / 400 for k in range(401)])
print("min over grid of P(a)-Z(a)^2 =", mp.nstr(worst, 6))
worst2 = min(mp.sqrt(f(1 - Fr(a) ** 2 - lin(Ptab, Fr(a)))) - f(lin(Qtab, Fr(a))) for a in [I[0] + (I[1] - I[0]) * k / 400 for k in range(401)])
print("min over grid of sqrt(1-a^2-P)-Q =", mp.nstr(worst2, 6))
print("done")
