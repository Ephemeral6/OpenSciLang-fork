"""Independent exact check of the S3 shifted-hopscotch energy-drift counterexample.

Paper: Nagy et al., Math. Comput. Appl. 2021, 26(3), 61, Eqs. (13)-(16), Example 1, S3 thetas.
Does not import or run archived code.  Usage: python s3_check.py [--mutant stale|halfA|theta]
"""
import random
import sys
from fractions import Fraction as Q

import sympy as sp

MUTANT = sys.argv[sys.argv.index("--mutant") + 1] if "--mutant" in sys.argv else None
FAIL = []


def check(name, ok, detail=""):
    print(("PASS " if ok else "FAIL ") + name + (f"  [{detail}]" if detail else ""))
    if not ok:
        FAIL.append(name)


ONE = Q(1)
THETAS = [Q(1, 4), Q(1, 2), Q(1, 2), Q(1, 2), Q(3, 4)]
if MUTANT == "theta":
    THETAS = [Q(1, 2)] * 5
# (parity of 0-based index: 0 = paper's odd cells 1,3,5..., step multiplier)
STAGES = [(0, Q(1, 2)), (1, ONE), (0, ONE), (1, ONE), (0, Q(1, 2))]


def s3_step(T, C, G, h, half=None):
    """One S3 step (spans 2h for both parities). G[i] = conductance between i and i+1.

    Returns list of snapshots after each stage.
    """
    T = list(T)
    n = len(T)
    initial = list(T)
    snaps = [list(T)]
    for k, ((par, mult), th) in enumerate(zip(STAGES, THETAS)):
        dt = h * mult
        new = list(T)
        for i in range(par, n, 2):
            src = initial if (MUTANT == "stale" and k == 1) else T
            nb = []
            if i > 0:
                nb.append((G[i - 1], src[i - 1]))
            if i + 1 < n:
                nb.append((G[i], src[i + 1]))
            if not nb:
                continue
            r = dt * sum(g for g, _ in nb) / C[i]
            A = dt * sum(g * t for g, t in nb) / C[i]
            if MUTANT == "halfA" and mult == Q(1, 2):
                A = h * sum(g * t for g, t in nb) / C[i]
            new[i] = ((1 - r * th) * T[i] + A) / (1 + r * (1 - th))
        T = new
        snaps.append(list(T))
    return snaps


def energy(T, C):
    return sum(c * t for c, t in zip(C, T))


# ---------- positive controls ----------
t = sp.symbols("t", real=True)
u1, u2 = sp.Function("u1")(t), sp.Function("u2")(t)
Cs, Gs = sp.symbols("C G", positive=True)
dE = Cs * (Gs * (u2 - u1) / Cs) + Cs * (Gs * (u1 - u2) / Cs)
check("posctrl semi-discrete Eq.(13) conserves sum C_i u_i (two nodes)", sp.simplify(dE) == 0)
T1 = 320 - 20 * sp.exp(-t)
T2 = 320 + 20 * sp.exp(-t)
res1 = sp.simplify(2 * sp.diff(T1, t) - 1 * (T2 - T1))
res2 = sp.simplify(2 * sp.diff(T2, t) - 1 * (T1 - T2))
check("H4 exact solution 320 -/+ 20 e^-t solves the ODE (C=2, G=1)", res1 == 0 and res2 == 0)
check("H4 exact solution keeps E = 1280", sp.simplify(2 * T1 + 2 * T2) == 1280)


def shared(T, C, g, dt):
    dq = dt * g * (T[1] - T[0])
    return [T[0] + dq / C[0], T[1] - dq / C[1]]


sh = shared([Q(300), Q(340)], [Q(2), Q(2)], Q(1), Q(1))
check("H4 shared-flux exchange gives (320, 320) and 1280 J", sh == [320, 320] and energy(sh, [2, 2]) == 1280)
Tq = [Q(300), Q(340)]
for _ in range(5):
    Tq = shared(Tq, [Q(2), Q(5)], Q(1), Q(1, 3))
check("posctrl shared-flux stages conserve energy for unequal C", energy(Tq, [2, 5]) == 2 * 300 + 5 * 340)

# ---------- H1 ----------
C2 = [Q(2), Q(2)]
snaps = s3_step([Q(300), Q(340)], C2, [Q(1)], Q(1))
written = [snaps[1][0], snaps[2][1], snaps[3][0], snaps[4][1], snaps[5][0]]
print("INFO stage values:", [str(v) for v in written], " final:", [str(v) for v in snaps[-1]])
check("H1 five stage values 5860/19, 6220/19, 316, 30668/95, 512932/1615",
      written == [Q(5860, 19), Q(6220, 19), Q(316), Q(30668, 95), Q(512932, 1615)])
check("H1 every snapshot within initial extrema [300, 340]", all(300 <= v <= 340 for s in snaps for v in s))
drift = energy(snaps[-1], C2) - energy(snaps[0], C2)
check("H1 E0 = 1280 J, drift = +1376/1615 J", energy(snaps[0], C2) == 1280 and drift == Q(1376, 1615), f"drift={drift} = {float(drift):.6f} J")
# local convexity guard of every stage: 1 - theta*r >= 0
convex = all(1 - th * (Q(1) * m * 1 / 2) >= 0 for th, (_, m) in zip(THETAS, STAGES))
check("H1 all stages satisfy 1 - theta*r >= 0 (r = dt*G/C)", convex)

# ---------- H2 / H3 symbolic ----------
x, Asym, Bsym, Csym = sp.symbols("x A B C", positive=True)


def s3_sym(T, C, g, h):
    T = list(T)
    init = list(T)
    for k, ((par, mult), th) in enumerate(zip(STAGES, THETAS)):
        th = sp.Rational(th.numerator, th.denominator)
        dt = h * sp.Rational(mult.numerator, mult.denominator)
        i = par
        j = 1 - par
        src = init if (MUTANT == "stale" and k == 1) else T
        r = dt * g / C
        Av = dt * g * src[j] / C
        if MUTANT == "halfA" and mult == Q(1, 2):
            Av = h * g * src[j] / C
        T[i] = sp.together(((1 - r * th) * T[i] + Av) / (1 + r * (1 - th)))
    return T


hsym = x * Csym  # with G = 1, x = h G / C
Tf = s3_sym([Asym, Bsym], Csym, 1, hsym)
drift_sym = sp.factor(sp.simplify(Csym * (Tf[0] + Tf[1]) - Csym * (Asym + Bsym)))
claimed = Csym * (Bsym - Asym) * 2 * x**3 * (7 * x**2 + 52) / ((x + 2) ** 3 * (x + 8) * (3 * x + 8))
print("INFO symbolic drift:", drift_sym)
check("H2 closed-form drift C(B-A) 2x^3(7x^2+52)/[(x+2)^3(x+8)(3x+8)]", sp.simplify(drift_sym - claimed) == 0)
coef = sp.simplify(drift_sym / (Csym * (Bsym - Asym)))
lead = sp.series(coef, x, 0, 5).removeO()
check("H3 leading term (13/64) x^3", sp.expand(lead).coeff(x, 3) == sp.Rational(13, 64) and sp.expand(lead).coeff(x, 2) == 0, str(sp.expand(lead)))
ratio = sp.limit(coef.subs(x, x / 2) / coef, x, 0)
check("H3 half-step drift ratio -> 1/8", ratio == sp.Rational(1, 8), str(ratio))
check("H3 sign flips with temperature difference; zero difference gives zero",
      sp.simplify(drift_sym.subs({Asym: Bsym})) == 0 and sp.simplify(drift_sym + drift_sym.subs({Asym: Bsym, Bsym: Asym}, simultaneous=True)) == 0)
# Second, numeric-exact check of H2 at several x by direct Fraction simulation
ok = True
for xv in (Q(1, 10), Q(1, 3), Q(1, 2), Q(1), Q(3, 2)):
    Cv = Q(7, 3)
    s_ = s3_step([Q(11), Q(-4)], [Cv, Cv], [Q(1)], xv * Cv)
    d = energy(s_[-1], [Cv, Cv]) - energy(s_[0], [Cv, Cv])
    want = Cv * (Q(-4) - 11) * 2 * xv**3 * (7 * xv**2 + 52) / ((xv + 2) ** 3 * (xv + 8) * (3 * xv + 8))
    ok &= d == want
check("H2 closed form matches direct Fraction simulation at x = 1/10, 1/3, 1/2, 1, 3/2", ok)

# ---------- extra: general chains, unequal capacities; global drift vs h ----------
rng = random.Random(20261227)
nonzero = 0
for trial in range(50):
    n = rng.randint(3, 8)
    C = [Q(rng.randint(1, 9)) for _ in range(n)]
    G = [Q(rng.randint(1, 9), 10) for _ in range(n - 1)]
    T = [Q(rng.randint(0, 100)) for _ in range(n)]
    s_ = s3_step(T, C, G, Q(1, 10))
    if energy(s_[-1], C) != energy(s_[0], C):
        nonzero += 1
print(f"INFO random chains n=3..8, unequal C, h=1/10: energy drift nonzero in {nonzero}/50")

C = [Q(1), Q(3), Q(2), Q(5), Q(1)]
G = [Q(1), Q(2), Q(1, 2), Q(1)]
T0 = [Q(0), Q(100), Q(20), Q(60), Q(10)]
prev = None
for h in (Q(1, 4), Q(1, 8), Q(1, 16), Q(1, 32)):
    T = list(T0)
    steps = int(Q(2) / (2 * h))  # final time 2
    for _ in range(steps):
        T = s3_step(T, C, G, h)[-1]
    d = energy(T, C) - energy(T0, C)
    print(f"INFO 5-node chain, final time 2, h={h}: drift={float(d):.6e}" + (f"  ratio to previous h: {float(prev / d):.3f}" if prev else ""))
    prev = d

print("SUMMARY:", "ALL PASS" if not FAIL else f"{len(FAIL)} FAIL: " + "; ".join(FAIL))
sys.exit(1 if FAIL else 0)
