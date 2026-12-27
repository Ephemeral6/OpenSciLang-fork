"""Independent check of the beam formulas and ratios in Zhang et al., Materials 2024, 17, 4636.

Two independent methods: (1) SymPy piecewise integration of EI w'' = -M(x) for a simply
supported beam with statically determinate M(x); (2) NumPy finite differences.
Does not import or run any archived code.
Usage: python beam_check.py [--mutant probe_radius|eq8_factor|eq10_sign]
"""
import math
import sys
from fractions import Fraction as Q

import numpy as np
import sympy as sp

MUTANT = sys.argv[sys.argv.index("--mutant") + 1] if "--mutant" in sys.argv else None
FAIL = []


def check(name, ok, detail=""):
    print(("PASS " if ok else "FAIL ") + name + (f"  [{detail}]" if detail else ""))
    if not ok:
        FAIL.append(name)


x, L, l, s = sp.symbols("x L l s", positive=True)


def moment_segments(Lv, points, uniform):
    """Statically determinate bending moment of a simply supported beam on [0, Lv].

    points: list of (P, a); uniform: list of (w, a, b) with load intensity w on [a, b].
    Returns breakpoints and list of polynomial M(x) on each segment (sagging positive).
    """
    total_moment_about_A = sum(P * a for P, a in points) + sum(w * (b - a) * (a + b) / 2 for w, a, b in uniform)
    total = sum(P for P, _ in points) + sum(w * (b - a) for w, a, b in uniform)
    RB = total_moment_about_A / Lv
    RA = total - RB
    cuts = sorted(set([0, Lv] + [a for _, a in points] + [c for _, a, b in uniform for c in (a, b)]), key=lambda t: float(t.subs({L: 8.8, l: 2.7})) if hasattr(t, "subs") else float(t))
    segs = []
    for left, right in zip(cuts[:-1], cuts[1:]):
        mid = (left + right) / 2
        M = RA * x
        for P, a in points:
            if sp.simplify(sp.sympify(a) - mid).subs({L: 8.8, l: 2.7}) < 0:
                M -= P * (x - a)
        for w, a, b in uniform:
            ma = sp.sympify(a).subs({L: 8.8, l: 2.7}); mb = sp.sympify(b).subs({L: 8.8, l: 2.7}); mm = sp.sympify(mid).subs({L: 8.8, l: 2.7})
            if ma < mm:
                end = b if mb <= mm else x
                # load from a to end: resultant w*(end-a) at (a+end)/2
                M -= w * (end - a) * (x - (a + end) / 2)
        segs.append((left, right, sp.expand(M)))
    return segs


def deflection(Lv, points, uniform):
    """Integrate EI w'' = -M with C1 continuity and w(0)=w(L)=0 (EI=1). Returns piecewise list."""
    segs = moment_segments(Lv, points, uniform)
    consts = sp.symbols(f"c0:{2 * len(segs)}")
    ws, eqs = [], []
    for i, (a, b, M) in enumerate(segs):
        w = sp.integrate(sp.integrate(-M, x), x) + consts[2 * i] * x + consts[2 * i + 1]
        ws.append((a, b, w))
    eqs.append(ws[0][2].subs(x, 0))
    eqs.append(ws[-1][2].subs(x, Lv))
    for (a1, b1, w1), (a2, b2, w2) in zip(ws[:-1], ws[1:]):
        eqs.append(sp.expand(w1.subs(x, b1) - w2.subs(x, a2)))
        eqs.append(sp.expand(sp.diff(w1, x).subs(x, b1) - sp.diff(w2, x).subs(x, a2)))
    sol = sp.solve(eqs, consts, dict=True)[0]
    return [(a, b, sp.simplify(w.subs(sol))) for a, b, w in ws]


def value_at(ws, xv):
    for a, b, w in ws:
        fa = float(sp.sympify(a).subs({L: 8.8, l: 2.7})); fb = float(sp.sympify(b).subs({L: 8.8, l: 2.7})); fx = float(sp.sympify(xv).subs({L: 8.8, l: 2.7}))
        if fa - 1e-12 <= fx <= fb + 1e-12:
            return sp.factor(sp.simplify(w.subs(x, xv)))
    raise ValueError


F = 1  # total force; coefficients C = EI w / F with EI = 1
# Positive controls: centre point load and full-span uniform load
c_center = value_at(deflection(L, [(F, L / 2)], []), L / 2)
c_full = value_at(deflection(L, [], [(F / L, 0, L)]), L / 2)
check("posctrl symbolic centre load L^3/48", sp.simplify(c_center - L**3 / 48) == 0, str(c_center))
check("posctrl symbolic full uniform 5L^3/384", sp.simplify(c_full - 5 * L**3 / 384) == 0, str(c_full))

# B1/B2 four-point
ws4 = deflection(L, [(sp.Rational(1, 2), l), (sp.Rational(1, 2), L - l)], [])
C4 = value_at(ws4, L / 2)
Cedge = value_at(ws4, l)
paper_C4 = l * (3 * L**2 - 4 * l**2) / 48
check("B1 Eq.(2)/(3) midspan coefficient l(3L^2-4l^2)/48", sp.simplify(C4 - paper_C4) == 0, str(C4))
num8 = (3 * L * l - 4 * l**2) if MUTANT == "eq8_factor" else (12 * l * L - 16 * l**2)
paper_ratio8 = num8 / (3 * L**2 - 4 * l**2)
check("B2 Eq.(8) wl/w0 = (12lL-16l^2)/(3L^2-4l^2)", sp.simplify(Cedge / C4 - paper_ratio8) == 0, str(sp.factor(Cedge / C4)))

# B3 three-point and central uniform load over L-2l
C3 = value_at(deflection(L, [(F, L / 2)], []), L / 2)
CD = value_at(deflection(L, [], [(F / (L - 2 * l), l, L - l)]), L / 2)
sgn = -1 if MUTANT == "eq10_sign" else 1
paper_CD = (8 * L**3 - 4 * (L - 2 * l)**2 * L + sgn * (L - 2 * l)**3) / 384
check("B3 Eq.(9) L^3/48", sp.simplify(C3 - L**3 / 48) == 0)
check("B3 Eq.(10) (8L^3-4(L-2l)^2 L+(L-2l)^3)/384", sp.simplify(CD - paper_CD) == 0, str(sp.factor(CD)))


# Second method: finite differences on w'' = -M/EI with M from statics (numeric)
def fd_coeffs(Lv, lv, n=8000):
    xs = np.linspace(0, Lv, n + 1)
    h = xs[1] - xs[0]

    def solve(M):
        A = np.zeros((n - 1, n - 1))
        idx = np.arange(n - 1)
        A[idx, idx] = -2
        A[idx[:-1], idx[:-1] + 1] = 1
        A[idx[1:], idx[1:] - 1] = 1
        w = np.linalg.solve(A, -M[1:-1] * h * h)
        return np.concatenate([[0], w, [0]])

    def interp(w, xv):
        return float(np.interp(xv, xs, w))

    M3 = np.where(xs <= Lv / 2, xs / 2, (Lv - xs) / 2)
    M4 = np.minimum.reduce([xs / 2, np.full_like(xs, lv / 2), (Lv - xs) / 2])
    c = Lv - 2 * lv
    q = 1 / c
    MD = np.where(xs <= lv, xs / 2, np.where(xs >= Lv - lv, (Lv - xs) / 2, xs / 2 - q * (xs - lv) ** 2 / 2))
    w3, w4, wd = solve(M3), solve(M4), solve(MD)
    return interp(w3, Lv / 2), interp(w4, Lv / 2), interp(wd, Lv / 2), interp(w4, lv)


Lv = 8.8
lv = (8.8 - 1.7) / 2 if MUTANT == "probe_radius" else (8.8 - 3.4) / 2
f3, f4, fd, fe = fd_coeffs(Lv, lv)
sub = {L: 8.8, l: lv}
for name, num, sym in (("C3", f3, C3), ("C4", f4, paper_C4), ("CD", fd, paper_CD), ("Cedge", fe, paper_ratio8 * paper_C4)):
    sv = float(sym.subs(sub))
    rel = abs(num - sv) / abs(sv)
    check(f"FD vs paper formula {name} at L=8.8, l={lv:g}", rel < 1e-4, f"FD={num:.8f} formula={sv:.8f} rel={rel:.1e}")

# B4 exact numbers
Lq, pq = Q("8.8"), Q("3.4")
lq = (Lq - Q("1.7")) / 2 if MUTANT == "probe_radius" else (Lq - pq) / 2
c4 = lq * (3 * Lq**2 - 4 * lq**2) / 48
c3 = Lq**3 / 48
cd = (8 * Lq**3 - 4 * (Lq - 2 * lq)**2 * Lq + sgn * (Lq - 2 * lq)**3) / 384
r8 = (lq * (3 * Lq * 4 - 16 * lq) if MUTANT != "eq8_factor" else (3 * lq * Lq - 4 * lq**2)) / (3 * Lq**2 - 4 * lq**2)
check("B4 l = 2.7 mm", lq == Q("2.7"), str(lq))
check("B4 wl/w0 = 1404/1693", r8 == Q(1404, 1693), str(r8))
check("B4 C3/C4 = 170368/137133", c3 / c4 == Q(170368, 137133), f"{c3 / c4} = {float(c3 / c4):.6f}")
check("B4 CD/C4 = 635521/548532", cd / c4 == Q(635521, 548532), f"{cd / c4} = {float(cd / c4):.6f}")
check("B4 ratios round to paper's 1.24 and 1.16", round(float(c3 / c4), 2) == 1.24 and round(float(cd / c4), 2) == 1.16)
wl = Q(1404, 10**6)
w0 = wl / Q(1404, 1693)
check("B4 using wl for w0 scales every E by 1693/1404, ratios unchanged",
      all((C / wl) / (C / w0) == Q(1693, 1404) for C in (c3, c4, cd)) and (c3 / wl) / (c4 / wl) == (c3 / w0) / (c4 / w0))

# E1 trapezoid second moments by direct integration (parallel sides a at y=h, b at y=0, symmetric)
a, b, h, y, z = sp.symbols("a b h y z", positive=True)
width = b + (a - b) * y / h  # width at height y
A = sp.integrate(width, (y, 0, h))
yc = sp.integrate(width * y, (y, 0, h)) / A
I_par = sp.simplify(sp.integrate(width * (y - yc) ** 2, (y, 0, h)))  # axis parallel to the parallel sides
I_sym = sp.simplify(sp.integrate(width**3 / 12, (y, 0, h)))  # symmetry axis
print("INFO I about axis parallel to a,b:", sp.factor(I_par))
print("INFO I about symmetry axis:", sp.factor(I_sym))
eq4 = h**3 * (a**2 + 4 * a * b + b**2) / 36
eq5 = h * (a + b) * (a**2 + b**2) / 48
check("E1 Eq.(5) equals the symmetry-axis moment", sp.simplify(eq5 - I_sym) == 0)
check("E1 Eq.(4) as printed differs from the true moment by the factor (a+b)", sp.simplify(eq4 / I_par - (a + b)) == 0)
t = sp.symbols("t", positive=True)
deg4 = sp.Poly(sp.expand(eq4.subs({a: t * a, b: t * b, h: t * h})), t).degree()
print(f"INFO Eq.(4) as printed scales as length^{deg4} (a second moment must scale as length^4)")

# E2 Table 1: Iv from Eq.(6) (Ixy=0) versus effective I when lateral deflection is free
rows = [("Al2O3 #1", 97, 275), ("Al2O3 #2", 97, 290), ("Al2O3 #3", 71, 245), ("Al2O3 #4", 115, 255),
        ("AlN #5", 157, 240), ("AlN #6", 97, 228), ("AlN #7", 89, 243)]
hv = 500.0
for name, av, bv in rows:
    Ix = hv**3 * (av**2 + 4 * av * bv + bv**2) / (36 * (av + bv))  # corrected Eq.(4), um^4
    Ix_printed = hv**3 * (av**2 + 4 * av * bv + bv**2) / 36  # literal Eq.(4), um^5 (dimensionally wrong)
    Iy = hv * (av + bv) * (av**2 + bv**2) / 48
    phi = math.atan((bv - av) / (2 * hv))
    c2, s2 = math.cos(phi) ** 2, math.sin(phi) ** 2
    Iv = Ix * s2 + Iy * c2
    Iv_printed = Ix_printed * s2 + Iy * c2
    Ieff = 1 / (c2 / Iy + s2 / Ix)
    print(f"INFO {name}: phi={math.degrees(phi):.2f} deg  Iy={Iy:.4e}  Iv(Eq.6)={Iv:.4e} um^4  Iv/Iy={Iv / Iy:.4f}  "
          f"Iv/Ieff(lateral free)={Iv / Ieff:.4f}  Iv with literal Eq.(4) / Iv = {Iv_printed / Iv:.1f}")

print("SUMMARY:", "ALL PASS" if not FAIL else f"{len(FAIL)} FAIL: " + "; ".join(FAIL))
sys.exit(1 if FAIL else 0)
