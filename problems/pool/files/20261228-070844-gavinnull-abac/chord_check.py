"""Independent check: two positive, non-increasing chord-modulus curves that coincide on the
measured prestrain range [0, 0.10] of Metals 2019, 9, 1005 (Eq. 1, Table 1, chord column)
but differ beyond it. Needs numpy and scipy; reads no files."""
import numpy as np
from scipy.optimize import curve_fit

E0, Ea, XI = 202.0, 149.0, 68.39   # GPa, GPa, dimensionless (Table 1, chord)
EPS_MAX = 0.10                     # largest measured prestrain (0.5 % ... 10 %)
FLOOR, C = 100.0, 500.0            # arbitrary choice for the second curve


def e1(eps):
    """Eq. 1 with the chord parameters, extrapolated as written."""
    return E0 - (E0 - Ea) * (1.0 - np.exp(-XI * np.asarray(eps, dtype=float)))


def e2(eps):
    """Identical to e1 for eps <= EPS_MAX; beyond it e1 minus a smooth, increasing drop
    with zero value and zero slope at EPS_MAX, bounded by e1(EPS_MAX) - FLOOR."""
    eps = np.asarray(eps, dtype=float)
    d = np.clip(eps - EPS_MAX, 0.0, None)
    gap = float(e1(EPS_MAX)) - FLOOR
    return e1(eps) - gap * (1.0 - np.exp(-C * d * d / gap))


grid_in = np.linspace(0.0, EPS_MAX, 100001)
grid = np.linspace(0.0, 1.0, 1000001)
a, b = e1(grid), e2(grid)
print("max |E1-E2| on [0,0.10] (GPa):", np.max(np.abs(e1(grid_in) - e2(grid_in))))
print("min E1, min E2 on [0,1] (GPa): %.6f %.6f" % (a.min(), b.min()))
print("E1 non-increasing on [0,1]:", bool(np.all(np.diff(a) <= 0)))
print("E2 non-increasing on [0,1]:", bool(np.all(np.diff(b) <= 0)))
for eps in (0.005, 0.05, 0.10, 0.12, 0.15, 0.20, 0.30):
    x, y = float(e1(eps)), float(e2(eps))
    print(f"eps={eps:5.3f}  E1={x:10.5f}  E2={y:10.5f}  diff={x - y:9.5f}  rel={(x - y) / x:8.4%}")

# Control: refitting Eq. 1 to E2 sampled only at the 12 measured prestrains recovers the
# chord parameters, so in-range data cannot tell E1 from E2.
pts = np.array([0.5, 0.8, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10]) / 100.0
popt, _ = curve_fit(lambda e, ea, k: E0 - (E0 - ea) * (1 - np.exp(-k * e)),
                    pts, e2(pts), p0=(140.0, 50.0))
print("Eq.1 refit to E2 at the 12 measured prestrains: Ea=%.6f GPa xi=%.6f" % tuple(popt))
# Contrast: inside the Eq.-1 family (analytic in eps), agreement on an interval forces
# equal parameters; e.g. the unloading/loading fits already differ inside the range.
for name, ea, k in (("unloading", 135.5, 42.59), ("loading", 143.0, 32.25)):
    f = lambda e: E0 - (E0 - ea) * (1 - np.exp(-k * e))
    print(f"{name}: E at 0.10 = {f(0.10):.5f}, at 0.20 = {f(0.20):.5f}, limit = {ea}")
print("chord: E at 0.10 = %.5f, at 0.20 = %.5f, limit = %.1f" % (e1(0.10), e1(0.20), Ea))
