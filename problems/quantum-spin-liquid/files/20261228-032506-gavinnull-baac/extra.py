"""Refine the lowest-triplet M/X crossing and the gap minimum in J1 units (uses scan.py blocks)."""
import numpy as np
from scipy.optimize import brentq, minimize_scalar
import scan as S

def trip(t, k):
    lv = S.levels(t); E0 = min(x[0] for x in lv if x[1] >= 0)
    return min(x[0] for x in lv if x[1] == 1 and x[2] == k) - E0

f = lambda t: trip(t, (2, 2)) - trip(t, (2, 0))
t0 = brentq(f, np.arctan(0.5548), np.arctan(0.5560), xtol=1e-14)
print("lowest-triplet M/X crossing: g=%.10f theta=%.12f gap %.10f (J1 units %.10f)" % (np.tan(t0), t0, trip(t0, (2, 2)), trip(t0, (2, 2)) / np.cos(t0)))
gJ = lambda t: (lambda r: (r["E1"] - r["E0"]) / np.cos(t))(S.summary(t))
m = minimize_scalar(gJ, bounds=(np.arctan(0.6), np.arctan(0.75)), method="bounded", options=dict(xatol=1e-12))
print("min gap in J1 units: %.10f at g=%.10f" % (m.fun, np.tan(m.x)))
for g in [0.5, 0.55]:
    r = S.summary(np.arctan(g))
    print("g=%.2f E1-E0 (J1 units) %.10f lab1 %s" % (g, (r["E1"] - r["E0"]) / np.cos(np.arctan(g)), r["lab1"]))
