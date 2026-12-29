"""Numerical search (floating point only) outside the certified height box [0.625, 1.25]^3.
For each slice and each step k, h_k is pinned to a value outside the box and E* is minimised over
the other four parameters (u1, u2 and the two other heights, unconstrained) by Nelder-Mead from
three starts (L1 at the sites A, B, C).  Usage: python comp_search.py SLICES OUT.json
"""
import sys, json, time
import numpy as np
from scipy.optimize import minimize
import lay

SITE = {"A": 0.0, "B": 1 / 3, "C": 2 / 3}

def to9(slice_, q):          # same map as control.py: (u, h1, h2, h3) -> lay.py parameters
    X2 = SITE[slice_[0]]; C = SITE[slice_[1]]
    u = np.array(q[:2])
    f1 = u; f2 = np.array([X2, X2]) - u; f3 = np.array([C, C]) - np.array([X2, X2])
    return np.array([f1[0], f1[1], q[2], f2[0], f2[1], q[3], f3[0], f3[1], q[4]])

PINS = (0.3, 0.45, 0.55, 0.625, 1.25, 1.4, 1.7, 2.2)
H0 = float(np.sqrt(2 / 3))

def run(sl):
    out = []
    for k in range(3):
        for v in PINS:
            best = None
            for u0 in ((0.0, 0.0), (1 / 3, 1 / 3), (2 / 3, 2 / 3)):
                def f(x):
                    h = list(x[2:]); h.insert(k, v)
                    if min(h) <= 0.05: return 10.0
                    return lay.estar(to9(sl, [x[0], x[1], *h]), P=10.0)
                x0 = np.array([u0[0] + 0.01, u0[1] + 0.005, H0, H0])
                r = minimize(f, x0, method="Nelder-Mead", options=dict(xatol=1e-6, fatol=1e-9, maxiter=1500))
                if best is None or r.fun < best[0]:
                    best = (float(r.fun), [float(t) for t in r.x])
            out.append(dict(slice=sl, k=k, h_k=v, Emin=best[0], x=best[1]))
            print(sl, k, v, "%.6f" % best[0], np.round(best[1], 4), flush=True)
    return out

if __name__ == "__main__":
    t0 = time.time()
    res = []
    for sl in sys.argv[1].split(","):
        res += run(sl)
    json.dump(dict(results=res, seconds=round(time.time() - t0, 1)), open(sys.argv[2], "w"), indent=1)
