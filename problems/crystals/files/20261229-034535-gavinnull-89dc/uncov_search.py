"""Numerical search (floating point only) in the region NOT covered by the certificates:
some step height h_k < 0.625.  For each slice and each k, h_k = 0.625 / (1 + exp(-t)) in (0, 0.625),
the other two heights exp(s) > 0 (unrestricted), u free; Nelder-Mead from random starts
(u uniform in the unit cell, other heights uniform in [0.1, 1.3], h_k uniform in [0.05, 0.62]).
Usage: python uncov_search.py SLICES NSTART OUT.json
"""
import sys, json, time
import numpy as np
from scipy.optimize import minimize
import lay
from comp_search import to9

def run(sl, nstart, rng):
    out = []
    for k in range(3):
        best = None
        for s in range(nstart):
            def unpack(x):
                hk = 0.625 / (1 + np.exp(-x[2]))
                h = [float(np.exp(x[3])), float(np.exp(x[4]))]; h.insert(k, hk)
                return [x[0], x[1], *h]
            def f(x):
                q = unpack(x)
                if min(q[2:]) < 0.02 or max(q[2:]) > 20: return 10.0
                return lay.estar(to9(sl, q), P=10.0)
            hk0 = rng.uniform(0.05, 0.62)
            x0 = np.array([rng.uniform(0, 1), rng.uniform(0, 1), np.log(hk0 / (0.625 - hk0)),
                           np.log(rng.uniform(0.1, 1.3)), np.log(rng.uniform(0.1, 1.3))])
            r = minimize(f, x0, method="Nelder-Mead", options=dict(xatol=1e-7, fatol=1e-10, maxiter=3000))
            q = unpack(r.x)
            if best is None or r.fun < best[0]:
                best = (float(r.fun), [float(t) for t in q])
        out.append(dict(slice=sl, k=k, Emin=best[0], q=best[1]))
        print(sl, k, "%.6f" % best[0], np.round(best[1], 4), flush=True)
    return out

if __name__ == "__main__":
    t0 = time.time(); rng = np.random.default_rng(2026)
    res = []
    for sl in sys.argv[1].split(","):
        res += run(sl, int(sys.argv[2]), rng)
    json.dump(dict(results=res, seconds=round(time.time() - t0, 1)), open(sys.argv[3], "w"), indent=1)
