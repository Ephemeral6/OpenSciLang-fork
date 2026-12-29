"""Numerical search (floating point only) in the main region of the eclipsed slices AA and BB, whose
certificate run did not finish: u in the unit cell, h in [0.625, 1.25]^3 (clipped), Nelder-Mead on the
float E* of lay.py from random starts.  Usage: python aabb_search.py NSTART
"""
import sys
import numpy as np
from scipy.optimize import minimize
import lay
from comp_search import to9

nstart = int(sys.argv[1]) if len(sys.argv) > 1 else 10
rng = np.random.default_rng(7)
for sl in ("AA", "BB"):
    best = None
    for s in range(nstart):
        def f(x):
            q = [x[0], x[1], *np.clip(x[2:], 0.625, 1.25)]
            return lay.estar(to9(sl, q), P=6.0)
        x0 = np.array([rng.uniform(0, 1), rng.uniform(0, 1), *rng.uniform(0.625, 1.25, 3)])
        r = minimize(f, x0, method="Nelder-Mead", options=dict(xatol=1e-6, fatol=1e-9, maxiter=1500))
        if best is None or r.fun < best.fun: best = r
    q = [best.x[0] % 1, best.x[1] % 1, *np.clip(best.x[2:], 0.625, 1.25)]
    print(sl, "min float E* = %.6f" % best.fun, "at u = (%.4f, %.4f), h = (%.4f, %.4f, %.4f)" % tuple(q),
          " P=12 value %.6f" % lay.estar(to9(sl, q), P=12.0))
