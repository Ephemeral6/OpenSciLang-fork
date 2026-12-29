"""Controls for comp_bb.py (floating point comparisons, single process).
1. Monotonicity: float A6, A12 (lay.py) never increase when one step height is increased.
2. Random boxes in the regions K: the certified bound (crude and mean-value) must not exceed the float
   E* at random points with h_k >= 1.25 for k in K (h_k up to 6) and the other coordinates in the box.
"""
import numpy as np
import comp_bb, lay
from comp_search import to9

rng = np.random.default_rng(7)
print("1. monotonicity in each step height (float model, P = 12)")
worst = 0.0
for t in range(30):
    sl = ["AA", "AB", "BA", "BB", "BC"][t % 5]
    q = np.array([rng.uniform(-0.4, 0.4), rng.uniform(0, 0.7), *rng.uniform(0.5, 1.5, 3)])
    k = t % 3
    q2 = q.copy(); q2[2 + k] += rng.uniform(0.01, 0.5)
    a6, a12 = lay.sums(to9(sl, q), P=12.0); b6, b12 = lay.sums(to9(sl, q2), P=12.0)
    worst = max(worst, b6 - a6, b12 - a12)
print("   largest increase over 30 pairs: %.3e (should be <= rounding level)" % worst)

print("2. random boxes, bound <= sampled float E*")
gapmin = np.inf
for sl in ("AB", "BA", "AA"):
    comp_bb.init(sl)
    for K in ((0,), (1,), (2,), (0, 1), (1, 2), (0, 1, 2)):
        for t in range(3):
            c = np.array([rng.uniform(-0.3, 0.3), rng.uniform(0, 0.6), *rng.uniform(0.65, 1.2, 3)])
            h = np.array([*rng.uniform(0.002, 0.02, 2), *rng.uniform(0.002, 0.02, 3)])
            c = np.round(c * 2 ** 20) / 2 ** 20; h = np.round(h * 2 ** 20) / 2 ** 20
            for k in K: c[2 + k] = 0.0; h[2 + k] = 0.0
            lb = comp_bb.crude(K, list(c), list(h))
            try:      # with every h_k pinned at 2^20 there are no near layers and meanvalue raises (comp_bb.work then splits)
                lb = max(lb, comp_bb.meanvalue(K, list(c), list(h)))
            except (AssertionError, ValueError):
                pass
            es = []
            for s in range(12):
                q = c + h * rng.uniform(-1, 1, 5)
                for k in K: q[2 + k] = 1.25 + rng.exponential(1.0)
                es.append(lay.estar(to9(sl, q), P=12.0))
            gapmin = min(gapmin, min(es) - lb)
            print("   %s K=%s: bound %.6f  min sampled %.6f" % (sl, K, lb, min(es)), flush=True)
print("   smallest gap (sampled - bound) = %.3e (must be > 0)" % gapmin)
