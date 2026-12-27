"""Regenerate the random starts of search.py and recompute their true periodic minimum distance.

min_dist in search.py enumerates images in [-2,2]^3 of the LLL-reduced basis without first
wrapping the transformed fractional coordinates, so for starts generated in a non-reduced cell it
can miss the nearest image.  Here each fractional difference is wrapped to [-1/2, 1/2) in the
reduced basis and images in [-4,4]^3 are enumerated.

usage: python startcheck.py N FIRST LAST
"""
import sys

import numpy as np

import search as S


def true_min_dist(cell, frac):
    red, U = S.lll(cell)
    fr = frac @ np.linalg.inv(U)
    g = np.stack(np.meshgrid(*[np.arange(-4, 5)] * 3, indexing="ij"), -1).reshape(-1, 3) @ red
    best = np.inf
    for i in range(len(fr)):
        for j in range(len(fr)):
            df = fr[j] - fr[i]
            df -= np.floor(df + 0.5)
            d = np.linalg.norm(df @ red + g, axis=1)
            if i == j:
                d = d[d > 1e-12]
            best = min(best, d.min())
    return best


n, first, last = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
bad = {0: [], 1: []}
for i in range(first, last):
    cell, frac = S.random_start(np.random.default_rng(1000000 * n + i), n, i % 2)
    d = true_min_dist(cell, frac)
    if d <= 0.55:
        bad[i % 2].append((i, d))
for k in (0, 1):
    worst = min(bad[k], key=lambda t: t[1]) if bad[k] else None
    print("n=%d %s starts %d..%d: true minimum distance <= 0.55 in %d starts; smallest %s"
          % (n, "even" if k == 0 else "odd", first, last - 1, len(bad[k]),
             "%.6f (index %d)" % (worst[1], worst[0]) if worst else "-"))
for i, d in bad[1][:5]:
    print("  index %d: %.10f" % (i, d))
