"""Hessian eigenvalues of the scale-free objective at the lowest endpoint of given shell types.

The variables are the 6 lower-triangular cell entries (normalised to volume n) and 3(n-1)
fractional coordinates; the overall size of the raw cell is a flat direction, so one
eigenvalue is ~0.  All others positive means a strict local minimum (floating point only).

usage: python hessian.py SHELLS[,SHELLS...] FILE.jsonl [FILE.jsonl ...]
"""
import json
import sys

import numpy as np
import torch

import search as S

kinds = sys.argv[1].split(",")
best = {}
for path in sys.argv[2:]:
    for line in open(path):
        r = json.loads(line)
        k = r.get("kind")
        if k in kinds and (k not in best or r["energy"] < best[k]["energy"]):
            best[k] = r
for k in kinds:
    r = best[k]
    n = r["n"]
    cell = np.array(r["cell"]) / r["scale"]
    frac = np.array(r["frac"])
    cell, frac = S.standardise(cell, frac)
    lists = S.build_lists(cell, frac)

    def f(theta):
        c, X = S.unpack(theta, n)
        A6, A12 = S.sums_torch(c, X, lists, n)
        return -A6 * A6 / A12

    H = torch.autograd.functional.hessian(f, torch.tensor(S.pack(cell, frac))).numpy()
    ev = np.sort(np.linalg.eigvalsh((H + H.T) / 2))
    print("%s (n=%d, index %d, E=%.12f): smallest |eig| %.1e, next eigenvalues %s, largest %.3g"
          % (k, n, r["i"], r["energy"], abs(ev[np.argmin(abs(ev))]),
             " ".join("%.3g" % x for x in np.delete(ev, np.argmin(abs(ev)))[:3]), ev[-1]))
