"""Quick consistency checks of search.py against crystal.py (floating point)."""
import json
import math
import subprocess
import sys
import time

import numpy as np
import torch

sys.path.insert(0, sys.argv[1])
import search as S

c = 1.632763304937709
hcp = (np.array([[1, 0, 0], [0.5, math.sqrt(3) / 2, 0], [0, 0, c]]), np.array([[0, 0, 0], [1 / 3, 1 / 3, 0.5]]))
fcc = (np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]], float), np.array([[0, 0, 0]], float))
# FCC as a 4-atom cubic cell with a skewed basis, to test the reduction
fcc4 = (np.array([[1, 0, 0], [1, 1, 0], [0, 1, 1]], float) * 2,
        np.array([[0, 0, 0], [0.5, 0.5, 0], [0.5, 0, 0.5], [0, 0.5, 0.5]]) @ np.linalg.inv(np.array([[1, 0, 0], [1, 1, 0], [0, 1, 1]], float)))
for name, (cell, frac) in [("hcp", hcp), ("fcc", fcc), ("fcc4", fcc4)]:
    n = len(frac)
    cell = cell * (n / abs(np.linalg.det(cell))) ** (1 / 3)
    cell, frac = S.standardise(cell, frac)
    lists = S.build_lists(cell, frac)
    f, g = S.objective(S.pack(cell, frac), n, lists)
    print(name, n, "%.13f" % f, "grad %.2e" % np.linalg.norm(g), S.classify(cell, frac)[0])
t = time.time()
rng = np.random.default_rng(5)
for n in (2, 4):
    cell, frac = S.random_start(rng, n, 0)
    cell, frac, f, gn, nit, nseg = S.relax(cell, frac, n)
    print("relax n=%d" % n, "%.12f" % f, "%.1e" % gn, nit, nseg, S.classify(cell, frac)[0], "%.1fs" % (time.time() - t))
