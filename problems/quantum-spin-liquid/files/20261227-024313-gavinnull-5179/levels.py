"""Collect 4x8 levels from Lanczos alpha/beta files and assign total spin.
S^z=0 sectors carry flip parity (-1)^S. A flip-even S^z=0 level that also appears (within tol) in the
S^z=2 sector with the same spatial labels has S>=2, otherwise S=0. A flip-odd level found in S^z=2
has S>=3, otherwise S=1.  Usage: python levels.py DIR g [tol]"""
import glob
import os
import re
import sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cw import good_ritz

d, g = sys.argv[1], float(sys.argv[2])
tol = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-6
lev = {}
for fn in glob.glob(os.path.join(d, f"n*_g{g:.12f}.ab")):
    m = re.match(r"n(\d+)_([AE])_(.*)_g", os.path.basename(fn))
    nup, typ, lab = int(m.group(1)), m.group(2), m.group(3).split("_")
    with open(fn) as f:
        f.readline()
        ab = np.loadtxt(f, ndmin=2)
    lev[(nup, typ, tuple(lab))] = good_ritz(ab[:, 0], ab[:, 1])
rows = []
for (nup, typ, lab), vals in lev.items():
    if nup != 16:
        continue
    spatial = lab[:-1]
    q = lev.get((18, typ, tuple(list(spatial) + ["0"])), [])
    for e, r in vals:
        hit = any(abs(e - e2) < tol for e2, _ in q)
        flip = int(lab[-1])
        S = (">=2" if hit else "0") if flip == 1 else (">=3" if hit else "1")
        rows.append((e, typ, " ".join(lab), S, r))
for (nup, typ, lab), vals in lev.items():
    if nup == 18:
        for e, r in vals:
            rows.append((e, typ, " ".join(lab) + " (Sz=2)", ">=2", r))
rows.sort()
print(f"g={g}")
for e, typ, lab, S, r in rows:
    print(f"  {e:.10f}  {typ} {lab:22s} S{S:4s} res~{r:.1e}")
