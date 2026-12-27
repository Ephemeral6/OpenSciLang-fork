#!/usr/bin/env python3
"""O displacement (max, RMS, angstrom) between a start and an end structure with the same molecule order,
plus how many molecules changed their donor partners (water.py H-bond criterion)."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import water

for pair in sys.argv[1:]:
    a, b = pair.split(":")
    A = [m for _, m in water.read(a)][0]
    B = [m for _, m in water.read(b)][0]
    oa, ob = np.array([m[0] for m in A]), np.array([m[0] for m in B])
    d = np.linalg.norm(oa - ob, axis=1)
    ba, bb = water.bonds(A), water.bonds(B)
    don = lambda bs, n: [sorted(j for i, j in bs if i == k) for k in range(n)]
    changed = sum(x != y for x, y in zip(don(ba, len(A)), don(bb, len(B))))
    dang = lambda bs, n: 2 * n - len(bs)
    print(f"{os.path.basename(b)}: O max {d.max():.3f} rms {np.sqrt((d**2).mean()):.3f}  donor-partner changed {changed}  "
          f"bonds {len(ba)}->{len(bb)}")
