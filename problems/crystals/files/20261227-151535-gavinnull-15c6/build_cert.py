"""Rebuild the full d=0.9822 configuration from free.json (1110 relaxed points, integers / 1e9) plus the fixed
outer shell: ideal HCP with nearest neighbour 0.9822(1+2e-6), equal radial shift c=0.014, shifted radius in (5.6, 40],
rounded to the 1e-9 grid.  A last-ulp difference across machines can move a fixed point by one grid unit;
xcheck.py re-checks spacing exactly, so the certificate does not depend on bit-identical rebuilding.
usage: python build_cert.py free.json full.json
"""
import json, math, sys
import numpy as np
from relax import hcp_points

d, c, rf, R = 0.9822, 0.014, 5.6, 40.0
g = math.sqrt(2 / 3)
free = json.load(open(sys.argv[1]))
a = d * (1 + 2e-6)
P = hcp_points(R + 1, a, g * a)
r = np.linalg.norm(P, axis=1)
P = P * ((r + c) / r)[:, None]; r = r + c
X = P[(r > rf) & (r <= R)]
I = np.rint(X * 1e9).astype(np.int64).tolist()
json.dump({"d": "0.9822", "den": 10**9, "points": free["points"] + I}, open(sys.argv[2], "w"))
print("free", len(free["points"]), "fixed", len(I))
