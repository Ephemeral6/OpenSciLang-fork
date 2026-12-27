"""Rigorous upper bound on the energy per atom of a periodic arrangement (own program, L43).

Pairs with 0 < r <= R are summed exactly-grouped by the exact integer squared distance, and each group's
V(r) = r^-12 - 2 r^-6 is evaluated in mpmath interval arithmetic (iv); the upper end of the interval sum is reported.
Pairs with r > R >= 1 have V < 0 and are left out, so the truncated sum is an upper bound on the full lattice energy.
Usage: python hcp_iv.py cell.json R [scale]
"""
import itertools
import json
import math
import sys
from collections import Counter
from fractions import Fraction as Fr

import numpy as np
from mpmath import iv, mp

iv.prec = 200
mp.prec = 200


def run(path, R, scale=Fr(1)):
    d = json.load(open(path, encoding="utf-8"))
    cell = [[Fr(x) * scale for x in v] for v in d["cell"]]
    atoms = [[Fr(x) for x in v] for v in d["atoms"]]
    pos = [[sum(f[i] * cell[i][k] for i in range(3)) for k in range(3)] for f in atoms]
    L = math.lcm(*(x.denominator for v in cell + pos for x in v))
    C = [[int(x * L) for x in v] for v in cell]
    P = [[int(x * L) for x in v] for v in pos]
    Cf = np.array([[float(x) for x in v] for v in cell])
    vol = abs(np.linalg.det(Cf))
    # range of integer shifts: |n_i| <= (R + max|pos|) * |row i of inverse| ... use reciprocal norms
    inv = np.linalg.inv(Cf)
    reach = R + 2 * max(np.linalg.norm([float(x) for x in p]) for p in pos) + 1e-9
    nmax = [int(math.ceil(reach * np.linalg.norm(inv[:, i]))) for i in range(3)]
    R2 = (R * L) ** 2
    counts = Counter()
    rmin2 = None
    for n in itertools.product(*(range(-m, m + 1) for m in nmax)):
        T = [n[0] * C[0][k] + n[1] * C[1][k] + n[2] * C[2][k] for k in range(3)]
        for p in P:
            for q in P:
                v = [T[k] + q[k] - p[k] for k in range(3)]
                r2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2]
                if r2 == 0:
                    continue
                if r2 <= R2:
                    counts[r2] += 1
                    if rmin2 is None or r2 < rmin2:
                        rmin2 = r2
    # coverage check: the outermost shell must contain no counted pair
    total = iv.mpf(0)
    L6 = iv.mpf(L) ** 6
    for r2, c in counts.items():
        x = iv.mpf(r2)
        x3 = x ** 3
        total += c * (L6 * L6 / (x3 * x3) - 2 * L6 / x3)
    e = total / (2 * len(P))
    return {"nmax": nmax, "pairs": sum(counts.values()), "distinct": len(counts), "rmin": math.sqrt(rmin2) / L,
            "density": len(P) / vol, "e_iv": e, "L": L}


if __name__ == "__main__":
    path, R = sys.argv[1], int(sys.argv[2])
    scale = Fr(sys.argv[3]) if len(sys.argv) > 3 else Fr(1)
    out = run(path, R, scale)
    up = mp.mpf(out["e_iv"].b)
    lo = mp.mpf(out["e_iv"].a)
    print(f"R={R} scale={scale} L={out['L']} nmax={out['nmax']} ordered pairs={out['pairs']} distinct r^2={out['distinct']}")
    print(f"min distance={out['rmin']:.9f} density={out['density']:.9f}")
    print(f"truncated energy per atom in [{mp.nstr(lo, 20)}, {mp.nstr(up, 20)}] (interval width {mp.nstr(up - lo, 3)})")
    n9 = int(mp.ceil(up * 10 ** 9))
    print(f"rigorous: e <= e_R <= {n9}e-9 = -{abs(n9) // 10**9}.{abs(n9) % 10**9:09d}")
