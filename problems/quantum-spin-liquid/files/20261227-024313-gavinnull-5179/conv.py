"""Convergence diagnostics for the precise Lanczos runs (archived alpha/beta files, no rerun of ed48).
For each run: actual number of Lanczos steps m (the configured cap was 500 or 600; ed48 stops earlier once the
lowest nev distinct Ritz values change by less than tol over three checks 10 steps apart).
For each of the lowest K distinct Ritz values (K=3 for s0, 1 for s1/s2):
  cluster residual  rho = beta_m * sqrt(sum_i s_{m,i}^2) over all Ritz copies i of that value (invariant under
                    rotations inside the near-degenerate copy cluster), once in float64 (scipy) and once in
                    50-digit arithmetic as the contour integral of [(z-T)^-1]_{mm} around the cluster;
  drift             |theta(m) - theta(m-30)|, the change of the value when the last 30 steps are dropped.
Usage: python conv.py pr [g ...]   (default: the four bracket points)"""
import glob
import os
import re
import sys
import numpy as np
import mpmath as mp
from scipy.linalg import eigh_tridiagonal

mp.mp.dps = 50
d = sys.argv[1]
gsel = [float(x) for x in sys.argv[2:]] or [0.272492, 0.272497, 0.474182, 0.474186]


def mm_resolvent(a, b, z):
    """[(z-T)^-1]_{mm} for the tridiagonal T with diagonal a and off-diagonal b (continued fraction)"""
    q = z - a[0]
    for k in range(1, len(a)):
        q = (z - a[k]) - b[k - 1] ** 2 / q
    return 1 / q


def cluster_weight_mp(a, b, c, rho, n=64):
    am = [mp.mpf(float(x)) for x in a]
    bm = [mp.mpf(float(x)) for x in b]
    s = mp.mpf(0)
    for j in range(n):
        e = mp.expj(2 * mp.pi * j / n)
        s += (rho * e * mm_resolvent(am, bm, mp.mpf(float(c)) + rho * e)).real
    return s / n


for fn in sorted(glob.glob(os.path.join(d, "s[012]_g*.ab"))):
    g = float(re.search(r"_g([\d.]+)\.ab$", fn).group(1))
    if not any(abs(g - x) < 1e-9 for x in gsel):
        continue
    with open(fn) as f:
        head = f.readline()
        ab = np.loadtxt(f, ndmin=2)
    a, b = ab[:, 0], ab[:, 1]
    m = len(a)
    th, S = eigh_tridiagonal(a, b[:m - 1])
    th30 = eigh_tridiagonal(a[:m - 30], b[:m - 31], eigvals_only=True)
    scale = max(abs(th).max(), 1.0)
    K = 3 if os.path.basename(fn).startswith("s0") else 1
    print(f"{os.path.basename(fn)}  m={m}")
    i = 0
    for _ in range(K):
        j = i
        while j + 1 < m and th[j + 1] - th[j] < 1e-9 * scale:
            j += 1
        c = th[i:j + 1].mean()
        gap = min([th[i] - th[i - 1]] if i > 0 else [np.inf])
        gap = min(gap, th[j + 1] - th[j] if j + 1 < m else np.inf)
        rho_f = abs(b[m - 1]) * np.sqrt(np.sum(S[-1, i:j + 1] ** 2))
        rad = gap / 8
        w = cluster_weight_mp(a, b[:m - 1], c, rad)
        rho_mp = abs(b[m - 1]) * float(mp.sqrt(abs(w)))
        drift = np.min(np.abs(th30 - c))
        print(f"  {c:.12f} copies {j - i + 1}  cluster residual {rho_f:.2e} (float64) {rho_mp:.2e} (50 digits)"
              f"  drift over last 30 steps {drift:.1e}  next Ritz value {gap:.1e} away")
        i = j + 1
