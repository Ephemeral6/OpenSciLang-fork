"""Post-process Lanczos alpha/beta files: Cullum-Willoughby removal of spurious Ritz values,
one copy per ghost cluster, residual estimate beta_m |s_m| for each kept value.
Usage: python cw.py file.ab [file.ab ...]  -> prints lowest good Ritz values with residual estimates."""
import sys
import numpy as np
from scipy.linalg import eigh_tridiagonal


def good_ritz(a, b, nkeep=6, rel=5e-14):
    m = len(a)
    off = b[:m - 1]
    th, S = eigh_tridiagonal(a, off)
    res = np.abs(b[m - 1] * S[-1, :])
    if m == 1:
        return [(th[0], res[0])]
    mu = eigh_tridiagonal(a[1:], off[1:], eigvals_only=True)
    scale = max(abs(th).max(), 1.0)
    tol = rel * scale
    out = []
    i = 0
    while i < m and len(out) < nkeep:
        j = i
        while j + 1 < m and th[j + 1] - th[j] < 1e-9 * scale:
            j += 1
        cluster = slice(i, j + 1)
        if j == i:
            k = np.searchsorted(mu, th[i])
            near = min([abs(th[i] - mu[q]) for q in (k - 1, k) if 0 <= q < len(mu)] + [np.inf])
            spurious = near < tol
        else:
            spurious = False
        if not spurious:
            r = res[cluster].min() if j > i else res[i]
            out.append((th[cluster].mean(), r))
        i = j + 1
    return out


if __name__ == "__main__":
    for fn in sys.argv[1:]:
        with open(fn) as f:
            head = f.readline().strip()
            data = np.loadtxt(f, ndmin=2)
        vals = good_ritz(data[:, 0], data[:, 1])
        print(head)
        print("  " + "  ".join(f"{e:.13f}({r:.1e})" for e, r in vals))
