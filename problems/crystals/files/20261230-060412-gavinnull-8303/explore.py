"""Float exploration (not a proof): maximum over the small-gap region of the
decoupled majorant F = C0 + sum_layers wt * max_z C(z, L), with each layer's
shift maximised on a grid, separately.  Also reports the same with Bai-style
D-coupling variants for comparison."""
import math
import sys

import numpy as np
from scipy.optimize import minimize

K = 7
I = np.arange(-K + 1, K + 1, dtype=float)
TI, TJ = [t.ravel() for t in np.meshgrid(I, I, indexing="ij")]
NG = int(sys.argv[3]) if len(sys.argv) > 3 else 48
g = (np.arange(NG) + 0.5) / NG
GX, GY = [t.ravel() for t in np.meshgrid(g, g, indexing="ij")]
k = GX + GY <= 1
GX, GY = GX[k], GY[k]


def w(s):
    return 2 * s ** -3 - s ** -6


def layer_vals(a, b, m, L, smin, X=GX, Y=GY):
    al = TI[None, :] - X[:, None]
    be = TJ[None, :] - Y[:, None]
    s = a * al * al + b * be * be + 2 * m * al * be + L * L
    ok = (s >= smin).all(1)
    return np.where(ok, w(s).sum(1), -np.inf)


def C0(a, b, m):
    J = np.arange(-12, 13, dtype=float)
    A, B = np.meshgrid(J, J, indexing="ij")
    s = a * A * A + b * B * B + 2 * m * A * B
    s = s[(A != 0) | (B != 0)]
    return w(s).sum()


def F(x, smin=0.72):
    a, b, m, h, k = x
    if not (0.72 <= a <= b <= 2 and 0 <= m <= a / 2 and 0 <= h <= 0.54 and h <= k <= 1.30):
        return -np.inf
    H = h + k
    rho = (a + b) / 4
    if h * h + rho < smin or H * H + rho < b:
        return -np.inf
    tot = C0(a, b, m)
    D = max(0.0, b - H * H)
    sz = a * (GX - .5) ** 2 + b * (GY - .5) ** 2 + 2 * m * (GX - .5) * (GY - .5)
    far = 4 * sz >= D
    pair = []
    for n in range(0, 8):
        for L, sm, wt in ((n * H + h, smin, 1), (n * H + k, smin, 1), ((n + 1) * H, b, 2)):
            vals = layer_vals(a, b, m, L, sm)
            v = vals.max()
            if v == -np.inf:
                return -np.inf
            if n == 0 and wt == 1 and COUPLE:
                vd = vals[far].max() if far.any() else -np.inf
                pair.append((v, vd))
                continue
            tot += wt * v
    if COUPLE:
        (m1, d1), (m2, d2) = pair
        tot += max(d1 + m2, m1 + d2)
    return tot


COUPLE = len(sys.argv) > 4 and sys.argv[4] == "D"


def search(seed, nstart):
    rng = np.random.default_rng(seed)
    best = (-np.inf, None)
    for _ in range(nstart):
        while True:
            a = rng.uniform(0.72, 2)
            b = rng.uniform(a, 2)
            x = np.array([a, b, rng.uniform(0, a / 2), rng.uniform(0, 0.54), 0])
            x[4] = rng.uniform(x[3], 1.3)
            if F(x) > -np.inf:
                break
        r = minimize(lambda y: -F(y), x, method="Nelder-Mead",
                     options={"xatol": 1e-4, "fatol": 1e-5, "maxiter": 600})
        v = -r.fun
        if v > best[0]:
            best = (v, r.x)
    return best


if __name__ == "__main__":
    from multiprocessing import Pool
    nproc = int(sys.argv[1])
    nstart = int(sys.argv[2])
    with Pool(nproc) as p:
        res = p.starmap(search, [(s, nstart) for s in range(nproc)])
    res.sort(key=lambda t: -t[0])
    for v, x in res[:6]:
        print("%.5f" % v, np.round(x, 5).tolist())
