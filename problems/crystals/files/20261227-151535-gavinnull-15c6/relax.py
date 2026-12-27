"""Own construction: HCP (nn = d(1+eps0)), uniform radial outward shift c, then penalty relaxation of
points within radius rf (others fixed), minimising S = sum V(|x|) around the origin.
Output: integer coordinates (unit 1/den) for all points within R, JSON for xcheck.py.
usage: python relax.py d c rf R g out.json [seed]
  g = layer spacing / in-plane edge (ideal = sqrt(2/3))
"""
import json, math, sys
import numpy as np
from scipy.optimize import minimize
from scipy.spatial import cKDTree

S3 = math.sqrt(3.0)


def hcp_points(R, a, h):
    n = int(R / (a * S3 / 2)) + 3
    m = int(R / h) + 2
    i, j, k = np.meshgrid(np.arange(-n, n + 1), np.arange(-n, n + 1), np.arange(-m, m + 1), indexing="ij")
    odd = (k % 2 != 0)
    x = a * (i + 0.5 * j) + odd * (a * 0.5)
    y = a * (S3 / 2) * j + odd * (a * 0.5 / S3)
    z = h * k
    P = np.stack([x.ravel(), y.ravel(), z.ravel()], 1)
    r = np.linalg.norm(P, axis=1)
    return P[(r > 1e-9) & (r <= R + 1)]


def V(r2):
    t3 = r2 ** -3
    return t3 * t3 - 2 * t3


def main():
    d, c, rf, R, g = map(float, sys.argv[1:6])
    out = sys.argv[6]
    seed = int(sys.argv[7]) if len(sys.argv) > 7 else 0
    eps0 = 2e-6
    nn_unit = min(1.0, math.sqrt(1 / 3 + g * g))
    a = d * (1 + eps0) / nn_unit
    P = hcp_points(R + 1, a, g * a)
    r = np.linalg.norm(P, axis=1)
    P = P * ((r + c) / r)[:, None]
    r = r + c
    P = P[r <= R]; r = r[r <= R]
    free = r <= rf
    F0 = P[free].copy(); X = P[~free]
    rng = np.random.default_rng(seed)
    if seed:
        F0 += rng.normal(scale=0.003, size=F0.shape)
    nf = len(F0)
    Efix = float(np.sum(V(np.sum(X * X, 1))))
    fixtree = cKDTree(X)
    dt = d * (1 + eps0)
    dt2 = dt * dt

    def lists(F):
        ff = cKDTree(F).query_pairs(1.3 * d, output_type="ndarray")
        fx = cKDTree(F).query_ball_tree(fixtree, 1.3 * d)
        fi = np.array([i for i, l in enumerate(fx) for _ in l], dtype=int)
        fj = np.array([j for l in fx for j in l], dtype=int)
        return ff, fi, fj

    def fun(z, w, ff, fi, fj):
        F = z.reshape(-1, 3)
        r2 = np.sum(F * F, 1)
        t = r2 ** -1
        t3 = t ** 3
        E = np.sum(t3 * t3 - 2 * t3)
        dE = (-6 * t3 * t3 * t + 6 * t3 * t)            # dV/d(r2)
        G = 2 * dE[:, None] * F
        # origin spacing |x| >= dt
        v = np.maximum(0, dt2 - r2)
        E += w * np.sum(v * v)
        G += (-4 * w * v)[:, None] * F
        # free-free
        D = F[ff[:, 0]] - F[ff[:, 1]]
        s = np.sum(D * D, 1); v = np.maximum(0, dt2 - s)
        E += w * np.sum(v * v)
        gg = (-4 * w * v)[:, None] * D
        np.add.at(G, ff[:, 0], gg); np.add.at(G, ff[:, 1], -gg)
        # free-fixed
        D = F[fi] - X[fj]
        s = np.sum(D * D, 1); v = np.maximum(0, dt2 - s)
        E += w * np.sum(v * v)
        np.add.at(G, fi, (-4 * w * v)[:, None] * D)
        return E, G.ravel()

    z = F0.ravel().copy()
    for w in [1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10]:
        for _ in range(3):
            ff, fi, fj = lists(z.reshape(-1, 3))
            res = minimize(fun, z, args=(w, ff, fi, fj), jac=True, method="L-BFGS-B",
                           options={"maxiter": 20000, "maxcor": 30, "ftol": 1e-16, "gtol": 1e-12})
            z = res.x
    F = z.reshape(-1, 3)
    Ef = float(np.sum(V(np.sum(F * F, 1))))
    allP = np.vstack([F, X])
    den = 10 ** 9
    I = np.rint(allP * den).astype(np.int64)
    rho = 2 / (S3 * a * a * g * a)
    tail = -8 * math.pi * rho / (3 * R ** 3)
    print(f"d={d} c={c} rf={rf} R={R} g={g} seed={seed} nfree={nf} npts={len(allP)} "
          f"S_float={Ef + Efix:.7f} (+tail est {tail:.6f} -> {Ef + Efix + tail:.7f})")
    json.dump({"d": repr(d), "den": den, "c": c, "rf": rf, "R": R, "g": g,
               "points": I.tolist()}, open(out, "w"))


if __name__ == "__main__":
    main()
