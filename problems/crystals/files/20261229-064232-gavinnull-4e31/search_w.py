"""Windowed two-stars at separation exactly 1 (numerical only).

For a two-star with k common neighbours, minimise tau subject to
  all pairs >= 1,
  the 23 designated distances (x-y, x-c, y-c, x-a, y-b) in [1, 1+tau],
  non-designated centre distances (y-a, x-b) >= 1+tau  (so degrees stay 12
  and the common count stays k inside the window [1, 1+tau]).
Local minimisation only: the tau found is a window at which a (floating-point)
1-separated two-star exists, not a proved minimum.
Warm starts: the best exact-contact optimum of search.py, scaled by 1/m.
usage: python search_w.py best.jsonl K
"""
import sys, json
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, ".")
from search import setup, points


def run(k, z, rng=None, jitter=0.0):
    n, M, C, A, B, pairs = setup(k)
    P0 = points(np.array(z), k, n)
    I0, J0 = pairs[:, 0], pairs[:, 1]
    m = np.sqrt(((P0[I0] - P0[J0]) ** 2).sum(1)).min()
    P0 = P0 / m
    if rng is not None and jitter > 0:
        P0[1:] += jitter * rng.normal(size=P0[1:].shape)
    X, Y = 0, 1
    des = [(X, Y)] + [(X, c) for c in C] + [(Y, c) for c in C] + [(X, a) for a in A] + [(Y, b) for b in B]
    cen = [(Y, a) for a in A] + [(X, b) for b in B]
    oth = [tuple(p) for p in pairs.tolist() if tuple(p) not in set(cen)]
    des, cen, oth = map(np.array, (des, cen, oth))
    nv = 3 * (M - 1)

    def unpackw(w):
        P = np.zeros((M, 3)); P[1:] = w[:nv].reshape(M - 1, 3); return P, w[nv]

    def d2(P, pr):
        D = P[pr[:, 0]] - P[pr[:, 1]]; return (D * D).sum(1), D

    def g(w):
        P, t = unpackw(w)
        a, _ = d2(P, des); b, _ = d2(P, cen); c, _ = d2(P, oth)
        T = (1 + t) ** 2
        return np.concatenate([a - 1, T - a, b - T, c - 1])

    def gj(w):
        P, t = unpackw(w)
        T1 = 2 * (1 + t)
        blocks = [(des, 1.0, 0.0), (des, -1.0, T1), (cen, 1.0, -T1), (oth, 1.0, 0.0)]
        out = []
        for pr, sgn, dt in blocks:
            _, D = d2(P, pr)
            Jb = np.zeros((len(pr), nv + 1))
            for r, (i, j) in enumerate(pr):
                if i > 0:
                    Jb[r, 3 * (i - 1):3 * i] += sgn * 2 * D[r]
                if j > 0:
                    Jb[r, 3 * (j - 1):3 * j] -= sgn * 2 * D[r]
            Jb[:, -1] = dt
            out.append(Jb)
        return np.vstack(out)

    t0 = 1 / m - 1 + 1e-6
    w0 = np.concatenate([P0[1:].ravel(), [t0]])
    obj = lambda w: w[-1]
    objg = lambda w: np.r_[np.zeros(nv), 1.0]
    r = minimize(obj, w0, jac=objg, constraints=[{"type": "ineq", "fun": g, "jac": gj}],
                 method="SLSQP", options={"maxiter": 2000, "ftol": 1e-15})
    P, t = unpackw(r.x)
    viol = -min(0.0, g(r.x).min())
    # validation from the coordinates (the centre constraint above is non-strict):
    # rescan all points for their distance to x and y, report the strict margin
    # between the window [1, 1+tau] and the nearest non-window point.
    D = np.sqrt(((P[:, None] - P[None]) ** 2).sum(-1))
    sep = D[np.triu_indices(M, 1)].min()
    win = [set(np.nonzero((D[z] >= 1 - 1e-9) & (D[z] <= 1 + t + 1e-9))[0]) - {z} for z in (X, Y)]
    margin = min(D[z][(D[z] > 1 + t + 1e-9)].min() for z in (X, Y)) - (1 + t)
    chk = dict(sep=float(sep), deg_x=len(win[0]), deg_y=len(win[1]),
               common=len((win[0] & win[1]) - {X, Y}), centre_margin=float(margin))
    return float(t), float(viol), P, chk


if __name__ == "__main__":
    # starts: the best exact-contact optimum of each k (best.jsonl), without
    # jitter and with Gaussian jitter of the given sizes (two seeds each)
    src, k = sys.argv[1], int(sys.argv[2])
    d = [json.loads(l) for l in open(src) if json.loads(l)["k"] == k][0]
    for jit, seed in ((0.0, 0), (1e-3, 1), (1e-3, 2), (1e-2, 3), (1e-2, 4)):
        t, v, P, chk = run(k, d["z"], np.random.default_rng(seed), jit)
        print(json.dumps(dict(k=k, m_exact=d["m"], jitter=jit, seed=seed, tau=t, maxviol=v, **chk,
                              P=[[float(c) for c in p] for p in P])), flush=True)
