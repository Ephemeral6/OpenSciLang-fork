"""Numerical multistart search over all Bravais lattice shapes (reduced-Gram chart
x=(b,c,d,e,f), g11=1, region 1<=b<=4, b<=c<=6.25) for
  task F   : max  E(L,3)^2/E(L,6)                       [Luo-Wei (6.17)]
  task R   : min  (E(L,6)-E(F,6))/(E(L,3)-E(F,3)), L != F [Luo-Wei (1.9), = 2 V_FT^2]
  task V=v : min  energy at covolume v                   [Luo-Wei Thm 1.1 phases]
Usage: python globalsearch.py TASK NSTARTS SEED"""
import sys, numpy as np
from multiprocessing import Pool
from scipy.optimize import minimize
from ewald import Z, gram, unitcov, GF, energy

Z3F, Z6F = Z(GF, 3), Z(GF, 6)
LB = np.array([1, 1, -2, 0, 0.]); UB = np.array([4, 6.25, 2, .5, .5])

def valid(x):
    G = gram(x)
    w = np.linalg.eigvalsh(G)
    return w[0] > 0.05 and w[0] / w[-1] > 0.01

def obj(x, task):
    if not valid(x):
        return 1e3
    G = unitcov(gram(x))
    if task == "F":
        return -Z(G, 3) ** 2 / Z(G, 6)
    if task == "R":
        d3 = Z(G, 3) - Z3F
        if d3 < 1e-7:   # too close to FCC: ratio ill-conditioned
            return 1e3
        return (Z(G, 6) - Z6F) / d3
    v = float(task[2:])
    return energy(G, v)

def sample(rng):
    while True:
        b = rng.uniform(1, 4); c = rng.uniform(b, 6.25)
        x = np.array([b, c, rng.uniform(-b / 2, b / 2), rng.uniform(0, .5), rng.uniform(0, .5)])
        ok = all(1 + b + 2 * (s1 * x[3] + s2 * x[2] + s1 * s2 * x[4]) >= 0 for s1 in (1, -1) for s2 in (1, -1))
        if ok and valid(x):
            return x

_r = np.arange(-3, 4)
_C = np.array(np.meshgrid(_r, _r, _r, indexing="ij")).reshape(3, -1).T
_C = _C[np.any(_C != 0, 1)]

def reduce_x(x):
    """Re-express the lattice in a basis of successive-minimum vectors, scaled g11=1,
    signs chosen so e,f >= 0 (no claim of exact Minkowski reduction)."""
    G = gram(x)
    q = np.einsum("ni,ij,nj->n", _C, G, _C)
    order = np.argsort(q, kind="stable")
    B = []
    for i in order:
        v = _C[i]
        M = np.array(B + [v])
        if np.linalg.matrix_rank(M) == len(M):
            if len(M) < 3 or abs(round(np.linalg.det(M))) == 1:
                B.append(v)
        if len(B) == 3:
            break
    if len(B) < 3:
        return x
    U = np.array(B).T
    H = U.T @ G @ U
    H = H / H[0, 0]
    if H[0, 1] < 0: H[0, 1] *= -1; H[1, 0] *= -1; H[1, 2] *= -1; H[2, 1] *= -1
    if H[0, 2] < 0: H[0, 2] *= -1; H[2, 0] *= -1; H[1, 2] *= -1; H[2, 1] *= -1
    return np.array([H[1, 1], H[2, 2], H[1, 2], H[0, 2], H[0, 1]])

def one(args):
    task, seed = args
    rng = np.random.default_rng(seed)
    x = sample(rng)
    for rnd in range(2):
        r = minimize(obj, x, args=(task,), method="Nelder-Mead",
                     options=dict(xatol=1e-10, fatol=1e-14, maxiter=3000, maxfev=3000))
        x = reduce_x(r.x)
    return obj(x, task), tuple(x)

if __name__ == "__main__":
    task, n, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    with Pool(16) as p:
        res = p.map(one, [(task, seed * 100000 + i) for i in range(n)])
    res.sort()
    vals = np.array([r[0] for r in res])
    print("task", task, "starts", n, "best", repr(res[0][0]), "x", np.round(res[0][1], 6))
    # cluster distinct values
    shown = []
    for v, x in res:
        if v > 1e2:
            continue
        if all(abs(v - s) > 1e-6 * max(1, abs(v)) for s in shown):
            shown.append(v)
            cnt = int(np.sum(np.abs(vals - v) <= 1e-6 * max(1, abs(v))))
            print("  value %.12f  count %d  x %s" % (v, cnt, np.round(x, 5)))
        if len(shown) >= 10:
            break
