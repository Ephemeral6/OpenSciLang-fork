"""Float evaluation of the smallest majorant of Bai's small-gap type:

M*(a,b,m,h,h') = C0 + max(MD(h) + M(h'), M(h) + MD(h')) + 2 M_b(H)
                 + sum_{n>=1} [M(nH+h) + M(nH+h')] + 2 sum_{n>=2} M_b(nH),

M(L)  = max_z C(z,L) over z with all |y-z|^2 + L^2 >= 0.72,
MD(L) = same with additionally 4|z-(u+v)/2|^2 >= D, D = max(0, b - H^2),
M_b(L)= max_z C(z,L) over z with all |y-z|^2 + L^2 >= b.
Each layer's shift is optimised separately (grid, then local polishing)."""
import sys
from multiprocessing import Pool

import numpy as np
from scipy.optimize import minimize

K = 10
I = np.arange(-K + 1, K + 1, dtype=float)
TI, TJ = [t.ravel() for t in np.meshgrid(I, I, indexing="ij")]


def w(s):
    return 2 * s ** -3 - s ** -6


def C(a, b, m, L, smin, x, y):
    al = TI - x
    be = TJ - y
    s = a * al * al + b * be * be + 2 * m * al * be + L * L
    if s.min() < smin:
        return -np.inf
    return w(s).sum()


def lay_max(a, b, m, L, smin, D=0.0, ng=96):
    g = (np.arange(ng) + 0.5) / ng
    X, Y = [t.ravel() for t in np.meshgrid(g, g, indexing="ij")]
    al = TI[None, :] - X[:, None]
    be = TJ[None, :] - Y[:, None]
    s = a * al * al + b * be * be + 2 * m * al * be + L * L
    v = np.where(s.min(1) >= smin, w(s).sum(1), -np.inf)
    sz = a * (X - .5) ** 2 + b * (Y - .5) ** 2 + 2 * m * (X - .5) * (Y - .5)
    v = np.where(4 * sz >= D, v, -np.inf)
    best = -np.inf
    global LAST_Z
    LAST_Z = None
    for i in np.argsort(-v)[:4]:
        if not np.isfinite(v[i]):
            continue

        def f(z):
            x, y = z
            szz = a * (x - .5) ** 2 + b * (y - .5) ** 2 + 2 * m * (x - .5) * (y - .5)
            if 4 * szz < D:
                return 1e9
            c = C(a, b, m, L, smin, x, y)
            return -c if np.isfinite(c) else 1e9
        r = minimize(f, [X[i], Y[i]], method="Nelder-Mead",
                     options={"xatol": 1e-9, "fatol": 1e-12, "maxiter": 400})
        for val, z in ((-r.fun, r.x), (v[i], (X[i], Y[i]))):
            if val > best:
                best, LAST_Z = val, (float(z[0]), float(z[1]))
    return best


def export(x, eps=2e-6):
    """Shifts for cert.py: argmax of each layer, moved slightly into the
    admissible set and rounded to 6 decimals."""
    a, b, m, h, k = x
    H = h + k
    D = max(0.0, b - H * H)
    sh = {}
    for key, L, sm, DD in (("p", h, 0.72 + eps, 0.0), ("pD", h, 0.72 + eps, D + eps),
                           ("q", k, 0.72 + eps, 0.0), ("qD", k, 0.72 + eps, D + eps),
                           ("H", H, b + eps, 0.0)):
        lay_max(a, b, m, L, sm, DD)
        if LAST_Z is None:          # no admissible grid shift (e.g. D-condition)
            continue
        sh[key] = ["%.6f" % LAST_Z[0], "%.6f" % LAST_Z[1]]
    for n in range(1, 4):
        for key, L, sm in (("h%d" % n, n * H + h, 0.72 + eps), ("k%d" % n, n * H + k, 0.72 + eps),
                           ("H%d" % (n + 1), (n + 1) * H, b + eps)):
            lay_max(a, b, m, L, sm, 0.0, 48)
            sh[key] = ["%.6f" % LAST_Z[0], "%.6f" % LAST_Z[1]]
    return {"point": ["%.6f" % v for v in x], "shifts": sh}


def C0(a, b, m):
    J = np.arange(-30, 31, dtype=float)
    A, B = np.meshgrid(J, J, indexing="ij")
    s = a * A * A + b * B * B + 2 * m * A * B
    return w(s[(A != 0) | (B != 0)]).sum()


def mstar(x, detail=False):
    a, b, m, h, k = x
    H = h + k
    D = max(0.0, b - H * H)
    tot = C0(a, b, m)
    Mh, MDh = lay_max(a, b, m, h, 0.72), lay_max(a, b, m, h, 0.72, D)
    Mk, MDk = lay_max(a, b, m, k, 0.72), lay_max(a, b, m, k, 0.72, D)
    pair = max(MDh + Mk, Mh + MDk)
    tot += pair
    rest = 0.0
    for n in range(1, 40):
        for L, sm, wt in ((n * H, b, 2), (n * H + h, 0.72, 1), (n * H + k, 0.72, 1)):
            ng = 96 if L < 2.5 else 16
            rest += wt * lay_max(a, b, m, L, sm, 0.0, ng)
    tot += rest
    if detail:
        return tot, dict(C0=C0(a, b, m), Mh=Mh, MDh=MDh, Mk=Mk, MDk=MDk, pair=pair, rest=rest, D=D)
    return tot


def polish(x0):
    def f(y):
        a, b, m, k = y
        if not (0.72 <= a <= b <= 2 and 0 <= m <= a / 2 and 0.54 <= k <= 1.3):
            return 0.0
        return -mstar((a, b, m, 0.54, k))
    r = minimize(f, x0, method="Nelder-Mead",
                 options={"xatol": 1e-5, "fatol": 1e-6, "maxfev": 120})
    return -r.fun, r.x.tolist()


if __name__ == "__main__" and len(sys.argv) > 2 and sys.argv[1] == "export":
    import json
    x = tuple(float(v) for v in sys.argv[2].split(","))
    print("M* (float) =", mstar(x))
    json.dump(export(x), open(sys.argv[3], "w"), indent=1)
    print(open(sys.argv[3]).read())
    sys.exit(0)

if __name__ == "__main__":
    pt = (1.17226, 1.20033, 0.03656, 0.54, 0.54145)
    v, d = mstar(pt, True)
    print("M* at", pt, "=", v)
    print(d)
    if len(sys.argv) > 1:
        starts = [(1.17226, 1.20033, 0.03656, 0.54145), (1.20428, 1.20428, 0.04048, 0.54046),
                  (1.11512, 1.21341, 0.03543, 0.54449), (1.15432, 1.16829, 0.03369, 0.54191),
                  (1.18, 1.19, 0.02, 0.545), (1.16, 1.21, 0.05, 0.542)]
        with Pool(6) as p:
            for v, x in sorted(p.map(polish, starts), reverse=True):
                print("%.6f" % v, np.round(x, 6).tolist())
