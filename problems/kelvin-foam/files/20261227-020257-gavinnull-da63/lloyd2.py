# Does kappa = b*Lambda*sqrt(x) approach K for circumscribed polyhedra?  (GavinNull / Claude Opus 5.5)
# Lloyd iteration with exact planar face centroids for tangent-plane polyhedra (all support distances 1),
# then kappa - K is tracked; at the best iterate the exact face polygons give the (M2) ratio and the
# margin -D - (K/sqrt(x) - 2s^2/3).  Floating point; it only illustrates that kappa - K can be made small
# for a convex polyhedron family, it does not reproduce the record's mesh construction.
# Usage: python lloyd2.py
import math, sys, time
import numpy as np
import scipy
from scipy.spatial import ConvexHull

s = (36 * math.pi) ** (1 / 3); b = math.pi / 3
K = b * s * math.sqrt(10 * math.pi / 9)


def fib(m):
    i = np.arange(m) + .5
    ph = np.arccos(1 - 2 * i / m); th = math.pi * (1 + 5 ** .5) * i
    return np.c_[np.cos(th) * np.sin(ph), np.sin(th) * np.sin(ph), np.cos(ph)]


def step(nrm):
    h = ConvexHull(nrm)
    T = h.simplices
    # orient facets outward is irrelevant: vertex of the polyhedron = solution of n_i.v = 1 (i in triangle)
    V = np.linalg.solve(nrm[T], np.ones((len(T), 3, 1)))[..., 0]
    tt, kk = np.nonzero(np.ones_like(T, bool))
    t2 = h.neighbors[tt, kk]
    keep = tt < t2                                    # each polyhedron edge once
    tt, kk, t2 = tt[keep], kk[keep], t2[keep]
    i_ = T[tt, (kk + 1) % 3]; j_ = T[tt, (kk + 2) % 3]  # Delaunay edge (i,j) <-> polyhedron edge V[tt]V[t2]
    A, B = V[tt], V[t2]
    lam = np.linalg.norm(A - B, axis=1).sum()
    area = np.zeros(len(nrm)); cen = np.zeros_like(nrm)
    for f in (i_, j_):
        P = nrm[f]
        ar = np.linalg.norm(np.cross(A - P, B - P), axis=1) / 2
        np.add.at(area, f, ar)
        np.add.at(cen, f, ar[:, None] * (P + A + B) / 3)
    Atot = area.sum(); vol = Atot / 3
    S = Atot / vol ** (2 / 3); Lam = lam / vol ** (1 / 3); x = S - s
    newn = cen / area[:, None]
    newn /= np.linalg.norm(newn, axis=1)[:, None]
    return newn, b * Lam * math.sqrt(x), x


d = math.pi / (9 * math.sqrt(3)); B0 = 2 * s * s / 3
c6 = 5 / (18 * math.sqrt(3)); p6 = math.sqrt(8 * math.sqrt(3))


def measure(nrm):
    """Exact-polygon face data of the tangent polyhedron (support distances 1), scaled to unit volume:
    returns x, kappa-K, (M2) ratio and the margin -D - (K/sqrt(x) - 2s^2/3), as in falsify.py."""
    h = ConvexHull(nrm)
    T = h.simplices
    V = np.linalg.solve(nrm[T], np.ones((len(T), 3, 1)))[..., 0]
    order = np.argsort(T.ravel(), kind="stable")
    cuts = np.searchsorted(T.ravel()[order], np.arange(len(nrm) + 1))
    area = np.zeros(len(nrm)); I = np.zeros(len(nrm))
    for f in range(len(nrm)):
        X = V[order[cuts[f]:cuts[f + 1]] // 3]           # vertices of face f (unordered)
        n = nrm[f]
        u = np.cross(n, [1, 0, 0] if abs(n[0]) < .9 else [0, 1, 0]); u /= np.linalg.norm(u)
        w = np.cross(n, u)
        xy = np.c_[(X - n) @ u, (X - n) @ w]
        xy -= xy.mean(0)
        xy = xy[np.argsort(np.arctan2(xy[:, 1], xy[:, 0]))]
        x0, y0 = xy[:, 0], xy[:, 1]; x1, y1 = np.roll(x0, -1), np.roll(y0, -1)
        cr = x0 * y1 - x1 * y0
        A = cr.sum() / 2
        cx = ((x0 + x1) * cr).sum() / (6 * A); cy = ((y0 + y1) * cr).sum() / (6 * A)
        Ip = ((y0 ** 2 + y0 * y1 + y1 ** 2 + x0 ** 2 + x0 * x1 + x1 ** 2) * cr).sum() / 12
        area[f] = A; I[f] = Ip - A * (cx * cx + cy * cy)
    tt, kk = np.nonzero(np.ones_like(T, bool))
    t2 = h.neighbors[tt, kk]
    keep = tt < t2
    tt, kk, t2 = tt[keep], kk[keep], t2[keep]
    i_ = T[tt, (kk + 1) % 3]; j_ = T[tt, (kk + 2) % 3]
    ln = np.linalg.norm(V[tt] - V[t2], axis=1)
    beta = np.arccos(np.clip((nrm[i_] * nrm[j_]).sum(1), -1, 1))
    vol = area.sum() / 3; sc = vol ** (-1 / 3)
    a = area * sc ** 2; I = I * sc ** 4
    S = a.sum(); Lam = ln.sum() * sc; D = (ln * (beta - math.pi / 3)).sum() * sc; x = S - s
    L = 2 * Lam / (p6 * S)
    J = np.minimum(I, 15 * c6 * a / L ** 2)
    m2 = Lam ** 2 * J.sum() / (5 * S ** 3 / 9 + math.sqrt(3) / 2 * S ** 4 / Lam ** 2)
    return x, b * Lam * math.sqrt(x) - K, m2, -D - (K / math.sqrt(x) - B0), S, Lam, J.sum()


t0 = time.time()
print(f"# python {sys.version.split()[0]}, numpy {np.__version__}, scipy {scipy.__version__}")
print(f"K={K:.10f}")
for m, its in ((300, 3000), (1000, 3000), (3000, 2000), (10000, 1200), (30000, 600)):
    nrm = fib(m)
    best = (1e9, 0, 0)
    bestn = nrm
    log = []
    for it in range(its + 1):
        nrm2, kap, x = step(nrm)
        if kap - K < best[0]:
            best = (kap - K, x, it); bestn = nrm
        if it in (0, 10, 100, 300, 1000, 2000, 3000) or it == its:
            log.append(f"it{it}:{kap - K:.4f}")
        nrm = nrm2
    print(f"m={m:6d} best kappa-K={best[0]:.5f} at it {best[2]}, x={best[1]:.3e}, sqrt(x)={math.sqrt(best[1]):.4f}, "
          f"(kappa-K)/sqrt(x)={best[0] / math.sqrt(best[1]):.3f} | {' '.join(log)}  [{time.time() - t0:.0f}s]", flush=True)
    xm, km, m2, mD, S, Lam, sJ = measure(bestn)
    print(f"         polygon check at it {best[2]}: x={xm:.12f} kappa-K={km:.12f} S={S:.12f} Lambda={Lam:.10f} "
          f"sumJ={sJ:.12f} M2ratio={m2:.8f} -D-(K/sqrt(x)-B0)={mD:+.4f}", flush=True)
