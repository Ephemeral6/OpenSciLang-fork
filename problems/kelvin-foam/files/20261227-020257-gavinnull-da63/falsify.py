# Numerical falsification tests (GavinNull / Claude Opus 5.5) for kelvin-angle-limit.  Floating point;
# a counterexample search, NOT a proof.  Tests on unit-volume convex polyhedra:
#   (N1)  kappa = b*Lambda*sqrt(x) >= K - O(x)       (near-sphere end; x = S - s)
#   (M2)  Lambda^2 * sum_F J_F >= 5 S^3/9 + sqrt3/2 S^4/Lambda^2,  J_F = min(I_F, 15 c6 a_F / L^2)
#   (E)   D <= d S^2 + 8.3/S                           (needle end)
# Families: Lloyd-relaxed circumscribed polyhedra (tangent planes), random tangent planes, random
# inscribed hulls, jittered support distances, elongated random hulls, and hill-climbing that
# adversarially maximises D - dS^2 - 8.3/S and minimises the (M2) ratio over small polytopes.
# Usage: python falsify.py [seed]      (numpy + scipy; single thread)
import sys, time, math
import numpy as np
from scipy.spatial import ConvexHull, HalfspaceIntersection

rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
s = (36 * math.pi) ** (1 / 3); b = math.pi / 3; d = math.pi / (9 * math.sqrt(3))
K = b * s * math.sqrt(10 * math.pi / 9); B0 = 2 * s * s / 3
c6 = 5 / (18 * math.sqrt(3)); p6 = math.sqrt(8 * math.sqrt(3))


def poly_from_points(P):
    """faces (merged coplanar facets) of conv(P) -> dict of unit-volume measures."""
    h = ConvexHull(P)
    eq = h.equations
    # group coplanar neighbouring triangles (union-find over the facet adjacency)
    par = list(range(len(eq)))

    def root(i):
        while par[i] != i:
            par[i] = par[par[i]]; i = par[i]
        return i
    for t in range(len(eq)):
        for t2 in h.neighbors[t]:
            if abs(eq[t] - eq[t2]).max() < 1e-10:
                par[root(t)] = root(t2)
    key = {}
    gid = np.array([key.setdefault(root(t), len(key)) for t in range(len(eq))])
    vol = h.volume
    sc = vol ** (-1 / 3)
    Q = P * sc
    S = 0.0; I_list = []; a_list = []
    for g in range(len(key)):
        tris = np.where(gid == g)[0]
        n = eq[tris[0], :3]
        vs = np.unique(h.simplices[tris].ravel())
        X = Q[vs]
        c0 = X.mean(0)
        u = np.cross(n, [1, 0, 0] if abs(n[0]) < .9 else [0, 1, 0]); u /= np.linalg.norm(u)
        w = np.cross(n, u)
        xy = np.c_[(X - c0) @ u, (X - c0) @ w]
        o = np.argsort(np.arctan2(xy[:, 1], xy[:, 0]))
        xy = xy[o]
        x0, y0 = xy[:, 0], xy[:, 1]; x1, y1 = np.roll(x0, -1), np.roll(y0, -1)
        cr = x0 * y1 - x1 * y0
        A = cr.sum() / 2
        cx = ((x0 + x1) * cr).sum() / (6 * A); cy = ((y0 + y1) * cr).sum() / (6 * A)
        Ixx = ((y0 ** 2 + y0 * y1 + y1 ** 2) * cr).sum() / 12
        Iyy = ((x0 ** 2 + x0 * x1 + x1 ** 2) * cr).sum() / 12
        Ipolar = Ixx + Iyy - A * (cx * cx + cy * cy)
        S += A; a_list.append(A); I_list.append(Ipolar)
    Lam = 0.0; D = 0.0
    for t in range(len(eq)):
        for j in range(3):
            t2 = h.neighbors[t, j]
            if t2 < t or gid[t2] == gid[t]:
                continue
            e = [v for k2, v in enumerate(h.simplices[t]) if k2 != j]
            l = np.linalg.norm(Q[e[0]] - Q[e[1]])
            cb = np.clip(eq[t, :3] @ eq[t2, :3], -1, 1)
            beta = math.acos(cb)
            Lam += l; D += l * (beta - math.pi / 3)
    a = np.array(a_list); I = np.array(I_list)
    L = 2 * Lam / (p6 * S)
    J = np.minimum(I, 15 * c6 * a / L ** 2)
    m2 = Lam ** 2 * J.sum() / (5 * S ** 3 / 9 + math.sqrt(3) / 2 * S ** 4 / Lam ** 2)
    x = S - s
    return dict(F=len(key), S=S, x=x, Lam=Lam, D=D, kappa=b * Lam * math.sqrt(max(x, 0)), m2=m2,
                Ebound=d * S * S + 8.3 / S - D)


def tangent_poly(nrm, hsup=None):
    if hsup is None:
        hsup = np.ones(len(nrm))
    hs = np.c_[nrm, -hsup]
    hi = HalfspaceIntersection(hs, np.zeros(3))
    return hi.intersections


def lloyd(nrm, iters):
    for _ in range(iters):
        h = ConvexHull(nrm)                      # Delaunay on the sphere
        V = np.linalg.solve(nrm[h.simplices], np.ones((len(h.simplices), 3))[..., None])[..., 0]
        acc = np.zeros_like(nrm); wsum = np.zeros(len(nrm))
        for t, tri in enumerate(h.simplices):    # approximate face centroid: area-weighted vertex fan
            for i in tri:
                acc[i] += V[t]; wsum[i] += 1
        nrm = acc / wsum[:, None]
        nrm /= np.linalg.norm(nrm, axis=1)[:, None]
    return nrm


def sphere_pts(m):
    X = rng.normal(size=(m, 3)); return X / np.linalg.norm(X, axis=1)[:, None]


def fib(m):
    i = np.arange(m) + .5
    ph = np.arccos(1 - 2 * i / m); th = math.pi * (1 + 5 ** .5) * i
    return np.c_[np.cos(th) * np.sin(ph), np.sin(th) * np.sin(ph), np.cos(ph)]


worst = dict(kappa_minus_K=1e9, m2=1e9, Ebound=1e9)


def note(tag, r):
    worst['m2'] = min(worst['m2'], r['m2']); worst['Ebound'] = min(worst['Ebound'], r['Ebound'])
    if r['x'] < .05:
        worst['kappa_minus_K'] = min(worst['kappa_minus_K'], r['kappa'] - K)
    print(f"{tag:34s} F={r['F']:6d} x={r['x']:.3e} kappa-K={r['kappa'] - K:+.4f} "
          f"(kappa-K)/sqrt(x)={(r['kappa'] - K) / math.sqrt(r['x']):7.3f} -D-(K/sqrt(x)-B0)={-r['D'] - K / math.sqrt(r['x']) + B0:+.4f} "
          f"M2ratio={r['m2']:.4f} Emargin={r['Ebound']:.3f}", flush=True)


T0 = time.time()
print(f"s={s:.12f} d={d:.12f} K={K:.12f} B0={B0:.6f}")
print("== circumscribed, Lloyd-relaxed (Fibonacci start) ==")
for m in (100, 300, 1000, 3000, 10000, 30000):
    nr = fib(m)
    note(f"fib m={m} raw", poly_from_points(tangent_poly(nr)))
    nr = lloyd(nr, 60 if m <= 10000 else 25)
    note(f"fib m={m} lloyd", poly_from_points(tangent_poly(nr)))
print("== random tangent planes / jittered supports / inscribed hulls ==")
for m in (300, 3000):
    nr = sphere_pts(m)
    note(f"random tangent m={m}", poly_from_points(tangent_poly(nr)))
    nl = lloyd(fib(m), 40)
    for eps in (1e-3, 1e-2):
        note(f"lloyd m={m} support jitter {eps}", poly_from_points(tangent_poly(nl, 1 + eps * rng.normal(size=m))))
    note(f"inscribed hull of lloyd m={m}", poly_from_points(nl))
    note(f"inscribed hull random m={m}", poly_from_points(sphere_pts(m)))
print("== elongated random hulls (needle end) ==")
for prof in ("cone", "bicone", "prism"):
    for j in (3, 4, 6):
        for H in (20.0, 200.0, 2000.0):
            z = np.linspace(0, 1, 60)
            f = {"cone": z, "bicone": 1 - abs(2 * z - 1), "prism": np.ones_like(z)}[prof] + 1e-3
            ang = 2 * math.pi * np.arange(j) / j + rng.normal(scale=.05, size=j)
            pts = np.concatenate([np.c_[f[k] * np.cos(ang), f[k] * np.sin(ang), np.full(j, z[k] * H)] for k in range(60)])
            pts[:, :2] *= 1 + 0.02 * rng.normal(size=(len(pts), 1))
            r = poly_from_points(pts)
            print(f"  {prof:6s} j={j} H={H:7.1f}: S={r['S']:10.3f} D/S^2={r['D'] / r['S'] ** 2:.6f} (d={d:.6f}) "
                  f"dS^2+8.3/S-D={r['Ebound']:.4f}")
            worst['Ebound'] = min(worst['Ebound'], r['Ebound'])
print("== hill climbing on small polytopes (adversarial) ==")


def climb(nv, obj, steps, scale):
    P = rng.normal(size=(nv, 3))
    best = obj(poly_from_points(P))
    for k in range(steps):
        Q = P + scale * (1 - k / steps) * rng.normal(size=P.shape) * (rng.random(size=(nv, 1)) < .3)
        try:
            v = obj(poly_from_points(Q))
        except Exception:
            continue
        if v < best:
            best, P = v, Q
    return best, poly_from_points(P)


for nv in (4, 5, 6, 8, 12):
    for rep in range(3):
        v, r = climb(nv, lambda r: r['Ebound'], 1500, .3)
        worst['Ebound'] = min(worst['Ebound'], v)
        print(f"  max D-dS^2-8.3/S, nv={nv} rep={rep}: min margin={v:.4f}  (S={r['S']:.3f}, D={r['D']:.3f}, D/S^2={r['D'] / r['S'] ** 2:.4f})")
for nv in (6, 8, 12, 20, 40):
    for rep in range(2):
        v, r = climb(nv, lambda r: r['m2'], 1500, .2)
        worst['m2'] = min(worst['m2'], v)
        print(f"  min M2 ratio, nv={nv} rep={rep}: {v:.5f}  (F={r['F']}, S={r['S']:.3f})")
print("WORST:", {k: round(v, 6) for k, v in worst.items()}, f"time {time.time() - T0:.0f}s")
print("expected if claims hold: kappa_minus_K > ~0 for small x, m2 >= 1, Ebound >= 0")
