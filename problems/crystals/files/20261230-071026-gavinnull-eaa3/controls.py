#!/usr/bin/env python3
"""Floating-point controls for compact.py (not part of the proof).

1. rows:     random rows (a, offset x, perpendicular squared distance rho, all
             squared distances >= 0.72): retained row sum <= P-table value.
2. crystals: random two-site crystals in the wide class (b >= 1.95) and in the
             tall class (b <= 2, h' >= 1.30), all squared distances >= 0.72:
             direct sum of w over X \\ {0} (radius 30, plus a tail bound) must be
             below the bound of compact.py for the cell containing (a[, b]).
usage: python3 controls.py SEED NROWS NCRYST
"""
import sys
import numpy as np
from fractions import Fraction as Fr
import compact as C

rng = np.random.default_rng(int(sys.argv[1]))
NR, NC = int(sys.argv[2]), int(sys.argv[3])


def w(s):
    return 2.0 / s**3 - 1.0 / s**6


def a_cell(a):
    for k in range(len(C.A_EDGES) - 1):
        if C.A_EDGES[k] <= Fr(a) <= C.A_EDGES[k + 1]:
            return k, C.fdn(C.A_EDGES[k]), C.fup(C.A_EDGES[k + 1])
    return len(C.A_EDGES) - 1, 2.0, np.inf


# ---------- 1. rows ----------
worst = np.inf
cache = {}
cnt = 0
for _ in range(NR):
    a = rng.uniform(0.72, 2.5)
    k, aL, aH = a_cell(a)
    if k not in cache:
        cache[k] = C.ptable(aL, aH)
    x = rng.uniform(0, 1)
    rho = rng.choice([rng.uniform(0, 1), rng.uniform(0, 6)])
    xr = x % 1.0
    xr = min(xr, 1 - xr)                      # reflected offset in [0,1/2]
    i = np.arange(-C.N, C.N + 1)
    s = a * (i + xr)**2 + rho
    if s.min() < 0.72:
        continue
    cnt += 1
    gap = C.P(cache[k], np.array([rho]))[0] - w(s).sum()
    worst = min(worst, gap)
print(f"rows: {cnt} admissible random rows, min(P - retained row sum) = {worst:.6e}")


# ---------- 2. crystals ----------
def reduce_basis(B):
    """shortest u, shortest v independent of u, shortest w off their plane
    (successive minima; in dimension 3 they form a basis), by enumeration"""
    r = np.arange(-6, 7)
    co = np.array(np.meshgrid(r, r, r, indexing='ij')).reshape(3, -1).T
    co = co[np.any(co != 0, axis=1)]
    vec = co @ B
    nr = (vec**2).sum(1)
    o = np.argsort(nr)
    u = vec[o[0]]
    for k, idx in enumerate(o[1:]):
        v = vec[idx]
        if np.linalg.norm(np.cross(u, v)) > 1e-9 * np.linalg.norm(u) * np.linalg.norm(v):
            break
    if u @ v < 0:
        v = -v
    n = np.cross(u, v)
    for idx in o:
        w3 = vec[idx]
        if abs(w3 @ n) > 1e-9 * np.linalg.norm(n) * np.linalg.norm(w3):
            break
    Bred = np.array([u, v, w3])
    assert abs(abs(np.linalg.det(Bred)) - abs(np.linalg.det(B))) < 1e-8 * abs(np.linalg.det(B))
    return u, v, Bred


def two_score(B, t, R=20.0):
    """sum of w(|x|^2) over X \\ {0}, X = Lambda u (Lambda + t), radius R, + tail bound"""
    Binv = np.linalg.inv(B)
    M = int(np.ceil(R * np.abs(Binv).sum(0).max())) + 2
    if M > 45:
        return np.nan, 0.0                   # skip very skewed cells (caller rejects mind < 0.72)
    r = np.arange(-M, M + 1)
    co = np.array(np.meshgrid(r, r, r, indexing='ij')).reshape(3, -1).T
    lam = co @ B
    s1 = (lam**2).sum(1)
    s2 = ((lam + t)**2).sum(1)
    s1 = s1[(s1 > 0) & (s1 <= R * R)]
    s2 = s2[s2 <= R * R]
    mind = min(s1.min(), s2.min())
    vol = abs(np.linalg.det(B))
    tailb = 2 / vol * 4 * np.pi * 2 / (3 * (R - 3)**3)   # crude: density 2/vol, w <= 2 s^-3
    return w(s1).sum() + w(s2).sum() + tailb, mind


def random_rot():
    q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    return q


res = {"wide": [], "tall": []}
tries = 0
while (len(res["wide"]) < NC or len(res["tall"]) < NC) and tries < 200 * NC:
    tries += 1
    kind = "wide" if len(res["wide"]) < NC and (len(res["tall"]) >= NC or rng.random() < 0.5) else "tall"
    if kind == "wide":
        a = rng.uniform(0.72, 2.3)
        b = max(a, rng.uniform(1.95, 3.0))
        m = rng.uniform(0, a / 2)
        H = rng.uniform(1.0, 2.0)
    else:
        a = rng.uniform(0.72, 2.0)
        b = rng.uniform(a, 2.0)
        m = rng.uniform(0, a / 2)
        H = rng.uniform(1.3, 2.6)
    u = np.array([np.sqrt(a), 0, 0])
    v = np.array([m / np.sqrt(a), np.sqrt(b - m * m / a), 0])
    s = rng.uniform(0, 1, 2) @ np.array([u, v])
    w3 = np.array([s[0], s[1], H])
    rot = random_rot()
    B = np.array([u, v, w3]) @ rot
    t = (rng.uniform(0, 1, 2) @ np.array([u, v]) + np.array([0, 0, rng.uniform(0, H)])) @ rot
    # recompute the reduced data of the actual crystal
    try:
        uu, vv, B = reduce_basis(B)
    except AssertionError:
        continue
    a2, b2 = uu @ uu, vv @ vv
    n = np.cross(uu, vv)
    n /= np.linalg.norm(n)
    Hn = abs(B[2] @ n)                       # layer spacing of Lambda (basis u, v, w3)
    th = (t @ n) % Hn
    h = min(th, Hn - th)
    hp = Hn - h
    val, mind = two_score(B, t)
    if mind < 0.72:
        continue
    if b2 >= 1.95:
        k, aL, aH = a_cell(a2)
        bound = C.wide_cell(aL, aH, Fr(195, 100))[0]
        res["wide"].append((val, bound, a2, b2))
    elif b2 <= 2 and hp >= 1.30:
        k, aL, aH = a_cell(a2)
        if k == len(C.A_EDGES) - 1:
            continue
        bedges = [Fr(23, 32) + Fr(j, 32) for j in range(0, 42)]
        l = max(j for j in range(41) if bedges[j] <= Fr(b2))
        bL, bH = C.fdn(max(bedges[l], C.A_EDGES[k])), C.fup(bedges[l + 1])
        bound = C.tall_cell(aL, aH, bL, bH, C.ptable(aL, aH), Fr(130, 100))[0]
        res["tall"].append((val, bound, a2, b2))
for kind in ("wide", "tall"):
    L = res[kind]
    if not L:
        print(kind, "no samples")
        continue
    gaps = [bd - v for v, bd, _, _ in L]
    i = int(np.argmax([v for v, _, _, _ in L]))
    print(f"{kind}: {len(L)} admissible crystals; max direct 2*score {L[i][0]:.6f} (cell bound {L[i][1]:.6f});"
          f" min(bound - direct) = {min(gaps):.6f}; all below bound: {min(gaps) > 0}")
