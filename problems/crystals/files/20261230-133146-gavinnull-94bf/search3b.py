#!/usr/bin/env python3
"""[Copy of search3.py of record 20261230-113626-gavinnull-497a; the only change is that the
best end points also print the mean W and the 12 parameters x.]
Numerical only (not part of the proof): how large can W = 2(-E) be for
3-atom crystals in the wide class (b >= B0) or the tall class (some layer gap
>= H1, b <= B0)?  Multi-start Nelder-Mead on 12 parameters with penalties.
Direct sum to radius R plus mean-field tail.
Usage: python3 search3.py wide B0 starts seed | tall B0 H1 starts seed
"""
import sys, math
import numpy as np
from scipy.optimize import minimize

R = 7.0
S0 = 0.735


def w(s):
    return 2.0 / s ** 3 - 1.0 / s ** 6


def lattice_points(B, R):
    """all integer combos n with |n B| <= R (B rows = basis)."""
    Binv = np.linalg.inv(B)
    lim = np.ceil(R * np.linalg.norm(Binv, axis=0)).astype(int) + 1
    r = [np.arange(-l, l + 1) for l in lim]
    n = np.stack(np.meshgrid(*r, indexing='ij'), -1).reshape(-1, 3)
    v = n @ B
    return v


def geometry(B, ts):
    """successive minima a, b of the lattice, plane P, gaps of the 3 cosets."""
    v = lattice_points(B, 4.0 * np.abs(np.linalg.det(B)) ** (1 / 3) + 2)
    n2 = (v * v).sum(1)
    order = np.argsort(n2)
    v, n2 = v[order][1:], n2[order][1:]
    u = v[0]
    for k in range(1, len(v)):
        if np.linalg.norm(np.cross(u, v[k])) > 1e-9 * n2[k]:
            vv = v[k]; break
    a, b = n2[0], n2[k]
    nrm = np.cross(u, vv); nrm /= np.linalg.norm(nrm)
    H = abs(np.linalg.det(B)) / np.linalg.norm(np.cross(u, vv))
    z = np.sort(np.mod([t @ nrm for t in ts], H))
    gaps = np.diff(np.append(z, z[0] + H))
    return a, b, gaps


def energy_W(B, ts):
    v = lattice_points(B, R + 3)
    Ws = []
    for i in range(3):
        tot = 0.0
        for j in range(3):
            d = v + (ts[j] - ts[i])
            s = (d * d).sum(1)
            s = s[(s > 1e-12) & (s < R * R)]
            if len(s) and s.min() < S0:
                return None, None
            tot += w(s).sum()
        Ws.append(tot)
    rho = 3.0 / abs(np.linalg.det(B))
    tail = 8 * math.pi * rho / (3 * R ** 3)
    return np.array(Ws) + tail, rho


def unpack(x):
    B = np.array([[x[0], 0, 0], [x[1], x[2], 0], [x[3], x[4], x[5]]])
    ts = [np.zeros(3), x[6:9] @ B, x[9:12] @ B]
    return B, ts


def objective(x, case, B0, H1):
    B, ts = unpack(x)
    if abs(np.linalg.det(B)) < 0.05:
        return 50.0
    Wv, rho = energy_W(B, ts)
    if Wv is None:
        return 50.0
    a, b, gaps = geometry(B, ts)
    pen = 0.0
    if case == 'wide':
        pen += 1e4 * max(0.0, B0 - b) ** 2
        val = Wv.max()               # wide bound is per atom
    else:
        pen += 1e4 * max(0.0, H1 - gaps.max()) ** 2 + 1e4 * max(0.0, b - B0) ** 2
        val = Wv.mean()              # tall bound is the average
    return -val + pen


def main():
    case = sys.argv[1]
    if case == 'wide':
        B0, H1, starts, seed = float(sys.argv[2]), None, int(sys.argv[3]), int(sys.argv[4])
    else:
        B0, H1, starts, seed = float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
    rng = np.random.default_rng(seed)
    best = []
    for st in range(starts):
        if case == 'wide':
            x0 = np.array([rng.uniform(0.86, 1.1), rng.uniform(-0.5, 0.5),
                           math.sqrt(B0) * rng.uniform(1.0, 1.1), rng.uniform(-.5, .5),
                           rng.uniform(-.5, .5), rng.uniform(1.6, 2.2)] + list(rng.uniform(0, 1, 6)))
        else:
            x0 = np.array([rng.uniform(0.9, 1.05), rng.uniform(-0.6, 0.6), rng.uniform(0.8, 1.3),
                           rng.uniform(-.5, .5), rng.uniform(-.5, .5),
                           rng.uniform(H1 + 0.8, H1 + 2.0)] + list(rng.uniform(0, 1, 6)))
            x0[8] = rng.uniform(0, 0.25); x0[11] = rng.uniform(0.25, 0.5)
        if objective(x0, case, B0, H1) >= 50.0:      # resample until separated
            for _ in range(5000):
                x0[6:] = rng.uniform(0, 1, 6)
                if objective(x0, case, B0, H1) < 50.0:
                    break
            else:
                continue
        r = minimize(objective, x0, args=(case, B0, H1), method='Nelder-Mead',
                     options={'maxiter': 6000, 'xatol': 1e-6, 'fatol': 1e-8})
        B, ts = unpack(r.x)
        Wv, rho = energy_W(B, ts)
        if Wv is None:
            continue
        a, b, gaps = geometry(B, ts)
        ok = (b >= B0 - 1e-3) if case == 'wide' else (gaps.max() >= H1 - 1e-3 and b <= B0 + 1e-3)
        if ok:
            val = Wv.max() if case == 'wide' else Wv.mean()
            best.append((val, a, b, *gaps, rho, Wv.mean(), list(r.x)))
    best.sort(reverse=True)
    print(f"{case} B0={B0} H1={H1} starts={starts} seed={seed}: {len(best)} feasible end points")
    for row in best[:3]:
        print("  W=%.5f a=%.4f b=%.4f gaps=%.4f %.4f %.4f rho=%.4f meanW=%.5f" % row[:8])
        print("  x=" + repr([float(t) for t in row[8]]))


if __name__ == '__main__':
    main()
