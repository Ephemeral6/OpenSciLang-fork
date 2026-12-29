#!/usr/bin/env python3
"""Upper bounds K(d; r1, r2) on the number of points x_j with r1 <= |x_j| <= r2 (centre at 0),
when all pairwise distances (incl. to the centre) are >= d.  Two points p, q in the shell with
|p - q| >= d satisfy cos angle(p, q) <= s := max over corners (u, v) in {r1, r2}^2 of
(u^2 + v^2 - d^2) / (2uv)  (the expression is convex in u and in v for u, v >= d).
  dim 2: K = floor(2 pi / arccos s)  (exact angular argument).
  dim 3: K = min(Delsarte LP bound (floating point, Legendre degree <= 40, s rounded up to 1e-3, bound rounded down after +1e-6),
                 12 if s < cos 57.1367031 deg (Musin-Tarasov, 13 points),
                 13 if s < cos 55.6705700 deg (Musin-Tarasov, 14 points)).
Floating point: these caps are used only in numerical LP experiments.
"""
import numpy as np
from functools import lru_cache
from scipy.optimize import linprog
from numpy.polynomial import legendre as L

COS13 = np.cos(np.radians(57.1367031))
COS14 = np.cos(np.radians(55.6705700))


@lru_cache(maxsize=None)
def delsarte3(s, deg=40):
    if s >= 1:
        return np.inf
    if s < -0.999:
        return 1.0
    t = np.concatenate([np.linspace(-1, s, 3000)])
    P = np.array([L.legval(t, np.eye(deg + 1)[l]) for l in range(deg + 1)]).T  # rows t, cols l
    # variables f_1..f_deg >= 0 (f_0 = 1); f(t) = 1 + sum f_l P_l(t) <= 0 on [-1, s]; min f(1) = 1 + sum f_l
    c = np.ones(deg)
    res = linprog(c, A_ub=P[:, 1:], b_ub=-np.ones(len(t)), bounds=[(0, None)] * deg, method='highs')
    if res.status != 0:
        return np.inf
    return 1 + res.fun


def smax(d, r1, r2):
    best = -1
    for u in (r1, r2):
        for v in (r1, r2):
            best = max(best, (u * u + v * v - d * d) / (2 * u * v))
    return best


def cap(dim, d, r1, r2):
    s = smax(d, r1, r2)
    if s >= 1:
        return np.inf
    if dim == 2:
        return float(np.floor(2 * np.pi / np.arccos(s) + 1e-9))
    k = np.floor(delsarte3(float(np.ceil(s * 1000 - 1e-9) / 1000)) + 1e-6)
    if s < COS13:
        k = min(k, 12)
    elif s < COS14:
        k = min(k, 13)
    return float(k)


if __name__ == '__main__':
    print('Delsarte bound, s = 1/2 (3D kissing):', delsarte3(0.5))
    for d in [0.738863, 0.9, 0.95, 0.97]:
        print(d, [(r2, cap(3, d, d, r2)) for r2 in [d * 1.0, 0.975, 1.0, 1.05, 1.1, 1.2, 1.3, 1.4]])
    print('2D:', [(r2, cap(2, 0.95, 0.95, r2)) for r2 in [0.95, 1.0, 1.1, 1.3, 1.6]])
