"""Float control: -2E by direct 3D summation (radius R, r^-6 continuum tail)
versus the layer formula of lay3.py / search3.energy, at the spec points."""
import sys, json, numpy as np
from fractions import Fraction as F
import search3

R = float(sys.argv[1]) if len(sys.argv) > 1 else 14.0


def direct(x):
    a, b, m = x[:3]
    h = x[3:6]
    p = x[6:12].reshape(3, 2)
    ux, vx, vy = np.sqrt(a), m / np.sqrt(a), np.sqrt(b - m * m / a)
    cart = lambda q: np.array([q[0] * ux + q[1] * vx, q[1] * vy])
    s = p.sum(0)
    B = np.array([[ux, 0, 0], [vx, vy, 0], [*cart(s), h.sum()]])  # rows = basis vectors
    atoms = [np.zeros(3), np.r_[cart(p[0]), h[0]], np.r_[cart(p[0] + p[1]), h[0] + h[1]]]
    vol = abs(np.linalg.det(B))
    n = int(R / min(np.sqrt(a), vy, h.sum() / 2)) + 4
    I = np.arange(-n, n + 1)
    G = np.array(np.meshgrid(I, I, I, indexing='ij')).reshape(3, -1).T @ B
    tot = 0.0
    for i in range(3):
        for j in range(3):
            d = G + atoms[j] - atoms[i]
            r2 = (d * d).sum(1)
            r2 = r2[(r2 > 1e-12) & (r2 < R * R)]
            s3 = r2 ** -3
            tot += (2 * s3 - s3 * s3).sum()
    rho = 3 / vol
    return tot / 3 + 8 * np.pi * rho / (3 * R ** 3)


for fn in sys.argv[2:]:
    sp = json.load(open(fn))
    x = np.array([float(F(sp['a'])), float(F(sp['b'])), float(F(sp['m']))] + [float(F(t)) for t in sp['h']] +
                 [float(F(t)) for q in sp['p'] for t in q])
    print('%s: layer formula %.7f   direct 3D (R=%g) %.7f' % (fn, search3.energy(x, hmax=10.0)[0], R, direct(x)))
