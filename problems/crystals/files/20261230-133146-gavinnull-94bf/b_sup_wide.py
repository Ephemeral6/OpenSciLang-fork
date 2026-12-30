"""Float (non-rigorous) maximisation of Bai's single-step majorant B(p,h) over steps with
a <= b <= c <= a+b, 2 <= b <= BMAX, p in the triangle 0,u,v, 0.54 <= h <= 1.35 and all
squared distances in the plane and across the step >= 0.72 (the region of cover6_wide.py).
B = P0 + P1(p,h) + S+(2h) + sum_{n>=3} S(nh) in score units (w(x) = 2x^-3 - x^-6), as
defined in record 20261230-033736-gavinnull-0d11.  The function B is copied from b_sup.py
of record 20261230-115458-gavinnull-2f9c; only the starts and the penalty differ.
Usage: python b_sup_wide.py NSTART SEED [BMAX]
"""
import sys, math
import numpy as np
from scipy.optimize import minimize

N = 60
I, J = np.meshgrid(np.arange(-N, N + 1), np.arange(-N, N + 1), indexing='ij')
T = 120 ** (1 / 3)
ZTAIL = sum(1.0 / k ** 4 for k in range(400, 200000))


def w(x):
    return 2 * x ** -3 - x ** -6


def B(a, b, c, s, t, h):
    m = 0.5 * (a + b - c)
    q = a * I * I + b * J * J + 2 * m * I * J
    P0 = 0.5 * w(q[q > 0]).sum()
    qp = a * (s - I) ** 2 + b * (t - J) ** 2 + 2 * m * (s - I) * (t - J) + h * h
    P1 = w(qp).sum()
    x = q + 4 * h * h
    R = 1 + np.exp(-T * x) * (2 * x ** 3 * (1 + T * x + (T * x) ** 2 / 2)
                              - sum((T * x) ** k / math.factorial(k) for k in range(6)))
    Sp = (2 * x ** -3 - R * x ** -6).sum()
    A = math.sqrt(a * b - m * m)
    far = sum(2 * ((q + (n * h) ** 2) ** -3).sum() for n in range(3, 60))
    far += math.pi / (A * h ** 4) * (sum(1.0 / k ** 4 for k in range(60, 400)) + ZTAIL)
    return P0 + P1 + Sp + far


def mind(a, b, c, s, t, h):
    m = 0.5 * (a + b - c)
    k = np.arange(-3, 4)
    i, j = np.meshgrid(k, k, indexing='ij')
    q = a * i * i + b * j * j + 2 * m * i * j
    qp = a * (s - i) ** 2 + b * (t - j) ** 2 + 2 * m * (s - i) * (t - j) + h * h
    return min(q[q > 0].min(), qp.min())


def penalty(v, bmax):
    a, b, c, s, t, h = v
    pen = max(0, a - b) + max(0, b - c) + max(0, c - a - b) + max(0, 2 - b) + max(0, b - bmax)
    pen += max(0, 0.54 - h) + max(0, h - 1.35) + max(0, -s) + max(0, -t) + max(0, s + t - 1)
    if a > 0.3 and h > 0.3 and c <= a + b:
        pen += max(0, 0.72 - mind(*v))
    return pen


def run(nstart, seed, bmax):
    rng = np.random.default_rng(seed)
    # structured starts: rectangular-ish planes with p near the centre, low and mid heights
    starts = [(0.95, 2.0, 2.95, 0.5, 0.5, 0.56), (0.95, 2.0, 2.95, 0.5, 0.5, 0.75),
              (0.85, 2.0, 2.5, 0.4, 0.5, 0.6), (1.0, 2.0, 3.0, 0.5, 0.5, 0.9),
              (2.0, 2.0, 2.0, 1 / 3, 1 / 3, 0.6), (1.4, 2.0, 2.6, 0.45, 0.45, 0.6)]
    while len(starts) < nstart + 6:
        a = rng.uniform(0.72, 2.0); b = rng.uniform(2.0, bmax); c = rng.uniform(b, a + b)
        s, t = rng.random(2); h = rng.uniform(0.54, 1.0)
        if s + t > 1 or mind(a, b, c, s, t, h) < 0.72:
            continue
        starts.append((a, b, c, s, t, h))
    best = (-1, None)
    for v0 in starts:
        f = lambda v: -B(*v) + 1e3 * penalty(v, bmax) if v[5] > 0.3 and v[0] > 0.5 and v[2] <= v[0] + v[1] + 0.5 else 1e3
        r = minimize(f, np.array(v0), method='Nelder-Mead',
                     options=dict(xatol=1e-7, fatol=1e-10, maxiter=4000, maxfev=6000))
        val = B(*r.x); pen = penalty(r.x, bmax)
        print(f"start {np.round(v0, 4).tolist()} -> B={val:.6f} pen={pen:.1e} x={np.round(r.x, 6).tolist()}",
              flush=True)
        if pen < 1e-6 and val > best[0]:
            best = (val, r.x)
    print(f"best B = {best[0]:.6f} at {np.round(best[1], 6).tolist()} (feasible to 1e-6; bmax = {bmax})")


if __name__ == '__main__':
    run(int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]) if len(sys.argv) > 3 else 2.95)
