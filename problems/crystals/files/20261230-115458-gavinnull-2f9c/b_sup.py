"""Float (non-rigorous) maximisation of Bai's single-step majorant B(p,h) over local
steps with h in [0.62,0.90], to see how far the threshold LOCAL_THR of cover6_n3.py
is above the actual supremum.  B = P0 + P1(p,h) + S+(2h) + sum_{n>=3} S(nh) in score
units (w(x) = 2x^-3 - x^-6), as defined in record 20261230-033736-gavinnull-0d11.
Usage: python b_sup.py NSTART SEED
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


def coords(a, b, c, s, t, h):
    m = 0.5 * (a + b - c)
    sq = lambda x, y: a * x * x + b * y * y + 2 * m * x * y + h * h
    d, e, f = sq(s, t), sq(s - 1, t), sq(s, t - 1)
    return d, e, f, e + f - d + a + b - c


def penalty(v, chart):
    a, b, c, s, t, h = v
    d, e, f, g = coords(a, b, c, s, t, h)
    X = (a, b, c, d, e, f) if chart == 0 else (a, b, d, e, f, g)
    pen = sum(max(0, 0.855 - x) + max(0, x - 1.032) for x in X)
    pen += max(0, a - b) + max(0, b - c) + max(0, c - a - b)
    pen += max(0, 0.62 - h) + max(0, h - 0.90) + max(0, -s) + max(0, -t) + max(0, s + t - 1)
    return pen


def run(nstart, seed):
    rng = np.random.default_rng(seed)
    aH = 0.971273861 ** 2; hH = 0.971273861 * 1.632763 / 2
    aF = 0.971233695 ** 2
    starts = [((aH, aH, aH, 1 / 3, 1 / 3, hH), 0), ((aF, aF, 2 * aF, 0.5, 0.5, math.sqrt(aF / 2)), 1)]
    for k in range(nstart):
        ch = k % 2
        v0 = np.array(starts[ch][0]) * (1 + rng.uniform(-0.03, 0.03, 6))
        starts.append((tuple(v0), ch))
    best = {0: (-1, None), 1: (-1, None)}
    for v0, ch in starts:
        f = lambda v: -B(*v) + 1e3 * penalty(v, ch) if v[5] > 0.3 and v[0] > 0.5 else 1e3
        r = minimize(f, np.array(v0), method='Nelder-Mead',
                     options=dict(xatol=1e-7, fatol=1e-10, maxiter=4000, maxfev=6000))
        val = B(*r.x); pen = penalty(r.x, ch)
        print(f"chart {ch} start {np.round(v0, 4).tolist()} -> B={val:.6f} pen={pen:.1e} x={np.round(r.x, 6).tolist()}",
              flush=True)
        if pen < 1e-9 and val > best[ch][0]:
            best[ch] = (val, r.x)
    for ch in (0, 1):
        print(f"chart {ch} ({'triangular' if ch == 0 else 'square'}): best B = {best[ch][0]:.6f} at "
              f"{np.round(best[ch][1], 6).tolist()}")


if __name__ == '__main__':
    run(int(sys.argv[1]), int(sys.argv[2]))
