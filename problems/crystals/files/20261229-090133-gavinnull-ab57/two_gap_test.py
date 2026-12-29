"""Adversarial numerical test of Bai's two-gap comparison (PROOF.md f1cbecf, 'Two-gap comparison'):
  claim:  A*[E - (E_B(p,h)+E_B(q,h'))/2] >= (4 S + 69 D^2)/100
  on 0.855 <= a <= b <= 1.032, b <= c <= a+b, arbitrary p,q, 0.62 <= h,h' <= 0.90.
Searches minima of  (i) A*Delta,  (ii) A*Delta - floor,  (iii) A*Delta / floor  by multistart L-BFGS-B.
Run: python two_gap_test.py NSTARTS NPROC SEED
"""
import sys, time
import numpy as np
from multiprocessing import Pool
from scipy.optimize import minimize
from bai_numeric import Plane, two_gap_diff, two_gap_claimed_floor


def unpack(x):
    x = np.clip(x, 0, 1)
    a = 0.855 + 0.177 * x[0]
    b = a + (1.032 - a) * x[1]
    c = b + a * x[2]
    p = (x[3], x[4]); q = (x[5], x[6])
    h = 0.62 + 0.28 * x[7]; hp = 0.62 + 0.28 * x[8]
    return a, b, c, p, q, h, hp


def evaluate(x):
    a, b, c, p, q, h, hp = unpack(x)
    P = Plane(a, b, c, K=8)
    d = two_gap_diff(P, p, q, h, hp)
    fl = two_gap_claimed_floor(P, p, q, h, hp)
    return d, fl


def obj(x, mode):
    d, fl = evaluate(x)
    if mode == 0:
        return d
    if mode == 1:
        return d - fl
    return d / fl if fl > 1e-9 else 1e3


def run(args):
    seed, mode = args
    rng = np.random.default_rng(seed)
    x0 = rng.random(9)
    r = minimize(obj, x0, args=(mode,), method='L-BFGS-B', bounds=[(0, 1)] * 9,
                 options={'maxiter': 300, 'eps': 1e-7})
    d, fl = evaluate(r.x)
    return mode, seed, r.fun, d, fl, r.x


if __name__ == '__main__':
    n, nproc, seed0 = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    t0 = time.time()
    # random sampling first
    rng = np.random.default_rng(seed0)
    X = rng.random((20000, 9))
    with Pool(nproc) as pool:
        vals = pool.map(evaluate, list(X), chunksize=200)
    vals = np.array(vals)
    ratio = np.where(vals[:, 1] > 1e-9, vals[:, 0] / np.maximum(vals[:, 1], 1e-300), np.inf)
    print(f"random sample of {len(X)} points (seed {seed0}):")
    print(f"  min A*Delta = {vals[:,0].min():.6e};  min A*Delta - floor = {(vals[:,0]-vals[:,1]).min():.6e};"
          f"  min ratio A*Delta/floor = {ratio.min():.4f}")
    jobs = [(seed0 * 100000 + i, mode) for mode in (0, 1, 2) for i in range(n)]
    with Pool(nproc) as pool:
        res = pool.map(run, jobs, chunksize=1)
    for mode, name in [(0, 'A*Delta'), (1, 'A*Delta - floor'), (2, 'A*Delta / floor')]:
        rs = sorted([r for r in res if r[0] == mode], key=lambda r: r[2])
        print(f"\nmultistart L-BFGS-B, objective {name}, {len(rs)} starts; best 3:")
        for r in rs[:3]:
            a, b, c, p, q, h, hp = unpack(r[5])
            print(f"  obj={r[2]:.6e}  A*Delta={r[3]:.6e}  floor={r[4]:.6e}  a={a:.4f} b={b:.4f} c={c:.4f} "
                  f"p=({p[0]:.4f},{p[1]:.4f}) q=({q[0]:.4f},{q[1]:.4f}) h={h:.4f} h'={hp:.4f}")
    # sharpness of each constant separately
    print("\nseparate constants:")
    best_S = np.inf; best_D = np.inf
    rng = np.random.default_rng(seed0 + 7)
    for _ in range(4000):
        x = rng.random(9)
        x[8] = x[7]  # D = 0
        a, b, c, p, q, h, hp = unpack(x)
        P = Plane(a, b, c, K=8)
        fl = two_gap_claimed_floor(P, p, q, h, hp)
        if fl > 1e-12:
            best_S = min(best_S, two_gap_diff(P, p, q, h, hp) / (fl * 100 / 4))
        y = rng.random(9)
        y[5] = (1 - y[3]) % 1; y[6] = (1 - y[4]) % 1  # p+q in P, S = 0
        a, b, c, p, q, h, hp = unpack(y)
        P = Plane(a, b, c, K=8)
        D = (hp - h) / 2
        if D * D > 1e-8:
            best_D = min(best_D, two_gap_diff(P, p, q, h, hp) / D ** 2)
    print(f"  D = 0: min of A*Delta / S over 4000 samples = {best_S:.4f}  (claimed coefficient 0.04)")
    print(f"  S = 0: min of A*Delta / D^2 over 4000 samples = {best_D:.4f}  (claimed coefficient 0.69)")
    print(f"\nelapsed {time.time()-t0:.0f} s")
