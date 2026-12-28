#!/usr/bin/env python3
"""Limit of the (H1)+(H2) route: centrally symmetric configurations X = {0, +-a e, +-y_i}.
Central symmetry about x1 = 0 makes the force on x1 exactly zero, so (H1) holds exactly.
If additionally all distances are >= a and E_1 <= -1, no argument that uses only (H1), (H2) and
'all distances >= a' can exclude this a.

  python3 witness.py search A SEED OUT.json     # penalty + L-BFGS (numpy, scipy)
  python3 witness.py check OUT.json             # exact integer / rational check, standard library
"""
import sys, json, math
from fractions import Fraction as Fr

SCALE = 2**30

def full_set(Y, a):
    pts = [(0, 0, 0), (a, 0, 0), (-a, 0, 0)]
    for y in Y:
        pts.append(tuple(y)); pts.append(tuple(-t for t in y))
    return pts

def check(fn):
    d = json.load(open(fn))
    a = Fr(d['a']); S = d['scale']
    Y = [tuple(Fr(c, S) for c in y) for y in d['half']]
    pts = full_set(Y, a)
    n = len(pts)
    # exact squared distances (common denominator S^2 a_den^2 handled by Fraction)
    a2 = a * a
    worst = None; bad = 0
    for i in range(n):
        for j in range(i + 1, n):
            d2 = sum((pts[i][k] - pts[j][k])**2 for k in range(3))
            r = d2 / a2
            if worst is None or r < worst[0]: worst = (r, i, j)
            if d2 < a2: bad += 1
    E1 = Fr(0)
    for p in pts[1:]:
        r2 = sum(t * t for t in p)
        E1 += 1 / r2**6 - 2 / r2**3
    # force on x1 = sum_j V'(r_j) x_j / r_j: zero by symmetry; verify pairing exactly
    sym = all(tuple(-t for t in pts[k]) == pts[k + 1] for k in range(1, n, 2))
    print('points', n, ' pairs', n * (n - 1) // 2, ' a =', a, '=', float(a))
    print('violations (d^2 < a^2):', bad, '  min d^2/a^2 =', float(worst[0]), 'at pair', worst[1:])
    print('central symmetry about x1 exact:', sym)
    print('E_1 =', '%.12f' % float(E1), '  E_1 <= -1 :', E1 <= -1)
    # diagnostics at the other endpoint x2 = a e (scope of the witness): exact E_2, float force
    x2 = pts[1]; E2 = Fr(0); fx = 0.0
    for k, p in enumerate(pts):
        if k == 1: continue
        dvec = [p[t] - x2[t] for t in range(3)]
        r2 = sum(t * t for t in dvec)
        E2 += 1 / r2**6 - 2 / r2**3
        r = math.sqrt(r2); dV = -12 * r**-13 + 12 * r**-7
        fx += dV * float(dvec[0]) / r
    print('E_2 (other endpoint) = %.6f ;  e-component of grad_{x2} E (float) = %.6f' % (float(E2), -fx))
    ok = bad == 0 and sym and E1 <= -1
    print('WITNESS VALID' if ok else 'WITNESS INVALID')
    return ok

def search(a, seed, out, rfree=3.4, iters=4000):
    import numpy as np
    from scipy.optimize import minimize
    rng = np.random.default_rng(seed)
    at = a * (1 + 2e-6)                     # target spacing with a small cushion for rounding
    # initial points: FCC with nn distance ~ a*1.03, random rotation and shift, keep one of each +- pair
    s = a * 1.03 / math.sqrt(2)
    g = np.array([(i, j, k) for i in range(-8, 9) for j in range(-8, 9) for k in range(-8, 9) if (i + j + k) % 2 == 0], float) * s
    Q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    g = g @ Q.T + rng.normal(scale=0.2, size=3)
    rr = np.linalg.norm(g, axis=1)
    g = g[(rr > 0.9) & (rr < rfree)]
    g = g[np.abs(g[:, 0]) > 1e-9]
    g = g[g[:, 0] > 0]
    # drop points too close to their own mirror image or to +-a e
    keep = []
    for p in g:
        if np.linalg.norm(2 * p) < at or np.linalg.norm(p - [a, 0, 0]) < at or np.linalg.norm(p + [a, 0, 0]) < at:
            continue
        keep.append(p)
    Y0 = np.array(keep)
    fixed = np.array([[a, 0, 0], [-a, 0, 0]])
    nY = len(Y0)
    iu = np.triu_indices(nY, 1)

    def f(z, K):
        Y = z.reshape(-1, 3)
        r2 = (Y**2).sum(1)
        E = 2 * (r2**-6 - 2 * r2**-3).sum()
        gE = 2 * ((-12 * r2**-7 + 12 * r2**-4)[:, None] * Y)
        pen = 0.0; gp = np.zeros_like(Y)
        def addpen(D, idx_i, sign_j, idx_j):   # D = Y[i] - sign*Y[j] style vectors
            nonlocal pen
            d2 = (D**2).sum(1); v = np.maximum(at * at - d2, 0)
            pen += (v**2).sum()
            gg = (-4 * v)[:, None] * D
            np.add.at(gp, idx_i, gg)
            if idx_j is not None: np.add.at(gp, idx_j, -sign_j * gg)
        i, j = iu
        addpen(Y[i] - Y[j], i, 1, j)
        addpen(Y[i] + Y[j], i, -1, j)
        addpen(2 * Y, np.arange(nY), 0, None)  # mirror pair y, -y: gradient completed in fc
        for fx in fixed:
            addpen(Y - fx, np.arange(nY), 0, None)
        addpen(Y, np.arange(nY), 0, None)
        return E + K * pen, (gE + K * gp).ravel()
    # the 2y term: d/dy (at^2 - 4|y|^2)^2 = -16 v y, addpen gave -4 v (2y) = -8 v y; correct it
    def fc(z, K):
        Y = z.reshape(-1, 3)
        val, gr = f(z, K)
        d2 = 4 * (Y**2).sum(1); v = np.maximum(at * at - d2, 0)
        gr = gr.reshape(-1, 3) + K * (-8 * v)[:, None] * Y
        return val, gr.ravel()
    z = Y0.ravel()
    for K in [1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8]:
        res = minimize(fc, z, args=(K,), jac=True, method='L-BFGS-B', options=dict(maxiter=iters))
        z = res.x
    Y = z.reshape(-1, 3)
    r2 = (Y**2).sum(1)
    E1 = 2 * (a**-12 - 2 * a**-6) + 2 * (r2**-6 - 2 * r2**-3).sum()
    pts = np.vstack([[0, 0, 0], fixed, Y, -Y])
    D = np.sqrt(((pts[:, None, :] - pts[None, :, :])**2).sum(-1)) + np.eye(len(pts)) * 9
    print('a=%.4f seed=%d  half=%d  E1=%.6f  min d/a=%.9f' % (a, seed, nY, E1, D.min() / a), flush=True)
    aF = Fr(a).limit_denominator(10**6)
    half = [[int(round(c * SCALE)) for c in y] for y in Y]
    json.dump(dict(a=str(aF), scale=SCALE, half=half, E1_float=E1), open(out, 'w'))

if __name__ == '__main__':
    if sys.argv[1] == 'search': search(float(Fr(sys.argv[2])), int(sys.argv[3]), sys.argv[4])
    elif sys.argv[1] == 'check': sys.exit(0 if check(sys.argv[2]) else 1)
