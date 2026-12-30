#!/usr/bin/env python3
"""Floating-point controls for abab_support.py (NOT a proof).
1. The linear forms used in the certificate, Z = AX - k eta^T G^-1 eta,
   reproduce squared distances computed from explicit 3D positions
   (u, v, p, h reconstructed from X) at random X.
2. Stationarity: analytic gradient (1/2) sum phi'(Q) A over Q0 < R^2 at the
   numerically located X*, for R = 12, 24, 48 (should tend to 0 like R^-3).
3. Random X in [0.855,1.032]^6: E(X)-E(X*) >= Y^T M Y with the certified
   matrix M (midpoints, from abab_support.py).  E is the 3D sum over a fixed
   index set (Q0 < 40^2), hence smooth in X.  Negative control: scaling Y
   beyond the box until the quadratic bound fails.
usage: python3 abab_control.py [nsamples=400] [seed=1]
"""
import sys
sys.argv, ARGS = sys.argv[:1] + ['64'], sys.argv[1:]
import numpy as np
from fractions import Fraction as Fr
from scipy.optimize import brentq
import abab_support as AS

NS = int(ARGS[0]) if len(ARGS) > 0 else 400
SEED = int(ARGS[1]) if len(ARGS) > 1 else 1

def index_set(l, R):
    D = l * l; lam0 = 2 / 3 if l == 3 else 0.5
    N = int(2 * R) + 1
    nmax = int(R / np.sqrt(lam0)) + 1
    i, j, n = np.meshgrid(np.arange(-N, N + 1), np.arange(-N, N + 1), np.arange(-nmax, nmax + 1), indexing='ij')
    i, j, n = i.ravel(), j.ravel(), n.ravel()
    s = n % 2
    U, V = l * i + s, l * j + s
    m = U * U + V * V + (U * V if l == 3 else 0)
    Q0 = m / D + n * n * lam0
    sel = (Q0 < R * R) & (Q0 > 0)
    return i[sel], j[sel], n[sel], s[sel], m[sel]

def geom(ch, X):
    if ch == 'tri':
        a, b, c, d, e, f = X
    else:
        a, b, d, e, f, g = X
        c = e + f - d + a + b - g
    G = np.array([[a, (a + b - c) / 2], [(a + b - c) / 2, b]])
    w = np.array([(a + d - e) / 2, (b + d - f) / 2])
    pi = np.linalg.solve(G, w)
    h2 = d - pi @ G @ pi
    return G, pi, h2

def sqdist3d(ch, X, I):
    G, pi, h2 = geom(ch, X)
    Lc = np.linalg.cholesky(G)          # G = Lc Lc^T ; u, v = columns of Lc^T
    u, v = Lc.T[:, 0], Lc.T[:, 1]
    i, j, n, s, m = I
    x = (i + s * pi[0])[:, None] * u + (j + s * pi[1])[:, None] * v
    return np.sum(x * x, axis=1) + n * n * h2

def energy(ch, X, I):
    G, pi, h2 = geom(ch, X)
    if h2 <= 0 or np.linalg.eigvalsh(G)[0] <= 0:
        return np.nan
    Z = sqdist3d(ch, X, I)
    return 0.5 * np.sum(Z ** -6 - 2 * Z ** -3)

def Aforms(S, I):
    i, j, n, s, m = I
    l = S['l']
    f = lambda F: np.array([float(x) for x in F])
    G11, G12, G22 = [f(F) for F in S['G']]
    e1, e2 = [f(F) for F in S['eta']]
    H = f(S['H'])
    y1 = (i + s / l)[:, None]; y2 = (j + s / l)[:, None]
    A = y1 ** 2 * G11 + 2 * y1 * y2 * G12 + y2 ** 2 * G22 + 2 * s[:, None] * (y1 * e1 + y2 * e2) + (n * n)[:, None] * H
    return A, n * n - s, e1, e2

def ref_point(ch, R=48):
    l = 3 if ch == 'tri' else 2
    D = l * l
    I = index_set(l, R)
    i, j, n, s, m = I
    def sums(lam):
        q = m / D + n * n * lam
        return np.sum(q ** -3), np.sum(q ** -6), np.sum(n * n * q ** -4), np.sum(n * n * q ** -7)
    if ch == 'tri':
        lam = brentq(lambda t: (lambda C: C[2] * C[1] - C[3] * C[0])(sums(t)), 2 / 3 - 1 / 4000, 2 / 3 - 1 / 8000, xtol=1e-15)
    else:
        lam = 0.5
    C3, C6, _, _ = sums(lam)
    a = (C6 / C3) ** (1 / 3)
    return np.array([a] * l + [a * (1 / l + lam)] * (6 - l)), lam, -C3 ** 2 / (2 * C6)

def dphi(z):
    return 6 * z ** -4 - 6 * z ** -7

def main():
    rng = np.random.default_rng(SEED)
    for ch in ('tri', 'sq'):
        S = AS.setup(ch)
        l = S['l']
        Xs, lam, Eref = ref_point(ch)
        print(f"[{ch}] numerical X*: lambda* = {lam:.12f}, a* = {Xs[0]:.10f}, d* = {Xs[-1]:.10f}, "
              f"E(X*) (Q0<48^2, no tail) = {Eref:.10f}")
        # 1. Z formula versus explicit positions
        I = index_set(l, 6)
        A, k, e1, e2 = Aforms(S, I)
        worst = 0.0
        for t in range(50):
            X = rng.uniform(0.855, 1.032, 6)
            G, pi, h2 = geom(ch, X)
            if h2 <= 0 or np.linalg.eigvalsh(G)[0] <= 0:
                continue
            eta = np.array([e1 @ X, e2 @ X])
            Z = A @ X - k * (eta @ np.linalg.solve(G, eta))
            worst = max(worst, np.max(np.abs(Z - sqdist3d(ch, X, I))))
        print(f"[{ch}] max |Z(linear forms) - Z(3D positions)| over {len(k)} indices x random X: {worst:.2e}")
        # 2. stationarity
        for R in (12, 24, 48):
            I = index_set(l, R)
            A, k, _, _ = Aforms(S, I)
            Q = A @ Xs
            g = 0.5 * dphi(Q) @ A
            print(f"[{ch}] gradient (1/2) sum phi'(Q) A over Q0<{R}^2: " + " ".join(f"{x:+.2e}" for x in g))
        # 3. quadratic lower bound
        I = index_set(l, 40)
        E0 = energy(ch, Xs, I)
        M = np.load(f"Mq_{ch}.npy")
        wr = np.inf; nv = 0; wdiff = np.inf
        for t in range(NS):
            if t < NS // 2:
                X = rng.uniform(0.855, 1.032, 6)
            else:
                X = np.clip(Xs + rng.uniform(-1, 1, 6) * rng.uniform(0.005, 0.03), 0.855, 1.032)
            E = energy(ch, X, I)
            if not np.isfinite(E):
                continue
            nv += 1
            Y = X - Xs
            qf = Y @ M @ Y
            wdiff = min(wdiff, E - E0 - qf)
            wr = min(wr, (E - E0) / qf)
        print(f"[{ch}] {nv} valid random X in the box: min[(E(X)-E(X*)) - Y^T M Y] = {wdiff:.3e}, "
              f"min (E(X)-E(X*))/(Y^T M Y) = {wr:.4f}")
        fails = []; tried = 0
        for t in range(60):
            Y = rng.uniform(-1, 1, 6); Y *= 0.09 / np.max(np.abs(Y))
            tried += 1
            for sc in np.arange(1.0, 4.01, 0.25):
                E = energy(ch, Xs + sc * Y, I)
                if not np.isfinite(E):
                    break
                if E - E0 < (sc * Y) @ M @ (sc * Y):
                    fails.append(sc); break
        print(f"[{ch}] negative control: the quadratic bound fails in {len(fails)}/{tried} random directions, "
              f"first at |Y|_inf = {min(fails)*0.09 if fails else float('nan'):.4f} (box radius 0.09)")

if __name__ == '__main__':
    main()
