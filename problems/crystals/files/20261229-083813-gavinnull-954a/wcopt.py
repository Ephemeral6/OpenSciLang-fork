"""Floating-point LP search for the lj-weighted-centres lemma family
(never the verification step; see the exact checkers).

Variables: a_j (j=0..d) in the B_j basis of lj-fixed-80, so that
h(u) = 2 t^3 sum_j a_j U_{j+1}(cos theta), theta = 2 arctan u, t = cos^2(theta/2),
h(0)/2 = sum_j (j+2) a_j; and lambda_l >= 0 for candidate layers (a,m,b,Y).
The correction g of one layer follows layer_poly() of lj-weighted-centres/check.py.
Minimise h(0)/2 + 5 sum lambda subject to p(k) >= 0 and
h(r/s) <= V(r) + sum lambda_l g_l(r).
"""
import os
for key in 'OPENBLAS_NUM_THREADS OMP_NUM_THREADS MKL_NUM_THREADS'.split():
    os.environ[key] = '1'
import json, sys, time, argparse
from fractions import Fraction as Q
from math import factorial, comb
import numpy as np
from scipy.optimize import linprog

D, C, U, T, W, B0 = .91, 1.07, 1.375, 1.42, 1.44, .987
J, K, FAR = .910722, 1.092018, 2.209058
G, R, E = 1.007, 1.35, 1.50
AUX = 1 / 6


def allowed(a, m, b, Y):
    """Exact version of read_layer() (check.py) and the per-layer list of wc_geometry.py."""
    a, m, b, Y = (Q(x, 10000) for x in (a, m, b, Y))
    Jq, Kq, Fq = Q('.910722'), Q('1.092018'), Q('2.209058')
    if not (Q('.948') <= a < m < Q('.987') and m < b <= Q('.995') and Q('1.007') < Y <= Q('1.017')):
        return False
    A, M, Z = a * a, m * m, b * b
    if not (Z * Jq < A * Kq and M * Kq <= Q('1.021') ** 2 and M * Fq > Q('1.44') ** 2):
        return False
    u, v = M - A, Z - M
    if not 2 * (1 - Jq / 2) * v * max(u, v) ** 2 <= Jq * A * v * v:
        return False
    if not (Q('.987') ** 2 - M) / v >= Q('.55'):
        return False
    k = 2 * (1 - Jq / 2) * Y / (m + b)
    if not k < 1 or not a > (1 - Jq / 2) * Y:
        return False
    off, sl = Y * Y - k * m * b, 1 - k
    if not 0 < off + sl * M < off + sl * Z < 1:
        return False
    if not (Q('.948') ** 2 + Q('1.007') ** 2) / 2 >= M:
        return False
    return True


def half(X, M, end, j):
    sg = end - M
    v = 1 - ((X / j - M) / sg) ** 2
    v = np.where((X - j * end) * sg >= 0, 0., v)
    v = np.where((X - j * M) * sg <= 0, 1., v)
    return v


def gvalues(r, layers):
    """g_l(r) for each layer (columns), lambda excluded."""
    X = (r ** 2)[:, None]
    L = np.asarray(layers, float) / 1e4
    a, m, b, Y = L.T
    A, M, Z = a * a, m * m, b * b
    k = 2 * (1 - J / 2) * Y / (m + b)
    off, sl = Y * Y - k * m * b, 1 - k
    prize = np.where(X < M, half(X, M, A, 1.), half(X, M, Z, 1.))
    prize = prize + AUX * ((X > G * G) & (X < Y * Y))
    pen1 = -2.5 * (half(X, M, Z, J) ** 2 + half(X, M, A, K) ** 2
                   + AUX * half(X, off + sl * M, off + sl * Z, 1.))
    far = half(X, M, Z, FAR)
    zero = np.zeros_like(prize)
    pen = np.select([X <= R * R, X <= T * T, X <= W * W, X <= E * E, X <= Y * Y * FAR],
                    [pen1, zero - 2, zero - 1.5, (AUX - 1) * far ** 2 - 2 * AUX, zero - AUX], zero)
    pen = pen - 2 * ((X >= C * C) & (X <= U * U))
    return np.where(X <= D * D, -18.5, prize + pen)


def breaks(layers):
    out = {D, C, R, U, T, W, G, E}
    out = {x * x for x in out}
    for row in layers:
        a, m, b, Y = (x / 1e4 for x in row)
        A, M, Z = a * a, m * m, b * b
        k = 2 * (1 - J / 2) * Y / (m + b)
        off, sl = Y * Y - k * m * b, 1 - k
        out.update((A, M, Z, M * J, Z * J, A * K, M * K, M * FAR, Z * FAR, Y * Y, Y * Y * FAR,
                    off + sl * M, off + sl * Z))
    return np.sqrt(np.array(sorted(out)))


W2 = False   # True: spectrum weight exp(-k) k^2 q(k) instead of exp(-k) k^4 p(k)


def space_rows(theta, d, s, layers):
    t = np.cos(theta / 2) ** 2
    nz = (s * np.sin(theta / 2)) ** -6
    if W2:
        return space_rows2(theta, d, s, layers, t, nz)
    j = np.arange(2, d + 3)
    with np.errstate(invalid='ignore', divide='ignore'):
        Um = np.sin(theta[:, None] * j) / np.sin(theta)[:, None]
    end = np.isclose(theta, np.pi)
    Um[end] = (-1.) ** (j + 1) * j
    r = s * np.tan(np.minimum(theta, np.pi * (1 - 1e-15)) / 2)
    full = np.zeros((len(theta), d + 1 + len(layers)))
    full[:, :d + 1] = Um
    keep = r <= 1.52
    if len(layers) and keep.any():
        full[keep, d + 1:] = -gvalues(r[keep], layers) / (2 * t[keep, None] ** 3)
    rhs = nz * (.5 * t ** 3 * nz - 1)
    norm = np.linalg.norm(Um, axis=1)
    return full / norm[:, None], rhs / norm


def space_rows2(theta, d, s, layers, t, nz):
    # h(u) = 2 t^2 sum_j b_j U_j(cos theta); rows divided by 2 t^2.
    j = np.arange(1, d + 2)
    with np.errstate(invalid='ignore', divide='ignore'):
        Um = np.sin(theta[:, None] * j) / np.sin(theta)[:, None]
    end = np.isclose(theta, np.pi)
    Um[end] = (-1.) ** (j + 1) * j
    r = s * np.tan(np.minimum(theta, np.pi * (1 - 1e-15)) / 2)
    full = np.zeros((len(theta), d + 1 + len(layers)))
    full[:, :d + 1] = Um
    keep = r <= 1.52
    if len(layers) and keep.any():
        full[keep, d + 1:] = -gvalues(r[keep], layers) / (2 * t[keep, None] ** 2)
    rhs = nz * t * (.5 * t ** 3 * nz - 1)
    norm = np.linalg.norm(Um, axis=1)
    return full / norm[:, None], rhs / norm


def spec_rows2(k, d, nl):
    # -exp(-k) (-1)^j L^(1)_j(2k)/(j+1) <= 0 rows (B'_j basis).
    x = 2 * k
    L = np.empty((d + 1, len(k)))
    L[0] = np.exp(-k)
    if d >= 1:
        L[1] = (2 - x) * L[0]
    for n in range(1, d):
        L[n + 1] = ((2 * n + 2 - x) * L[n] - (n + 1) * L[n - 1]) / (n + 1)
    j = np.arange(d + 1)
    S = -L * ((-1.) ** j / (j + 1))[:, None]
    S = S / np.linalg.norm(S, axis=0)
    return np.pad(S.T, ((0, 0), (0, nl))), np.zeros(len(k))


def spec_rows(k, d, nl):
    if W2:
        return spec_rows2(k, d, nl)
    S = np.empty((d + 1, len(k)))
    S[0] = -np.exp(-k)
    S[1] = S[0] * (.5 * k - 1)
    for j in range(1, d):
        S[j + 1] = ((2 * k - 2 * j - 4) * S[j] - j * S[j - 1]) / (j + 4)
    S = S / np.linalg.norm(S, axis=0)
    return np.pad(S.T, ((0, 0), (0, nl))), np.zeros(len(k))


def refine(fn, arr, tol):
    v = fn(arr)
    worst = v.max()
    ix = np.flatnonzero((v[1:-1] > v[:-2]) & (v[1:-1] >= v[2:]) & (v[1:-1] > -1e-4)) + 1
    if not len(ix):
        return worst, np.empty(0)
    lo, hi = arr[ix - 1], arr[ix + 1]
    for _ in range(30):
        x = (2 * lo + hi) / 3; w = (lo + 2 * hi) / 3
        fl, fr = np.split(fn(np.r_[x, w]), 2)
        lo, hi = np.where(fl < fr, x, lo), np.where(fl < fr, hi, w)
    new = (lo + hi) / 2
    loc = np.r_[arr[ix], new]; val = np.r_[v[ix], fn(new)]
    worst = max(worst, val.max())
    return worst, loc[val > tol]


def optimize(layers, d, s, pad=2e-9, tol=1.5e-10, nit=20, verbose=True, rmax_dense=1.6):
    nl = len(layers)
    cost = np.r_[np.arange(d + 1) + (1. if W2 else 2.), 5. * np.ones(nl)]
    ks = 2.6 * d + 25
    kc = ks * np.linspace(0, 1, 8 * d + 1) ** 2
    kf = ks * np.linspace(0, 1, 80 * d + 1) ** 2
    th0 = 2 * np.arctan(.70 / s)
    bk = breaks(layers) if nl else np.array([])
    eps = 1e-9
    dense = np.r_[bk - eps, bk + eps, np.arange(.90, rmax_dense, .0005)]
    tc = np.unique(np.r_[np.linspace(th0, np.pi, 8 * d + 1), 2 * np.arctan(dense / s)])
    dense_f = np.r_[bk - eps, bk + eps, np.arange(.90, rmax_dense, .00005)]
    tf = np.unique(np.r_[np.linspace(th0, np.pi, 80 * d + 1), 2 * np.arctan(dense_f / s)])
    A1, b1 = spec_rows(kc, d, nl)
    A2, b2 = space_rows(tc, d, s, layers)
    A = np.vstack((A1, A2)); b = np.r_[b1, b2] - pad
    rth = np.r_[np.full(len(b1), np.nan), tc]
    opts = dict(dual_feasibility_tolerance=tol, primal_feasibility_tolerance=tol)
    bounds = [(None, None)] * (d + 1) + [(0, None)] * nl
    t0 = time.time()
    for it in range(nit):
        ans = linprog(cost, A_ub=A, b_ub=b, bounds=bounds, method='highs-ds', options=opts)
        if not ans.success:
            ans = linprog(cost, A_ub=A, b_ub=b, bounds=bounds, method='highs-ipm', options=opts)
            if not ans.success:
                print('failed', d, s, it, ans.message, flush=True)
                return None
        y = ans.x
        act = y[d + 1:] > 0
        lay_act = [l for l, f in zip(layers, act) if f]
        z = np.r_[y[:d + 1], y[d + 1:][act]]

        def fsp(w):
            M, rhs = spec_rows(w, d, 0)
            return M @ y[:d + 1] - rhs + pad

        def fsx(w):
            M, rhs = space_rows(w, d, s, lay_act)
            return M @ z - rhs + pad
        e1, k0 = refine(fsp, kf, tol * 2)
        e2, t1 = refine(fsx, tf, tol * 2)
        err = max(e1, e2)
        if verbose:
            print(f'  it {it} rows {len(b)} cost {ans.fun:.10f} err {err:.1e} active {act.sum()} '
                  f'({time.time()-t0:.0f}s)', flush=True)
        if err <= 3 * tol or (len(k0) + len(t1) == 0) or it == nit - 1:
            break
        Ak, bk_ = spec_rows(k0, d, nl)
        At, bt = space_rows(t1, d, s, layers)
        A = np.vstack((A, Ak, At)); b = np.r_[b, bk_ - pad, bt - pad]
        rth = np.r_[rth, np.full(len(k0), np.nan), t1]
    global LAST
    LAST = dict(mu=ans.ineqlin.marginals, theta=rth)
    return ans.fun, err, y


def payload(y, d, s, layers, den=2 ** 50):
    sc = [Q(int(round(c * den)), den) for c in y]
    off = 1 if W2 else 3
    mono = [Q(2 ** i, factorial(i + off)) * sum((-1) ** (i + j) * comb(j, i) * sc[j] for j in range(i, d + 1))
            for i in range(d + 1)]
    return {'s': str(Q(s).limit_denominator(10 ** 6)), 'weight': 2 if W2 else 4, 'p': list(map(str, mono)),
            'layers': [list(map(int, row)) + [str(c)] for row, c in zip(layers, sc[d + 1:]) if c > 0]}


def pool(mstep=10, wstep=20, Ys=(10150, 10170)):
    out = []
    for m in range(9600, 9871, mstep):
        for a in range(9480, m, wstep):
            for b in range(m + wstep, 9951, wstep):
                for Y in Ys:
                    if allowed(a, m, b, Y):
                        out.append((a, m, b, Y))
    return out


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--d', type=int, default=96)
    ap.add_argument('--s', type=float, default=2.)
    ap.add_argument('--pool', default='std')
    ap.add_argument('--layers', help='json certificate whose layers are used as the pool')
    ap.add_argument('--none', action='store_true', help='pure two-point (no layers)')
    ap.add_argument('--pad', type=float, default=2e-9)
    ap.add_argument('--tol', type=float, default=1.5e-10)
    ap.add_argument('--nit', type=int, default=20)
    ap.add_argument('--out')
    ap.add_argument('--w2', action='store_true')
    a = ap.parse_args()
    W2 = a.w2
    if a.none:
        layers = []
    elif a.layers:
        layers = [tuple(r[:4]) for r in json.load(open(a.layers))['layers']]
    elif a.pool == 'std':
        layers = pool()
    elif a.pool == 'fine':
        layers = pool(5, 10, (10120, 10150, 10170))
    else:
        layers = pool(int(a.pool.split(',')[0]), int(a.pool.split(',')[1]))
    print(f'd {a.d} s {a.s} layers {len(layers)}', flush=True)
    out = optimize(layers, a.d, a.s, a.pad, a.tol, a.nit)
    if out is None:
        sys.exit(1)
    fun, err, y = out
    act = [(l, round(float(c), 12)) for l, c in zip(layers, y[a.d + 1:]) if c > 1e-12]
    print(f'RESULT d {a.d} s {a.s} cost {fun:.10f} err {err:.2e} active {len(act)}', flush=True)
    print('active', act, flush=True)
    if a.out:
        json.dump(payload(y, a.d, a.s, layers), open(a.out, 'w'))
