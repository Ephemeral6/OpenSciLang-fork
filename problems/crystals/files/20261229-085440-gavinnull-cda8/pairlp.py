#!/usr/bin/env python3
"""Dual two-point LP for V(r) = r^-12 - 2 r^-6 in dimension 2 or 3 (floating point, numerical only).

Unknown: a radial "pseudo pair distribution" nu >= 0 (shells + uniform annular boxes on [r_lo, R])
plus a background density rho >= 0.  Feasibility: F(k) = 1 + nu^(k) - rho * 1_{|x|<R}^(k) >= 0
for all k (checked on a fine grid with cutting planes).  Value:
    E = 1/2 [ int V dnu + rho * int_{|x|>R} V dx ],
an upper bound on the best two-point bound -H(0)/2 (same argument as records 13c8 / lj-r36-fft-check).
Extra linear constraints int f dnu <= C model geometric facts (window counts, hard core, ...).

usage: python pairlp.py CONFIG.json OUT.json
"""
import json, sys, time
import numpy as np
from scipy.optimize import linprog
from scipy.special import j0, j1
from scipy.linalg import cho_factor, cho_solve

GL_X, GL_W = np.polynomial.legendre.leggauss(8)


def V(r):
    return r ** -12.0 - 2.0 * r ** -6.0


def omega(dim, x):
    if dim == 3:
        return np.sinc(x / np.pi)
    return j0(x)


def ball_ft(dim, k, R):
    k = np.asarray(k, float)
    out = np.empty_like(k)
    small = k * R < 1e-4
    ks = k[~small]
    if dim == 3:
        out[small] = 4 * np.pi * R ** 3 / 3
        out[~small] = 4 * np.pi * (np.sin(ks * R) - ks * R * np.cos(ks * R)) / ks ** 3
    else:
        out[small] = np.pi * R ** 2
        out[~small] = 2 * np.pi * R * j1(ks * R) / ks
    return out


def tail_energy(dim, R):
    if dim == 3:
        return 4 * np.pi * (R ** -9 / 9 - 2 * R ** -3 / 3)
    return 2 * np.pi * (R ** -10 / 10 - R ** -4 / 2)


class Basis:
    """columns: shells (point mass at r) and boxes (uniform density on annulus [a,b]), unit mass each."""

    def __init__(self, dim, shells, boxes):
        self.dim = dim
        self.shells = np.array(shells, float)
        self.boxes = np.array(boxes, float).reshape(-1, 2)
        # quadrature nodes for boxes, weights proportional to r^(dim-1)
        a, b = self.boxes[:, 0:1], self.boxes[:, 1:2]
        self.qr = (a + b) / 2 + (b - a) / 2 * GL_X[None, :]
        w = GL_W[None, :] * self.qr ** (dim - 1)
        self.qw = w / w.sum(axis=1, keepdims=True)
        self.n = len(self.shells) + len(self.boxes)

    def energy(self):
        return np.concatenate([V(self.shells), (self.qw * V(self.qr)).sum(1)])

    def ft(self, k):
        """Fourier transform of each unit-mass column.  Boxes (uniform density on an annulus [a,b]):
        3D: 3[f(kb) - f(ka)] / (k^3 (b^3 - a^3)), f(x) = sin x - x cos x;
        2D: 2[g(kb) - g(ka)] / (k^2 (b^2 - a^2)), g(x) = x J1(x)."""
        k = np.asarray(k, float)[:, None]
        A = omega(self.dim, k * self.shells[None, :])
        a, b = self.boxes[None, :, 0], self.boxes[None, :, 1]
        kk = np.maximum(k, 1e-6)  # k < 1e-6 is replaced by 1 below
        if self.dim == 3:
            def f(x):
                small = x < 0.1
                x2 = x * x
                ser = x * x2 * (1 / 3 - x2 / 30 + x2 * x2 / 840 - x2 ** 3 / 45360)
                return np.where(small, ser, np.sin(x) - x * np.cos(x))
            B = 3 * (f(kk * b) - f(kk * a)) / (kk ** 3 * (b ** 3 - a ** 3))
        else:
            def g(x):
                return x * j1(x)
            B = 2 * (g(kk * b) - g(kk * a)) / (kk ** 2 * (b ** 2 - a ** 2))
        B = np.where(k < 1e-6, 1.0, B)
        return np.hstack([A, B])

    def ft_quad(self, k):
        """same by 8-point Gauss-Legendre quadrature (control)"""
        k = np.asarray(k, float)[:, None]
        A = omega(self.dim, k * self.shells[None, :])
        B = np.einsum('kbq,bq->kb', omega(self.dim, k[:, :, None] * self.qr[None]), self.qw)
        return np.hstack([A, B])

    def window(self, r1, r2):
        """mass fraction of each column inside [r1, r2]"""
        fs = ((self.shells >= r1 - 1e-12) & (self.shells <= r2 + 1e-12)).astype(float)
        a, b = self.boxes[:, 0], self.boxes[:, 1]
        lo, hi = np.maximum(a, r1), np.minimum(b, r2)
        d = self.dim
        fb = np.where(hi > lo, (hi ** d - lo ** d) / (b ** d - a ** d), 0.0)
        return np.concatenate([fs, fb])

    def centres(self):
        return np.concatenate([self.shells, self.boxes.mean(1)])


def ipm(c, A, b, E=None, e=None, tol=1e-10, maxit=200, log=None):
    """Dense Mehrotra predictor-corrector for  min c.x  s.t.  A x <= b,  E x = e,  x >= 0.
    Normal equations are n x n (n = #columns), so the cost per step is O(m n^2)."""
    m, n = A.shape
    ne = 0 if E is None else E.shape[0]
    x, s, y, z = np.ones(n), np.ones(m), np.ones(m), np.ones(n)
    mu_eq = np.zeros(ne)
    bn, cn = 1 + np.abs(b).max(), 1 + np.abs(c).max()
    for it in range(maxit):
        rd = c + A.T @ y - z + (E.T @ mu_eq if ne else 0)
        rp = A @ x + s - b
        re = (E @ x - e) if ne else None
        gap = (y @ s + z @ x) / (m + n)
        pobj = c @ x
        if (np.abs(rp).max() / bn < tol and np.abs(rd).max() / cn < tol
                and (ne == 0 or np.abs(re).max() < tol) and gap < tol * (1 + abs(pobj)) / 10):
            break
        if it > 20 and gap < 1e-11 and np.abs(rp).max() / bn < tol and (ne == 0 or np.abs(re).max() < tol):
            break
        W = y / s
        M = (A.T * W) @ A
        M[np.diag_indices(n)] += z / x
        try:
            Lc = cho_factor(M)
        except np.linalg.LinAlgError:
            M[np.diag_indices(n)] += 1e-12 * np.abs(np.diag(M)).max()
            Lc = cho_factor(M)

        def msolve(r):
            return cho_solve(Lc, r)

        if ne:
            MiEt = msolve(E.T)
            S_e = E @ MiEt

        def direction(rys, rxz):
            rhs = -rd - A.T @ ((-rys + y * rp) / s) - rxz / x
            if ne:
                dmu = np.linalg.solve(S_e, E @ msolve(rhs) + re)
                dx = msolve(rhs - E.T @ dmu)
            else:
                dmu = None
                dx = msolve(rhs)
            ds = -rp - A @ dx
            dy = (-rys - y * ds) / s
            dz = (-rxz - z * dx) / x
            return dx, ds, dy, dz, dmu

        def step(v, dv):
            neg = dv < 0
            return min(1.0, (-v[neg] / dv[neg]).min()) if neg.any() else 1.0

        # predictor
        dx, ds, dy, dz, dmu = direction(y * s, x * z)
        ap = min(step(x, dx), step(s, ds))
        ad = min(step(y, dy), step(z, dz))
        mu = (y @ s + z @ x) / (m + n)
        mu_aff = ((y + ad * dy) @ (s + ap * ds) + (z + ad * dz) @ (x + ap * dx)) / (m + n)
        sigma = (mu_aff / mu) ** 3
        # corrector
        dx, ds, dy, dz, dmu = direction(y * s + dy * ds - sigma * mu, x * z + dx * dz - sigma * mu)
        ap = 0.995 * min(step(x, dx), step(s, ds))
        ad = 0.995 * min(step(y, dy), step(z, dz))
        x += ap * dx
        s += ap * ds
        y += ad * dy
        z += ad * dz
        if ne:
            mu_eq += ad * dmu
    if log:
        log(f'   ipm {it} steps, gap {gap:.1e}, |rp| {np.abs(rp).max():.1e}, |rd| {np.abs(rd).max():.1e}')
    return x, c @ x


def build_basis(cfg):
    dim = cfg['dim']
    r_lo, r_sh, R = cfg['r_lo'], cfg['r_shell_max'], cfg['R']
    hs, hb = cfg.get('h_shell', 0.002), cfg.get('h_box', 0.01)
    shells = list(np.arange(r_lo, r_sh - 1e-12, hs))
    r_b2, hb2 = min(cfg.get('r_box2', 3.0), R), cfg.get('h_box2', 0.02)
    e1 = np.linspace(r_sh, r_b2, int(round((r_b2 - r_sh) / hb)) + 1)
    e2 = np.linspace(r_b2, R, max(int(round((R - r_b2) / hb2)), 0) + 1)
    edges = np.unique(np.concatenate([e1, e2]))
    boxes = list(zip(edges[:-1], edges[1:]))
    # fixed (oracle) shells are added as extra shell columns with equality constraints
    fixed = cfg.get('fixed_shells', [])  # list of [r, count]
    fix_upto = cfg.get('fix_upto', None)
    if fix_upto is not None:
        shells = [s for s in shells if s > fix_upto]
        boxes = [bx for bx in boxes if bx[0] >= fix_upto]
        if boxes and boxes[0][0] > fix_upto + 1e-12 and (not shells or min(shells) > fix_upto):
            pass
    nfix = len(fixed)
    shells = [f[0] for f in fixed] + shells
    return Basis(dim, shells, boxes), nfix


def solve(cfg, log=print):
    t0 = time.time()
    dim, R = cfg['dim'], cfg['R']
    basis, nfix = build_basis(cfg)
    n = basis.n + 1  # + rho
    c = 0.5 * np.concatenate([basis.energy(), [tail_energy(dim, R)]])

    def rows(k):
        return np.hstack([basis.ft(k), -ball_ft(dim, k, R)[:, None]])

    kmax_lp = cfg.get('kmax_lp', 200.0)
    kset = np.unique(np.concatenate([np.arange(0, 40, cfg.get('dk1', 0.02)),
                                     np.arange(40, kmax_lp, cfg.get('dk2', 0.05))]))
    kchk = np.unique(np.concatenate([np.arange(0, 60, cfg.get('dchk', 0.001)), np.arange(60, cfg.get('kmax_chk', 250.0), 0.004)]))

    # extra inequality constraints: windows [r1, r2] with cap C
    G, h = [], []
    for (r1, r2, C) in cfg.get('windows', []):
        f = basis.window(r1, r2)
        G.append(np.concatenate([f, [0.0]]))
        h.append(C)
    Aeq, beq = None, None
    if nfix:
        Aeq = np.zeros((nfix, n))
        beq = np.zeros(nfix)
        for i, (r, cnt) in enumerate(cfg['fixed_shells']):
            Aeq[i, i] = 1.0
            beq[i] = cnt
    bounds = [(0, None)] * n
    for it in range(cfg.get('max_iter', 25)):
        A = -rows(kset)
        b = np.ones(len(kset))
        if G:
            A = np.vstack([A, np.array(G)])
            b = np.concatenate([b, h])
        if cfg.get('solver', 'ipm') == 'highs':
            res = linprog(c, A_ub=A, b_ub=b, A_eq=Aeq, b_eq=beq, bounds=bounds, method='highs')
            if res.status != 0:
                log(f'LP status {res.status}: {res.message}')
                return {'status': res.status, 'message': res.message}
            x, fun = res.x, res.fun
        else:
            # rescale the density column (variable = rho * |B_R|) for conditioning
            sc = np.ones(n)
            sc[-1] = 1.0 / ball_ft(dim, np.array([0.0]), R)[0]
            xs, fun = ipm(c * sc, A * sc, b, None if Aeq is None else Aeq * sc, beq, log=log)
            x = xs * sc
        res = type('R', (), {'fun': fun})
        # check on fine grid
        F = np.empty(len(kchk))
        for s in range(0, len(kchk), 20000):
            F[s:s + 20000] = 1 + rows(kchk[s:s + 20000]) @ x
        viol = -F.min()
        log(f'it {it}: E = {res.fun:.9f}  rows {len(kset)}  min F = {F.min():.3e} at k = {kchk[F.argmin()]:.4f}  ({time.time()-t0:.0f}s)')
        if viol < cfg.get('tol', 2e-6):
            break
        # add local minima with F < tol
        idx = np.where((F[1:-1] <= F[:-2]) & (F[1:-1] <= F[2:]) & (F[1:-1] < cfg.get('add_thr', 1e-4)))[0] + 1
        kset = np.unique(np.concatenate([kset, kchk[idx]]))
    w = x[:-1]
    rho = x[-1]
    cen = basis.centres()
    out = {'cfg': cfg, 'E': float(res.fun), 'minF': float(F.min()), 'rho': float(rho),
           'G0': float((rows(np.array([0.0])) @ x)[0]), 'time': time.time() - t0}
    # summaries
    order = np.argsort(cen)
    out['support'] = [[float(cen[i]), float(w[i])] for i in order if w[i] > 1e-7]
    out['support_min'] = float(min(cen[w > 1e-7]))
    cum = {}
    for r in cfg.get('report_r', []):
        cum[str(r)] = float(basis.window(0, r) @ w)
    out['cumulative'] = cum
    # energy by windows
    edges = cfg.get('energy_edges', [])
    en = basis.energy()
    ew = []
    for a_, b_ in zip(edges[:-1], edges[1:]):
        f = basis.window(a_, b_)
        ew.append([a_, b_, float(f @ w), float(0.5 * (f * en) @ w)])
    ew.append([edges[-1] if edges else 0, 'R..inf', None, float(0.5 * rho * tail_energy(dim, R))])
    out['energy_windows'] = ew
    return out


if __name__ == '__main__':
    cfg = json.load(open(sys.argv[1]))
    res = solve(cfg)
    json.dump(res, open(sys.argv[2], 'w'), indent=1)
    print('E =', res.get('E'))
