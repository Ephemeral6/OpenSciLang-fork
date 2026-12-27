"""Finite-radius search against the single-cell inequality (4) of kelvin-a15-local:
    (A_P(Y) - A_P(X))/2 + J_P(Y) >= g d_P^2,  V = 8, planar faces, d_P <= rho,
with (rho, g) = (0.05, 0.003) and (0.025, 0.012). Cells are parametrised by face
planes a_f . x = 1; volume is restored by uniform scaling; d_P is the Procrustes
distance (O(3) + translation). Linear coefficients b are the ones obtained by
cellcheck.py's own stationarity solve; q from the record. Floating point;
SLSQP minimisation of  phi = (A-A0)/2 + J - g d^2  on the sphere d = rho from
soft and random starts. A search, not a proof.
Usage: python -I cellfinite.py
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import minimize

import a15geom as G
from cellcheck import LINEAR, PRODUCT

B_COEF = {"A03": 0.01326171041606369732920595, "A12": -0.004378722015624604344586852,
          "A14": 0.03490957294620646099786858, "B01": -0.02715299412600627657769365,
          "B03": -0.03734991080829653527536446, "B04": -0.1400085842141184363292110}


class FCell:
    def __init__(self, s, cps):
        self.cell = c = G.Cell(s)
        self.a0 = np.array([np.array(r, float) / h for r, h in zip(c.r, c.h)])
        self.tri = np.array(c.tri)
        self.X0 = np.array(c.X)
        groups = {}
        for cyc in c.faces:
            groups.setdefault(len(cyc), []).append(cyc)
        self.fg = [np.array(v) for v in groups.values()]
        lin_i, lin_j, lin_w = [], [], []
        pr = []
        for name, sign, idx in cps:
            for e in LINEAR[name]:
                lin_i.append(idx[int(e[0])]); lin_j.append(idx[int(e[1])])
                lin_w.append(0.5 * sign * B_COEF[name + e])
            for k, v in PRODUCT[name].items():
                pr.append((idx[int(k[0])], idx[int(k[1])], idx[int(k[2])], idx[int(k[3])], 0.5 * sign * v / 1e4))
        self.li, self.lj, self.lw = np.array(lin_i), np.array(lin_j), np.array(lin_w)
        self.pr = np.array(pr)
        self.A0 = self.area_vol(self.a0)[0]

    def verts(self, a):
        return np.linalg.solve(a[self.tri], np.ones((len(self.tri), 3, 1)))[..., 0]

    def area_vol(self, a):
        X = self.verts(a)
        A = V = 0.0
        for idx in self.fg:
            Y = X[idx]
            B = 0.5 * np.cross(Y, np.roll(Y, -1, axis=1)).sum(1)
            A += np.linalg.norm(B, axis=1).sum()
            V += np.einsum("fi,fi->", B, Y.mean(1)) / 3
        return A, V, X

    def R(self, X, i, j):
        Xi, Xj = X[i.astype(int)], X[j.astype(int)]
        Ri, Rj = self.X0[i.astype(int)], self.X0[j.astype(int)]
        return 0.5 * (((Xi - Xj) ** 2).sum(-1) - ((Ri - Rj) ** 2).sum(-1))

    def evaluate(self, x):
        a = self.a0 + x.reshape(-1, 3)
        A, V, X = self.area_vol(a)
        if not np.isfinite(V) or V <= 0 or not np.all(np.isfinite(X)):
            return 1e3, 1e3
        s = (8.0 / V) ** (1 / 3)  # uniform scaling restores V = 8 and keeps planarity
        X = X * s
        A = A * s * s
        J = (self.lw * self.R(X, self.li, self.lj)).sum()
        p = self.pr
        J += (p[:, 4] * self.R(X, p[:, 0], p[:, 1]) * self.R(X, p[:, 2], p[:, 3])).sum()
        Yc, Rc = X - X.mean(0), self.X0 - self.X0.mean(0)
        sv = np.linalg.svd(Yc.T @ Rc, compute_uv=False)
        d2 = max((Yc ** 2).sum() + (Rc ** 2).sum() - 2 * sv.sum(), 0.0)
        return (A - self.A0) / 2 + J, d2


def search(fc, rho, g, rng, nstart=16):
    n = 3 * len(fc.a0)
    best = (np.inf, None)
    # soft starts: generalised eigenvectors of the numerical Hessian of E vs d^2
    h = 1e-4
    E0, _ = fc.evaluate(np.zeros(n))
    HE, HD = np.zeros((n, n)), np.zeros((n, n))
    f = lambda x: fc.evaluate(x)
    base = {}
    for i in range(n):
        for j in range(i, n):
            vals = []
            for si, sj in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
                x = np.zeros(n); x[i] += si * h; x[j] += sj * h
                vals.append(f(x))
            HE[i, j] = HE[j, i] = (vals[0][0] - vals[1][0] - vals[2][0] + vals[3][0]) / (4 * h * h)
            HD[i, j] = HD[j, i] = (vals[0][1] - vals[1][1] - vals[2][1] + vals[3][1]) / (4 * h * h)
    ew, ev = np.linalg.eigh(HD)
    keep = ew > 1e-6 * ew.max()
    Y = ev[:, keep]
    Lc = np.linalg.cholesky(Y.T @ HD @ Y)
    Li = np.linalg.inv(Lc)
    lam, vec = np.linalg.eigh(Li @ (Y.T @ HE @ Y) @ Li.T)
    starts = [Y @ (Li.T @ vec[:, i]) for i in range(6)]
    starts += [rng.normal(size=n) for _ in range(nstart)]
    for x0 in starts:
        # scale onto the sphere d = rho
        t = 1e-3 / np.abs(x0).max()
        for _ in range(60):
            if np.sqrt(f(t * x0)[1]) >= rho:
                break
            t *= 1.3
        lo, hi = 0.0, t
        for _ in range(40):
            m = (lo + hi) / 2
            lo, hi = (m, hi) if np.sqrt(f(m * x0)[1]) < rho else (lo, m)
        x0 = lo * x0
        obj = lambda x: (f(x)[0] - g * rho * rho) * 1e4
        con = {"type": "eq", "fun": lambda x: (f(x)[1] - rho * rho) * 1e4}
        r = minimize(obj, x0, method="SLSQP", constraints=[con], bounds=[(-0.03, 0.03)] * n, options={"maxiter": 300, "ftol": 1e-14})
        E, d2 = f(r.x)
        ratio = E / d2
        if abs(np.sqrt(d2) - rho) < 1e-4 * rho and ratio < best[0]:
            best = (ratio, np.sqrt(d2))
    return lam[:3], best


def main():
    t0 = time.time()
    cells = [G.Cell(s) for s in range(8)]
    cps = G.copies(cells)
    rng = np.random.default_rng(7)
    for s in (0, 2):
        fc = FCell(s, cps[s])
        for rho, g in ((0.05, 0.003), (0.025, 0.012)):
            lam, (ratio, d) = search(fc, rho, g, rng)
            print(f"cell {s} ({G.TYPE[s]}) rho={rho}: second-order ratios (E''/(d^2)'') {np.round(lam, 5)}; "
                  f"min found of ((A-A0)/2+J)/d^2 on d={d:.5f}: {ratio:.6f}  (record requires >= {g})", flush=True)
        # control: without the allocation J the same search must find negative values
        fc.lw = fc.lw * 0
        fc.pr = fc.pr.copy(); fc.pr[:, 4] = 0
        lam, (ratio, d) = search(fc, 0.05, 0.003, rng, nstart=6)
        print(f"  control J=0, cell {s}: min found of (A-A0)/(2 d^2) on d={d:.5f}: {ratio:.6f}  (expected < 0)")
    print(f"total {time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()
