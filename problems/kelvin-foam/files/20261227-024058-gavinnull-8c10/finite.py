"""Finite-amplitude falsification test of S - S0 >= (3/2000N) sum d_P^2 (max d_P <= 0.05)
and of the 3/500 version (max d_P <= 0.025), on 8-, 16- and 64-cell periods.

Feasible flat equal-volume tilings are generated as generalised power diagrams
(sites, weights, common metric G, lattice L); weights are solved by Newton so
that every cell has volume exactly 8 after scaling det L = 8N. d_P is the
Procrustes distance (orthogonal maps incl. reflections, plus translation) of
the labelled vertices of P to its reference cell. In units with V = 8 the claim
reads F - F0 >= g * sum d_P^2 with g = 0.003 (radius 0.05) or 0.012 (radius 0.025),
F = once-counted face area per period. Floating point; a search, not a proof.
Usage: python -I finite.py
"""
import math
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np

import a15geom as G
import bloch as Bl


class Period:
    def __init__(self, m):
        self.m = np.array(m)
        boxes = [(a, b, c) for a in range(m[0]) for b in range(m[1]) for c in range(m[2])]
        self.boxes = boxes
        self.N = 8 * len(boxes)
        self.sid = {(t, bx): i for i, (bx, t) in enumerate((bx, t) for bx in boxes for t in range(8))}
        vs, offs, cellv, faces, refX = [], [], [], [], []
        nvi = 0
        for bx in boxes:
            for P in range(8):
                cell = Bl.CELLS[P]
                inc = Bl.incident(P)
                ids = []
                for vlist in Bl.vertex_sites(P):
                    row, orow = [], []
                    for a in vlist:
                        t, j = inc[a]
                        g = np.array(bx) + np.array(j)
                        loc = tuple(int(x) for x in np.mod(g, self.m))
                        off = (g - np.array(loc)) // self.m
                        row.append(self.sid[(t, loc)])
                        orow.append(off)
                    vs.append(row)
                    offs.append(orow)
                    ids.append(nvi)
                    nvi += 1
                cellv.append(np.array(ids))
                faces.append([np.array([ids[v] for v in cyc]) for cyc in cell.faces])
                refX.append(np.array([[G.SITES[P][k] + 4 * bx[k] + x[k] for k in range(3)] for x in cell.X]))
        self.vs = np.array(vs)
        self.offs = np.array(offs, dtype=float)
        self.cellv, self.faces, self.refX = cellv, faces, refX
        self.p0 = np.zeros((self.N, 3))
        self.w0 = np.zeros(self.N)
        for (t, bx), i in self.sid.items():
            self.p0[i] = np.array(G.SITES[t]) + 4 * np.array(bx)
            self.w0[i] = G.weight(t)
        self.L0 = np.diag(4.0 * self.m)
        groups = {}
        for P, fl in enumerate(faces):
            for cyc in fl:
                groups.setdefault(len(cyc), ([], []))
                groups[len(cyc)][0].append(cyc)
                groups[len(cyc)][1].append(P)
        self.fgroups = [(np.array(a), np.array(b)) for a, b in groups.values()]
        self.Jw = None

    def geometry(self, p, w, Gm, L):
        q = p[self.vs] + np.einsum("vak,ik->vai", self.offs, L)
        Gq = np.einsum("ij,vaj->vai", Gm, q)
        qGq = np.einsum("vai,vai->va", q, Gq)
        A = 2 * (Gq[:, 1:] - Gq[:, :1])
        rhs = qGq[:, 1:] - qGq[:, :1] - w[self.vs[:, 1:]] + w[self.vs[:, :1]]
        X = np.linalg.solve(A, rhs[..., None])[..., 0]
        areas = np.zeros(self.N)
        vols = np.zeros(self.N)
        for idx, owner in self.fgroups:
            Y = X[idx]
            B = 0.5 * np.cross(Y, np.roll(Y, -1, axis=1)).sum(1)
            np.add.at(areas, owner, np.linalg.norm(B, axis=1))
            np.add.at(vols, owner, np.einsum("fi,fi->f", B, Y.mean(1)) / 3)
        return X, areas, vols

    def feasible(self, p, w, Gm, L):
        """Scale to det L = 8N, then Newton on weights for equal volumes 8."""
        s = (8 * self.N / np.linalg.det(L)) ** (1 / 3)
        p, L, w = p * s, L * s, w * s * s
        if self.Jw is None:  # volume Jacobian in the weights at the reference, reused (chord Newton)
            X, ar, vo = self.geometry(self.p0, self.w0, np.eye(3), self.L0)
            Jm = np.zeros((self.N - 1, self.N - 1))
            h = 1e-6
            for i in range(1, self.N):
                w2 = self.w0.copy()
                w2[i] += h
                Jm[:, i - 1] = (self.geometry(self.p0, w2, np.eye(3), self.L0)[2][1:] - vo[1:]) / h
            self.Jw = np.linalg.inv(Jm)
        w = w.copy()
        for it in range(200):
            X, ar, vo = self.geometry(p, w, Gm, L)
            r = vo[1:] - 8.0
            if np.abs(r).max() < 1e-12:
                break
            w[1:] -= self.Jw @ r
        X, ar, vo = self.geometry(p, w, Gm, L)
        assert np.abs(vo - 8).max() < 1e-10, np.abs(vo - 8).max()
        return X, ar, vo

    def dists(self, X):
        d2 = np.zeros(self.N)
        for P in range(self.N):
            Y = X[self.cellv[P]]
            R = self.refX[P]
            Yc, Rc = Y - Y.mean(0), R - R.mean(0)
            sv = np.linalg.svd(Yc.T @ Rc, compute_uv=False)
            d2[P] = max((Yc ** 2).sum() + (Rc ** 2).sum() - 2 * sv.sum(), 0.0)
        return d2

    def state(self, dp, dG, dL):
        Gm = np.eye(3) + dG
        X, ar, vo = self.feasible(self.p0 + dp, self.w0.copy(), Gm, self.L0 + dL)
        F = ar.sum() / 2
        return F, self.dists(X)


def probe(per, F0, dp, dG, dL, target):
    """Scale the direction so that max d_P = target; return ratio (F-F0)/sum d^2."""
    nrm = max(np.abs(dp).max(), np.abs(dG).max(), np.abs(dL).max())
    dp, dG, dL = dp * 0.001 / nrm, dG * 0.001 / nrm, dL * 0.001 / nrm
    lo, hi = 0.0, 1.0
    while True:
        F, d2 = per.state(hi * dp, hi * dG, hi * dL)
        if math.sqrt(d2.max()) > target or hi > 1e6:
            break
        lo, hi = hi, hi * 1.5
    for _ in range(22):
        mid = (lo + hi) / 2
        F, d2 = per.state(mid * dp, mid * dG, mid * dL)
        if math.sqrt(d2.max()) > target:
            hi = mid
        else:
            lo = mid
    F, d2 = per.state(lo * dp, lo * dG, lo * dL)
    return (F - F0) / d2.sum(), math.sqrt(d2.max()), F - F0


def soft_modes(k, nmodes, free):
    """Softest generalised eigenvectors (H vs sum_P d_P^2) from the Bloch machinery."""
    res = SOFT["res"]
    p = SOFT["p"]
    n = 47 if free else 32
    H = np.zeros((n, n), dtype=complex)
    C = np.zeros((8, n), dtype=complex)
    W = np.zeros((n, n), dtype=complex)
    for P in range(8):
        _, _, _, gA, gV, HA, HV, M = res[P]
        inc = Bl.incident(P)
        ix, ph = [], []
        for (t, j) in inc:
            e = np.exp(1j * np.dot(k, j))
            ix += [4 * t + mm for mm in range(4)]
            ph += [e] * 4
        nl = len(ix)
        if free:
            ix += list(range(32, 47))
            ph += [1.0] * 15
        nl2 = len(ix)
        ph = np.array(ph)
        Hl = HA[:nl2, :nl2] / 2 + p[P] * HV[:nl2, :nl2]
        Hc = np.conj(ph)[:, None] * Hl * ph[None, :]
        for a in range(nl2):
            np.add.at(H[ix[a]], ix, Hc[a])
        np.add.at(C[P], ix, gV[:nl2] * ph)
        U = np.zeros((M.shape[0], n), dtype=complex)
        for col in range(nl2):
            U[:, ix[col]] += M[:, col] * ph[col]
        Xa = np.array([[G.SITES[P][kk] + x[kk] for kk in range(3)] for x in Bl.CELLS[P].X])
        Pr = Bl.rigid_proj(Xa)
        W += U.conj().T @ (np.eye(U.shape[0]) - Pr) @ U
    _, s, Vt = np.linalg.svd(C)
    Z = Vt[int((s > 1e-10 * s[0]).sum()):].conj().T
    Wz = Z.conj().T @ W @ Z
    ew, ev = np.linalg.eigh(Wz)
    keep = ew > 1e-9 * ew.max()
    Y = Z @ ev[:, keep]
    Hy, Wy = Y.conj().T @ H @ Y, Y.conj().T @ W @ Y
    Lc = np.linalg.cholesky((Wy + Wy.conj().T) / 2)
    Li = np.linalg.inv(Lc)
    lam, vec = np.linalg.eigh(Li @ ((Hy + Hy.conj().T) / 2) @ Li.conj().T)
    modes = [Y @ (Li.conj().T @ vec[:, i]) for i in range(nmodes)]
    return lam[:nmodes], modes


SOFT = {}


def mode_to_period(per, k, v, free, part):
    """Real displacement on the period from a Bloch vector (k components in {0, pi})."""
    dp = np.zeros((per.N, 3))
    for (t, bx), i in per.sid.items():
        z = v[4 * t:4 * t + 3] * np.exp(1j * np.dot(k, bx))
        dp[i] = z.real if part == 0 else z.imag
    dG = np.zeros((3, 3))
    dL = np.zeros((3, 3))
    if free:
        sym = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]
        for mm, (i, j) in enumerate(sym):
            val = v[32 + mm].real if part == 0 else v[32 + mm].imag
            dG[i, j] += val
            if i != j:
                dG[j, i] += val
        dLb = (v[38:47].real if part == 0 else v[38:47].imag).reshape(3, 3)
        dL = dLb * per.m[None, :]
        for (t, bx), i in per.sid.items():  # site copies follow the base-lattice change
            dp[i] += dLb @ np.array(bx, float)
    return dp, dG, dL


def main():
    t0 = time.time()
    from multiprocessing import Pool
    with Pool(8) as pool:
        res = {r[0]: r for r in pool.map(Bl.cell_derivs, range(8))}
    gF, Cv = np.zeros(47), np.zeros((8, 47))
    for P in range(8):
        ix = []
        for (t, j) in Bl.incident(P):
            ix += [4 * t + mm for mm in range(4)]
        ix += list(range(32, 47))
        np.add.at(gF, ix, res[P][3] / 2)
        np.add.at(Cv[P], ix, res[P][4])
    p, *_ = np.linalg.lstsq(Cv.T, -gF, rcond=None)
    SOFT.update(res=res, p=p)
    rng = np.random.default_rng(20261226)
    worst = {}
    out = []
    for m in [(1, 1, 1), (2, 1, 1), (2, 2, 2)]:
        per = Period(m)
        F0, d20 = per.state(np.zeros((per.N, 3)), np.zeros((3, 3)), np.zeros((3, 3)))
        S0 = F0 / (2 * per.N)
        print(f"period {m}: N={per.N}, S0 = {S0:.15f}, max d at reference {math.sqrt(d20.max()):.1e}", flush=True)
        dirs = []
        ks = [np.array(k) * math.pi for k in
              [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (1, 0, 1), (0, 1, 1), (1, 1, 1)]]
        for k in ks:
            if np.any(np.mod(k / math.pi, 2) * (np.array(m) == 1) > 0):
                continue  # mode not periodic on this period
            free = not np.any(k)
            lam, modes = soft_modes(k, 3, free)
            for i, v in enumerate(modes):
                for part in (0, 1):
                    dp, dG, dL = mode_to_period(per, k, v, free, part)
                    if np.abs(dp).max() + np.abs(dG).max() + np.abs(dL).max() < 1e-8:
                        continue
                    dirs.append((f"soft k/pi={np.round(k/math.pi).astype(int)} #{i} lam={lam[i]:.4f}", dp, dG, dL))
        nrand = {1: 40, 2: 25, 8: 12}[len(per.boxes)]
        for i in range(nrand):
            dirs.append((f"random #{i}", rng.normal(size=(per.N, 3)), 0.3 * rng.normal(size=(3, 3)) * (i % 2),
                         0.3 * rng.normal(size=(3, 3)) * (i % 3 == 0)))
        for name, dp, dG, dL in dirs:
            dG = (dG + dG.T) / 2
            for target, g in ((0.05, 0.003), (0.025, 0.012), (0.005, None)):
                ratio, dmax, dF = probe(per, F0, dp, dG, dL, target)
                out.append((m, name, target, ratio, dmax, dF))
                key = (m, target)
                if key not in worst or ratio < worst[key][0]:
                    worst[key] = (ratio, name)
                if name.startswith("soft") and target == 0.005:
                    print(f"   {name}: ratio at max d=0.005 -> {ratio:.5f} (second-order prediction lam/2 = {float(name.split('lam=')[1])/2:.5f})")
        print(f"   {len(dirs)} directions done, {time.time()-t0:.0f}s", flush=True)
    print("\nminimum of (F-F0)/sum d_P^2 over all probed directions:")
    for (m, target), (ratio, name) in sorted(worst.items()):
        need = {0.05: 0.003, 0.025: 0.012, 0.005: float('nan')}[target]
        print(f"  period {m}, max d_P = {target}: {ratio:.5f}  ({name})  record requires >= {need}")
    # negative control: drop the equal-volume constraint (weights fixed, only det L kept);
    # moving sites against the area gradient must lower F, showing the test can see a decrease
    per = Period((1, 1, 1))
    F0 = per.geometry(per.p0, per.w0, np.eye(3), per.L0)[1].sum() / 2
    h = 1e-6
    grad = np.zeros_like(per.w0)
    for i in range(per.N):
        w2 = per.w0.copy()
        w2[i] += h
        grad[i] = (per.geometry(per.p0, w2, np.eye(3), per.L0)[1].sum() / 2 - F0) / h
    w = per.w0 - 0.05 * grad
    X, ar, vo = per.geometry(per.p0, w, np.eye(3), per.L0)
    print(f"\nnegative control (volumes free, weights moved against grad F): F-F0 = {ar.sum()/2-F0:.3e}, "
          f"volumes {np.round(vo, 4)}; with equal volumes this decrease is excluded")
    print(f"total {time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()
