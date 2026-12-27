"""Global second-order check of flat equal-volume A15 (floating point, independent code).

Parametrisation: generalised periodic power diagram with sites p_s, weights w_s,
a common metric G (power |x-q|_G^2 - w) and a free lattice L (reference 4I).
Faces are automatically planar. For each cell P we take the Hessian of
L_P = A_P/2 + p_P V_P with respect to all site copies touching P and (G, L), by
second-order Taylor jets + polarisation. Then:
  k = 0, free lattice and metric: constrained Hessian of the once-counted area F;
  k != 0 (G, L fixed): Hermitian Bloch blocks on the 32 site/weight parameters;
    the 8 weight velocities are eliminated with the volume equations, leaving all
    24 site velocities (no directions dropped).
Reported: min over the feasible tangent of
  r1 = F'' / sum_P |(I-P_rigid) u_P|^2   (record, periods.md (1): >= 1/25),
  r2 = F'' / sum_v |u_v|^2  vs |k|^2/(331+4.2|k|^2)   (record, dispersion bound),
  r3 = F'' / sum_p |a_p|^2  vs |k|^2/(105+3.1|k|^2)   (record, site bound).
Usage: python -I bloch.py   (uses up to 8 worker processes)
"""
import itertools
import math
import os
import sys
import time
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np

import a15geom as G
from cellcheck import Jet, jcross, jdot

CELLS = [G.Cell(s) for s in range(8)]


def incident(P):
    cell = CELLS[P]
    inc = [(P, (0, 0, 0))]
    for f in range(len(cell.faces)):
        q = tuple(G.SITES[P][k] + cell.r[f][k] for k in range(3))
        t, j = G.site_of(q)
        inc.append((t, j))
    return inc


def vertex_sites(P):
    """For each vertex of cell P: indices (into incident(P)) of its 4 sites."""
    cell = CELLS[P]
    return [[0] + [1 + f for f in cell.tri[v]] for v in range(len(cell.X))]


def geometry(P, d, num_jet=True):
    """Jets (in direction d over local parameters) of A_P, V_P and vertex positions."""
    inc = incident(P)
    nloc = 4 * len(inc)
    z = 0.0
    J = lambda a, b=0.0: Jet(a, b, z)
    Gm = [[J(1.0 if i == k else 0.0) for k in range(3)] for i in range(3)]
    sym = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]
    for m, (i, k) in enumerate(sym):
        e = d.get(nloc + m, 0.0)
        if e:
            Gm[i][k] = Gm[i][k] + J(0.0, e)
            if i != k:
                Gm[k][i] = Gm[k][i] + J(0.0, e)
    Lm = [[J(4.0 if i == k else 0.0, d.get(nloc + 6 + 3 * i + k, 0.0)) for k in range(3)] for i in range(3)]
    q, w = [], []
    for a, (t, j) in enumerate(inc):
        pos = []
        for i in range(3):
            x = J(float(G.SITES[t][i]), d.get(4 * a + i, 0.0))
            for k in range(3):
                if j[k]:
                    x = x + Lm[i][k].scale(float(j[k]))
            pos.append(x)
        q.append(pos)
        w.append(J(G.weight(t), d.get(4 * a + 3, 0.0)))
    Gq = [[sum((Gm[i][k] * q[a][k] for k in range(1, 3)), Gm[i][0] * q[a][0]) for i in range(3)] for a in range(len(inc))]
    qGq = [jdot(q[a], Gq[a]) for a in range(len(inc))]
    cell = CELLS[P]
    X = []
    for vs in vertex_sites(P):
        a0 = vs[0]
        rows, rhs = [], []
        for b in vs[1:]:
            rows.append([(Gq[b][i] - Gq[a0][i]).scale(2.0) for i in range(3)])
            rhs.append(qGq[b] - qGq[a0] - w[b] + w[a0])
        c0, c1, c2 = jcross(rows[1], rows[2]), jcross(rows[2], rows[0]), jcross(rows[0], rows[1])
        det = jdot(rows[0], c0)
        X.append([(c0[k] * rhs[0] + c1[k] * rhs[1] + c2[k] * rhs[2]) / det for k in range(3)])
    area = J(0.0)
    vol = J(0.0)
    for cyc in cell.faces:
        B = [J(0.0)] * 3
        for jj in range(len(cyc)):
            cr = jcross(X[cyc[jj]], X[cyc[(jj + 1) % len(cyc)]])
            B = [B[k] + cr[k] for k in range(3)]
        B = [x.scale(0.5) for x in B]
        area = area + jdot(B, B).sqrt()
        m = len(cyc)
        bar = [sum((X[v][k] for v in cyc[1:]), X[cyc[0]][k]).scale(1.0 / m) for k in range(3)]
        vol = vol + jdot(B, bar).scale(1.0 / 3)
    return area, vol, X


def cell_derivs(P):
    n = 4 * len(incident(P)) + 15
    gA, gV = np.zeros(n), np.zeros(n)
    HA, HV = np.zeros((n, n)), np.zeros((n, n))
    nv = len(CELLS[P].X)
    M = np.zeros((3 * nv, n))
    c2 = {}
    a, v, X = geometry(P, {})
    A0, V0 = a.a, v.a
    for i in range(n):
        a, v, X = geometry(P, {i: 1.0})
        gA[i], gV[i] = a.b, v.b
        c2[i] = (a.c, v.c)
        HA[i, i], HV[i, i] = 2 * a.c, 2 * v.c
        for vv in range(nv):
            for k in range(3):
                M[3 * vv + k, i] = X[vv][k].b
    for i in range(n):
        for j in range(i + 1, n):
            a, v, _ = geometry(P, {i: 1.0, j: 1.0})
            HA[i, j] = HA[j, i] = a.c - c2[i][0] - c2[j][0]
            HV[i, j] = HV[j, i] = v.c - c2[i][1] - c2[j][1]
    # a common shift of all local weights is an exact gauge (A, V, X depend only on weight
    # differences); project it out so rounding noise along it is not amplified at small |k|
    e = np.zeros(n)
    e[3:n - 15:4] = 1
    Q = np.eye(n) - np.outer(e, e) / (e @ e)
    gA, gV, HA, HV, M = Q @ gA, Q @ gV, Q @ HA @ Q, Q @ HV @ Q, M @ Q
    return P, A0, V0, gA, gV, HA, HV, M


def rigid_proj(Xv):
    """Projector onto rigid velocities of the vertex set Xv (nv x 3)."""
    nv = len(Xv)
    R = np.zeros((3 * nv, 6))
    for v in range(nv):
        for k in range(3):
            R[3 * v + k, k] = 1
        x = Xv[v]
        R[3 * v:3 * v + 3, 3:] = np.array([[0, x[2], -x[1]], [-x[2], 0, x[0]], [x[1], -x[0], 0]])
    Q, _ = np.linalg.qr(R)
    return Q @ Q.T


def main():
    t0 = time.time()
    with Pool(8) as pool:
        res = pool.map(cell_derivs, range(8))
    res = {r[0]: r for r in res}
    print(f"cell Hessians done in {time.time()-t0:.0f}s")
    A0 = sum(r[1] for r in res.values())
    print("F0 = sum A_P/2 =", A0 / 2, " S0 =", A0 / 2 / 16, " volumes:", [round(res[P][2], 12) for P in range(8)])
    c = 2 ** (1 / 3)
    S0x = (24 * math.sqrt(5) * c * c / 2 + 24 * math.sqrt(6) * (1 - c * c / 3) + 6 * (4 - c * c)) / 16
    print("closed form S0 =", S0x)
    # vertex positions per cell (absolute), rigid projectors
    Xabs = {}
    for P in range(8):
        Xabs[P] = np.array([[G.SITES[P][k] + x[k] for k in range(3)] for x in CELLS[P].X])
    Pr = {P: rigid_proj(Xabs[P]) for P in range(8)}
    # ---------- k = 0 with free metric and lattice ----------
    n0 = 32 + 15
    def gmap(P):
        inc = incident(P)
        idx = []
        for (t, j) in inc:
            idx += [4 * t, 4 * t + 1, 4 * t + 2, 4 * t + 3]
        return idx + list(range(32, 47))
    gF, Cv = np.zeros(n0), np.zeros((8, n0))
    HF, HVs = np.zeros((n0, n0)), [np.zeros((n0, n0)) for _ in range(8)]
    for P in range(8):
        _, _, _, gA, gV, HA, HV, M = res[P]
        ix = gmap(P)
        np.add.at(gF, ix, gA / 2)
        np.add.at(Cv[P], ix, gV)
        ii, jj = np.meshgrid(ix, ix, indexing="ij")
        np.add.at(HF, (ii, jj), HA / 2)  # duplicate indices accumulate
        np.add.at(HVs[P], (ii, jj), HV)
    p, *_ = np.linalg.lstsq(Cv.T, -gF, rcond=None)
    print("pressures:", np.round(p, 12), " stationarity residual (47 params):", np.abs(gF + Cv.T @ p).max())
    H0 = HF + sum(p[P] * HVs[P] for P in range(8))
    # vertex velocity maps
    def Umaps(phase_fn, n, gidx):
        Ucell = {}
        for P in range(8):
            M = res[P][7]
            U = np.zeros((M.shape[0], n), dtype=complex)
            for col, (gi, ph) in enumerate(gidx(P)):
                if gi is not None:
                    U[:, gi] += M[:, col] * ph
            Ucell[P] = U
        return Ucell
    def gidx0(P):
        return [(g, 1.0) for g in gmap(P)]
    U0 = Umaps(None, n0, gidx0)
    W1 = sum((U0[P].conj().T @ (np.eye(U0[P].shape[0]) - Pr[P]) @ U0[P]).real for P in range(8))
    # distinct vertices mod lattice: take each vertex once
    reps = {}
    for P in range(8):
        for v, x in enumerate(Xabs[P]):
            key = tuple(np.round(np.mod(x, 4.0), 6) % 4.0)
            reps.setdefault(key, (P, v))
    print("distinct vertices per period:", len(reps))
    def W2(Ucell, n):
        W = np.zeros((n, n), dtype=complex)
        for (P, v) in reps.values():
            Uv = Ucell[P][3 * v:3 * v + 3]
            W += Uv.conj().T @ Uv
        return W
    W2_0 = W2(U0, n0).real
    # rank comparison: power-diagram tangent vs first-order coplanar vertex fields
    Uall = np.vstack([U0[P].real for P in range(8)])
    sv = np.linalg.svd(Uall, compute_uv=False)
    rank_pd = int((sv > 1e-8 * sv[0]).sum())
    print(f"rank of d(vertex positions of all cells)/d(47 power-diagram params) = {rank_pd}")
    # first-order coplanarity in vertex (+ lattice) coordinates, independent of the power diagram
    keys = list(reps.keys())
    kidx = {kk: i for i, kk in enumerate(keys)}
    faces = []
    for P in range(8):
        for cyc in CELLS[P].faces:
            pts = Xabs[P][cyc]
            ent = []
            for x in pts:
                key = tuple(np.round(np.mod(x, 4.0), 6) % 4.0)
                rep = np.array(key)
                off = np.round((x - rep) / 4).astype(int)
                ent.append((kidx[key], off))
            faces.append((pts, ent))
    def coplanar_rank(k, lattice):
        nvar = 3 * len(keys) + (9 if lattice else 0)
        rows = []
        for pts, ent in faces:
            m = len(pts)
            cen = pts.mean(0)
            nrm = np.cross(pts[1] - pts[0], pts[2] - pts[0])
            nrm /= np.linalg.norm(nrm)
            e1 = pts[0] - cen
            e1 /= np.linalg.norm(e1)
            e2 = np.cross(nrm, e1)
            E = np.column_stack([np.ones(m), (pts - cen) @ e1, (pts - cen) @ e2])
            Qf, _ = np.linalg.qr(E, mode="complete")
            for col in range(3, m):
                row = np.zeros(nvar, dtype=complex)
                for jj, (vi, off) in enumerate(ent):
                    ph = np.exp(1j * np.dot(k, off))
                    row[3 * vi:3 * vi + 3] += Qf[jj, col] * nrm * ph
                    if lattice:
                        for i in range(3):
                            for kk2 in range(3):
                                row[3 * len(keys) + 3 * i + kk2] += Qf[jj, col] * nrm[i] * off[kk2]
                rows.append(row)
        A = np.array(rows)
        s = np.linalg.svd(A, compute_uv=False)
        r = int((s > 1e-9 * s[0]).sum())
        return nvar, r
    nvar, r = coplanar_rank(np.zeros(3), True)
    print(f"k=0 first-order coplanarity, vertices+lattice: {nvar} variables, rank {r}, kernel {nvar-r}"
          f" (power-diagram image rank {rank_pd})")
    for kv in [(0.7, 0.2, 0.1), (math.pi, math.pi, math.pi), (0.01, 0.0, 0.0), (1.3, -2.0, 0.4)]:
        kv = np.array(kv)
        nvar, r = coplanar_rank(kv, False)
        # image rank of the Bloch power-diagram map
        Ucell = {}
        Ub = []
        for P in range(8):
            M = res[P][7]
            U = np.zeros((M.shape[0], 32), dtype=complex)
            for col, (t, j) in enumerate([x for x in incident(P) for _ in range(4)]):
                U[:, 4 * t + col % 4] += M[:, col] * np.exp(1j * np.dot(kv, j))
            Ub.append(U)
        s = np.linalg.svd(np.vstack(Ub), compute_uv=False)
        print(f"k={kv}: coplanar kernel {nvar-r} (of {nvar}), power-diagram image rank {(s > 1e-9*s[0]).sum()}")
    # feasible tangent: C v = 0; remove directions with W1 = 0 (rigid motions, gauges)
    def restricted(H, C, Wlist, cut=1e-9):
        _, s, Vt = np.linalg.svd(C)
        r = int((s > 1e-10 * s[0]).sum())
        Z = Vt[r:].conj().T
        Wz = Z.conj().T @ Wlist[0] @ Z
        ew, ev = np.linalg.eigh(Wz)
        keep = ew > cut * ew.max()
        Y = Z @ ev[:, keep]
        Hy = Y.conj().T @ H @ Y
        null = Z @ ev[:, ~keep]
        hn = np.abs(null.conj().T @ H @ null).max() if null.shape[1] else 0.0
        out = []
        for Wm in Wlist:
            Wy = Y.conj().T @ Wm @ Y
            Lc = np.linalg.cholesky((Wy + Wy.conj().T) / 2)
            Li = np.linalg.inv(Lc)
            out.append(np.linalg.eigvalsh(Li @ ((Hy + Hy.conj().T) / 2) @ Li.conj().T).min())
        return Y.shape[1], (~keep).sum(), hn, out
    dim, nnull, hn, (r1, r2) = restricted(H0, Cv, [W1, W2_0])
    print(f"k=0 free lattice+metric: tangent dim mod (rigid+gauge) = {dim}, removed {nnull} (|H| there {hn:.1e});"
          f" min F''/sum d_P^2 = {r1:.6f}; min F''/sum|u_v|^2 = {r2:.6f}")
    # fixed metric (ordinary power diagram) but free lattice
    keepG = [i for i in range(n0) if not 32 <= i < 38]
    dim, nnull, hn, (r1g,) = restricted(H0[np.ix_(keepG, keepG)], Cv[:, keepG], [W1[np.ix_(keepG, keepG)]])
    print(f"k=0 ordinary power diagram + free lattice: tangent dim = {dim}; min F''/sum d_P^2 = {r1g:.6f}")
    # ---------- Bloch blocks, G and L fixed ----------
    def block(k):
        n = 32
        H = np.zeros((n, n), dtype=complex)
        C = np.zeros((8, n), dtype=complex)
        Ucell = {}
        for P in range(8):
            _, _, _, gA, gV, HA, HV, M = res[P]
            inc = incident(P)
            ix, ph = [], []
            for (t, j) in inc:
                e = np.exp(1j * np.dot(k, j))
                ix += [4 * t + m for m in range(4)]
                ph += [e] * 4
            nl = len(ix)
            ph = np.array(ph)
            Hl = (HA[:nl, :nl] / 2 + p[P] * HV[:nl, :nl])
            Hc = np.conj(ph)[:, None] * Hl * ph[None, :]
            for a in range(nl):
                np.add.at(H[ix[a]], ix, Hc[a])
            np.add.at(C[P], ix, gV[:nl] * ph)
            U = np.zeros((M.shape[0], n), dtype=complex)
            for col in range(nl):
                U[:, ix[col]] += M[:, col] * ph[col]
            Ucell[P] = U
        W1k = sum(Ucell[P].conj().T @ (np.eye(Ucell[P].shape[0]) - Pr[P]) @ Ucell[P] for P in range(8))
        W2k = W2(Ucell, 32)
        W3k = np.zeros((32, 32), dtype=complex)
        for s in range(8):
            for m in range(3):
                W3k[4 * s + m, 4 * s + m] = 1
        return H, C, W1k, W2k, W3k
    SI = [4 * s + m for s in range(8) for m in range(3)]
    WI = [4 * s + 3 for s in range(8)]
    def eliminated(H, C, Wlist):
        """k != 0: solve the 8 volume equations for the 8 weight velocities, so the
        tangent is parametrised by the 24 site velocities a (no truncation)."""
        Cw = C[:, WI]
        T = np.zeros((32, 24), dtype=complex)
        T[SI, range(24)] = 1
        T[WI, :] = -np.linalg.solve(Cw, C[:, SI])
        Ht = T.conj().T @ H @ T
        Ht = (Ht + Ht.conj().T) / 2
        out = []
        for Wm in Wlist:
            if Wm is None:  # site norm: W = I on a
                out.append(np.linalg.eigvalsh(Ht).min())
                continue
            Wt = T.conj().T @ Wm @ T
            Li = np.linalg.inv(np.linalg.cholesky((Wt + Wt.conj().T) / 2))
            out.append(np.linalg.eigvalsh(Li @ Ht @ Li.conj().T).min())
        return np.linalg.cond(Cw), out
    worst = {"r1": (1e9, None), "q2": (1e9, None), "q3": (1e9, None)}
    rows = []
    ks = []
    g = np.linspace(-math.pi, math.pi, 13)
    for a in g:
        for b in g:
            for cc in g:
                if a >= 0 and b >= a and cc >= b:  # cubic point-group wedge 0<=kx<=ky<=kz
                    ks.append(np.array([a, b, cc]))
    rng = np.random.default_rng(1)
    for _ in range(300):
        ks.append(rng.uniform(-math.pi, math.pi, 3))
    for eps in [1e-3, 1e-2, 0.05, 0.1, 0.3, 1.0]:
        for dvec in [(1, 0, 0), (1, 1, 0), (1, 1, 1), (0.3, 0.5, 0.81), (-0.7, 0.2, 0.4)]:
            dv = np.array(dvec, float)
            ks.append(eps * dv / np.linalg.norm(dv))
    for k in ks:
        if np.linalg.norm(k) < 1e-12:
            continue
        H, C, W1k, W2k, W3k = block(k)
        _, s, _ = np.linalg.svd(C)
        dim = 32 - int((s > 1e-10 * s[0]).sum())
        condw, (r1, r2, r3) = eliminated(H, C, [W1k, W2k, None])
        kk = float(k @ k)
        b2 = kk / (331 + 4.2 * kk)
        b3 = kk / (105 + 3.1 * kk)
        rows.append((k, dim, r1, r2, r3, r2 / b2, r3 / b3, condw))
        if dim != 24:
            print(f"  note: k={np.round(k,4)} tangent dim {dim}")
        if condw > 1e6:  # |k| = 0.001: values change between equivalent formulations; not used
            continue
        if r1 < worst["r1"][0]:
            worst["r1"] = (r1, k)
        if r2 / b2 < worst["q2"][0]:
            worst["q2"] = (r2 / b2, k)
        if r3 / b3 < worst["q3"][0]:
            worst["q3"] = (r3 / b3, k)
    dims = sorted({r[1] for r in rows})
    nbad = sum(r[7] > 1e6 for r in rows)
    print(f"Bloch blocks: {len(rows)} wavevectors, tangent dims {dims};"
          f" minima below use {len(rows) - nbad} (dropped {nbad} with cond > 1e6)")
    print(f"  min F''/sum_P d_P^2           = {worst['r1'][0]:.6f} at k={np.round(worst['r1'][1],4)} (record: >= 0.04)")
    print(f"  min (F''/sum|u_v|^2)/bound_u  = {worst['q2'][0]:.4f} at k={np.round(worst['q2'][1],4)} (record: >= 1)")
    print(f"  min (F''/sum|a_p|^2)/bound_a  = {worst['q3'][0]:.4f} at k={np.round(worst['q3'][1],4)} (record: >= 1)")
    print(f"  max cond(volume/weight block) = {max(r[7] for r in rows):.2e}")
    print("  small-k samples (|k|, F''/sum d_P^2, F''/|u|^2 / |k|^2, F''/|a|^2 / |k|^2, cond):"
          f"   record constants 1/331={1/331:.6f}, 1/105={1/105:.6f}")
    for r in rows:
        nk = np.linalg.norm(r[0])
        if nk <= 0.051:
            print(f"    |k|={nk:.3g} dir={np.round(r[0]/nk,3)}  {r[2]:.7f}  {r[3]/nk**2:.7f}  {r[4]/nk**2:.7f}"
                  f"  {r[7]:.1e}")
    print(f"total {time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()
