"""Independent check of periodic equal-volume foams given as *_flat.json.

flat:   python foamcheck.py flat FILE...
curved: python foamcheck.py curved FILE m
Mesh: each film is fanned from its vertex centroid, every fan triangle is cut
into m^2 triangles; all mesh nodes move freely in 3D, lattice is lower
triangular (6 dof); n equal-volume constraints; Newton-KKT with exact
(analytic) Hessians and adaptive Levenberg shift.
"""
import json, sys, time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

EPS = np.zeros((3, 3, 3))
for i, j, k in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]:
    EPS[i, j, k] = 1.0
    EPS[i, k, j] = -1.0
LIDX = [(0, 0), (1, 0), (1, 1), (2, 0), (2, 1), (2, 2)]  # (row j, col i) of L


def build(d, m):
    L0 = np.array(d["lattice"], float)
    X = [np.array(p, float) for p in d["vertices_xyz"]]
    edges = {}
    area_tris, vol_tris = [], []  # (3 x (node, shift)) ; vol: (cell, sign, tri)
    films = d["films"]
    ncell = d["cells"]

    def pos(node, s):
        return X[node] + np.array(s, float) @ L0

    def newnode(p):
        X.append(np.array(p, float))
        return len(X) - 1

    def edge_nodes(v1, s1, v2, s2):
        """m+1 (node, shift) along the edge from (v1,s1) to (v2,s2)."""
        s1, s2 = np.array(s1), np.array(s2)
        k1 = (v1, v2, tuple(s2 - s1))
        k2 = (v2, v1, tuple(s1 - s2))
        key = min(k1, k2)
        if key not in edges:
            a, b, ds = key
            pa, pb = X[a], X[b] + np.array(ds, float) @ L0
            edges[key] = [newnode(pa + (pb - pa) * t / m) for t in range(1, m)]
        inner = edges[key]
        if key == k1:
            mid = [(n, tuple(s1)) for n in inner]
        else:
            mid = [(n, tuple(s2)) for n in inner[::-1]]
        return [(v1, tuple(s1))] + mid + [(v2, tuple(s2))]

    # orientation: cell centres from film centroids
    cent = np.zeros((ncell, 3))
    cnt = np.zeros(ncell)
    fdata = []
    for f in films:
        P = np.array([pos(v, s) for v, s in f["verts"]])
        g = P.mean(0)
        k = len(P)
        nvec = sum(np.cross(P[i] - g, P[(i + 1) % k] - g) for i in range(k)) / 2
        sh = np.array(f["shift"], float) @ L0
        a, b = f["cells"]
        cent[a] += g; cnt[a] += 1
        cent[b] += g - sh; cnt[b] += 1
        fdata.append((g, nvec, sh))
    cent /= cnt[:, None]
    for f, (g, nvec, sh) in zip(films, fdata):
        a, b = f["cells"]
        sign = 1 if nvec @ (cent[b] + sh - cent[a]) > 0 else -1
        loop = f["verts"]
        k = len(loop)
        C = newnode(g)
        spokes = []
        for v, s in loop:
            pv = pos(v, s)
            spokes.append([(C, (0, 0, 0))] + [(newnode(g + (pv - g) * t / m), (0, 0, 0)) for t in range(1, m)] + [(v, tuple(s))])
        tris = []
        for i in range(k):
            j = (i + 1) % k
            v1, s1 = loop[i]
            v2, s2 = loop[j]
            E = edge_nodes(v1, s1, v2, s2)
            grid = {}
            for aa in range(m + 1):
                for bb in range(m + 1 - aa):
                    if bb == 0:
                        grid[aa, bb] = spokes[i][aa]
                    elif aa == 0:
                        grid[aa, bb] = spokes[j][bb]
                    elif aa + bb == m:
                        grid[aa, bb] = E[bb]
                    else:
                        p = g + (pos(v1, s1) - g) * aa / m + (pos(v2, s2) - g) * bb / m
                        grid[aa, bb] = (newnode(p), (0, 0, 0))
            for aa in range(m):
                for bb in range(m - aa):
                    tris.append((grid[aa, bb], grid[aa + 1, bb], grid[aa, bb + 1]))
                    if aa + bb <= m - 2:
                        tris.append((grid[aa + 1, bb], grid[aa + 1, bb + 1], grid[aa, bb + 1]))
        fs = np.array(f["shift"])
        for t in tris:
            area_tris.append(t)
            vol_tris.append((a, sign, t))
            tb = tuple((n, tuple(np.array(s) - fs)) for n, s in t)
            vol_tris.append((b, -sign, tb))
    return L0, np.array(X), area_tris, vol_tris


def linmap(tris, N):
    """Sparse M with p (T*9) = M q, q = [x (3N), L lower-tri (6)]."""
    rows, cols, vals = [], [], []
    r = 0
    for t in tris:
        for node, s in t:
            for i in range(3):
                rows.append(r); cols.append(3 * node + i); vals.append(1.0)
                for li, (jj, ii) in enumerate(LIDX):
                    if ii == i and s[jj] != 0:
                        rows.append(r); cols.append(3 * N + li); vals.append(float(s[jj]))
                r += 1
    return sp.csr_matrix((vals, (rows, cols)), shape=(r, 3 * N + 6))


def area_derivs(P):
    p0, p1, p2 = P[:, 0], P[:, 1], P[:, 2]
    n = np.cross(p0, p1) + np.cross(p1, p2) + np.cross(p2, p0)
    nn = np.linalg.norm(n, axis=1)
    u = n / nn[:, None]
    A = 0.5 * nn
    T = len(P)
    J = np.zeros((T, 3, 9))  # dn_k / dp
    for blk, (q1, q2) in enumerate([(p1, p2), (p2, p0), (p0, p1)]):
        J[:, :, 3 * blk:3 * blk + 3] = np.einsum("kij,tj->tki", EPS, q1 - q2)
    g = 0.5 * np.einsum("tk,tkc->tc", u, J)
    proj = np.eye(3)[None] - u[:, :, None] * u[:, None, :]
    H = 0.5 * np.einsum("tkc,tkl,tld->tcd", J, proj, J) / nn[:, None, None]
    Uk = 0.5 * np.einsum("tk,kij->tij", u, EPS)  # second-derivative term
    for b1, b2 in [(0, 1), (1, 2), (2, 0)]:
        H[:, 3 * b1:3 * b1 + 3, 3 * b2:3 * b2 + 3] += Uk
        H[:, 3 * b2:3 * b2 + 3, 3 * b1:3 * b1 + 3] += Uk.transpose(0, 2, 1)
    return A, g, H, u


def det_derivs(P):
    p0, p1, p2 = P[:, 0], P[:, 1], P[:, 2]
    D = np.einsum("ti,ti->t", p0, np.cross(p1, p2))
    g = np.concatenate([np.cross(p1, p2), np.cross(p2, p0), np.cross(p0, p1)], axis=1)
    T = len(P)
    H = np.zeros((T, 9, 9))
    for (b1, b2, pc) in [(0, 1, p2), (1, 2, p0), (2, 0, p1)]:
        B = np.einsum("ijk,tk->tij", EPS, pc)
        H[:, 3 * b1:3 * b1 + 3, 3 * b2:3 * b2 + 3] = B
        H[:, 3 * b2:3 * b2 + 3, 3 * b1:3 * b1 + 3] = B.transpose(0, 2, 1)
    return D, g, H


def blockdiag(H):
    T = len(H)
    return sp.bsr_matrix((H, np.arange(T), np.arange(T + 1)), shape=(9 * T, 9 * T)).tocsr()


class Foam:
    def __init__(self, d, m):
        self.n = d["cells"]
        L0, X, at, vt = build(d, m)
        self.N = len(X)
        self.MA = linmap(at, self.N)
        self.MV = linmap([t for _, _, t in vt], self.N)
        self.cell = np.array([c for c, _, _ in vt])
        self.sgn = np.array([s for _, s, _ in vt], float)
        self.q0 = np.concatenate([X.ravel(), [L0[j, i] for j, i in LIDX]])
        self.V0 = abs(np.linalg.det(L0)) / self.n
        self.TA = len(at)

    def lattice(self, q):
        L = np.zeros((3, 3))
        for li, (j, i) in enumerate(LIDX):
            L[j, i] = q[3 * self.N + li]
        return L

    def evaluate(self, q, lam=None, hess=False):
        PA = (self.MA @ q).reshape(-1, 3, 3)
        PV = (self.MV @ q).reshape(-1, 3, 3)
        A, gA, HA, uA = area_derivs(PA)
        D, gD, HD = det_derivs(PV)
        F = A.sum()
        gradF = self.MA.T @ gA.ravel()
        w = self.sgn / 6.0
        V = np.bincount(self.cell, weights=w * D, minlength=self.n)
        TV = len(PV)
        rows = np.repeat(self.cell, 9)
        cols = np.arange(9 * TV)
        Jp = sp.csr_matrix(((w[:, None] * gD).ravel(), (rows, cols)), shape=(self.n, 9 * TV))
        J = (Jp @ self.MV).tocsr()
        out = dict(F=F, gradF=gradF, V=V, J=J, uA=uA, A=A)
        if hess:
            HFp = blockdiag(HA)
            HL = self.MA.T @ HFp @ self.MA
            HVp = blockdiag((lam[self.cell] * w)[:, None, None] * HD)
            HL = HL - self.MV.T @ HVp @ self.MV
            out["HL"] = HL.tocsr()
        return out

    def S(self, F):
        return 2 * F / self.n / self.V0 ** (2 / 3)


def solve(foam, maxit=200, tol=1e-12, log=print):
    q = foam.q0.copy()
    nq = len(q)
    free = np.ones(nq, bool)
    free[0:3] = False  # pin node 0 (translation)
    idx = np.where(free)[0]
    ev = foam.evaluate(q)
    # initial multipliers: least squares
    Jf = ev["J"][:, idx]
    lam = spla.lsqr(Jf.T, ev["gradF"][idx], atol=1e-14, btol=1e-14)[0]
    mu = 1e-2
    def resid(ev, lam):
        r1 = ev["gradF"][idx] - ev["J"][:, idx].T @ lam
        r2 = ev["V"] - foam.V0
        return np.linalg.norm(r1), np.abs(r2).max()
    r = resid(ev, lam)
    for it in range(maxit):
        ev = foam.evaluate(q, lam, hess=True)
        H = ev["HL"][idx][:, idx]
        Jf = ev["J"][:, idx]
        rhs = np.concatenate([-(ev["gradF"][idx] - Jf.T @ lam), -(ev["V"] - foam.V0)])
        while True:
            K = sp.bmat([[H + mu * sp.identity(len(idx)), Jf.T], [Jf, None]], format="csc")
            sol = spla.spsolve(K, rhs)
            dq = sol[:len(idx)]
            dlam = -sol[len(idx):]
            qn = q.copy(); qn[idx] += dq
            evn = foam.evaluate(qn)
            if np.all(np.isfinite(evn["A"])) and evn["A"].min() > 0:
                rn = resid(evn, lam + dlam)
                if rn[0] + 10 * rn[1] < r[0] + 10 * r[1] or (rn[0] < 1e-9 and rn[1] < 1e-12):
                    break
            mu = mu * 10 if mu > 0 else 1e-8
            if mu > 1e8:
                log("step failed"); return q, lam, False
        q, lam, r = qn, lam + dlam, rn
        log(f"it {it} S={foam.S(evn['F']):.12f} grad={r[0]:.2e} vol={r[1]:.2e} mu={mu:.0e}")
        mu = mu / 10 if mu > 1e-10 else 0.0
        if r[0] < tol and r[1] < 1e-12:
            return q, lam, True
    return q, lam, False


def flat_report(path):
    d = json.load(open(path))
    foam = Foam(d, 1)
    ev = foam.evaluate(foam.q0)
    S = foam.S(ev["F"])
    relV = np.abs(ev["V"] / foam.V0 - 1).max()
    # face composition per cell
    faces = np.zeros(d["cells"], int)
    for f in d["films"]:
        for c in f["cells"]:
            faces[c] += 1
    comp = {k: int((faces == k).sum()) for k in sorted(set(faces))}
    print(f"{d['name']:8s} n={d['cells']:3d} films={len(d['films']):4d} S_flat={S:.10f} max|V/V0-1|={relV:.1e} faces:{comp}")


def curved_run(path, m):
    d = json.load(open(path))
    t0 = time.time()
    foam = Foam(d, m)
    log = lambda s: print(s, flush=True)
    log(f"{d['name']} m={m} nodes={foam.N} triangles={foam.TA} unknowns={3*foam.N+6-3}")
    u_flat = foam.evaluate(foam.q0)["uA"]
    q, lam, ok = solve(foam, log=log)
    ev = foam.evaluate(q)
    V = ev["V"]
    cosmin = np.einsum("ti,ti->t", ev["uA"], u_flat).min()
    res = dict(name=d["name"], m=m, nodes=foam.N, triangles=foam.TA, converged=bool(ok),
               S=foam.S(ev["F"]), vol_rel_spread=float((V.max() - V.min()) / foam.V0),
               min_cos_normal_vs_flat=float(cosmin), min_tri_area=float(ev["A"].min()),
               lattice=foam.lattice(q).tolist(), seconds=round(time.time() - t0, 1))
    print("RESULT " + json.dumps(res), flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "flat":
        for p in sys.argv[2:]:
            flat_report(p)
    else:
        curved_run(sys.argv[2], int(sys.argv[3]))
