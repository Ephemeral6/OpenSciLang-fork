"""Independent check: constrained second variation of area for the curved
Weaire-Phelan (A15) foam on explicit periodic supercells.

Own implementation (numpy/scipy only):
  * topology = Voronoi of the A15 sites (cube of side 2 per 8 bubbles) in an
    nx x ny x nz supercell, built directly on the supercell;
  * each film: fan triangulation from its area centroid (or vertex mean),
    each fan triangle split into m^2 triangles;
  * dofs: film-interior node 1 (flat-film normal), edge-interior node 2
    (plane normal to the straight Voronoi edge), quadruple vertex 3;
  * analytic gradients and Hessians of triangle area and of the
    divergence-theorem bubble volumes (checked by finite differences);
  * Newton on the KKT system for equal volumes 1;
  * dense constrained spectrum: Z = null(J) (all N volume rows, SVD),
    eig of Z^T H Z (count of negatives) and of (Z^T H Z, Z^T M Z) with lumped
    mass (1/3 of adjacent triangle area, each film once);
  * eigenvalues sorted into characters of the translations by 2 (one 8-bubble
    period) along x, y, z via projectors.
usage: python wpsc.py m nx ny nz [vmean]
"""
import sys, time, itertools
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spl
import scipy.linalg as sl
from scipy.spatial import Voronoi

BASE = np.array([[0, 0, 0], [1, 1, 1],
                 [.5, 0, 1], [1.5, 0, 1], [1, .5, 0], [1, 1.5, 0],
                 [0, 1, .5], [0, 1, 1.5]], float)


def skew(v):
    """[v]_x for an array of vectors (..., 3) -> (..., 3, 3)."""
    z = np.zeros(v.shape[:-1])
    return np.stack([np.stack([z, -v[..., 2], v[..., 1]], -1),
                     np.stack([v[..., 2], z, -v[..., 0]], -1),
                     np.stack([-v[..., 1], v[..., 0], z], -1)], -2)


class Foam:
    def __init__(self, m, nc=(1, 1, 1), centroid='area'):
        self.m = m
        nc = np.array(nc)
        L = 2.0 * nc
        self.L = L
        sites = np.array([b + 2.0 * np.array(c) for c in itertools.product(
            range(nc[0]), range(nc[1]), range(nc[2])) for b in BASE])
        N = len(sites)
        self.N = N
        self.sites = sites
        shifts = np.array(list(itertools.product((-1, 0, 1), repeat=3)))
        i0 = int(np.where((shifts == 0).all(1))[0][0])
        pts = np.concatenate([sites + s * L for s in shifts])
        vor = Voronoi(pts)
        # ---- faces
        faces = {}
        for (p, q), rv in zip(vor.ridge_points, vor.ridge_vertices):
            for a_, b_ in ((p, q), (q, p)):
                if a_ // N != i0:
                    continue
                a, b = a_ % N, b_ % N
                s = tuple(shifts[b_ // N])
                key = (a, b, s)
                rkey = (b, a, tuple(-np.array(s)))
                if key in faces or rkey in faces:
                    continue
                assert -1 not in rv
                X = vor.vertices[rv]
                nrm = sites[b] + np.array(s) * L - sites[a]
                nrm = nrm / np.linalg.norm(nrm)
                c0 = X.mean(0)
                e1 = X[0] - c0
                e1 -= nrm * (e1 @ nrm)
                e1 /= np.linalg.norm(e1)
                e2 = np.cross(nrm, e1)
                ang = np.arctan2((X - c0) @ e2, (X - c0) @ e1)
                X = X[np.argsort(ang)]
                faces[key] = (X, nrm)
        self.faces = [(k[0], k[1], np.array(k[2]), v[0], v[1])
                      for k, v in faces.items()]
        # ---- quadruple vertices (periodic dedupe)
        Vc = []
        def vid(x):
            for g, y in enumerate(Vc):
                d = x - y
                d -= L * np.round(d / L)
                if np.abs(d).max() < 1e-7:
                    return g, np.round((x - y) / L).astype(int)
            Vc.append(x.copy())
            return len(Vc) - 1, np.zeros(3, int)
        faceocc = []
        for (a, b, s, X, nrm) in self.faces:
            faceocc.append([vid(x) for x in X])
        self.nV = len(Vc)
        Vc = np.array(Vc)
        # ---- nodes
        P, Bcols, key2node = [], [], {}
        def node(key, pos, basis):
            if key in key2node:
                return key2node[key]
            key2node[key] = len(P)
            P.append(pos)
            Bcols.append(basis)
            return key2node[key]
        for g in range(self.nV):
            node(('v', g), Vc[g], np.eye(3))
        edges = set()
        tris, tshift, tcell = [], [], []
        for fi, ((a, b, s, X, nrm), occ) in enumerate(zip(self.faces, faceocc)):
            k = len(X)
            if centroid == 'area':
                c0 = X.mean(0)
                ar, cs = 0.0, np.zeros(3)
                for i in range(k):
                    t = 0.5 * np.cross(X[i] - c0, X[(i + 1) % k] - c0) @ nrm
                    ar += t
                    cs += t * (c0 + X[i] + X[(i + 1) % k]) / 3
                c = cs / ar
            else:
                c = X.mean(0)
            fb = nrm.reshape(3, 1)

            def lat(i, A, Bb):
                """node id and shift of lattice point (A,Bb) in fan i."""
                j = (i + 1) % k
                if A + Bb == m:
                    if A == m:
                        return occ[i][0], occ[i][1]
                    if Bb == m:
                        return occ[j][0], occ[j][1]
                    (ga, ta), (gb, tb) = occ[i], occ[j]
                    d = tuple(tb - ta)
                    md = tuple(int(x) for x in -np.array(d))
                    d = tuple(int(x) for x in d)
                    if (ga < gb) or (ga == gb and d > md):
                        ek, frac, tt = (ga, gb, d), Bb, ta
                    else:
                        ek, frac, tt = (gb, ga, md), A, tb
                    edges.add(ek)
                    e = Vc[ek[1]] + np.array(ek[2]) * L - Vc[ek[0]]
                    pos = Vc[ek[0]] + frac / m * e
                    eh = e / np.linalg.norm(e)
                    u = np.cross(eh, [1.0, 0.3, 0.7])
                    u /= np.linalg.norm(u)
                    w = np.cross(eh, u)
                    return node(('e', ek, frac), pos, np.stack([u, w], 1)), tt
                pos = c + A / m * (X[i] - c) + Bb / m * (X[j] - c)
                if A == 0 and Bb == 0:
                    key = ('c', fi)
                elif Bb == 0:
                    key = ('s', fi, i, A)
                elif A == 0:
                    key = ('s', fi, j, Bb)
                else:
                    key = ('i', fi, i, A, Bb)
                return node(key, pos, fb), np.zeros(3, int)

            for i in range(k):
                for A in range(m):
                    for Bb in range(m - A):
                        cand = [((A, Bb), (A + 1, Bb), (A, Bb + 1))]
                        if A + Bb <= m - 2:
                            cand.append(((A + 1, Bb), (A + 1, Bb + 1), (A, Bb + 1)))
                        for tri in cand:
                            ids, sh = zip(*[lat(i, *ab) for ab in tri])
                            tris.append(ids)
                            tshift.append(sh)
                            tcell.append((a, b, *s))
                # sanity: positions of corners
        self.P = np.array(P)
        self.tris = np.array(tris)
        self.tsh = np.array(tshift, float) * L          # (T,3,3)
        tc = np.array(tcell)
        self.ta, self.tb, self.ts = tc[:, 0], tc[:, 1], tc[:, 2:5] * L
        # B : 3*nn x ndof
        rows, cols, vals, off = [], [], [], 0
        self.dofnode = []
        for n_, Bm in enumerate(Bcols):
            for kk in range(Bm.shape[1]):
                for d in range(3):
                    rows.append(3 * n_ + d); cols.append(off); vals.append(Bm[d, kk])
                self.dofnode.append(n_)
                off += 1
        self.ndof = off
        self.nn = len(P)
        self.B = sp.csr_matrix((vals, (rows, cols)), shape=(3 * self.nn, off))
        self.nE = len(edges)
        self.nF = len(self.faces)
        # check corner positions are consistent copies of node positions
        Xc = self.P[self.tris] + self.tsh
        self._checkpos(Xc)

    def _checkpos(self, Xc):
        # each triangle's 3 corners must be close (within one face)
        d = np.linalg.norm(Xc[:, 1] - Xc[:, 0], axis=1).max()
        assert d < 1.5, d

    def X(self, q):
        return self.P + (self.B @ q).reshape(-1, 3)

    def corners(self, q):
        return self.X(q)[self.tris] + self.tsh

    def evaluate(self, q, hess=True):
        """area F, volumes V (N), gradients (ndof), Hessians (sparse ndof x ndof)."""
        Xc = self.corners(q)                                  # (T,3,3)
        x0, x1, x2 = Xc[:, 0], Xc[:, 1], Xc[:, 2]
        n = np.cross(x1 - x0, x2 - x0)
        nn = np.linalg.norm(n, axis=1)
        nh = n / nn[:, None]
        F = 0.5 * nn.sum()
        E = np.stack([x2 - x1, x0 - x2, x1 - x0], 1)           # e_k
        gA = 0.5 * np.cross(nh[:, None, :], E)                # (T,3,3) n^ x e_k
        # volumes
        N, T = self.N, len(Xc)
        Ya = Xc
        Yb = Xc - self.ts[:, None, :]
        def trip(Y):
            v = np.einsum('ti,ti->t', Y[:, 0], np.cross(Y[:, 1], Y[:, 2])) / 6
            g = np.stack([np.cross(Y[:, 1], Y[:, 2]), np.cross(Y[:, 2], Y[:, 0]),
                          np.cross(Y[:, 0], Y[:, 1])], 1) / 6
            return v, g
        va, ga = trip(Ya)
        vb, gb = trip(Yb)
        V = np.bincount(self.ta, va, N) - np.bincount(self.tb, vb, N)
        # assemble gradients in node-coordinate space
        idx = (3 * self.tris[:, :, None] + np.arange(3)).reshape(T, 9)
        nx3 = 3 * self.nn
        gF = np.bincount(idx.ravel(), gA.reshape(T, 9).ravel(), nx3)
        Jx = sp.coo_matrix((np.concatenate([ga.reshape(T, 9).ravel(), -gb.reshape(T, 9).ravel()]),
                            (np.concatenate([np.repeat(self.ta, 9), np.repeat(self.tb, 9)]),
                             np.concatenate([idx.ravel(), idx.ravel()]))), shape=(N, nx3)).tocsr()
        out = dict(F=F, V=V, gF=self.B.T @ gF, J=(Jx @ self.B).tocsr(), Xc=Xc, nn=nn)
        if not hess:
            return out
        # area Hessian blocks
        D = skew(E)                                           # (T,3,3,3): D_k = [e_k]x
        Pp = np.eye(3) - nh[:, :, None] * nh[:, None, :]
        # D_j^T P D_k / |n| with D_j^T = -D_j (skew)
        HA = -np.einsum('tjab,tbc,tkcd->tjkad', D, Pp, D) / nn[:, None, None, None, None]
        Mn = -skew(nh)
        for (j, k) in ((0, 1), (1, 2), (2, 0)):
            HA[:, j, k] += Mn
            HA[:, k, j] += np.transpose(Mn, (0, 2, 1))
        HA *= 0.5
        def triphess(Y):
            H = np.zeros((len(Y), 3, 3, 3, 3))
            S0, S1, S2 = skew(Y[:, 0]), skew(Y[:, 1]), skew(Y[:, 2])
            H[:, 0, 1] = -S2; H[:, 1, 0] = S2
            H[:, 0, 2] = S1; H[:, 2, 0] = -S1
            H[:, 1, 2] = -S0; H[:, 2, 1] = S0
            return H / 6
        HVa = triphess(Ya)
        HVb = triphess(Yb)
        out.update(HA=HA, HVa=HVa, HVb=HVb, idx=idx)
        return out

    def hess_L(self, ev, p):
        """sparse Hessian of L = F - sum p_c V_c in dof space."""
        T = len(ev['Xc'])
        blk = (ev['HA'] - p[self.ta][:, None, None, None, None] * ev['HVa']
               + p[self.tb][:, None, None, None, None] * ev['HVb'])
        blk = blk.transpose(0, 1, 3, 2, 4).reshape(T, 9, 9)
        idx = ev['idx']
        r = np.repeat(idx, 9, axis=1).ravel()
        c = np.tile(idx, (1, 9)).ravel()
        Hx = sp.coo_matrix((blk.ravel(), (r, c)), shape=(3 * self.nn,) * 2).tocsr()
        return (self.B.T @ Hx @ self.B).tocsr()

    def hess_parts(self, ev):
        T = len(ev['Xc'])
        idx = ev['idx']
        r = np.repeat(idx, 9, axis=1).ravel()
        c = np.tile(idx, (1, 9)).ravel()
        def asm(blk):
            blk = blk.transpose(0, 1, 3, 2, 4).reshape(T, 9, 9)
            return (self.B.T @ sp.coo_matrix((blk.ravel(), (r, c)),
                    shape=(3 * self.nn,) * 2).tocsr() @ self.B).tocsr()
        return asm(ev['HA']), asm(ev['HVa']), asm(ev['HVb'])

    def relax(self, q=None, tol=1e-12, maxit=30, verbose=True):
        q = np.zeros(self.ndof) if q is None else q.copy()
        N = self.N
        ev = self.evaluate(q)
        J = ev['J']
        p = np.linalg.lstsq(J.T.toarray(), ev['gF'], rcond=None)[0]
        p -= p[N - 1]                     # gauge: last (redundant) constraint has p = 0
        for it in range(maxit):
            H = self.hess_L(ev, p)
            Jr = J[:N - 1]
            r1 = ev['gF'] - J.T @ p
            r2 = ev['V'][:N - 1] - self.vol0
            res = max(np.abs(r1).max(), np.abs(r2).max())
            if verbose:
                print(f'  it {it} F={ev["F"]:.12f} |gradL|={np.abs(r1).max():.2e} |dV|={np.abs(r2).max():.2e}', flush=True)
            if res < tol:
                break
            K = sp.bmat([[H, Jr.T], [Jr, None]]).tocsc()
            sol = spl.spsolve(K, -np.concatenate([r1, r2]))
            dq, dp = sol[:self.ndof], sol[self.ndof:]
            q = q + dq
            # K solves H dq + Jr^T dp = -gradL with gradL = gF - J^T p, so p_new = p - dp
            p = p - np.concatenate([dp, [0.0]])
            ev = self.evaluate(q)
            J = ev['J']
        return q, p, ev, res

    vol0 = 1.0


def lumped_mass(f, ev):
    area = 0.5 * ev['nn']
    w = np.bincount(f.tris.ravel(), np.repeat(area / 3, 3), f.nn)
    # M_q = B^T diag(w x I3) B ; with orthonormal per-node bases this is diagonal
    Wx = sp.diags(np.repeat(w, 3))
    return (f.B.T @ Wx @ f.B).tocsr(), w


def translation_perm(f, g):
    """node permutation for translation by vector g: perm[n] = node at P[n]+g."""
    from scipy.spatial import cKDTree
    L = f.L
    def wrap(x):
        y = np.mod(x, L)
        return np.where(y >= L, y - L, y)
    tr = cKDTree(wrap(f.P), boxsize=L)
    d, perm = tr.query(wrap(f.P + g))
    assert d.max() < 1e-7, d.max()
    return perm


def fdcheck(m, nc):
    """finite-difference check of gradients and Hessians at a random point."""
    f = Foam(m, nc)
    rng = np.random.default_rng(1)
    q = 0.02 * rng.standard_normal(f.ndof)
    ev = f.evaluate(q)
    HA, HVa, HVb = f.hess_parts(ev)
    p = rng.standard_normal(f.N)
    H = f.hess_L(ev, p)
    d = rng.standard_normal(f.ndof)
    h = 1e-6
    ep, em = f.evaluate(q + h * d, False), f.evaluate(q - h * d, False)
    gfd = (ep['F'] - em['F']) / (2 * h)
    vfd = (ep['V'] - em['V']) / (2 * h)
    print(f'fd grad F: analytic {ev["gF"] @ d:.10e} fd {gfd:.10e}')
    print(f'fd grad V: max diff {np.abs(ev["J"] @ d - vfd).max():.2e} (scale {np.abs(vfd).max():.2e})')
    def gL(e):
        return e['gF'] - e['J'].T @ p
    hfd = (gL(ep) - gL(em)) / (2 * h)
    print(f'fd Hess L: max diff {np.abs(H @ d - hfd).max():.2e} (scale {np.abs(hfd).max():.2e}); '
          f'asym {abs(H - H.T).max():.1e}; sum_c HV_c ~ 0: {abs((HVa - HVb) @ np.ones(f.ndof)).max():.1e}')


def main():
    if sys.argv[1] == 'fd':
        fdcheck(int(sys.argv[2]), tuple(int(x) for x in sys.argv[3:6]))
        return
    m = int(sys.argv[1]); nc = tuple(int(x) for x in sys.argv[2:5])
    cen = 'vmean' if (len(sys.argv) > 5 and sys.argv[5] == 'vmean') else 'area'
    t0 = time.time()
    f = Foam(m, nc, cen)
    print(f'm={m} cells={nc} N={f.N} faces={f.nF} edges={f.nE} verts={f.nV} nodes={f.nn} ndof={f.ndof} centroid={cen}', flush=True)
    ev0 = f.evaluate(np.zeros(f.ndof), hess=False)
    print('  flat volumes:', np.unique(np.round(ev0['V'], 6)), ' sum', ev0['V'].sum(), flush=True)
    q, p, ev, res = f.relax()
    n = f.N
    S = (2 * ev['F'] / n)
    print(f'  equilibrium: S={S:.10f} KKT={res:.2e} max|V-1|={np.abs(ev["V"]-1).max():.2e} '
          f'pressures(unique,shifted)={np.unique(np.round(p - p.min(), 6))}', flush=True)
    # second variation
    J = ev['J'].toarray()
    pls = np.linalg.lstsq(J.T, ev['gF'], rcond=None)[0]
    kkt = np.abs(ev['gF'] - J.T @ pls).max()
    H = f.hess_L(ev, pls).toarray()
    asym = np.abs(H - H.T).max()
    H = 0.5 * (H + H.T)
    Mq, w = lumped_mass(f, ev)
    Mq = Mq.toarray()
    U, sv, Vt = np.linalg.svd(J, full_matrices=True)
    rank = int((sv > 1e-10 * sv[0]).sum())
    Z = Vt[rank:].T
    print(f'  rank J={rank} (N-1={n-1}), sv_min_kept={sv[rank-1]:.3e}, KKT(lstsq)={kkt:.2e}, asym(H)={asym:.1e}', flush=True)
    if f.ndof <= 6000:
        # control: without the volume constraints the same Hessian is indefinite
        eu = np.linalg.eigvalsh(H)
        print(f'  control, unconstrained H: n_neg={int((eu < 0).sum())}, min eig={eu[0]:.6e}', flush=True)
    Hz = Z.T @ H @ Z
    Mz = Z.T @ Mq @ Z
    eH = np.linalg.eigvalsh(Hz)
    print(f'  Z^T H Z: n_neg={int((eH < 0).sum())}, min eig={eH[0]:.6e}, next={eH[1:4]}', flush=True)
    lam, Y = sl.eigh(Hz, Mz, subset_by_index=[0, min(140, Hz.shape[0] - 1)])
    print('  lowest generalized eigenvalues:', np.array2string(lam[:24], precision=7, max_line_width=200), flush=True)
    # character analysis
    Ux = (f.B @ (Z @ Y))                                   # 3nn x k, M-orthonormal
    gens = [g for g, c in zip(np.eye(3) * 2.0, nc) if c > 1]
    axes = [i for i, c in enumerate(nc) if c > 1]
    perms = [translation_perm(f, g) for g in gens]
    def Tg(U, perm):
        Ur = U.reshape(f.nn, 3, -1)
        return Ur[perm].reshape(3 * f.nn, -1)
    W = np.repeat(w, 3)
    # cluster eigenvalues
    clusters, cur = [], [0]
    for i in range(1, len(lam)):
        if lam[i] - lam[cur[-1]] < 1e-6 * max(1, abs(lam[i])):
            cur.append(i)
        else:
            clusters.append(cur); cur = [i]
    clusters.append(cur)
    print('  clusters (value, size, multiplicity per character over translations along axes', axes, '):')
    best = {}
    for cl in clusters[:-1]:
        Uc = Ux[:, cl]
        mult = {}
        for chi in itertools.product((0, 1), repeat=len(perms)):
            acc = Uc.copy()
            # projector prod_i (1 + (-1)^chi_i T_i)/2
            for c_, perm in zip(chi, perms):
                acc = 0.5 * (acc + (-1) ** c_ * Tg(acc, perm))
            tr = np.einsum('ik,i,ik->', Uc, W, acc)
            if tr > 1e-3:
                mult[''.join(map(str, chi))] = round(float(tr), 4)
        for key in mult:
            best.setdefault(key, lam[cl[0]])
        print(f'    {lam[cl[0]]:.7f}..{lam[cl[-1]]:.7f} x{len(cl)}  {mult}')
    print('  lowest value per character:', {k: round(float(v), 7) for k, v in sorted(best.items())})
    print(f'  time {time.time()-t0:.1f}s', flush=True)


if __name__ == '__main__':
    main()
