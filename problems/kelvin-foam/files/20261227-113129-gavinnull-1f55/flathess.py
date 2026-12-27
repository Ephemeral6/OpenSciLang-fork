"""Independent second-order check of flat equal-volume periodic foams.

Formulation (deliberately different from a plane-variable one):
  variables  x = (vertex representatives X[nv,3], lattice L[3,3] rows = basis vectors)
  F(x)       = sum over unique faces of |vector area|            (each film once)
  c(x) = 0   : coplanarity triple products, k-3 per k-gon face
               V_i(x) - 1 = 0 for every cell (implies det L = n)
  volumes    : closed fan triangulation of each cell surface with apex = vertex average of each face
Derivatives: exact, by JAX automatic differentiation in float64.
Input: sites/weights/lattice_ref/G of a power diagram (data only); geometry rebuilt here with scipy.
"""
import json, sys, itertools
import numpy as np
from scipy.spatial import HalfspaceIntersection
from scipy.optimize import linprog
import jax
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp

IMG = np.array(list(itertools.product(range(-2, 3), repeat=3)))


def build(path):
    d = json.load(open(path))
    Lr = np.array(d["lattice_ref"], float); G = np.array(d["G"], float)
    P = np.array(d["frac_sites"], float) @ Lr; w = np.array(d["weights"], float); n = len(P)
    cells = []           # per cell: list of (j, t, ordered vertex points)
    vsets = []           # per cell: list of vertex keys
    for i in range(n):
        hs, lab = [], []
        for j in range(n):
            for t in IMG:
                if j == i and not t.any():
                    continue
                q = P[j] + t @ Lr
                a = 2 * (q - P[i]); b = q @ q - P[i] @ P[i] - w[j] + w[i]
                hs.append(np.r_[a, -b]); lab.append((j, tuple(t)))
        hs = np.array(hs)
        nrm = np.linalg.norm(hs[:, :3], axis=1)
        res = linprog(np.r_[0, 0, 0, -1], A_ub=np.c_[hs[:, :3], nrm], b_ub=-hs[:, 3],
                      bounds=[(None, None)] * 3 + [(0, None)])
        hi = HalfspaceIntersection(hs, res.x[:3])
        V = hi.intersections
        # active planes per vertex
        r = (V @ hs[:, :3].T + hs[:, 3]) / nrm
        act = np.abs(r) < 1e-9 * max(1.0, np.abs(V).max())
        # merge duplicate vertices
        keys = {}
        for vi in range(len(V)):
            k = frozenset(np.nonzero(act[vi])[0])
            keys.setdefault(k, []).append(vi)
        verts = []
        for k, idx in keys.items():
            if len(k) != 3:
                raise RuntimeError(f"cell {i}: non-simple vertex with {len(k)} active planes")
            verts.append((k, V[idx].mean(0)))
        faces = []
        planes = sorted(set().union(*[k for k, _ in verts]))
        for h in planes:
            pts = [x for k, x in verts if h in k]
            pts = np.array(pts)
            c = pts.mean(0); nv = hs[h, :3] / nrm[h]   # outward normal
            u = pts[0] - c; u /= np.linalg.norm(u); v = np.cross(nv, u)
            ang = np.arctan2((pts - c) @ v, (pts - c) @ u)
            faces.append((lab[h], pts[np.argsort(ang)]))
        cells.append(faces)
        vsets.append([frozenset([(i, (0, 0, 0))] + [lab[h] for h in k]) for k, _ in verts])
    return d, Lr, G, P, n, cells


def canon(members):
    """members: set of (cell, t). Return (canonical tuple, shift s) with occurrence = canonical + s."""
    best = None
    for c, s in members:
        s = np.array(s)
        key = tuple(sorted((cc, tuple(np.array(tt) - s)) for cc, tt in members))
        if best is None or key < best[0]:
            best = (key, s)
    return best


def topology(d, Lr, G, P, n, cells):
    Linv = np.linalg.inv(Lr)
    vid, Xacc = {}, []
    cellfaces = []           # per cell: list of (facekey, [(v, s)...]) outward from that cell
    for i, faces in enumerate(cells):
        cf = []
        for (j, t), pts in faces:
            occ = []
            for x in pts:
                # identify the 4 cells meeting at x via power distances
                dist = []
                for jj in range(n):
                    for tt in IMG:
                        q = P[jj] + tt @ Lr
                        dist.append(((x - q) @ (x - q) - d["weights"][jj], jj, tuple(tt)))
                dist.sort()
                m = [(a[1], a[2]) for a in dist[:4]]
                if dist[4][0] - dist[3][0] < 1e-9:
                    raise RuntimeError("degenerate vertex")
                key, s = canon(m)
                if key not in vid:
                    vid[key] = len(vid); Xacc.append([])
                v = vid[key]
                Xacc[v].append(x - s @ Lr)
                occ.append((v, tuple(int(a) for a in s)))
            cf.append(((j, t), occ))
        cellfaces.append(cf)
    X = np.array([np.mean(a, 0) for a in Xacc])
    spread = max(np.abs(np.array(a) - np.mean(a, 0)).max() for a in Xacc)
    # unique faces: key (i, j, t) canonical with (i,j,t) < (j,i,-t)
    ufaces = []
    for i, cf in enumerate(cellfaces):
        for (j, t), occ in cf:
            k1 = (i, j, t); k2 = (j, i, tuple(-np.array(t)))
            if k1 < k2 or (k1 == k2):
                ufaces.append(occ)
            # check partner exists with same vertex set
    # pairing check
    fs = {}
    for i, cf in enumerate(cellfaces):
        for (j, t), occ in cf:
            fs[(i, j, t)] = occ
    for (i, j, t), occ in fs.items():
        t2 = tuple(-np.array(t)); o2 = fs[(j, i, t2)]
        A = sorted((v, tuple(np.array(s) + np.array(t))) for v, s in o2)
        B = sorted(occ)
        if A != B:
            raise RuntimeError("face pairing mismatch")
    # apply stretch G then rescale so each cell has volume 1 (det = n)
    X = X @ G; L = Lr @ G
    sc = (n / abs(np.linalg.det(L))) ** (1 / 3)
    topology.keys = list(vid.keys()); topology.sc = sc
    return X * sc, L * sc, cellfaces, ufaces, spread, len(fs)


class Foam:
    def __init__(self, X, L, cellfaces, ufaces, n):
        self.nv = len(X); self.n = n
        self.x0 = np.r_[X.ravel(), L.ravel()]
        # group faces by size for vectorisation
        def pack(faces):
            groups = {}
            for f in faces:
                groups.setdefault(len(f), []).append(f)
            out = []
            for k, fl in groups.items():
                vi = np.array([[o[0] for o in f] for f in fl]); si = np.array([[o[1] for o in f] for f in fl], float)
                out.append((vi, si))
            return out
        self.uf = pack(ufaces)
        cf_all, owner = [], []
        for i, cf in enumerate(cellfaces):
            for _, occ in cf:
                cf_all.append(occ); owner.append(i)
        self.cf = []
        groups = {}
        for f, o in zip(cf_all, owner):
            groups.setdefault(len(f), ([], []))
            groups[len(f)][0].append(f); groups[len(f)][1].append(o)
        for k, (fl, ol) in groups.items():
            vi = np.array([[o[0] for o in f] for f in fl]); si = np.array([[o[1] for o in f] for f in fl], float)
            self.cf.append((vi, si, np.array(ol)))
        self.nplan = sum(len(vi) * (vi.shape[1] - 3) for vi, _ in self.uf)
        self.F = jax.jit(self._F); self.c = jax.jit(self._c)
        self.gF = jax.jit(jax.grad(self._F)); self.Jc = jax.jit(jax.jacfwd(self._c))
        self.HF = jax.jit(jax.hessian(self._F))
        self.HL = jax.jit(lambda x, lam: jax.hessian(lambda y: self._F(y) - lam @ self._c(y))(x))
        self.HLc = jax.jit(lambda x, lam: jax.hessian(lambda y: lam @ self._c(y))(x))

    def unpack(self, x):
        return x[:3 * self.nv].reshape(-1, 3), x[3 * self.nv:].reshape(3, 3)

    def _F(self, x):
        X, L = self.unpack(x); tot = 0.0
        for vi, si in self.uf:
            p = X[vi] + si @ L
            a = 0.5 * jnp.sum(jnp.cross(p, jnp.roll(p, -1, axis=1)), axis=1)
            tot = tot + jnp.sum(jnp.sqrt(jnp.sum(a * a, axis=1)))
        return tot

    def vols(self, x):
        X, L = self.unpack(x); V = jnp.zeros(self.n)
        for vi, si, ow in self.cf:
            p = X[vi] + si @ L
            c = jnp.mean(p, axis=1, keepdims=True)
            q = jnp.roll(p, -1, axis=1)
            tv = jnp.sum(jnp.einsum('fkj,fkj->fk', jnp.broadcast_to(c, p.shape), jnp.cross(p, q)), axis=1) / 6.0
            V = V.at[ow].add(tv)
        return V

    def _c(self, x):
        X, L = self.unpack(x); cs = []
        for vi, si in self.uf:
            k = vi.shape[1]
            p = X[vi] + si @ L
            b = [0, k // 3, (2 * k) // 3]
            e1 = p[:, b[1]] - p[:, b[0]]; e2 = p[:, b[2]] - p[:, b[0]]
            nn = jnp.cross(e1, e2)
            for j in range(k):
                if j in b:
                    continue
                cs.append(jnp.sum((p[:, j] - p[:, b[0]]) * nn, axis=1))
        cs.append(self.vols(x) - 1.0)
        return jnp.concatenate(cs)

    def rigid(self, x):
        X, L = self.unpack(x); R = []
        for a in range(3):
            T = np.zeros_like(X); T[:, a] = 1; R.append(np.r_[T.ravel(), np.zeros(9)])
        for a in range(3):
            Om = np.zeros((3, 3)); b, c = [(1, 2), (2, 0), (0, 1)][a]; Om[b, c] = 1; Om[c, b] = -1
            R.append(np.r_[(X @ Om).ravel(), (L @ Om).ravel()])
        return np.array(R).T


def lagr(foam, x):
    g = np.asarray(foam.gF(x)); J = np.asarray(foam.Jc(x))
    lam, *_ = np.linalg.lstsq(J.T, g, rcond=None)
    return g, J, lam, np.linalg.norm(g - J.T @ lam) / np.linalg.norm(g)


def project(foam, x, it=30):
    for _ in range(it):
        c = np.asarray(foam.c(x))
        if np.abs(c).max() < 1e-14:
            break
        J = np.asarray(foam.Jc(x))
        x = x - np.linalg.lstsq(J, c, rcond=None)[0]
    return x


def polish(foam, x, it=12):
    """Newton on the KKT system (min-norm steps handle redundancy and rigid null directions)."""
    hist = []
    for _ in range(it):
        g, J, lam, kr = lagr(foam, x)
        c = np.asarray(foam.c(x)); hist.append((kr, np.abs(c).max()))
        if kr < 1e-13 and np.abs(c).max() < 1e-14:
            break
        W = np.asarray(foam.HL(x, lam)); m = J.shape[0]
        K = np.block([[W, J.T], [J, np.zeros((m, m))]])
        rhs = -np.r_[g - J.T @ lam, c]
        dx = np.linalg.lstsq(K, rhs, rcond=1e-13)[0][:len(x)]
        x = project(foam, x + dx)
    return x, hist


def reduced(foam, x, lam, J, drop_curv=False):
    W = np.asarray(foam.HF(x)) if drop_curv else np.asarray(foam.HL(x, lam))
    U, s, Vt = np.linalg.svd(J)
    rank = int((s > 1e-9 * s[0]).sum())
    Z = Vt[rank:].T                                 # tangent space of constraints
    R = foam.rigid(x); R = R - 0 * R
    # remove rigid motions inside the tangent space
    Rz = Z.T @ R; Ur, sr, _ = np.linalg.svd(Rz, full_matrices=True)
    Zr = Z @ Ur[:, 6:]
    H = Zr.T @ W @ Zr
    ev, evec = np.linalg.eigh(0.5 * (H + H.T))
    return ev, Zr @ evec, rank, Z.shape[1], np.abs(J @ R).max(), sr


def curve_test(foam, x, z, ts):
    F0 = float(foam.F(x)); z = z / np.linalg.norm(z); out = []
    for t in ts:
        y = project(foam, x + t * z)
        out.append((t, float(foam.F(y)) - F0))
    return out


def toy():
    # f = x3 on unit sphere, constraint duplicated: c1 = c2 = |x|^2 - 1
    f = lambda y: y[2]
    c = lambda y: jnp.array([y @ y - 1, y @ y - 1])
    res = {}
    for name, x in [("min", np.array([0, 0, -1.0])), ("max", np.array([0, 0, 1.0]))]:
        g = np.asarray(jax.grad(f)(x)); J = np.asarray(jax.jacfwd(c)(x))
        out = []
        for lam in [np.linalg.lstsq(J.T, g, rcond=None)[0], np.array([g[2] / J[0, 2], 0.0])]:
            W = np.asarray(jax.hessian(lambda y: f(y) - lam @ c(y))(x))
            _, s, Vt = np.linalg.svd(J); Z = Vt[1:].T
            out.append(np.round(np.linalg.eigvalsh(Z.T @ W @ Z), 12).tolist())
        res[name] = out
    return res


def main(path, extra=False):
    d, Lr, G, P, n, cells = build(path)
    X, L, cellfaces, ufaces, spread, nfo = topology(d, Lr, G, P, n, cells)
    foam = Foam(X, L, cellfaces, ufaces, n)
    x = foam.x0
    c0 = np.asarray(foam.c(x))
    S0 = 2 * float(foam.F(x)) / n
    g, J, lam, kr0 = lagr(foam, x)
    out = dict(name=d["name"], n=n, nv=foam.nv, nfaces=len(ufaces), nplan=foam.nplan, merge_spread=spread,
               S_json=d["S"], S_rebuilt=S0, maxc_rebuilt=float(np.abs(c0).max()), kkt_rebuilt=kr0)
    xp, hist = polish(foam, x)
    g, J, lam, kr = lagr(foam, xp)
    Sp = 2 * float(foam.F(xp)) / n
    out.update(S_polished=Sp, dS_polish=Sp - S0, kkt_polished=kr, maxc_polished=float(np.abs(np.asarray(foam.c(xp))).max()),
               polish_hist=[(float(a), float(b)) for a, b in hist])
    ev, vecs, rank, ntan, rig, sr = reduced(foam, xp, lam, J)
    out.update(nvar=len(xp), ncons=J.shape[0], rank=rank, ntangent=ntan, nreduced=len(ev),
               rigid_in_tangent=float(rig), rigid_sv_min=float(sr.min()),
               ev_min=float(ev[0]), ev_2=float(ev[1]), ev_max=float(ev[-1]), n_neg=int((ev < 0).sum()))
    # multiplier sensitivity: add a null-space component of J^T to lambda
    Uj, sj, Vtj = np.linalg.svd(J.T, full_matrices=True)
    nullT = Uj[:, rank:].T if False else None
    Ul, sl, Vl = np.linalg.svd(J.T)
    ln = Vl[rank:] if rank < J.shape[0] else np.zeros((0, J.shape[0]))
    if len(ln):
        lam2 = lam + 0.3 * ln.sum(0)
        ev2 = reduced(foam, xp, lam2, J)[0]
        out["lambda_alt_ev_min_change"] = float(np.abs(ev2 - ev).max()); out["n_redundant"] = len(ln)
    else:
        out["lambda_alt_ev_min_change"] = None; out["n_redundant"] = 0
    # drop curvature of constraints (negative control ii)
    evd = reduced(foam, xp, lam, J, drop_curv=True)[0]
    out.update(nocurv_ev_min=float(evd[0]), nocurv_n_neg=int((evd < 0).sum()))
    # feasible-curve test along softest direction (scaled to V=1 units)
    z = vecs[:, 0]; mu = ev[0]
    ct = curve_test(foam, xp, z, [1e-2, 3e-3, 1e-3])
    out["curve_soft_ratio"] = [(t, dF / (0.5 * mu * t * t)) for t, dF in ct]
    rng = np.random.default_rng(1)
    zr = vecs @ rng.standard_normal(vecs.shape[1]); zr /= np.linalg.norm(zr)
    mur = zr @ (vecs @ np.diag(ev) @ vecs.T) @ zr
    ct = curve_test(foam, xp, zr, [1e-2, 1e-3])
    out["curve_rand_ratio"] = [(t, dF / (0.5 * mur * t * t)) for t, dF in ct]
    if extra:
        # perturbed restart: random perturbation 1e-2, project, re-polish (Newton) and gradient-projection descent
        xs = project(foam, xp + 1e-2 * rng.standard_normal(len(xp)))
        out["S_perturbed"] = 2 * float(foam.F(xs)) / n
        xq, h = polish(foam, xs, it=30)
        out["S_repolished"] = 2 * float(foam.F(xq)) / n; out["kkt_repolished"] = float(lagr(foam, xq)[3])
    return out


if __name__ == "__main__":
    if sys.argv[1] == "toy":
        print(json.dumps(toy())); sys.exit()
    extra = "--extra" in sys.argv
    for p in [a for a in sys.argv[1:] if not a.startswith("--")]:
        try:
            print(json.dumps(main(p, extra)), flush=True)
        except Exception as e:
            print(json.dumps(dict(file=p, error=repr(e))), flush=True)
