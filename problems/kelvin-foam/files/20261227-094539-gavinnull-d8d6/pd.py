# Independent re-implementation: flat equal-volume periodic foams as affine images of
# periodic power diagrams.  y-frame: Euclidean power diagram of sites (s_i+t)L with weights w;
# physical frame x = y G.  Combinatorics from the regular triangulation (4D lower hull).
import json, sys, itertools, time
import numpy as onp
import autograd.numpy as np
from autograd import grad, jacobian
from scipy.spatial import ConvexHull
from scipy.optimize import minimize

T27 = onp.array(list(itertools.product([-1, 0, 1], repeat=3)))
T125 = onp.array(list(itertools.product([-2, -1, 0, 1, 2], repeat=3)))


def lowtri(H):
    q, r = onp.linalg.qr(onp.asarray(H, float).T)
    T = r.T
    sg = onp.sign(onp.diag(T))
    T = T * sg[None, :]          # make diagonal positive (column sign flip = reflection of frame)
    return T / T[0, 0]


def combinatorics(s, L, w):
    n = len(s)
    pts = ((s[None, :, :] + T27[:, None, :]) @ L).reshape(-1, 3)   # index = t*n + i
    lab_i = onp.tile(onp.arange(n), len(T27))
    lab_t = onp.repeat(T27, n, axis=0)
    z = (pts ** 2).sum(1) - onp.tile(w, len(T27))
    hull = ConvexHull(onp.c_[pts, z])
    verts = {}
    for simp, eq in zip(hull.simplices, hull.equations):
        if eq[3] >= -1e-12:
            continue
        ts = lab_t[simp]
        if not (onp.abs(ts).sum(1) == 0).any():
            continue
        best = None
        for a in range(4):
            key = tuple(sorted((int(lab_i[k]), tuple(int(x) for x in lab_t[k] - ts[a])) for k in simp))
            if best is None or key < best:
                best = key
        verts[best] = 1
    return sorted(verts.keys())


class Foam:
    def __init__(self, s, L, w, vkeys):
        self.n = n = len(s)
        self.vkeys = vkeys
        nv = len(vkeys)
        self.VI = onp.array([[k[0] for k in v] for v in vkeys])
        self.VT = onp.array([[k[1] for k in v] for v in vkeys], float)
        # positions at construction point
        Vp = onp.array(self.vpos(s, L, w))
        faces = {}   # (i, j, t) -> list of (vid, shift)
        for vid, v in enumerate(vkeys):
            for a in range(4):
                ia, ta = v[a][0], onp.array(v[a][1])
                for b in range(4):
                    if b == a:
                        continue
                    jb, tb = v[b][0], onp.array(v[b][1])
                    key = (ia, jb, tuple(int(x) for x in tb - ta))
                    faces.setdefault(key, []).append((vid, tuple(int(x) for x in -ta)))
        tri0, tri1, tri2, sh0, sh1, sh2, tcell, tface = [], [], [], [], [], [], [], []
        self.fkeys = sorted(faces.keys())
        self.fpoly = []
        for fid, key in enumerate(self.fkeys):
            i, j, t = key
            lst = faces[key]
            pos = onp.array([Vp[v] + onp.array(sh) @ L for v, sh in lst])
            nrm = (s[j] + onp.array(t)) @ L - s[i] @ L
            nrm /= onp.linalg.norm(nrm)
            c = pos.mean(0)
            e1 = pos[0] - c; e1 -= nrm * (e1 @ nrm); e1 /= onp.linalg.norm(e1)
            e2 = onp.cross(nrm, e1)
            ang = onp.arctan2((pos - c) @ e2, (pos - c) @ e1)
            order = onp.argsort(ang)
            lst = [lst[k] for k in order]
            self.fpoly.append(lst)
            for k in range(1, len(lst) - 1):
                tri0.append(lst[0][0]); sh0.append(lst[0][1])
                tri1.append(lst[k][0]); sh1.append(lst[k][1])
                tri2.append(lst[k + 1][0]); sh2.append(lst[k + 1][1])
                tcell.append(i); tface.append(fid)
        self.tri = [onp.array(tri0), onp.array(tri1), onp.array(tri2)]
        self.sh = [onp.array(sh0, float), onp.array(sh1, float), onp.array(sh2, float)]
        nt = len(tri0)
        self.Mcell = onp.zeros((n, nt)); self.Mcell[onp.array(tcell), onp.arange(nt)] = 1
        self.Mface = onp.zeros((len(self.fkeys), nt)); self.Mface[onp.array(tface), onp.arange(nt)] = 1
        self.tcell = onp.array(tcell)
        self.nfaces = onp.bincount([k[0] for k in self.fkeys], minlength=n)
        self.nbrs = [sorted((k[1], k[2]) for k in self.fkeys if k[0] == i) for i in range(n)]
        # tetra orientation signs
        self.orient0 = onp.sign(self.tetvol(s, L))

    def tetpts(self, s, L):
        return np.einsum('vkc,cd->vkd', s[self.VI] + self.VT, L)

    def tetvol(self, s, L):
        P = self.tetpts(s, L)
        d = P[:, 1:] - P[:, :1]
        return det3(d[:, 0], d[:, 1], d[:, 2])

    def vpos(self, s, L, w):
        P = self.tetpts(s, L)
        W = w[self.VI]
        sq = np.sum(P ** 2, axis=2) - W
        A = 2 * (P[:, 1:] - P[:, :1])
        b = sq[:, 1:] - sq[:, :1]
        D = det3(A[:, 0], A[:, 1], A[:, 2])
        # Cramer: solve A v = b (rows of A are equations)
        cols = [A[:, :, 0], A[:, :, 1], A[:, :, 2]]
        out = []
        for c in range(3):
            cc = [b if k == c else cols[k] for k in range(3)]
            M0 = np.stack([cc[0][:, 0], cc[1][:, 0], cc[2][:, 0]], 1)
            M1 = np.stack([cc[0][:, 1], cc[1][:, 1], cc[2][:, 1]], 1)
            M2 = np.stack([cc[0][:, 2], cc[1][:, 2], cc[2][:, 2]], 1)
            out.append(det3(M0, M1, M2) / D)
        return np.stack(out, 1)

    def evaluate(self, s, L, w, G):
        V = self.vpos(s, L, w)
        Y = [V[self.tri[k]] + np.dot(self.sh[k], L) for k in range(3)]
        c = np.dot(s, L)[self.tcell]
        vol_t = det3(Y[0] - c, Y[1] - c, Y[2] - c) / 6.0
        vols = np.dot(self.Mcell, vol_t)
        X = [np.dot(y, G) for y in Y]
        cr = np.cross(X[1] - X[0], X[2] - X[0]) * 0.5
        fv = np.dot(self.Mface, cr)
        fa = np.sqrt(np.sum(fv ** 2, axis=1))
        A = np.sum(fa) / self.n
        Vcell = det33(L) * det33(G) / self.n
        return A / Vcell ** (2.0 / 3.0), vols

    def valid(self, s, L, w, tol=1e-9, images=T27):
        V = onp.array(self.vpos(s, L, w))
        P = self.tetpts(s, L)
        own = ((V[:, None, :] - P) ** 2).sum(2) - w[self.VI]
        allp = ((s[None] + images[:, None, :]) @ L).reshape(-1, 3)
        allw = onp.tile(w, len(images))
        pw = ((V[:, None, :] - allp[None]) ** 2).sum(2) - allw[None]
        scale = onp.abs(own).max() + 1
        ok1 = (own.max(1) - own.min(1)).max() < 1e-7 * scale
        viol = (own.mean(1) - pw.min(1)).max() / scale
        ok2 = viol < tol
        ok3 = (onp.sign(onp.array(self.tetvol(s, L))) == self.orient0).all()
        return ok1 and ok2 and ok3, viol


def det3(a, b, c):
    return (a[..., 0] * (b[..., 1] * c[..., 2] - b[..., 2] * c[..., 1])
            - a[..., 1] * (b[..., 0] * c[..., 2] - b[..., 2] * c[..., 0])
            + a[..., 2] * (b[..., 0] * c[..., 1] - b[..., 1] * c[..., 0]))


def det33(M):
    return det3(M[0], M[1], M[2])


def Lmat(p):   # 5 params -> lower-tri with M00 = 1
    return np.array([[1.0, 0.0, 0.0], [p[0], p[1], 0.0], [p[2], p[3], p[4]]])


def Lmat_ag(p):
    z = p[0] * 0.0
    return np.stack([np.stack([z + 1.0, z, z]), np.stack([p[0], p[1], z]), np.stack([p[2], p[3], p[4]])])


class Problem:
    def __init__(self, s0, L0, stretch=True):
        self.n = len(s0)
        self.s0 = onp.array(s0, float)
        self.stretch = stretch
        L0 = lowtri(L0)
        self.lp0 = onp.array([L0[1, 0], L0[1, 1], L0[2, 0], L0[2, 1], L0[2, 2]])
        self.gp0 = onp.array([0.0, 1.0, 0.0, 0.0, 1.0])
        self.w = onp.zeros(self.n)
        self.foam = None

    def unpack(self, th):
        n = self.n
        s = np.concatenate([self.s0[:1], np.reshape(th[:3 * (n - 1)], (n - 1, 3))], 0)
        lp = th[3 * (n - 1):3 * (n - 1) + 5]
        gp = th[3 * (n - 1) + 5:] if self.stretch else self.gp0
        return s, Lmat_ag(lp), Lmat_ag(gp)

    def theta0(self):
        th = list(self.s0[1:].ravel()) + list(self.lp0)
        if self.stretch:
            th += list(self.gp0)
        return onp.array(th)

    def build(self, th, w):
        s, L, G = [onp.array(x) for x in self.unpack(th)]
        vk = combinatorics(s, L, w)
        self.foam = Foam(s, L, w, vk)
        return self.foam

    def solve_w(self, th, w0, maxit=50):
        if self.n == 1:
            return onp.zeros(1)
        s, L, G = self.unpack(th)
        f = self.foam
        tgt = det33(onp.array(L)) / self.n
        volfun = lambda wr: f.evaluate(s, L, np.concatenate([np.zeros(1), wr]), G)[1][1:]
        J = jacobian(volfun)
        wr = onp.array(w0[1:])
        r = onp.array(volfun(wr)) - tgt
        for it in range(maxit):
            if onp.abs(r).max() < 1e-14 * max(1.0, tgt):
                break
            Jm = onp.array(J(wr))
            dw = onp.linalg.solve(Jm, -r)
            lam = 1.0
            while lam > 1e-6:
                wn = wr + lam * dw
                wf = onp.r_[0.0, wn]
                ok, _ = f.valid(onp.array(s), onp.array(L), wf)
                if ok:
                    rn = onp.array(volfun(wn)) - tgt
                    if onp.abs(rn).max() < onp.abs(r).max() or onp.abs(rn).max() < 1e-13:
                        break
                lam *= 0.5
            else:
                return None
            wr, r = wn, rn
        if onp.abs(r).max() > 1e-11 * max(1.0, tgt):
            return None
        return onp.r_[0.0, wr]

    def fg(self, th):
        w = self.solve_w(th, self.w)
        if w is None:
            return 1e3, onp.zeros_like(th)
        self.w = w
        f = self.foam
        n = self.n
        def Sfun(th_, wr):
            s, L, G = self.unpack(th_)
            return f.evaluate(s, L, np.concatenate([np.zeros(1), wr]), G)[0]
        def Vfun(th_, wr):
            s, L, G = self.unpack(th_)
            vols = f.evaluate(s, L, np.concatenate([np.zeros(1), wr]), G)[1]
            return vols[1:] - det33(L) / n
        wr = w[1:]
        S = float(Sfun(th, wr))
        dS_dth = grad(Sfun, 0)(th, wr)
        if n == 1:
            return S, dS_dth
        dS_dw = grad(Sfun, 1)(th, wr)
        Jw = jacobian(Vfun, 1)(th, wr)
        mu = onp.linalg.solve(Jw.T, dS_dw)
        g = dS_dth - grad(lambda t_: np.dot(mu, Vfun(t_, wr)))(th)
        return S, g


def load(path, name):
    if name == 'kelvin':
        return onp.zeros((1, 3)), onp.array([[-1.0, 1, 1], [1, -1, 1], [1, 1, -1]]), [14], None
    for e in json.load(open(path)):
        if e['name'] == name:
            return onp.array(e['F']), onp.array(e['H']), e['Z'], e['S']
    raise KeyError(name)


def run(path, name, stretch=True, jitter=None, maxiter=4000, out=None):
    s0, H, Z, Snb = load(path, name)
    s0 = s0.copy()
    if jitter is not None:
        rng = onp.random.default_rng(jitter)
        s0 = s0 + rng.normal(0, 0.01, s0.shape)
    pr = Problem(s0, H, stretch)
    th = pr.theta0()
    f = pr.build(th, pr.w)
    log = []
    log.append('init faces %s target Z %s match %s' % (list(f.nfaces), list(Z), list(f.nfaces) == list(Z)))
    nbr0 = f.nbrs
    t0 = time.time()
    best = None
    for rnd in range(30):
        res = minimize(pr.fg, th, jac=True, method='BFGS', options={'gtol': 1e-10, 'maxiter': maxiter})
        th = res.x
        S, g = pr.fg(th)
        # rebuild combinatorics from scratch and compare
        s, L, G = [onp.array(x) for x in pr.unpack(th)]
        vk = combinatorics(s, L, pr.w)
        same = (vk == pr.foam.vkeys)
        log.append('round %d S=%.13f |g|=%.2e nit=%d msg=%s comb_same=%s' % (rnd, S, onp.abs(g).max(), res.nit, res.message, same))
        if same and (best is not None and abs(best - S) < 1e-13):
            break
        best = S
        if not same:
            f = pr.build(th, pr.w)
            log.append('  rebuilt: faces %s' % list(f.nfaces))
    f = pr.foam
    s, L, G = [onp.array(x) for x in pr.unpack(th)]
    w = pr.w
    S, vols = f.evaluate(s, L, w, G)
    ok, viol = f.valid(s, L, w, tol=1e-9, images=T125)
    # independent geometric check with ConvexHull of each cell's vertices in x frame
    Vp = onp.array(f.vpos(s, L, w))
    areas, hv = [], []
    for i in range(pr.n):
        pts = []
        # collect vertex positions of cell i from triangles
        sel = f.tcell == i
        for k in range(3):
            pts.append(Vp[f.tri[k][sel]] + f.sh[k][sel] @ L)
        P = onp.unique(onp.round(onp.concatenate(pts) @ G, 12), axis=0)
        h = ConvexHull(P)
        areas.append(h.area); hv.append(h.volume)
    areas, hv = onp.array(areas), onp.array(hv)
    Vx = abs(onp.linalg.det(L @ G))
    S_hull = areas.mean() / (Vx / pr.n) ** (2 / 3)
    nb_same = (f.nbrs == nbr0)
    cat_match = None
    if Snb is not None:
        mine = [sorted((j, tuple(t)) for j, t in f.nbrs[i]) for i in range(pr.n)]
        cat = [sorted((int(j), tuple(int(x) for x in t)) for j, t in Snb[i]) for i in range(pr.n)]
        cat_match = (mine == cat)
    rec = dict(name=name, stretch=stretch, jitter=jitter, n=pr.n, S=float(S), S_hull=float(S_hull),
               vol_rel_spread=float((hv.max() - hv.min()) / hv.mean()),
               vol_sum_rel_err=float(abs(hv.sum() - Vx) / Vx),
               nfaces=[int(x) for x in f.nfaces], Z=list(Z), faces_match=[int(x) for x in f.nfaces] == list(Z),
               nbrs_unchanged=nb_same, nbrs_match_catalog=cat_match, valid125=bool(ok), power_viol=float(viol),
               nvert=len(f.vkeys), time=time.time() - t0, log=log,
               s=s.tolist(), L=L.tolist(), G=G.tolist(), w=w.tolist())
    if out:
        json.dump(rec, open(out, 'w'), indent=1)
    return rec


if __name__ == '__main__':
    path, name = sys.argv[1], sys.argv[2]
    stretch = 'nostretch' not in sys.argv
    jit = None
    for a in sys.argv[3:]:
        if a.startswith('jitter='):
            jit = int(a.split('=')[1])
    tag = name.replace(':', '_') + ('' if stretch else '-nostretch') + ('' if jit is None else '-j%d' % jit)
    r = run(path, name, stretch, jit, out='out/%s.json' % tag)
    print('\n'.join(r['log']))
    print('%s S=%.13f S_hull=%.13f volspread=%.1e volsum=%.1e faces_match=%s nbrs_unchanged=%s cat=%s valid125=%s viol=%.1e t=%.0fs'
          % (tag, r['S'], r['S_hull'], r['vol_rel_spread'], r['vol_sum_rel_err'], r['faces_match'], r['nbrs_unchanged'],
             r['nbrs_match_catalog'], r['valid125'], r['power_viol'], r['time']))
