"""Complex Bloch sectors of the triangulated curved Weaire-Phelan foam.

Uses the mesh, parametrisation and equilibrium solver of wpmesh.py
(attachment of record kelvin-double-bloch).  For a phase vector
theta = 2*pi*k (one phase per translation of the 2-cube), a displacement of
the infinite foam with u(x + 2 s) = exp(i theta.s) u(x) is described by one
complex amplitude per degree of freedom of the 8-cell mesh.  The constrained
second variation is the Hermitian problem

    H_k u + J_k^* mu = lam M u,   J_k u = 0,

H_k = sum_T conj(phi_T) Hl_T phi_T (Hl_T = local 9x9 Hessian of
A - sum p_c V_c, phi_T = corner phases), J_k = Bloch amplitudes of the 8 cell
volumes (7 rows at theta = 0, total volume fixed by the torus).
It is solved in the real embedding u = a + i b,
[[Hr, -Hi], [Hi, Hr]], [[Jr, -Ji], [Ji, Jr]], diag(M, M): every eigenvalue
appears twice.  The lowest value is found by ARPACK shift-invert and
certified (floating point) by Sylvester inertia of the bordered matrix at
sigma = 0 and sigma = (1 - 1e-5) lam1: n_below = n_neg(K_sigma) - rank J.

python blochk.py WPDIR m [--chain 4,12] [--den 1-8 | --path N | --pts file]
                 [--chunk i/n] [--out f.jsonl]
"""
import sys, time, json, itertools
from fractions import Fraction
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

sys.path.insert(0, sys.argv[1])
from wpmesh import Mesh, relax, S_of, skew          # noqa: E402


def local_hessians(mesh, q, p):
    """Per-triangle 9x9 Hessians of A - sum p_c V_c and volume gradients
    (copied from wpmesh.Mesh.derivs, without the real +-1 signs)."""
    C = mesh.corners(mesh.X(q))
    Cj = C - (mesh.tt * mesh.box)[:, None, :]
    T = len(C)
    E = np.roll(C, -2, axis=1) - np.roll(C, -1, axis=1)
    N = np.cross(C[:, 1] - C[:, 0], C[:, 2] - C[:, 0])
    nN = np.linalg.norm(N, axis=1)
    nh = N / nN[:, None]

    def gdet(c):
        return np.stack([np.cross(c[:, 1], c[:, 2]), np.cross(c[:, 2], c[:, 0]),
                         np.cross(c[:, 0], c[:, 1])], axis=1).reshape(T, 9) / 6
    gVi, gVj = gdet(C), gdet(Cj)
    Ex = skew(E)
    Pn = np.eye(3)[None] - nh[:, :, None] * nh[:, None, :]
    nx = skew(nh)
    Hl = np.zeros((T, 3, 3, 3, 3))
    for i in range(3):
        for j in range(3):
            blk = np.einsum('tba,tbc,tcd->tad', Ex[:, i], Pn, Ex[:, j]) / nN[:, None, None]
            if j == (i + 2) % 3:
                blk = blk + nx
            elif j == (i + 1) % 3:
                blk = blk - nx
            Hl[:, i, :, j, :] = 0.5 * blk
    pi = p[mesh.tci][:, None, None]; pj = p[mesh.tcj][:, None, None]
    for c, coef in ((C, -pi), (Cj, pj)):
        Px = skew(c)
        for i in range(3):
            Hl[:, i, :, (i + 1) % 3, :] += coef * (-Px[:, (i + 2) % 3]) / 6
            Hl[:, i, :, (i + 2) % 3, :] += coef * Px[:, (i + 1) % 3] / 6
    return Hl.reshape(T, 9, 9), gVi, gVj


class Bloch:
    def __init__(self, mesh, q, p):
        self.mesh = mesh
        self.Hl, self.gVi, self.gVj = local_hessians(mesh, q, p)
        T = len(self.Hl)
        self.idx9 = (3 * mesh.tg[:, :, None] + np.arange(3)[None, None, :]).reshape(T, 9)
        self.M = mesh.mass(q)

    def mats(self, theta):
        """complex H_k (sparse, ndof^2), J_k (dense), for phase vector theta."""
        ms = self.mesh
        theta = np.asarray(theta, float)
        ph = np.exp(1j * (ms.ts @ theta))                 # T x 3 corner phases
        ph9 = np.repeat(ph, 3, axis=1)
        pt = np.exp(-1j * (ms.tt @ theta))                # copy j+t -> canonical j
        nX = 3 * ms.nv
        Hc = np.conj(ph9)[:, :, None] * self.Hl * ph9[:, None, :]
        r = np.repeat(self.idx9, 9, axis=1).ravel()
        c = np.tile(self.idx9, (1, 9)).ravel()
        HX = sp.csr_matrix((Hc.ravel(), (r, c)), shape=(nX, nX))
        H = (ms.B.T @ HX @ ms.B).tocsc()
        rr = np.concatenate([np.repeat(ms.tci, 9), np.repeat(ms.tcj, 9)])
        cc = np.concatenate([self.idx9.ravel(), self.idx9.ravel()])
        vv = np.concatenate([(self.gVi * ph9).ravel(), -(self.gVj * ph9 * pt[:, None]).ravel()])
        J = (sp.csr_matrix((vv, (rr, cc)), shape=(ms.ncell, nX)) @ ms.B).toarray()
        if np.allclose(np.mod(theta + np.pi, 2 * np.pi) - np.pi, 0):
            J = J[:-1]
        return H, J

    @staticmethod
    def embed(H, J, M):
        Hr, Hi = H.real, H.imag
        R = sp.bmat([[Hr, -Hi], [Hi, Hr]]).tocsc()
        JR = np.block([[J.real, -J.imag], [J.imag, J.real]])
        return R, JR, np.concatenate([M, M])


def lowest(H, J, M, k=8, sigma=-5.0):
    n, r = H.shape[0], J.shape[0]
    K = sp.bmat([[H, sp.csr_matrix(J.conj().T)], [sp.csr_matrix(J), None]]).tocsc()
    Bm = sp.diags(np.concatenate([M, np.zeros(r)])).tocsc()
    lu = spla.splu((K - sigma * Bm).tocsc())
    op = spla.LinearOperator(K.shape, matvec=lu.solve)
    w, X = spla.eigsh(K, k=k, M=Bm, sigma=sigma, which='LM', OPinv=op, tol=1e-12)
    o = np.argsort(w)
    U = X[:n, o]
    return w[o].real, max(np.linalg.norm(J @ U[:, i]) for i in range(k))


def n_below(H, J, M, sigma, rankJ):
    r = J.shape[0]
    K = sp.bmat([[H - sigma * sp.diags(M), sp.csr_matrix(J.T)], [sp.csr_matrix(J), None]]).tocsc()
    lu = spla.splu(K, permc_spec='MMD_AT_PLUS_A', diag_pivot_thresh=0.0,
                   options=dict(SymmetricMode=True))
    assert (lu.perm_r == lu.perm_c).all(), 'non-symmetric pivoting'
    d = lu.U.diagonal()
    return int((d < 0).sum()) - rankJ, float(np.abs(d).min())


def ibz_rational(dens):
    """k = (a,b,c)/N (units of the reciprocal vector 2*pi/2), 0<=c<=b<=a<=1/2,
    for every N in dens, deduplicated: the cubic irreducible wedge."""
    pts = set()
    for N in dens:
        for a in range(N // 2 + 1):
            for b in range(a + 1):
                for c in range(b + 1):
                    pts.add((Fraction(a, N), Fraction(b, N), Fraction(c, N)))
    return sorted(pts, key=lambda t: (max(x.denominator for x in t), t))


def hs_path(N):
    """Gamma-X-M-Gamma-R-X | M-R, N steps per unit of (k/ (1/2))."""
    G, X, Mp, R = (0, 0, 0), (Fraction(1, 2), 0, 0), (Fraction(1, 2), Fraction(1, 2), 0), (Fraction(1, 2),) * 3
    segs = [(G, X), (X, Mp), (Mp, G), (G, R), (R, X), (Mp, R)]
    out = []
    for A, Bp in segs:
        for s in range(N + 1):
            t = Fraction(s, N)
            out.append(tuple(Fraction(a) + t * (Fraction(b) - Fraction(a)) for a, b in zip(A, Bp)))
    return out


if __name__ == '__main__':
    m = int(sys.argv[2])
    chain = [int(c) for c in sys.argv[sys.argv.index('--chain') + 1].split(',')] if '--chain' in sys.argv else []
    if '--den' in sys.argv:
        lo, hi = map(int, sys.argv[sys.argv.index('--den') + 1].split('-'))
        kpts = ibz_rational(range(lo, hi + 1))
    elif '--path' in sys.argv:
        kpts = hs_path(int(sys.argv[sys.argv.index('--path') + 1]))
    else:
        kpts = [tuple(Fraction(x) for x in ln.split()) for ln in open(sys.argv[sys.argv.index('--pts') + 1]) if ln.strip()]
    if '--chunk' in sys.argv:                              # i/n: every n-th point from i
        ci, cn = map(int, sys.argv[sys.argv.index('--chunk') + 1].split('/'))
        kpts = kpts[ci::cn]
    outf = sys.argv[sys.argv.index('--out') + 1] if '--out' in sys.argv else None
    t0 = time.time()
    prev = None
    for c in chain:
        cm = Mesh(c, coarse=prev)
        cq, cp, cres = relax(cm, verbose=False)
        prev = (cm, cq)
    mesh = Mesh(m, coarse=prev)
    q, p, res = relax(mesh, verbose=False)
    A, V = mesh.area_vol(q)
    head = dict(m=m, chain=chain, dofs=mesh.ndof, S=S_of(A, mesh), kkt=res, vol_dev=float(np.abs(V - 1).max()))
    print(json.dumps(head), flush=True)
    bl = Bloch(mesh, q, p)
    fo = open(outf, 'w') if outf else None
    for kp in kpts:
        t1 = time.time()
        theta = 2 * np.pi * np.array([float(x) for x in kp])
        H, J = bl.mats(theta)
        herm = abs(H - H.conj().T).max()
        R, JR, MM = Bloch.embed(H, J, bl.M)
        sv = np.linalg.svd(JR, compute_uv=False)
        rk = int((sv > 1e-10 * sv[0]).sum())
        w, jres = lowest(H, J, bl.M, k=6)                    # complex Hermitian
        lam = w[:4]
        wR, _ = lowest(R, JR, MM, k=2)                     # embedded: lowest value twice
        pair = float(abs(wR[0] - w[0]) / max(abs(w[0]), 1e-300))
        n0, p0 = n_below(R, JR, MM, 0.0, rk)
        n1, p1 = n_below(R, JR, MM, (1 - 1e-5) * w[0], rk)
        n2, p2 = n_below(R, JR, MM, (1 + 1e-5) * w[0], rk)
        rec = dict(m=m, chain=chain, k=[str(x) for x in kp], lam=[float(x) for x in lam],
                   n_below_0=n0 // 2, n_below_lo=n1 // 2, n_below_hi=n2 // 2,
                   odd_count=(n0 % 2) + (n1 % 2) + (n2 % 2), rankJ=rk // 2,
                   min_pivot=min(p0, p1, p2), herm_err=float(herm), pair_split=pair,
                   Ju=float(jres), sec=round(time.time() - t1, 2))
        print(json.dumps(rec), flush=True)
        if fo:
            fo.write(json.dumps(rec) + '\n'); fo.flush()
    print(json.dumps(dict(total_sec=round(time.time() - t0, 1))), flush=True)
