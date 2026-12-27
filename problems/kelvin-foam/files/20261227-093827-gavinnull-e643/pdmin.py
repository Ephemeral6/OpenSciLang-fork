"""Minimise S over periodic equal-volume power diagrams (no symmetry imposed), same face
counts per cell as the flat optimum. Start: the un-stretched power diagram found by liftq
(exact image of the flat optimum) and random perturbations of it.
Variables: fractional sites of cells 1..n-1 (cell 0 fixed) + lattice lower-triangular
(L00 = 1 fixed) -> 3(n-1)+5. Weights solved by Newton for equal volumes."""
import sys, os, json, time
import numpy as np
from multiprocessing import Pool
from scipy.spatial import HalfspaceIntersection, ConvexHull
from scipy.optimize import linprog, minimize
from scipy.linalg import sqrtm
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from liftq import main, euclid_test

SH = np.array([[a, b, c] for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1)])


def cells(L, P, w):
    n = len(P)
    vols, areas, faces, jac = np.zeros(n), np.zeros(n), np.zeros(n, int), np.zeros((n, n))
    for i in range(n):
        H, meta = [], []
        for j in range(n):
            for s in SH:
                if j == i and not s.any():
                    continue
                q = P[j] + s @ L
                H.append(np.r_[2 * (q - P[i]), -(q @ q - P[i] @ P[i] - w[j] + w[i])])
                meta.append((j, np.linalg.norm(q - P[i])))
        H = np.array(H)
        A = H[:, :3]; nn = np.linalg.norm(A, axis=1)
        r = linprog(np.r_[0, 0, 0, -1], A_ub=np.column_stack([A, nn]), b_ub=-H[:, 3],
                    bounds=[(None, None)] * 3 + [(0, None)], method='highs')
        if r.status != 0 or r.x[3] <= 1e-9:
            return None
        hs = HalfspaceIntersection(H, r.x[:3])
        V = hs.intersections
        hull = ConvexHull(V)
        vols[i], areas[i] = hull.volume, hull.area
        dist = (V @ A.T + H[:, 3]) / nn          # signed distance of vertices to each plane
        nf = 0
        for k in range(len(H)):
            on = np.abs(dist[:, k]) < 1e-9 * (1 + np.abs(V).max())
            if on.sum() < 3:
                continue
            Pk = V[on]
            u = A[k] / nn[k]
            e1 = np.cross(u, [1, 0, 0] if abs(u[0]) < 0.9 else [0, 1, 0]); e1 /= np.linalg.norm(e1)
            e2 = np.cross(u, e1)
            pts2 = np.column_stack([Pk @ e1, Pk @ e2])
            try:
                ar = ConvexHull(pts2).volume
            except Exception:
                continue
            if ar < 1e-12:
                continue
            nf += 1
            j, d = meta[k]
            if j != i:
                jac[i, j] -= ar / (2 * d)
                jac[i, i] += ar / (2 * d)
        faces[i] = nf
    return vols, areas, faces, jac


def equalise(L, P, w0, it=30):
    w = w0.copy()
    for _ in range(it):
        out = cells(L, P, w)
        if out is None:
            return None
        vols, areas, faces, jac = out
        target = abs(np.linalg.det(L)) / len(P)
        err = vols - target
        if np.abs(err).max() / target < 1e-13:
            return w, out
        # jac is singular along w + const; fix w_0
        dw = np.zeros_like(w)
        dw[1:] = np.linalg.lstsq(jac[:, 1:], -err, rcond=None)[0]
        w = w + dw
    return (w, out) if np.abs(err).max() / target < 1e-10 else None


class Problem:
    def __init__(self, L0, P0, w0, faces0):
        self.n = len(P0)
        self.f0 = np.linalg.solve(L0.T, P0[0])
        self.w0 = w0
        self.faces0 = faces0
        self.x0 = self.pack(L0, P0)

    def pack(self, L, P):
        F = P @ np.linalg.inv(L)
        return np.r_[(F[1:] - F[0]).ravel(), L[1, 0], L[1, 1], L[2, 0], L[2, 1], L[2, 2]]

    def unpack(self, x):
        n = self.n
        L = np.array([[1, 0, 0], [x[-5], x[-4], 0], [x[-3], x[-2], x[-1]]], float)
        F = np.vstack([np.zeros(3), x[:3 * (n - 1)].reshape(n - 1, 3)])
        return L, F @ L

    def S(self, x):
        L, P = self.unpack(x)
        r = equalise(L, P, self.w0)
        if r is None:
            return 1e3
        w, (vols, areas, faces, _) = r
        if not np.array_equal(faces, self.faces0):
            return 1e3
        n = self.n
        return (areas.sum() / n) / (abs(np.linalg.det(L)) / n) ** (2 / 3)


PROB = None


def _f(x):
    return PROB.S(x)


def grad(pool, x, h=1e-7):
    X = [x] + [x + h * e for e in np.eye(len(x))] + [x - h * e for e in np.eye(len(x))]
    v = np.array(pool.map(_f, X))
    m = len(x)
    return v[0], (v[1:m + 1] - v[m + 1:]) / (2 * h)


def run(pool, x0, label, maxit=200):
    hist = []
    cache = {}

    def fg(x):
        k = x.tobytes()
        if k not in cache:
            cache[k] = grad(pool, x)
        return cache[k]

    t = time.time()
    r = minimize(lambda x: fg(x)[0], x0, jac=lambda x: fg(x)[1], method='BFGS',
                 options={'gtol': 1e-9, 'maxiter': maxit})
    f, g = fg(r.x)
    print(f'{label}: S_start={fg(x0)[0]:.12f} S_min={f:.12f} |grad|={np.linalg.norm(g):.2e} '
          f'nit={r.nit} msg={r.message} t={time.time()-t:.0f}s', flush=True)
    return r.x, f


if __name__ == '__main__':
    path = sys.argv[1]
    flatS = json.load(open(path))['flat_equal_volume']['S']
    res = main(path, os.path.basename(path))
    Q = res['Q']; A = np.real(sqrtm(Q))
    L2, X2, n, films = res['L'] @ A, res['X'] @ A, res['n'], res['films']
    sc = (abs(np.linalg.det(L2)) / n) ** (1 / 3)
    e, a, b = euclid_test(L2, X2, n, films, sc)
    P = a.reshape(n, 3) / 2 * sc
    w = (b + ((a.reshape(n, 3) / 2) ** 2).sum(1)) * sc ** 2
    s0 = L2[0, 0]
    L2, P, w = L2 / s0, P / s0, w / s0 ** 2
    w = w - w[0]
    out = cells(L2, P, w)
    faces0 = out[2]
    PROB = Problem(L2, P, w, faces0)
    print('flat optimum S =', f'{flatS:.12f}', ' faces per cell', faces0.tolist(), flush=True)
    rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
    starts = [('exact un-stretched PD', PROB.x0)]
    for k in range(int(os.environ.get('NPERTURB', '2'))):
        x = PROB.x0.copy()
        x[:3 * (n - 1)] += rng.normal(0, 0.01, 3 * (n - 1))
        starts.append((f'perturbed #{k+1} (sd 0.01 frac)', x))
    with Pool(int(os.environ.get('NPROC', '12'))) as pool:
        best = []
        for lab, x0 in starts:
            xm, fm = run(pool, x0, lab)
            best.append(fm)
    print(f'best S over power diagrams = {min(best):.12f};  minus flat optimum = {min(best)-flatS:.3e}', flush=True)
