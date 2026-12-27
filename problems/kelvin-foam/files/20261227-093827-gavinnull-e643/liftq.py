"""Independent check (v5a4e5a): is a periodic flat-film foam a periodic power diagram,
or an affine image of one (power diagram in a metric Q)?

Input: JSON with 'lattice' (rows = lattice vectors), 'vertices_xyz', 'cells' (n),
'films' = [{cells:[i,j], shift:s, verts:[[v, vs], ...]}].
Convention tested below: vertex position = X[v] + vs@L; cell i sits at origin, cell j at s@L.

Power function in metric Q for site p, weight w:  pi(x) = (x-p)^T Q (x-p) - w
  = x^T Q x - a.x - b,  a = 2Qp,  b = w - p^T Q p.
Copy of cell j translated by T: a -> a_j + 2QT, b -> b_j - a_j.T - T^T Q T.
Film condition at each film vertex x:  pi_i(x) = pi_jT(x)  ->
  -a_i.x - b_i + (a_j + 2QT).x + b_j - a_j.T - T^T Q T = 0   (linear in a, b, Q)
"""
import json, sys
import numpy as np

QIDX = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]


def load(path):
    d = json.load(open(path))
    return d, np.array(d['lattice'], float), np.array(d['vertices_xyz'], float), d['cells'], d['films']


def poly_area_normal(P):
    c = P.mean(0)
    s = np.zeros(3)
    for k in range(len(P)):
        s += np.cross(P[k] - c, P[(k + 1) % len(P)] - c)
    return 0.5 * np.linalg.norm(s), s / np.linalg.norm(s)


def geometry(L, X, n, films):
    """S, per-cell volumes (pyramids from cell vertex mean), planarity, centroids."""
    cellpts = [[] for _ in range(n)]
    faces = [[] for _ in range(n)]
    F = 0.0
    planar = 0.0
    for f in films:
        i, j = f['cells']
        T = np.array(f['shift']) @ L
        P = np.array([X[v] + np.array(vs) @ L for v, vs in f['verts']])
        A, nrm = poly_area_normal(P)
        F += A
        planar = max(planar, np.abs((P - P.mean(0)) @ nrm).max())
        cellpts[i].append(P); faces[i].append(P)
        cellpts[j].append(P - T); faces[j].append(P - T)
    vols, cents = [], []
    for i in range(n):
        c = np.vstack(cellpts[i]).mean(0)
        V = 0.0
        for P in faces[i]:
            A, nrm = poly_area_normal(P)
            V += A * abs((P.mean(0) - c) @ nrm) / 3
        vols.append(V); cents.append(c)
    det = abs(np.linalg.det(L))
    S = (2 * F / n) / (det / n) ** (2 / 3)
    return S, np.array(vols), det, planar, np.array(cents)


def build(L, X, n, films, mode, scale):
    """Rows: one per film vertex. Unknowns: a (3n), b (n), [Q (6)].
    mode 'I': Q = identity, inhomogeneous. mode 'Q': Q unknown symmetric, homogeneous."""
    rows, rhs, tags = [], [], []
    nq = 6 if mode == 'Q' else 0
    for fi, f in enumerate(films):
        i, j = f['cells']
        T = (np.array(f['shift']) @ L) / scale
        for v, vs in f['verts']:
            x = (X[v] + np.array(vs) @ L) / scale
            r = np.zeros(4 * n + nq)
            r[3 * i:3 * i + 3] -= x
            r[3 * n + i] -= 1
            r[3 * j:3 * j + 3] += x - T
            r[3 * n + j] += 1
            if mode == 'I':
                rows.append(r); rhs.append(-(2 * T @ x - T @ T)); tags.append(fi)
            else:
                # term 2 T^T Q x - T^T Q T
                for k, (p, q) in enumerate(QIDX):
                    if p == q:
                        r[4 * n + k] = 2 * T[p] * x[p] - T[p] * T[p]
                    else:
                        r[4 * n + k] = 2 * (T[p] * x[q] + T[q] * x[p]) - 2 * T[p] * T[q]
                rows.append(r); rhs.append(0.0); tags.append(fi)
    return np.array(rows), np.array(rhs), np.array(tags)


def Qmat(q):
    Q = np.zeros((3, 3))
    for k, (p, r) in enumerate(QIDX):
        Q[p, r] = Q[r, p] = q[k]
    return Q


def film_dist(L, X, n, films, a, b, Q, scale):
    """max distance (in units of scale) of film vertices from the fitted bisector,
    and min orientation margin (should be > 0: gradient points from cell i to cell j)."""
    dmax, omin = 0.0, np.inf
    _, _, _, _, cents = geometry(L, X, n, films)
    for f in films:
        i, j = f['cells']
        T = (np.array(f['shift']) @ L) / scale
        g = a[3 * j:3 * j + 3] + 2 * Q @ T - a[3 * i:3 * i + 3]
        for v, vs in f['verts']:
            x = (X[v] + np.array(vs) @ L) / scale
            # val = pi_i(x) - pi_jT(x); its gradient is g (the x^T Q x terms cancel)
            val = g @ x - b[i] + b[j] - a[3 * j:3 * j + 3] @ T - T @ Q @ T
            dmax = max(dmax, abs(val) / np.linalg.norm(g))
        dirij = (cents[j] + np.array(f['shift']) @ L - cents[i]) / scale
        omin = min(omin, g @ dirij / (np.linalg.norm(g) * np.linalg.norm(dirij)))
    return dmax, omin


def euclid_test(L, X, n, films, scale):
    M, rhs, _ = build(L, X, n, films, 'I', scale)
    sol, *_ = np.linalg.lstsq(M, rhs, rcond=None)
    res = M @ sol - rhs
    a, b = sol[:3 * n], sol[3 * n:]
    dmax, omin = film_dist(L, X, n, films, a, b, np.eye(3), scale)
    rank = np.linalg.matrix_rank(M, tol=1e-9)
    rankaug = np.linalg.matrix_rank(np.column_stack([M, rhs]), tol=1e-9)
    return dict(relres=np.linalg.norm(res) / np.linalg.norm(rhs), dmax=dmax, omin=omin,
                rank=int(rank), rankaug=int(rankaug), ncols=M.shape[1], nrows=M.shape[0]), a, b


def q_test(L, X, n, films, scale):
    M, _, _ = build(L, X, n, films, 'Q', scale)
    # remove gauge b -> b + const by fixing b_0 = 0 (drop column)
    keep = [k for k in range(M.shape[1]) if k != 3 * n]
    Mr = M[:, keep]
    U, sv, Vt = np.linalg.svd(Mr, full_matrices=False)
    z = Vt[-1]
    full = np.zeros(M.shape[1]); full[keep] = z
    a, b, q = full[:3 * n], full[3 * n:4 * n], full[4 * n:]
    Q = Qmat(q)
    if np.trace(Q) < 0:
        a, b, Q = -a, -b, -Q
    s = np.linalg.eigvalsh(Q).max()
    a, b, Q = a / s, b / s, Q / s
    dmax, omin = film_dist(L, X, n, films, a, b, Q, scale)
    return dict(sv_small=(sv[-4:] / sv[0]).tolist(), Q=Q, Qeig=np.linalg.eigvalsh(Q),
                dmax=dmax, omin=omin), a, b, Q


def main(path, label=None, stretch=None):
    d, L, X, n, films = load(path)
    if stretch is not None:   # negative/positive control: apply linear map x -> x @ G
        G = np.array(stretch, float)
        L = L @ G; X = X @ G
    S, vols, det, planar, _ = geometry(L, X, n, films)
    scale = (det / n) ** (1 / 3)
    print(f'=== {label or path}  n={n} films={len(films)}')
    print(f'  S={S:.12f}  stored S={d["flat_equal_volume"]["S"] if "flat_equal_volume" in d else None}')
    print(f'  vol rel spread={(vols.max()-vols.min())/vols.mean():.2e}  sum/det-1={vols.sum()/det-1:.2e}  planarity={planar/scale:.2e}')
    e, a, b = euclid_test(L, X, n, films, scale)
    print(f'  Euclidean lift: relres={e["relres"]:.3e}  max film-vertex dist/scale={e["dmax"]:.3e}  '
          f'orient min cos={e["omin"]:.3f}  rank={e["rank"]} rank[aug]={e["rankaug"]} cols={e["ncols"]} rows={e["nrows"]}')
    qres, aq, bq, Q = q_test(L, X, n, films, scale)
    np.set_printoptions(precision=12, suppress=False, linewidth=150)
    print(f'  Q-metric lift: smallest sv/sv_max={["%.2e" % x for x in qres["sv_small"]]}')
    print(f'    Q (max eig = 1) =\n{Q}')
    print(f'    eig(Q)={qres["Qeig"]}  max dist/scale={qres["dmax"]:.3e}  orient min cos={qres["omin"]:.3f}')
    return dict(L=L, X=X, n=n, films=films, Q=Q, a=aq, b=bq, scale=scale, S=S)


if __name__ == '__main__':
    main(sys.argv[1])
