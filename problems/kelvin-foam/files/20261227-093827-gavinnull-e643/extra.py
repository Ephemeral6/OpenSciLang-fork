"""Extra checks: (i) lift / Q tests for C36 and N56 data; (ii) vertex-level comparison of the
rebuilt power diagram (from fitted sites/weights, 27 images) with the un-stretched complex for
Z, sigma, C14, C36: every data vertex of cell i must be a vertex of rebuilt cell i and vice versa;
also faces per cell, cell volumes and S of the rebuilt PD vs the un-stretched complex."""
import sys, os, json
import numpy as np
from scipy.spatial import HalfspaceIntersection, ConvexHull
from scipy.optimize import linprog
from scipy.linalg import sqrtm
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from liftq import main, euclid_test, geometry

D = sys.argv[1]
SH = np.array([[a, b, c] for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1)])


def cell_vertices(L, P, w, i):
    n = len(P); H = []
    for j in range(n):
        for s in SH:
            if j == i and not s.any():
                continue
            q = P[j] + s @ L
            H.append(np.r_[2 * (q - P[i]), -(q @ q - P[i] @ P[i] - w[j] + w[i])])
    H = np.array(H); A = H[:, :3]
    r = linprog(np.r_[0, 0, 0, -1], A_ub=np.column_stack([A, np.linalg.norm(A, axis=1)]), b_ub=-H[:, 3],
                bounds=[(None, None)] * 3 + [(0, None)])
    V = HalfspaceIntersection(H, r.x[:3]).intersections
    hull = ConvexHull(V)
    # count distinct facet planes (same rule as run_lift.py)
    eqs = np.round(hull.equations / np.linalg.norm(hull.equations[:, :3], axis=1)[:, None], 8)
    nfaces = len({tuple(e) for e in eqs})
    # merge duplicates
    U = []
    for v in V:
        if not any(np.linalg.norm(v - u) < 1e-8 for u in U):
            U.append(v)
    return np.array(U), hull.volume, hull.area, nfaces


for k, fn in [('c36', 'c36_flat.json'), ('n56', 'n56_flat.json'), ('z', 'z_flat.json'),
              ('sigma', 'sigma_flat.json'), ('c14', 'c14_flat.json')]:
    r = main(os.path.join(D, fn), k)
    if k == 'n56':
        continue
    Q = r['Q']; A = np.real(sqrtm(Q))
    L2, X2, n, films = r['L'] @ A, r['X'] @ A, r['n'], r['films']
    sc = (abs(np.linalg.det(L2)) / n) ** (1 / 3)
    e, a, b = euclid_test(L2, X2, n, films, sc)
    P = a.reshape(n, 3) / 2 * sc
    w = (b + ((a.reshape(n, 3) / 2) ** 2).sum(1)) * sc ** 2
    datav = [[] for _ in range(n)]
    for f in films:
        i, j = f['cells']; T = np.array(f['shift']) @ L2
        for v, vs in f['verts']:
            x = X2[v] + np.array(vs) @ L2
            datav[i].append(x); datav[j].append(x - T)
    S2, vols2, det2, pl2, _ = geometry(L2, X2, n, films)
    nf_data = np.bincount(np.array([f['cells'] for f in films]).ravel(), minlength=n)
    worst, cnt_ok, nf_pd, v_pd, a_pd = 0.0, True, [], [], []
    for i in range(n):
        D_ = []
        for x in datav[i]:
            if not any(np.linalg.norm(x - u) < 1e-8 * sc for u in D_):
                D_.append(x)
        D_ = np.array(D_)
        R, vol, area, nf = cell_vertices(L2, P, w, i)
        nf_pd.append(nf); v_pd.append(vol); a_pd.append(area)
        if len(R) != len(D_):
            cnt_ok = False
        dm = np.linalg.norm(D_[:, None, :] - R[None, :, :], axis=2)
        worst = max(worst, dm.min(1).max() / sc, dm.min(0).max() / sc)
    v_pd = np.array(v_pd)
    S_pd = (sum(a_pd) / n) / (det2 / n) ** (2 / 3)
    print(f'{k}: un-stretch factor (ab-plane, c fixed) = {np.sqrt(Q[0,0]/Q[2,2]):.10f}; rebuilt PD vs data: '
          f'vertex counts equal={cnt_ok}, max vertex mismatch/scale={worst:.2e}')
    print(f'   un-stretched complex S={S2:.12f}  rebuilt PD S={S_pd:.12f}  |S_pd-S2|={abs(S_pd-S2):.2e}  '
          f'max|V_pd-V_data|/V={np.abs(v_pd-vols2).max()/vols2.mean():.2e}  '
          f'faces/cell match={list(nf_data)==nf_pd}  faces/cell (data)={sorted(set(nf_data.tolist()))}')
