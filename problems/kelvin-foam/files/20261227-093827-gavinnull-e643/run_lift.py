"""Run liftq on all flat optima plus controls, then un-stretch and rebuild the power
diagram from the fitted sites/weights independently (halfspace intersection)."""
import sys, os
import numpy as np
from scipy.spatial import HalfspaceIntersection, ConvexHull
from scipy.optimize import linprog
from scipy.linalg import sqrtm
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from liftq import main, euclid_test, geometry

D = sys.argv[1]
files = {'kelvin': 'kelvin_flat.json', 'a15': 'a15_flat.json', 'c15': 'c15_flat.json',
         'z': 'z_flat.json', 'sigma': 'sigma_flat.json', 'c14': 'c14_flat.json'}


def power_cells(L, sites, w):
    """Periodic power diagram: cell of site i = {x: |x-p_i|^2 - w_i <= |x-p_j-T|^2 - w_j} over 27 images."""
    n = len(sites)
    shifts = np.array([[a, b, c] for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1)])
    out = []
    for i in range(n):
        H = []
        for j in range(n):
            for s in shifts:
                if j == i and not s.any():
                    continue
                q = sites[j] + s @ L
                # 2(q-p).x <= |q|^2 - |p|^2 - w_j + w_i
                nrm = 2 * (q - sites[i])
                off = q @ q - sites[i] @ sites[i] - w[j] + w[i]
                H.append(np.r_[nrm, -off])
        H = np.array(H)
        # Chebyshev center
        A = H[:, :3]; bb = -H[:, 3]
        res = linprog(np.r_[0, 0, 0, -1], A_ub=np.column_stack([A, np.linalg.norm(A, axis=1)]), b_ub=bb,
                      bounds=[(None, None)] * 3 + [(0, None)])
        hs = HalfspaceIntersection(H, res.x[:3])
        hull = ConvexHull(hs.intersections)
        # count distinct facet planes with nonzero area
        eqs = np.round(hull.equations / np.linalg.norm(hull.equations[:, :3], axis=1)[:, None], 8)
        nfaces = len({tuple(e) for e in eqs})
        out.append((hull.volume, hull.area, nfaces))
    return out


res = {}
for k, fn in files.items():
    res[k] = main(os.path.join(D, fn), k)

print('\n##### controls: linear maps of A15 / Kelvin flat optima')
main(os.path.join(D, 'a15_flat.json'), 'a15 stretched z x1.1', np.diag([1, 1, 1.1]))
main(os.path.join(D, 'a15_flat.json'), 'a15 sheared', np.array([[1, 0, 0], [0.05, 1, 0], [0, 0, 1]]))
main(os.path.join(D, 'kelvin_flat.json'), 'kelvin stretched z x0.9', np.diag([1, 1, 0.9]))

print('\n##### un-stretch: y = x @ A, A = Q^(1/2), then Euclidean lift + rebuild from sites/weights')
for k in ['kelvin', 'a15', 'c15', 'z', 'sigma', 'c14']:
    r = res[k]
    Q = r['Q']
    A = np.real(sqrtm(Q))
    L2, X2 = r['L'] @ A, r['X'] @ A
    n, films = r['n'], r['films']
    S2, vols2, det2, pl2, _ = geometry(L2, X2, n, films)
    sc2 = (det2 / n) ** (1 / 3)
    e, a, b = euclid_test(L2, X2, n, films, sc2)
    sites = (a.reshape(n, 3) / 2) * sc2          # a = 2p (scaled units)
    w = (b + (a.reshape(n, 3) / 2) ** 2 @ np.ones(3)) * sc2 ** 2   # b = w - |p|^2
    cells = power_cells(L2, sites, w)
    F_cells = sum(c[1] for c in cells) / 2
    S_pd = (2 * F_cells / n) / (det2 / n) ** (2 / 3)
    vpd = np.array([c[0] for c in cells])
    nf_data = np.bincount(np.array([f['cells'] for f in films]).ravel(), minlength=n)
    print(f'{k}: eig(A)={np.linalg.eigvalsh(A)}  stretch ratio s = sqrt(Q_zz/Q_xx) = {np.sqrt(Q[2,2]/Q[0,0]):.12f}')
    print(f'   un-stretched complex: S={S2:.12f}  vol spread={(vols2.max()-vols2.min())/vols2.mean():.2e}  '
          f'Euclid relres={e["relres"]:.2e} dist={e["dmax"]:.2e} orient={e["omin"]:.3f}')
    print(f'   rebuilt power diagram: S={S_pd:.12f}  |S_pd-S2|={abs(S_pd-S2):.2e}  vol spread={(vpd.max()-vpd.min())/vpd.mean():.2e}  '
          f'max|V_pd-V_data|/V={np.abs(vpd-vols2).max()/vols2.mean():.2e}  faces/cell match={list(nf_data)==[c[2] for c in cells]}')
    print(f'   original flat optimum S={r["S"]:.12f}')
