"""Equal-volume power diagrams in floating point, and S minimisation inside
power-diagram families (uses pd.py).

Weights are solved per site by Newton's method with the exact Jacobian
dV_i/dw_i = sum_f A_f/(2 d_f), dV_i/dw_j = -sum_f A_f/(2 d_f).
"""
import math
import numpy as np
from pd import power_cells, det3, dot, sub


def cart(L, fr):
    return tuple(fr[0] * L[0][k] + fr[1] * L[1][k] + fr[2] * L[2][k] for k in range(3))


def diagram(L, sites, w):
    cells = power_cells(L, sites, list(w), tol=1e-11, shifts=2)
    n = len(sites)
    vols = np.array([c.volume(sites[i]) for i, c in enumerate(cells)])
    J = np.zeros((n, n))
    F2 = 0.0      # sum over cell sides of face areas (= 2F)
    for i, c in enumerate(cells):
        for k, (j, s) in enumerate(c.lab):
            a = math.sqrt(dot(c.area_vec(k), c.area_vec(k)))
            F2 += a
            q = sites[j]
            for d in range(3):
                q = tuple(q[m] + s[d] * L[d][m] for m in range(3))
            dd = math.sqrt(dot(sub(q, sites[i]), sub(q, sites[i])))
            J[i, i] += a / (2 * dd)
            J[i, j] -= a / (2 * dd)
    return cells, vols, J, F2


def equal_volume(L, sites, w0=None, tol=1e-14, maxit=30):
    n = len(sites)
    V0 = abs(det3(L)) / n
    w = np.zeros(n) if w0 is None else np.array(w0, float)
    for it in range(maxit + 1):
        cells, vols, J, F2 = diagram(L, sites, w)
        r = V0 - vols
        if np.abs(r).max() < tol * V0 or it == maxit:
            break
        dw = np.zeros(n)
        dw[1:] = np.linalg.solve(J[1:, 1:], r[1:])
        w = w + dw
    S = F2 / n / V0 ** (2 / 3)
    return S, w, cells, np.abs(vols - V0).max() / V0


def face_sig(cells):
    from collections import Counter
    return sorted(Counter(tuple(sorted(Counter(len(f) for f in c.f).items())) for c in cells).items())
