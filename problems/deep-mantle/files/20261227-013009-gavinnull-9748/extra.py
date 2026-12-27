"""Supplement to trade.py: amplitudes of the mimicking parameters and fits with bounded CMB
topography.  Same arguments as trade.py.  Region: both low-velocity areas (binary SP12RTS mask)."""
import sys
import numpy as np
from scipy.optimize import linprog
from scipy.special import sph_harm_y
import sp12
from trade import load, mask_vecs, rows, design, topo_cols, minimax, lsq, CUTS


def synth_matrix(keys, step):
    """grid values (km) of a topography field from the real coefficient vector (CS-phase complex SH,
    real field: c_s,-t = (-1)^t conj(c_st))."""
    LAT, LON, area = sp12.grid(step)
    th, ph = np.radians(90 - LAT).ravel(), np.radians(LON).ravel()
    S = np.zeros((th.size, len(keys)))
    for j, (s, q) in enumerate(keys):
        if q == 0:
            S[:, j] = sph_harm_y(s, 0, th, ph).real
        else:
            t = (q + 1) // 2
            Y = sph_harm_y(s, t, th, ph)
            S[:, j] = 2 * Y.real if q % 2 == 1 else -2 * Y.imag
    return S


def minimax_bounded(y, Gv, T, e, S, hmax):
    """min max|y - Gv a - T t|/e  subject to |S t| <= hmax on the grid."""
    n, kv, kt = len(y), Gv.shape[1], T.shape[1]
    G = np.hstack([Gv, T]) / e[:, None]; ye = y / e
    k = kv + kt
    c = np.zeros(k + 1); c[-1] = 1
    A = [np.hstack([-G, -np.ones((n, 1))]), np.hstack([G, -np.ones((n, 1))])]
    b = [-ye, ye]
    Z = np.zeros((S.shape[0], kv))
    A += [np.hstack([Z, S, np.zeros((S.shape[0], 1))]), np.hstack([Z, -S, np.zeros((S.shape[0], 1))])]
    b += [np.full(S.shape[0], hmax)] * 2
    r = linprog(c, A_ub=np.vstack(A), b_ub=np.concatenate(b),
                bounds=[(None, None)] * k + [(0, None)], method="highs")
    assert r.status == 0, r.message
    return r.x[-1], r.x[:kv]


def main(argv):
    obs, (LAT, LON, area, v), K = load(argv)
    R = rows(obs, K)
    e = np.array([r[3] for r in R])
    M = mask_vecs((v < -0.001).astype(float), LAT, LON, area)
    T = topo_cols(R, K)
    keys = sorted({(s, q) for m, s, q, ee in R})
    S2 = synth_matrix(keys, 2.0)
    S5 = synth_matrix(keys, 5.0)
    # check synthesis/projection convention on the mask itself (degree 2-10 part)
    LAT2, LON2, area2 = sp12.grid(2.0)
    msk = (v < -0.001).astype(float)
    rec = S2 @ np.array([M[s][q] for s, q in keys])
    proj = np.array([sp12.realvec(sp12.project(rec.reshape(LAT2.shape), LAT2, LON2, area2, s)) for s in (2,)])[0]
    print("synthesis check: degree-2 re-projection max diff %.2e" % np.max(np.abs(proj - M[2])))
    print("\n# mimic amplitudes (minimax / least squares), +1% density in 0-d")
    print("d | model | D | chi2 | velocity % | topo max|h| km (minimax) | topo max|h| km (lsq)")
    for d in (100, 191, 391):
        y = 0.01 * design(R, K, M, "B", 0, d)
        cases = {"topo only": None,
                 "VP 0-25 + topo": design(R, K, M, "P", 0, 25)[:, None],
                 "VP 0-d + topo": design(R, K, M, "P", 0, d)[:, None],
                 "VS 0-d + topo": design(R, K, M, "S", 0, d)[:, None],
                 "VS 0-d alone": "alone"}
        for name, Gv in cases.items():
            if isinstance(Gv, str):
                G = design(R, K, M, "S", 0, d)[:, None]
                D, p = minimax(y, G, e); c2, pl = lsq(y, G, e)
                print("%3d | %s | %.3f | %.2f | %+.4f | - | -" % (d, name, D, c2, 100 * p[0]))
                continue
            G = T if Gv is None else np.hstack([Gv, T])
            D, p = minimax(y, G, e); c2, pl = lsq(y, G, e)
            kv = 0 if Gv is None else 1
            hm = np.max(np.abs(S2 @ p[kv:])); hl = np.max(np.abs(S2 @ pl[kv:]))
            vel = "%+.4f" % (100 * p[0]) if kv else "-"
            print("%3d | %s | %.3f | %.2f | %s | %.3f | %.3f" % (d, name, D, c2, vel, hm, hl))
    print("\n# bounded topography |h| <= hmax on a 5 deg grid: minimax D (velocity %)")
    print("d | hmax km | topo only | VP 0-25 + topo | VS 0-d + topo")
    for d in (100, 191, 391):
        y = 0.01 * design(R, K, M, "B", 0, d)
        Z = np.zeros((len(y), 0))
        for hmax in (0.25, 0.5, 1.0, 2.0):
            D0, _ = minimax_bounded(y, Z, T, e, S5, hmax)
            D1, a1 = minimax_bounded(y, design(R, K, M, "P", 0, 25)[:, None], T, e, S5, hmax)
            D2, a2 = minimax_bounded(y, design(R, K, M, "S", 0, d)[:, None], T, e, S5, hmax)
            print("%3d | %.2f | %.3f | %.3f (%+.3f) | %.3f (%+.3f)" % (d, hmax, D0, D1, 100 * a1[0], D2, 100 * a2[0]))
        D1, a1 = minimax_bounded(y, design(R, K, M, "P", 0, 25)[:, None], T, e, S5, 0.0)
        D2, a2 = minimax_bounded(y, design(R, K, M, "S", 0, d)[:, None], T, e, S5, 0.0)
        print("%3d | 0 (none) | %.3f | %.3f (%+.3f) | %.3f (%+.3f)" % (d, np.max(np.abs(y) / e), D1, 100 * a1[0], D2, 100 * a2[0]))


if __name__ == "__main__":
    main(sys.argv)
