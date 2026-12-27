"""Repair supplement to trade.py / extra.py.  Same arguments as trade.py.
(1) smallest velocity amplitude |a| for which some topography (free or |h|<=hmax on the 5 deg grid)
    brings every residual within its error (D<=1): LP  min s*a  s.t. |y - g a - T t| <= e.
(2) D and chi2 evaluated at one and the same velocity value (minimax and lsq optima).
(3) negative control with the 90-deg-shifted mask for the mimics that succeed when aligned."""
import sys
import numpy as np
from scipy.optimize import linprog
from trade import load, mask_vecs, rows, design, topo_cols, minimax, lsq
from extra import synth_matrix, minimax_bounded


def min_amplitude(y, g, T, e, S=None, hmax=None):
    """smallest |a| with max_i |y - g a - T t|_i / e_i <= 1 (t free, or |S t| <= hmax);
    returns 0 if a=0 already works, nan if infeasible."""
    kt = 0 if T is None else T.shape[1]
    G = g[:, None] if T is None else np.hstack([g[:, None], T])
    base = minimax_bounded(y, np.zeros((len(y), 0)), T, e, S, hmax)[0] if S is not None else \
        (minimax(y, T, e)[0] if T is not None else float(np.max(np.abs(y) / e)))
    if base <= 1:
        return 0.0
    Dopt, p = (minimax_bounded(y, g[:, None], T, e, S, hmax) if S is not None else minimax(y, G, e))
    if Dopt > 1:
        return float("nan")
    s = np.sign(p[0])
    c = np.zeros(1 + kt); c[0] = s
    A = [-G, G]
    b = [e - y, e + y]
    if S is not None:
        Z = np.zeros((S.shape[0], 1))
        A += [np.hstack([Z, S]), np.hstack([Z, -S])]
        b += [np.full(S.shape[0], hmax)] * 2
    r = linprog(c, A_ub=np.vstack(A), b_ub=np.concatenate(b),
                bounds=[(None, None)] * (1 + kt), method="highs")
    assert r.status == 0, r.message
    return float(r.x[0])


def resid_stats(y, G, e, p):
    r = (y - G @ p) / e
    return float(np.max(np.abs(r))), float(np.sum(r ** 2))


def main(argv):
    obs, (LAT, LON, area, v), K = load(argv)
    R = rows(obs, K)
    e = np.array([r[3] for r in R])
    msk = (v < -0.001).astype(float)
    M = mask_vecs(msk, LAT, LON, area)
    Mrot = mask_vecs(np.roll(msk, 45, axis=1), LAT, LON, area)
    T = topo_cols(R, K)
    keys = sorted({(s, q) for m, s, q, ee in R})
    S5 = synth_matrix(keys, 5.0)
    print("# (1) smallest velocity amplitude (%) giving D<=1 for +1% density in 0-d; 0 = not needed, nan = never")
    print("d | mimic | no topo | free topo | |h|<=1 km | |h|<=0.5 km | |h|<=0.25 km")
    for d in (100, 191, 391):
        y = 0.01 * design(R, K, M, "B", 0, d)
        for name, g in (("VS 0-d", design(R, K, M, "S", 0, d)), ("VP 0-25", design(R, K, M, "P", 0, 25))):
            vals = [min_amplitude(y, g, None, e), min_amplitude(y, g, T, e)]
            vals += [min_amplitude(y, g, T, e, S5, h) for h in (1.0, 0.5, 0.25)]
            print("%3d | %s | %s" % (d, name, " | ".join("%+.4f" % (100 * x) for x in vals)))
    print("\n# (2) D and chi2 at the same VS value (VS 0-d alone, no topography)")
    print("d | at minimax optimum: dlnVS%, D, chi2 | at lsq optimum: dlnVS%, D, chi2")
    for d in (100, 191, 391):
        y = 0.01 * design(R, K, M, "B", 0, d)
        G = design(R, K, M, "S", 0, d)[:, None]
        _, pm = minimax(y, G, e); _, pl = lsq(y, G, e)
        a = resid_stats(y, G, e, pm); b = resid_stats(y, G, e, pl)
        print("%3d | %+.4f %.3f %.3f | %+.4f %.3f %.3f" % (d, 100 * pm[0], a[0], a[1], 100 * pl[0], b[0], b[1]))
    print("\n# (3) negative control: mimic pattern = mask shifted 90 deg east; minimax D (aligned D)")
    print("d | VP 0-25 alone | VP 0-25 + free topo | VS 0-d alone | VS 0-d + free topo")
    for d in (100, 191, 391):
        y = 0.01 * design(R, K, M, "B", 0, d)
        out = []
        for kind, d0, d1 in (("P", 0, 25), ("S", 0, d)):
            for topo in (False, True):
                res = []
                for MM in (Mrot, M):
                    g = design(R, K, MM, kind, d0, d1)[:, None]
                    res.append(minimax(y, np.hstack([g, T]) if topo else g, e)[0])
                out.append("%.3f (%.3f)" % tuple(res))
        print("%3d | %s" % (d, " | ".join(out)))


if __name__ == "__main__":
    main(sys.argv)
