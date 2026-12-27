"""Can a basal VP anomaly (and/or CMB topography) mimic a dense basal layer in the
splitting functions of the nine Stoneley modes?  Linear minimax and least-squares tests
against the per-coefficient errors of cst-coef.dat.
Usage: python trade.py cst-coef.dat SP12RTS_ES.sph kern_*.json
Signal: +1 % density (velocities fixed) in 0<h<d inside the SP12RTS low-velocity mask
(binary, dlnVS < -0.10 % at 2850 km depth).  Mimics: uniform dlnVP (or dlnVS) inside the same
mask in 0<h<d', free CMB topography (one coefficient per real SH component, shared by modes).
D = min over mimic parameters of max_i |residual_i| / e_i  (per-component error units)."""
import json, sys
import numpy as np
from scipy.optimize import linprog
import cst, sp12

CUTS = [0, 25, 50, 75, 100, 150, 191, 200, 250, 300, 391]
ORDER = ["1S11", "1S12", "1S13", "1S14", "2S15", "2S16", "2S17", "2S25", "3S26"]


def load(argv):
    obs = cst.parse(argv[1])
    lmax, a = sp12.coeffs_at(argv[2], 2850.0)
    LAT, LON, area = sp12.grid(2.0)
    v = sp12.field(lmax, a, LAT, LON)
    K = {}
    for p in argv[3:]:
        name = p.split("kern_")[-1].split(".json")[0]
        K[name] = json.load(open(p))
    return obs, (LAT, LON, area, v), K


def mask_vecs(F, LAT, LON, area):
    return {s: sp12.realvec(sp12.project(F, LAT, LON, area, s)) for s in (2, 4, 6, 8, 10)}


def layer(kern, key, s, d0, d1):
    i0, i1 = CUTS.index(d0), CUTS.index(d1)
    return sum(kern[f"{key}{s}"][i0:i1])


def rows(obs, K):
    out = []  # (mode, s, q, e)
    for name in ORDER:
        n, l = int(name[0]), int(name[2:])
        for s in sorted(obs[(n, l)]):
            e = obs[(n, l)][s][1]
            for q in range(2 * s + 1):
                out.append((name, s, q, float(e[q])))
    return out


def design(R, K, M, kind, d0, d1):
    """response of each row to a unit (fraction) perturbation of `kind` in d0<h<d1 with pattern M"""
    return np.array([layer(K[m], kind, s, d0, d1) * M[s][q] for m, s, q, e in R])


def topo_cols(R, K):
    keys = sorted({(s, q) for m, s, q, e in R})
    G = np.zeros((len(R), len(keys)))
    for i, (m, s, q, e) in enumerate(R):
        G[i, keys.index((s, q))] = K[m][f"H{s}"]
    return G


def minimax(y, G, e):
    """min_p max |y - G p| / e  (G may have zero columns)."""
    n = len(y)
    if G is None or G.shape[1] == 0:
        return float(np.max(np.abs(y) / e)), np.zeros(0)
    k = G.shape[1]
    Ge, ye = G / e[:, None], y / e
    c = np.zeros(k + 1); c[-1] = 1
    A = np.vstack([np.hstack([-Ge, -np.ones((n, 1))]), np.hstack([Ge, -np.ones((n, 1))])])
    b = np.concatenate([-ye, ye])
    r = linprog(c, A_ub=A, b_ub=b, bounds=[(None, None)] * k + [(0, None)], method="highs")
    assert r.status == 0, r.message
    return float(r.x[-1]), r.x[:-1]


def lsq(y, G, e):
    if G is None or G.shape[1] == 0:
        return float(np.sum((y / e) ** 2)), np.zeros(0)
    p, *_ = np.linalg.lstsq(G / e[:, None], y / e, rcond=None)
    return float(np.sum(((y - G @ p) / e) ** 2)), p


def main(argv):
    obs, (LAT, LON, area, v), K = load(argv)
    R = rows(obs, K)
    e = np.array([r[3] for r in R])
    print("components", len(R))
    msk = (v < -0.001).astype(float)
    print("mask area fraction %.4f" % ((area * msk).sum() / (4 * np.pi)))
    afr = msk * ((LON >= -80) & (LON < 100))
    masks = {"both": msk, "Africa": afr, "Pacific": msk - afr}
    rot = np.roll(msk, 45, axis=1)  # 90 deg eastward shift: negative-control pattern
    Mrot = mask_vecs(rot, LAT, LON, area)
    T = topo_cols(R, K)
    # --- kernel summaries
    print("\n# kernels (s=2): integrals over 0-100 km, uHz per unit fraction; H2 uHz/km")
    for m in ORDER:
        k = K[m]
        print("%s f=%.3f  B=%.3f P=%.3f S=%.3f  P/B=%.2f  H2=%.4f  B(100-391)=%.3f P(100-391)=%.3f" % (
            m, k["f"], layer(k, "B", 2, 0, 100), layer(k, "P", 2, 0, 100), layer(k, "S", 2, 0, 100),
            layer(k, "P", 2, 0, 100) / layer(k, "B", 2, 0, 100), k["H2"],
            layer(k, "B", 2, 100, 391), layer(k, "P", 2, 100, 391)))
    print("\n# s=0 checks: quadrature vs finite difference (uHz per unit fraction; H uHz/km)")
    for m in ORDER:
        q, f = K[m]["quad_s0"], K[m]["fd_s0"]
        print(m, "  ".join("%s %.4f/%.4f (%.2e)" % (key, q[key], f[key], q[key] / f[key] - 1) for key in q))
    for reg, F in masks.items():
        M = mask_vecs(F, LAT, LON, area)
        print(f"\n# region {reg}: area {((area * F).sum() / (4 * np.pi)):.4f}")
        print("d | D_signal | D_topo | VP same d: D, dlnVP% | VP best d': d', D, dlnVP% | VP+topo best d': d', D, dlnVP% "
              "| VS same d +topo: D, dlnVS% | chi2: signal, topo, VP+topo")
        for d in CUTS[1:]:
            y = 0.01 * design(R, K, M, "B", 0, d)
            D0 = float(np.max(np.abs(y) / e))
            DT, _ = minimax(y, T, e)
            P_same = design(R, K, M, "P", 0, d)[:, None]
            DPs, ps = minimax(y, P_same, e)
            best, bestT = None, None
            for d2 in CUTS[1:]:
                Pc = design(R, K, M, "P", 0, d2)[:, None]
                r1 = minimax(y, Pc, e)
                r2 = minimax(y, np.hstack([Pc, T]), e)
                if best is None or r1[0] < best[1]:
                    best = (d2, r1[0], r1[1][0])
                if bestT is None or r2[0] < bestT[1]:
                    bestT = (d2, r2[0], r2[1][0])
            S_same = design(R, K, M, "S", 0, d)[:, None]
            DST, pst = minimax(y, np.hstack([S_same, T]), e)
            c0 = float(np.sum((y / e) ** 2)); cT, _ = lsq(y, T, e)
            cPT, _ = lsq(y, np.hstack([design(R, K, M, "P", 0, bestT[0])[:, None], T]), e)
            print("%3d | %.3f | %.3f | %.3f %+.4f | %3d %.3f %+.4f | %3d %.3f %+.4f | %.3f %+.4f | %.2f %.2f %.3f" % (
                d, D0, DT, DPs, 100 * ps[0], best[0], best[1], 100 * best[2], bestT[0], bestT[1], 100 * bestT[2],
                DST, 100 * pst[0], c0, cT, cPT))
        if reg == "both":
            print("\n# negative controls (region both)")
            for d in (100, 191, 391):
                y = 0.01 * design(R, K, M, "B", 0, d)
                Prot = design(R, K, Mrot, "P", 0, d)[:, None]
                Dr, pr = minimax(y, np.hstack([Prot, T]), e)
                print("density 0-%d mimicked by VP in 90-deg-shifted mask + topo: D=%.3f (signal %.3f)" % (
                    d, Dr, np.max(np.abs(y) / e)))
            y = 0.01 * design(R, K, M, "B", 200, 391)
            for d2 in (100, 191, 391):
                Pc = design(R, K, M, "P", 0, d2)[:, None]
                Dx, px = minimax(y, np.hstack([Pc, T]), e)
                print("density 200-391 (upper layer) mimicked by basal VP 0-%d + topo: D=%.3f dlnVP=%+.4f%% (signal %.3f)" % (
                    d2, Dx, 100 * px[0], np.max(np.abs(y) / e)))


if __name__ == "__main__":
    main(sys.argv)
