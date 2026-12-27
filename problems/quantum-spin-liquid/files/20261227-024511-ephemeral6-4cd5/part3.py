"""Part 3 (numerical, not a proof): dense-grid check of level counting below -6.73, quantum numbers,
and signs of Hellmann-Feynman derivatives of F = E_s - E_t.

Phi(g,a,c) = F with c = g*b treated as independent; dPhi/dp = <s|dH/dp|s> - <t|dH/dp|t>.
dF/dg|_b = dPhi/dg + b dPhi/dc ; dF/da = dPhi/da ; dF/db = g dPhi/dc ; along a=b=t at fixed g: dPhi/da + g dPhi/dc.
"""
import sys
import numpy as np
import model as m

M, _ = m.matrices(drop=None)
S2m = m.s2_matrix()
SIG = -6.73


def analyse(g, a, c):
    wp, vp = m.low(M, g, a, 0, +1, k=4, c=c)
    wm, vm = m.low(M, g, a, 0, -1, k=3, c=c)
    allw = np.sort(np.concatenate([wp, wm]))
    qs = m.quantum_numbers(vp[:, 1], S2m)
    qt = m.quantum_numbers(vm[:, 0], S2m)
    q0 = m.quantum_numbers(vp[:, 0], S2m)
    vs = vp[:, 1] / np.linalg.norm(vp[:, 1]); vt = vm[:, 0] / np.linalg.norm(vm[:, 0])
    d = {k: (vs @ (M[k] @ vs) - vt @ (M[k] @ vt)) / 4 for k in ("nnn", "a", "c")}
    return allw, q0, qs, qt, d, wp, wm


def main():
    gs = np.linspace(0.50, 0.55, 11); As = np.linspace(0, 0.10, 11); bs = np.linspace(0, 0.10, 11)
    worst = {"third_below": -np.inf, "fourth_above": np.inf, "dFdg": -np.inf, "dFda": np.inf, "dFdb": -np.inf, "dFdt": -np.inf}
    qn_bad = 0
    ground_ok = True
    n = 0
    for g in gs:
        for a in As:
            for b in bs:
                allw, q0, qs, qt, d, wp, wm = analyse(g, a, g * b)
                n += 1
                worst["third_below"] = max(worst["third_below"], allw[2])
                worst["fourth_above"] = min(worst["fourth_above"], allw[3])
                exp = [(0, 1, 1, 1), (0, 1, -1, 1), (2, -1, 1, -1)]
                for q, e in zip((q0, qs, qt), exp):
                    if np.max(np.abs(np.array(q) - np.array(e))) > 1e-8:
                        qn_bad += 1
                if not (wp[0] < min(wp[1], wm[0])):
                    ground_ok = False
                dg = d["nnn"] + b * d["c"]; da = d["a"]; db = g * d["c"]; dt = d["a"] + g * d["c"]
                worst["dFdg"] = max(worst["dFdg"], dg); worst["dFda"] = min(worst["dFda"], da)
                worst["dFdb"] = max(worst["dFdb"], db); worst["dFdt"] = max(worst["dFdt"], dt)
    print(f"== grid D: {n} points (g 11 x a 11 x b 11)")
    print("max 3rd-lowest S^z=0 level = %.6f (< -6.73 required)" % worst["third_below"])
    print("min 4th-lowest S^z=0 level = %.6f (> -6.73 required)" % worst["fourth_above"])
    print("quantum-number mismatches (A1 singlet / Rx+,Rd- singlet / Rx-,Rd+ triplet):", qn_bad)
    print("A1 singlet is ground state everywhere:", ground_ok)
    print("max dF/dg = %.4f (<0)  min dF/da = %.4f (>0)  max dF/db = %.4f (<0)  max dF/dt|a=b=t = %.4f (<0)" %
          (worst["dFdg"], worst["dFda"], worst["dFdb"], worst["dFdt"]))

    # abf5 section 2: bounds on Phi derivatives over the box [1/2,9/16]x[0,1/8]x[0,1/16] in (g,a,c)
    gs = np.linspace(0.5, 0.5625, 9); As = np.linspace(0, 0.125, 9); cs = np.linspace(0, 0.0625, 9)
    ext = {"g": -np.inf, "a": np.inf, "c": -np.inf, "(0,1,1/2)": -np.inf}
    rng = {"g": [np.inf, -np.inf], "a": [np.inf, -np.inf], "c": [np.inf, -np.inf], "(0,1,1/2)": [np.inf, -np.inf]}
    n = 0
    for g in gs:
        for a in As:
            for c in cs:
                _, _, _, _, d, _, _ = analyse(g, a, c)
                n += 1
                vals = {"g": d["nnn"], "a": d["a"], "c": d["c"], "(0,1,1/2)": d["a"] + 0.5 * d["c"]}
                for k, v in vals.items():
                    rng[k][0] = min(rng[k][0], v); rng[k][1] = max(rng[k][1], v)
    print(f"== Phi derivatives on abf5's box, {n} points (9x9x9), in units of H")
    bound = {"g": "<= -0.9222", "a": ">= +0.3180", "c": "<= -1.6240", "(0,1,1/2)": "<= -0.2293"}
    for k in rng:
        print("d_%s Phi in [%.4f, %.4f]   abf5 strict bound %s" % (k, rng[k][0], rng[k][1], bound[k]))


if __name__ == "__main__":
    main()
