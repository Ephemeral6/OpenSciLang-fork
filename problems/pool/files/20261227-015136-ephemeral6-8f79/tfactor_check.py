"""Independent check of the tolerance-factor column of Terada et al. (2022),
Photonics 9, 791, Table 1.  Python 3.9+, standard library only, no input files.

Model (nominal precursor composition, Section 2 of the paper):
  MA(0.95-x) EA(x) K(0.05) Pb I(3-3x) Br(3x),  x = 0.1 ... 0.5;  x = 0 is MAPbI3.
  r_A = molar average over the A site, r_X = molar average over the X site,
  t = (r_A + r_X) / (sqrt(2) (r_B + r_X)).
Feasibility of a radius set: every printed t (3 decimals) within +-0.0005.
"""
from itertools import combinations
from math import sqrt

S2 = sqrt(2.0)
HALF = 0.0005

# Table 1 as transcribed from the MDPI HTML: x, Jsc mA/cm2, Voc V, FF, eta %, t
ROWS = [(0.0, 22.9, 0.789, 0.516, 9.33, 0.912),
        (0.1, 17.5, 0.830, 0.593, 8.63, 0.919),
        (0.2, 19.5, 0.864, 0.665, 11.22, 0.933),
        (0.3, 21.0, 0.942, 0.649, 12.88, 0.947),
        (0.4, 15.5, 0.815, 0.586, 7.38, 0.961),
        (0.5, 14.3, 0.757, 0.440, 4.77, 0.975)]
T_PRINTED = [r[5] for r in ROWS]
XS = [r[0] for r in ROWS]

BASE = dict(MA=2.17, EA=2.74, K=1.64, Pb=1.19, I=2.20, Br=1.96)


def site_fracs(x, model="nominal"):
    """A-site fractions (MA, EA, K) and Br fraction of the X site."""
    if model == "noK":                      # injected error (e)
        return (1 - x, x, 0.0), x
    k = 0.05 if x > 0 else 0.0
    a = (1 - k - x, x, k)
    br = x
    if model == "br3x":                     # injected error (a)
        br = min(1.0, 3 * x)
    return a, br


def tol(x, R, model="nominal"):
    (fm, fe, fk), fbr = site_fracs(x, model)
    rA = fm * R["MA"] + fe * R["EA"] + fk * R["K"]
    rX = (1 - fbr) * R["I"] + fbr * R["Br"]
    return (rA + rX) / (S2 * (R["Pb"] + rX))


def fits(R, model="nominal", printed=T_PRINTED):
    return all(abs(tol(x, R, model) - t) <= HALF + 1e-12 for x, t in zip(XS, printed))


def constraints(R, model="nominal", printed=T_PRINTED):
    """Row constraints as  L <= c.(MA, EA, K) <= U  with Pb, I, Br fixed."""
    out = []
    for x, t in zip(XS, printed):
        (fm, fe, fk), fbr = site_fracs(x, model)
        rX = (1 - fbr) * R["I"] + fbr * R["Br"]
        den = S2 * (R["Pb"] + rX)
        out.append(((fm, fe, fk), (t - HALF) * den - rX, (t + HALF) * den - rX))
    return out


def solve3(A, b):
    (a, b1, c), (d, e, f), (g, h, i) = A
    det = a * (e * i - f * h) - b1 * (d * i - f * g) + c * (d * h - e * g)
    if abs(det) < 1e-12:
        return None
    cols = []
    for j in range(3):
        M = [list(r) for r in A]
        for k in range(3):
            M[k][j] = b[k]
        (a2, b2, c2), (d2, e2, f2), (g2, h2, i2) = M
        cols.append((a2 * (e2 * i2 - f2 * h2) - b2 * (d2 * i2 - f2 * g2)
                     + c2 * (d2 * h2 - e2 * g2)) / det)
    return cols


def vertices(cons, box=(0.0, 5.0), fixed=None):
    """Vertices of {L <= c.v <= U, box} in (MA, EA, K); fixed = {index: value}."""
    planes = []
    for c, L, U in cons:
        planes += [(c, L), (c, U)]
    for j in range(3):
        e = tuple(1.0 if k == j else 0.0 for k in range(3))
        if fixed and j in fixed:
            planes.append((e, fixed[j]))
        else:
            planes += [(e, box[0]), (e, box[1])]
    verts = []
    for trio in combinations(planes, 3):
        v = solve3([p[0] for p in trio], [p[1] for p in trio])
        if v is None:
            continue
        ok = all(L - 1e-9 <= sum(ci * vi for ci, vi in zip(c, v)) <= U + 1e-9
                 for c, L, U in cons)
        ok = ok and all(box[0] - 1e-9 <= vi <= box[1] + 1e-9 for vi in v)
        if fixed:
            ok = ok and all(abs(v[j] - val) < 1e-9 for j, val in fixed.items())
        if ok:
            verts.append(v)
    return verts


def ranges(cons, fixed=None):
    V = vertices(cons, fixed=fixed)
    if not V:
        return None
    return [(min(v[j] for v in V), max(v[j] for v in V)) for j in range(3)]


def main():
    print("== recomputed t with MA 2.17, EA 2.74, K 1.64, Pb 1.19, I 2.20, Br 1.96 A ==")
    for x, t in zip(XS, T_PRINTED):
        tc = tol(x, BASE)
        print(f"x={x:.1f}  printed {t:.3f}  recomputed {tc:.5f}  diff {tc - t:+.5f}")
    print("all six within half a last digit:", fits(BASE))

    # positive control 1: hand value for MAPbI3
    hand = (2.17 + 2.20) / (S2 * (1.19 + 2.20))
    print(f"positive control, hand MAPbI3 t = {hand:.6f}; program {tol(0, BASE):.6f}")
    assert abs(hand - tol(0, BASE)) < 1e-12

    # positive control 2: synthetic table from another radius set must be judged feasible
    synth_R = dict(BASE, MA=2.172, EA=2.742, K=1.62)
    synth = [round(tol(x, synth_R), 3) for x in XS]
    rs = ranges(constraints(BASE, printed=synth))
    print("positive control, synthetic table", synth, "feasible:", rs is not None,
          "and generating set fits:", fits(synth_R, printed=synth))
    assert rs is not None and fits(synth_R, printed=synth)

    print("\n== exact feasible ranges (vertex enumeration, MA/EA/K free in 0-5 A) ==")
    cons = constraints(BASE)
    r = ranges(cons)
    for name, (lo, hi) in zip(("MA", "EA", "K"), r):
        print(f"{name}: [{lo:.5f}, {hi:.5f}]")
    print("x=0 row alone, MA window:", [round(v, 5) for v in r[0]])
    for name, j, val in (("MA=2.17 fixed", 0, 2.17),):
        rr = ranges(cons, fixed={j: val})
        print(name, "-> EA", [round(v, 5) for v in rr[1]], " K", [round(v, 5) for v in rr[2]])
    rr = ranges(cons, fixed={0: 2.17, 1: 2.74})
    print("MA=2.17, EA=2.74 fixed -> K", [round(v, 5) for v in rr[2]])
    rr = ranges(cons, fixed={0: 2.17, 2: 1.64})
    print("MA=2.17, K=1.64 fixed -> EA", [round(v, 5) for v in rr[1]])
    print("K=1.38 fixed, MA/EA free -> feasible:", ranges(cons, fixed={2: 1.38}) is not None)
    print("(2.174, 2.74, 1.58) fits:", fits(dict(BASE, MA=2.174, K=1.58)))

    print("\n== negative controls (each should fail to reproduce the column) ==")
    neg = {
        "(a) Br fraction 3x": ("br3x", BASE),
        "(b) K = 1.38 (CN6)": ("nominal", dict(BASE, K=1.38)),
        "(c) Pb = 1.03 (Travis iodide)": ("nominal", dict(BASE, Pb=1.03)),
        "(d) MA = 2.16 (Travis)": ("nominal", dict(BASE, MA=2.16)),
        "(e) no K, A=(1-x)MA+xEA": ("noK", BASE),
    }
    for name, (model, R) in neg.items():
        ok = fits(R, model)
        ts = [round(tol(x, R, model), 4) for x in XS]
        extra = ""
        if name.startswith(("(a)", "(c)", "(e)")):
            free = ranges(constraints(R, model))
            extra = f"; any MA/EA/K feasible: {free is not None}"
            if free:
                extra += " -> " + ", ".join(f"{n} [{lo:.4f}, {hi:.4f}]"
                                            for n, (lo, hi) in zip(("MA", "EA", "K"), free))
        print(f"{name}: fits={ok}  t={ts}{extra}")

    print("\n== monotonic t, efficiency ordering ==")
    print("t non-decreasing:", T_PRINTED == sorted(T_PRINTED))
    best = max(ROWS, key=lambda q: q[4])
    worst = min(ROWS, key=lambda q: q[4])
    print(f"max eta at x={best[0]} ({best[4]}%), min eta at x={worst[0]} ({worst[4]}%)")
    print("closest to t=1:", max(ROWS, key=lambda q: q[5])[0])

    print("\n== eta vs Jsc*Voc*FF / 100 mW cm-2 ==")
    for x, j, v, ff, eta, _ in ROWS:
        c = j * v * ff
        lo = (j - .05) * (v - .0005) * (ff - .0005)
        hi = (j + .05) * (v + .0005) * (ff + .0005)
        ok = lo <= eta + .005 and eta - .005 <= hi
        print(f"x={x:.1f} product {c:.3f}  interval [{lo:.3f}, {hi:.3f}]  printed {eta}  compatible {ok}")


if __name__ == "__main__":
    main()
