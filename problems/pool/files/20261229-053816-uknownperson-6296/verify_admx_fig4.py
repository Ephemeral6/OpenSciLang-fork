"""Independent vector-path verifier for pool/legacy-d02caa95deff
(ADMX 2018, Phys. Rev. Lett. 120, 151301 — Fig. 4 halo-model coverage).

No local file paths, no PyMuPDF dependency, no bare asserts.
Usage: python verify_admx_fig4.py PhysRevLett.120.151301.pdf
"""
import math
from pathlib import Path
import re
import sys
import zlib
import numpy as np


def mat_mul(m1, m2):
    a1, b1, c1, d1, e1, f1 = m1
    a2, b2, c2, d2, e2, f2 = m2
    return (
        a1 * a2 + c1 * b2, b1 * a2 + d1 * b2,
        a1 * c2 + c1 * d2, b1 * c2 + d1 * d2,
        a1 * e2 + c1 * f2 + e1, b1 * e2 + d1 * f2 + f1,
    )


def apply_pt(m, x, y):
    return (m[0] * x + m[2] * y + m[4], m[1] * x + m[3] * y + m[5])


def main():
    if len(sys.argv) < 2:
        raise SystemExit("Usage: python verify_admx_fig4.py PhysRevLett.120.151301.pdf")
    pdf = Path(sys.argv[1]).read_bytes()
    streams = list(re.finditer(rb"stream\r?\n(.*?)\r?\nendstream", pdf, re.S))
    txt = None
    for m in streams:
        try:
            cand = zlib.decompress(m.group(1)).decode("latin1", errors="ignore")
        except Exception:
            continue
        if "Maxwellian" in cand and ".8 0 0 scn" in cand and "0 0 .8 scn" in cand:
            txt = cand
            break
    if txt is None:
        raise SystemExit("Fig. 4 vector stream not found")

    stack, ctm, cur_f, cur_pts = [], (1, 0, 0, 1, 0, 0), None, []
    red_paths, blue_paths = [], []
    for ln in txt.splitlines():
        s = ln.strip()
        if s == "q":
            stack.append(ctm)
        elif s == "Q" and stack:
            ctm = stack.pop()
        elif s.endswith(" cm"):
            vals = list(map(float, s.split()[:-1]))
            if len(vals) == 6:
                ctm = mat_mul(ctm, tuple(vals))
        elif s.endswith((" scn", " sc", " rg", " g")):
            cur_f = s
        elif s.endswith(" m"):
            p = s.split()
            if len(p) == 3:
                cur_pts = [apply_pt(ctm, float(p[0]), float(p[1]))]
        elif s.endswith(" l"):
            p = s.split()
            if len(p) == 3 and cur_pts:
                cur_pts.append(apply_pt(ctm, float(p[0]), float(p[1])))
        elif s in ("f", "F", "f*"):
            if cur_pts:
                if cur_f == ".8 0 0 scn":
                    red_paths.append(cur_pts)
                elif cur_f == "0 0 .8 scn":
                    blue_paths.append(cur_pts)
                cur_pts = []
        elif s in ("S", "s", "B", "b", "n"):
            cur_pts = []

    red_arr = np.array(max(red_paths, key=len))
    blue_arr = np.array(max(blue_paths, key=len))

    def x_to_f(x):
        return (2.65 + (x - 165.29) / 68.95 * 0.05) / 4.135667696e-3

    def y_to_g(y_pdf):
        return (y_pdf - 159.57) / 10.165

    fg = np.linspace(645.0, 676.0, 2813)
    fg = fg[(fg < 660.16) | (fg > 660.27)]

    def sample(arr):
        fs, gs = x_to_f(arr[:, 0]), y_to_g(arr[:, 1])
        order = np.argsort(fs)
        fs, gs = fs[order], gs[order]
        vf, meds, lows = [], [], []
        for fv in fg:
            i0 = np.searchsorted(fs, fv - 0.0055, "left")
            i1 = np.searchsorted(fs, fv + 0.0055, "right")
            if i1 > i0:
                vf.append(fv)
                meds.append(np.median(gs[i0:i1]))
                lows.append(np.min(gs[i0:i1]))
        return np.array(vf), np.array(meds), np.array(lows)

    rf, rm, rlo = sample(red_arr)
    bf, bm, _ = sample(blue_arr)
    R = np.interp(fg, rf, rm)
    R_lo = np.interp(fg, rf, rlo)
    B = np.interp(fg, bf, bm)
    D = 3.574 * (fg * 4.135667696e-3 / 2.65)
    R_sys = R * math.sqrt(1.0 - 0.13)
    k = math.sqrt(0.45 / 0.63)

    print(f"columns={len(fg)}, DFSZ={D.min():.3f}..{D.max():.3f}")
    for name, arr in [
        ("Maxwellian 0.45", R),
        ("Red polygon lower edge", R_lo),
        ("Maxwellian -13% (Table I)", R_sys),
        ("N-body 0.63", B),
        ("Maxwellian -> 0.63", R * k),
        ("N-body -> 0.45", B / k),
    ]:
        print(f"{name:26s} median={np.median(arr):.2f}  above_DFSZ={np.mean(arr > D) * 100:.1f}%")
    p10, p50, p90 = np.percentile(B / R, [10, 50, 90])
    print(f"B/R p10/p50/p90={p10:.3f}/{p50:.3f}/{p90:.3f}, sqrt(0.45/0.63)={k:.3f}, remainder={p50/k:.3f}")
    above = np.r_[False, R_sys > D, False].astype(int)
    spans = [
        (round(float(fg[s]), 1), round(float(fg[e - 1]), 1))
        for s, e in zip(np.flatnonzero(np.diff(above) == 1), np.flatnonzero(np.diff(above) == -1))
        if fg[e - 1] - fg[s] > 0.5
    ]
    print(f"spans >0.5 MHz where R_sys > DFSZ: {spans}")


if __name__ == "__main__":
    main()
