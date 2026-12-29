"""Independent pure-stdlib verifier for pool/legacy-6b2385b56a30
(Roberts, Narita & Escoubet 2018, Ann. Geophys. 36, 527-539).

No local file paths, no third-party dependencies, no bare asserts.
Usage:
  python verify_roberts2018.py
  python verify_roberts2018.py --pdf angeo-36-527-2018.pdf
"""
import argparse
from fractions import Fraction
import math
from pathlib import Path
import re
import zlib

MU0 = 4.0 * math.pi * 1e-7
KB = 1.380649e-23
MP = 1.67262192369e-27
QE = 1.602176634e-19


def pearson(xs, ys):
    mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / math.sqrt(
        sum((x - mx) ** 2 for x in xs) * sum((y - my) ** 2 for y in ys)
    )


def ranks(xs):
    s = sorted(xs)
    return [s.index(x) + 1 for x in xs]


def mat_mul(m1, m2):
    a1, b1, c1, d1, e1, f1 = m1
    a2, b2, c2, d2, e2, f2 = m2
    return (
        a1 * a2 + c1 * b2, b1 * a2 + d1 * b2,
        a1 * c2 + c1 * d2, b1 * c2 + d1 * d2,
        a1 * e2 + c1 * f2 + e1, b1 * e2 + d1 * f2 + f1,
    )


def extract_fig2_vectors(pdf_path):
    pdf = Path(pdf_path).read_bytes()
    streams = list(re.finditer(rb"stream\r?\n(.*?)\r?\nendstream", pdf, re.S))
    txt = None
    for m in streams:
        try:
            cand = zlib.decompress(m.group(1)).decode("latin1", errors="ignore")
        except Exception:
            continue
        if "0.7451 0.7451 0.7451 SC" in cand and "0 1 0 SC" in cand and "1 0 0 SC" in cand:
            txt = cand
            break
    if txt is None:
        print("[PDF] Fig. 2 vector stream not found")
        return
    stack, ctm, cur_color, cur_pt = [], (1, 0, 0, 1, 0, 0), None, None
    markers = []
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
        elif re.search(r"\b(rg|RG|sc|SC|scn|SCN|k|K|g|G)\b$", s):
            cur_color = s
        elif s.endswith(" m"):
            x, y = map(float, s.split()[:2])
            cur_pt = (ctm[0] * x + ctm[2] * y + ctm[4], ctm[1] * x + ctm[3] * y + ctm[5])
        elif s.endswith(" l") and cur_pt:
            x, y = map(float, s.split()[:2])
            if abs(x + 1.64) < 0.01 and abs(y + 1.64) < 0.01:
                cx = ctm[0] * (-0.82) + ctm[2] * (-0.82) + ctm[4]
                cy = ctm[1] * (-0.82) + ctm[3] * (-0.82) + ctm[5]
                markers.append((cur_color, cx, cy))
        elif s in ("S", "s", "f", "F", "f*", "B", "b", "n"):
            cur_pt = None
    col_map = {"0 0 0 scn": "ne", "0 0 0 SC": "ne", "1 0 0 SC": "|B|", "0 0 1 SC": "Bvec"}
    xa0, xa1 = 239.018, 382.547
    ya_iso, ya_top = 625.743, 711.266
    yb_iso, yb_top = 481.384, 566.906
    print("[PDF Fig. 2a] (beta, A):")
    for c, x, y in sorted([t for t in markers if t[2] > 590], key=lambda t: (round(t[1], 1), t[0])):
        beta = 10.0 ** (math.log10(0.05) + (math.log10(10.0) - math.log10(0.05)) * (x - xa0) / (xa1 - xa0))
        a_val = 10.0 ** ((y - ya_iso) / (ya_top - ya_iso))
        print(f"  {col_map.get(c, c):4s}: beta={beta:.4f}, A={a_val:.4f}")
    print("[PDF Fig. 2b] (Vsw, A):")
    for c, x, y in sorted([t for t in markers if t[2] <= 590], key=lambda t: (round(t[1], 1), t[0])):
        vsw = 300.0 + 400.0 * (x - xa0) / (xa1 - xa0)
        a_val = 10.0 ** ((y - yb_iso) / (yb_top - yb_iso))
        print(f"  {col_map.get(c, c):4s}: Vsw={vsw:.2f}, A={a_val:.4f}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pdf", help="Optional path to angeo-36-527-2018.pdf for Fig. 2 vector extraction")
    args = ap.parse_args()

    # 1. Eq. (2) mathematical counterexamples
    den_lin = sum(Fraction(kp, 1 + kp * kp + kr * kr) for kp in range(-3, 4) for kr in (1, 2, 3))
    den_q = sum(Fraction(kp * kp, 1 + kp * kp + kr * kr) for kp in range(-3, 4) for kr in (1, 2, 3))
    print(f"[Eq2.a] Hermitian full-k: den_lin={den_lin}, den_quad={float(den_q):.4f}")

    n_th = 2000
    dth = (0.5 * math.pi) / n_th
    a_3d_lin = sum(math.sin((i + 0.5) * dth) ** 2 for i in range(n_th)) / sum(
        math.cos((i + 0.5) * dth) * math.sin((i + 0.5) * dth) for i in range(n_th)
    )
    a_3d_q = sum(math.sin((i + 0.5) * dth) ** 3 for i in range(n_th)) / sum(
        math.cos((i + 0.5) * dth) ** 2 * math.sin((i + 0.5) * dth) for i in range(n_th)
    )
    print(f"[Eq2.b] 3D iso: linear={a_3d_lin:.6f} (pi/2={math.pi/2:.6f}), quad={a_3d_q:.6f} (exact 2)")

    betas = [0.5500, 0.7800, 1.5429, 2.5196]
    print("[Eq2.c] Comisel quad vs sqrt:", [(b, round(2.035 * b ** -0.295, 3), round(math.sqrt(2.035 * b ** -0.295), 3)) for b in betas])

    # 2. Cutoff, Doppler, Table 1 rounding bounds, and 1/(rho_i+d_i)
    rows = [
        ("I1", 23 * 60 + 0, 23 * 60 + 24, 385, 0.55, 8.94, 10.1, 0.15, 71.99, 48.98, 120.97),
        ("I2", 4 * 60 + 10, 4 * 60 + 34, 655, 0.75, 9.58, 2.8, 0.79, 135.98, 128.01, 263.98),
        ("I3", 18 * 60 + 52, 18 * 60 + 24, 369, 1.54, 4.00, 5.9, 0.12, 93.95, 110.27, 204.24),
        ("I4", 18 * 60 + 52, 19 * 60 + 15, 601, 2.78, 4.75, 3.3, 0.44, 124.97, 194.00, 319.01),
    ]
    for iid, t0, t1, vt1, bt1, b_nt, n_cc, t_mk, f3_di, f3_rho, f3_blk in rows:
        di_km = math.sqrt(MP / (MU0 * n_cc * 1e6 * QE * QE)) / 1e3
        kmax_di = (math.pi / 200.0) * di_km
        f_max = vt1 / 400.0
        f_min = f_max / 25.0
        def bp(bv, nv, tv):
            return 2.0 * MU0 * (nv * 1e6) * KB * (tv * 1e6) / ((bv * 1e-9) ** 2)
        bn = bp(b_nt, n_cc, t_mk)
        blo = bp(b_nt + 0.005, n_cc - 0.05, t_mk - 0.005)
        bhi = bp(b_nt - 0.005, n_cc + 0.05, t_mk + 0.005)
        ratio_sum = (1.0 / f3_rho + 1.0 / f3_di) / (1.0 / (f3_rho + f3_di))
        print(f"[{iid}] dur={t1-t0:+d}m | d_i={di_km:.2f} km | kmax*d_i={kmax_di:.4f} | f=[{f_min:.3f},{f_max:.3f}] Hz | beta_p={bn:.4f} [{blo:.4f},{bhi:.4f}] ({(bn/bt1-1)*100:+.1f}%) | sum_ratio={ratio_sum:.2f}x")
    print(f"[I1] missing [0,1.4]^2 area at 1.1992: {(1.0 - (1.1992 / 1.4) ** 2) * 100:.1f}%")

    # 3. Fig. 2a correlations and Fig. 3 slopes
    vsw = [385.00, 654.99, 369.00, 603.00]
    a_data = {
        "ne":   ([2.3575, 1.3357, 2.2484, 1.1732], [0.0471, 0.0134, 0.0226, 0.0235]),
        "|B|":  ([1.3748, 1.9531, 1.2646, 1.9765], [0.0275, 0.0196, 0.0126, 0.0395]),
        "Bvec": ([3.3611, 1.8747, 1.8392, 1.4657], [0.0671, 0.0188, 0.0184, 0.0293]),
    }
    in_band = sum(1 for ys, _ in a_data.values() for y in ys if 1.0 < y < math.pi / 2.0)
    print(f"[Fig2] points in (1, pi/2): {in_band}/12")
    for k, (ys, es) in a_data.items():
        jump = (ys[2] / ys[1] - 1.0) * 100.0
        zj = (ys[2] - ys[1]) / math.hypot(es[2], es[1])
        sl = (ys[2] / ys[0] - 1.0) * 100.0
        zs = (ys[2] - ys[0]) / math.hypot(es[2], es[0])
        fa = (ys[3] / ys[1] - 1.0) * 100.0
        zf = (ys[3] - ys[1]) / math.hypot(es[3], es[1])
        print(f"  {k:4s}: I2->I3={jump:+.1f}% (z={zj:+.1f}), r(b)={pearson(betas, ys):+.3f}, rho(b)={pearson(ranks(betas), ranks(ys)):+.2f}, r(V)={pearson(vsw, ys):+.3f}, slow={sl:+.1f}% (z={zs:+.1f}), fast={fa:+.1f}% (z={zf:+.1f})")

    slopes = [
        ("3a", (-1.07, -1.39), (-1.55, -2.26)), ("3b", (-1.15, -1.19), (-1.59, -2.01)),
        ("3c", (-1.50, -2.58), (-1.83, -2.20)), ("3d", (-1.11, -1.11), (-1.54, -2.06)),
        ("3e", (-1.54, -2.02), (-2.32, -2.77)), ("3f", (-1.94, -2.23), (-2.84, -3.22)),
        ("3g", (-1.11, -1.31), (-1.63, -2.55)), ("3h", (-1.07, -1.26), (-1.44, -1.74)),
        ("3i", (-1.10, -1.57), (-1.74, -2.14)), ("3j", (-1.24, -1.36), (-2.09, -2.03)),
        ("3k", (-1.30, -1.35), (-2.36, -2.92)), ("3l", (-1.66, -1.81), (-2.86, -2.46)),
    ]
    viol = [(p, "in", a, b) for p, (a, b), _ in slopes if not abs(b) > abs(a)] + [
        (p, "kin", a, b) for p, _, (a, b) in slopes if not abs(b) > abs(a)
    ]
    flat = [(p, a, b) for p, (_, a), (_, b) in slopes if abs(b) < abs(a)]
    print(f"[Fig3] non-steeper={viol}, flattening={flat}")

    if args.pdf:
        extract_fig2_vectors(args.pdf)


if __name__ == "__main__":
    main()
