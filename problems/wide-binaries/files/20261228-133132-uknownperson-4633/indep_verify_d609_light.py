#!/usr/bin/env python3
"""Independent lightweight verification of 20261227-022452-gavinnull-d609:
  (a) Chevalier et al. (2023) arXiv:2307.16719 Table 4 polynomial coefficients
      and strict monotonicity P'(g) < 0 on [6, 13.5] via mpmath.iv interval math.
  (b) All 4,727 feasible hex witnesses in d609/decisions.csv verified independently
      using exact Python Fractions (cost <= R^2) and 50-digit mpmath.iv
      (v_min^2 * r < 2 * lambda * V_0 * M), plus negative controls
      (lambda = (1-1e-6)*L and cost scaled to 1.0001*R^2).
  (c) 7-setting count table from decisions.csv and 4 wide-separation witnesses.

Does NOT read or run any Python script from d609 or wide-orbit-feasibility.
Does NOT run branch-and-bound exclusion on the 35 infeasible pairs.
"""
import argparse
import csv
import html
import math
import re
import time
from fractions import Fraction
from pathlib import Path

from mpmath import iv

# Chevalier et al. (2023) arXiv:2307.16719 Table 4 "best fit" coefficients
C0, C1, C2, C3, C4 = 3.129, -1.5406, 0.27513, -0.021661, 0.0005991

# IAU constants
GM_SUN_M3S2 = 1.32712440018e20
AU_M = 1.495978707e11
JULIAN_YR_S = 31557600.0
PC_AU = 648000.0 / math.pi  # 206264.80624709636
D0_AU = PC_AU * 1000.0      # D0 / p_mas = distance in au
K_KMS = AU_M / (JULIAN_YR_S * 1000.0)  # 4.740470463533348 km/s
V0_KM2S2 = (GM_SUN_M3S2 / AU_M) / 1e6  # 887.1281911258... km^2/s^2 * au


def parse_frac(s):
    return Fraction(float(s)) if "x" not in s else Fraction.from_float(float.fromhex(s))


def check_chevalier_table4(html_path):
    print("[1. Chevalier et al. (2023) arXiv:2307.16719 Table 4 & monotonicity]")
    if html_path and Path(html_path).exists():
        raw = Path(html_path).read_text(encoding="utf-8", errors="ignore")
        # Extract Table 4 figure S5.T4 cleanly using LaTeX alttext where present
        m = re.search(r'<figure[^>]*id="S5\.T4"[^>]*>.*?</figure>', raw, re.S)
        if m:
            fig = m.group(0)
            cap_m = re.search(r"<figcaption[^>]*>(.*?)</figcaption>", fig, re.S)
            if cap_m:
                cap = re.sub(r'<annotation[^>]*>.*?</annotation>', '', cap_m.group(1), flags=re.S)
                cap = re.sub(r"<[^>]+>", " ", cap)
                cap = re.sub(r"\s+", " ", html.unescape(cap)).strip()
                print(f"  Table 4 caption: {cap}")
            rows = re.findall(r"<tr[^>]*>(.*?)</tr>", fig, re.S)
            for row in rows:
                cells = re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", row, re.S)
                parsed = []
                for c in cells:
                    alts = re.findall(r'alttext="([^"]*)"', c)
                    if alts:
                        parsed.append(" ".join(alts).strip())
                    else:
                        t = re.sub(r"<[^>]+>", " ", c)
                        parsed.append(re.sub(r"\s+", " ", html.unescape(t)).strip())
                if any(parsed):
                    print("  Row:", " | ".join(parsed))
        else:
            print("  WARNING: figure S5.T4 not found in HTML")
    # Interval monotonicity check P'(g) < 0 on [6, 13.5] split into 4000 subintervals
    iv.dps = 50
    c1, c2, c3, c4 = iv.mpf(str(C1)), iv.mpf(str(C2)), iv.mpf(str(C3)), iv.mpf(str(C4))
    max_dp = -1e100
    n_seg = 4000
    for k in range(n_seg):
        a = iv.mpf(6) + iv.mpf(7.5) * k / n_seg
        b = iv.mpf(6) + iv.mpf(7.5) * (k + 1) / n_seg
        g = iv.mpf([a.a, b.b])
        dp = c1 + 2 * c2 * g + 3 * c3 * g ** 2 + 4 * c4 * g ** 3
        hi = float(dp.b)
        if hi > max_dp:
            max_dp = hi
    print(f"  P'(g) max upper bound on [6, 13.5] ({n_seg} segments, 50-digit iv): {max_dp:.6f} (< 0 strictly monotone!)")
    assert max_dp < 0.0


def cholesky_inv_3x3_frac(sig_p, sig_a, sig_d, r_pa, r_pd, r_ad):
    """Exact 3x3 covariance inverse using Python Fractions for cost check."""
    s = [Fraction(sig_p), Fraction(sig_a), Fraction(sig_d)]
    R = [
        [Fraction(1), Fraction(r_pa), Fraction(r_pd)],
        [Fraction(r_pa), Fraction(1), Fraction(r_ad)],
        [Fraction(r_pd), Fraction(r_ad), Fraction(1)],
    ]
    C = [[s[i] * s[j] * R[i][j] for j in range(3)] for i in range(3)]
    # Exact 3x3 inverse via cofactors
    def det2(a, b, c, d):
        return a * d - b * c
    det = (
        C[0][0] * det2(C[1][1], C[1][2], C[2][1], C[2][2])
        - C[0][1] * det2(C[1][0], C[1][2], C[2][0], C[2][2])
        + C[0][2] * det2(C[1][0], C[1][1], C[2][0], C[2][1])
    )
    assert det > 0
    inv = [[Fraction(0)] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            minor = [
                [C[r][c] for c in range(3) if c != j]
                for r in range(3) if r != i
            ]
            cof = ((-1) ** (i + j)) * det2(minor[0][0], minor[0][1], minor[1][0], minor[1][1])
            inv[j][i] = cof / det
    return inv


def quad_form(inv, dx):
    tot = Fraction(0)
    for i in range(3):
        for j in range(3):
            tot += dx[i] * inv[i][j] * dx[j]
    return tot


def load_sample(path):
    rows = {}
    with open(path, encoding="utf-8") as f:
        for row in csv.DictReader(f):
            rows[int(row["row1"])] = row
    return rows


def vec_norm_iv(v):
    return iv.sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2])


def cross_iv(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def dot_iv(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def sky_basis_iv(ra_deg, dec_deg):
    ra = iv.mpf(ra_deg) * iv.pi / iv.mpf(180)
    dec = iv.mpf(dec_deg) * iv.pi / iv.mpf(180)
    cr, sr = iv.cos(ra), iv.sin(ra)
    cd, sd = iv.cos(dec), iv.sin(dec)
    ell = (cd * cr, cd * sr, sd)
    east = (-sr, cr, iv.mpf(0))
    north = (-sd * cr, -sd * sr, cd)
    return ell, east, north


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("sample_csv")
    ap.add_argument("decisions_csv")
    ap.add_argument("--chevalier-html", default="")
    args = ap.parse_args()

    t0 = time.time()
    print("=== INDEPENDENT LIGHTWEIGHT VERIFICATION: 20261227-022452-gavinnull-d609 ===")
    check_chevalier_table4(args.chevalier_html)

    sample = load_sample(args.sample_csv)
    sample_cols = list(next(iter(sample.values())).keys())
    print(f"\n[2. Count table & decisions.csv audit] loaded {len(sample)} sample rows")
    # Load decisions
    with open(args.decisions_csv, encoding="utf-8") as f:
        dec_rows = list(csv.DictReader(f))
    assert len(dec_rows) == 4762
    settings = ["r3", "r3plus", "r5", "main", "r8", "r8plus", "free"]
    bins = ["250-500", "500-1000", "1000-1500"]
    print("  Infeasible counts (N) by setting and bin:")
    for st in settings:
        bc = [sum(1 for r in dec_rows if r["bin_au"] == b and r[st] == "N") for b in bins]
        print(f"    {st:7s}: {bc[0]:2d} + {bc[1]:2d} + {bc[2]:2d} = {sum(bc):3d}")
    print("  Main-setting infeasible row1 list (35 rows):")
    main_n = [int(r["row1"]) for r in dec_rows if r["main"] == "N"]
    print(f"    count={len(main_n)}: {main_n}")

    # Check 4 wide-separation witnesses against wide-orbit-feasibility lower bounds
    wide_refs = {205511: 870244, 733730: 854453, 911596: 630960, 771672: 356998}
    print("\n[3. Four wide-separation witnesses vs original lower bounds]")
    max_close_r = 0.0
    n_eq_plx = 0
    for r in dec_rows:
        if r["main"] == "Y":
            r1_id = int(r["row1"])
            ws = [float.fromhex(h) for h in r["main_witness_hex_p1_p2_pmra1_pmdec1_pmra2_pmdec2_f1_f2"].split()]
            if ws[0] == ws[1]:
                n_eq_plx += 1
            rr_au = float(r["main_r_au"])
            if r1_id in wide_refs:
                lb = wide_refs[r1_id]
                print(f"  row {r1_id}: r={rr_au:.0f} au > orig lb {lb} au (margin={rr_au - lb:.0f} au, OK={rr_au > lb})")
                assert rr_au > lb
            else:
                max_close_r = max(max_close_r, rr_au)
    print(f"  Equal-parallax witnesses: {n_eq_plx} / 4727, max close r: {max_close_r:.1f} au (ref: 4723, 1497.7 au)")

    # Column lookup helper for sample.csv
    def get_star(sr, i):
        # Discover column prefix style dynamically (1/2 suffix)
        def g(names):
            for nm in names:
                if nm in sr:
                    return sr[nm]
            raise KeyError(f"Missing {names} in {sample_cols}")
        ra = g([f"ra{i}", f"ra_{i}"])
        dec = g([f"dec{i}", f"dec_{i}"])
        plx = g([f"parallax{i}", f"plx{i}"])
        ep = g([f"parallax_error{i}", f"plx_err{i}"])
        ma = g([f"pmra{i}"])
        ea = g([f"pmra_error{i}", f"pmra_err{i}"])
        md = g([f"pmdec{i}"])
        ed = g([f"pmdec_error{i}", f"pmdec_err{i}"])
        rpa = g([f"parallax_pmra_corr{i}", f"plx_pmra_corr{i}"])
        rpd = g([f"parallax_pmdec_corr{i}", f"plx_pmdec_corr{i}"])
        rad = g([f"pmra_pmdec_corr{i}"])
        G = g([f"phot_g_mean_mag{i}", f"G{i}"])
        FoE = g([f"phot_g_mean_flux_over_error{i}", f"flux_over_error{i}"])
        return ra, dec, plx, ep, ma, ea, md, ed, rpa, rpd, rad, G, FoE

    print("\n[4. Independent exact Fraction + 50-digit mpmath.iv verification of ALL 4,727 witnesses]")
    iv.dps = 50
    c0, c1, c2, c3, c4 = (iv.mpf(str(x)) for x in (C0, C1, C2, C3, C4))
    D0 = iv.mpf(648000000) / iv.pi
    K = iv.mpf("149597870700") / (iv.mpf("31557600") * iv.mpf("1000"))
    V0 = (iv.mpf("1.32712440018e20") / iv.mpf("149597870700")) / iv.mpf("1000000")
    lam_main = iv.mpf("1.1")
    V_lim = iv.mpf(50)
    two_lam_V0 = 2 * lam_main * V0

    n_ok = n_cost_fail = n_ineq_fail = n_g_oob = 0
    neg_lam_rejected = neg_cost_rejected = 0
    max_cost = Fraction(0)
    max_L = 0.0
    max_abs_dL = 0.0
    worst_L_info = None
    max_abs_dr = 0.0
    max_rel_dr = 0.0
    worst_r_info = None
    max_close_r_recomp = 0.0
    g_min, g_max = 1e9, -1e9

    for r in dec_rows:
        if r["main"] != "Y":
            continue
        rid = int(r["row1"])
        sr = sample[rid]
        s1 = get_star(sr, 1)
        s2 = get_star(sr, 2)
        ws = [float.fromhex(h) for h in r["main_witness_hex_p1_p2_pmra1_pmdec1_pmra2_pmdec2_f1_f2"].split()]
        p1, p2, ma1, md1, ma2, md2, f1, f2 = ws

        # Exact Fraction cost check
        inv1 = cholesky_inv_3x3_frac(s1[3], s1[5], s1[7], s1[8], s1[9], s1[10])
        inv2 = cholesky_inv_3x3_frac(s2[3], s2[5], s2[7], s2[8], s2[9], s2[10])
        dx1 = [Fraction.from_float(p1) - Fraction(s1[2]), Fraction.from_float(ma1) - Fraction(s1[4]), Fraction.from_float(md1) - Fraction(s1[6])]
        dx2 = [Fraction.from_float(p2) - Fraction(s2[2]), Fraction.from_float(ma2) - Fraction(s2[4]), Fraction.from_float(md2) - Fraction(s2[6])]
        cost = quad_form(inv1, dx1) + quad_form(inv2, dx2) + Fraction.from_float(f1) ** 2 + Fraction.from_float(f2) ** 2
        if cost > max_cost:
            max_cost = cost
        if cost > 25:
            n_cost_fail += 1
        # Negative control 2: explicitly rescale the 8D offset to target cost = 1.0001 * R^2 = 25.0025
        # using exact quadratic scaling s_scale = sqrt(1.0001 * 25 / cost), then recompute exact Fraction cost
        if cost > 0:
            s_bad = Fraction.from_float(math.sqrt(float(Fraction(10001, 10000) * 25 / cost)))
            dx1_bad = [v * s_bad for v in dx1]
            dx2_bad = [v * s_bad for v in dx2]
            cost_bad = quad_form(inv1, dx1_bad) + quad_form(inv2, dx2_bad) + (Fraction.from_float(f1) * s_bad) ** 2 + (Fraction.from_float(f2) * s_bad) ** 2
            if cost_bad > 25:
                neg_cost_rejected += 1

        # 50-digit mpmath.iv strict inequality check
        p1i, p2i = iv.mpf(p1), iv.mpf(p2)
        ma1i, md1i = iv.mpf(ma1), iv.mpf(md1)
        ma2i, md2i = iv.mpf(ma2), iv.mpf(md2)
        f1i, f2i = iv.mpf(f1), iv.mpf(f2)
        l1, e1, n1 = sky_basis_iv(s1[0], s1[1])
        l2, e2, n2 = sky_basis_iv(s2[0], s2[1])
        vt1 = tuple(K * (ma1i * e1[k] + md1i * n1[k]) / p1i for k in range(3))
        vt2 = tuple(K * (ma2i * e2[k] + md2i * n2[k]) / p2i for k in range(3))
        Y = tuple(vt2[k] - vt1[k] for k in range(3))
        dl = tuple(l2[k] - l1[k] for k in range(3))
        dl_norm = vec_norm_iv(dl)
        S = dl_norm / 2
        e_hat = tuple(dl[k] / dl_norm for k in range(3))
        cr = cross_iv(l1, l2)
        cr_norm = vec_norm_iv(cr)
        n_hat = tuple(cr[k] / cr_norm for k in range(3))
        ye = abs(dot_iv(Y, e_hat)) - 2 * S * V_lim
        if ye.b <= 0:
            ye_pos = iv.mpf(0)
        elif ye.a <= 0:
            ye_pos = iv.mpf([0, ye.b])
        else:
            ye_pos = ye
        yn = dot_iv(Y, n_hat)
        vmin2 = ye_pos * ye_pos + yn * yn
        r_au = D0 * iv.sqrt((p1i - p2i) ** 2 / (p1i * p2i) ** 2 + 4 * S * S / (p1i * p2i))

        def mass_iv(G_s, FoE_s, pi, fi):
            g = iv.mpf(G_s) + 5 * iv.log10(pi / 100) - iv.mpf("2.5") * iv.log10(1 + fi / iv.mpf(FoE_s))
            P = c0 + c1 * g + c2 * g ** 2 + c3 * g ** 3 + c4 * g ** 4
            return g, iv.mpf(10) ** P

        g1, m1 = mass_iv(s1[11], s1[12], p1i, f1i)
        g2, m2 = mass_iv(s2[11], s2[12], p2i, f2i)
        g_min = min(g_min, float(g1.a), float(g2.a))
        g_max = max(g_max, float(g1.b), float(g2.b))
        if not (6 <= float(g1.a) and float(g1.b) <= 13.5 and 6 <= float(g2.a) and float(g2.b) <= 13.5):
            n_g_oob += 1
        M = m1 + m2
        lhs = vmin2 * r_au
        rhs = two_lam_V0 * M
        L_iv = lhs / (2 * V0 * M)
        max_L = max(max_L, float(L_iv.b))
        csv_L = float(r["main_L"])
        csv_r = float(r["main_r_au"])
        L_mid = float(L_iv.mid) if hasattr(L_iv, "mid") else (float(L_iv.a) + float(L_iv.b)) / 2.0
        r_mid = float(r_au.mid) if hasattr(r_au, "mid") else (float(r_au.a) + float(r_au.b)) / 2.0
        dL = abs(L_mid - csv_L)
        if dL > max_abs_dL:
            max_abs_dL = dL
            worst_L_info = (rid, L_mid, csv_L)
        dr = abs(r_mid - csv_r)
        if dr > max_abs_dr:
            max_abs_dr = dr
            worst_r_info = (rid, r_mid, csv_r)
        if csv_r > 0:
            max_rel_dr = max(max_rel_dr, dr / csv_r)
        if rid not in wide_refs:
            max_close_r_recomp = max(max_close_r_recomp, r_mid)
        if not (lhs.b < rhs.a):
            n_ineq_fail += 1
        else:
            n_ok += 1
        # Negative control 1: lambda = (1 - 1e-6) * L
        lam_bad = (iv.mpf(1) - iv.mpf("1e-6")) * L_iv
        if lhs.a > (2 * lam_bad * V0 * M).b:
            neg_lam_rejected += 1

    print(f"  Verified witnesses OK:   {n_ok} / 4727")
    print(f"  Exact cost > 25 fails:   {n_cost_fail}, max exact cost = {float(max_cost):.12f} (<=25: {max_cost <= 25})")
    print(f"  Strict iv ineq fails:    {n_ineq_fail}, max L = {max_L:.12f}")
    print(f"  Max close r (recomp):    {max_close_r_recomp:.6f} au (ref: 1497.7 au)")
    print(f"  Max |L - csv.main_L|:    {max_abs_dL:.3e} at row {worst_L_info[0]} (recomp={worst_L_info[1]:.9f}, csv={worst_L_info[2]})")
    print(f"  Max |r - csv.main_r_au|: {max_abs_dr:.3e} au at row {worst_r_info[0]} (recomp={worst_r_info[1]:.6f}, csv={worst_r_info[2]})")
    print(f"  Max rel |r - csv|:       {max_rel_dr:.3e} (CSV rounds main_r_au to 0.1 au / 6 sig figs)")
    print(f"  M_G range across all:    [{g_min:.4f}, {g_max:.4f}] (domain [6, 13.5], oob={n_g_oob})")
    print(f"  Neg control (1-1e-6)*L:  {neg_lam_rejected} / 4727 rejected")
    print(f"  Neg control 1.0001*R^2:  {neg_cost_rejected} / 4727 rejected (rescaled cost > 25)")
    print(f"\nALL DONE in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
