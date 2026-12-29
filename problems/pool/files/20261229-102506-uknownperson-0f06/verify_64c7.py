"""Standalone verification script for 20261226-084241-gavinnull-64c7.

Usage:
    python verify_64c7.py song2025_table1_html.tsv gaia_dr3_live.csv

Data sources:
- Song et al. (2025), Universe 11(11), 358, Table 1 (CC BY 4.0)
- ESA Gaia DR3 archive TAP (CC BY-NC 3.0 IGO; https://www.cosmos.esa.int/web/gaia-users/license)
"""
import csv
import math
import re
import sys


def parse_val_err(s):
    s = s.strip()
    if s in ("-", "", "—"):
        return None, None
    m = re.match(r"^(-?\d+(?:\.(\d+))?)\((\d+)\)$", s)
    if not m:
        raise ValueError(f"Unrecognized format: {s!r}")
    val = float(m.group(1))
    dec = len(m.group(2)) if m.group(2) else 0
    err = int(m.group(3)) * (10.0 ** (-dec))
    return val, err


def d2_2d(da, dd, sa, sd, ga, gd, rho_a, rho_g):
    va = sa * sa + ga * ga
    vd = sd * sd + gd * gd
    cov = rho_a * sa * sd + rho_g * ga * gd
    det = va * vd - cov * cov
    return (vd * da * da - 2.0 * cov * da * dd + va * dd * dd) / det


def main():
    t1_path = sys.argv[1] if len(sys.argv) > 1 else "song2025_table1_html.tsv"
    gaia_path = sys.argv[2] if len(sys.argv) > 2 else "gaia_dr3_live.csv"

    with open(t1_path, "r", encoding="utf-8") as f:
        t1_rows = [ln.strip().split("\t") for ln in f if ln.strip()]

    gaia = {}
    with open(gaia_path, "r", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            gaia[r["source_id"]] = r

    print(f"Loaded {len(t1_rows)} Table 1 rows, {len(gaia)} Gaia DR3 rows.")
    epochs = sorted({g["ref_epoch"] for g in gaia.values()})
    print(f"Gaia ref_epoch values: {epochs}")

    by_name = {r[0]: r for r in t1_rows}

    # 1. J0437-4715 detailed checks
    r = by_name["J0437-4715"]
    g = gaia[r[1]]
    ma_a, sa_a = parse_val_err(r[4])
    md_a, sd_a = parse_val_err(r[5])
    ma_g, sa_g = parse_val_err(r[6])
    md_g, sd_g = parse_val_err(r[7])
    gma, gsa = float(g["pmra"]), float(g["pmra_error"])
    gmd, gsd = float(g["pmdec"]), float(g["pmdec_error"])
    grho = float(g["pmra_pmdec_corr"])

    def zpair(mg_a, sg_a, mg_d, sg_d, sa=sa_a, sd=sd_a, ma=ma_a, md=md_a):
        return (
            (mg_a - ma) / math.hypot(sa, sg_a),
            (mg_d - md) / math.hypot(sd, sg_d),
        )

    print("\n=== J0437-4715 ===")
    print(f"Printed Table 1: A=({ma_a}±{sa_a}, {md_a}±{sd_a}), G=({ma_g}±{sa_g}, {md_g}±{sd_g})")
    print(f"Gaia DR3 {r[1]}: pmra={gma:.6f}±{gsa:.6f}, pmdec={gmd:.6f}±{gsd:.6f}, corr={grho:.6f}")
    print(f"Sigma_delta: printed={math.hypot(sd_a, sd_g):.4f}, DR3={math.hypot(sd_a, gsd):.4f}, diff_dec={md_g - md_a:.4f}")
    print("  All printed:          z_a={:.3f}, z_d={:.3f}".format(*zpair(ma_g, sa_g, md_g, sd_g)))
    print("  DR3 errors only:      z_a={:.3f}, z_d={:.3f}".format(*zpair(ma_g, gsa, md_g, gsd)))
    print("  DR3 values & errors:  z_a={:.3f}, z_d={:.3f}".format(*zpair(gma, gsa, gmd, gsd)))
    print("  DR3 + ATNF 2.6.0 err: z_a={:.3f}, z_d={:.3f}".format(*zpair(gma, gsa, gmd, gsd, 0.0006, 0.0007)))
    print("  Table 1 ATNF err only (dec): {:.2f} sigma".format((md_g - md_a) / sd_a))

    # Rounding intervals ±0.005 for both printed centers, DR3 errors
    za_vals = []
    zd_vals = []
    for da in (-0.005, 0.005):
        for dm in (-0.005, 0.005):
            za_vals.append(((ma_g + dm) - (ma_a + da)) / math.hypot(sa_a, gsa))
            zd_vals.append(((md_g + dm) - (md_a + da)) / math.hypot(sd_a, gsd))
    print(f"  Rounding ±0.005 (DR3 err): z_a=[{min(za_vals):.3f}, {max(za_vals):.3f}], z_d=[{min(zd_vals):.3f}, {max(zd_vals):.3f}]")

    # 2. J1036-4353, J0337+1715, and 2D D^2
    print("\n=== OTHER CITED PULSARS & 2D D^2 ===")
    q9973 = -2.0 * math.log(1.0 - math.erf(3.0 / math.sqrt(2.0)))
    print(f"q = -2 ln(1 - erf(3/sqrt(2))) = {q9973:.4f}")
    for name in ("J0437-4715", "J1036-4353", "J0337+1715"):
        rn = by_name[name]
        gn = gaia[rn[1]]
        a1, sa1 = parse_val_err(rn[4])
        d1, sd1 = parse_val_err(rn[5])
        g1, sg1 = parse_val_err(rn[6])
        h1, sh1 = parse_val_err(rn[7])
        G1, sG1 = float(gn["pmra"]), float(gn["pmra_error"])
        H1, sH1 = float(gn["pmdec"]), float(gn["pmdec_error"])
        rhon = float(gn["pmra_pmdec_corr"])
        zp_a = (g1 - a1) / math.hypot(sa1, sg1)
        zp_d = (h1 - d1) / math.hypot(sd1, sh1)
        zd_a = (G1 - a1) / math.hypot(sa1, sG1)
        zd_d = (H1 - d1) / math.hypot(sd1, sH1)
        d2_0 = d2_2d(G1 - a1, H1 - d1, sa1, sd1, sG1, sH1, 0.0, rhon)
        print(f"{name}: printed G_err=({sg1}, {sh1}), DR3 G_err=({sG1:.4f}, {sH1:.4f}), rho_G={rhon:.4f}")
        print(f"  printed max|z|={max(abs(zp_a), abs(zp_d)):.3f}; DR3 max|z|={max(abs(zd_a), abs(zd_d)):.3f}; D2(rho_A=0)={d2_0:.4f}")
        if name == "J0337+1715":
            d2_98 = d2_2d(G1 - a1, H1 - d1, sa1, sd1, sG1, sH1, 0.98, rhon)
            print(f"  J0337+1715 D2(rho_A=0.98)={d2_98:.4f} (>{q9973:.3f}: {d2_98 > q9973})")

    # 3. Parenthesized Gaia error ratio pattern across all 171 printed Gaia errors
    ratios = []
    near_1 = 0
    low_01 = []
    high_10 = []
    other = []
    for rn in t1_rows:
        gn = gaia[rn[1]]
        for col, field, label in ((3, "parallax_error", "plx"), (6, "pmra_error", "pmra"), (7, "pmdec_error", "pmdec")):
            _, sp = parse_val_err(rn[col])
            if sp is None or not gn[field]:
                continue
            sd = float(gn[field])
            rat = sp / sd
            ratios.append((rn[0], label, sp, sd, rat))
            if 0.5 <= rat <= 2.0:
                near_1 += 1
            elif rat < 0.5:
                low_01.append((rn[0], label, sp, sd, rat))
            elif rat > 2.0 and rat < 5.0:
                other.append((rn[0], label, sp, sd, rat))
            else:
                high_10.append((rn[0], label, sp, sd, rat))

    print(f"\n=== ALL PRINTED GAIA ERROR RATIOS (n={len(ratios)}) ===")
    print(f"Within 2x (0.5..2.0): {near_1}")
    print(f"~0.1x (<0.5): {len(low_01)}, ratio range=[{min(x[4] for x in low_01):.3f}, {max(x[4] for x in low_01):.3f}]")
    print(f"~10x (>=5.0): {len(high_10)}, ratio range=[{min(x[4] for x in high_10):.2f}, {max(x[4] for x in high_10):.2f}]")
    print(f"Other (2.0..5.0): {len(other)} -> {other}")

    # 4. Full-table row-by-row PM check
    both = []
    no_atnf = 0
    no_gaia_pm = []
    pass_printed = 0
    pass_dr3 = 0
    fail_dr3 = []
    for rn in t1_rows:
        gn = gaia[rn[1]]
        a1, sa1 = parse_val_err(rn[4])
        d1, sd1 = parse_val_err(rn[5])
        if a1 is None or d1 is None:
            no_atnf += 1
            if not gn["pmra"] or not gn["pmdec"]:
                no_gaia_pm.append((rn[0], rn[1], gn["parallax"], gn["pmra"]))
            continue
        both.append(rn[0])
        g1, sg1 = parse_val_err(rn[6])
        h1, sh1 = parse_val_err(rn[7])
        G1, sG1 = float(gn["pmra"]), float(gn["pmra_error"])
        H1, sH1 = float(gn["pmdec"]), float(gn["pmdec_error"])
        mp = max(abs((g1 - a1) / math.hypot(sa1, sg1)), abs((h1 - d1) / math.hypot(sd1, sh1)))
        md = max(abs((G1 - a1) / math.hypot(sa1, sG1)), abs((H1 - d1) / math.hypot(sd1, sH1)))
        if mp <= 3.0:
            pass_printed += 1
        if md <= 3.0:
            pass_dr3 += 1
        else:
            fail_dr3.append((rn[0], mp, md))

    print(f"\n=== FULL TABLE PM CHECK ===")
    print(f"Rows with both ATNF & Gaia PM: {len(both)}; without ATNF PM: {no_atnf}")
    print(f"Rows without ATNF PM that also lack Gaia PM/plx: {no_gaia_pm}")
    print(f"Pass |z|<=3 (printed): {pass_printed}/{len(both)}")
    print(f"Pass |z|<=3 (DR3):     {pass_dr3}/{len(both)}")
    print(f"Fail |z|>3 (DR3, n={len(fail_dr3)}):")
    for nm, mp, md in fail_dr3:
        print(f"  {nm}: printed max|z|={mp:.2f}, DR3 max|z|={md:.2f}")


if __name__ == "__main__":
    main()
