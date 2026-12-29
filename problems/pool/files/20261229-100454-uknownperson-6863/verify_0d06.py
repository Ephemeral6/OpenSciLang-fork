"""Independent verification of pool/20261226-060834-gavinnull-0d06
(BG 2020 Table 4, Appendix A, AMT 2019 Eqs. 4-7 & 11, and Zenodo 4038399 CSVs).
Does not import or run verify_bd2ed6.py.
Usage:
  python verify_0d06.py [optional_path_to_zenodo_4038399_dir]
"""
import csv, math, os, sys


def check_table4_rounding() -> None:
    rows = [
        ("Dornburg AF", "ECEB", "68.8", "68.5", "-6.2", 1200, -5.95),
        ("Dornburg AF", "ECLC", "35", "31.9", "-11.2", 1037, -10.72),
        ("Dornburg MC", "ECEB", "73.8", "73.8", "2.1", 1152, 1.54),
        ("Dornburg MC", "ECLC", "34.3", "34.3", "1.1", 1030, 1.09),
        ("Forst AF", "ECEB", "58.9", "57", "7.6", 549, 7.64),
        ("Forst AF", "ECLC", "38.5", "36.74", "-2.1", 197, -2.13),
        ("Forst MC", "ECEB", "74.7", "61.9", "18.5", 612, 18.49),
        ("Forst MC", "ECLC", "37.9", "34.5", "5.3", 461, 5.25),
        ("Mariensee AF", "ECEB", "79.8", "65.5", "23.8", 1503, 23.82),
        ("Mariensee MC", "ECEB", "61.1", "59.85", "8.8", 1852, 8.79),
        ("Mariensee MC", "ECLC", "44.6", "43.9", "4.6", 1520, 4.62),
        ("Reiffenhausen AF", "ECEB", "55.4", "55.3", "4.1", 1395, 4.09),
        ("Reiffenhausen AF", "ECLC", "27.8", "23.6", "-2.7", 279, -2.69),
        ("Wendhausen AF", "ECEB", "67.9", "67.5", "4.9", 954, 4.93),
        ("Wendhausen AF", "ECLC", "33.5", "32.7", "-3.1", 586, -3.09),
        ("Wendhausen MC", "ECEB", "73.5", "61.4", "24.1", 792, 24.12),
        ("Wendhausen MC", "ECLC", "57.9", "47", "15.53", 604, 15.53),
    ]
    ulp = lambda s: 0.5 * (10 ** -(len(s.split(".")[1]) if "." in s else 0))
    ok, bad, dil = 0, [], 0
    for s, m, rs, ss, bs, n, d_val in rows:
        r, sd, b = float(rs), float(ss), float(bs)
        er, es, eb = ulp(rs), ulp(ss), ulp(bs)
        lhs_lo, lhs_hi = (r - er) ** 2, (r + er) ** 2
        rhs_lo = ((n - 1) / n) * (sd - es) ** 2 + max(0.0, abs(b) - eb) ** 2
        rhs_hi = ((n - 1) / n) * (sd + es) ** 2 + (abs(b) + eb) ** 2
        if lhs_lo <= rhs_hi and rhs_lo <= lhs_hi:
            ok += 1
        else:
            bad.append(round(r - math.sqrt(((n - 1) / n) * sd * sd + b * b), 2))
        if abs(b - d_val) <= 0.05 + 1e-9:
            dil += 1
    assert ok == 4 and len(bad) == 13 and dil == 14
    assert max(bad) == 10.14
    print(f"[PASS] Table 4: {len(bad)}/17 fail identity (max gap={max(bad):.2f} W m^-2), {dil}/17 match sum(d)/N_tot <= 0.05.")


def check_physics_and_units() -> None:
    # Eq (A15) with exact BG 2020 parameters (z=10, u=2, kappa=0.4, d=0.7h, z0m=0.1h, z0h=0.1*z0m, psi_m=0.9, psi_h=0.4)
    ra = lambda h: (math.log((10 - 0.7 * h) / (0.1 * h)) - 0.9) * (math.log((10 - 0.7 * h) / (0.01 * h)) - 0.4) / 0.32
    r1, r5 = ra(1.0), ra(5.0)
    assert abs(r1 - 73.051) < 0.002 and abs(r5 - 23.244) < 0.002
    a1, b1 = math.log(9.3 / 0.1), math.log(9.3 / 0.01)
    a5, b5 = math.log(6.5 / 0.5), math.log(6.5 / 0.05)
    db = b1 - b5
    max_disc_monic = max(
        ((-db * (a1 + a5) + 0.32 * rv1 - 0.32 * rv5) ** 2
         - 4 * db * (db * a1 * a5 - 0.32 * rv1 * a5 + 0.32 * rv5 * a1)) / (db * db)
        for rv1 in [41.45 + 0.01 * i for i in range(11)]
        for rv5 in [10.25 + 0.01 * j for j in range(11)]
    )
    assert abs(max_disc_monic - (-3.3688)) < 0.001

    # Unit conversion R / (M * R_d)
    r_g = 8.314 / (18.02 * 287.058)       # kg / g
    r_kg = 8.314 / (0.01802 * 287.058)    # dimensionless
    assert abs(r_g * 1000.0 - r_kg) < 1e-12

    # BG A11 vs AMT 11 at 20 C
    T, TK = 20.0, 293.15
    e_bg = 0.6112 * math.exp(17.67 * T / (TK - 29.66))
    e_amt = 0.6112 * math.exp(17.6294 * (TK - 273.16) / (TK - 35.86))
    e_fix = 0.6112 * math.exp(17.2694 * (TK - 273.16) / (TK - 35.86))
    q = 0.622 * e_bg / 101.325
    c_h2ov = q * (8.314 * (101.325 - e_bg)) / (101.325 * 0.01802 * 287.058 * (1 - q))
    assert abs(c_h2ov - 0.02285) < 0.0001
    assert abs((e_amt / e_bg - 1) * 100 - 2.889) < 0.01
    assert abs((e_fix / e_bg - 1) * 100 - 0.051) < 0.01

    # Eq (A13) vs Clausius-Clapeyron
    s_a13 = 0.622 * 2.453e6 * q / (461.5 * TK)
    s_cc = 2.453e6 * (e_bg * 1000.0) / (461.5 * TK * TK)
    assert abs(s_cc / s_a13 - 893.4) < 0.5

    # Invariant residual (Forst MC ECEB/EC)
    res_sq_bad = 74.70 ** 2 - (611 / 612) * 61.90 ** 2 - 18.50 ** 2
    res_sq_ok = 74.70 ** 2 - (611 / 612) * 61.90 ** 2 - 41.90 ** 2
    assert abs(res_sq_bad - 1412.5) < 0.1 and abs(res_sq_ok - (-0.87)) < 0.02
    print(f"[PASS] Physics/units: ra=({r1:.3f},{r5:.3f}) s/m, monic max_disc={max_disc_monic:.4f}, "
          f"C_H2Ov={c_h2ov:.5f}, AMT11={(e_amt/e_bg-1)*100:+.3f}%, CC/A13={s_cc/s_a13:.1f}, "
          f"res_sq=({res_sq_bad:.1f}, {res_sq_ok:.2f}).")


def check_zenodo_dir(zdir: str) -> None:
    checked = 0
    for fn in sorted(os.listdir(zdir)):
        if not fn.endswith(".csv"):
            continue
        with open(os.path.join(zdir, fn), encoding="utf-8", errors="replace") as f:
            sample = f.read(500)
            f.seek(0)
            delim = ";" if sample.count(";") > sample.count(",") else ","
            rows = list(csv.DictReader(f, delimiter=delim))
        for m in ("ECEB", "ECLC"):
            diffs = []
            for r in rows:
                s1, s2 = r["LE_EC"].strip(), r[f"LE_{m}"].strip()
                if s1 in ("", "NA", "NaN", "nan") or s2 in ("", "NA", "NaN", "nan"):
                    continue
                v1, v2 = float(s1), float(s2)
                if not (math.isnan(v1) or math.isnan(v2)):
                    diffs.append(v2 - v1)
            if not diffs:
                continue
            n = len(diffs)
            md = sum(diffs) / n
            sd = math.sqrt(sum((d - md) ** 2 for d in diffs) / (n - 1))
            rmse = math.sqrt(sum(d * d for d in diffs) / n)
            dil = sum(diffs) / len(rows)
            checked += 1
            if "Forst_MC" in fn and m == "ECEB":
                assert n == 612 and abs(rmse - 74.70) < 0.01 and abs(md - 41.90) < 0.01 and abs(dil - 18.49) < 0.01
    assert checked == 17
    print(f"[PASS] Zenodo 4038399 CSVs: independently recomputed all {checked} non-empty site-method pairs.")


if __name__ == "__main__":
    check_table4_rounding()
    check_physics_and_units()
    if len(sys.argv) > 1:
        check_zenodo_dir(sys.argv[1])
    print("ALL INDEPENDENT CHECKS PASSED.")
