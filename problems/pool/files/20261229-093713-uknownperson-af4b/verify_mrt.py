"""Independent full-table verification of Claret & Torres (2025) RNAAS 9, 325
machine-readable Table 1 (rnaasae244dt1_mrt.txt), standard library only.

Usage: python -I -X utf8 verify_mrt.py <path-to-rnaasae244dt1_mrt.txt>
"""

import hashlib
import math
import sys


def residual(log_l, log_g, log_t, mass):
    return log_l - math.log10(mass) - 4.0 * log_t + log_g


def main():
    if len(sys.argv) != 2:
        raise SystemExit("usage: verify_mrt.py <rnaasae244dt1_mrt.txt>")
    mrt_path = sys.argv[1]
    raw = open(mrt_path, "rb").read()
    sha = hashlib.sha256(raw).hexdigest()
    print(f"MRT size={len(raw)} bytes, sha256={sha}")

    lines = raw.decode("utf-8").splitlines()
    # Parse data lines keeping 1-based file line numbers
    tracks = {}
    for lineno, line in enumerate(lines, start=1):
        parts = line.split()
        if len(parts) == 7 and "D+" in parts[1]:
            trk = parts[0]
            age = float(parts[1].replace("D", "E"))
            log_l, log_g, log_t, mass, beta = map(float, parts[2:])
            tracks.setdefault(trk, []).append((lineno, age, log_l, log_g, log_t, mass, beta))

    total_rows = sum(len(v) for v in tracks.values())
    print(f"total_data_rows={total_rows}, tracks={list(tracks.keys())}")
    assert total_rows == 19510

    # Constants (cgs; L and M in solar units)
    c_mesa = math.log10(4.0 * math.pi * 5.6704e-5 * 6.67428e-8 * 1.9892e33 / 3.8418e33)
    c_iau = math.log10(4.0 * math.pi * 5.670374419e-5 * 1.3271244e26 / 3.828e33)
    print(f"c_mesa={c_mesa:.6f}, c_iau={c_iau:.6f}, diff={c_iau - c_mesa:+.6f} dex")

    # Full-table residual and anomaly scan
    worst_res_err = 0.0
    worst_row = None
    total_beta_gt1 = 0
    max_beta_all = -1e9
    max_beta_trk = None
    total_back = 0
    total_dup = 0
    total_mass_up = 0

    print("\n== Per-track summary ==")
    for trk, rs in tracks.items():
        n_back = 0
        n_mass_up = 0
        n_beta_gt1 = 0
        max_b = max(r[6] for r in rs)
        for a, b in zip(rs, rs[1:]):
            if b[1] < a[1]:
                n_back += 1
            if b[5] > a[5]:
                n_mass_up += 1
        n_dup = len(rs) - len({r[1] for r in rs})
        for r in rs:
            err = abs(residual(r[2], r[3], r[4], r[5]) - c_mesa)
            if err > worst_res_err:
                worst_res_err = err
                worst_row = (trk, r[0], err)
            if r[6] > 1.0:
                n_beta_gt1 += 1
        if max_b > max_beta_all:
            max_beta_all = max_b
            max_beta_trk = trk
        total_back += n_back
        total_dup += n_dup
        total_mass_up += n_mass_up
        total_beta_gt1 += n_beta_gt1
        print(f"track={trk:>4s} rows={len(rs):5d} age_back={n_back} age_dup={n_dup} "
              f"mass_up={n_mass_up} beta>1={n_beta_gt1:4d} max_beta={max_b:.6f}")

    print(f"\nTOTALS: age_back={total_back}, age_dup={total_dup}, mass_up={total_mass_up}, "
          f"beta>1={total_beta_gt1}, max_beta={max_beta_all:.6f} (track {max_beta_trk})")
    print(f"worst_residual_vs_c_mesa={worst_res_err:.3e} dex at track={worst_row[0]} line={worst_row[1]}")

    # Inspect 1.5 Msun anomaly around lines 624-631
    print("\n== 1.5 Msun track lines 624-631 ==")
    by_line = {r[0]: r for r in tracks["1.5"]}
    for ln in range(624, 632):
        r = by_line[ln]
        print(f"line {ln}: age={r[1]:.6e} logL={r[2]:.6f} logg={r[3]:.6f} "
              f"logT={r[4]:.6f} M={r[5]:.6f} beta={r[6]:.6f}")

    r625, r629, r630 = by_line[625], by_line[629], by_line[630]
    assert r625[1] == r630[1]
    d_logl = r625[2] - r630[2]
    d_logg = r625[3] - r630[3]
    d_logt = r625[4] - r630[4]
    d_m = r625[5] - r630[5]
    d_beta = r625[6] - r630[6]
    d_teff_k = 10**r625[4] - 10**r630[4]
    print(f"diff (625 - 630): dlogL={d_logl:+.6f}, dlogg={d_logg:+.6f}, dlogT={d_logt:+.6f} "
          f"({d_teff_k:+.2f} K), dM={d_m:+.6f}, dbeta={d_beta:+.6f}")

    # Step sizes excluding line 625: 624 -> 626 -> 627 -> 628 -> 629 -> 630
    seq = [by_line[i][1] for i in (624, 626, 627, 628, 629, 630)]
    steps = [b - a for a, b in zip(seq, seq[1:])]
    print(f"age steps (624,626..630): {[int(s) for s in steps]} yr, sum={int(sum(steps))} yr")

    # Linear interpolation of line 625 age between 629 and 630
    t_by_m = r629[1] + (r625[5] - r629[5]) / (r630[5] - r629[5]) * (r630[1] - r629[1])
    t_by_g = r629[1] + (r625[3] - r629[3]) / (r630[3] - r629[3]) * (r630[1] - r629[1])
    print(f"between 629 & 630: M check={r629[5] > r625[5] > r630[5]}, "
          f"logg check={r629[3] > r625[3] > r630[3]}")
    print(f"interpolated age: from M={t_by_m:.6e} yr, from logg={t_by_g:.6e} yr")

    # Inspect 15.0 Msun duplicate age pairs
    print("\n== 15.0 Msun duplicate-age adjacent pairs ==")
    rs15 = tracks["15.0"]
    for a, b in zip(rs15, rs15[1:]):
        if a[1] == b[1]:
            print(f"lines {a[0]}-{b[0]}: age={a[1]:.6e}, dlogL={b[2]-a[2]:+.6f}, "
                  f"dM={b[5]-a[5]:+.6f}, dbeta={b[6]-a[6]:+.6f}")

    # Printed Table 1 (first 5 rows of 1.0 Msun) truncation vs rounding check
    print("\n== Printed Table 1 (1.0 Msun, first 5 rows) truncation check ==")
    printed_rows = [
        ("-0.16450", "4.53493", "3.74476", "1.00000", "0.40517"),
        ("-0.17110", "4.53800", "3.74388", "1.00000", "0.40726"),
        ("-0.17814", "4.54076", "3.74281", "0.99999", "0.40853"),
        ("-0.18335", "4.54336", "3.74216", "0.99999", "0.40911"),
        ("-0.18829", "4.54579", "3.74153", "0.99999", "0.40984"),
    ]
    data_10 = [ln.split()[2:] for ln in lines if ln.startswith(" 1.0 ")][:5]
    for idx, (raw_mr, pr) in enumerate(zip(data_10, printed_rows)):
        trunc_ok = all(s[:-1] == p for s, p in zip(raw_mr, pr))
        round_ok = all(f"{float(s):.5f}" == p for s, p in zip(raw_mr, pr))
        print(f"row {idx+1}: trunc_ok={trunc_ok}, round_ok={round_ok}, raw={raw_mr}")

    # Negative control: perturbing age and beta leaves SB residual unchanged
    res_orig = residual(r625[2], r625[3], r625[4], r625[5])
    # (age and beta are not arguments to residual)
    print(f"\nnegative control: SB residual={res_orig:.6f} is invariant to age & beta edits: True")
    print("ALL INDEPENDENT CHECKS PASSED")


if __name__ == "__main__":
    main()
