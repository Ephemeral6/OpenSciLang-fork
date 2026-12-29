"""Independent verification script for legacy-4508aae3f680 (Brewin et al., 2021).

Usage:
  python verify_brewin2021.py [--data-dir PATH]

Pure printed-value interval check runs with Python standard library only.
When --data-dir (or BODC_DATA_DIR env var) contains
BODC_data_SST_Kelvin_AMT28_SOD_ISAR_EXPERIMENT.csv (and optionally the degC CSV),
the script reproduces all 36 (eps, delta, N) cells encoded in the record, checks
PAR vs time grouping, Station 15 values, leave-one-out sign flips, exact Fraction
medians without Station 15, and K-vs-degC consistency.
"""

from __future__ import annotations

import argparse
import csv
from fractions import Fraction as F
import hashlib
import os
from pathlib import Path
import statistics

T1 = {
    "CTD": [("0.06", "-0.01", 62), ("0.06", "-0.05", 31), ("0.07", "0.03", 31)],
    "ISAR": [("0.12", "0.09", 57), ("0.13", "0.13", 28), ("0.10", "0.06", 29)],
    "TidbiT": [("0.05", "-0.01", 30), ("0.04", "-0.04", 16), ("0.07", "0.03", 14)],
    "iButton": [("0.06", "-0.01", 31), ("0.05", "-0.05", 16), ("0.07", "0.04", 15)],
}
COLS = [
    ("CTD", "Ship Underway CTD SST [K]"),
    ("ISAR", "ISAR SST [K]"),
    ("TidbiT", "TidbiT v2 SST [K]"),
    ("iButton", "iButton SST [K]"),
]


def printed_bound_check() -> None:
    half = F(1, 200)
    lo = (31 * (F("0.03") - half) - F("1.215")) / 30
    hi = (31 * (F("0.03") + half) - F("1.205")) / 30
    print("== 1. Printed-Values-Only Bound (other 30 noon CTD stations) ==")
    print(f"  exact=[{lo}, {hi}], float=[{float(lo):.6f}, {float(hi):.6f}] K (strictly negative: {hi < 0})")


def bodc_data_check(data_dir: Path) -> None:
    csv_k = data_dir / "BODC_data_SST_Kelvin_AMT28_SOD_ISAR_EXPERIMENT.csv"
    sha_k = hashlib.sha256(csv_k.read_bytes()).hexdigest()
    print("== 2. BODC Kelvin CSV Checksum & Partition Cross-Check ==")
    print(f"  {csv_k.name}: {csv_k.stat().st_size} B, sha256={sha_k}")
    with csv_k.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    print(f"  rows={len(rows)}")
    r15 = rows[14]
    print(
        f"  Station 15: date={r15['Year-Month-Day']} start={r15['Start Time [GMT]']} "
        f"wind={r15['Wind Speed [m/s]']} m/s PAR={r15['Ship Underway PAR [micro-mol/m^2/S]']}"
    )
    noon_time = {i for i, r in enumerate(rows, 1) if int(r["Start Time [GMT]"][:2]) >= 9}
    par_col = "Ship Underway PAR [micro-mol/m^2/S]"
    noon_par = {i for i, r in enumerate(rows, 1) if r[par_col] != "-999" and float(r[par_col]) > 10.0}
    print(f"  noon_time={len(noon_time)}, noon_par={len(noon_par)}, sym_diff={sorted(noon_time ^ noon_par)}")

    print("== 3. All 36 (eps, delta, N) Cells, LOO Sign Flips, and Exact Medians ==")
    half = F(1, 200)
    matched = 0
    for name, col in COLS:
        diff = {
            i: F(r["SMARTFIN SST External [K]"]) - F(r[col])
            for i, r in enumerate(rows, 1)
            if r[col] != "-999" and r["SMARTFIN SST External [K]"] != "-999"
        }
        groups = [("all", set(diff)), ("pre", set(diff) - noon_time), ("noon", set(diff) & noon_time)]
        for (g, ids), (eps_p, del_p, n_p) in zip(groups, T1[name]):
            n = len(ids)
            vals = [diff[i] for i in sorted(ids)]
            eps = sum(abs(v) for v in vals) / n
            s = sum(vals)
            delt = s / n
            ok_n = n == n_p
            ok_e = abs(eps - F(eps_p)) <= half
            ok_d = abs(delt - F(del_p)) <= half
            matched += int(ok_n) + int(ok_e) + int(ok_d)
            pos = sum(v > 0 for v in vals)
            flips = sorted(i for i in ids if (s - diff[i]) * s <= 0)
            print(
                f"  {name:7s} {g:4s}: N={n:2d}({ok_n}) eps={float(eps):.4f}({eps_p}:{ok_e}) "
                f"delta={float(delt):+.4f}({del_p}:{ok_d}) pos={pos:2d}/{n:2d} flips={flips}"
            )
            if g == "noon":
                no15 = sorted(diff[i] for i in ids if i != 15)
                mean_no15 = sum(no15) / len(no15)
                med_no15 = statistics.median(no15)
                print(
                    f"    no-15: mean={float(mean_no15):+.4f} K, median={float(med_no15):+.6f} K ({med_no15}), "
                    f"max_other={float(max(no15)):+.4f} K, stn15={float(diff[15]):+.4f} K, "
                    f"thr={float(diff[15]-s):+.4f} K"
                )
    print(f"  matched_cells={matched}/36")

    csv_c = data_dir / "BODC_data_SST_degC_AMT28_SOD_ISAR_EXPERIMENT.csv"
    if csv_c.exists():
        with csv_c.open(encoding="utf-8-sig", newline="") as f:
            rc = list(csv.DictReader(f))
        max_diff = max(
            abs(
                (float(rows[i]["SMARTFIN SST External [K]"]) - float(rows[i]["Ship Underway CTD SST [K]"]))
                - (float(rc[i]["SMARTFIN SST External [degC]"]) - float(rc[i]["Ship Underway CTD SST [degC]"]))
            )
            for i in range(len(rows))
        )
        print(f"== 4. degC Cross-Check ==\n  max |diff_K - diff_degC| (CTD) = {max_diff:.2e}")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-dir", default=os.environ.get("BODC_DATA_DIR", ""))
    args = parser.parse_args()
    printed_bound_check()
    if args.data_dir:
        dd = Path(args.data_dir)
        if dd.exists():
            bodc_data_check(dd)


if __name__ == "__main__":
    main()
