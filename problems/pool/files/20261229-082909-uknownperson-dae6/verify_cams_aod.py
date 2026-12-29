#!/usr/bin/env python3
"""Independent pure-stdlib verification for Moustaka et al. (2026),
doi:10.5194/acp-26-18027-2026 (CE1-CE7).

Usage:
  python verify_cams_aod.py [Data_Zenodo_final.zip] [oni.ascii.txt]

Without arguments, runs all exact/analytical checks (CE1-CE3, CE6, CE7).
With paths to the downloaded Zenodo archive and NOAA CPC oni.ascii.txt,
streams the CSVs in low memory and verifies all empirical claims (CE1-CE5, CE7).
"""
import csv
import io
import math
import pathlib
import sys
import zipfile
from collections import defaultdict
from datetime import datetime
from fractions import Fraction as F


def check(cond, msg):
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


def run_analytical():
    print("== Analytical & Witness Checks (CE1-CE3, CE6, CE7) ==")
    # CE1: Eq. (3)
    o_min, m_min = [0.10, 0.30], [0.10, 0.30]
    mo, mm = 0.20, 0.20
    cov = sum((o - mo) * (m - mm) for o, m in zip(o_min, m_min))
    so2 = sum((o - mo) ** 2 for o in o_min)
    sm2 = sum((m - mm) ** 2 for m in m_min)
    r_eq3 = -cov / (math.sqrt(so2) * sm2)
    check(abs(r_eq3 + 1.0 / math.sqrt(0.02)) < 1e-12, "CE1 O=M=[0.1,0.3]")
    r_eq3_glob = -0.84 / (math.sqrt(1657564) * 0.202)
    r_eac4_id = (0.232 ** 2 + 0.202 ** 2 - 0.126 ** 2) / (2 * 0.232 * 0.202)
    r_ctrl_id = (0.232 ** 2 + 0.200 ** 2 - 0.156 ** 2) / (2 * 0.232 * 0.200)
    print(f"  CE1: O=M=[0.1,0.3] Eq3={r_eq3:.6f}; global={r_eq3_glob:.6f}; Fig4b R_EAC4={r_eac4_id:.4f}, R_CTRL={r_ctrl_id:.4f}")

    # CE2: Eq. (9) exact rational witness
    oq, mq = [F(1, 10), F(2, 10)], [F(6, 10), F(7, 10)]
    moq, mmq = sum(oq) / 2, sum(mq) / 2
    sseq = sum((o - m) ** 2 for o, m in zip(oq, mq))
    dwq = sum((abs(o - moq) + abs(m - moq)) ** 2 for o, m in zip(oq, mq))
    d9q = sum((abs(o - moq) + abs(m - mmq)) ** 2 for o, m in zip(oq, mq))
    iw, i9 = 1 - sseq / dwq, 1 - sseq / d9q
    check(iw == F(11, 61) and i9 == F(-24), "CE2 rational witness")
    print(f"  CE2: IOA_Willmott={iw} ({float(iw):.4f}), IOA_Eq9={i9}")

    # CE3: Eq. (13)
    for n in (10, 120, 264):
        vp = F(n * (n - 1) * (2 * n + 5) - n * (n - 1) * (n + 5), 18)
        check(vp == F(n * n * (n - 1), 18), f"CE3 constant N={n}")
    arr = [0, 1, 3, 3, 3, 3, 3, 3, 3, 4, 5, 2]
    s_val = sum((1 if arr[j] > arr[i] else (-1 if arr[j] < arr[i] else 0))
                for i in range(len(arr)) for j in range(i + 1, len(arr)))
    vt12 = F(12 * 11 * 29 - 7 * 6 * 19, 18)
    vp12 = F(12 * 11 * 29 - 7 * 6 * 12, 18)
    pt = math.erfc(abs((s_val - 1) / math.sqrt(float(vt12))) / math.sqrt(2))
    pp = math.erfc(abs((s_val - 1) / math.sqrt(float(vp12))) / math.sqrt(2))
    check(s_val == 27 and vt12 == F(505, 3) and vp12 == F(554, 3), "CE3 S=27")
    check(pt < 0.05 < pp, "CE3 significance flip")
    print(f"  CE3: S={s_val}, Var_true={vt12} (p={pt:.4f}), Var_Eq13={vp12} (p={pp:.4f})")

    # CE6: Table S1 half-ULP bound
    h = 0.005
    bvals = [abs(o * (rb - 1)) for o in (0.18 - h, 0.18 + h) for rb in (0.81 - h, 0.81 + h)]
    corners = [math.sqrt(b * b + so * so + sm * sm - 2 * r * so * sm)
               for so in (0.12 - h, 0.12 + h) for sm in (0.12 - h, 0.12 + h)
               for r in (0.63 - h, 0.63 + h) for b in (min(bvals), max(bvals))]
    check(max(corners) < 0.115, "CE6 0.12 impossible")
    print(f"  CE6: EME CTRL RMSE half-ULP box [{min(corners):.4f}, {max(corners):.4f}] (< 0.115)")

    # CE7: 3-month running mean jump identity
    req_jump = 3 * (F(5, 10) - F(-12, 10))
    check(req_jump == F(51, 10), "CE7 +5.1 C jump")
    print(f"  CE7: required Feb-Nov SST anomaly jump = +{float(req_jump):.1f} C")

    # Fig. 4a bins passing control
    bins = [770073, 432399, 186923, 96707, 56441, 34895, 21803, 14518, 10252, 33553]
    check(sum(bins) == 1657564, "Fig. 4a bin sum")
    print(f"  Fig. 4a bins sum = {sum(bins)} (0-0.2 share = {100*(bins[0]+bins[1])/sum(bins):.2f}%)")


def run_zenodo(zip_path):
    print(f"\n== Zenodo Archive Checks ({pathlib.Path(zip_path).name}) ==")
    target = {"Arica", "Mauna_Loa", "Mexico_City", "Issyk-Kul", "ICIPE-Mbita", "Ilorin"}
    counts = defaultdict(int)
    rows = defaultdict(list)
    n_all = n_nv = 0
    so = sm = so_nv = sm_nv = 0.0
    first_s = last_s = None
    csv_rel = "Data_Zenodo/EAC4_vs_AERONET_AOD/EAC4_vs_AERONET_AOD.csv"

    with zipfile.ZipFile(zip_path) as zf:
        with zf.open(csv_rel) as raw:
            for r in csv.DictReader(io.TextIOWrapper(raw, encoding="utf-8-sig", newline="")):
                n_all += 1
                s = r["AERONET_Site"]
                o, m = float(r["AOD_550nm"]), float(r["aod550_mean"])
                if first_s is None:
                    first_s = s
                last_s = s
                counts[s] += 1
                so += o
                sm += m
                if s not in ("Mauna_Loa", "Mexico_City"):
                    n_nv += 1
                    so_nv += o
                    sm_nv += m
                if s in target:
                    rows[s].append((r["datetime"], o, m) if s == "Ilorin" else (o, m))

    check(n_all + 1 == 2 ** 20, "Exact Excel 2^20 line count")
    check(counts["Mauna_Loa"] == 21793 and counts["Mexico_City"] == 9148, "Volcanic counts")
    print(f"  CE4: rows={n_all} (+1 header = {n_all+1}), sites={len(counts)} ({first_s}..{last_s}, Murcia={counts['Murcia']}), valid={n_nv}")

    mo, mm = so / n_all, sm / n_all
    mo_nv, mm_nv = so_nv / n_nv, sm_nv / n_nv
    so2 = sm2 = cov = sse = so2_n = sm2_n = cov_n = sse_n = 0.0
    with zipfile.ZipFile(zip_path) as zf:
        with zf.open(csv_rel) as raw:
            for r in csv.DictReader(io.TextIOWrapper(raw, encoding="utf-8-sig", newline="")):
                s = r["AERONET_Site"]
                o, m = float(r["AOD_550nm"]), float(r["aod550_mean"])
                so2 += (o - mo) ** 2
                sm2 += (m - mm) ** 2
                cov += (o - mo) * (m - mm)
                sse += (o - m) ** 2
                if s not in ("Mauna_Loa", "Mexico_City"):
                    so2_n += (o - mo_nv) ** 2
                    sm2_n += (m - mm_nv) ** 2
                    cov_n += (o - mo_nv) * (m - mm_nv)
                    sse_n += (o - m) ** 2
    print(f"  CE4 global ALL: R={cov/math.sqrt(so2*sm2):.4f}, RMSE={math.sqrt(sse/n_all):.4f}, RMB={mm/mo:.4f}")
    print(f"  CE4 global NO-VOLC: R={cov_n/math.sqrt(so2_n*sm2_n):.4f}, RMSE={math.sqrt(sse_n/n_nv):.4f}, RMB={mm_nv/mo_nv:.4f}")

    for name in ("Arica", "Mauna_Loa", "Mexico_City", "Issyk-Kul", "ICIPE-Mbita"):
        ps = rows[name]
        n = len(ps)
        m_o = sum(o for o, _ in ps) / n
        m_m = sum(m for _, m in ps) / n
        s_se = sum((o - m) ** 2 for o, m in ps)
        d_w = sum((abs(o - m_o) + abs(m - m_o)) ** 2 for o, m in ps)
        d_9 = sum((abs(o - m_o) + abs(m - m_m)) ** 2 for o, m in ps)
        print(f"  Site {name}: N={n}, RMB={m_m/m_o:.4f}, IOA_W={1-s_se/d_w:+.4f}, IOA_Eq9={1-s_se/d_9:+.4f}")

    by_ym = defaultdict(list)
    for dt_str, o, _ in rows["Ilorin"]:
        dt = datetime.strptime(dt_str, "%m/%d/%Y %H:%M")
        by_ym[(dt.year, dt.month)].append(o)
    mo_map = {ym: sum(v) / len(v) for ym, v in by_ym.items()}
    clim = defaultdict(list)
    for (_, mth), val in mo_map.items():
        clim[mth].append(val)
    cmean = {mth: sum(v) / len(v) for mth, v in clim.items()}
    pts = sorted([(y + (mth - 1) / 12.0, val - cmean[mth]) for (y, mth), val in mo_map.items()])
    mx = sum(x for x, _ in pts) / len(pts)
    my = sum(y for _, y in pts) / len(pts)
    ols = sum((x - mx) * (y - my) for x, y in pts) / sum((x - mx) ** 2 for x, _ in pts)
    sl = sorted((pts[j][1] - pts[i][1]) / (pts[j][0] - pts[i][0]) for i in range(len(pts)) for j in range(i + 1, len(pts)))
    sen = sl[len(sl) // 2] if len(sl) % 2 else 0.5 * (sl[len(sl) // 2 - 1] + sl[len(sl) // 2])
    print(f"  CE5 Ilorin AERONET (n={len(pts)}): Sen={sen:.6f}/yr, OLS={ols:.6f}/yr")

    with zipfile.ZipFile(zip_path) as zf:
        with zf.open("Data_Zenodo/EAC4_vs_AERONET_trends/EAC4_versus_AERONET_trends.csv") as raw:
            tr = list(csv.DictReader(io.TextIOWrapper(raw, encoding="utf-8-sig", newline="")))
    m05 = sum(((float(r["p_value_cams"]) < 0.05) != (r["is_significant_cams"].strip().lower() == "yes")) +
              ((float(r["p_value_aeronet"]) < 0.05) != (r["is_significant_aeronet"].strip().lower() == "yes")) for r in tr)
    m10 = sum(((float(r["p_value_cams"]) < 0.10) != (r["is_significant_cams"].strip().lower() == "yes")) +
              ((float(r["p_value_aeronet"]) < 0.10) != (r["is_significant_aeronet"].strip().lower() == "yes")) for r in tr)
    b1 = sum(1 for r in tr if float(r["trend_per_year_cams"]) < 0 and float(r["trend_per_year_aeronet"]) < 0)
    a2 = sum(1 for r in tr if float(r["trend_per_year_cams"]) > 0 and float(r["trend_per_year_aeronet"]) > 0)
    check(m05 == 17 and m10 == 0, "CE5 threshold mismatches")
    print(f"  CE5 trends ({len(tr)} sites): mismatch p<0.05={m05}, p<0.10={m10}, B1={b1}, A2={a2}")

    sp = {k: f"Data_Zenodo/Monthly_Regional_AOD/{k}550_monthly_by_region_2003_2024.csv"
          for k in ("aod", "duaod", "ssaod", "omaod", "bcaod", "suaod")}
    with zipfile.ZipFile(zip_path) as zf:
        tbl = {k: list(csv.DictReader(io.TextIOWrapper(zf.open(p), encoding="utf-8-sig", newline="")))
               for k, p in sp.items()}
    dt_col = list(tbl["aod"][0].keys())[0]
    regs = [c for c in tbl["aod"][0].keys() if c != dt_col]
    max_err = max(
        abs(float(tbl["aod"][i][c]) - sum(float(tbl[k][i][c]) for k in ("duaod", "ssaod", "omaod", "bcaod", "suaod")))
        for i in range(len(tbl["aod"])) for c in regs
    )
    print(f"  CE7 closure ({len(tbl['aod'])}x{len(regs)} cells): max_err={max_err:.3e}")
    for r in tbl["aod"]:
        if r[dt_col] in ("2020-01-01", "2020-02-01"):
            print(f"  CE7 SPO {r[dt_col]}: {float(r['SPO']):.6f}")


def run_oni(oni_path):
    print(f"\n== NOAA ONI Check ({pathlib.Path(oni_path).name}) ==")
    for ln in pathlib.Path(oni_path).read_text("utf-8").splitlines():
        p = ln.split()
        if len(p) >= 4 and p[1] in ("2019", "2020") and p[0] in ("OND", "NDJ", "DJF", "JFM"):
            print(f"  {ln.strip()}")


if __name__ == "__main__":
    run_analytical()
    if len(sys.argv) >= 2:
        run_zenodo(sys.argv[1])
    if len(sys.argv) >= 3:
        run_oni(sys.argv[2])
    print("ALL CHECKS PASSED")
