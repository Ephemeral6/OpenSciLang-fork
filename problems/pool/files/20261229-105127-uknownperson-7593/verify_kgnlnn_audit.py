"""Independent verification of GavinNull's audit (20261226-093644-gavinnull-fc72)
of Wang et al., Hydrol. Earth Syst. Sci. 30, 2973-2994, 2026
(doi:10.5194/hess-30-2973-2026; Zenodo 10408929).

Usage:
  python verify_kgnlnn_audit.py <hess.xml> <f09.png> <case1_1.0day.csv> <stations_dir>

No author or prior-verifier code is imported or executed.
"""
from __future__ import annotations

import csv
import math
import os
import statistics
import sys
import xml.etree.ElementTree as ET

import numpy as np
from PIL import Image


def parse_xml_table(xml_path: str, table_id: str) -> list[list[tuple[str, bool]]]:
    tree = ET.parse(xml_path)
    tw = next(el for el in tree.getroot().iter("table-wrap") if el.attrib.get("id") == table_id)
    local = lambda el: el.tag.rsplit("}", 1)[-1]
    tbody = next(el for el in tw.iter() if local(el) == "tbody")
    rows = []
    for tr in tbody:
        if local(tr) != "row":
            continue
        row = []
        for entry in tr:
            if local(entry) != "entry":
                continue
            txt = "".join(entry.itertext()).strip()
            is_bold = any(local(ch) == "bold" for ch in entry.iter())
            row.append((txt, is_bold))
        rows.append(row)
    return rows


def section_equations() -> None:
    print("=== 1. Attention Ratio Bounds from Eqs. (7)-(14) ===")
    for name, val in [
        ("exp(2/6) [N=6, non-diag j>=1]", math.exp(2.0 / 6.0)),
        ("exp(3/6) [N=6, involving j=0]", math.exp(3.0 / 6.0)),
        ("exp(2/11) [N=11, non-diag j>=1]", math.exp(2.0 / 11.0)),
    ]:
        print(f"  {name}: {val:.4f}")


def section_tables(xml_path: str) -> None:
    print("\n=== 2. HESS XML Tables (T1, T2, T3, TC1) ===")
    t1 = parse_xml_table(xml_path, "T1")
    sand_bad = []
    lon_check = []
    t1_names = []
    for r in t1:
        vals = [c[0] for c in r]
        t1_names.append(vals[1])
        if "Monahans" in vals[1]:
            lon_check.append((vals[1], vals[7], vals[8]))
        # Sand/silt/clay are columns 2, 3, 4
        nums = [float(v) for v in vals[2:5]]
        if abs(sum(nums) - 100.0) > 1e-6:
            sand_bad.append((vals[1], nums, sum(nums)))
    print(f"  Table 1 rows: {len(t1)}, sand+silt+clay != 100: {sand_bad}")
    print(f"  Table 1 Monahans coords: {lon_check}")
    if lon_check:
        # Distance between (lat, +102.81) and (lat, -102.81)
        lat = math.radians(float(lon_check[0][1]))
        dlon = math.radians(2.0 * abs(float(lon_check[0][2])))
        hav = math.cos(lat)**2 * math.sin(dlon / 2.0)**2
        dist_km = 2.0 * 6371.0 * math.asin(math.sqrt(hav))
        print(f"  Great-circle distance between +102.81 and -102.81 at printed lat: {dist_km:.1f} km")

    # Table 2: columns [Depth, KG_1, KG_3, KG_7, SA_1, SA_3, SA_7, LSTMT_1, LSTMT_3, LSTMT_7, LSTMI_1, LSTMI_3, LSTMI_7]
    t2 = parse_xml_table(xml_path, "T2")
    t2_vals = {r[0][0]: [float(c[0]) for c in r[1:]] for r in t2}
    print("  Table 2 (0.20 m) NLNN vs best LSTM:")
    for idx, lead in [(0, "1d"), (1, "3d"), (2, "7d")]:
        v = t2_vals["0.20"]
        kg, sa, lt, li = v[idx], v[3 + idx], v[6 + idx], v[9 + idx]
        best_l = min(lt, li)
        worst_l = max(lt, li)
        print(f"    {lead}: KG={kg:.3f}, SA={sa:.3f}, LSTM_T={lt:.3f}, LSTM_I={li:.3f} | KG/best-1={(kg/best_l-1)*100:.1f}%, SA/best-1={(sa/best_l-1)*100:.1f}%, min(NLNN/LSTM)-1={(min(kg,sa)/worst_l-1)*100:.1f}%")
    print("  Table 2 depth CV (sample std / mean, and pop std / mean):")
    for mname, start in [("KG-NLNN", 0), ("SA-NLNN", 3), ("LSTM_T", 6), ("LSTM_I", 9)]:
        cvs_s, cvs_p = [], []
        for off in range(3):
            col = [t2_vals[d][start + off] for d in ("0.05", "0.10", "0.20", "0.50", "1.00")]
            mu = statistics.mean(col)
            cvs_s.append(statistics.stdev(col) / mu * 100.0)
            cvs_p.append(statistics.pstdev(col) / mu * 100.0)
        print(f"    {mname:8s}: sample=[{min(cvs_s):.2f}%, {max(cvs_s):.2f}%], pop=[{min(cvs_p):.2f}%, {max(cvs_p):.2f}%]")

    # Table C1: 4 models stacked vertically (5 rows each), 17 cols [Depth, 4*(hom, het, 2lay, root)]
    tc1 = parse_xml_table(xml_path, "TC1")
    # Extract rows that start with a depth (0.05, 0.10, 0.20, 0.50, 1.00)
    depths_order = ("0.05", "0.10", "0.20", "0.50", "1.00")
    data_rows = [r for r in tc1 if r[0][0] in depths_order]
    assert len(data_rows) == 20, f"Expected 20 data rows in TC1, got {len(data_rows)}"
    models = ["KG-NLNN", "SA-NLNN", "LSTM_T", "LSTM_I"]
    scenarios = ["hom", "het", "2lay", "root"]
    leads = ["1d", "3d", "7d", "15d"]
    wins = {m: 0 for m in models}
    wins_3715 = {m: 0 for m in models}
    bold_mismatch = []
    tc1_kg_hom_005 = []
    for di, d in enumerate(depths_order):
        for ci in range(16):
            sc = scenarios[ci // 4]
            ld = leads[ci % 4]
            cells = [(models[mi], float(data_rows[mi * 5 + di][1 + ci][0]), data_rows[mi * 5 + di][1 + ci][1]) for mi in range(4)]
            mn = min(c[1] for c in cells)
            winners = [c[0] for c in cells if c[1] == mn]
            bolded = [c[0] for c in cells if c[2]]
            for w in winners:
                wins[w] += 1
                if ld != "1d":
                    wins_3715[w] += 1
            if sorted(winners) != sorted(bolded):
                bold_mismatch.append((d, sc, ld, winners, bolded))
            if d == "0.05" and sc == "hom":
                tc1_kg_hom_005.append(cells[0][1])
    print(f"  Table C1 wins (80 cells): {wins} (LSTM total={wins['LSTM_T']+wins['LSTM_I']}/80)")
    print(f"  Table C1 LSTM_I wins in 3/7/15d (60 cells): {wins_3715['LSTM_I']}/60")
    print(f"  Table C1 bold mismatches ({len(bold_mismatch)}): {bold_mismatch}")

    # Table 3: 0.05 m KG-NLNN vs Table C1 homogeneous 0.05 m KG-NLNN
    t3 = parse_xml_table(xml_path, "T3")
    t3_005 = [float(c[0]) for c in t3[0][1:5]]
    diffs = [(a / b - 1.0) * 100.0 for a, b in zip(t3_005, tc1_kg_hom_005)]
    print(f"  Table 3 (0.05m KG) vs Table C1 hom: {[f'+{x:.1f}%' for x in diffs]}")
    print(f"  Table 3 depths listed: {[r[0][0] for r in t3]}")


def section_van_genuchten_and_ross(csv_path: str) -> None:
    print("\n=== 3. van Genuchten Units & Ross Water Balance ===")
    th_r, th_s, n, l_p = 0.078, 0.43, 1.56, 0.5
    m = 1.0 - 1.0 / n

    def Se(h_abs: float, alpha: float) -> float:
        return (1.0 + (alpha * h_abs) ** n) ** (-m)

    def K_rel(se: float) -> float:
        return (se**l_p) * (1.0 - (1.0 - se ** (1.0 / m)) ** m) ** 2

    se_330_bad = Se(330.0, 3.6)
    se_330_good = Se(330.0, 0.036)
    print(f"  At |h|=330 cm: Se(alpha=3.6)/Se(alpha=0.036) - 1 = {(se_330_bad/se_330_good - 1.0)*100:.2f}%")
    h_half = (2.0 ** (1.0 / m) - 1.0) ** (1.0 / n) / 3.6
    print(f"  Se=0.5 for alpha=3.6 cm^-1 occurs at |h| = {h_half:.2f} cm")

    # Ross homogeneous/case1_1.0day.csv
    with open(csv_path, encoding="utf-8") as f:
        reader = csv.reader(f)
        header = next(reader)
        p_idx = header.index("P")
        et_idx = header.index("et")
        th_idxs = [i for i, h in enumerate(header) if h.isdigit()]
        assert len(th_idxs) == 101
        rows = []
        for row in reader:
            thetas = [float(row[i]) for i in th_idxs]
            P = float(row[p_idx])
            et = float(row[et_idx])
            # Trapezoidal storage over 101 nodes spaced 1 cm = 10 mm
            S_mm = 10.0 * (0.5 * thetas[0] + sum(thetas[1:-1]) + 0.5 * thetas[-1])
            rows.append((S_mm, P, et, thetas[-1]))

    total_P = sum(r[1] for r in rows)
    max_P = max(r[1] for r in rows)
    max_dS = max((rows[i][0] - rows[i - 1][0], i, rows[i][1]) for i in range(1, len(rows)))
    print(f"  Ross rows={len(rows)}, sum(P)={total_P:.1f} mm, max(P)={max_P:.2f} mm")
    print(f"  Max dS: day {max_dS[1]}, dS={max_dS[0]:.2f} mm (P={max_dS[2]:.2f} mm), ratio to 2.5 mm/d = {max_dS[0]/2.5:.1f}x")

    # Dry-day drainage lower bound: q_bot >= -(dS) - et (in mm/d, divide by 10 for cm/d)
    ks_both_dry_end, ks_both_dry_avg = [], []
    ks_day_dry_end, ks_day_dry_avg = [], []
    for i in range(1, len(rows)):
        S_prev, P_prev, _, th_prev = rows[i - 1]
        S_cur, P_cur, et_cur, th_cur = rows[i]
        dS = S_cur - S_prev
        if P_cur == 0.0:
            q_lb = -dS - et_cur  # mm/d
            if q_lb > 0:
                kr_end = K_rel(max(1e-9, (th_cur - th_r) / (th_s - th_r)))
                # Time-average K_rel over linear theta interpolation (200 midpoint samples)
                kr_avg = sum(
                    K_rel(max(1e-9, (th_prev + (k + 0.5) / 200.0 * (th_cur - th_prev) - th_r) / (th_s - th_r)))
                    for k in range(200)
                ) / 200.0
                ks_end = (q_lb / 10.0) / kr_end
                ks_avg = (q_lb / 10.0) / kr_avg
                ks_day_dry_end.append((ks_end, i, q_lb))
                ks_day_dry_avg.append((ks_avg, i, q_lb))
                if P_prev == 0.0 and th_cur > 0.25:
                    ks_both_dry_end.append((ks_end, i, q_lb))
                    ks_both_dry_avg.append((ks_avg, i, q_lb))
    for item in sorted(ks_both_dry_end, reverse=True)[:3]:
        print(f"  Both-dry (th_bot>0.25) day {item[1]}: q_lb={item[2]:.2f} mm/d, Ks_end={item[0]:.2f} cm/d ({item[0]/0.25:.1f}x printed 0.25)")
    for item in sorted(ks_both_dry_avg, reverse=True)[:3]:
        print(f"  Both-dry (th_bot>0.25) day {item[1]}: q_lb={item[2]:.2f} mm/d, Ks_avg={item[0]:.2f} cm/d")
    for dcheck in (138, 283):
        de = [x for x in ks_day_dry_end if x[1] == dcheck]
        da = [x for x in ks_day_dry_avg if x[1] == dcheck]
        if de:
            print(f"  Check day {dcheck}: q_lb={de[0][2]:.2f} mm/d, Ks_end={de[0][0]:.2f} cm/d ({de[0][0]/0.25:.1f}x), Ks_avg={da[0][0]:.2f} cm/d")
    m_end = max(ks_day_dry_end)
    m_avg = max(ks_day_dry_avg)
    print(f"  Any-dry-day max: Ks_end={m_end[0]:.2f} cm/d (day {m_end[1]}), Ks_avg={m_avg[0]:.2f} cm/d (day {m_avg[1]})")


def section_stations(stations_dir: str) -> None:
    print("\n=== 4. 20 Station CSVs: Min-Max Split Audit (6:2:2) ===")
    files = sorted(f for f in os.listdir(stations_dir) if f.endswith(".csv"))
    print(f"  Station CSV count: {len(files)}")
    print(f"  Contains Kenai-29-ENE.csv: {'Kenai-29-ENE.csv' in files}; Spickard.csv: {'Spickard.csv' in files}")

    pooled_vs_train = []
    pooled_vs_trval = []
    per_depth_vs_train = []
    met_vs_train = []

    for fn in files:
        path = os.path.join(stations_dir, fn)
        with open(path, encoding="utf-8") as f:
            reader = csv.reader(f)
            hdr = next(reader)
            sm_cols = [i for i, h in enumerate(hdr) if h.startswith("sm_")]
            met_cols = [i for i, h in enumerate(hdr) if h in ("p", "ta", "SW", "LW", "WS", "RH")]
            assert len(sm_cols) == 5, (fn, sm_cols)
            if fn == "Falkenberg.csv":
                print(f"  Falkenberg sm columns: {[hdr[i] for i in sm_cols]}")
            data = []
            for row in reader:
                vals = []
                for c in row:
                    vals.append(float(c) if c != "" else float("nan"))
                data.append(vals)
        n = len(data)
        tr_end = int(n * 0.6)
        va_end = int(n * 0.8)
        arr = np.array(data, dtype=float)
        # Pooled SM
        sm_tr = arr[:tr_end, sm_cols]
        sm_tv = arr[:va_end, sm_cols]
        sm_te = arr[va_end:, sm_cols]
        tr_min, tr_max = np.nanmin(sm_tr), np.nanmax(sm_tr)
        tv_min, tv_max = np.nanmin(sm_tv), np.nanmax(sm_tv)
        te_min, te_max = np.nanmin(sm_te), np.nanmax(sm_te)
        name = fn[:-4]
        if te_min < tr_min or te_max > tr_max:
            pooled_vs_train.append((name, tr_min * 100, tr_max * 100, te_min * 100, te_max * 100))
        if te_min < tv_min or te_max > tv_max:
            pooled_vs_trval.append((name, tv_min * 100, tv_max * 100, te_min * 100, te_max * 100))
        # Per-depth SM vs train
        dep_flag = False
        for c in sm_cols:
            a, b = arr[:tr_end, c], arr[va_end:, c]
            if not (np.all(np.isnan(a)) or np.all(np.isnan(b))):
                if np.nanmin(b) < np.nanmin(a) or np.nanmax(b) > np.nanmax(a):
                    dep_flag = True
        if dep_flag:
            per_depth_vs_train.append(name)
        # Met vars vs train
        met_flag = False
        for c in met_cols:
            if c >= arr.shape[1]:
                continue
            a, b = arr[:tr_end, c], arr[va_end:, c]
            if not (np.all(np.isnan(a)) or np.all(np.isnan(b))):
                if np.nanmin(b) < np.nanmin(a) or np.nanmax(b) > np.nanmax(a):
                    met_flag = True
        if met_flag:
            met_vs_train.append(name)

    print(f"  Pooled SM test outside TRAIN ({len(pooled_vs_train)}/20):")
    for x in pooled_vs_train:
        print(f"    {x[0]:18s}: train=[{x[1]:.2f}, {x[2]:.2f}]%, test=[{x[3]:.2f}, {x[4]:.2f}]%")
    print(f"  Pooled SM test outside TRAIN+VAL ({len(pooled_vs_trval)}/20):")
    for x in pooled_vs_trval:
        print(f"    {x[0]:18s}: tr+val=[{x[1]:.2f}, {x[2]:.2f}]%, test=[{x[3]:.2f}, {x[4]:.2f}]%")
    print(f"  Per-depth SM test outside TRAIN: {len(per_depth_vs_train)}/20")
    print(f"  Met vars (p,ta,SW,LW,WS,RH, >=1) test outside TRAIN: {len(met_vs_train)}/20")
    # Also check each met var subset raw vs filtering sentinel -999
    for skip_note, subset, filt in [
        ("all 6 met (raw)", ("p", "ta", "SW", "LW", "WS", "RH"), False),
        ("all 6 met (drop -999)", ("p", "ta", "SW", "LW", "WS", "RH"), True),
        ("5 non-p met (drop -999)", ("ta", "SW", "LW", "WS", "RH"), True),
    ]:
        cnt = 0
        for fn in files:
            with open(os.path.join(stations_dir, fn), encoding="utf-8") as f:
                r = csv.reader(f)
                h = next(r)
                rows = [[float(c) if c != "" else float("nan") for c in row] for row in r]
            a = np.array(rows, dtype=float)
            te, tr = int(len(a) * 0.8), int(len(a) * 0.6)
            hit = False
            for col in subset:
                if col in h:
                    ci = h.index(col)
                    x, y = a[:tr, ci].copy(), a[te:, ci].copy()
                    if filt:
                        x[x <= -900.0] = np.nan
                        y[y <= -900.0] = np.nan
                    if not (np.all(np.isnan(x)) or np.all(np.isnan(y))) and (np.nanmin(y) < np.nanmin(x) or np.nanmax(y) > np.nanmax(x)):
                        hit = True
            cnt += int(hit)
        print(f"    {skip_note}: {cnt}/20")


def section_fig9(png_path: str) -> None:
    print("\n=== 5. Fig. 9 (hess-30-2973-2026-f09.png) Pixel Audit ===")
    im = np.array(Image.open(png_path).convert("RGB"), dtype=float)
    H, W, _ = im.shape
    print(f"  Image size: {W} x {H}")
    # Sample pure gridline rows in panel (e) empty white region (x in [1560, 1780])
    sub = im[:, 1560:1780, :]
    gray_strength = 255.0 - sub.mean(axis=2)
    is_grid = (np.ptp(sub, axis=2) < 12) & (gray_strength > 20) & (gray_strength < 160)
    row_score = is_grid.mean(axis=1)
    # Find horizontal gridline clusters near y=235 (RMSE=2) and y=429 (RMSE=1)
    def centroid_near(y0: int) -> float:
        ys = np.arange(y0 - 6, y0 + 7)
        w = row_score[ys]
        return float(np.sum(ys * w) / np.sum(w))

    y2 = centroid_near(235)
    y1 = centroid_near(429)
    px_per_pct = y1 - y2
    print(f"  Gridlines: RMSE=2 at row {y2:.2f}, RMSE=1 at row {y1:.2f} -> {px_per_pct:.2f} px per 1%")

    # Sample legend pure blue (SA-NLNN) and green (KG-NLNN) colors directly from legend x-segments
    def leg_color(x0: int, x1: int) -> np.ndarray:
        sub_l = im[15:55, x0:x1, :]
        px = sub_l[np.ptp(sub_l, axis=2) > 40]
        return np.median(px[np.ptp(px, axis=1) >= np.percentile(np.ptp(px, axis=1), 70)], axis=0)

    c_blue = leg_color(1102, 1189)
    c_green = leg_color(1486, 1572)
    print(f"  Legend blue (SA): {np.round(c_blue, 1)}, green (KG): {np.round(c_green, 1)}")

    # Find panel (e) vertical gridlines (1d, 3d, 7d) directly across x in [1470, 1830]
    pe = im[150:450, 1470:1830, :]
    pe_grid = (np.ptp(pe, axis=2) < 12) & (255.0 - pe.mean(axis=2) > 20) & (255.0 - pe.mean(axis=2) < 160)
    gx = np.where(pe_grid.mean(axis=0) > 0.3)[0] + 1470
    clusters = np.split(gx, np.where(np.diff(gx) > 5)[0] + 1)
    tick_xs = [float(np.mean(c)) for c in clusters if len(c) > 0]
    print(f"  Panel (e) vertical gridline ticks x: {[round(x, 1) for x in tick_xs]}")

    # Table 2 SA-NLNN 1.00m MAE values (1d=0.422, 3d=0.641) mapped to rows
    for label, mae_sa in [("1d", 0.422), ("3d", 0.641)]:
        y_mae = y1 + (1.0 - mae_sa) * px_per_pct
        print(f"  {label}: Table 2 SA-NLNN MAE={mae_sa:.3f}% maps to row {y_mae:.2f}")

    # Linear least-squares unmixing on panel (e) between 1d and 3d ticks
    D = np.stack([255.0 - c_green, 255.0 - c_blue], axis=1)  # (3, 2)

    def measure_col_slice(x_start: int, x_end: int, y_lo: int, y_hi: int) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        patch = im[y_lo:y_hi, x_start:x_end, :]
        is_ro = (patch[:, :, 0] - patch[:, :, 1] > 25)
        is_gr = (np.ptp(patch, axis=2) < 15) & (255.0 - patch.mean(axis=2) > 15)
        Y = (255.0 - patch).reshape(-1, 3).T
        alphas, _, _, _ = np.linalg.lstsq(D, Y, rcond=None)
        ag = np.clip(alphas[0].reshape(y_hi - y_lo, x_end - x_start), 0.0, 1.0)
        ab = np.clip(alphas[1].reshape(y_hi - y_lo, x_end - x_start), 0.0, 1.0)
        ag[is_ro | is_gr] = 0.0
        ab[is_ro | is_gr] = 0.0
        ys = np.arange(y_lo, y_hi)[:, None]
        g_sum = ag.sum(axis=0)
        valid = g_sum > 2.0
        xs = np.arange(x_start, x_end)[valid]
        g_cent = (ag[:, valid] * ys).sum(axis=0) / g_sum[valid]
        below = np.where(ys > g_cent[None, :], ab[:, valid], 0.0).sum(axis=0)
        above = np.where(ys < g_cent[None, :], ab[:, valid], 0.0).sum(axis=0)
        return xs, g_cent, below, above

    # Panel (e) tick_xs = [left_border, 1d, 3d, 7d, right_border]
    x1_tick, x3_tick = tick_xs[1], tick_xs[2]
    # Measure clean segment just right of 1d (excluding vertical tick column itself)
    xs1, gc1, bb1, ba1 = measure_col_slice(int(x1_tick) + 6, int(x1_tick) + 46, 515, 565)
    s1, b1 = np.polyfit(xs1, gc1, 1)
    y_kg_1d = s1 * x1_tick + b1
    rmse_kg_1d = 1.0 - (y_kg_1d - y1) / px_per_pct
    # Measure clean segments flanking 3d
    xs3a, gc3a, bb3a, ba3a = measure_col_slice(int(x3_tick) - 42, int(x3_tick) - 6, 485, 540)
    xs3b, gc3b, bb3b, ba3b = measure_col_slice(int(x3_tick) + 6, int(x3_tick) + 42, 470, 520)
    xs3 = np.concatenate([xs3a, xs3b])
    gc3 = np.concatenate([gc3a, gc3b])
    s3, b3 = np.polyfit(xs3, gc3, 1)
    y_kg_3d = s3 * x3_tick + b3
    rmse_kg_3d = 1.0 - (y_kg_3d - y1) / px_per_pct
    # Also check left side of 3d (inside 1d..3d segment) linearly extrapolated to 3d
    s3l, b3l = np.polyfit(xs3a, gc3a, 1)
    rmse_kg_3d_left = 1.0 - ((s3l * x3_tick + b3l) - y1) / px_per_pct
    print(f"  1d (x={x1_tick:.1f}): KG center={rmse_kg_1d:.4f}% (row {y_kg_1d:.2f}, margin below Table 2 SA 0.422% = {0.422-rmse_kg_1d:+.4f}% / {(y1+(1-0.422)*px_per_pct)-y_kg_1d:+.2f} px), blue below={np.median(bb1):.2f} px, above={np.median(ba1):.2f} px")
    print(f"  3d (x={x3_tick:.1f}): KG center (left-extrap)={rmse_kg_3d_left:.4f}%, (flank)={rmse_kg_3d:.4f}% (row {y_kg_3d:.2f}, margin below Table 2 SA 0.641% = {0.641-rmse_kg_3d:+.4f}% / {(y1+(1-0.641)*px_per_pct)-y_kg_3d:+.2f} px), blue below={np.median(np.concatenate([bb3a, bb3b])):.2f} px, above={np.median(np.concatenate([ba3a, ba3b])):.2f} px")


def main() -> None:
    if len(sys.argv) != 5:
        print("Usage: python verify_kgnlnn_audit.py <hess.xml> <f09.png> <case1_1.0day.csv> <stations_dir>")
        sys.exit(2)
    section_equations()
    section_tables(sys.argv[1])
    section_van_genuchten_and_ross(sys.argv[3])
    section_stations(sys.argv[4])
    section_fig9(sys.argv[2])
    print("\nALL CHECKS COMPLETED")


if __name__ == "__main__":
    main()
