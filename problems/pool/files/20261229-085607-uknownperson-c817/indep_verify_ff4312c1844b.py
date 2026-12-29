#!/usr/bin/env python3
"""Independent verification for pool/legacy-ff4312c1844b (Wang et al. HESS 30, 2973-2994, 2026).

Parses Tables 1, 2, A1, A2, and C1 directly from the live Copernicus JATS XML
(hess-30-2973-2026.xml) and checks:
  [1] Table 1: 20 soil-texture triples sum to 100% and Monahans-6-ENE Lon +102.81 vs -102.81 distance.
  [2] Eqs. (7) & (13): off-diagonal weight ratio upper bounds exp(2/6) and exp(2/11).
  [3] Table 2: depth-flattening CVs for KG-NLNN, SA-NLNN, and LSTM baselines; 0.20 m comparison.
  [4] Table A1 & A2: van Genuchten alpha 100x unit error (3.6 cm^-1 vs 0.036 cm^-1) field-capacity
      storage loss at h = -330 cm and half-drainage suction, plus Table A2 mean Ks.
  [5] Table C1 (80 synthetic cells): per-model winner counts (LSTM vs KG-NLNN vs SA-NLNN),
      plus LSTM_I share over 3d/7d/15d horizons (60 cells).
"""

import math
import pathlib
import re
import numpy as np

XML_PATH = pathlib.Path(__file__).with_name("hess-30-2973-2026.xml")


def clean(s: str) -> str:
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", s)).strip()


def parse_tables(raw: str) -> list[list[list[str]]]:
    tables = []
    for m in re.finditer(r"<oasis:table[^>]*>.*?</oasis:table>", raw, flags=re.S):
        rows = []
        for rm in re.finditer(r"<oasis:row[^>]*>(.*?)</oasis:row>", m.group(0), flags=re.S):
            cells = [clean(c) for c in re.findall(r"<oasis:entry[^>]*>(.*?)</oasis:entry>", rm.group(1), flags=re.S)]
            rows.append(cells)
        tables.append(rows)
    return tables


def haversine_km(lat1, lon1, lat2, lon2) -> float:
    R = 6371.0
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dp = math.radians(lat2 - lat1)
    dl = math.radians(lon2 - lon1)
    a = math.sin(dp / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2) ** 2
    return 2.0 * R * math.asin(math.sqrt(a))


def vg_theta(h_cm: float, tr: float, ts: float, alpha_cm: float, n: float) -> float:
    m = 1.0 - 1.0 / n
    return tr + (ts - tr) / ((1.0 + (alpha_cm * abs(h_cm)) ** n) ** m)


def main() -> None:
    if XML_PATH.exists():
        raw = XML_PATH.read_text(encoding="utf-8", errors="replace")
    else:
        raw = pathlib.Path("hess-30-2973-2026.xml").read_text(encoding="utf-8", errors="replace")
    tables = parse_tables(raw)
    print(f"Parsed {len(tables)} oasis tables from hess-30-2973-2026.xml")

    print("\n[1] Table 1 texture sums & Monahans-6-ENE sign flip")
    t1 = tables[0]
    bad_sum = 0
    n_sites = 0
    for row in t1[1:]:
        if len(row) >= 9 and row[0].isdigit():
            n_sites += 1
            tot = int(row[2]) + int(row[3]) + int(row[4])
            if tot != 100:
                bad_sum += 1
            if "Monahans" in row[1]:
                lat = float(row[7].replace(" ", ""))
                lon_pr = float(row[8].replace(" ", ""))
                dist = haversine_km(lat, lon_pr, lat, -lon_pr)
                print(f"  Monahans-6-ENE: lat={lat}, printed_lon={lon_pr}, sign-flip dist={dist:.1f} km")
    print(f"  sites={n_sites}, non-100 texture sums={bad_sum}")
    assert n_sites == 20 and bad_sum == 0

    print("\n[2] Eqs. (7) & (13) tanh + 1/N weight-ratio upper bounds")
    print(f"  N=6:  exp(2/6)  = {math.exp(2.0/6.0):.4f}")
    print(f"  N=11: exp(2/11) = {math.exp(2.0/11.0):.4f}")

    print("\n[3] Table 2 depth-flattening CVs & 0.20 m comparison")
    t2 = tables[1]
    data_t2 = {}
    for row in t2:
        if row and re.match(r"^\d+\.\d+$", row[0]) and len(row) == 13:
            d = float(row[0])
            vals = [float(x) for x in row[1:]]
            data_t2[d] = {
                "KG-NLNN": vals[0:3],
                "SA-NLNN": vals[3:6],
                "LSTM_T": vals[6:9],
                "LSTM_I": vals[9:12],
            }
    depths = sorted(data_t2.keys())
    print(f"  Table 2 depths: {depths}")
    for model in ("KG-NLNN", "SA-NLNN", "LSTM_T", "LSTM_I"):
        cvs = []
        for hi in range(3):
            arr = np.array([data_t2[d][model][hi] for d in depths])
            cvs.append(float(np.std(arr, ddof=0) / np.mean(arr) * 100.0))
        print(f"  {model:<8} pop CV (1d, 3d, 7d): {[round(x, 2) for x in cvs]}%")
    if 0.20 in data_t2:
        print(f"  0.20 m values: {data_t2[0.20]}")

    print("\n[4] Tables A1 & A2 van Genuchten 100x unit error & mean Ks")
    tr, ts, n_vg = 0.078, 0.43, 1.56
    s_good = vg_theta(-330.0, tr, ts, 0.036, n_vg) - tr
    s_bad = vg_theta(-330.0, tr, ts, 3.6, n_vg) - tr
    loss_pct = (1.0 - s_bad / s_good) * 100.0
    # 50% drainage suction for alpha=3.6 cm^-1: (1 + (3.6*|h|)^n)^(-m) = 0.5
    m_vg = 1.0 - 1.0 / n_vg
    h_half = -(((0.5 ** (-1.0 / m_vg)) - 1.0) ** (1.0 / n_vg)) / 3.6
    print(f"  FC storage above theta_r at h=-330 cm: alpha=0.036 -> {s_good:.5f}, alpha=3.6 -> {s_bad:.5f}, collapse={loss_pct:.2f}%")
    print(f"  50% drainage suction at alpha=3.6 cm^-1: {h_half:.3f} cm")
    a2_vals = []
    for row in tables[4][1:]:
        for c in row[1:]:
            if re.match(r"^\d+\.\d+$", c):
                a2_vals.append(float(c))
    print(f"  Table A2 Ks count={len(a2_vals)}, mean={np.mean(a2_vals):.4f} cm/d")
    assert len(a2_vals) == 100

    print("\n[5] Table C1 (80 synthetic cells) winner counts")
    t_c1 = tables[6]
    models_order = []
    c1 = {}
    cur = None
    for row in t_c1:
        if not row:
            continue
        if row[0] == "Depth/m" and len(row) >= 2:
            cur = row[1].strip()
            if cur not in c1:
                c1[cur] = {}
                models_order.append(cur)
        elif cur and re.match(r"^\d+\.\d+$", row[0]) and len(row) == 17:
            c1[cur][float(row[0])] = [float(x) for x in row[1:]]
    print(f"  models parsed in Table C1: {models_order}")
    wins = {m: 0 for m in models_order}
    wins_3715 = {m: 0 for m in models_order}
    n_cells = 0
    n_3715 = 0
    for d in sorted(c1[models_order[0]].keys()):
        for j in range(16):
            n_cells += 1
            best_m = min(models_order, key=lambda m: c1[m][d][j])
            wins[best_m] += 1
            if (j % 4) in (1, 2, 3):  # 3d, 7d, 15d
                n_3715 += 1
                wins_3715[best_m] += 1
    print(f"  total cells={n_cells}, winners={wins}")
    print(f"  3d/7d/15d cells={n_3715}, winners={wins_3715}")
    print("\nALL CHECKS COMPLETED.")


if __name__ == "__main__":
    main()
