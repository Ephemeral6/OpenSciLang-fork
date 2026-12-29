#!/usr/bin/env python3
"""Independent verification of legacy-71e3eaaafc0d against primary sources:
- Geibel et al. (2022) ESSD JATS/MathML XML (10.5194/essd-14-3293-2022) & Crossref metadata
- GLAMOS r2021 archive (massbalance_point_2021_r2021.zip, 10.18750/massbalance.point.2021.r2021)
- Peng et al. (2022) Water HTML (10.3390/w14192982) & Crossref metadata

Usage:
  python indep_verify_71e3eaaafc0d.py <sources_dir>
Pure Python standard library, single-threaded, low memory (<100 MB).
"""

import collections
import datetime
import hashlib
import json
import math
import os
import re
import statistics
import sys
import zipfile
from fractions import Fraction as F


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_doy(yyyymmdd):
    s = str(yyyymmdd)
    if len(s) != 8 or not s.isdigit():
        return None
    y, m, d = int(s[:4]), int(s[4:6]), int(s[6:8])
    try:
        dt = datetime.date(y, m, d)
    except ValueError:
        return None
    return dt.timetuple().tm_yday


def parse_year(yyyymmdd):
    s = str(yyyymmdd)
    return int(s[:4]) if len(s) == 8 and s.isdigit() else None


def to_float(x):
    if x in ("NaN", "nan", ""):
        return None
    return float(x)


def to_int(x):
    if x in ("NaN", "nan", ""):
        return None
    return int(round(float(x)))


def date_err_cm(z):
    if z is None:
        return 36.0
    if z < 2500:
        return 36.0
    if z < 3000:
        return 31.0
    return 22.0


def ols_fit(X, y):
    """Simple Gaussian elimination OLS for small p (<=5). Pure stdlib."""
    n = len(y)
    p = len(X[0])
    # Normal equations X^T X b = X^T y
    A = [[0.0] * (p + 1) for _ in range(p)]
    for i in range(n):
        xi = X[i]
        yi = y[i]
        for j in range(p):
            for k in range(p):
                A[j][k] += xi[j] * xi[k]
            A[j][p] += xi[j] * yi
    # Gauss-Jordan
    for col in range(p):
        piv = max(range(col, p), key=lambda r: abs(A[r][col]))
        A[col], A[piv] = A[piv], A[col]
        div = A[col][col]
        for k in range(col, p + 1):
            A[col][k] /= div
        for r in range(p):
            if r != col:
                fac = A[r][col]
                for k in range(col, p + 1):
                    A[r][k] -= fac * A[col][k]
    beta = [A[j][p] for j in range(p)]
    ym = sum(y) / n
    ss_tot = sum((yi - ym) ** 2 for yi in y)
    ss_res = sum((y[i] - sum(beta[j] * X[i][j] for j in range(p))) ** 2 for i in range(n))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else float("nan")
    return beta, r2


def main(src_dir):
    # 1. File hashes & Crossref corrigendum check
    essd_xml_path = os.path.join(src_dir, "essd_xml.xml")
    essd_cr_path = os.path.join(src_dir, "essd_crossref.json")
    peng_cr_path = os.path.join(src_dir, "peng_crossref.json")
    peng_htm_path = os.path.join(src_dir, "peng_htm.html")
    zip_path = os.path.join(src_dir, "glamos_r2021.zip")

    print("=== 1. PRIMARY SOURCE CHECKSUMS & CROSSREF CORRIGENDA ===")
    for label, p in [
        ("essd_xml.xml", essd_xml_path),
        ("glamos_r2021.zip", zip_path),
        ("peng_htm.html", peng_htm_path),
    ]:
        print(f"  {label}: {os.path.getsize(p)} B, SHA-256={sha256_file(p)}")

    for label, p in [("Geibel2022", essd_cr_path), ("Peng2022", peng_cr_path)]:
        with open(p, encoding="utf-8") as f:
            msg = json.load(f)["message"]
        print(
            f"  Crossref {label}: DOI={msg.get('DOI')}, "
            f"update-to={msg.get('update-to')}, updated-by={msg.get('updated-by')}"
        )

    # 2. ESSD XML key equations & prose verification
    print("\n=== 2. ESSD XML EQUATIONS & TEXT CHECKS ===")
    with open(essd_xml_path, encoding="utf-8") as f:
        exml = f.read()
    for eid in ("Ch1.E1", "Ch1.E2"):
        m = re.search(rf'<disp-formula[^>]*id="{eid}".*?</disp-formula>', exml, re.S)
        eq_txt = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", m.group(0))) if m else "NOT FOUND"
        print(f"  {eid} (stripped text): {eq_txt}")
    m_e2 = re.search(r'<disp-formula[^>]*id="Ch1\.E2".*?</disp-formula>', exml, re.S)
    e2_raw = m_e2.group(0) if m_e2 else ""
    print(f"  Ch1.E2 has <mml:msup> on sigma_reading: {'reading</mml:mi></mml:msub><mml:mn' in e2_raw}")
    print(f"  Ch1.E2 has <mml:msup> on b: {'<mml:mi>b</mml:mi>' in e2_raw and '<mml:msup><mml:mi>b</mml:mi>' in e2_raw}")
    print(f"  Ch1.E2 raw tail around b: {e2_raw[max(0, e2_raw.find('<mml:mi>b</mml:mi>')-80):e2_raw.find('<mml:mi>b</mml:mi>')+80]}")

    # Check Sect 4.1 counts & Abstract 0.07 & Table 2
    etxt = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", exml))
    for label, pat in [
        ("Abstract 0.07", r"typical error of 0\.07 m water equivalent"),
        ("Sect 4.1 totals", r"63 individual glaciers with 62 304 data points"),
        ("Sect 4.1 annual/winter/inter", r"10 433 observations.*?39 873 point measurements.*?11 998 data points"),
        ("Sect 3.2.3 815", r"815 direct snow density measurements.*?344 for the annual.*?471 for the winter"),
        ("Sect 3.2.3 539", r"end-of-summer snow density \(539 kg m - 3 \)"),
        ("Sect 3.2.3 R2", r"R 2 = 0\.40"),
    ]:
        m = re.search(pat, etxt)
        print(f"  {label}: {'FOUND: ' + m.group(0)[:110] if m else 'NOT FOUND'}")

    # Verify Table 2 internal weighted averages
    t2_ann = [(517, 15), (516, 50), (501, 42), (543, 35), (584, 37), (543, 54), (527, 77)]
    t2_win = [(395, 41), (409, 40), (417, 19), (435, 14), (432, 20), (417, 103), (435, 211)]
    n_t2_a = sum(n for _, n in t2_ann)
    n_t2_w = sum(n for _, n in t2_win)
    wm_t2_a = sum(v * n for v, n in t2_ann) / n_t2_a
    wm_t2_w = sum(v * n for v, n in t2_win) / n_t2_w
    print(f"  Table 2 weighted mean: ann={wm_t2_a:.2f} (n={n_t2_a}), win={wm_t2_w:.2f} (n={n_t2_w})")

    # 3. Parse ENTIRE GLAMOS r2021 archive
    print("\n=== 3. FULL GLAMOS r2021 ARCHIVE AUDIT ===")
    rows = []
    glaciers_by_cat = collections.defaultdict(set)
    files_by_cat = collections.Counter()
    rows_by_cat = collections.Counter()
    prod_dates_rows = collections.Counter()
    prod_dates_files = collections.Counter()
    malformed = 0

    with zipfile.ZipFile(zip_path) as zf:
        dat_names = sorted(n for n in zf.namelist() if n.endswith(".dat"))
        for name in dat_names:
            cat = name.split("/")[0]
            files_by_cat[cat] += 1
            text = zf.read(name).decode("utf-8", errors="replace")
            lines = text.splitlines()
            gl_id = None
            pdate = "unknown"
            for ln in lines[:4]:
                if ln.startswith("# Mass Balance"):
                    parts = [p.strip() for p in ln.split(";")]
                    gl_id = parts[2] if len(parts) > 2 else name
                if "production-date" in ln:
                    m = re.search(r"production-date\s+(\d+)", ln)
                    if m:
                        pdate = m.group(1)
            glaciers_by_cat[cat].add(gl_id)
            prod_dates_files[pdate] += 1
            for lno, ln in enumerate(lines, 1):
                s = ln.strip()
                if lno <= 4 or not s:
                    continue
                if s.startswith("#") and len(s.split()) < 20:
                    continue
                toks = s.split()
                if len(toks) < 20:
                    malformed += 1
                    continue
                rows_by_cat[cat] += 1
                prod_dates_rows[pdate] += 1
                rows.append(
                    {
                        "file": name,
                        "line": lno,
                        "cat": cat,
                        "glacier": gl_id,
                        "pdate": pdate,
                        "stake": toks[0],
                        "date0": toks[1],
                        "date1": toks[3],
                        "period": to_float(toks[5]),
                        "dq": to_int(toks[6]),
                        "z": to_float(toks[9]),
                        "pq": to_int(toks[10]),
                        "mb_raw": to_float(toks[11]),
                        "rho": to_float(toks[12]),
                        "dens_q": to_int(toks[13]),
                        "mb_we": to_float(toks[14]),
                        "mq": to_int(toks[15]),
                        "mt": to_int(toks[16]),
                        "mb_err": to_float(toks[17]),
                        "read_err": to_float(toks[18]),
                        "dens_err": to_float(toks[19]),
                    }
                )

    all_gl = glaciers_by_cat["annual"] | glaciers_by_cat["winter"] | glaciers_by_cat["intermediate"]
    print(f"  Files: {len(dat_names)} (ann={files_by_cat['annual']}, win={files_by_cat['winter']}, int={files_by_cat['intermediate']})")
    print(f"  Glaciers: {len(all_gl)} (ann={len(glaciers_by_cat['annual'])}, win={len(glaciers_by_cat['winter'])}, int={len(glaciers_by_cat['intermediate'])})")
    print(f"  Rows: {len(rows)} (ann={rows_by_cat['annual']}, win={rows_by_cat['winter']}, int={rows_by_cat['intermediate']}), malformed={malformed}")
    print(f"  Production dates (rows): {dict(sorted(prod_dates_rows.items()))}")
    print(f"  Production dates (files): {dict(sorted(prod_dates_files.items()))}")

    # Annual peak glaciers & observation density
    ann_yr_gl = collections.defaultdict(set)
    ann_yr_cnt = collections.Counter()
    for r in rows:
        if r["cat"] == "annual":
            yr = parse_year(r["date1"])
            if yr is not None:
                ann_yr_gl[yr].add(r["glacier"])
                ann_yr_cnt[yr] += 1
    peak_yr = max(ann_yr_gl.keys(), key=lambda y: len(ann_yr_gl[y]))
    d_61_80 = [ann_yr_cnt[y] / len(ann_yr_gl[y]) for y in range(1961, 1981) if ann_yr_gl[y]]
    d_01_20 = [ann_yr_cnt[y] / len(ann_yr_gl[y]) for y in range(2001, 2021) if ann_yr_gl[y]]
    print(f"  Peak annual glaciers: {len(ann_yr_gl[peak_yr])} in {peak_yr}")
    print(f"  Mean annual pts/glacier/yr: 1961-1980={sum(d_61_80)/len(d_61_80):.2f}, 2001-2020={sum(d_01_20)/len(d_01_20):.2f}")

    # Quadrature mb_error check
    quad_ok = 0
    quad_max = 0.0
    for r in rows:
        if r["mb_err"] is not None and r["read_err"] is not None and r["dens_err"] is not None:
            diff = abs(r["mb_err"] - math.hypot(r["read_err"], r["dens_err"]))
            quad_max = max(quad_max, diff)
            if diff <= 1.5:
                quad_ok += 1
    print(f"  Quadrature mb_error (<=1.5 mm): {quad_ok}/{len(rows)} (max_diff={quad_max:.4f})")

    # Reading error model check
    mt_err = {0: 10.0, 1: 5.0, 2: 10.0, 3: 5.0, 6: 150.0, 7: 2.0}
    mq_err = {0: 30.0, 1: 0.0, 2: 20.0, 3: 30.0, 4: 30.0, 5: 30.0}
    std_tot = std_ok = 0
    std_exc_by_file = collections.Counter()
    for r in rows:
        if r["mt"] in (0, 1, 2, 3, 4, 6, 7) and r["mq"] in (0, 1, 2, 3, 4, 5) and r["dq"] in (0, 1, 2, 3):
            if r["read_err"] is None or r["rho"] is None or r["mb_raw"] is None:
                continue
            std_tot += 1
            te = max(10.0, 0.05 * abs(r["mb_raw"])) if r["mt"] == 4 else mt_err[r["mt"]]
            qe = mq_err[r["mq"]]
            de = 0.0 if r["dq"] == 1 else date_err_cm(r["z"])
            pred = math.sqrt(te * te + qe * qe + de * de) * r["rho"] / 100.0
            if abs(pred - r["read_err"]) <= 1.5:
                std_ok += 1
            else:
                std_exc_by_file[r["file"]] += 1
    print(f"  Reading error model (standard codes, <=1.5 mm): {std_ok}/{std_tot} ({100*std_ok/std_tot:.2f}%)")
    print(f"    Exceptions ({std_tot - std_ok}): {dict(std_exc_by_file.most_common(10))}")

    # Undocumented codes
    undoc_mt = collections.Counter(r["mt"] for r in rows if r["mt"] not in (0, 1, 2, 3, 4, 6, 7))
    undoc_mq = collections.Counter(r["mq"] for r in rows if r["mq"] not in (0, 1, 2, 3))
    print(f"  Undocumented meas_t (not in Table 1): total={sum(undoc_mt.values())}, {dict(sorted(undoc_mt.items()))}")
    print(f"  Undocumented meas_q (not in Table 1): total={sum(undoc_mq.values())}, {dict(sorted(undoc_mq.items()))}")

    # C1: Literal Eq. (2) check (in m w.e.)
    t1_pct = {0: 0.12, 1: 0.015, 2: 0.05, 3: 0.08, 4: 0.12, 5: 0.10, 6: 0.12}
    ar_pct = {0: 0.10, 1: 0.02, 2: 0.05, 3: 0.08, 4: 0.10, 5: 0.10, 6: 0.10}
    neg_all = neg_ann = 0
    rad_neg_t1_all = rad_neg_t1_ann = 0
    rad_neg_ar_all = rad_neg_ar_ann = 0
    worst_rhone = None
    for r in rows:
        if r["mb_we"] is None or r["read_err"] is None or r["dens_q"] is None:
            continue
        b = r["mb_we"] / 1000.0
        sr = r["read_err"] / 1000.0
        if b < 0:
            neg_all += 1
            if r["cat"] == "annual":
                neg_ann += 1
            rad_t1 = sr * sr + (t1_pct[r["dens_q"]] ** 2) * b
            rad_ar = sr * sr + (ar_pct[r["dens_q"]] ** 2) * b
            if rad_t1 < 0:
                rad_neg_t1_all += 1
                if r["cat"] == "annual":
                    rad_neg_t1_ann += 1
            if rad_ar < 0:
                rad_neg_ar_all += 1
                if r["cat"] == "annual":
                    rad_neg_ar_ann += 1
            if r["file"] == "annual/rhone_annual.dat" and r["line"] == 517:
                worst_rhone = (r, rad_ar, math.hypot(sr, ar_pct[r["dens_q"]] * b) * 1000.0)
    print(f"\n  [C1] Negative b rows: all={neg_all}, annual={neg_ann}")
    print(f"  [C1] Literal Eq.(2) negative radicands (Table 1 %): all={rad_neg_t1_all}, annual={rad_neg_t1_ann}")
    print(f"  [C1] Literal Eq.(2) negative radicands (Archive %): all={rad_neg_ar_all}, annual={rad_neg_ar_ann}")
    if worst_rhone:
        rr, radv, fixv = worst_rhone
        print(f"  [C1] rhone_annual.dat:L517: b={rr['mb_we']} mm, sr={rr['read_err']}, dq={rr['dens_q']}, lit_rad={radv:.6f}, fixed={fixv:.2f}, stored={rr['mb_err']}")

    # Density quality breakdown vs Table 1 & Archive pct
    print("\n  [C1] Density quality empirical pct (against |mb_raw|*rho/100):")
    diff_t1_ge2 = 0
    for q in range(7):
        qrows = [r for r in rows if r["dens_q"] == q]
        matches = collections.Counter()
        q_ge2 = 0
        for r in qrows:
            if r["mb_raw"] is None or r["rho"] is None or r["dens_err"] is None or r["mb_we"] is None:
                continue
            base_we = abs(r["mb_raw"]) * r["rho"] / 100.0
            for pct in (0.015, 0.02, 0.05, 0.08, 0.10, 0.12):
                if abs(int(pct * base_we) - r["dens_err"]) <= 1.0:
                    matches[pct] += 1
            if abs(t1_pct[q] * abs(r["mb_we"]) - r["dens_err"]) >= 2.0:
                q_ge2 += 1
        diff_t1_ge2 += q_ge2
        print(f"    dens_q={q} (n={len(qrows)}, T1={t1_pct[q]*100:.1f}%, diff>=2mm vs T1={q_ge2}): exact<=1mm { {f'{k*100:.1f}%': v for k, v in sorted(matches.items())} }")
    print(f"  Total dens_err differing from Table 1 (pct*|mb_we|) by >=2 mm: {diff_t1_ge2}/{len(rows)} ({100*diff_t1_ge2/len(rows):.2f}%)")

    # C1 Parameter-conflict row count (Table 1 vs Archive)
    conflict_rows = 0
    mt7_ok = mt7_n = 0
    mq3_vals = []
    dq_ceil_2 = dq_ceil_3 = 0
    for r in rows:
        is_conf = (
            r["dens_q"] in (0, 1, 4, 6)
            or r["mt"] in (5, 7, 8, 9)
            or r["mq"] in (3, 4, 5, 6, 8)
            or r["dq"] == 0
        )
        if is_conf:
            conflict_rows += 1
        if r["mt"] == 7:
            mt7_n += 1
            te = 2.0
            qe = mq_err.get(r["mq"], 0.0)
            de = 0.0 if r["dq"] == 1 else date_err_cm(r["z"])
            pred = math.sqrt(te * te + qe * qe + de * de) * r["rho"] / 100.0
            if abs(pred - r["read_err"]) <= 1.5:
                mt7_ok += 1
        if r["mq"] == 3 and r["file"] == "annual/corvatsch_annual.dat" and r["line"] == 34:
            mq3_vals.append((r["read_err"], r["rho"], r["mt"], r["dq"]))
        if r["dq"] in (2, 3) and r["rho"] is not None:
            dt = date_err_cm(r["z"]) * r["rho"] / 100000.0
            if dt > 0.25:
                if r["dq"] == 2:
                    dq_ceil_2 += 1
                else:
                    dq_ceil_3 += 1
    print(f"  [C1] Union of rows with Table-1-conflicting/missing code: {conflict_rows}/{len(rows)} ({100*conflict_rows/len(rows):.2f}%)")
    print(f"  [C1] meas_t=7 matches 2.0 cm: {mt7_ok}/{mt7_n}")
    print(f"  [C1] corvatsch_annual.dat:L34 (mq=3): {mq3_vals}")
    print(f"  [C1] date_q=2,3 rows with date error > 0.25 m w.e.: dq=2: {dq_ceil_2}, dq=3: {dq_ceil_3} (sum={dq_ceil_2+dq_ceil_3})")

    # Witness checks for date_q=0 vs date_q=2
    for fn, ln in [
        ("annual/morteratsch_annual.dat", 28),
        ("annual/aletsch_annual.dat", 1352),
        ("intermediate/rhone_intermediate.dat", 1465),
        ("annual/adler_annual.dat", 5),
        ("winter/aletsch_winter.dat", 12),
        ("annual/aletsch_annual.dat", 11),
        ("annual/unteraar_annual.dat", 48),
        ("annual/gries_annual.dat", 149),
        ("annual/tiefen_annual.dat", 5),
        ("annual/blauschnee_annual.dat", 40),
        ("intermediate/joeri_intermediate.dat", 40),
    ]:
        hit = [r for r in rows if r["file"] == fn and r["line"] == ln]
        if hit:
            r = hit[0]
            print(f"  Witness {fn}:L{ln}: raw={r['mb_raw']}, rho={r['rho']}, we={r['mb_we']}, dq={r['dq']}, dens_q={r['dens_q']}, mq={r['mq']}, mt={r['mt']}, z={r['z']}, rerr={r['read_err']}, derr={r['dens_err']}, merr={r['mb_err']}")

    # C2: dens_q=6 check against README vs Eq. (1) vs 539
    print("\n  [C2] dens_q=6 density model check:")
    dq6_all = [r for r in rows if r["dens_q"] == 6]
    print(f"    Total dens_q=6: {len(dq6_all)}")
    for cat in ("winter", "annual", "intermediate"):
        sub = [r for r in dq6_all if r["cat"] == cat]
        rm_ok = eq1_ok = 0
        rm_errs = []
        eq1_errs = []
        for r in sub:
            doy = parse_doy(r["date1"])
            if doy is None or r["z"] is None or r["rho"] is None or r["mb_raw"] is None:
                continue
            rm = 331.0 + 0.5959 * doy + 0.0121 * r["z"]
            eq1 = 258.0 + 1.22 * doy + 0.01 * r["z"] + 0.14 * abs(r["mb_raw"])
            er = abs(r["rho"] - rm)
            ee = abs(r["rho"] - eq1)
            rm_errs.append(er)
            eq1_errs.append(ee)
            if er <= 2.0:
                rm_ok += 1
            if ee <= 2.0:
                eq1_ok += 1
        print(
            f"    {cat}: n={len(sub)}, README<=2: {rm_ok} ({100*rm_ok/len(sub):.2f}%), "
            f"med/max={statistics.median(rm_errs):.2f}/{max(rm_errs):.2f}; "
            f"Eq1<=2: {eq1_ok} ({100*eq1_ok/len(sub):.2f}%), "
            f"med/max={statistics.median(eq1_errs):.2f}/{max(eq1_errs):.2f}"
        )
        if cat == "annual":
            rhos = [r["rho"] for r in sub if r["rho"] is not None]
            lt539 = sum(1 for v in rhos if v < 539.0)
            eq539 = sum(1 for v in rhos if v == 539.0)
            we_bias = [r["mb_we"] - (r["mb_raw"] * 539.0 / 100.0) for r in sub if r["mb_we"] is not None and r["mb_raw"] is not None]
            print(f"      annual vs 539: eq539={eq539}, <539={lt539} ({100*lt539/len(rhos):.1f}%), mean_rho={statistics.mean(rhos):.2f}, range={min(rhos):.0f}-{max(rhos):.0f}, mean_we_bias={statistics.mean(we_bias):.2f}, min_we_bias={min(we_bias):.1f}")

    # C3: Unteraar 10x bug & integrity breaches
    print("\n  [C3] Unteraar 10x bug & data integrity checks:")
    unt = [r for r in rows if r["file"] == "annual/unteraar_annual.dat"]
    unt_ratios = [(r["mb_raw"] * r["rho"] / 100.0) / r["mb_we"] for r in unt]
    unt_arch_merr = [r["mb_err"] for r in unt]
    unt_true2_merr = [math.hypot(r["read_err"], 0.02 * abs(r["mb_we"])) for r in unt]
    unt_true15_merr = [math.hypot(r["read_err"], 0.015 * abs(r["mb_we"])) for r in unt]
    mean_arch = statistics.mean(unt_arch_merr)
    mean_t2 = statistics.mean(unt_true2_merr)
    mean_t15 = statistics.mean(unt_true15_merr)
    med_ratio_ind = statistics.median(a / b for a, b in zip(unt_arch_merr, unt_true2_merr))
    print(f"    unteraar_annual.dat: n={len(unt)}, raw*rho/100/mb_we range=[{min(unt_ratios):.4f}, {max(unt_ratios):.4f}]")
    print(f"    unteraar mb_err: mean_arch={mean_arch:.2f}, mean_true2%={mean_t2:.2f}, mean_true1.5%={mean_t15:.2f}")
    print(f"    unteraar ratio of means (arch/true2%): {mean_arch/mean_t2:.4f}x; median per-row ratio: {med_ratio_ind:.4f}x; min/max per-row ratio: {min(a/b for a,b in zip(unt_arch_merr,unt_true2_merr)):.4f}x / {max(a/b for a,b in zip(unt_arch_merr,unt_true2_merr)):.4f}x")
    print(f"    unteraar L48 single-row ratio: {1444.0 / math.hypot(45.0, 0.02*7220.0):.4f}x")

    # 1990s & global annual impact (also check raw-ratio vs int-truncated fix)
    ann_rows = [r for r in rows if r["cat"] == "annual" and r["mb_err"] is not None]
    r90 = [r for r in ann_rows if parse_year(r["date1"]) is not None and 1990 <= parse_year(r["date1"]) <= 1999]
    r90_fix = [math.hypot(r["read_err"], 0.02 * abs(r["mb_we"])) if r["file"] == "annual/unteraar_annual.dat" else r["mb_err"] for r in r90]
    all_fix = [math.hypot(r["read_err"], 0.02 * abs(r["mb_we"])) if r["file"] == "annual/unteraar_annual.dat" else r["mb_err"] for r in ann_rows]
    # Also check with int(0.02*|mb_we|) and round(hypot(...)) for exactness
    all_fix_int = [round(math.hypot(r["read_err"], int(0.02 * abs(r["mb_we"])))) if r["file"] == "annual/unteraar_annual.dat" else r["mb_err"] for r in ann_rows]
    ann_abl = [r for r in ann_rows if r["mb_we"] < 0]
    abl_fix = [math.hypot(r["read_err"], 0.02 * abs(r["mb_we"])) if r["file"] == "annual/unteraar_annual.dat" else r["mb_err"] for r in ann_abl]
    m90_a, m90_f = statistics.mean([r["mb_err"] for r in r90]), statistics.mean(r90_fix)
    mg_a, mg_f = statistics.mean([r["mb_err"] for r in ann_rows]), statistics.mean(all_fix)
    ma_a, ma_f = statistics.mean([r["mb_err"] for r in ann_abl]), statistics.mean(abl_fix)
    med_all = statistics.median([r["mb_err"] for r in ann_rows])
    no_nivo_unt = [r["mb_err"] for r in ann_rows if r["mt"] != 6 and r["file"] != "annual/unteraar_annual.dat"]
    print(f"    1990s annual (n={len(r90)}): arch={m90_a:.2f}, fix={m90_f:.2f}, inflation=+{100*(m90_a-m90_f)/m90_f:.2f}%, med_arch={statistics.median([r['mb_err'] for r in r90]):.1f}, med_fix={statistics.median(r90_fix):.1f}")
    print(f"    140-yr annual (n={len(ann_rows)}): arch={mg_a:.2f}, fix={mg_f:.2f} (+{mg_a-mg_f:.2f} mm), fix_int={statistics.mean(all_fix_int):.2f}, med_arch={med_all:.1f}, no_nivo_unt_mean={statistics.mean(no_nivo_unt):.2f}")
    print(f"    annual ablation (n={len(ann_abl)}): arch={ma_a:.2f}, fix={ma_f:.2f} (+{ma_a-ma_f:.2f} mm)")

    # Sign flips, raw=0 nonzero WE, other >15mm, cantun period=-9.0
    sign_flips = [r for r in rows if r["mb_raw"] is not None and r["mb_we"] is not None and r["mb_raw"] * r["mb_we"] < 0]
    raw0_nz = [r for r in rows if r["mb_raw"] == 0 and r["mb_we"] is not None and r["mb_we"] != 0]
    other_15 = [
        r for r in rows
        if r["file"] != "annual/unteraar_annual.dat"
        and r["mb_raw"] is not None and r["rho"] is not None and r["mb_we"] is not None
        and r["mb_raw"] != 0 and r["mb_raw"] * r["mb_we"] >= 0
        and abs(r["mb_we"] - r["mb_raw"] * r["rho"] / 100.0) > 15.0
    ]
    cantun_neg9 = [r for r in rows if r["file"] == "intermediate/cantun_intermediate.dat" and r["period"] == -9.0]
    print(f"    Sign flips (mb_raw*mb_we<0): {len(sign_flips)} ({dict(collections.Counter(r['file'] for r in sign_flips))})")
    print(f"    mb_raw=0 & mb_we!=0: {len(raw0_nz)}")
    print(f"    Other |mb_we - mb_raw*rho/100| > 15 mm (excl. unteraar/sign_flips/raw0): {len(other_15)}")
    print(f"    cantun_intermediate.dat period==-9.0: {len(cantun_neg9)}")

    # C4: Table 2 direct snow density (dens_q=2, mb_we > 100)
    print("\n  [C4] Direct snow density (dens_q=2, mb_we > 100 mm):")
    w_d2 = [r for r in rows if r["cat"] == "winter" and r["dens_q"] == 2 and r["mb_we"] is not None and r["mb_we"] > 100]
    a_d2 = [r for r in rows if r["cat"] == "annual" and r["dens_q"] == 2 and r["mb_we"] is not None and r["mb_we"] > 100]
    print(f"    winter n={len(w_d2)} (paper 471), annual n={len(a_d2)} (paper 344)")
    w_51_20 = [r for r in w_d2 if 1951 <= parse_year(r["date1"]) <= 2020]
    a_51_20 = [r for r in a_d2 if 1951 <= parse_year(r["date1"]) <= 2020]
    print(f"    1951-2020: winter n={len(w_51_20)} (Table 2: 448), annual n={len(a_51_20)} (Table 2: 310)")
    print("    Decadal breakdown (winter homogenized to 30 Apr via +1.22*(120-doy)):")
    for dec in range(1951, 2021, 10):
        wd = [r for r in w_d2 if dec <= parse_year(r["date1"]) <= dec + 9]
        ad = [r for r in a_d2 if dec <= parse_year(r["date1"]) <= dec + 9]
        # 30 April DOY = 120 in non-leap year (or use exact date)
        wh = []
        for r in wd:
            y = parse_year(r["date1"])
            doy = parse_doy(r["date1"])
            doy_apr30 = datetime.date(y, 4, 30).timetuple().tm_yday
            wh.append(r["rho"] + 1.22 * (doy_apr30 - doy))
        wm_str = f"{statistics.mean(wh):.1f}±{statistics.pstdev(wh):.1f}" if wh else "-"
        am_str = f"{statistics.mean([r['rho'] for r in ad]):.1f}±{statistics.pstdev([r['rho'] for r in ad]):.1f}" if ad else "-"
        print(f"      {dec}-{dec+9}: win n={len(wd)} ({wm_str}) | ann n={len(ad)} ({am_str})")

    # OLS on archived winter dens_q=2 (mb_we > 100)
    X_w, y_w = [], []
    for r in w_d2:
        doy = parse_doy(r["date1"])
        if doy is not None and r["z"] is not None and r["mb_raw"] is not None and r["rho"] is not None:
            X_w.append([1.0, float(doy), r["z"], r["mb_raw"]])
            y_w.append(r["rho"])
    beta, r2 = ols_fit(X_w, y_w)
    print(f"    OLS winter dens_q=2 (n={len(y_w)}): rho = {beta[0]:.2f} + {beta[1]:.4f}*t + {beta[2]:.4f}*z + {beta[3]:.4f}*d (R2={r2:.4f})")

    # 4. C5: Peng et al. (2022) Water HTML check
    print("\n=== 4. [C5] PENG ET AL. (2022) WATER HTML AUDIT ===")
    with open(peng_htm_path, encoding="utf-8", errors="replace") as f:
        phtml = f.read()
    ptxt = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", phtml))
    for label, pat in [
        ("Area 1.558 & 1993 split", r"1993.{0,220}1\.558|1\.558.{0,220}1993"),
        ("Annual total & mean", r"19,776.{0,120}482"),
        ("Annual sub-periods", r"−262 mm.{0,300}−597 mm"),
        ("Summer -696 & sub-periods", r"−696.{0,220}−372|696.{0,220}372"),
        ("Winter +154 & sub-periods", r"154.{0,220}170.{0,120}150"),
        ("Station 3593", r"3593\s*m"),
        ("Station 3539", r"3539\s*m"),
        ("MK downhill", r"trending downhill|downhill"),
        ("Data Availability body", r"Data Availability Statement[:\s]*Not applicable[^<]{0,20}"),
    ]:
        m = re.search(pat, ptxt)
        print(f"  {label}: {'FOUND: ' + m.group(0)[:140] if m else 'NOT FOUND'}")

    # Exact arithmetic check
    n_tot, n1, n2 = 41, 14, 27
    mean_ann = F(-19776, n_tot)
    mean_ann_sub = F(n1 * -262 + n2 * -597, n_tot)
    rep_sum, rep_win = F(-696, 1), F(154, 1)
    sum_sub = F(n1 * -372 + n2 * -774, n_tot)
    win_sub = F(n1 * 170 + n2 * 150, n_tot)
    print(f"  Arithmetic: -19776/41={float(mean_ann):.2f}; sub_ann={float(mean_ann_sub):.2f}")
    print(f"  Closure printed: -696 + 154 = {int(rep_sum+rep_win)} (gap vs -482: {int(rep_sum+rep_win+482)} mm w.e./a)")
    print(f"  Summer sub-period weighted mean: {sum_sub} = {float(sum_sub):.2f} (gap vs -696: {float(rep_sum - sum_sub):.2f})")
    print(f"  Restored closure: {float(sum_sub + rep_win):.2f} vs {float(mean_ann):.2f} (diff={float(sum_sub + rep_win - mean_ann):+.2f})")
    print(f"  Winter sub-period weighted mean: {win_sub} = {float(win_sub):.2f} (vs printed 154: {float(win_sub - rep_win):+.2f})")

    print("\nALL INDEPENDENT CHECKS COMPLETE")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Usage: python indep_verify_71e3eaaafc0d.py <sources_dir>")
    main(sys.argv[1])
