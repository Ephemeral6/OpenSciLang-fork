#!/usr/bin/env python3
"""Independent verification of legacy-6e175fa0fef7 (Kondo & Fujita 2026,
Hydrol. Earth Syst. Sci. 30, 1849-1864, doi:10.5194/hess-30-1849-2026;
Zenodo archive 10.5281/zenodo.18856829).

Takes file paths via CLI arguments (zero hardcoded local paths).
Does NOT run any script from legacy-6e175fa0fef7.
"""
import argparse
import csv
import datetime as dt
import hashlib
import html
import json
import math
import re
import statistics
from fractions import Fraction as F
from pathlib import Path


def clean_html_text(raw):
    # Strip mathml annotation / scripts / styles / tags
    s = re.sub(r"<(script|style)[^>]*>.*?</\1>", " ", raw, flags=re.S | re.I)
    s = re.sub(r"<annotation[^>]*>.*?</annotation>", " ", s, flags=re.S | re.I)
    s = re.sub(r"<[^>]+>", " ", s)
    s = html.unescape(s)
    return re.sub(r"\s+", " ", s)


def snippet(text, pattern, width=180):
    m = re.search(pattern, text, flags=re.I)
    if not m:
        return None
    a = max(0, m.start() - width // 2)
    b = min(len(text), m.end() + width)
    return text[a:b]


def pearson_r(xs, ys):
    mx, my = statistics.mean(xs), statistics.mean(ys)
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    dx = sum((x - mx) ** 2 for x in xs)
    dy = sum((y - my) ** 2 for y in ys)
    return num / math.sqrt(dx * dy)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("html_path")
    ap.add_argument("runoff_csv")
    ap.add_argument("albedo_csv")
    ap.add_argument("zenodo_json")
    args = ap.parse_args()

    print("=== INDEPENDENT VERIFICATION: legacy-6e175fa0fef7 (Kondo & Fujita 2026) ===")

    # 1. HTML verbatim quote checks
    print("\n[1. Publisher HTML verbatim text checks (hess.copernicus.org/articles/30/1849/2026/)]")
    txt = clean_html_text(Path(args.html_path).read_text(encoding="utf-8", errors="ignore"))
    checks = [
        ("Sec2_area", r"total area of\s*10\.5\s*km"),
        ("Sec3_Eq6_unit", r"glacier-wide annual mass balance"),
        ("Sec3_albedo", r"modified the fresh snow albedo to\s*0\.7"),
        ("Sec3_Eq3", r"max\s*\[\s*E\s*v\s*,\s*0\s*\]|E\s*v\s*,\s*0"),
        ("Sec4_2_rain_top2", r"43\s*mm"),
        ("Sec4_2_rain_2001", r"37\s*mm"),
        ("Sec4_2_pct", r"91\s*%"),
        ("Sec4_3_corr", r"0\.96"),
        ("Sec5_2_geod", r"Khan et al\.?\s*\(?2022\)?"),
        ("Sec5_2_2008_2019", r"−?0\.37"),
    ]
    for label, pat in checks:
        sn = snippet(txt, pat, width=180)
        print(f"  {label}: {sn if sn else 'NOT FOUND'}")

    # 2. Zenodo metadata & checksums
    print("\n[2. Zenodo 18856829 metadata & file checksums]")
    meta = json.loads(Path(args.zenodo_json).read_text(encoding="utf-8"))
    desc = clean_html_text(meta.get("metadata", {}).get("description", ""))
    print("  Description excerpt:", desc[:420])
    z_md5 = {f["key"]: f["checksum"].replace("md5:", "") for f in meta.get("files", [])}
    for key, path in [("daily_runoff_smb.csv", args.runoff_csv), ("daily_surfheight_albedo_atSIGMA.csv", args.albedo_csv)]:
        data = Path(path).read_bytes()
        md5 = hashlib.md5(data).hexdigest()
        sha = hashlib.sha256(data).hexdigest()
        print(f"  {key}: bytes={len(data)}, md5_match={md5 == z_md5.get(key)} ({md5}), sha256={sha[:16]}...")

    # 3. Parse daily_runoff_smb.csv
    print("\n[3. Independent recomputation on daily_runoff_smb.csv]")
    rows = []
    with open(args.runoff_csv, encoding="utf-8-sig") as f:
        reader = csv.reader(f)
        header = next(reader)
        print("  Header:", header)
        for r in reader:
            y, mo, d = (int(x) for x in r[0].split("/"))
            rows.append((dt.date(y, mo, d), float(r[1]), float(r[2])))
    print(f"  Total rows: {len(rows)} (74 * 365 = {74*365}), range: {rows[0][0]} .. {rows[-1][0]}")
    present = {d for d, _, _ in rows}
    cur = rows[0][0]
    missing = []
    while cur <= rows[-1][0]:
        if cur not in present:
            missing.append(cur)
        cur += dt.timedelta(days=1)
    n_feb29 = sum(1 for d in missing if d.month == 2 and d.day == 29)
    print(f"  Missing calendar days: {len(missing)} (Feb 29 leap days: {n_feb29})")

    # Low-flow zeros per year
    by_yr = {}
    for d, q, smb in rows:
        by_yr.setdefault(d.year, []).append((d, q, smb))
    pos_days = [sum(1 for _, q, _ in by_yr[y] if q > 0) for y in sorted(by_yr)]
    pos_60_79 = [sum(1 for _, q, _ in by_yr[y] if q > 0) for y in range(1960, 1980)]
    pos_00_19 = [sum(1 for _, q, _ in by_yr[y] if q > 0) for y in range(2000, 2020)]
    print(f"  CSV runoff>0 days/yr: 1950-2023 mean={statistics.mean(pos_days):.1f}±{statistics.stdev(pos_days):.1f}; "
          f"1960-79={statistics.mean(pos_60_79):.1f}±{statistics.stdev(pos_60_79):.1f}; "
          f"2000-19={statistics.mean(pos_00_19):.1f}±{statistics.stdev(pos_00_19):.1f}")

    # Top-10 runoff days and pure-melt implied A_g
    top10 = sorted(rows, key=lambda x: x[1], reverse=True)[:10]
    print("  Top-10 daily runoff events:")
    for d, q, smb in top10:
        ag_imp = q * 86.4 / (-smb) if smb < 0 else float("nan")
        print(f"    {d}: Q={q:.3f} m3/s, SMB={smb:.3f} mm/d, Q*86.4/(-SMB)={ag_imp:.3f} km2")

    # Sec. 4.2 rainfall share cap test at 10.5 km^2 vs 14.045 km^2
    print("  Sec. 4.2 top-2 rainfall-share physical cap:")
    for ds, rain, pct in [("2023-08-22", 43.0, 79.0), ("2001-08-02", 37.0, 78.0)]:
        q = next(q for d, q, _ in rows if str(d) == ds)
        d105 = q * 86.4 / 10.5
        d140 = q * 86.4 / 14.045
        print(f"    {ds} Q={q:.3f} m3/s: @10.5 km2 d={d105:.2f} mm/d -> max rain%={100*rain/d105:.1f}% (vs stated {pct:.0f}%!); "
              f"@14.045 km2 d={d140:.2f} mm/d -> rain runoff={d140*pct/100:.2f} mm/d, ret={rain - d140*pct/100:.2f} mm/d")

    # Fig. 5(b) exceedance counts (>3.9 and >5.5 m^3/s) by decade
    dec_ranges = [(1950, 1959), (1960, 1969), (1970, 1979), (1980, 1989), (1990, 1999), (2000, 2009), (2010, 2019), (2020, 2023)]
    c39 = [sum(1 for d, q, _ in rows if a <= d.year <= b and q > 3.9) for a, b in dec_ranges]
    c55 = [sum(1 for d, q, _ in rows if a <= d.year <= b and q > 5.5) for a, b in dec_ranges]
    print(f"  Q > 3.9 m3/s by decade (incl 2020-23): {c39} (1950-2019={sum(c39[:7])}, 2020-23={c39[7]}, total={sum(c39)}, post2000={sum(c39[5:])}/{sum(c39)}={100*sum(c39[5:])/sum(c39):.2f}%, excl20-23={sum(c39[5:7])}/{sum(c39[:7])}={100*sum(c39[5:7])/sum(c39[:7]):.2f}%)")
    print(f"  Q > 5.5 m3/s by decade (incl 2020-23): {c55} (1950-2019={sum(c55[:7])}, 2020-23={c55[7]}, total={sum(c55)}, post2000={sum(c55[5:])}/{sum(c55)}={100*sum(c55[5:])/sum(c55):.2f}%, excl20-23={sum(c55[5:7])}/{sum(c55[:7])}={100*sum(c55[5:7])/sum(c55[:7]):.2f}%)")

    # Mass-balance year (Aug 25 prev year to Aug 24 year) and correlations
    mb_ann = []
    mb_sum = []
    cal_run = []
    for y in range(1951, 2024):
        s_mb = sum(smb for d, _, smb in rows if dt.date(y - 1, 8, 25) <= d <= dt.date(y, 8, 24)) / 1000.0
        s_su = sum(smb for d, _, smb in rows if dt.date(y, 6, 16) <= d <= dt.date(y, 8, 24)) / 1000.0
        r_cal = sum(q * 0.0864 for d, q, _ in rows if d.year == y)
        mb_ann.append(s_mb)
        mb_sum.append(s_su)
        cal_run.append(r_cal)
    r_run_sum = pearson_r(cal_run, mb_sum)
    r_run_ann = pearson_r(cal_run, mb_ann)
    print(f"  MB-yr 1951-2023: mean={statistics.mean(mb_ann):.4f} m w.e./a, sum={sum(mb_ann):.3f} m w.e. (proves daily CSV is mm w.e. d^-1, NOT a^-1!)")
    print(f"  Pearson r(annual runoff, summer SMB) = {r_run_sum:+.4f} (Sec. 4.3 prints +0.96 vs Fig. S7 -0.96!)")
    print(f"  Pearson r(annual runoff, annual SMB) = {r_run_ann:+.4f}")

    # Geodetic windows
    print("  Geodetic SMB window checks (m w.e. a^-1):")
    def mean_window(d1, d2):
        vals = [smb for d, _, smb in rows if d1 <= d <= d2]
        # 365-day no-leap calendar rate
        return (sum(vals) / 1000.0) / (len(vals) / 365.0), len(vals)
    mb_map = {y: v for y, v in zip(range(1951, 2024), mb_ann)}
    print(f"    MB 2008-2019 (n=12): {statistics.mean(mb_map[y] for y in range(2008, 2020)):.4f}")
    print(f"    MB 2009-2019 (n=11): {statistics.mean(mb_map[y] for y in range(2009, 2020)):.4f}")
    for lbl, a, b in [
        ("Cal 2008-2019", dt.date(2008, 1, 1), dt.date(2019, 12, 31)),
        ("Oct 2008-Apr 2019", dt.date(2008, 10, 1), dt.date(2019, 4, 30)),
        ("Feb 2003-Oct 2009", dt.date(2003, 2, 1), dt.date(2009, 10, 31)),
        ("Jan 2010-Dec 2019", dt.date(2010, 1, 1), dt.date(2019, 12, 31)),
    ]:
        val, nd = mean_window(a, b)
        print(f"    {lbl:18s}: {val:.4f} ({nd} d = {nd/365:.3f} yr)")

    # 4. Albedo CSV
    print("\n[4. Independent recomputation on daily_surfheight_albedo_atSIGMA.csv]")
    arows = []
    with open(args.albedo_csv, encoding="utf-8-sig") as f:
        reader = csv.reader(f)
        ah = next(reader)
        print("  Header:", ah)
        for r in reader:
            y, mo, d = (int(x) for x in r[0].split("/"))
            arows.append((dt.date(y, mo, d), float(r[1]), float(r[2])))
    # Check which col is albedo (values in [0, 1])
    al_idx = 1 if max(x[1] for x in arows) <= 1.0 else 2
    vals_a = [x[al_idx] for x in arows]
    n_gt70 = sum(1 for v in vals_a if v > 0.70)
    nov_may = [v for d, x1, x2 in arows for v in ([x1] if al_idx == 1 else [x2]) if d.month in (11, 12, 1, 2, 3, 4, 5)]
    print(f"  Rows: {len(arows)} ({arows[0][0]} .. {arows[-1][0]}), col={ah[al_idx]}")
    apresent = {x[0] for x in arows}
    print(f"  2016-02-29 present={dt.date(2016,2,29) in apresent}, 2020-02-29 present={dt.date(2020,2,29) in apresent}")
    print(f"  albedo > 0.70: {n_gt70}/{len(arows)} ({100*n_gt70/len(arows):.1f}%), max={max(vals_a):.3f}, mean={statistics.mean(vals_a):.4f}")
    print(f"  Nov-May (n={len(nov_may)}): min={min(nov_may):.3f}, max={max(nov_may):.3f}, >0.70={sum(1 for v in nov_may if v>0.70)}/{len(nov_may)}")
    # Fit 55-day decay 2012-11-03..2012-12-27
    dec55 = [(x[al_idx]) for x in arows if dt.date(2012, 11, 3) <= x[0] <= dt.date(2012, 12, 27)]
    ts = list(range(len(dec55)))
    best = (1e9, 0.0, 0.0, 0.0)
    for k in range(550, 740):
        amin = k / 1000.0
        if amin >= min(dec55):
            continue
        ys = [math.log(v - amin) for v in dec55]
        mx, my = statistics.mean(ts), statistics.mean(ys)
        sl = sum((t - mx) * (y - my) for t, y in zip(ts, ys)) / sum((t - mx) ** 2 for t in ts)
        ic = my - sl * mx
        rmse = math.sqrt(statistics.mean((amin + math.exp(ic + sl * t) - v) ** 2 for t, v in zip(ts, dec55)))
        if rmse < best[0]:
            best = (rmse, amin, amin + math.exp(ic), -1.0 / sl)
    print(f"  55-day winter decay (n={len(dec55)}, {dec55[0]:.3f}->{dec55[-1]:.3f}): a0={best[2]:.4f}, a_min={best[1]:.3f}, tau={best[3]:.2f} d, RMSE={best[0]:.5f}")
    print(f"  Absorbed SW ratio (1-0.70)/(1-0.897) = {(1-0.70)/(1-0.897):.3f}x")

    # 5. Exact Fraction check of Eqs. (3)+(5) condensation double-counting
    print("\n[5. Exact Fraction mass-conservation check: Eqs. (3) & (5)]")
    ps, pr, m, rf, rt = F(0), F(10, 1000), F(30, 1000), F(5, 1000), F(2, 1000)
    for lbl, ev in [("Ev=-3 mm/d (sublimation)", F(-3, 1000)), ("Ev=+3 mm/d (condensation)", F(3, 1000))]:
        d_p = m + pr + max(ev, 0) - rf - rt
        b_p = ps - m + ev + rf + rt
        b_c = ps - m + min(ev, 0) + rf + rt
        print(f"  {lbl}: printed residual={(b_p+d_p)-(ps+pr+ev)} (=+max(Ev,0)), fixed residual={(b_c+d_p)-(ps+pr+ev)}")


if __name__ == "__main__":
    main()
