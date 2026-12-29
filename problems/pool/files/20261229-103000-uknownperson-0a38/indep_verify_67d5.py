"""Independent verification of pool/20261226-092808-gavinnull-67d5 (Geibel et al. 2022, ESSD 14, 3293-3312).

Pure Python standard library; single-threaded; no author code executed.
Reads GLAMOS r2021.zip directly in memory (via zipfile) and verifies row counts,
production dates, quadrature mb_error, literal Eq. (2) negative radicands, dens_q=6
density/error rules, Unteraar 1997-1999 inflation distribution, and mean impacts.
"""
from collections import Counter
import hashlib
import io
import math
import statistics
import urllib.request
import zipfile
from pathlib import Path

R2021_URL = "https://doi.glamos.ch/data/massbalance_point/massbalance_point_2021_r2021.zip"

def day_of_year(yyyymmdd: str) -> int:
    # Simple Gregorian DOY
    y, m, d = int(yyyymmdd[:4]), int(yyyymmdd[4:6]), int(yyyymmdd[6:8])
    leap = (y % 4 == 0 and (y % 100 != 0 or y % 400 == 0))
    mdays = [31, 29 if leap else 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
    return sum(mdays[:m - 1]) + d

def main():
    req = urllib.request.Request(R2021_URL, headers={"User-Agent": "Mozilla/5.0 (OpenSciLangVerifier/1.0)"})
    with urllib.request.urlopen(req, timeout=25) as resp:
        zbytes = resp.read()
    print(f"r2021.zip bytes={len(zbytes)}, sha16={hashlib.sha256(zbytes).hexdigest()[:16]}")

    rows = []
    nfiles = Counter()
    prod = Counter()
    glaciers = set()
    with zipfile.ZipFile(io.BytesIO(zbytes)) as zf:
        for info in sorted(zf.infolist(), key=lambda x: x.filename):
            parts = [p for p in info.filename.split("/") if p]
            if len(parts) < 2 or parts[-1].startswith(".") or not parts[-1].endswith(".dat"):
                continue
            cat = parts[-2]
            if cat not in ("annual", "winter", "intermediate"):
                continue
            nfiles[cat] += 1
            fn = parts[-1]
            glaciers.add(fn.split("_")[0])
            text = zf.read(info.filename).decode("latin-1")
            lines = text.splitlines()
            pdate = "other"
            for hl in lines[:6]:
                if "production-date" in hl:
                    pdate = hl.split("production-date")[1].split(";")[0].strip()
                    break
            for line in lines:
                if line.startswith("#") or not line.strip():
                    continue
                tok = line.split()
                i = next((j for j in range(1, len(tok) - 2) if len(tok[j]) == 8 and tok[j].isdigit() and len(tok[j + 2]) == 8 and tok[j + 2].isdigit()), None)
                if i is None:
                    prod["UNPARSED"] += 1
                    continue
                prod[pdate] += 1
                # columns starting at date0: date0, time0, date1, time1, period, dq, x, y, z, pq, raw, rho, densq, we, mq, mt, err, rerr, derr
                vals = tok[i:]
                rows.append({
                    "cat": cat, "fn": fn,
                    "d0": vals[0], "d1": vals[2], "period": float(vals[4]),
                    "z": float(vals[8]), "raw": float(vals[10]), "rho": float(vals[11]),
                    "densq": int(vals[12]), "we": float(vals[13]), "mq": int(vals[14]),
                    "mt": int(vals[15]), "err": float(vals[16]), "rerr": float(vals[17]),
                    "derr": float(vals[18]),
                })

    print(f"Files: {dict(nfiles)}, total rows: {len(rows)}, glaciers: {len(glaciers)}")
    print(f"Production dates: {dict(prod)}")

    max_quad_dev = max(abs(r["err"] - math.hypot(r["rerr"], r["derr"])) for r in rows)
    print(f"Max |mb_error - hypot(rerr, derr)| = {max_quad_dev:.4f} mm w.e.")

    # Literal Eq. (2): sigma_read^2 + (frac * we)^2? No! Eq. (2) prints sigma_reading^2 + sigma_density^2 * b (b in m w.e.!)
    # For table 1 fractions: dens_q=1 -> 1.5%, dens_q in (0,4,6) -> 12%, dens_q=5 -> 10% (Wait: check literal unit b in m w.e. and mm w.e.)
    neg_eq2_all = 0
    neg_eq2_ann = 0
    neg_dim_all = 0
    neg_dim_ann = 0
    for r in rows:
        if r["we"] < 0:
            frac = 0.015 if r["densq"] == 1 else (0.10 if r["densq"] == 5 else (0.12 if r["densq"] in (0, 4, 6) else 0.0))
            if frac > 0:
                sig_d = frac * abs(r["we"])
                if r["rerr"] ** 2 + (sig_d ** 2) * (r["we"] / 1000.0) < 0:
                    neg_eq2_all += 1
                    if r["cat"] == "annual":
                        neg_eq2_ann += 1
                if (r["rerr"] / 1000.0) ** 2 + (frac ** 2) * (r["we"] / 1000.0) < 0:
                    neg_dim_all += 1
                    if r["cat"] == "annual":
                        neg_dim_ann += 1
    print(f"Literal Eq. (2) negative radicand (sig_d=frac*|b|, b in m w.e.): all={neg_eq2_all}, annual={neg_eq2_ann}")
    print(f"Literal Eq. (2) negative radicand (frac dimless, b in m w.e.): all={neg_dim_all}, annual={neg_dim_ann}")

    # Check dens_q=6 winter/annual density & density_error
    w6 = [r for r in rows if r["cat"] == "winter" and r["densq"] == 6]
    a6 = [r for r in rows if r["cat"] == "annual" and r["densq"] == 6]
    w6_10pct = sum(1 for r in w6 if abs(r["derr"] - 0.10 * abs(r["raw"]) * r["rho"] / 100.0) <= 2.0)
    a6_10pct = sum(1 for r in a6 if abs(r["derr"] - 0.10 * abs(r["raw"]) * r["rho"] / 100.0) <= 2.0)
    w6_readme_rho = 0
    a6_eq539 = sum(1 for r in a6 if abs(r["rho"] - 539.0) <= 0.5)
    a6_lt539 = sum(1 for r in a6 if r["rho"] < 539.0)
    for r in w6:
        doy = day_of_year(r["d1"])
        rho_rm = 331.0 + 0.5959 * doy + 0.0121 * r["z"]
        if abs(r["rho"] - rho_rm) <= 2.0:
            w6_readme_rho += 1
    print(f"dens_q=6 winter n={len(w6)}: 10%_derr={w6_10pct}, README_rho={w6_readme_rho}")
    print(f"dens_q=6 annual n={len(a6)}: 10%_derr={a6_10pct}, rho==539={a6_eq539}, rho<539={a6_lt539}, mean_rho={statistics.mean(r['rho'] for r in a6):.2f}")

    # Unteraar 1997-1999 (annual)
    ua = [r for r in rows if r["fn"] == "unteraar_annual.dat" and 1997 <= int(r["d1"][:4]) <= 1999]
    ratios_derr = [r["derr"] / (0.02 * abs(r["we"])) for r in ua]
    infl = [r["err"] / math.hypot(r["rerr"], 0.02 * abs(r["we"])) for r in ua]
    true_errs = [math.hypot(r["rerr"], 0.02 * abs(r["we"])) for r in ua]
    print(f"\nUnteraar 1997-1999: n={len(ua)}, all dens_q=1? {all(r['densq']==1 for r in ua)}")
    print(f"  derr / (0.02*|we|): min={min(ratios_derr):.3f}, max={max(ratios_derr):.3f}")
    print(f"  mb_error inflation: min={min(infl):.3f}, median={statistics.median(infl):.3f}, max={max(infl):.3f}, >=9.5: {sum(1 for x in infl if x>=9.5)}, >=9.0: {sum(1 for x in infl if x>=9.0)}")
    print(f"  mean err: archived={statistics.mean(r['err'] for r in ua):.2f} vs 2%={statistics.mean(true_errs):.2f} (ratio={statistics.mean(r['err'] for r in ua)/statistics.mean(true_errs):.3f})")

    # Annual means: replace vs drop Unteraar 109 rows
    ann = [r for r in rows if r["cat"] == "annual"]
    ua_set = {id(r) for r in ua}
    ann90 = [r for r in ann if 1990 <= int(r["d1"][:4]) <= 1999]
    ann_drop = [r for r in ann if id(r) not in ua_set]
    ann90_drop = [r for r in ann90 if id(r) not in ua_set]
    ann_rep = [math.hypot(r["rerr"], 0.02 * abs(r["we"])) if id(r) in ua_set else r["err"] for r in ann]
    ann90_rep = [math.hypot(r["rerr"], 0.02 * abs(r["we"])) if id(r) in ua_set else r["err"] for r in ann90]
    abl = [r for r in ann if r["we"] < 0]
    abl_drop = [r for r in abl if id(r) not in ua_set]
    print(f"\nAnnual (n={len(ann)}): raw={statistics.mean(r['err'] for r in ann):.2f}, replaced={statistics.mean(ann_rep):.2f}, dropped(n={len(ann_drop)})={statistics.mean(r['err'] for r in ann_drop):.2f}, median={statistics.median(r['err'] for r in ann):.1f}")
    print(f"1990-1999 (n={len(ann90)}): raw={statistics.mean(r['err'] for r in ann90):.2f}, replaced={statistics.mean(ann90_rep):.2f}, dropped={statistics.mean(r['err'] for r in ann90_drop):.2f}")
    print(f"Ablation drop(n={len(abl_drop)}): mean_err={statistics.mean(r['err'] for r in abl_drop):.2f}, mean(err)/mean(|we|)={statistics.mean(r['err'] for r in abl_drop)/statistics.mean(abs(r['we']) for r in abl_drop)*100:.2f}%")

    # Row-level anomalies
    opp_sign = sum(1 for r in rows if (r["raw"] > 0 and r["we"] < 0) or (r["raw"] < 0 and r["we"] > 0))
    zero_raw_nz = sum(1 for r in rows if r["raw"] == 0 and r["we"] != 0)
    neg_per = sum(1 for r in rows if r["fn"] == "cantun_intermediate.dat" and r["period"] < 0)
    print(f"\nAnomalies: opp_sign={opp_sign}, zero_raw_nonzero_we={zero_raw_nz}, cantun_neg_period={neg_per}")

    # Peng 2022 seasonal closure check
    print(f"\nPeng 2022: -696 + 154 = {-696+154} (vs -482); (14*-372 + 27*-774)/41 = {(14*-372+27*-774)/41:.2f}; (14*170+27*150)/41 = {(14*170+27*150)/41:.2f}")

if __name__ == "__main__":
    main()
