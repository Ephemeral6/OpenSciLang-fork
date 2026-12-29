"""Independent verification of publicly accessible components of
pool/20261226-072813-gavinnull-9f3b (Treu et al., ESSD 16:1121-1136, 2024).

Covers:
  1. Crossref metadata check (corrigenda / updated-by).
  2. ISIMIP Caveat #55 API metadata and text.
  3. Exact rational derivation of no-intercept quadratic trend bias (C2b)
     under monthly-start, monthly-midpoint, and annual-mean conventions,
     with a with-intercept OLS control.
  4. PSMSL station 196 (Fort Denison 2) and station 65 (Sydney) RLR OLS rates.
  5. Watson (2022) HTML numeric and keyword checks.

Zenodo API endpoints (10359838, 15341523, 10354898) returned HTTP 403 and
were not bypassed; archived NetCDF and Zenodo source-code checks are therefore
excluded from this script.
"""

from fractions import Fraction
import json
import re
import sys
import urllib.request
import numpy as np


def fetch(url):
    req = urllib.request.Request(url, headers={"User-Agent": "OpenSciLang-audit/1.0"})
    with urllib.request.urlopen(req, timeout=25) as r:
        return r.read()


def ols_slope(xs, ys):
    xs = np.asarray(xs, dtype=float)
    ys = np.asarray(ys, dtype=float)
    mx, my = xs.mean(), ys.mean()
    return float(((xs - mx) * (ys - my)).sum() / ((xs - mx) ** 2).sum())


def c2b_exact(ts, base_n, end_slice, slope_true=2):
    t_b = sum(ts[:base_n]) / base_n
    y_b = slope_true * t_b
    ys = [slope_true * t - y_b for t in ts]
    S2 = sum(t * t for t in ts)
    S3 = sum(t * t * t for t in ts)
    S4 = sum(t * t * t * t for t in ts)
    Sy1 = sum(t * y for t, y in zip(ts, ys))
    Sy2 = sum(t * t * y for t, y in zip(ts, ys))
    det = S2 * S4 - S3 * S3
    b = (Sy1 * S4 - Sy2 * S3) / det
    a = (S2 * Sy2 - S3 * Sy1) / det
    end_ts = ts[end_slice]
    t_e = sum(end_ts) / len(end_ts)
    rise_fit = (b * t_e + a * t_e * t_e) - (b * t_b + a * t_b * t_b)
    rise_true = slope_true * (t_e - t_b)
    res_last = (b * ts[-1] + a * ts[-1] * ts[-1]) - ys[-1]
    return {
        "t_base": float(t_b),
        "y_base": float(y_b),
        "b": float(b),
        "a": float(a),
        "rise_fit": float(rise_fit),
        "rise_true": float(rise_true),
        "diff": float(rise_fit - rise_true),
        "pct": float((rise_fit - rise_true) / rise_true) * 100.0,
        "res_last": float(res_last),
        "bias_per_1": float((rise_fit - rise_true) / slope_true),
    }


def main():
    print("[1] Crossref metadata (10.5194/essd-16-1121-2024)")
    cr = json.loads(fetch("https://api.crossref.org/works/10.5194/essd-16-1121-2024").decode("utf-8"))["message"]
    print(f"volume={cr.get('volume')}, page={cr.get('page')}, update-to={cr.get('update-to')}, updated-by={cr.get('updated-by')}")

    print("\n[2] ISIMIP Caveat #55")
    cav = json.loads(fetch("https://data.isimip.org/api/v1/caveats/55/").decode("utf-8"))
    print(f"id={cav.get('id')}, severity={cav.get('severity')}, status={cav.get('status')}")
    print(f"created={cav.get('created')}, updated={cav.get('updated')}")
    desc = cav.get("description", "")
    for phrase in [
        "due to an oversight, the current dataset does not adhere to this specification",
        "The faulty signal is below 5cm for most of the stations",
        "1000",
        "unit",
    ]:
        print(f"  contains {phrase!r}: {phrase.lower() in desc.lower()}")

    print("\n[3] Exact rational C2b bias (pure linear 2 mm/yr, 1900-2015)")
    ts_m0 = [Fraction(k, 12) for k in range(116 * 12)]
    r_m0 = c2b_exact(ts_m0, 72, slice(110 * 12, None))
    print(f"monthly start (k/12):      t_b={r_m0['t_base']:.6f}, y_b={r_m0['y_base']:.6f}, b={r_m0['b']:.6f}, a={r_m0['a']:+.8f}, rise={r_m0['rise_fit']:.4f}/{r_m0['rise_true']:.4f}, diff={r_m0['diff']:.4f} ({r_m0['pct']:.3f}%), bias/1mm_yr={r_m0['bias_per_1']:.4f}")
    ts_mm = [Fraction(2 * k + 1, 24) for k in range(116 * 12)]
    r_mm = c2b_exact(ts_mm, 72, slice(110 * 12, None))
    print(f"monthly midpoint:          t_b={r_mm['t_base']:.6f}, y_b={r_mm['y_base']:.6f}, b={r_mm['b']:.6f}, a={r_mm['a']:+.8f}, rise={r_mm['rise_fit']:.4f}/{r_mm['rise_true']:.4f}, diff={r_mm['diff']:.4f} ({r_mm['pct']:.3f}%), bias/1mm_yr={r_mm['bias_per_1']:.4f}")
    ts_yr = [Fraction(k, 1) for k in range(116)]
    r_yr = c2b_exact(ts_yr, 6, slice(110, None))
    print(f"annual mean (k=0..115):    t_b={r_yr['t_base']:.6f}, y_b={r_yr['y_base']:.6f}, b={r_yr['b']:.6f}, a={r_yr['a']:+.8f}, rise={r_yr['rise_fit']:.4f}/{r_yr['rise_true']:.4f}, diff={r_yr['diff']:.4f} ({r_yr['pct']:.3f}%), bias/1mm_yr={r_yr['bias_per_1']:.4f}")
    # With-intercept control
    xs_f = [float(t) for t in ts_mm]
    ys_f = [float(2 * t - 2 * (sum(ts_mm[:72]) / 72)) for t in ts_mm]
    p2, p1, p0 = np.polyfit(xs_f, ys_f, 2)
    print(f"control (with intercept):  a={p2:.3e}, b={p1:.12f}, c={p0:.6f}")

    print("\n[4] PSMSL monthly RLR OLS rates")
    for sid, label in [(196, "Fort Denison 2"), (65, "Sydney")]:
        text = fetch(f"https://psmsl.org/data/obtaining/rlr.monthly.data/{sid}.rlrdata").decode("utf-8")
        rows = []
        for line in text.splitlines():
            parts = [p.strip() for p in line.split(";")]
            if len(parts) < 2:
                continue
            t, v = float(parts[0]), float(parts[1])
            if v == -99999:
                continue
            rows.append((t, int(np.floor(t)), v))
        sub = [r for r in rows if 1900.0 <= r[0] <= 2016.0]
        sub_w = [r for r in rows if 1915.5 <= r[0] <= 2015.99]
        print(f"PSMSL {sid} ({label}): n(1900-2015)={len(sub)}, range=[{sub[0][0]:.4f},{sub[-1][0]:.4f}]")
        print(f"  int-year OLS   = {ols_slope([r[1] for r in sub], [r[2] for r in sub]):.4f} mm/yr")
        print(f"  frac-year OLS  = {ols_slope([r[0] for r in sub], [r[2] for r in sub]):.4f} mm/yr")
        print(f"  1915.5-2015    = {ols_slope([r[0] for r in sub_w], [r[2] for r in sub_w]):.4f} mm/yr")

    print("\n[5] Watson (2022) HTML checks")
    wtxt = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", fetch("https://www.mdpi.com/2073-4433/13/1/95").decode("utf-8", "replace")))
    for label, pat in [
        ("115 mm rise", r"mid-1915 and mid-2020 is estimated at 115 mm"),
        ("69 mm AHD", r"2020 at Fort Denison is estimated at \+69 mm AHD"),
        ("Table 5 1-yr 1242", r"2020 1 1242"),
        ("Table 5 100-yr 1465", r"100 1465"),
    ]:
        print(f"  {label}: {'FOUND' if re.search(pat, wtxt, re.I) else 'missing'}")
    for kw in ["vertical land", "land motion", "subsidence", "GIA"]:
        print(f"  keyword {kw!r}: {len(re.findall(kw, wtxt, re.I))} hits")


if __name__ == "__main__":
    main()
