#!/usr/bin/env python3
"""Independent verification of legacy-be0220429f34 against primary sources:
- Han et al. (2021) ESSD JATS/MathML XML (10.5194/essd-13-3513-2021) & Crossref metadata
- Huang et al. (2023) Atmosphere HTML (10.3390/atmos14091360) & Crossref metadata
- Pure-stdlib exact algebraic Student's t test (n=18, df=16), mass-conservation bounds,
  SEBS Eqs. (2), (6), (8), (9) checks, and domain-weight arithmetic.

Usage:
  python indep_verify_be0220429f34.py <sources_dir>
Pure Python standard library, single-threaded, zero local paths.
"""

import hashlib
import json
import math
import os
import re
import sys
from fractions import Fraction as F


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def student_t_two_tailed_p(t_val, df):
    """Two-tailed Student's t p-value via composite Simpson integration on [0, |t|]."""
    at = abs(t_val)
    if at == 0.0:
        return 1.0
    c = math.gamma((df + 1.0) / 2.0) / (math.sqrt(df * math.pi) * math.gamma(df / 2.0))
    n = 2000
    h = at / n
    s = 0.0
    for i in range(n + 1):
        x = i * h
        fx = c * (1.0 + (x * x) / df) ** (-(df + 1.0) / 2.0)
        w = 1.0 if i in (0, n) else (4.0 if i % 2 == 1 else 2.0)
        s += w * fx
    cdf_half = (h / 3.0) * s
    return max(0.0, min(1.0, 1.0 - 2.0 * cdf_half))


def main(src_dir):
    print("=== 1. PRIMARY SOURCE CHECKSUMS & CROSSREF CORRIGENDA ===")
    for fn in ("han2021_xml.xml", "huang2023_htm.html"):
        p = os.path.join(src_dir, fn)
        print(f"  {fn}: {os.path.getsize(p)} B, SHA-256={sha256_file(p)}")
    for label, fn in (("Han2021", "han2021_crossref.json"), ("Huang2023", "huang2023_crossref.json")):
        with open(os.path.join(src_dir, fn), encoding="utf-8") as f:
            msg = json.load(f)["message"]
        print(f"  Crossref {label}: DOI={msg.get('DOI')}, update-to={msg.get('update-to')}, updated-by={msg.get('updated-by')}")

    # 2. Han 2021 XML equations & quotes
    print("\n=== 2. HAN ET AL. (2021) ESSD XML EQUATIONS & PROSE ===")
    with open(os.path.join(src_dir, "han2021_xml.xml"), encoding="utf-8") as f:
        hxml = f.read()
    for i in (1, 2, 3, 4, 5, 6, 7, 8, 9, 10):
        eid = f"Ch1.E{i}"
        m = re.search(rf'<disp-formula[^>]*id="{eid}".*?</disp-formula>', hxml, re.S)
        if not m:
            m = re.search(rf'<mml:mlabeledtr[^>]*id="{eid}".*?</mml:mlabeledtr>', hxml, re.S)
        if m:
            raw = m.group(0)
            txt = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", raw))
            print(f"  {eid}: {txt}")
            if i in (2, 6, 8, 9):
                print(f"    raw({eid}): {raw[:500]}")

    htxt = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", hxml))
    for label, pat in [
        ("Abstract 496±23 & 1238.3", r"496\s*±\s*23.*?1238\.3\s*±\s*57\.6"),
        ("Sect 3.2 seasons 140/256/84/34", r"140\s*±\s*10.*?256\s*±\s*12.*?84\s*±\s*5.*?34\s*±\s*4"),
        ("Sect 5 515±22 & 1287.5", r"515\s*±\s*22.*?1287\.5\s*±\s*55\.0"),
        ("Sect 3.3 75.7%", r"75\.7\s*%"),
        ("Sect 3.3 -1.45/-5.52/+2.62", r"−\s*1\.45.*?−\s*5\.52.*?2\.62|-1\.45.*?-5\.52.*?2\.62"),
        ("Sect 3.3 spring/summer slopes", r"−\s*0\.82.*?−\s*0\.79|-0\.82.*?-0\.79"),
        ("Sect 3.1 NADORS MB quote", r"except at the NADORS station[^.]{0,120}"),
        ("Abstract R>0.9", r"exceeding 0\.9|larger than 0\.9"),
        ("Fig 6 caption", r"Figure 6\s*[^.]{0,200}winter\."),
        ("Sect 2.3 t-test df=n-2", r"n\s*−\s*2\s*degree|n\s*-\s*2\s*degree"),
        ("Sect 3.3 permafrost/glacier", r"permafrost|glacier meltwater|meltwater"),
    ]:
        m = re.search(pat, htxt, re.I)
        print(f"  [{label}]: {'FOUND: ' + m.group(0)[:180] if m else 'NOT FOUND'}")

    # Check exact wording around Fig 6 caption
    idx_f6 = htxt.find("Figure 6")
    if idx_f6 != -1:
        print(f"  [Fig 6 context]: {htxt[idx_f6:idx_f6+260]}")

    # Check exact wording around Table 1 inputs
    m_t1 = re.search(r'<table-wrap[^>]*id="Ch1\.T1".*?</table-wrap>', hxml, re.S)
    if m_t1:
        t1 = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", m_t1.group(0)))
        print(f"  [Table 1]: {t1[:500]}")

    # Check exact wording around NADORS
    for m in re.finditer(r"NADORS", htxt):
        s = htxt[max(0, m.start()-50):m.end()+90]
        if "MB" in s or "negative" in s or "except" in s or "0.9" in s:
            print(f"  [NADORS ctx]: {s}")

    # 3. CE1: Purely algebraic Student's t test (n=18, df=16)
    print("\n=== 3. [CE1] ALGEBRAIC STUDENT'S t TEST (n=18, df=16, S_xx=484.5) ===")
    n = 18
    df = n - 2
    s_xx = F(n * (n * n - 1), 12)  # 484.5 exact
    print(f"  S_xx = {s_xx} = {float(s_xx):.1f}, df = {df}")
    # Verify t_crit at 0.05 two-tailed via bisection
    lo, hi = 2.0, 2.2
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if student_t_two_tailed_p(mid, df) > 0.05:
            lo = mid
        else:
            hi = mid
    t_crit = 0.5 * (lo + hi)
    r2_crit = t_crit * t_crit / (t_crit * t_crit + df)
    print(f"  |t|_crit (2-tail, alpha=0.05, df=16) = {t_crit:.5f}, R2_crit = {r2_crit:.5f}")

    cases = [
        ("Entire TP (SD=23, Abstract/3.2)", 1.45, 23.0, n - 1),
        ("Entire TP (SD=23, pop)", 1.45, 23.0, n),
        ("Entire TP (SD=22, Sect. 5)", 1.45, 22.0, n - 1),
        ("Entire TP (SD=22, pop)", 1.45, 22.0, n),
        ("Entire TP half-ULP best (b=1.455, SD=21.5)", 1.455, 21.5, n - 1),
        ("Spring (b=-0.82, SD=10)", 0.82, 10.0, n - 1),
        ("Summer (b=-0.79, SD=12)", 0.79, 12.0, n - 1),
        ("Summer half-ULP best (b=0.795, SD=11.5)", 0.795, 11.5, n - 1),
        ("Autumn (b=+0.10, SD=5)", 0.10, 5.0, n - 1),
        ("Winter (b=+0.06, SD=4)", 0.06, 4.0, n - 1),
    ]
    for label, b, sd, denom in cases:
        r2 = (b * b * float(s_xx)) / (denom * sd * sd)
        t = math.sqrt(df * r2 / (1.0 - r2)) if r2 < 1.0 else float("inf")
        p = student_t_two_tailed_p(t, df)
        print(f"  {label}: R2={r2:.4f}, |t|={t:.4f}, p={p:.4f}, p<0.05={p < 0.05}")

    sd_req_s = math.sqrt((1.45 ** 2 * float(s_xx)) / ((n - 1) * r2_crit))
    sd_req_p = math.sqrt((1.45 ** 2 * float(s_xx)) / (n * r2_crit))
    print(f"  Max SD for b=-1.45 to reach p<0.05: sample={sd_req_s:.2f} mm, pop={sd_req_p:.2f} mm")

    # 4. CE2: Slope consistency arithmetic
    print("\n=== 4. [CE2] PARTITION WEIGHT ARITHMETIC ===")
    print(f"  Fig 7a printed 50/50 check: (-5.52 + 2.62)/2 = {(-5.52 + 2.62)/2:.4f} (vs printed -1.45)")
    print(f"  Fig 7a seasonal slope sum: -0.82 - 0.79 + 0.10 + 0.06 = {-0.82 - 0.79 + 0.10 + 0.06:.4f} (vs -1.45)")
    for label, ww in (("46.0/54.0 (Fig. 8)", 0.460), ("40.9/59.1 (Fig. 3/5)", 0.409), ("40.87/59.13", 0.4087)):
        bw = ww * (-5.52) + (1.0 - ww) * 2.62
        print(f"  Reweighted (-5.52, +2.62) at {label}: {bw:.4f} mm yr^-2")
    # Fig 8 visual slopes: check 0.46/0.54 vs 0.50/0.50 exact arithmetic
    for name, wv, ev, pub in (
        ("Fig 8a Rn (W m^-2/yr)", -0.28, -0.08, -0.17),
        ("Fig 8b Precip (mm/yr)", -0.001, 0.046, 0.024),
        ("Fig 8c Temp (C/yr)", -0.017, 0.020, 0.003),
    ):
        b46 = 0.46 * wv + 0.54 * ev
        b50 = 0.50 * wv + 0.50 * ev
        print(f"  {name}: pub={pub}, 0.46/0.54={b46:.5f}, 0.50/0.50={b50:.5f}")
    # 50/50 vs 46/54 on Fig 8 slopes if mentioned in XML
    for m in re.finditer(r"Figure 8[^.]{0,250}|−\s*0\.17|0\.024|0\.003", htxt):
        print(f"  [Fig8 XML]: {htxt[max(0,m.start()-30):m.end()+60]}")

    # 5. CE3: Mass conservation & 75.7% check
    print("\n=== 5. [CE3] MASS CONSERVATION & 75.7% SHARE ===")
    s_sum = 140 + 256 + 84 + 34
    ss = 140 + 256
    print(f"  Seasonal sum: 140+256+84+34 = {s_sum} mm (range [512, 516] under ±0.5/season)")
    print(f"  Abstract/3.2 (496) vs 514: +{s_sum - 496} mm; vs Sect.5 (515): +{515 - 496} mm")
    print(f"  Water volume checks: 515*2.5={515*2.5:.1f}, 22*2.5={22*2.5:.1f}; 495.32*2.5={495.32*2.5:.1f}, 23.04*2.5={23.04*2.5:.1f}")
    for label, ann, lo_d, hi_d in (
        ("496", 496, 495.5, 496.5),
        ("514", 514, 512.0, 516.0),
        ("515", 515, 514.5, 515.5),
    ):
        pct = 100.0 * ss / ann
        lo_p = 100.0 * (ss - 1.0) / hi_d
        hi_p = 100.0 * (ss + 1.0) / lo_d
        print(f"  396/{label} = {pct:.2f}% (half-ULP interval [{lo_p:.2f}%, {hi_p:.2f}%], vs printed 75.7%)")
    print(f"  Implied denominator 396/0.757 = {396/0.757:.2f} mm")

    # 6. CE4: SEBS Eqs. (2), (6), (8) numerical checks
    print("\n=== 6. [CE4] SEBS EQUATIONS NUMERICAL CHECKS ===")
    alpha, swd, lwd, eps, sigma, ts = 0.25, 250.0, 250.0, 0.92, 5.670374419e-8, 280.0
    rn_bug = (1.0 - alpha) * swd + lwd - eps * sigma * (ts ** 4)
    rn_phys = (1.0 - alpha) * swd + eps * lwd - eps * sigma * (ts ** 4)
    d_rn = rn_bug - rn_phys
    # Monthly ET equivalent (30 d * 86400 s / lambda_v 2.45e6 J/kg)
    lam_v = 2.45e6
    d_et_mo = d_rn * 30.0 * 86400.0 / lam_v
    print(f"  Eq.(2): rn_bug={rn_bug:.2f}, rn_phys={rn_phys:.2f}, bias=+{d_rn:.2f} W m^-2 (+{d_et_mo:.2f} mm/30d at lam=2.45 MJ/kg)")

    rho, cp, ustar, theta_v, kappa, g, H = 0.80, 1005.0, 0.35, 280.0, 0.4, 9.81, 120.0
    L_bug = (rho * cp * ustar ** 3 * theta_v) / (kappa * g * H)
    print(f"  Eq.(6): L_bug=+{L_bug:.2f} m (vs physical L=-{L_bug:.2f} m for convective H=+120 W m^-2)")

    h, z0m, z0h = 100.0, 0.05, 0.005
    lhs_target = math.log(h / (2.0 * z0h) + 1.0) * (math.log(h / (2.0 * z0m) + 1.0) / math.log(h / z0m + 1.0))
    z0h_eff_bug = h / (2.0 * (math.exp(lhs_target) - 1.0))
    pct_err = 100.0 * (z0h_eff_bug - z0h) / z0h
    print(f"  Eq.(8) flat terrain (z0m_eff=z0m): z0h_eff={z0h_eff_bug:.5f} m vs true {z0h:.5f} m (+{pct_err:.2f}%)")

    # 7. Huang et al. (2023) HTML checks
    print("\n=== 7. HUANG ET AL. (2023) ATMOSPHERE HTML CHECKS ===")
    with open(os.path.join(src_dir, "huang2023_htm.html"), encoding="utf-8", errors="replace") as f:
        uhtml = f.read()
    utxt = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", uhtml))
    for label, pat in [
        ("Area 2.5 million square meters", r"2\.5\s*million\s*square\s*meters"),
        ("Period 1981-2020", r"1981[–-]2020"),
        ("ERA5", r"ERA5"),
        ("mm-m / mm of depth", r"mm-m|depth of AET|mm of depth"),
        ("Box 25-45N, 70-120E", r"25°?N.{0,30}45°?N.{0,40}70°?E|70°?E.{0,30}120°?E"),
    ]:
        m = re.search(pat, utxt, re.I)
        print(f"  [{label}]: {'FOUND: ' + m.group(0)[:120] if m else 'NOT FOUND'}")

    print("\nALL INDEPENDENT CHECKS COMPLETE")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Usage: python indep_verify_be0220429f34.py <sources_dir>")
    main(sys.argv[1])
