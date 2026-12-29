"""Independent verification script for legacy-c2b674968557.

Audits Strader et al. (2025, ApJ 980, 124; arXiv:2501.05509v1):
1. Optional --data-dir check of Crossref JSON, arXiv LaTeX source
   (revised_main2.tex), and IOP published HTML (note: J1417 L_X formatting).
2. Exact isotropic luminosity conversion L = 4*pi*d^2*F using IAU 2012 B2
   parsec (1 au = 149597870700 m, 1 pc = 648000/pi au).
3. Rounding-interval distance inversion d = sqrt(L / (4*pi*F)) for all 3 bands,
   common X-ray interval vs. all 5 distances stated in the paper.
4. Corrected 5.4 kpc X-ray luminosities, J1417 ratio, L_X/L_gamma, and internal
   orbital controls (f(M), q, M_2, inclination i) plus positive/negative controls.
"""

import argparse
from decimal import Decimal, getcontext
import hashlib
import json
import math
import os
import re

getcontext().prec = 50

# IAU 2012 Resolution B2 exact definitions
AU_M = 149597870700.0
PC_CM = (648000.0 / math.pi) * AU_M * 100.0
# Nominal CODATA / IAU values
G_SI = 6.67430e-11
C_SI = 299792458.0
MSUN_KG = 1.98847e30
DAY_S = 86400.0


def area_cm2(d_kpc: float) -> float:
    if not (math.isfinite(d_kpc) and d_kpc > 0.0):
        raise ValueError("distance must be finite and positive")
    d_cm = d_kpc * 1e3 * PC_CM
    return 4.0 * math.pi * d_cm * d_cm


def audit_sources(data_dir: str) -> None:
    print("=== 1. PRIMARY SOURCE HASHES & TEXT CHECKS ===")
    for fn in ("crossref_ada897.json", "arxiv_2501_05509v1.tar.gz", "iop_ada897.html"):
        fp = os.path.join(data_dir, fn)
        if os.path.exists(fp):
            with open(fp, "rb") as f:
                b = f.read()
            print(f"{fn}: bytes={len(b)} sha256={hashlib.sha256(b).hexdigest()}")
    cr_fp = os.path.join(data_dir, "crossref_ada897.json")
    if os.path.exists(cr_fp):
        with open(cr_fp, "r", encoding="utf-8") as f:
            cr = json.load(f)["message"]
        print(
            f"Crossref: {cr.get('container-title')} vol={cr.get('volume')} "
            f"page={cr.get('page')} published={cr.get('published', {}).get('date-parts')}"
        )
    tex_fp = os.path.join(data_dir, "src", "revised_main2.tex")
    if os.path.exists(tex_fp):
        with open(tex_fp, "r", encoding="utf-8", errors="replace") as f:
            tex = f.read()
        checks = {
            "fermi_flux_lum": "3.4\\pm0.7) \\times 10^{-12}" in tex and "1.2\\pm0.2) \\times 10^{34}" in tex,
            "swift_flux_lum": "1.0\\pm0.6 \\times 10^{-13}" in tex and "1.3\\pm0.8\\times 10^{32}" in tex,
            "xmm_flux_lum": "4.0\\pm0.6 \\times 10^{-14}" in tex and "5.2\\pm0.8 \\times 10^{31}" in tex,
            "table2_LX_J1947": "0.52\\pm0.08" in tex,
            "table2_LX_J1417": "10.0^{+0.6}_{-0.4}" in tex,
            "table2_note": "All luminosities assume the light curve distance." in tex,
            "dist_NE2001_1.9": "1.9 kpc using the NE2001 model" in tex,
            "dist_YMW16_3.1": "3.1 kpc using the YMW16 model" in tex,
            "dist_FeH_5.05": "5.05\\pm0.32" in tex,
            "dist_LC_5.36": "5.36\\pm0.37" in tex,
            "dist_LC_5.4_0.3": "5.4\\pm0.3" in tex,
            "dist_LC_5.4_0.4": "5.4\\pm0.4" in tex,
            "dist_Gaia_5.7": "5.7^{+2.0}_{-1.3}" in tex,
        }
        for k, v in checks.items():
            print(f"  arXiv tex {k}: {v}")
        # Check XMM section sentence about distance
        idx = tex.find("5.2\\pm0.8 \\times 10^{31}")
        if idx != -1:
            print("  XMM §3.4 text:", " ".join(tex[max(0, idx - 80):idx + 120].split()))

    iop_fp = os.path.join(data_dir, "iop_ada897.html")
    if os.path.exists(iop_fp):
        with open(iop_fp, "r", encoding="utf-8", errors="replace") as f:
            iop = f.read()
        iop_plain = " ".join(re.sub(r"<[^>]+>", " ", iop).split())
        m_j1417 = re.search(r"L\s*X\s*.{0,160}", iop_plain)
        print("  IOP contains 'All luminosities assume the light-curve distance':", "All luminosities assume the light-curve distance" in iop_plain)
        m_j14b = re.search(r".{0,40}0\.52.{0,40}", iop_plain)
        print("  IOP Table 2 LX row snippet:", m_j14b.group(0) if m_j14b else "NOT_FOUND")
        for s in ("3.4 ± 0.7", "1.2 ± 0.2", "1.0 ± 0.6", "1.3 ± 0.8", "4.0 ± 0.6", "5.2 ± 0.8"):
            print(f"  IOP plain contains {s!r}: {s in iop_plain}")


def run_calculations() -> None:
    print("\n=== 2. LUMINOSITY CONVERSION & DISTANCE INVERSION (1 pc = IAU 2012 B2) ===")
    print(f"1 pc = {PC_CM:.10e} cm")
    a_54 = area_cm2(5.4)
    print(f"4*pi*(5.4 kpc)^2 = {a_54:.6e} cm^2")

    rows = [
        ("Fermi-LAT 0.1-100 GeV", 3.4e-12, 0.05e-12, 1.2e34, 0.05e34, True),
        ("Swift/XRT 1-10 keV", 1.0e-13, 0.05e-13, 1.3e32, 0.05e32, False),
        ("XMM MOS 1-10 keV", 4.0e-14, 0.05e-14, 5.2e31, 0.05e31, False),
    ]
    spans = {}
    for band, f, df, l_pr, dl, expect_54 in rows:
        l_54 = a_54 * f
        ratio = l_54 / l_pr
        d_point = math.sqrt(l_pr / (4.0 * math.pi * f)) / (1e3 * PC_CM)
        d_lo = math.sqrt((l_pr - dl) / (4.0 * math.pi * (f + df))) / (1e3 * PC_CM)
        d_hi = math.sqrt((l_pr + dl) / (4.0 * math.pi * (f - df))) / (1e3 * PC_CM)
        spans[band] = (d_lo, d_hi)
        in_54 = d_lo <= 5.4 <= d_hi
        assert in_54 == expect_54
        print(
            f"{band}: L(5.4)={l_54:.4e}, printed={l_pr:.2e}, L(5.4)/printed={ratio:.4f}, "
            f"d_pt={d_point:.3f} kpc, d_band=[{d_lo:.3f}, {d_hi:.3f}] kpc, contains_5.4={in_54}"
        )
        print(f"   L_printed / F_printed = {l_pr/f:.4e} cm^2")

    x_lo = max(spans[b][0] for b in spans if "keV" in b)
    x_hi = min(spans[b][1] for b in spans if "keV" in b)
    print(f"Common X-ray distance interval: [{x_lo:.3f}, {x_hi:.3f}] kpc")
    for label, d_val in [
        ("NE2001", 1.9),
        ("YMW16", 3.1),
        ("[Fe/H]=-0.5", 5.05),
        ("LC", 5.36),
        ("LC rounded", 5.4),
        ("Gaia", 5.7),
    ]:
        inside = x_lo <= d_val <= x_hi
        assert not inside
        print(f"  {label:12s} d={d_val:.2f} kpc: XMM L_X={area_cm2(d_val)*4.0e-14:.3e}, in_common_band={inside}")

    print("\n=== 3. CORRECTED 5.4 kpc X-RAY LUMINOSITIES & RATIOS ===")
    xmm_54 = a_54 * 4.0e-14
    xmm_err = a_54 * 0.6e-14
    swift_54 = a_54 * 1.0e-13
    swift_err = a_54 * 0.6e-13
    lat_54 = a_54 * 3.4e-12
    print(f"XMM L_X(5.4 kpc)   = ({xmm_54/1e32:.3f} +- {xmm_err/1e32:.3f}) x 10^32 erg/s")
    print(f"Swift L_X(5.4 kpc) = ({swift_54/1e32:.3f} +- {swift_err/1e32:.3f}) x 10^32 erg/s")
    print(f"J1417 / J1947 L_X: printed = {10.0/0.52:.2f}, corrected(5.4) = {10.0/(xmm_54/1e32):.2f}")
    print(f"L_X / L_gamma: printed = {5.2e31/1.2e34:.5f}, corrected(5.4) = {xmm_54/lat_54:.5f}")

    print("\n=== 4. INTERNAL ORBITAL CONTROLS ===")
    p_rv = 10.26506 * DAY_S
    k2 = 80.0e3
    pb = 10.26421 * DAY_S
    a_sin_i = 6.835 * C_SI
    f_m = p_rv * (k2**3) / (2.0 * math.pi * G_SI) / MSUN_KG
    k1 = 2.0 * math.pi * a_sin_i / pb
    q = k1 / k2
    print(f"f(M) = {f_m:.4f} Msun (printed 0.543 +- 0.007)")
    print(f"K1 = {k1/1e3:.2f} km/s, q = {q:.4f} (printed 0.182 +- 0.001)")
    assert abs(f_m - 0.543) < 0.007 and abs(q - 0.182) < 0.001
    for m1 in (1.4, 2.1):
        m2 = q * m1
        inc = math.degrees(math.asin((f_m * (1.0 + q) ** 2 / m1) ** (1.0 / 3.0)))
        print(f"  M1={m1:.1f} Msun -> M2={m2:.3f} Msun, i={inc:.1f} deg")

    print("\n=== 5. POSITIVE & NEGATIVE CONTROLS ===")
    # Positive control: exact round-trip inverse distance recovery
    d_test = 5.4
    f_test = 4.0e-14
    l_exact = area_cm2(d_test) * f_test
    d_rec = math.sqrt(l_exact / (4.0 * math.pi * f_test)) / (1e3 * PC_CM)
    assert abs(d_rec - d_test) < 1e-12
    print(f"POSITIVE round-trip d={d_test} -> L -> d_rec={d_rec:.12f}: PASS")
    # Negative controls: reject zero, negative, and NaN distances
    for bad_d in (0.0, -5.4, float("nan"), float("inf")):
        try:
            area_cm2(bad_d)
        except ValueError:
            print(f"NEGATIVE rejected d={bad_d}: PASS")
        else:
            raise AssertionError(f"Expected ValueError for {bad_d}")
    print("ALL CHECKS PASSED")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-dir", default=None)
    args = parser.parse_args()
    if args.data_dir:
        audit_sources(args.data_dir)
    run_calculations()


if __name__ == "__main__":
    main()
