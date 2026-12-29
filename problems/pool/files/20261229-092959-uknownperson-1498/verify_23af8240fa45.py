"""Independent verification script for legacy-23af8240fa45.

Audits:
1. Primary editorial metadata, raw PDF structure, HTML DOM counts, verbatim quotes,
   and keyword/digit-token scans for Crystals 2024, 14, 862 (optional --data-dir).
2. Gan et al. [2] (Crystals 2022, 12, 1194) metrology mentions and Table 1 check.
3. Exact-fraction reproduction of the synthetic PCE numerical examples, unit checks,
   input-domain rejections, and protocol comparator controls (no author code executed).
"""

import argparse
from dataclasses import dataclass, replace
from fractions import Fraction
import hashlib
import json
import os
import re
from typing import Tuple

try:
    from bs4 import BeautifulSoup
except ImportError:
    BeautifulSoup = None


@dataclass(frozen=True)
class CellReading:
    cell_id: str
    protocol: str
    area_type: str
    area_cm2: Fraction
    irrad_mw_cm2: Fraction
    pce: Fraction


ALLOWED_PROTOCOLS = frozenset({"reverse", "forward", "steady_state_mpp"})
ALLOWED_AREAS = frozenset({"aperture_mask", "active_electrode"})


def evaluate_pce(cell_id: str, p_max_mw, area_cm2, irrad_mw_cm2, protocol: str, area_type: str) -> CellReading:
    if not cell_id or not cell_id.strip():
        raise ValueError("empty cell_id")
    if any(not isinstance(v, (int, Fraction)) for v in (p_max_mw, area_cm2, irrad_mw_cm2)):
        raise ValueError("exact int or Fraction required")
    if protocol not in ALLOWED_PROTOCOLS:
        raise ValueError(f"unsupported protocol: {protocol}")
    if area_type not in ALLOWED_AREAS:
        raise ValueError(f"unsupported area_type: {area_type}")
    a = Fraction(area_cm2)
    e = Fraction(irrad_mw_cm2)
    p = Fraction(p_max_mw)
    if a <= 0 or e <= 0 or p < 0:
        raise ValueError("domain violation: need A > 0, E > 0, P_max >= 0")
    eta = p / (a * e)
    if eta > 1:
        raise ValueError(f"energy-balance violation: eta = {eta} > 1")
    return CellReading(cell_id, protocol, area_type, a, e, eta)


def power_from_jv(jsc_ma_cm2, voc_v, ff, area_cm2) -> Fraction:
    # Units: (mA/cm^2) * V * 1 * cm^2 = mA * V = mW
    return Fraction(jsc_ma_cm2) * Fraction(voc_v) * Fraction(ff) * Fraction(area_cm2)


def assert_same_setup(lhs: CellReading, rhs: CellReading) -> None:
    if (lhs.area_type, lhs.area_cm2, lhs.irrad_mw_cm2) != (rhs.area_type, rhs.area_cm2, rhs.irrad_mw_cm2):
        raise ValueError("setup mismatch (area_type, area_cm2, or irrad_mw_cm2)")


def efficiency_diff(lhs: CellReading, rhs: CellReading) -> Fraction:
    assert_same_setup(lhs, rhs)
    if lhs.protocol != rhs.protocol:
        raise ValueError("protocol mismatch for ranking")
    return lhs.pce - rhs.pce


def hysteresis_ratio(rev: CellReading, fwd: CellReading) -> Fraction:
    assert_same_setup(rev, fwd)
    if rev.cell_id != fwd.cell_id:
        raise ValueError("device mismatch for hysteresis")
    if (rev.protocol, fwd.protocol) != ("reverse", "forward"):
        raise ValueError("must pair reverse and forward scans")
    if rev.pce <= 0:
        raise ValueError("reverse PCE must be positive")
    return (rev.pce - fwd.pce) / rev.pce


def audit_sources(data_dir: str) -> None:
    print("=== 1. PRIMARY SOURCE HASHES ===")
    expected = ("crossref_862.json", "mdpi_862.htm", "mdpi_862.pdf", "crossref_1194.json", "mdpi_1194.htm")
    for name in expected:
        fp = os.path.join(data_dir, name)
        if not os.path.exists(fp):
            print(f"{name}: MISSING")
            continue
        with open(fp, "rb") as f:
            raw = f.read()
        print(f"{name}: bytes={len(raw)} sha256={hashlib.sha256(raw).hexdigest()}")

    cr_path = os.path.join(data_dir, "crossref_862.json")
    if os.path.exists(cr_path):
        with open(cr_path, "r", encoding="utf-8") as f:
            msg = json.load(f)["message"]
        print("\n=== 2. CROSSREF 10.3390/cryst14100862 ===")
        print("title:", msg.get("title"))
        print("journal:", msg.get("container-title"), "vol:", msg.get("volume"), "issue:", msg.get("issue"), "page:", msg.get("page"))
        print("type:", msg.get("type"), "issued:", msg.get("issued", {}).get("date-parts"))
        print("authors:", [f"{a.get('given', '')} {a.get('family', '')}".strip() for a in msg.get("author", [])])
        print("reference_count:", msg.get("reference-count"))

    pdf_path = os.path.join(data_dir, "mdpi_862.pdf")
    if os.path.exists(pdf_path):
        with open(pdf_path, "rb") as f:
            pdf_bytes = f.read()
        page_objs = re.findall(rb"/Type\s*/Page(?![sA-Za-z])", pdf_bytes)
        img_objs = re.findall(rb"/Subtype\s*/Image\b", pdf_bytes)
        print("\n=== 3. RAW PDF STRUCTURE (mdpi_862.pdf) ===")
        print(f"header={pdf_bytes[:8].decode('ascii', errors='replace')}, page_objects={len(page_objs)}, image_objects={len(img_objs)}")

    htm_path = os.path.join(data_dir, "mdpi_862.htm")
    if os.path.exists(htm_path) and BeautifulSoup is not None:
        with open(htm_path, "r", encoding="utf-8", errors="replace") as f:
            soup = BeautifulSoup(f.read(), "lxml")
        for tag in soup.find_all(["style", "script"]):
            tag.decompose()
        print("\n=== 4. HTML AUDIT (mdpi_862.htm) ===")
        for cls in ("html-disp-formula", "html-table", "html-table_wrap", "html-fig", "html-inline-formula", "html-math"):
            print(f"class~{cls}: {len(soup.find_all(class_=re.compile(re.escape(cls))))}")
        body = soup.find(class_="html-body") or soup.find("article")
        body_text = " ".join(body.get_text(" ").split())
        # Split body prose before References list for separate accounting
        parts = re.split(r"\bReferences\b", body_text, maxsplit=1)
        main_prose = parts[0]
        refs_text = parts[1] if len(parts) > 1 else ""
        print(f"body_chars={len(body_text)}, main_prose_chars={len(main_prose)}, refs_chars={len(refs_text)}")
        print(f"<table> in body: {len(body.find_all('table'))} (contains Disclaimer only: {'Disclaimer' in ' '.join(t.get_text(' ') for t in body.find_all('table'))})")
        print(f"<figure> in body: {len(body.find_all('figure'))}, <img> in body: {len(body.find_all('img'))}, <math> in body: {len(body.find_all('math'))}")
        kws = ["area", "aperture", "active", "scan", "forward", "reverse", "hysteresis",
               "steady", "mpp", "j-v", "j–v", "fill factor", "efficiency", "pce",
               "%", "cm2", "cm 2", "table", "figure", "="]
        print("keyword counts (main_prose | full_body, case-insensitive):")
        for kw in kws:
            if kw.isalpha():
                cm = len(re.findall(r"\b" + re.escape(kw) + r"\b", main_prose, re.I))
                cb = len(re.findall(r"\b" + re.escape(kw) + r"\b", body_text, re.I))
            else:
                cm = len(re.findall(re.escape(kw), main_prose, re.I))
                cb = len(re.findall(re.escape(kw), body_text, re.I))
            print(f"  {kw!r}: {cm} | {cb}")
        print("digit tokens in main_prose:", re.findall(r"\S*\d\S*", main_prose))
        quotes = [
            "perovskite solar cells (PSCs) present a sustainable and clean solution with the advantage of low cost, high power conversion efficiency (PCE) and easy processing features",
            "could replace the traditional n-i-p structure with higher efficiency and stability",
            "effectively improved the carrier transport efficiency",
            "may be regarded as a status report, providing a summary of the progress achieved over the last five years",
            "could improve the surface morphology and crystallinity of the films as well as the performance of PSCs",
            "first-principles calculation",
            "simulated",
            "through simulations",
        ]
        print("verbatim quote checks:")
        for q in quotes:
            print(f"  {q in body_text} :: {q}")

    gan_path = os.path.join(data_dir, "mdpi_1194.htm")
    if os.path.exists(gan_path) and BeautifulSoup is not None:
        with open(gan_path, "r", encoding="utf-8", errors="replace") as f:
            s2 = BeautifulSoup(f.read(), "lxml")
        for tag in s2.find_all(["style", "script"]):
            tag.decompose()
        b2 = s2.find(class_="html-body") or s2.find("article")
        t2 = " ".join(b2.get_text(" ").split())
        print("\n=== 5. GAN ET AL. [2] (Crystals 2022, 12, 1194) ===")
        for label, pat in [
            ("shading_area", r".{0,80}effective area of shading.{0,80}"),
            ("irradiance", r".{0,60}AM\s*1\.5G\s*\(100\s*mW/cm.{0,60}"),
            ("mpp_stability", r".{0,40}4100\s*s\s*MPP.{0,80}"),
        ]:
            m = re.search(pat, t2, re.I)
            print(f"  {label}: {m.group(0) if m else 'NOT FOUND'}")
        for kw in ("forward", "reverse", "hysteresis"):
            hits = list(re.finditer(r"\b" + kw + r"\b", t2, re.I))
            print(f"  count({kw!r}) in full body incl. refs: {len(hits)}")
            for h in hits[:4]:
                print(f"    -> {t2[max(0, h.start()-40):h.end()+50]}")
        # Check Gan et al. Table 1 arithmetic (nominal 100 mW/cm^2)
        rows = [
            ("0% FAHCOO", Fraction("1.03"), Fraction("23.22"), Fraction("0.6949"), Fraction("16.69")),
            ("1% FAHCOO", Fraction("1.01"), Fraction("21.65"), Fraction("0.7527"), Fraction("16.60")),
            ("5% FAHCOO", Fraction("1.05"), Fraction("24.27"), Fraction("0.7495"), Fraction("19.04")),
            ("10% FAHCOO", Fraction("1.06"), Fraction("23.42"), Fraction("0.7344"), Fraction("18.30")),
        ]
        print("  Table 1 Jsc*Voc*FF check vs reported PCE (%):")
        for lbl, voc, jsc, ff, rep in rows:
            calc = float(voc * jsc * ff)
            diff = calc - float(rep)
            print(f"    {lbl}: calc={calc:.2f}% reported={float(rep):.2f}% diff={diff:+.2f} pp")


def run_synthetic_pce_checks() -> None:
    print("\n=== 6. SYNTHETIC PCE EXACT-FRACTION VERIFICATION ===")
    a_mask = Fraction(1, 10)      # 0.1 cm^2
    a_active = Fraction(9, 100)   # 0.09 cm^2
    e_std = Fraction(100)         # 100 mW/cm^2

    p_rev = power_from_jv(25, Fraction(11, 10), Fraction(4, 5), a_mask)
    rev = evaluate_pce("cell_A", p_rev, a_mask, e_std, "reverse", "aperture_mask")
    alt = evaluate_pce("cell_A", p_rev, a_active, e_std, "reverse", "active_electrode")
    p_fwd = power_from_jv(25, Fraction(105, 100), Fraction(7, 10), a_mask)
    fwd = evaluate_pce("cell_A", p_fwd, a_mask, e_std, "forward", "aperture_mask")
    ss = evaluate_pce("cell_A", 2, a_mask, e_std, "steady_state_mpp", "aperture_mask")
    other = evaluate_pce("cell_B", 2, a_mask, e_std, "reverse", "aperture_mask")

    assert p_rev == Fraction(11, 5)
    assert rev.pce == Fraction(11, 50)
    assert alt.pce == Fraction(11, 45)
    assert alt.pce / rev.pce == Fraction(10, 9)
    assert fwd.pce == Fraction(147, 800)
    hi = hysteresis_ratio(rev, fwd)
    assert hi == Fraction(29, 176)
    assert ss.pce == Fraction(1, 5)
    assert rev.pce - ss.pce == Fraction(1, 50)
    assert efficiency_diff(rev, other) == Fraction(1, 50)

    print(f"P_rev = {p_rev} mW ({float(p_rev):.6f})")
    print(f"eta_rev (mask 0.1 cm^2) = {rev.pce} ({float(rev.pce)*100:.4f}%)")
    print(f"eta_alt (active 0.09 cm^2) = {alt.pce} ({float(alt.pce)*100:.4f}%), ratio = {alt.pce/rev.pce}")
    print(f"eta_fwd = {fwd.pce} ({float(fwd.pce)*100:.4f}%)")
    print(f"hysteresis_index = {hi} ({float(hi):.8f})")
    print(f"eta_ss = {ss.pce} ({float(ss.pce)*100:.4f}%), rev - ss = {rev.pce - ss.pce}")
    print(f"rank_gap(cell_A rev, cell_B rev) = {efficiency_diff(rev, other)}")

    assert hysteresis_ratio(rev, replace(rev, protocol="forward")) == 0
    print("positive control (zero hysteresis when rev == fwd copy): PASS")
    print("positive control (zero power -> eta=0 accepted): PASS")
    assert evaluate_pce("cell_0", 0, a_mask, e_std, "steady_state_mpp", "aperture_mask").pce == 0

    print("\n=== 7. NEGATIVE CONTROLS (INPUT & COMPARATOR REJECTIONS) ===")
    bad_inputs = [
        ("zero_area", ("cell_A", p_rev, 0, e_std, "reverse", "aperture_mask")),
        ("negative_irradiance", ("cell_A", p_rev, a_mask, -100, "reverse", "aperture_mask")),
        ("negative_power", ("cell_A", -1, a_mask, e_std, "reverse", "aperture_mask")),
        ("undeclared_protocol", ("cell_A", p_rev, a_mask, e_std, "unknown", "aperture_mask")),
        ("undeclared_area_type", ("cell_A", p_rev, a_mask, e_std, "reverse", "total_substrate")),
        ("eta_gt_1", ("cell_A", 11, a_mask, e_std, "reverse", "aperture_mask")),
        ("float_rejected", ("cell_A", 2.2, a_mask, e_std, "reverse", "aperture_mask")),
    ]
    for label, args in bad_inputs:
        try:
            evaluate_pce(*args)
        except ValueError as exc:
            print(f"REJECTED {label}: {exc}")
        else:
            raise AssertionError(f"Expected ValueError for {label}")

    bad_pairs = [
        ("rank_scan_mismatch", efficiency_diff, rev, fwd),
        ("rank_area_mismatch", efficiency_diff, rev, alt),
        ("rank_ss_mismatch", efficiency_diff, rev, ss),
        ("rank_irrad_mismatch", efficiency_diff, rev, replace(rev, irrad_mw_cm2=Fraction(99))),
        ("rank_area_type_mismatch", efficiency_diff, rev, replace(rev, area_type="active_electrode")),
        ("hyst_device_mismatch", hysteresis_ratio, other, fwd),
        ("hyst_order_mismatch", hysteresis_ratio, fwd, rev),
        ("hyst_zero_rev", hysteresis_ratio, replace(rev, pce=Fraction(0)), fwd),
    ]
    for label, fn, lhs, rhs in bad_pairs:
        try:
            fn(lhs, rhs)
        except ValueError as exc:
            print(f"REJECTED {label}: {exc}")
        else:
            raise AssertionError(f"Expected ValueError for {label}")

    print("ALL CHECKS PASSED")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-dir", default=None, help="Optional directory containing downloaded source files.")
    args = parser.parse_args()
    if args.data_dir:
        audit_sources(args.data_dir)
    run_synthetic_pce_checks()


if __name__ == "__main__":
    main()
