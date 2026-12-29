"""Independent verification script for legacy-61ac00803816.

Audits:
1. Primary editorial Crystals 2021, 11(10), 1171 (Crossref, raw PDF structure,
   HTML DOM counts, keyword scan, verbatim quotes).
2. Companion review Materials 2018, 11(6), 1008 (Crossref, HTML keyword counts,
   Section 4.1 quadruples [47], [32], [51], [52], Figure 4 caption, Eq. (1)-(2),
   and any occurrences of 'area').
3. Exact rational (Fraction) verification of all four quadruples under
   P_in = 100 mW/cm^2 with ±0.5 ULP rounding intervals, plus synthetic positive
   and negative interface-contract controls (no author code executed).
"""

import argparse
from dataclasses import dataclass, replace
from decimal import Decimal
from fractions import Fraction
import hashlib
import json
import os
import re

try:
    from bs4 import BeautifulSoup
except ImportError:
    BeautifulSoup = None

P_IN_NOMINAL = Fraction(100)  # mW/cm^2 (AM1.5G nominal)
ALLOWED_SCANS = frozenset({"reverse", "forward", "steady-state"})
ALLOWED_AREA_KINDS = frozenset({"aperture", "active"})


@dataclass(frozen=True)
class JVContract:
    voc_v: Fraction
    jsc_ma_cm2: Fraction
    ff: Fraction
    scan_mode: str
    area_cm2: Fraction
    area_kind: str
    irradiance: str


def half_last_digit(num_str: str) -> Fraction:
    s = num_str.strip()
    dec = len(s.split(".")[1]) if "." in s else 0
    return Fraction(1, 2 * 10**dec)


def parse_exact_pos(val) -> Fraction:
    if isinstance(val, bool) or val is None:
        raise ValueError("area/value must not be bool or None")
    if isinstance(val, float) and (val != val or val in (float("inf"), float("-inf"))):
        raise ValueError("non-finite float rejected")
    if isinstance(val, (int, str, Fraction)):
        return Fraction(val)
    if isinstance(val, Decimal):
        if not val.is_finite():
            raise ValueError("non-finite Decimal rejected")
        return Fraction(val)
    raise ValueError(f"unsupported numeric type: {type(val).__name__}")


def check_interface_a(voc, jsc, ff, scan_mode, area_cm2, area_kind, irradiance) -> JVContract:
    if irradiance != "AM1.5G-100mW/cm2":
        raise ValueError("irradiance must be AM1.5G-100mW/cm2")
    if scan_mode not in ALLOWED_SCANS:
        raise ValueError("scan direction or steady-state must be declared")
    if area_kind not in ALLOWED_AREA_KINDS:
        raise ValueError("area_kind must be aperture or active")
    a = parse_exact_pos(area_cm2)
    v = parse_exact_pos(voc)
    j = parse_exact_pos(jsc)
    f = parse_exact_pos(ff)
    if a <= 0:
        raise ValueError("area must be positive")
    if not (v > 0 and j > 0 and 0 < f < 1):
        raise ValueError("JV domain violation")
    return JVContract(v, j, f, scan_mode, a, area_kind, irradiance)


def compute_pce_pct(v: Fraction, j: Fraction, f: Fraction, p_in: Fraction = P_IN_NOMINAL) -> Fraction:
    # (V) * (mA/cm^2) * 1 / (mW/cm^2) * 100 = [mW/cm^2] / [mW/cm^2] * 100 = %
    return (v * j * f / p_in) * 100


def check_interface_b(rec: JVContract):
    if not isinstance(rec, JVContract):
        raise ValueError("JVContract instance required")
    checked = check_interface_a(
        rec.voc_v, rec.jsc_ma_cm2, rec.ff, rec.scan_mode,
        rec.area_cm2, rec.area_kind, rec.irradiance
    )
    return checked, compute_pce_pct(checked.voc_v, checked.jsc_ma_cm2, checked.ff)


def audit_sources(data_dir: str) -> None:
    print("=== 1. PRIMARY SOURCE HASHES ===")
    for fn in ("crossref_1171.json", "mdpi_1171.htm", "mdpi_1171.pdf", "crossref_1008.json", "mdpi_1008.htm"):
        fp = os.path.join(data_dir, fn)
        if not os.path.exists(fp):
            print(f"{fn}: MISSING")
            continue
        with open(fp, "rb") as f:
            b = f.read()
        print(f"{fn}: bytes={len(b)} sha256={hashlib.sha256(b).hexdigest()}")

    p_cr1 = os.path.join(data_dir, "crossref_1171.json")
    if os.path.exists(p_cr1):
        with open(p_cr1, "r", encoding="utf-8") as f:
            m = json.load(f)["message"]
        print("\n=== 2. CROSSREF 10.3390/cryst11101171 ===")
        print("title:", m.get("title"), "journal:", m.get("container-title"),
              "vol:", m.get("volume"), "issue:", m.get("issue"), "page:", m.get("page"))
        print("authors:", [f"{a.get('given', '')} {a.get('family', '')}".strip() for a in m.get("author", [])])
        print("issued:", m.get("issued", {}).get("date-parts"), "refs:", m.get("reference-count"))

    p_pdf1 = os.path.join(data_dir, "mdpi_1171.pdf")
    if os.path.exists(p_pdf1):
        with open(p_pdf1, "rb") as f:
            pb = f.read()
        print("\n=== 3. RAW PDF STRUCTURE (mdpi_1171.pdf) ===")
        print("header:", pb[:8].decode("ascii", errors="replace"),
              "page_objects:", len(re.findall(rb"/Type\s*/Page(?![sA-Za-z])", pb)),
              "image_objects:", len(re.findall(rb"/Subtype\s*/Image\b", pb)))

    kws = ["active area", "aperture", "cm2", "mA/cm2", "reverse", "forward",
           "steady", "Voc", "fill factor", "J-V", "hysteresis", "equation"]

    p_h1 = os.path.join(data_dir, "mdpi_1171.htm")
    if os.path.exists(p_h1) and BeautifulSoup is not None:
        with open(p_h1, "r", encoding="utf-8", errors="replace") as f:
            s1 = BeautifulSoup(f.read(), "lxml")
        for tag in s1.find_all(["style", "script"]):
            tag.decompose()
        b1 = s1.find(class_="html-body") or s1.find("article")
        t1_tight = " ".join(b1.get_text("").split())
        t1_space = " ".join(b1.get_text(" ").split())
        print("\n=== 4. HTML AUDIT (mdpi_1171.htm) ===")
        for cls in ("html-disp-formula", "html-table", "html-table_wrap", "html-fig", "html-inline-formula", "html-math"):
            print(f"class~{cls}: {len(s1.find_all(class_=re.compile(re.escape(cls))))}")
        print(f"<table> in body: {len(b1.find_all('table'))} (Publisher's Note only: {'Publisher’s Note' in ' '.join(t.get_text(' ') for t in b1.find_all('table'))})")
        print(f"<figure>={len(b1.find_all('figure'))}, <img>={len(b1.find_all('img'))}, <math>={len(b1.find_all('math'))}")
        print("keyword counts (tight text, case-insensitive):")
        for kw in kws:
            print(f"  {kw!r}: {len(re.findall(re.escape(kw), t1_tight, re.I))}")
        quotes1 = [
            "The organic perovskite solar cells based on MAPbI3 and FAPbI3 showed a surprising power conversion efficiency (PCE) of more than 25%, as opposed to their initial PCE of 3.8% a decade ago",
            "Even with the encapsulation, the lifetime could only be extended to several thousand hours",
            "device lifetime can be enhanced to more than one month",
            "extending the perovskite lifetime by more than 10-fold",
        ]
        print("verbatim quote checks (1171):")
        for q in quotes1:
            print(f"  {q in t1_tight or q in t1_space} :: {q}")

    p_h2 = os.path.join(data_dir, "mdpi_1008.htm")
    if os.path.exists(p_h2) and BeautifulSoup is not None:
        with open(p_h2, "r", encoding="utf-8", errors="replace") as f:
            s2 = BeautifulSoup(f.read(), "lxml")
        for tag in s2.find_all(["style", "script"]):
            tag.decompose()
        b2 = s2.find(class_="html-body") or s2.find("article")
        t2_tight = " ".join(b2.get_text("").split())
        t2_space = " ".join(b2.get_text(" ").split())
        print("\n=== 5. HTML AUDIT (mdpi_1008.htm - Materials 2018, 11, 1008) ===")
        print("keyword counts (tight text, case-insensitive):")
        for kw in kws + ["mask"]:
            print(f"  {kw!r}: {len(re.findall(re.escape(kw), t2_tight, re.I))}")
        area_hits = [m.group(0) for m in re.finditer(r".{0,45}\barea\b.{0,45}", t2_space, re.I)]
        print(f"all occurrences of word 'area' ({len(area_hits)}):")
        for h in area_hits:
            print(f"  -> {h}")
        quotes2 = [
            "from the initial efficiency of 3.8%",
            "short circuit current of 25.67 mA/cm2, fill factor of 78.14%, open circuit voltage of 1.0413 V and power conversion efficiency of about 24.82%",
            "open circuit voltage of 0.61 V, short circuit current of 21.2 mA/cm2, fill factor of 64.6% and exhibited power conversion efficiency of 8.12%",
            "high Voc of 0.525 V, Jsc of 24.1 mA/cm2, FF of 0.71, and PCE of 9.0%",
            "open circuit voltage (0.85 V), short circuit current (32.26 mA/cm2), fill-factor (74.02%), and power conversion efficiency (20.23%)",
            "J-V curves of the champion device measured using both forward and reverse scan mode at rate of 300 mV/s under the simulation of A.M 1.5 G, 100 mW/cm2",
        ]
        print("verbatim quote checks (1008, tight text):")
        for q in quotes2:
            norm_q = q.replace(" ", "")
            ok = (q in t2_tight) or (norm_q in t2_tight.replace(" ", ""))
            print(f"  {ok} :: {q}")
        disp_f = s2.find_all(class_=re.compile("html-disp-formula"))
        print(f"display formulas in 1008: {len(disp_f)}")
        for i, df in enumerate(disp_f, 1):
            print(f"  formula {i}: {' '.join(df.get_text(' ').split())}")


def run_arithmetic_and_controls() -> None:
    print("\n=== 6. EXACT-FRACTION VERIFICATION OF FOUR QUADRUPLES (P_in = 100 mW/cm^2) ===")
    rows = [
        ("[47] SCAPS CH3NH3SnI3/CuI", "1.0413", "25.67", "0.7814", "24.82", False),
        ("[32] (FA)0.75(MA)0.25SnI3", "0.61", "21.2", "0.646", "8.12", False),
        ("[51] 2D/3D FASnI3", "0.525", "24.1", "0.71", "9.0", True),
        ("[52] SCAPS ZnO/MASnI3/Cu2O", "0.85", "32.26", "0.7402", "20.23", True),
    ]
    for label, vs, js, fs, ps, expected_ok in rows:
        v, j, f, p_rep = Fraction(vs), Fraction(js), Fraction(fs), Fraction(ps)
        hv, hj, hf, hp = half_last_digit(vs), half_last_digit(js), half_last_digit(fs), half_last_digit(ps)
        p_calc = compute_pce_pct(v, j, f)
        lo = compute_pce_pct(v - hv, j - hj, f - hf)
        hi = compute_pce_pct(v + hv, j + hj, f + hf)
        plo, phi = p_rep - hp, p_rep + hp
        overlaps = not (phi < lo or plo > hi)
        assert overlaps == expected_ok, f"unexpected result for {label}"
        print(
            f"{label}: calc={float(p_calc):.4f}% band=[{float(lo):.3f}, {float(hi):.3f}] "
            f"rep={ps}% rep_band=[{float(plo):.3f}, {float(phi):.3f}] -> "
            f"{'consistent' if overlaps else 'INCONSISTENT'}"
        )
        if not overlaps:
            implied_pin = (v * j * f / p_rep) * 100
            print(f"   implied P_in = {float(implied_pin):.3f} mW/cm^2 (exact ratio {implied_pin.numerator}/{implied_pin.denominator})")
            # Check gap between intervals
            if plo > hi:
                print(f"   interval gap = {float(plo - hi):.4f} pp (rep above calc)")
            else:
                print(f"   interval gap = {float(lo - phi):.4f} pp (calc above rep)")

    print("\n=== 7. POSITIVE & NEGATIVE CONTRACT CONTROLS ===")
    sun = "AM1.5G-100mW/cm2"
    pos = check_interface_a("1.1", "25", "0.8", "reverse", "0.1", "aperture", sun)
    checked, eta = check_interface_b(pos)
    assert checked == pos and eta == Fraction(22)
    print(f"POSITIVE synthetic (1.1 V, 25 mA/cm^2, 0.8, 0.1 cm^2 aperture, reverse): PCE = {eta}% PASS")

    # Negative controls: bad areas
    for bad_area in (None, 0, -1, True, float("inf"), float("nan")):
        try:
            check_interface_a("1.1", "25", "0.8", "reverse", bad_area, "aperture", sun)
        except ValueError:
            print(f"REJECTED bad_area={bad_area!r}: PASS")
        else:
            raise AssertionError(f"should reject area={bad_area!r}")

    # Negative controls: missing area on all four literature rows
    for label, vs, js, fs, _, _ in rows:
        try:
            check_interface_a(vs, js, fs, "reverse", None, "aperture", sun)
        except ValueError:
            print(f"REJECTED missing_area for {label}: PASS")
        else:
            raise AssertionError(f"should reject missing area for {label}")

    # Negative controls: bypassed/corrupted JVContract passed to interface B
    for field_name, bad_val in [("scan_mode", None), ("area_kind", None), ("irradiance", None), ("area_cm2", Fraction(0))]:
        corrupted = replace(pos, **{field_name: bad_val})
        try:
            check_interface_b(corrupted)
        except ValueError:
            print(f"REJECTED interface_b with {field_name}={bad_val!r}: PASS")
        else:
            raise AssertionError(f"should reject corrupted {field_name}")

    # Negative control: editorial-style input (no scan, no area)
    try:
        check_interface_a("1.0", "25", "0.8", "unspecified", None, "unknown", sun)
    except ValueError:
        print("REJECTED editorial-style missing scan/area: PASS")
    else:
        raise AssertionError("should reject editorial-style input")

    print("ALL CHECKS PASSED")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-dir", default=None)
    args = parser.parse_args()
    if args.data_dir:
        audit_sources(args.data_dir)
    run_arithmetic_and_controls()


if __name__ == "__main__":
    main()
