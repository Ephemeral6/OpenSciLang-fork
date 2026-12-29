#!/usr/bin/env python3
"""Independent verification of legacy-a33aa2415bb0 (chemnav-ether, arXiv:2601.17084v1).

Live-fetches:
  - arXiv:2601.17084v1 e-print source (main.tex, checking Table 3/4, p. 4 means, interaction)
  - Pinned ChemNavigator@8db0e393b94424904f676e36acc1eb15cd44b0ba files (read-only)
And computes using exact fractions.Fraction + 50-digit mpmath:
  1. p. 4 orbital-mean identity: -2.64 - (-5.55) = 2.91 vs 2.95 (gap >= 0.025 eV > 3*0.005).
  2. Table 3 N=148 sample-size check, weighted means, and SS_tot rounding intervals (ddof=1).
  3. Cohen's d (Eq. 1-2) half-ULP rounding envelopes across all 6 rows vs reported values.
  4. Amine two-sided Welch t/p rounding envelope (vs 0.042 & Holm).
  5. Interaction term for expected gap 1.93 eV vs 1.97 eV (0.73 eV vs 0.69 eV).
Single-threaded, low RAM. Never executes upstream code.
"""
from __future__ import annotations

import hashlib
import io
import math
import tarfile
import urllib.request
from fractions import Fraction as F

import mpmath as mp

mp.mp.dps = 50
UA = {"User-Agent": "OpenSciLang-Verifier/1.0"}
GH_BASE = "https://raw.githubusercontent.com/Iman-Peivaste/ChemNavigator/8db0e393b94424904f676e36acc1eb15cd44b0ba/"


def fetch(url: str, timeout: int = 45) -> bytes:
    with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=timeout) as r:
        return r.read()


def welch_p_two_sided(t_abs: mp.mpf, df: mp.mpf) -> mp.mpf:
    x = df / (df + t_abs * t_abs)
    return mp.betainc(df / 2, mp.mpf("0.5"), 0, x, regularized=True)


def sstot_interval(n1: int, m1: F, s1: F, n2: int, m2: F, s2: F, eps: F = F(1, 200)):
    """Conservative interval for SS_tot = (n1-1)s1^2 + (n2-1)s2^2 + (n1*n2/(n1+n2))*(m1-m2)^2."""
    s1_lo, s1_hi = max(F(0), s1 - eps), s1 + eps
    s2_lo, s2_hi = max(F(0), s2 - eps), s2 + eps
    dm = abs(m1 - m2)
    dm_lo, dm_hi = max(F(0), dm - 2 * eps), dm + 2 * eps
    c = F(n1 * n2, n1 + n2)
    lo = (n1 - 1) * s1_lo**2 + (n2 - 1) * s2_lo**2 + c * dm_lo**2
    hi = (n1 - 1) * s1_hi**2 + (n2 - 1) * s2_hi**2 + c * dm_hi**2
    return float(lo), float(hi)


def cohend_interval(n1: int, m1: F, s1: F, n2: int, m2: F, s2: F, eps: F = F(1, 200)):
    """Conservative rounding interval for Cohen's d using pooled sample SD (ddof=1)."""
    dm = abs(m1 - m2)
    dm_lo, dm_hi = max(F(0), dm - 2 * eps), dm + 2 * eps
    s1_lo, s1_hi = max(F(0), s1 - eps), s1 + eps
    s2_lo, s2_hi = max(F(0), s2 - eps), s2 + eps
    sp_lo = math.sqrt(float(((n1 - 1) * s1_lo**2 + (n2 - 1) * s2_lo**2) / (n1 + n2 - 2)))
    sp_hi = math.sqrt(float(((n1 - 1) * s1_hi**2 + (n2 - 1) * s2_hi**2) / (n1 + n2 - 2)))
    return float(dm_lo) / sp_hi, float(dm_hi) / sp_lo


def main() -> None:
    print("=== 1. ARXIV:2601.17084v1 SOURCE & TABLE 3 EXTRACTION ===")
    raw = fetch("https://arxiv.org/e-print/2601.17084v1")
    tf = tarfile.open(fileobj=io.BytesIO(raw), mode="r:*")
    tex_names = [m.name for m in tf.getmembers() if m.name.endswith(".tex")]
    tex = "".join(tf.extractfile(n).read().decode("utf-8", errors="ignore") for n in tex_names)
    for tok in ["1.42", "0.042", "1.93", "1.97", "2.95", "-5.55", "-2.64", "1.94", "1.41"]:
        print(f"  token {tok!r:8s}: count={tex.count(tok)}")
    # Print Table 3 excerpt cleanly
    i3 = tex.find("label{tab:design_rules}")
    if i3 < 0:
        i3 = tex.find("Ether")
    for needle in ["Ether &", "Halogen", "Amine", "Carbonyl", "Conjugation", "Cyano"]:
        idx = tex.find(needle)
        if idx >= 0:
            line = tex[max(0, idx - 10) : idx + 150].splitlines()[0]
            print(f"  TEX {needle:12s}: {line}")

    print("\n=== 2. ORBITAL MEAN IDENTITY & TABLE 3 WEIGHTED MEANS ===")
    # p. 4 Dataset Overview: E_g = 2.95 +- 0.72, HOMO = -5.55 +- 0.48, LUMO = -2.64 +- 0.72
    diff_p4 = F("-2.64") - F("-5.55")
    gap_p4 = F("2.95") - diff_p4
    print(f"  p.4 LUMO - HOMO = {float(diff_p4):.2f} eV vs E_g = 2.95 eV (gap = {float(gap_p4):.2f} eV > 3*0.005=0.015)")

    # Print Table 1 vacuum/solvated control & Table 2 B3LYP MAE control
    print(f"  Table 1 control: +0.013 - (-0.016) = {float(F('0.013')-F('-0.016')):.3f} eV; Table 2 B3LYP: 0.73+0.71={float(F('0.73')+F('0.71')):.2f} eV")

    # Parse Table 3 rows verbatim from main.tex via regex
    import re
    pat = re.compile(
        r"^(Ether linkages|Carbonyl groups|Halogen substituents|Amine groups|Extended conjugation|Cyano groups)"
        r"\s*&\s*([^&]+?)\s*&\s*\$([-0-9.]+)\s*\\pm\s*([0-9.]+)\$\s*&\s*\$([-0-9.]+)\s*\\pm\s*([0-9.]+)\$"
        r"\s*&\s*(\d+)\s*&\s*(\d+)\s*&\s*\$([+-]?[0-9.]+)\$",
        re.M,
    )
    rows = []
    for m in pat.finditer(tex):
        nm, prop, m1s, s1s, m2s, s2s, n1s, n2s, ds = m.groups()
        rows.append((nm, int(n1s), F(m1s), F(s1s), int(n2s), F(m2s), F(s2s), abs(F(ds)), prop.strip()))
    assert len(rows) == 6, f"Expected 6 Table 3 rows, got {len(rows)}"
    print("\n=== 3. SS_tot, COHEN'S d ENVELOPES & WELCH p (Table 3, parsed verbatim) ===")
    for nm, n1, m1, s1, n2, m2, s2, d_rep, prop in rows:
        assert n1 + n2 == 148
        wmean = (n1 * m1 + n2 * m2) / 148
        ss_lo, ss_hi = sstot_interval(n1, m1, s1, n2, m2, s2)
        d_lo, d_hi = cohend_interval(n1, m1, s1, n2, m2, s2)
        d_ok = (d_lo <= float(d_rep) + 0.005) and (float(d_rep) - 0.005 <= d_hi)
        # Welch t/p at nominal values
        dm = abs(m1 - m2)
        se = mp.sqrt(mp.mpf(str(float(s1**2))) / n1 + mp.mpf(str(float(s2**2))) / n2)
        t_nom = mp.mpf(str(float(dm))) / se
        v1 = mp.mpf(str(float(s1**2))) / n1
        v2 = mp.mpf(str(float(s2**2))) / n2
        df_nom = (v1 + v2) ** 2 / (v1**2 / (n1 - 1) + v2**2 / (n2 - 1))
        p_nom = float(welch_p_two_sided(t_nom, df_nom))
        print(f"  {nm:20s} ({prop:12s}): mean148={float(wmean):+.4f}, SS_tot=[{ss_lo:.2f}, {ss_hi:.2f}], d=[{d_lo:.4f}, {d_hi:.4f}] vs {float(d_rep):.2f} (in={d_ok}), Welch p_nom={p_nom:.5f}")

    # Worst-case minimum Welch p for Amine within half-ULP rounding (n1=5, n2=143)
    eps = F(1, 200)
    dm_max = mp.mpf(str(float(abs(F("-5.12") - F("-5.57")) + 2 * eps)))
    s1_min = mp.mpf(str(float(F("0.45") - eps)))
    s2_min = mp.mpf(str(float(F("0.48") - eps)))
    v1m, v2m = s1_min**2 / 5, s2_min**2 / 143
    t_max = dm_max / mp.sqrt(v1m + v2m)
    df_m = (v1m + v2m) ** 2 / (v1m**2 / 4 + v2m**2 / 142)
    p_amine_min = float(welch_p_two_sided(t_max, df_m))
    print(f"  Amine min-possible Welch p under half-ULP rounding = {p_amine_min:.5f} (reported Holm 0.042)")

    print("\n=== 4. INTERACTION TERM & PINNED GITHUB FILES ===")
    # Check Ether + Conjugation additive expectation vs observed 2.66 eV (from main.tex)
    print(f"  Interaction gap: 2.66 - 1.93 = {float(F('2.66')-F('1.93')):.2f} eV, 2.66 - 1.97 = {float(F('2.66')-F('1.97')):.2f} eV")
    for rel in ["data/seed_molecules.csv", "chemnav/tools/statistical_analyzer.py", "chemnav/tools/feature_extractor.py"]:
        b = fetch(GH_BASE + rel)
        txt = b.decode("utf-8", errors="ignore")
        sha = hashlib.sha256(b).hexdigest()
        print(f"  {rel:38s} {len(b):6d} B sha256={sha}")
        if rel.endswith(".csv"):
            print(f"    lines={len(txt.splitlines())} (50 rows + header)")
        elif "statistical_analyzer" in rel:
            lines = txt.splitlines()
            print(f"    L333-337 has mannwhitneyu: {'mannwhitneyu' in chr(10).join(lines[330:345]).lower()}")
        elif "feature_extractor" in rel:
            lines = txt.splitlines()
            print(f"    L90: {lines[89].strip()}")
            print(f"    L332: {lines[331].strip()}")
    print("ALL CHECKS COMPLETED.")


if __name__ == "__main__":
    main()
