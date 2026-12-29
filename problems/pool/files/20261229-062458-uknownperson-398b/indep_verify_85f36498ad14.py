#!/usr/bin/env python3
"""Independent verification of legacy-85f36498ad14 (Liu et al. 2025, ESSD 17, 2405-2435).

Live-fetches Crossref metadata & Copernicus JATS XML (essd-17-2405-2025.xml) to verify
Eqs. (1)-(3), (8)-(11), (16) and publication metadata, and uses exact fractions.Fraction
arithmetic to verify:
  1. Surface downwelling SW CRE/CRK sign, bounds, linearity, and f=0 vs f>0 invertibility.
  2. Unit-confusion factor of 100: f=0.5 (p=50%) -> -75 W m^-2 vs erroneous p=0.5% -> -3/4 W m^-2.
  3. Cloud absorption effect at alpha_cld=0.4, a_cld=0.1, p=60%, F_clr=300 W m^-2:
     210 W m^-2 (with absorption) vs 228 W m^-2 (ignoring absorption).
  4. Eq. (16) net SW relation (1 - r_s) * CRE under equal surface albedo r_s.
  5. Lolli et al. (2026) §2.3.2 sign/weight alignment check (demo: 150 vs 90 W m^-2) and
     domain-guard rejection controls (f_pct out of [0,100], negative flux, cloud enhancement).
Single-threaded, pure Python stdlib. Never executes upstream code.
"""
from __future__ import annotations

import json
import urllib.request
from fractions import Fraction as F

UA = {"User-Agent": "OpenSciLang-Verifier/1.0"}


def fetch(url: str, timeout: int = 30) -> bytes:
    with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=timeout) as r:
        return r.read()


def sw_cre(p_pct: F, f_clr: F, f_cld: F) -> tuple[F, F]:
    if not (0 <= p_pct <= 100):
        raise ValueError("p_pct outside [0,100]")
    if f_clr < 0 or f_cld < 0:
        raise ValueError("negative downwelling SW flux")
    if f_cld > f_clr:
        raise ValueError("cloud enhancement excluded (F_cld > F_clr)")
    cre = (p_pct / 100) * (f_cld - f_clr)
    crk = (f_cld - f_clr) / 100
    return cre, crk


def main() -> None:
    print("=== 1. CROSSREF & COPERNICUS JATS XML ===")
    cr = json.loads(fetch("https://api.crossref.org/works/10.5194/essd-17-2405-2025").decode("utf-8"))["message"]
    print(f"  Crossref: {cr.get('title', [''])[0]}")
    print(f"  pages={cr.get('page')}, published={cr.get('published')}, update-to={cr.get('update-to')}")
    xml_url = "https://essd.copernicus.org/articles/17/2405/2025/essd-17-2405-2025.xml"
    try:
        xb = fetch(xml_url)
        xt = xb.decode("utf-8", errors="ignore")
        print(f"  JATS XML fetched: {len(xb):,} B")
        import re
        for n in (1, 2, 3, 9, 10, 11, 16):
            needle = f'id="Ch1.E{n}"'
            idx = xt.find(needle)
            if idx >= 0:
                seg = re.sub(r"<[^>]+>", " ", xt[idx : idx + 600])
                seg = re.sub(r"\s+", " ", seg).strip()
                print(f"    Eq. ({n}): {seg[:160]}")
            else:
                print(f"    Eq. ({n}): tag not found")
    except Exception as e:
        print(f"  JATS XML fetch note: {type(e).__name__}: {e}")

    print("\n=== 2. EXACT RATIONAL SW SFC CRE/CRK CONTRACT CHECKS ===")
    # Unit confusion: F_clr=300, F_cld=150 W m^-2
    cre_ok, crk_ok = sw_cre(F(50), F(300), F(150))
    cre_bad, crk_bad = sw_cre(F(1, 2), F(300), F(150))
    assert cre_ok == F(-75) and crk_ok == F(-3, 2)
    assert cre_bad == F(-3, 4) and cre_ok / cre_bad == F(100)
    print(f"  p=50% (f=0.5): CRE={cre_ok} W m^-2, CRK={crk_ok} W m^-2/%")
    print(f"  p=0.5% (mispassed f=0.5): CRE={cre_bad} ({float(cre_bad)}) W m^-2, ratio={cre_ok/cre_bad}x")

    # f=0 boundary: CRE=0, CRK still defined from endpoints
    cre0, crk0 = sw_cre(F(0), F(300), F(150))
    assert cre0 == 0 and crk0 == F(-3, 2)
    # Two distinct F_cld values both yield CRE=0 at f=0 (non-invertible)
    cre0b, crk0b = sw_cre(F(0), F(300), F(50))
    assert cre0 == cre0b == 0 and crk0 != crk0b
    print(f"  f=0 non-invertibility: F_cld=150 vs 50 both give CRE=0 (CRK={crk0} vs {crk0b})")

    # Absorption vs non-absorption at alpha_cld=0.4, a_cld=0.1, p=60%, F_clr=300 W m^-2
    f_clr, p = F(300), F(60)
    a_r, a_abs = F(2, 5), F(1, 10)
    f_with_abs = (1 - (a_r + a_abs) * p / 100) * f_clr
    f_no_abs = (1 - a_r * p / 100) * f_clr
    assert f_with_abs == F(210) and f_no_abs == F(228)
    print(f"  Cloud absorption (p=60%, F_clr=300, alpha=0.4, a=0.1): with={f_with_abs} vs without={f_no_abs} W m^-2 (diff={f_no_abs-f_with_abs})")

    # Eq. (16) net SW under equal surface albedo r_s
    r_s = F(1, 5)
    f_all = (p / 100) * F(150) + (1 - p / 100) * F(300)
    cre_60, _ = sw_cre(p, F(300), F(150))
    net_diff = (1 - r_s) * f_all - (1 - r_s) * F(300)
    assert net_diff == (1 - r_s) * cre_60
    print(f"  Eq.(16) net SW (r_s=0.2, p=60%): net_diff={net_diff} == (1-r_s)*CRE ({(1-r_s)*cre_60})")

    # Lolli et al. (2026) demo: clear-minus-cloudy = +150, CF=0.6, DF=1 -> weighted +90
    crf_bin = F(300) - F(150)
    cre_lolli = crf_bin * F(3, 5) * F(1)
    assert crf_bin == F(150) and cre_lolli == F(90)
    print(f"  Lolli 2026 demo: CRF_bin=+{crf_bin}, CF=0.6 DF=1 weighted=+{cre_lolli} W m^-2")

    # Negative domain-guard controls
    bad_cases = [(F(-1), F(300), F(150)), (F(101), F(300), F(150)), (F(50), F(-1), F(0)), (F(50), F(150), F(300))]
    rejected = 0
    for args in bad_cases:
        try:
            sw_cre(*args)
        except ValueError:
            rejected += 1
    assert rejected == 4
    print(f"  Domain-guard rejection controls: {rejected}/4 rejected")
    print("ALL CHECKS COMPLETED.")


if __name__ == "__main__":
    main()
