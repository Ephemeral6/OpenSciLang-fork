#!/usr/bin/env python3
"""Independent verification for pool/legacy-fd2316203e34 (Stoltz et al. 2021 vs Melet et al. 2021)."""

from fractions import Fraction as F
import hashlib
import pathlib
import re
import urllib.request


def strip_tags(s: str) -> str:
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", s)).strip()


def fetch(url: str, path: pathlib.Path):
    if path.exists() and path.stat().st_size > 1000:
        return 200, path.read_bytes()
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (compatible; OpenSciLangVerifier/1.0)"})
        with urllib.request.urlopen(req, timeout=25) as r:
            b = r.read()
            path.write_bytes(b)
            return r.status, b
    except Exception as e:
        return f"ERR:{type(e).__name__}:{e}", b""


def main() -> None:
    cache = pathlib.Path(".")
    print("[1] Exact unit & scenario arithmetic (Fractions)")
    half_in_mm = F(1, 2) * F(254, 10)  # exact international inch = 25.4 mm
    assert half_in_mm == F(127, 10)
    hist_rate = F(9, 2) * F(254, 10) / 50
    implied_base = F(2100) - F(1000) / half_in_mm
    print(f"  0.5 in/yr = {half_in_mm} = {float(half_in_mm):.1f} mm/yr (exact); 4.5 in/50 yr = {float(hist_rate):.3f} mm/yr (ratio={float(half_in_mm/hist_rate):.4f}x)")
    print(f"  1.0 m at 12.7 mm/yr = {float(F(1000) / half_in_mm):.2f} yr -> implied linear base year = {float(implied_base):.6f}")
    for b in (2000, 2017, 2018, 2021):
        r_b = F(1000, 2100 - b)
        print(f"  1 m linear from {b} -> 2100: {float(r_b):.3f} mm/yr ({float(r_b/F(254,10)):.4f} in/yr)")
    dt = F(2100) - F(3991, 2)  # 1986-2005 midpoint 1995.5 -> 2100 = 104.5 yr
    for lbl, cm, sd_cm in [("RCP2.6", 43, 15), ("RCP8.5", 84, 30)]:
        rate = F(cm * 10) / dt
        print(f"  Melet {lbl}: {cm} +/- {sd_cm} cm over {float(dt):.1f} yr -> avg rate {float(rate):.3f} mm/yr (vs 12.7 = {float(half_in_mm/rate):.2f}x)")
    for r_mid in (F(3), F(4)):
        print(f"  Melet 430 mm rebased 1995.5->2017 at {float(r_mid):.1f} mm/yr: {float(F(430) - r_mid * (F(2017) - F(3991, 2))):.1f} mm")
    # Community percentage check
    ns = {"CK": 12, "ConchK": 11, "FMB": 21}
    pcts = {"CK": (8, 42, 50), "ConchK": (27, 55, 18), "FMB": (24, 33, 43)}
    tot = [F(0)] * 3
    for k, nv in ns.items():
        cs = [F(p, 100) * nv for p in pcts[k]]
        tot = [a + b for a, b in zip(tot, cs)]
    print(f"  Pooled community % from n=(12,11,21): {[round(float(t/44*100), 1) for t in tot]} vs paper [23, 43, 34]")

    print("\n[2] Stoltz et al. (2021) Water 13(8), 1124 XML")
    st_s, st_b = fetch("https://mdpi-res.com/d_attachment/water/water-13-01124/article_deploy/water-13-01124.xml", cache / "water-13-01124.xml")
    print(f"  status={st_s}, bytes={len(st_b)}, sha16={hashlib.sha256(st_b).hexdigest()[:16] if st_b else None}")
    if st_b:
        st_raw = st_b.decode("utf-8", errors="replace")
        st_txt = strip_tags(st_raw)
        print("  license:", sorted(set(re.findall(r"creativecommons\.org/licenses/[^\s\"<]+", st_raw))))
        for kw in ["half inch", "mean higher high water", "four-and-a-half-inch", "sinking coastlines", "one meter by 2100", "44", "datum", "NAVD", "vertical land", "subsidence", "Melet", "IPCC"]:
            print(f"  kw {kw!r}: {len(re.findall(re.escape(kw), st_txt, re.I))}")
        m_hi = re.search(r".{0,60}half inch.{0,120}", st_txt, re.I)
        if m_hi:
            print("  snippet:", m_hi.group(0))

    print("\n[3] Melet et al. (2021) Front. Mar. Sci. 8, 703425 HTML")
    me_s, me_b = fetch("https://www.frontiersin.org/journals/marine-science/articles/10.3389/fmars.2021.703425/full", cache / "melet2021.html")
    print(f"  status={me_s}, bytes={len(me_b)}, sha16={hashlib.sha256(me_b).hexdigest()[:16] if me_b else None}")
    if me_b:
        me_txt = strip_tags(me_b.decode("utf-8", errors="replace"))
        for kw in ["1986-2005", "43 ± 15 cm", "84 ± 30 cm", "No Glacial Isostatic Adjustment", "subsidence", "vertical land motion"]:
            print(f"  kw {kw!r}: {len(re.findall(re.escape(kw), me_txt, re.I))}")

    print("\nALL CHECKS COMPLETED.")


if __name__ == "__main__":
    main()
