#!/usr/bin/env python3
"""Independent verification for pool/legacy-266c57125e2d (Appl. Sci. 2021, 11, 7371 & ref [11] 10, 5513)."""

import hashlib
import math
import pathlib
import re
import urllib.request


def fetch(url: str, path: pathlib.Path) -> bytes:
    if path.exists() and path.stat().st_size > 1000:
        return path.read_bytes()
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (compatible; OpenSciLangVerifier/1.0)"})
    with urllib.request.urlopen(req, timeout=25) as r:
        b = r.read()
    path.write_bytes(b)
    return b


def strip_tags(s: str) -> str:
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", s)).strip()


def main() -> None:
    cache = pathlib.Path(".")
    ed_url = "https://mdpi-res.com/d_attachment/applsci/applsci-11-07371/article_deploy/applsci-11-07371.xml"
    r11_url = "https://mdpi-res.com/d_attachment/applsci/applsci-10-05513/article_deploy/applsci-10-05513.xml"

    print("[1] Editorial Rougier & Hunter (Appl. Sci. 2021, 11, 7371) JATS XML")
    ed_b = fetch(ed_url, cache / "applsci-11-07371.xml")
    ed_raw = ed_b.decode("utf-8", errors="replace")
    ed_txt = strip_tags(ed_raw)
    print(f"  bytes={len(ed_b)}, sha16={hashlib.sha256(ed_b).hexdigest()[:16]}")
    print("  license:", sorted(set(re.findall(r"creativecommons\.org/licenses/[^\s\"<]+", ed_raw))))
    for tag in ["disp-formula", "inline-formula", "table-wrap", "fig"]:
        cnt = len(re.findall(rf"<{tag}\b", ed_raw))
        print(f"  <{tag}> count: {cnt}")
    # Page count tags in JATS front
    fpage = re.search(r"<fpage>(.*?)</fpage>", ed_raw)
    lpage = re.search(r"<lpage>(.*?)</lpage>", ed_raw)
    print(f"  page-count / fpage-lpage: {fpage.group(1) if fpage else None}-{lpage.group(1) if lpage else None}")
    # Show inline-formula contents
    inlines = [strip_tags(m.group(1)) for m in re.finditer(r"<inline-formula[^>]*>(.*?)</inline-formula>", ed_raw, flags=re.S)]
    print(f"  inline-formula texts: {inlines}")
    # Keyword & symbol audit
    for kw in ["σ", "τ", "ε", "Δ", "equation", "formula", "criterion", "KIc", "K_Ic", "toughness", "Brazilian", "disc", "disk"]:
        cnt = len(re.findall(re.escape(kw), ed_txt, re.I))
        if cnt:
            print(f"  body kw {kw!r}: {cnt}")

    print("\n[2] Ref [11] Li et al. (Appl. Sci. 2020, 10, 5513) JATS XML")
    r_b = fetch(r11_url, cache / "applsci-10-05513.xml")
    r_raw = r_b.decode("utf-8", errors="replace")
    r_txt = strip_tags(r_raw)
    print(f"  bytes={len(r_b)}, sha16={hashlib.sha256(r_b).hexdigest()[:16]}")
    print("  license:", sorted(set(re.findall(r"creativecommons\.org/licenses/[^\s\"<]+", r_raw))))
    print(f"  <disp-formula> count: {len(re.findall(r'<disp-formula\b', r_raw))}")
    for kw in ["50 mm", "25 mm", "Brazilian", "disc", "2P"]:
        hits = len(re.findall(re.escape(kw), r_txt, re.I))
        print(f"  kw {kw!r}: {hits}")
    # Check Eq. (1) Brazilian disc arithmetic: sigma_t = 2P / (pi * D * t)
    print("\n[3] Brazilian disc formula verification (sigma_t = 2P / (pi * D * t))")
    P_N = 1250.0
    D_mm, t_mm = 50.0, 25.0
    sig1 = 2.0 * P_N / (math.pi * D_mm * t_mm)  # N/mm^2 = MPa
    sig2 = 2.0 * P_N / (math.pi * (2 * D_mm) * (2 * t_mm))
    sig_t2 = 2.0 * P_N / (math.pi * D_mm * (2 * t_mm))
    print(f"  P=1250 N, D=50 mm, t=25 mm -> sigma_t={sig1:.6f} MPa (exact 2/pi = {2/math.pi:.6f})")
    print(f"  double D & t (100, 50 mm)  -> sigma_t={sig2:.6f} MPa (ratio={sig2/sig1:.4f})")
    print(f"  double t only (50, 50 mm)  -> sigma_t={sig_t2:.6f} MPa (ratio={sig_t2/sig1:.4f})")
    print("\nALL CHECKS COMPLETED.")


if __name__ == "__main__":
    main()
