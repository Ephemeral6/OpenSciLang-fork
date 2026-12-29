#!/usr/bin/env python3
"""Independently download and verify cell volumes for the 18 COD entries in 14c3.
Public source: https://www.crystallography.net/cod/<id>.cif (CC0).
Usage: python3 verify_cod18.py [cache_dir]
"""
import math
import pathlib
import re
import sys
import urllib.request

IDS = [
    "2000246", "2000652", "2000783", "2100727", "2100730", "2100731",
    "2100732", "2100733", "2100734", "2100735", "2100947", "2100948",
    "2100949", "2101014", "6000108", "6000206", "7126703", "9007847",
]


def parse_num(val):
    if val is None:
        return None
    m = re.match(r"([+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)", val.strip().strip("'\""))
    return float(m.group(1)) if m else None


def get_tag(text, tag):
    m = re.search(rf"^{re.escape(tag)}\s+([^\s#]+)", text, re.M)
    return m.group(1) if m else None


def cell_vol(a, b, c, al, be, ga):
    ar, br, gr = map(math.radians, (al, be, ga))
    ca, cb, cg = math.cos(ar), math.cos(br), math.cos(gr)
    val = 1.0 - ca * ca - cb * cb - cg * cg + 2.0 * ca * cb * cg
    return a * b * c * math.sqrt(max(val, 0.0))


def main():
    cache = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else "cod_cifs")
    cache.mkdir(parents=True, exist_ok=True)
    gt1pct = cellv01_out = hyp_lt1e4 = orig_lt1e3 = 0
    missing_orig = []
    for cid in IDS:
        p = cache / f"{cid}.cif"
        if not p.exists() or p.stat().st_size == 0:
            url = f"https://www.crystallography.net/cod/{cid}.cif"
            req = urllib.request.Request(url, headers={"User-Agent": "OpenSciLang-verifier/1.0"})
            with urllib.request.urlopen(req, timeout=25) as r:
                p.write_bytes(r.read())
        txt = p.read_text(encoding="utf-8", errors="replace")
        flat = re.sub(r"\s+", " ", txt)
        a = parse_num(get_tag(txt, "_cell_length_a"))
        b = parse_num(get_tag(txt, "_cell_length_b"))
        c = parse_num(get_tag(txt, "_cell_length_c"))
        al = parse_num(get_tag(txt, "_cell_angle_alpha"))
        be = parse_num(get_tag(txt, "_cell_angle_beta"))
        ga = parse_num(get_tag(txt, "_cell_angle_gamma"))
        v_rep = parse_num(get_tag(txt, "_cell_volume"))
        v_orig = parse_num(get_tag(txt, "_cod_original_cell_volume"))
        v_cur = cell_vol(a, b, c, al, be, ga)
        ratio = v_rep / v_cur
        if abs(v_rep - v_cur) / v_cur > 0.01:
            gt1pct += 1
        if ratio < 0.999 or ratio > 1.001:
            cellv01_out += 1
        if v_orig is None:
            missing_orig.append(cid)
        elif abs(v_orig - v_cur) / v_cur < 1e-3:
            orig_lt1e3 += 1
        cands = [
            ("gamma=90", a, b, c, al, be, 90.0),
            ("beta=gamma=90", a, b, c, al, 90.0, 90.0),
        ]
        for m in re.finditer(r"_cell_length_([abc])\b.*?from\s+'?([0-9.]+)(?:\(\d+\))?'?\s+to", flat, re.I):
            ax, ov = m.group(1).lower(), float(m.group(2))
            aa, bb, cc = (ov if ax == "a" else a), (ov if ax == "b" else b), (ov if ax == "c" else c)
            cands.append((f"{ax}={ov}", aa, bb, cc, al, be, ga))
            cands.append((f"{ax}={ov},gamma=120", aa, bb, cc, al, be, 120.0))
        for m in re.finditer(r"\b([abc])\s+parameter\s+of\s+the\s+unit\s+cell\s+has\s+been\s+changed\s+from\s+'?([0-9.]+)", flat, re.I):
            ax, ov = m.group(1).lower(), float(m.group(2))
            aa, bb, cc = (ov if ax == "a" else a), (ov if ax == "b" else b), (ov if ax == "c" else c)
            cands.append((f"{ax}={ov}", aa, bb, cc, al, be, ga))
        best_lbl, best_v = min(((k, cell_vol(*vals)) for k, *vals in cands), key=lambda kv: abs(v_rep - kv[1]) / v_rep)
        best_rel = abs(v_rep - best_v) / v_rep
        if best_rel < 1e-4:
            hyp_lt1e4 += 1
        print(f"{cid}: Vrep={v_rep} Vcur={v_cur:.3f} ratio={ratio:.4f} Vorig={v_orig} best={best_lbl} Vbest={best_v:.3f} rel={best_rel:.2e}")
    print(f"Summary: >1%={gt1pct}/18, CELLV01_out={cellv01_out}/18, hyp<1e-4={hyp_lt1e4}/18, orig~Vcur={orig_lt1e3}/18, missing_orig={missing_orig}")


if __name__ == "__main__":
    main()
