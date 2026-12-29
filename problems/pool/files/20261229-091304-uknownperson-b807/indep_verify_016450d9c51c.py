#!/usr/bin/env python3
"""Independent verification of legacy-016450d9c51c against primary sources:
- Cochran et al. (2026) Biogeosciences JATS/MathML XML (10.5194/bg-23-5313-2026) & Crossref
- Cochran et al. (2026) Figure 3 web PNG (pure-stdlib PNG pixel readout of PP18 CRO & LI19 DBF)
- Moorhead et al. (2019) Agronomy HTML (10.3390/agronomy9020099) & Crossref

Usage:
  python indep_verify_016450d9c51c.py <sources_dir>
Pure Python standard library, single-threaded, zero local paths.
"""

import hashlib
import json
import math
import os
import re
import statistics
import struct
import sys
import zlib
from fractions import Fraction as F


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def round_half_up_2(val):
    return math.floor(val * 100.0 + 0.5) / 100.0


def decode_png_rgb(path):
    """Pure-stdlib PNG decoder supporting 8-bit RGB/RGBA non-interlaced PNGs."""
    with open(path, "rb") as f:
        data = f.read()
    assert data[:8] == b"\x89PNG\r\n\x1a\n"
    pos = 8
    idat = bytearray()
    width = height = bit_depth = color_type = None
    while pos < len(data):
        length = struct.unpack(">I", data[pos : pos + 4])[0]
        ctype = data[pos + 4 : pos + 8]
        chunk = data[pos + 8 : pos + 8 + length]
        pos += 12 + length
        if ctype == b"IHDR":
            width, height, bit_depth, color_type, comp, flt, inter = struct.unpack(">IIBBBBB", chunk)
            if bit_depth != 8 or color_type not in (2, 6) or inter != 0:
                return None, None, None
        elif ctype == b"IDAT":
            idat.extend(chunk)
        elif ctype == b"IEND":
            break
    bpp = 3 if color_type == 2 else 4
    stride = width * bpp
    raw = zlib.decompress(bytes(idat))
    out = bytearray(height * stride)
    pos = 0
    for y in range(height):
        flt = raw[pos]
        pos += 1
        row_start = y * stride
        for x in range(stride):
            val = raw[pos + x]
            a = out[row_start + x - bpp] if x >= bpp else 0
            b = out[row_start - stride + x] if y > 0 else 0
            c = out[row_start - stride + x - bpp] if (y > 0 and x >= bpp) else 0
            if flt == 0:
                out[row_start + x] = val
            elif flt == 1:
                out[row_start + x] = (val + a) & 0xFF
            elif flt == 2:
                out[row_start + x] = (val + b) & 0xFF
            elif flt == 3:
                out[row_start + x] = (val + ((a + b) >> 1)) & 0xFF
            elif flt == 4:
                p = a + b - c
                pa, pb, pc = abs(p - a), abs(p - b), abs(p - c)
                pr = a if (pa <= pb and pa <= pc) else (b if pb <= pc else c)
                out[row_start + x] = (val + pr) & 0xFF
        pos += stride
    return (width, height, bpp), out, color_type


def max_sample_sd_n3(mean_val):
    s = 3.0 * mean_val
    if mean_val <= 1.0 / 3.0:
        xs = (0.0, 0.0, s)
    elif mean_val <= 2.0 / 3.0:
        xs = (0.0, s - 1.0, 1.0)
    else:
        xs = (s - 2.0, 1.0, 1.0)
    return statistics.stdev(xs)


def strip_tags(s):
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", s)).strip()


def extract_table_rows(xml, tid):
    m = re.search(rf'<table-wrap[^>]*id="{tid}".*?</table-wrap>', xml, re.S)
    if not m:
        return None
    block = m.group(0)
    rows = []
    for tr in re.findall(r"<oasis:row[^>]*>(.*?)</oasis:row>", block, re.S):
        cells = [strip_tags(c) for c in re.findall(r"<oasis:entry[^>]*>(.*?)</oasis:entry>", tr, re.S)]
        rows.append(cells)
    if not rows:
        for tr in re.findall(r"<tr[^>]*>(.*?)</tr>", block, re.S):
            cells = [strip_tags(c) for c in re.findall(r"<t[hd][^>]*>(.*?)</t[hd]>", tr, re.S)]
            rows.append(cells)
    cap_m = re.search(r"<caption[^>]*>(.*?)</caption>", block, re.S)
    cap = strip_tags(cap_m.group(1)) if cap_m else ""
    return cap, rows


def extract_multi_table_rows(xml, tids):
    all_rows = []
    cap = ""
    for tid in tids:
        res = extract_table_rows(xml, tid)
        if res:
            if not cap:
                cap = res[0]
            all_rows.extend(res[1])
    return cap, all_rows


def main(src_dir):
    print("=== 1. PRIMARY SOURCE CHECKSUMS & CROSSREF CORRIGENDA ===")
    for fn in ("cochran_xml.xml", "moorhead_htm.html", "f03.png"):
        p = os.path.join(src_dir, fn)
        print(f"  {fn}: {os.path.getsize(p)} B, SHA-256={sha256_file(p)}")
    for label, fn in (("Cochran2026", "cochran_crossref.json"), ("Moorhead2019", "moorhead_crossref.json")):
        with open(os.path.join(src_dir, fn), encoding="utf-8") as f:
            msg = json.load(f)["message"]
        print(f"  Crossref {label}: DOI={msg.get('DOI')}, update-to={msg.get('update-to')}, updated-by={msg.get('updated-by')}")

    with open(os.path.join(src_dir, "cochran_xml.xml"), encoding="utf-8") as f:
        cxml = f.read()
    ctxt = strip_tags(cxml)

    # 2. CE1: Table 2 TEA18 ENF = 0.68 (0.60), N_R=3
    print("\n=== 2. [CE1] TABLE 2 & TEA18 ENF IMPOSSIBILITY ===")
    cap2, t2_rows = extract_table_rows(cxml, "T2")
    print(f"  Table 2 caption: {cap2}")
    print(f"  Table 2 rows count: {len(t2_rows)}")
    for r in t2_rows:
        print("  T2:", r)
    enf_vals = [0.62, 0.69, 0.74]
    print(f"  Table A4 ENF {enf_vals}: mean={sum(enf_vals)/3:.4f}, sample_sd={statistics.stdev(enf_vals):.4f}, pop_sd={statistics.pstdev(enf_vals):.4f}")
    print(f"  [0,1]^3 max sample SD at m=0.68: {max_sample_sd_n3(0.68):.6f}; max over [0.675,0.685]: {max(max_sample_sd_n3(m) for m in (0.675, 0.68, 0.685)):.6f} < 0.595")
    print(f"  Bhatia-Davis pop-SD ceiling at m=0.675: {math.sqrt(0.675*0.325):.6f}")

    # 3. CE2: Table A3 (PP18) & Table A2 (LI19) & Table A4 (TEA18)
    print("\n=== 3. [CE2] TABLE A3 PP18 CRO & TABLE A2 LI19 DBF & FIGURE 3 PIXEL READOUT ===")
    _, a3_rows = extract_multi_table_rows(cxml, ["TA3"])
    for r in a3_rows:
        if any(k in " ".join(r) for k in ("Hu", "Liu", "CRO")):
            print("  A3:", r)
    _, a2_rows = extract_multi_table_rows(cxml, ["TA2"])
    for r in a2_rows:
        if any(k in " ".join(r) for k in ("Restrepo", "DBF", "Wang")):
            print("  A2:", r)
    _, a4_rows = extract_multi_table_rows(cxml, ["TA4a", "TA4b", "TA4c"])
    for r in a4_rows:
        if any(k in " ".join(r) for k in ("Nelson", "Li et al", "Xue", "Liu", "Wang")):
            if "ENF" in " ".join(r) or "Wang" in " ".join(r) or "Liu" in " ".join(r):
                print("  A4:", r[:7])

    # Algebraic inversion for PP18 CRO n=2, x1=0.46
    x1 = 0.46
    x2_lo = max(2 * 0.655 - x1, x1 + 0.275 * math.sqrt(2.0))
    x2_hi = min(2 * 0.665 - x1, x1 + 0.285 * math.sqrt(2.0))
    print(f"  PP18 CRO n=2, x1=0.46, avg in [0.655,0.665], SD in [0.275,0.285] => x2 in [{x2_lo:.4f}, {x2_hi:.4f}]")
    for cand in (0.85, 0.86):
        print(f"    cand x2={cand}: mean={(x1+cand)/2:.4f}, sample_sd={statistics.stdev([x1,cand]):.4f}")
    print(f"  LI19 DBF {{0.80, 0.36}}: mean={statistics.mean([0.80,0.36]):.4f}, sd={statistics.stdev([0.80,0.36]):.4f}")
    print(f"  LI19 DBF {{0.80, 0.36, 0.86}}: mean={statistics.mean([0.80,0.36,0.86]):.4f}, sd={statistics.stdev([0.80,0.36,0.86]):.4f}")

    # Pure-stdlib PNG pixel readout of f03.png
    meta, pix, ctype = decode_png_rgb(os.path.join(src_dir, "f03.png"))
    if meta:
        w, h, bpp = meta
        print(f"  f03.png decoded: {w}x{h}, bpp={bpp}")
        def px(x, y):
            idx = (y * w + x) * bpp
            return (pix[idx], pix[idx + 1], pix[idx + 2])
        # Find top/bottom horizontal axis frame lines (black pixels across >70% of width)
        frame_ys = [y for y in range(h) if sum(1 for x in range(w) if px(x, y)[0] < 40 and px(x, y)[1] < 40 and px(x, y)[2] < 40) > int(0.75 * w)]
        y_top, y_bot = frame_ys[0], frame_ys[-1]
        # Find vertical frame lines
        frame_xs = [x for x in range(w) if sum(1 for y in range(y_top, y_bot + 1) if px(x, y)[0] < 40 and px(x, y)[1] < 40 and px(x, y)[2] < 40) > int(0.9 * (y_bot - y_top))]
        x_left, x_right = frame_xs[0], frame_xs[-1]
        print(f"  Plot frame: x=[{x_left}, {x_right}], y=[{y_top} (1.0), {y_bot} (0.0)] (height={y_bot - y_top} px)")
        def y_to_val(y):
            return (y_bot - y) / (y_bot - y_top)
        # Find vertical gray separator lines between PFT panels
        sep_xs = []
        for x in range(x_left + 10, x_right - 10):
            cnt = sum(1 for y in range(y_top + 5, y_bot - 5) if 140 <= px(x, y)[0] <= 210 and abs(px(x, y)[0] - px(x, y)[1]) < 8 and abs(px(x, y)[1] - px(x, y)[2]) < 8)
            if cnt > int(0.9 * (y_bot - y_top)):
                if not sep_xs or x > sep_xs[-1] + 5:
                    sep_xs.append(x)
        print(f"  Vertical PFT separators (count={len(sep_xs)}): {sep_xs}")
        # Panel order: SAV(0), EBF(1), CRO(2), DBF(3), WSA(4), GRA(5), ENF(6), MF(7), OSH(8), WET(9), BSV(10)
        bounds = [x_left] + sep_xs + [x_right]
        def inspect_color_box(x0, x1, name, color_pred):
            col_hits = {}
            for x in range(x0 + 2, x1 - 2):
                ys = [y for y in range(y_top + 2, y_bot - 2) if color_pred(*px(x, y))]
                if len(ys) > 15:
                    col_hits[x] = (min(ys), max(ys))
            if not col_hits:
                print(f"    {name}: no box pixels found")
                return
            xs = sorted(col_hits.keys())
            bx0, bx1 = xs[0], xs[-1]
            xc = (bx0 + bx1) // 2
            hrows = [
                y for y in range(y_top + 2, y_bot - 2)
                if sum(1 for x in range(bx0, bx1 + 1) if max(px(x, y)) < 85) >= max(4, (bx1 - bx0) * 0.5)
            ]
            cl = []
            for y in hrows:
                if not cl or y > cl[-1][-1] + 2:
                    cl.append([y])
                else:
                    cl[-1].append(y)
            vals = [round(y_to_val(sum(c) / len(c)), 4) for c in cl]
            print(f"    {name}: box_x=[{bx0},{bx1}], horiz_lines(T/ET)={vals}")
        inspect_color_box(371, 497, "PP18 CRO (green)", lambda r, g, b: g > r + 40 and g > b + 10 and r < 80)
        inspect_color_box(497, 624, "LI19 DBF (light blue)", lambda r, g, b: b > r + 35 and g > r + 15 and r > 120 and b > 180)
        inspect_color_box(878, 1005, "TEA18 ENF (dark blue)", lambda r, g, b: b > r + 35 and r < 90 and g < 90)

    # 4. CE3: Chang 2025 vs Wang 2026 & global pop-SD vs sample-SD
    print("\n=== 4. [CE3] CHANG 2025 vs WANG 2026 & GLOBAL SD ESTIMATOR ===")
    body = cxml[:cxml.find("<app-group")] if "<app-group" in cxml else cxml
    print(f"  Main-body 'Chang et al.' count: {len(re.findall(r'Chang et al\.', body))}")
    print(f"  Main-body 'Wang et al. (2026)' count: {len(re.findall(r'Wang.{0,40}2026', body))}")
    g_zh16 = [0.59, 0.52, 0.44, 0.45]
    g_tea18 = [0.77, 0.61, 0.63]
    g_pp18 = [0.45]
    g_li19 = [0.66, 0.61]
    g_all = g_zh16 + g_tea18 + g_pp18 + g_li19
    for label, vals in (("ZH16(4)", g_zh16), ("TEA18(3)", g_tea18), ("LI19(2)", g_li19), ("ALL(10)", g_all)):
        print(f"  {label}: mean={statistics.mean(vals):.4f}, pop_sd(ddof=0)={statistics.pstdev(vals):.4f}, sample_sd(ddof=1)={statistics.stdev(vals):.4f}")

    # 5. CE4: Equations (4), (8), (11), (12), (15)
    print("\n=== 5. [CE4] PRIMARY EQUATIONS CHECK ===")
    for i in (4, 8, 9, 11, 12, 15, 16):
        eid = f"Ch1.E{i}"
        m = re.search(rf'<disp-formula[^>]*id="{eid}".*?</disp-formula>', cxml, re.S)
        if not m:
            m = re.search(rf'<mml:mlabeledtr[^>]*id="{eid}".*?</mml:mlabeledtr>', cxml, re.S)
        if m:
            raw = m.group(0)
            print(f"  {eid}: {strip_tags(raw)}")
            if i in (4, 8, 15):
                print(f"    raw({eid}): {raw[:350]}")
            if i == 15:
                m_e15_p = re.search(r'<mml:mo>×</mml:mo>', cxml[m.end():m.end()+1500])
                print(f"    E15 prose has <mml:mo>×</mml:mo>: {bool(m_e15_p)}")
    # Prose around Eq 12 and Eq 15
    for kw in ("GEP", "standard deviation of the vertical velocity"):
        idx = ctxt.find(kw)
        if idx != -1:
            print(f"  [prose '{kw}']: {ctxt[max(0,idx-40):idx+180]}")
    # Numerical checks
    gc, vpd_kpa, pa_kpa = 0.25, 2.0, 101.325
    t_fick = 1.6 * gc * vpd_kpa / pa_kpa
    t_bug = 1.6 * gc * vpd_kpa
    print(f"  Eq.(8): T_fick={t_fick:.6f} mol/m2/s vs T_bug={t_bug:.4f} (ratio={t_bug/t_fick:.3f}x = Pa_kPa)")
    print(f"  Eq.(15): GEP=-10, m=0.40, x=0.85 => T={0.40*0.85*(-10):.2f} (< 0)")

    # 6. CE5: Study count across Appendix tables A1-A7 & Moorhead 2019 check
    print("\n=== 6. [CE5] APPENDIX TABLES A1-A7 & MOORHEAD 2019 ===")
    m_prisma = re.search(r"129 studies|129 peer-reviewed|18 of 18|15 LI19", ctxt)
    for kw in ("129", "18 of 18", "15 LI19"):
        idx = ctxt.find(kw)
        if idx != -1:
            print(f"  [Cochran '{kw}']: {ctxt[max(0,idx-35):idx+95]}")
    groups = {
        "A1": ["TA1a", "TA1b", "TA1c", "TA1d", "TA1e"],
        "A2": ["TA2"],
        "A3": ["TA3"],
        "A4": ["TA4a", "TA4b", "TA4c"],
        "A5": ["TA5a", "TA5b", "TA5c", "TA5d"],
        "A6": ["TA6"],
        "A7": ["TA7a", "TA7b"],
    }
    for label, tids in groups.items():
        cap, rows = extract_multi_table_rows(cxml, tids)
        # Exclude header rows matching common column names
        data_rows = [
            r for r in rows
            if r and r[0].strip() and r[0].strip() not in ("Reference", "Study", "Citation", "Author (year)", "Authors (year)")
            and "et al." in r[0] or (len(r) > 0 and re.search(r"\b(19|20)\d{2}", r[0]))
        ]
        print(f"  Table {label}: {len(data_rows)} citation-like rows (raw rows={len(rows)}) | cap={cap[:60]}")

    # Check Moorhead 2019 HTML
    with open(os.path.join(src_dir, "moorhead_htm.html"), encoding="utf-8", errors="replace") as f:
        mhtml = f.read()
    mtxt = strip_tags(mhtml)
    for kw in ("64%", "67%", "20%", "30%", "10%", "15%", "2.5", "4.5", "8.5", "weighing lysimeter"):
        idx = mtxt.find(kw)
        if idx != -1 and idx > 5000:
            print(f"  [Moorhead '{kw}']: {mtxt[max(0,idx-30):idx+80]}")

    # EBC inflation arithmetic
    t_true, et_true, ebc = 4.0, 6.0, 0.67
    et_ec = ebc * et_true
    print(f"  EBC=0.67 inflation: true={t_true/et_true:.4f} -> raw={t_true/et_ec:.4f} (+{100*((t_true/et_ec)/(t_true/et_true)-1):.1f}%)")

    print("\nALL INDEPENDENT CHECKS COMPLETE")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Usage: python indep_verify_016450d9c51c.py <sources_dir>")
    main(sys.argv[1])
