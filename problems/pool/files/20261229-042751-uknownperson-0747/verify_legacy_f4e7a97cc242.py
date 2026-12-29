#!/usr/bin/env python3
"""Independent verification script for OpenSciLang record legacy-f4e7a97cc242
(audit of Horner & Gryspeerdt, 2025, Atmos. Chem. Phys., 25, 5617-5631,
doi:10.5194/acp-25-5617-2025, and Zenodo archive doi:10.5281/zenodo.15495962).

Uses Python standard library only. Never executes author scripts.
Usage: python verify_legacy_f4e7a97cc242.py <path_to_acp2025_Lifetime_plots-main>
"""

import math
import os
import re
import struct
import sys
import xml.etree.ElementTree as ET
import zipfile

NS_M = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
NS_R = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
NS_PR = "http://schemas.openxmlformats.org/package/2006/relationships"


def col_idx(cell_ref: str) -> int:
    m = re.match(r"([A-Z]+)", cell_ref)
    n = 0
    for ch in m.group(1):
        n = n * 26 + (ord(ch) - 64)
    return n - 1


def read_xlsx_sheet(xlsx_path: str, sheet_name: str):
    """Read an xlsx sheet into a 2D list of floats/strings/None using stdlib only."""
    with zipfile.ZipFile(xlsx_path) as zf:
        sst = []
        if "xl/sharedStrings.xml" in zf.namelist():
            root = ET.fromstring(zf.read("xl/sharedStrings.xml"))
            for si in root.findall(f"{{{NS_M}}}si"):
                sst.append("".join(t.text or "" for t in si.iter(f"{{{NS_M}}}t")))

        wb = ET.fromstring(zf.read("xl/workbook.xml"))
        rels = ET.fromstring(zf.read("xl/_rels/workbook.xml.rels"))
        rid_map = {r.attrib["Id"]: r.attrib["Target"] for r in rels.findall(f"{{{NS_PR}}}Relationship")}
        target = None
        for sh in wb.findall(f".//{{{NS_M}}}sheet"):
            if sh.attrib.get("name") == sheet_name:
                rid = sh.attrib[f"{{{NS_R}}}id"]
                target = rid_map[rid]
                break
        if target is None:
            raise KeyError(f"Sheet {sheet_name} not found in {xlsx_path}")
        if not target.startswith("xl/"):
            target = "xl/" + target.lstrip("/")
        root = ET.fromstring(zf.read(target))
        rows = []
        for row_el in root.findall(f".//{{{NS_M}}}sheetData/{{{NS_M}}}row"):
            row = {}
            max_c = -1
            for c in row_el.findall(f"{{{NS_M}}}c"):
                ci = col_idx(c.attrib["r"])
                max_c = max(max_c, ci)
                t = c.attrib.get("t", "")
                v_el = c.find(f"{{{NS_M}}}v")
                if v_el is None or v_el.text is None:
                    row[ci] = None
                elif t == "s":
                    row[ci] = sst[int(v_el.text)]
                elif t == "str":
                    row[ci] = v_el.text
                else:
                    try:
                        val = float(v_el.text)
                        row[ci] = None if math.isnan(val) else val
                    except ValueError:
                        row[ci] = v_el.text
            if max_c >= 0:
                rows.append([row.get(i, None) for i in range(max_c + 1)])
        return rows


def strip_pandas(rows):
    """Strip pandas-exported index column and optional header row (where cell A1 is None)."""
    start = 1 if (rows and rows[0] and rows[0][0] is None) else 0
    return [r[1:] for r in rows[start:] if r]


def to_1d(rows):
    data = strip_pandas(rows)
    return [r[0] if r else None for r in data]


def interp1(xs, ys, xq):
    if xq <= xs[0]:
        return ys[0]
    if xq >= xs[-1]:
        return ys[-1]
    lo, hi = 0, len(xs) - 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if xs[mid] <= xq:
            lo = mid
        else:
            hi = mid
    f = (xq - xs[lo]) / (xs[hi] - xs[lo])
    return ys[lo] + f * (ys[hi] - ys[lo])


def hist_stats(counts, exclude_lt=0):
    tot = sum(c for i, c in enumerate(counts) if i >= exclude_lt)
    mean = sum(i * c for i, c in enumerate(counts) if i >= exclude_lt) / tot
    var = sum(c * (i - mean) ** 2 for i, c in enumerate(counts) if i >= exclude_lt) / tot
    mode = max(range(exclude_lt, len(counts)), key=lambda i: counts[i])
    cum = 0
    med = None
    for i in range(exclude_lt, len(counts)):
        cum += counts[i]
        if cum >= 0.5 * tot:
            med = i
            break
    return mode, med, mean, math.sqrt(var)


def main():
    base = sys.argv[1] if len(sys.argv) > 1 else "."
    xd = os.path.join(base, "source_xlsx_files")

    print("== 1. Fig. 2 pixels, Sahara check, and solar declination terminator fit ==")
    f2a = strip_pandas(read_xlsx_sheet(os.path.join(xd, "fig2.xlsx"), "Fig2a"))
    f2b = strip_pandas(read_xlsx_sheet(os.path.join(xd, "fig2.xlsx"), "Fig2b"))
    f2c = strip_pandas(read_xlsx_sheet(os.path.join(xd, "fig2.xlsx"), "Fig2c"))
    n_a = sum(1 for r in f2a for v in r if isinstance(v, float))
    vals_a, vals_b, vals_c = [], [], []
    diff_exact, diff_1, diff_gt1, pos_c, neg_c, zero_c = 0, 0, 0, 0, 0, 0
    sahara_b = []
    widths = []
    for ir in range(len(f2a)):
        lat = -29.5 + ir
        w = 0
        for ic in range(len(f2a[ir])):
            lon = 0.5 + ic
            a = f2a[ir][ic] if ic < len(f2a[ir]) else None
            b = f2b[ir][ic] if ir < len(f2b) and ic < len(f2b[ir]) else None
            c = f2c[ir][ic] if ir < len(f2c) and ic < len(f2c[ir]) else None
            if isinstance(a, float) and isinstance(b, float) and isinstance(c, float):
                vals_a.append(a)
                vals_b.append(b)
                vals_c.append(c)
                d = abs(c - (a - b))
                if d < 1e-6:
                    diff_exact += 1
                elif d <= 1.0 + 1e-6:
                    diff_1 += 1
                else:
                    diff_gt1 += 1
                if c > 0:
                    pos_c += 1
                elif c < 0:
                    neg_c += 1
                else:
                    zero_c += 1
                if 20.0 <= lat <= 28.0 and 0.0 <= lon <= 25.0:
                    sahara_b.append(b)
                w += 1
        widths.append(w)

    print(f"Finite pixels: Fig2a={n_a}, joint={len(vals_a)}")
    print(f"Fig2a range=[{min(vals_a):.1f}, {max(vals_a):.1f}], mean={sum(vals_a)/len(vals_a):.2f}")
    print(f"Fig2b range=[{min(vals_b):.1f}, {max(vals_b):.1f}], mean={sum(vals_b)/len(vals_b):.2f}")
    print(f"Fig2c=Fig2a-Fig2b: exact={diff_exact}, off<=1={diff_1}, off>1={diff_gt1}")
    print(f"Fig2c sign: pos={pos_c} ({pos_c/len(vals_c)*100:.1f}%), neg={neg_c} ({neg_c/len(vals_c)*100:.1f}%), zero={zero_c}, max={max(vals_c):.1f}")
    print(f"Sahara (20-28N, 0-25E, n={len(sahara_b)}): mean={sum(sahara_b)/len(sahara_b):.1f}, range=[{min(sahara_b):.1f}, {max(sahara_b):.1f}]")

    # Fit solar declination delta and SZA cutoff theta0 to daylight longitude widths
    best = (1e9, 0.0, 0.0)
    for d10 in range(-235, 236, 5):
        dec = math.radians(d10 / 10.0)
        for s10 in range(450, 851, 5):
            sza = math.radians(s10 / 10.0)
            c0 = math.cos(sza)
            se = 0.0
            for ir, w_obs in enumerate(widths):
                lat = math.radians(-29.5 + ir)
                ch = (c0 - math.sin(lat) * math.sin(dec)) / (math.cos(lat) * math.cos(dec))
                ch = max(-1.0, min(1.0, ch))
                w_pred = 2.0 * math.degrees(math.acos(ch))
                se += (w_pred - w_obs) ** 2
            rms = math.sqrt(se / len(widths))
            if rms < best[0]:
                best = (rms, d10 / 10.0, s10 / 10.0)
    print(f"Terminator fit: dec={best[1]:+.1f} deg, SZA_cutoff={best[2]:.1f} deg, RMS={best[0]:.2f} deg (width[-29.5]={widths[0]}, width[0]={widths[29]}, width[+29.5]={widths[-1]})")

    print("\n== 2. Passing controls: LW+SW=Net, Fig. 4 stats, Fig. 9 crossings, Fig. 10 concavity ==")
    f6 = {s: to_1d(read_xlsx_sheet(os.path.join(xd, "fig6.xlsx"), s)) for s in
          ["Fig6_lwall", "Fig6_lwdet", "Fig6_lwins", "Fig6_swall", "Fig6_swdet", "Fig6_swins", "Fig6_netall", "Fig6_netdet", "Fig6_netins"]}
    f7 = {s: to_1d(read_xlsx_sheet(os.path.join(xd, "fig7.xlsx"), s)) for s in
          ["Fig7_lwland", "Fig7_swland", "Fig7_netland", "Fig7_lwocean", "Fig7_swocean", "Fig7_netocean"]}
    max_r6_all = max(abs(a + b - c) for a, b, c in zip(f6["Fig6_lwall"], f6["Fig6_swall"], f6["Fig6_netall"]))
    max_r6_det = max(abs(a + b - c) for a, b, c in zip(f6["Fig6_lwdet"], f6["Fig6_swdet"], f6["Fig6_netdet"]))
    max_r6_ins = max(abs(a + b - c) for a, b, c in zip(f6["Fig6_lwins"][1:], f6["Fig6_swins"][1:], f6["Fig6_netins"][1:]))
    max_r7_l = max(abs(a + b - c) for a, b, c in zip(f7["Fig7_lwland"], f7["Fig7_swland"], f7["Fig7_netland"]))
    max_r7_o = max(abs(a + b - c) for a, b, c in zip(f7["Fig7_lwocean"], f7["Fig7_swocean"], f7["Fig7_netocean"]))
    print(f"LW+SW=Net max res: fig6(all={max_r6_all:.2e}, det={max_r6_det:.2e}, ins={max_r6_ins:.2e}), fig7(land={max_r7_l:.2e}, ocean={max_r7_o:.2e})")
    print(f"TSC=0 CRE: LW={f6['Fig6_lwall'][0]:.2f}, SW={f6['Fig6_swall'][0]:.2f}, Net={f6['Fig6_netall'][0]:.2f}")
    print(f"Fig6_netall peak: t=10h -> {f6['Fig6_netall'][10]:.2f}, t=11h -> {f6['Fig6_netall'][11]:.2f}, global max -> {max(f6['Fig6_netall']):.2f} at t={f6['Fig6_netall'].index(max(f6['Fig6_netall']))}h")
    print(f"20/80 closure: 0.2*15.9+0.8*10.0 = {0.2*15.9+0.8*10.0:.2f} W m^-2")

    f4l = to_1d(read_xlsx_sheet(os.path.join(xd, "fig4.xlsx"), "Fig4_land_hist"))
    f4o = to_1d(read_xlsx_sheet(os.path.join(xd, "fig4.xlsx"), "Fig4_ocean_hist"))
    f4c = [a + b for a, b in zip(f4l, f4o)]
    for name, c in [("land", f4l), ("ocean", f4o), ("combined", f4c)]:
        m, md, mn, sd = hist_stats(c, 0)
        print(f"Fig4 {name:8s}: mode={m}h, med={md}h, mean={mn:.2f}h, std={sd:.2f}h")
    _, md5, _, _ = hist_stats(f4c, 5)
    print(f"Fig4 combined excl <5h: med={md5}h")

    f9 = {s: to_1d(read_xlsx_sheet(os.path.join(xd, "fig9.xlsx"), s)) for s in
          ["Fig9_det0", "Fig9_det25", "Fig9_det50", "Fig9_det75", "Fig9_det100"]}
    for k, arr in f9.items():
        for i in range(len(arr) - 1):
            if arr[i] >= 0.5 and arr[i + 1] < 0.5:
                t50 = i + (arr[i] - 0.5) / (arr[i] - arr[i + 1])
                print(f"Fig9 {k:10s}: 50% crossing = {t50:.2f} h")
                break

    f10_all = strip_pandas(read_xlsx_sheet(os.path.join(xd, "fig10.xlsx"), "Fig10_all"))
    f10_oc = strip_pandas(read_xlsx_sheet(os.path.join(xd, "fig10.xlsx"), "Fig10_ocean"))
    f10_ln = strip_pandas(read_xlsx_sheet(os.path.join(xd, "fig10.xlsx"), "Fig10_land"))
    ext100 = f10_all[99][0] + (f10_all[99][0] - f10_all[98][0])
    d0_50 = f10_all[50][0] - f10_all[0][0]
    d50_100 = ext100 - f10_all[50][0]
    ratios = [(a[0] - o[0]) / (l[0] - o[0]) for a, o, l in zip(f10_all[1:], f10_oc[1:], f10_ln[1:]) if abs(l[0] - o[0]) > 1e-6]
    print(f"Fig10_all: 0%={f10_all[0][0]:.4f}, 42%={f10_all[42][0]:.4f}, 50%={f10_all[50][0]:.4f} (pm {f10_all[50][0]-f10_all[50][1]:.3f}), 99%={f10_all[99][0]:.4f}, extrap100%={ext100:.4f}")
    print(f"Fig10 concavity: (0->50)-(50->100) = {d0_50:.4f} - {d50_100:.4f} = {d0_50-d50_100:+.4f} W m^-2")
    print(f"Fig10 land frac (all-oc)/(ln-oc): min={min(ratios):.3f}, max={max(ratios):.3f}, mean={sum(ratios)/len(ratios):.3f}")
    print(f"Fig10_ocean[99]={f10_oc[99][0]:.4f}, extrap100%={f10_oc[99][0]+(f10_oc[99][0]-f10_oc[98][0]):.4f}")

    print("\n== 3. Paired Model A vs Model B lifecycle dilation (exact Zenodo 0..119 h & 0..498 h) ==")
    f3_hd = to_1d(read_xlsx_sheet(os.path.join(xd, "fig3.xlsx"), "Fig3_det_histogram"))
    f3_hi = to_1d(read_xlsx_sheet(os.path.join(xd, "fig3.xlsx"), "Fig3_ins_histogram"))
    w5 = [a + b for a, b in zip(f3_hd, f3_hi)]
    # Interpolate 5-h bin weights linearly onto hourly 0..119 h grid (centers 2.5 + 5*k)
    xc = [2.5 + 5.0 * k for k in range(len(w5))]
    w120 = [interp1(xc, w5, float(t)) for t in range(120)]
    W120 = sum(w120)

    def zero_cross(arr):
        for i in range(len(arr) - 1):
            if arr[i] < 0.0 and arr[i + 1] >= 0.0:
                return i + (-arr[i]) / (arr[i + 1] - arr[i])
        return None

    t_grid = [float(t) for t in range(120)]
    fd0 = f9["Fig9_det0"][:120]
    for pct, alpha in [(25, 1.25), (50, 1.50), (75, 1.75), (100, 2.00)]:
        fda = f9[f"Fig9_det{pct}"][:120]
        # Baseline using det0 + fig6 curves (t=0 uses det=1 so ins=None is unused)
        def eval_sum(fd_arr, det_arr, ins_arr):
            tot = 0.0
            for t in range(120):
                ins_v = 0.0 if t == 0 else ins_arr[t]
                tot += w120[t] * (fd_arr[t] * det_arr[t] + (1.0 - fd_arr[t]) * ins_v)
            return tot / W120

        # Model A: hold CRE_det(t) fixed
        # Model B: dilate CRE_det(t / alpha)
        out = {}
        for ch, det_k, ins_k in [("LW", "Fig6_lwdet", "Fig6_lwins"), ("SW", "Fig6_swdet", "Fig6_swins"), ("Net", "Fig6_netdet", "Fig6_netins")]:
            det_base = f6[det_k]
            ins_base = f6[ins_k]
            det_dil = [interp1(t_grid, det_base, t / alpha) for t in range(120)]
            b0 = eval_sum(fd0, det_base, ins_base)
            bA = eval_sum(fda, det_base, ins_base)
            bB = eval_sum(fda, det_dil, ins_base)
            out[ch] = (bA - b0, bB - b0)
        print(f"  0..119h +{pct:3d}%: A(LW={out['LW'][0]:+.3f}, SW={out['SW'][0]:+.3f}, Net={out['Net'][0]:+.3f}) | "
              f"B(LW={out['LW'][1]:+.3f}, SW={out['SW'][1]:+.3f}, Net={out['Net'][1]:+.3f})")

    # Fig. 11 full 0..498 h check and Model A/B exponential tail check
    f11 = {s: to_1d(read_xlsx_sheet(os.path.join(xd, "fig11.xlsx"), s)) for s in
           ["Fig11_net0", "Fig11_net50", "Fig11_net100", "Fig11_lw0", "Fig11_sw0"]}
    print(f"Fig11 rows={len(f11['Fig11_net0'])}; zero crossings: 0%={zero_cross(f11['Fig11_net0']):.3f}h, "
          f"50%={zero_cross(f11['Fig11_net50']):.3f}h, 100%={zero_cross(f11['Fig11_net100']):.3f}h")
    lt_50 = [t for t in range(len(f11["Fig11_net0"])) if f11["Fig11_net50"][t] < f11["Fig11_net0"][t]]
    lt_100 = [t for t in range(len(f11["Fig11_net0"])) if f11["Fig11_net100"][t] < f11["Fig11_net0"][t]]
    print(f"Fig11 violations (net50<net0): {len(lt_50)} bins, t=1 diff={f11['Fig11_net50'][1]-f11['Fig11_net0'][1]:+.4f} W m^-2; "
          f"(net100<net0): {len(lt_100)} bins, t=1 diff={f11['Fig11_net100'][1]-f11['Fig11_net0'][1]:+.4f} W m^-2")

    # Fig6 vs Fig11 baseline comparison (t=1..119)
    diffs_6_11 = [f11["Fig11_net0"][t] - f6["Fig6_netall"][t] for t in range(1, 120)]
    neg_cnt = sum(1 for d in diffs_6_11 if d < 0)
    min_i = min(range(1, 120), key=lambda t: f11["Fig11_net0"][t] - f6["Fig6_netall"][t])
    print(f"Fig11_net0 < Fig6_netall: {neg_cnt}/119 bins, min diff={f11['Fig11_net0'][min_i]-f6['Fig6_netall'][min_i]:+.4f} at t={min_i}h")

    # 0..498 h exponential weighting sweep (tau = 150, 200, 437.7, 600 h)
    fd0_long = f9["Fig9_det0"]
    fd100_long = f9["Fig9_det100"]
    def fdet_long(arr, t):
        if t < len(arr):
            return arr[t]
        return arr[-1] * math.exp(-(t - (len(arr) - 1)) / 60.0)
    det_long_net = [f6["Fig6_netdet"][t] if t < 120 else f6["Fig6_netdet"][-1] for t in range(499)]
    ins_long_net = [0.0 if t == 0 else (f6["Fig6_netins"][t] if t < 120 else f6["Fig6_netins"][-1]) for t in range(499)]
    for tau in (150.0, 200.0, 437.7, 600.0):
        ws = [math.exp(-t / tau) for t in range(499)]
        W = sum(ws)
        dA = sum(ws[t] * (fdet_long(fd100_long, t) - fdet_long(fd0_long, t)) * (det_long_net[t] - ins_long_net[t]) for t in range(499)) / W
        dB_shift = sum(ws[t] * fdet_long(fd100_long, t) * (interp1(list(range(499)), det_long_net, t / 2.0) - det_long_net[t]) for t in range(499)) / W
        print(f"  0..498h tau={tau:5.1f}h +100%: Model A={dA:+.3f}, Model B={dA+dB_shift:+.3f} W m^-2")

    # Land vs ocean dilation shift (0..119 h)
    ln_net = f7["Fig7_netland"]
    oc_net = f7["Fig7_netocean"]
    ln_dil = [interp1(t_grid, ln_net, t / 2.0) for t in range(120)]
    oc_dil = [interp1(t_grid, oc_net, t / 2.0) for t in range(120)]
    ln_sh = sum(w120[t] * f9["Fig9_det100"][t] * (ln_dil[t] - ln_net[t]) for t in range(120)) / W120
    oc_sh = sum(w120[t] * f9["Fig9_det100"][t] * (oc_dil[t] - oc_net[t]) for t in range(120)) / W120
    print(f"Land vs Ocean (+100% dilation shift, 0..119h): land={ln_sh:+.3f} (0..19h mean {sum(ln_net[:20])/20:+.2f}->{sum(ln_dil[:20])/20:+.2f}), "
          f"ocean={oc_sh:+.3f} (0..19h mean {sum(oc_net[:20])/20:+.2f}->{sum(oc_dil[:20])/20:+.2f})")

    print("\n== 4. Fig. 5, Fig. 8, and Fig. 1 Congo/Amazon checks ==")
    f5_all = strip_pandas(read_xlsx_sheet(os.path.join(xd, "fig5.xlsx"), "Fig5_all"))
    f5_oc = strip_pandas(read_xlsx_sheet(os.path.join(xd, "fig5.xlsx"), "Fig5_ocean"))
    print(f"Fig5_all[4] (12-15 LST) = {f5_all[4][0]:.2f} [{f5_all[4][1]:.2f}, {f5_all[4][2]:.2f}]; Fig5_ocean[4]={f5_oc[4][0]:.2f}, [5]={f5_oc[5][0]:.2f}")
    for s in ("Fig8_all", "Fig8_land", "Fig8_ocean"):
        col0 = to_1d(read_xlsx_sheet(os.path.join(xd, "fig8.xlsx"), s))
        print(f"{s:10s}: n={len(col0)}, max={max(col0):.4f}")

    # Fig1f Congo & Amazon peak columns
    f1f = strip_pandas(read_xlsx_sheet(os.path.join(xd, "fig1.xlsx"), "Fig1f"))
    congo_r, amazon_r = 30, 25  # +0.5N, -4.5S
    c_col = max(range(0, 60), key=lambda c: f1f[congo_r][c] if isinstance(f1f[congo_r][c], float) else -999)
    a_col = max(range(250, 330), key=lambda c: f1f[amazon_r][c] if isinstance(f1f[amazon_r][c], float) else -999)
    print(f"Fig1f peaks: Congo at col {c_col} ({c_col+0.5:.1f}E, val={f1f[congo_r][c_col]:.1f}); Amazon at col {a_col} ({a_col+0.5:.1f}E, val={f1f[amazon_r][a_col]:.1f})")

    print("\n== 5. Binary IEEE-754 coordinate checks in published NetCDF files ==")
    def has_seq(nc_name, vals):
        p = os.path.join(base, nc_name)
        b = open(p, "rb").read()
        pat = b"".join(struct.pack("<d", v) for v in vals)
        return pat in b

    f11_bad = [0.5 + i * (119.0 / 498.0) for i in range(3)]
    f11_good = [0.5, 1.5, 2.5]
    f1_bad = [-179.5, -178.5, -177.5]
    f1_good = [0.5, 1.5, 2.5]
    f9_bad = [0.5 + i * (199.0 / 200.0) for i in range(3)]
    f10_bad = [0.5, 1.5, 2.5]
    print(f"fig11.nc has linspace(0.5,119.5,499)={has_seq('fig11.nc', f11_bad)}, has [0.5,1.5,2.5]={has_seq('fig11.nc', f11_good)}")
    print(f"fig1.nc  has lon [-179.5..-177.5]  ={has_seq('fig1.nc', f1_bad)}, has [0.5,1.5,2.5]={has_seq('fig1.nc', f1_good)}")
    print(f"fig9.nc  has linspace(0.5,199.5,201)={has_seq('fig9.nc', f9_bad)}")
    print(f"fig10.nc has [0.5,1.5,2.5]          ={has_seq('fig10.nc', f10_bad)}")
    print("\nDONE")


if __name__ == "__main__":
    main()
