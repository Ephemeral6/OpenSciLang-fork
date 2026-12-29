"""Independent verification of Choudhury et al. (arXiv:2607.08003v1) Fig. 5
and the exact rational branching models M1-M4, current thresholds, and
replicate-averaging analysis.

Usage:
    python verify_t2_co2rr.py path/to/2607.08003v1.pdf
"""

from fractions import Fraction
import hashlib
import math
import re
import sys
import zlib
import numpy as np
from PIL import Image


def extract_fig5_rgb(pdf_bytes):
    """Extract Fig. 5 RGB XObject (1377x1095) and SMask directly from PDF bytes."""
    def get_stream(obj_num):
        pat = rf"(?<![0-9]){obj_num}\s+0\s+obj\s*<<(.*?)>>\s*stream\r?\n".encode()
        m = re.search(pat, pdf_bytes, re.S)
        if not m:
            raise ValueError(f"PDF object {obj_num} not found")
        hdr = m.group(1)
        start = m.end()
        lm = re.search(rb"/Length\s+(\d+)", hdr)
        if lm:
            raw = pdf_bytes[start:start + int(lm.group(1))]
        else:
            raw = pdf_bytes[start:pdf_bytes.index(b"endstream", start)].rstrip(b"\r\n")
        return hdr, zlib.decompress(raw)

    # Locate the 1377x1095 image with SMask
    img_obj = smask_obj = None
    for m in re.finditer(rb"(\d+)\s+0\s+obj\s*<<(.*?)>>\s*stream\r?\n", pdf_bytes, re.S):
        hdr = m.group(2)
        if (b"/Width 1377" in hdr) and (b"/Height 1095" in hdr) and (b"/SMask" in hdr):
            img_obj = int(m.group(1))
            sm = re.search(rb"/SMask\s+(\d+)\s+0\s+R", hdr)
            smask_obj = int(sm.group(1))
            break
    if img_obj is None:
        # Fallback: locate via /Im4 80 0 R if compressed inside page header match
        img_obj, smask_obj = 77, 81
    _, data_rgb = get_stream(img_obj)
    _, data_a = get_stream(smask_obj)
    rgb_sha = hashlib.sha256(data_rgb).hexdigest()
    rgb = np.frombuffer(data_rgb, dtype=np.uint8).reshape((1095, 1377, 3)).astype(np.float64)
    a = np.frombuffer(data_a, dtype=np.uint8).reshape((1095, 1377, 1)).astype(np.float64) / 255.0
    comp = np.round(rgb * a + 255.0 * (1.0 - a)).astype(np.float64)
    return comp, rgb_sha, len(data_rgb)


def find_runs(mask, min_len=1):
    idx = np.where(mask)[0]
    if len(idx) == 0:
        return []
    runs = []
    s = p = idx[0]
    for x in idx[1:]:
        if x == p + 1:
            p = x
        else:
            if p - s + 1 >= min_len:
                runs.append((s, p))
            s = p = x
    if p - s + 1 >= min_len:
        runs.append((s, p))
    return runs


def calibrate_panel(img, x0, x1, y0, y1, tick_vals):
    gray = img.mean(axis=2)
    dark = gray[y0:y1, x0:x1] < 80
    vlines = [(x0 + a, x0 + b) for a, b in find_runs(dark.mean(axis=0) > 0.6, 1)]
    hlines = [(y0 + a, y0 + b) for a, b in find_runs(dark.mean(axis=1) > 0.6, 1)]
    lx = vlines[0][0]
    ty = int(round(0.5 * (hlines[0][0] + hlines[0][1])))
    by = int(round(0.5 * (hlines[-1][0] + hlines[-1][1])))
    tick_strip = gray[ty - 5:by + 6, lx - 10:lx - 2].mean(axis=1) < 150
    ticks = [ty - 5 + 0.5 * (a + b) for a, b in find_runs(tick_strip, 1)]
    assert len(ticks) == len(tick_vals), f"tick mismatch: {ticks} vs {tick_vals}"
    vals = np.array(tick_vals, dtype=np.float64)
    ys = np.array(ticks, dtype=np.float64)
    slope, intercept = np.polyfit(vals, ys, 1)
    max_resid = float(np.max(np.abs(ys - (intercept + slope * vals))))
    return lx, vlines[-1][1], ty, by, intercept, slope, max_resid


def bottom_up_bar_top(img, cx, y_base, y_min):
    """Walk upward from y_base-3 inside a bar column strip until white background."""
    strip = img[y_min:y_base - 2, cx - 3:cx + 4, :].mean(axis=1)  # (N, 3)
    # Walk upward from bottom
    gray = strip.mean(axis=1)
    # Interior color just above baseline
    is_white = (strip.min(axis=1) > 240) & (gray > 242)
    y_top = y_min
    for k in range(len(is_white) - 1, -1, -1):
        if is_white[k]:
            # Check that next 2 pixels up are also white (avoid single antialias flicker)
            if k >= 1 and is_white[k - 1]:
                # Subpixel edge between white (k) and bar (k+1..k+3)
                g_w = 255.0
                g_b = float(np.median(gray[min(len(gray)-1, k+3):min(len(gray), k+10)]))
                if g_b < 240:
                    # 50% crossing between g_w and g_b (or dark outline center if darker than g_b)
                    win_lo = max(0, k - 1)
                    win_hi = min(len(gray) - 1, k + 4)
                    # Interpolate first crossing from white to interior
                    mid = 0.5 * (g_w + g_b)
                    y_top = y_min + k + 0.5
                    for j in range(win_lo, win_hi):
                        if gray[j] >= mid >= gray[j + 1]:
                            frac = (gray[j] - mid) / (gray[j] - gray[j + 1] + 1e-12)
                            y_top = y_min + j + frac
                            break
                break
    return y_top


def digitize_fig5(img):
    print("=== 1. Independent Fig. 5 Digitization ===")
    # Panel a: 0..50
    lx, rx, ty, by, a0, ab, ares = calibrate_panel(img, 50, 680, 10, 520, [50, 40, 30, 20, 10, 0])
    print(f"Panel a: {-ab:.4f} px/pp (1 px = {-1/ab:.3f} pp), max tick resid = {ares:.3f} px")
    groups_a = [(lx + 5 + a, lx + 5 + b) for a, b in find_runs(img[by - 12, lx + 5:rx - 5].min(axis=1) < 230, 20)]
    labels_a = [("4:1", "6.8"), ("4:1", "7.5"), ("3:1", "6.8"), ("3:1", "7.5"),
                ("2:1", "6.8"), ("2:1", "7.5"), ("1:1", "6.8"), ("1:1", "7.5")]
    centers_a = []
    for x0, x1 in groups_a:
        xm = 0.5 * (x0 + x1)
        centers_a.extend([int(round(0.5 * (x0 + xm))), int(round(0.5 * (xm + x1)))])
    vals_a = {}
    for (cat, ph), cx in zip(labels_a, centers_a):
        yt = bottom_up_bar_top(img, cx, by, ty + 10)
        v = (yt - a0) / ab
        vals_a[(cat, ph)] = v
        print(f"  5a {cat} pH {ph}: cx={cx}, y_top={yt:.2f} -> {v:.2f}%")

    # Panel b: 0..120 stacked Formate(blue), Methanol(green), Acetate(red)
    lx, rx, ty, by, b0, bb, bres = calibrate_panel(img, 700, 1340, 10, 520, [120, 100, 80, 60, 40, 20, 0])
    print(f"\nPanel b: {-bb:.4f} px/pp (1 px = {-1/bb:.3f} pp), max tick resid = {bres:.3f} px")
    groups_b = [(lx + 5 + a, lx + 5 + b) for a, b in find_runs(img[by - 12, lx + 5:rx - 5].min(axis=1) < 220, 20)]
    centers_b = []
    for x0, x1 in groups_b:
        xm = 0.5 * (x0 + x1)
        centers_b.extend([int(round(0.5 * (x0 + xm))), int(round(0.5 * (xm + x1)))])
    vals_b = {}
    for (cat, ph), cx in zip(labels_a, centers_b):
        strip = img[ty + 5:by, cx - 3:cx + 4, :].mean(axis=1)
        R, G, B = strip[:, 0], strip[:, 1], strip[:, 2]
        gray = strip.mean(axis=1)
        is_blue = (B - R > 40) & (B - G > 15)
        is_green = (G - R > 15) & (G - B > 15)
        is_red = (R - G > 40) & (R - B > 40)

        def top_boundary_y(mask):
            runs = find_runs(mask, 3)
            if not runs:
                return None
            # Pick lowest (closest to bottom) contiguous run of color? No, largest run
            s, e = max(runs, key=lambda r: r[1] - r[0])
            # Black horizontal outline sits immediately above the color run (within 3 px)
            ys = np.arange(max(0, s - 3), s + 2)
            # Darkest gray center
            mn = ys[np.argmin(gray[ys])]
            lo, hi = max(0, mn - 1), min(len(gray) - 1, mn + 1)
            yy = np.arange(lo, hi + 1)
            w = np.maximum(255.0 - gray[yy] - 40.0, 0.0)
            y_rel = float(np.sum(yy * w) / np.sum(w)) if w.sum() > 0 else float(mn)
            return ty + 5 + y_rel

        yb = top_boundary_y(is_blue)
        yg = top_boundary_y(is_green)
        yr = top_boundary_y(is_red)
        cb = (yb - b0) / bb if yb is not None else 0.0
        cg = (yg - b0) / bb if yg is not None else cb
        cr = (yr - b0) / bb if yr is not None else cg
        # Guard rounding/missing segments
        F = cb
        M = cg - cb
        A = cr - cg
        vals_b[(cat, ph)] = (F, M, A, cr)
        print(f"  5b {cat} pH {ph}: F={F:.2f}%, M={M:.2f}%, A={A:.2f}%, sum={cr:.2f}%, unplotted={100-cr:.2f}%")

    # Panel c: 0..40
    lx, rx, ty, by, c0, cb, cres = calibrate_panel(img, 50, 680, 540, 1050, [40, 30, 20, 10, 0])
    print(f"\nPanel c: {-cb:.4f} px/pp (1 px = {-1/cb:.3f} pp), max tick resid = {cres:.3f} px")
    groups_c = [(lx + 5 + a, lx + 5 + b) for a, b in find_runs(img[by - 12, lx + 5:rx - 5].min(axis=1) < 230, 20)]
    labels_c = [("HCO3", "4:1"), ("HCO3", "1:1"), ("PO4", "4:1"), ("PO4", "1:1"), ("Cl", "4:1"), ("Cl", "1:1")]
    centers_c = []
    for x0, x1 in groups_c:
        xm = 0.5 * (x0 + x1)
        centers_c.extend([int(round(0.5 * (x0 + xm))), int(round(0.5 * (xm + x1)))])
    vals_c = {}
    for (buf, cat), cx in zip(labels_c, centers_c):
        yt = bottom_up_bar_top(img, cx, by, ty + 10)
        v = (yt - c0) / cb
        vals_c[(buf, cat)] = v
        print(f"  5c {buf:4s} {cat}: cx={cx}, y_top={yt:.2f} -> {v:.2f}%")

    print(f"\nInternal discrepancy (Cu:Fe 1:1, HCO3-, pH 6.8): 5a={vals_a[('1:1','6.8')]:.2f}% vs 5c={vals_c[('HCO3','1:1')]:.2f}% (diff={vals_c[('HCO3','1:1')]-vals_a[('1:1','6.8')]:+.2f} pp)")
    return vals_a, vals_b, vals_c


def frac_0p1pp(pct):
    """Round percentage to nearest 0.1 pp as an exact Fraction."""
    tenths = int(round(pct * 10.0))
    return Fraction(tenths, 1000)


# Exact stoichiometric accounting (electrons per molecule)
NE = {
    "H2": Fraction(2), "CO": Fraction(2), "HCOO": Fraction(2),
    "CH3OH": Fraction(6), "CH4": Fraction(8),
    "Ac": Fraction(8), "C2H4": Fraction(12), "EtOH": Fraction(12),
}
NC = {
    "H2": Fraction(0), "CO": Fraction(1), "HCOO": Fraction(1),
    "CH3OH": Fraction(1), "CH4": Fraction(1),
    "Ac": Fraction(2), "C2H4": Fraction(2), "EtOH": Fraction(2),
}


def verify_state(name, rates, co2_in, her_in, J_expected, target_x, target_y, target_z, step_e_total):
    assert all(r >= 0 for r in rates.values()), f"{name}: negative rate {rates}"
    assert rates["H2"] == her_in, f"{name}: HER mismatch"
    c_out = sum(NC[k] * rates[k] for k in rates)
    assert c_out == co2_in, f"{name}: carbon balance {c_out} != {co2_in}"
    j_map = {k: NE[k] * rates[k] for k in rates}
    J = sum(j_map.values())
    assert J == J_expected, f"{name}: J {J} != {J_expected}"
    assert J == step_e_total, f"{name}: pathway e- {step_e_total} != {J}"
    fe = {k: j_map[k] / J for k in rates}
    assert sum(fe.values()) == 1, f"{name}: FE sum != 1"
    assert fe["Ac"] == target_x and fe["HCOO"] == target_y and fe["CH3OH"] == target_z, f"{name}: target FE mismatch"
    if rates["EtOH"] > 0:
        assert fe["Ac"] / fe["EtOH"] == Fraction(2, 3) * (rates["Ac"] / rates["EtOH"]), f"{name}: Ac/EtOH mismatch"
    return fe, j_map


def solve_m1_m2(x, y, z):
    a, f, m = x / 8, y / 2, z / 6
    e = Fraction(1, 800)
    B = a + 2 * e
    q = Fraction(4, 5)
    hcco = B / q
    c2h4 = hcco * (1 - q)
    # CO* coupling fraction = 4/5 -> 2*hcco coupled, (1/4)*2*hcco = hcco/2 uncoupled -> half CO, half CH4
    co_uncoupled = hcco / 2
    co = co_uncoupled / 2
    ch4 = co_uncoupled / 2
    co_star = m + 2 * hcco + co + ch4
    co2_in = f + co_star
    # M1: solution capture (desorb a+e, direct red e; capture wins a/(a+e) of desorbed -> Ac=a, readsorb=e -> EtOH=2e)
    desorb = a + e
    red_direct = e
    assert desorb + red_direct == B
    cap = desorb * (a / (a + e))
    readsorb = desorb - cap
    etoh = red_direct + readsorb
    # Pathway electron count
    step_e_m1 = (2 * f + 2 * co_star + 4 * m + 6 * ch4
                 + 3 * hcco + 1 * B + 5 * c2h4 + 4 * etoh)
    her_j = Fraction(1) - step_e_m1
    assert her_j >= 0, f"M1 negative HER {her_j}"
    her = her_j / 2
    step_e_m1 += 2 * her
    rates_m1 = {"H2": her, "CO": co, "HCOO": f, "CH3OH": m, "CH4": ch4,
                "Ac": cap, "C2H4": c2h4, "EtOH": etoh}
    fe1, _ = verify_state("M1", rates_m1, co2_in, her, Fraction(1), x, y, z, step_e_m1)

    # M2: direct surface attack, desorption = 0, odds a : 2e
    rates_m2 = {"H2": her, "CO": co, "HCOO": f, "CH3OH": m, "CH4": ch4,
                "Ac": B * a / (a + 2 * e), "C2H4": c2h4, "EtOH": B * 2 * e / (a + 2 * e)}
    step_e_m2 = (2 * f + 2 * co_star + 4 * m + 6 * ch4
                 + 3 * hcco + 1 * B + 5 * c2h4 + 4 * rates_m2["EtOH"] + 2 * her)
    fe2, _ = verify_state("M2", rates_m2, co2_in, her, Fraction(1), x, y, z, step_e_m2)
    assert rates_m1 == rates_m2 and fe1 == fe2
    return rates_m1, fe1


def solve_m3(x, y, z):
    a, f, m = x / 8, y / 2, z / 6
    # surface odds 4:1 (Ac:EtOH), desorption=0
    etoh = a / 4
    B = a + etoh
    q = Fraction(3, 4) + x / 2
    hcco = Fraction(5) * a / (4 * q)
    assert hcco * q == B
    c2h4 = hcco * (1 - q)
    her_j = (1 - x) / 20
    her = her_j / 2
    # residual current to equimolar CO/CH4 (avg 5 e- per C, i.e., 2*co + 8*ch4 = 10*co)
    used_j = 8 * a + 12 * etoh + 12 * c2h4 + 2 * f + 6 * m + her_j
    res_j = Fraction(1) - used_j
    assert res_j >= 0, f"M3 negative residual current {res_j}"
    co = res_j / 10
    ch4 = res_j / 10
    co_star = m + 2 * hcco + co + ch4
    co2_in = f + co_star
    step_e = (2 * f + 2 * co_star + 4 * m + 6 * ch4
              + 3 * hcco + 1 * B + 5 * c2h4 + 4 * etoh + 2 * her)
    rates = {"H2": her, "CO": co, "HCOO": f, "CH3OH": m, "CH4": ch4,
             "Ac": a, "C2H4": c2h4, "EtOH": etoh}
    fe, j_map = verify_state("M3", rates, co2_in, her, Fraction(1), x, y, z, step_e)
    return rates, fe, j_map, {"p_formate": f / co2_in, "her": her, "div": 1 - q}


def solve_m4(x, y, z, scale=Fraction(1)):
    # At J=1 first, then multiply molar inputs by scale / x
    a0, f0, m0 = x / 8, y / 2, z / 6
    etoh0 = a0 / 6
    B0 = a0 + etoh0
    q = Fraction(5, 6)
    hcco0 = B0 / q
    c2h40 = hcco0 * (1 - q)
    her_j0 = Fraction(1, 20)
    her0 = her_j0 / 2
    used0 = 8 * a0 + 12 * etoh0 + 12 * c2h40 + 2 * f0 + 6 * m0 + her_j0
    res0 = Fraction(1) - used0
    assert res0 >= 0, f"M4 negative residual current {res0}"
    co0 = res0 / 10
    ch40 = res0 / 10
    mult = scale / x
    rates = {k: v * mult for k, v in {
        "H2": her0, "CO": co0, "HCOO": f0, "CH3OH": m0, "CH4": ch40,
        "Ac": a0, "C2H4": c2h40, "EtOH": etoh0
    }.items()}
    co_star = rates["CH3OH"] + 2 * (hcco0 * mult) + rates["CO"] + rates["CH4"]
    co2_in = rates["HCOO"] + co_star
    step_e = (2 * rates["HCOO"] + 2 * co_star + 4 * rates["CH3OH"] + 6 * rates["CH4"]
              + 3 * (hcco0 * mult) + 1 * (B0 * mult) + 5 * rates["C2H4"]
              + 4 * rates["EtOH"] + 2 * rates["H2"])
    fe, j_map = verify_state("M4", rates, co2_in, rates["H2"], mult, x, y, z, step_e)
    return rates, fe, j_map


def main():
    pdf_path = sys.argv[1]
    pdf_bytes = open(pdf_path, "rb").read()
    print(f"PDF bytes: {len(pdf_bytes)}, SHA-256: {hashlib.sha256(pdf_bytes).hexdigest()}")
    img, rgb_sha, rgb_len = extract_fig5_rgb(pdf_bytes)
    print(f"Fig. 5 RGB bytes: {rgb_len}, SHA-256: {rgb_sha}")

    vals_a, vals_b, vals_c = digitize_fig5(img)

    # Build 22 exact Fraction targets (rounded to 0.1 pp from our own digitization)
    print("\n=== 2. Exact Fraction Models M1-M4 (22 targets) ===")
    targets = []
    cats = ["4:1", "3:1", "2:1", "1:1"]
    for c in cats:
        for ph in ("6.8", "7.5"):
            fb, mb, _, _ = vals_b[(c, ph)]
            targets.append(("5a", f"{c} pH{ph}", frac_0p1pp(vals_a[(c, ph)]), frac_0p1pp(fb), frac_0p1pp(mb)))
    for c in cats:
        for ph in ("6.8", "7.5"):
            fb, mb, ab, _ = vals_b[(c, ph)]
            targets.append(("5b", f"{c} pH{ph}", frac_0p1pp(ab), frac_0p1pp(fb), frac_0p1pp(mb)))
    for buf in ("HCO3", "PO4", "Cl"):
        for c in ("4:1", "1:1"):
            targets.append(("5c", f"{buf} {c}", frac_0p1pp(vals_c[(buf, c)]), Fraction(2, 10), Fraction(5, 100)))

    min_m1_her = None
    min_m3_coch4 = None
    m3_by_key = {}
    m4_by_key = {}
    for panel, label, x, y, z in targets:
        r1, fe1 = solve_m1_m2(x, y, z)
        r3, fe3, j3, info3 = solve_m3(x, y, z)
        r4, fe4, j4 = solve_m4(x, y, z)
        assert r4["Ac"] == Fraction(1, 8)
        if panel == "5b" and label == "3:1 pH7.5":
            print(f"  Worked example 5b 3:1 pH 7.5: Ac={r1['Ac']}, EtOH={r1['EtOH']}, "
                  f"molar Ac/EtOH={r1['Ac']/r1['EtOH']}, FE Ac/EtOH={fe1['Ac']/fe1['EtOH']}, M4 J={sum(j4.values())}")
        if label.endswith("pH7.5"):
            r4s, fe4s, _ = solve_m4(x, y, z, scale=Fraction(9, 10))
            assert fe4s == fe4 and r4s["Ac"] == Fraction(9, 80)
        her_fe = fe1["H2"]
        coch4_fe = fe3["CO"] + fe3["CH4"]
        if min_m1_her is None or her_fe < min_m1_her[0]:
            min_m1_her = (her_fe, panel, label)
        if min_m3_coch4 is None or coch4_fe < min_m3_coch4[0]:
            min_m3_coch4 = (coch4_fe, panel, label)
        m3_by_key[(panel, label)] = info3
        m4_by_key[(panel, label)] = (r4, j4)

    print(f"All 22 targets passed exact C, e-, FE=1, Ac/EtOH=(2/3)r_Ac/r_EtOH, M1==M2, and M4 9/10 scaling!")
    print(f"  Min M1 HER FE: {float(min_m1_her[0]):.4f} ({min_m1_her[1]} {min_m1_her[2]})")
    print(f"  Min M3 CO+CH4 FE: {float(min_m3_coch4[0]):.4f} ({min_m3_coch4[1]} {min_m3_coch4[2]})")

    # Verify directional drops across all 8 pH comparisons
    m3_ok = 0
    m4_ok = 0
    print("\n=== 3. Exact pH Thresholds t* = x(6.8)/x(7.5) & Model Comparisons ===")
    for panel in ("5a", "5b"):
        for c in cats:
            k68 = (panel, f"{c} pH6.8")
            k75 = (panel, f"{c} pH7.5")
            x68 = next(t[2] for t in targets if t[0] == panel and t[1] == f"{c} pH6.8")
            x75 = next(t[2] for t in targets if t[0] == panel and t[1] == f"{c} pH7.5")
            tstar = x68 / x75
            i68, i75 = m3_by_key[k68], m3_by_key[k75]
            if i75["p_formate"] < i68["p_formate"] and i75["her"] < i68["her"] and i75["div"] < i68["div"]:
                m3_ok += 1
            _, j68 = m4_by_key[k68]
            _, j75 = m4_by_key[k75]
            if j75["H2"] < j68["H2"] and j75["HCOO"] < j68["HCOO"]:
                m4_ok += 1
            print(f"  {panel} {c}: x6.8={x68}, x7.5={x75}, t* = {tstar} ({float(tstar):.4f})")
    print(f"M3 (p_formate, HER, 1-q all fall): {m3_ok}/8")
    print(f"M4 (abs HER & formate currents fall): {m4_ok}/8")

    # 4. Replicate-averaging synthetic counterexample and covariance bound
    print("\n=== 4. Replicate-Averaging Analysis ===")
    j68 = [Fraction(1), Fraction(1), Fraction(1)]
    x68 = [Fraction(3002, 10000)] * 3
    j75_neg = [Fraction(3, 2), Fraction(1), Fraction(1, 2)]
    x75 = [Fraction(2206, 10000), Fraction(3206, 10000), Fraction(4206, 10000)]
    j75_pos = list(reversed(j75_neg))
    m68 = sum(j * x for j, x in zip(j68, x68)) / 3
    m75_neg = sum(j * x for j, x in zip(j75_neg, x75)) / 3
    m75_pos = sum(j * x for j, x in zip(j75_pos, x75)) / 3
    fe_cw_75 = m75_neg / (sum(j75_neg) / 3)
    print(f"  Synthetic 1:1: mean j_Ac pH6.8={m68}, pH7.5(neg)={m75_neg}, pH7.5(pos)={m75_pos}")
    print(f"    pH7.5 arith mean FE={sum(x75)/3} ({float(sum(x75)/3):.4f}), charge-weighted FE={fe_cw_75} ({float(fe_cw_75):.4f}) < {float(x68[0]):.4f}")
    # Check CV and sd_x of synthetic example (population)
    jbar = float(sum(j75_neg) / 3)
    sd_j = math.sqrt(sum((float(j) - jbar) ** 2 for j in j75_neg) / 3)
    xbar = float(sum(x75) / 3)
    sd_x = math.sqrt(sum((float(x) - xbar) ** 2 for x in x75) / 3)
    print(f"    synthetic pH7.5 pop CV_J={sd_j/jbar:.4f}, sd_x={sd_x:.4f}")

    # Illustrative covariance interval CV_J=0.10, sd_x=0.02 for 5a
    cv, sdx = 0.10, 0.02
    print("  Illustrative 5a threshold intervals (CV_J=0.10, sd_x=0.02):")
    for c in cats:
        xa = float(next(t[2] for t in targets if t[0] == "5a" and t[1] == f"{c} pH6.8"))
        xb = float(next(t[2] for t in targets if t[0] == "5a" and t[1] == f"{c} pH7.5"))
        t_lo = (xa - cv * sdx) / (xb + cv * sdx)
        t_hi = (xa + cv * sdx) / (xb - cv * sdx)
        print(f"    {c}: [{t_lo:.3f}, {t_hi:.3f}] (width={t_hi-t_lo:.3f})")

    # 4:1-like extreme dispersion counterexample
    j68_b = [Fraction(1, 2), Fraction(1), Fraction(3, 2)]
    x68_b = [Fraction(0), Fraction(6, 100), Fraction(12, 100)]
    j75_b_neg = [Fraction(9, 10), Fraction(6, 10), Fraction(3, 10)]
    x75_b = [Fraction(6, 100), Fraction(16, 100), Fraction(26, 100)]
    j75_b_pos = list(reversed(j75_b_neg))
    mb68 = sum(j * x for j, x in zip(j68_b, x68_b)) / 3
    mb75n = sum(j * x for j, x in zip(j75_b_neg, x75_b)) / 3
    mb75p = sum(j * x for j, x in zip(j75_b_pos, x75_b)) / 3
    print(f"  4:1-like counterexample: mean J ratio={(sum(j75_b_neg)/3)/(sum(j68_b)/3)}, "
          f"mean j_Ac pH6.8={float(mb68):.3f}, pH7.5(neg)={float(mb75n):.3f}, pH7.5(pos)={float(mb75p):.3f}")


if __name__ == "__main__":
    main()
