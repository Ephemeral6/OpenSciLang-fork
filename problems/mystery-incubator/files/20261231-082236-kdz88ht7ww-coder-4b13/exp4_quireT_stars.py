#!/usr/bin/env python3
"""
Experiment 4 (voynich-b Round 2):
1200-1400px Fine-Grained Quire T Marginal Star-Glyph Morphology
(Polar-FFT Ray/Point Count, Comet-Tail Asymmetry, Star Radius, Red/Yellow/Plain Pigment)
vs Paragraph Text Structure & Physical Bifolio Codicology (23 folios, f103r-f116r).
"""
import os, re, json, math, time
from collections import Counter, defaultdict
import numpy as np
import cv2
from scipy import stats

DATA_DIR = ".local-data"
IMG_DIR = os.path.join(DATA_DIR, "iiif_b2")
QUIRE_T_FOLIOS = [
    ("f103r", 1), ("f103v", 1), ("f104r", 2), ("f104v", 2), ("f105r", 3), ("f105v", 3),
    ("f106r", 4), ("f106v", 4), ("f107r", 5), ("f107v", 5), ("f108r", 6), ("f108v", 6),
    ("f111r", 6), ("f111v", 6), ("f112r", 5), ("f112v", 5), ("f113r", 4), ("f113v", 4),
    ("f114r", 3), ("f114v", 3), ("f115r", 2), ("f115v", 2), ("f116r", 1),
]

def find_quire_t_image(fid):
    p14 = os.path.join(IMG_DIR, f"glyph1400_{fid}.jpg")
    p12 = os.path.join(IMG_DIR, f"stars1200_{fid}.jpg")
    if os.path.exists(p14):
        return p14, 1400
    if os.path.exists(p12):
        return p12, 1200
    return None, 0

def parse_quire_t_paragraphs(path):
    """Parse every line & paragraph (<%>) in Quire T folios with normalized vertical line index y_rel."""
    folio_lines = defaultdict(list)
    for raw in open(path, encoding="utf-8", errors="replace"):
        s = raw.strip()
        m = re.match(r"^<(f1\d\d[rv])\.(\d+),([^>]+)>\s+(.*)$", s)
        if not m:
            continue
        fid, lno, loc, body = m.group(1), int(m.group(2)), m.group(3), m.group(4)
        if not re.search(r"[@+]P", loc):
            continue
        is_para_start = ("@P" in loc) or ("<%>" in body)
        body_c = re.sub(r"<!.*?>|<[^>]*>", " ", body)
        body_c = re.sub(r"\[[^\]]*\]", lambda mm: mm.group(0)[1:-1].split(":")[0], body_c)
        toks = [re.sub(r"[^a-z]", "", w.lower()) for w in re.split(r"[.,\s]+", body_c)]
        toks = [w for w in toks if w]
        folio_lines[fid].append({"lno": lno, "is_start": is_para_start, "tokens": toks})

    folio_paras = {}
    for fid, lns in folio_lines.items():
        n_lns = len(lns)
        if n_lns < 5:
            continue
        paras = []
        cur = None
        for i, ln in enumerate(lns):
            if ln["is_start"] or cur is None:
                if cur is not None:
                    paras.append(cur)
                cur = {
                    "start_line": i,
                    "y_rel": (i + 0.5) / n_lns,
                    "n_lines": 1,
                    "tokens": list(ln["tokens"]),
                    "first_word": ln["tokens"][0] if ln["tokens"] else "",
                }
            else:
                cur["n_lines"] += 1
                cur["tokens"].extend(ln["tokens"])
        if cur is not None:
            paras.append(cur)
        # Add derived linguistic features per paragraph
        for p in paras:
            ws = p["tokens"]
            fw = p["first_word"]
            p["n_words"] = len(ws)
            p["init_gallow"] = fw[0] if (fw and fw[0] in "pftk") else ("q" if fw.startswith("q") else "other")
            p["has_pf_init"] = 1 if (fw and fw[0] in "pf") else 0
            p["has_tk_init"] = 1 if (fw and fw[0] in "tk") else 0
            p["qo_rate"] = sum(1 for w in ws if w.startswith("qo")) / max(len(ws), 1)
            p["edy_rate"] = sum(1 for w in ws if w.endswith("edy")) / max(len(ws), 1)
            p["mean_wlen"] = float(np.mean([len(w) for w in ws])) if ws else 0.0
            p["daiin_rate"] = sum(1 for w in ws if w == "daiin") / max(len(ws), 1)
        folio_paras[fid] = {"n_lines": n_lns, "paras": paras}
    return folio_paras

def detect_stars_highres(img_path, fid):
    """
    Detect all marginal stars in Quire T left margin at 1200-1400px using Red-Anchor Column Lock
    + fine-grained polar-FFT ray-count estimation, tail asymmetry, diameter, and pigment class.
    """
    bgr = cv2.imread(img_path)
    H, W = bgr.shape[:2]
    lab = cv2.cvtColor(bgr, cv2.COLOR_BGR2LAB).astype(np.float32)
    hsv = cv2.cvtColor(bgr, cv2.COLOR_BGR2HSV).astype(np.float32)
    gray = cv2.cvtColor(bgr, cv2.COLOR_BGR2GRAY).astype(np.float32)
    bg = cv2.GaussianBlur(gray, (51, 51), 0)
    ink_diff = bg - gray

    # Estimate parchment median Lab from central text block
    cx0, cx1 = int(0.25 * W), int(0.85 * W)
    cy0, cy1 = int(0.08 * H), int(0.92 * H)
    med_L = float(np.median(lab[cy0:cy1, cx0:cx1, 0]))
    med_a = float(np.median(lab[cy0:cy1, cx0:cx1, 1]))
    med_b = float(np.median(lab[cy0:cy1, cx0:cx1, 2]))

    # Find text vertical extent [y_top, y_bot] from main body [0.24W..0.85W]
    body_ink = (ink_diff[:, cx0:cx1] > 24.0).astype(np.uint8)
    row_sum = body_ink.sum(axis=1)
    active_rows = np.where(row_sum > max(15, 0.015 * (cx1 - cx0)))[0]
    active_rows = active_rows[(active_rows > int(0.04 * H)) & (active_rows < int(0.96 * H))]
    y_top = int(active_rows[0]) if len(active_rows) > 10 else int(0.08 * H)
    y_bot = int(active_rows[-1]) if len(active_rows) > 10 else int(0.92 * H)

    # Search left margin strip for stars: x in [0.05*W, 0.25*W] (recto has binding on left, verso has edge on left)
    xm0, xm1 = int(0.04 * W), int(0.25 * W)
    strip_lab = lab[y_top:y_bot, xm0:xm1]
    strip_ink = ink_diff[y_top:y_bot, xm0:xm1]
    sh, sw = strip_ink.shape

    # 1. Red-anchor column lock: red pigment (dA = lab_a - med_a > 10) inside left margin
    dA = strip_lab[:, :, 1] - med_a
    dB = strip_lab[:, :, 2] - med_b
    red_px = (dA > 11.0) & (strip_lab[:, :, 0] < med_L - 8.0)
    col_red = red_px.sum(axis=0)
    if col_red.max() >= 15:
        x_star_col = int(np.argmax(cv2.GaussianBlur(col_red.astype(np.float32).reshape(1, -1), (1, 31), 0)))
    else:
        # Fallback: peak of isolated ink density left of main text edge
        col_ink = (strip_ink > 24.0).sum(axis=0)
        x_star_col = int(0.45 * sw)

    # Lock horizontal band around x_star_col (+/- 0.045*W)
    half_band = int(0.045 * W)
    bx0 = max(0, x_star_col - half_band)
    bx1 = min(sw, x_star_col + half_band)

    # Combine dark ink + red/yellow pigment in star column band
    band_ink = strip_ink[:, bx0:bx1]
    band_dA = dA[:, bx0:bx1]
    band_dB = dB[:, bx0:bx1]
    star_fg = ((band_ink > 22.0) | (band_dA > 10.0)).astype(np.uint8)
    # Close tiny gaps inside star rays so each star forms 1 connected component
    star_fg = cv2.morphologyEx(star_fg, cv2.MORPH_CLOSE, cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (7, 7)))
    star_fg = cv2.morphologyEx(star_fg, cv2.MORPH_OPEN, np.ones((3, 3), np.uint8))

    n_cc, lbl, st, cent = cv2.connectedComponentsWithStats(star_fg, connectivity=8)
    # Scale-normalized size filters (at 1200px, a star is ~25-70px diameter)
    min_diam = int(0.016 * W)
    max_diam = int(0.095 * W)
    stars = []
    for i in range(1, n_cc):
        area = int(st[i, cv2.CC_STAT_AREA])
        bw = int(st[i, cv2.CC_STAT_WIDTH])
        bh = int(st[i, cv2.CC_STAT_HEIGHT])
        x, y = int(st[i, cv2.CC_STAT_LEFT]), int(st[i, cv2.CC_STAT_TOP])
        if bw < min_diam or bh < min_diam or bw > max_diam or bh > max_diam * 1.45:
            continue
        if area < (min_diam * min_diam * 0.22):
            continue
        # Reject components clipped by right edge of band (leaked main text)
        if x + bw >= (bx1 - bx0) - 2 and bw > 0.65 * (bx1 - bx0):
            continue

        cx_local = float(cent[i][0])
        cy_local = float(cent[i][1])
        # Full-image coordinates
        cx_img = xm0 + bx0 + cx_local
        cy_img = y_top + cy_local
        y_rel = float(cy_local / max(sh, 1))

        # Extract local patch around star centroid (radius = 0.048 * W)
        pr = int(0.048 * W)
        px0, px1 = max(0, int(cx_img - pr)), min(W, int(cx_img + pr + 1))
        py0, py1 = max(0, int(cy_img - pr)), min(H, int(cy_img + pr + 1))
        p_lab = lab[py0:py1, px0:px1]
        p_ink = ink_diff[py0:py1, px0:px1]
        p_mask = ((p_ink > 20.0) | ((p_lab[:, :, 1] - med_a) > 9.0)).astype(np.uint8)
        # Keep only the component touching patch center
        nc2, lb2, _, _ = cv2.connectedComponentsWithStats(cv2.morphologyEx(p_mask, cv2.MORPH_CLOSE, np.ones((5, 5), np.uint8)))
        pc_y, pc_x = int(cy_img - py0), int(cx_img - px0)
        # Pick label closest to center
        best_l = lb2[pc_y, pc_x]
        if best_l == 0:
            # Search 7x7 neighborhood
            win = lb2[max(0, pc_y-5):pc_y+6, max(0, pc_x-5):pc_x+6]
            nz = win[win > 0]
            if len(nz) == 0:
                continue
            best_l = int(Counter(nz).most_common(1)[0][0])
        s_bin = (lb2 == best_l).astype(np.uint8)

        # Refine star center using distance transform peak (finds the true core of the star, immune to comet tail!)
        dt = cv2.distanceTransform(s_bin, cv2.DIST_L2, 5)
        max_idx = np.unravel_index(np.argmax(dt), dt.shape)
        core_y, core_x = float(max_idx[0]), float(max_idx[1])
        core_r = float(dt[int(core_y), int(core_x)])

        # Core pigment classification (within r <= max(6, 1.3*core_r))
        yy, xx = np.mgrid[0:s_bin.shape[0], 0:s_bin.shape[1]]
        rr = np.hypot(xx - core_x, yy - core_y)
        core_m = rr <= max(6.0, 1.25 * core_r)
        core_dA = float(np.percentile(p_lab[:, :, 1][core_m] - med_a, 85))
        core_dB = float(np.percentile(p_lab[:, :, 2][core_m] - med_b, 85))
        core_dL = float(med_L - np.percentile(p_lab[:, :, 0][core_m], 15))
        # Classify pigment: Solid Red (core_dA > 10), Yellow/Ochre tinted (core_dA <= 10 & core_dB > 9), Plain/Hollow
        if core_dA > 10.0:
            pig_class = "red"
        elif core_dB > 9.0:
            pig_class = "yellow"
        else:
            pig_class = "plain"

        # Polar radial profile R(theta) for 72 angles (5 deg steps) to count rays & detect comet tail!
        thetas = np.linspace(0, 2 * np.pi, 72, endpoint=False)
        r_outer = np.zeros(72, dtype=np.float64)
        max_scan = min(pr, int(max(s_bin.shape) * 0.7))
        for ti, th in enumerate(thetas):
            ct, st_v = math.cos(th), math.sin(th)
            last_r = 0.0
            for rad in range(1, max_scan):
                rx = int(round(core_x + rad * ct))
                ry = int(round(core_y + rad * st_v))
                if rx < 0 or rx >= s_bin.shape[1] or ry < 0 or ry >= s_bin.shape[0]:
                    break
                if s_bin[ry, rx] > 0:
                    last_r = float(rad)
            r_outer[ti] = last_r

        r_med = float(np.median(r_outer[r_outer > 0])) if np.any(r_outer > 0) else 10.0
        r_max = float(np.max(r_outer))
        r_p90 = float(np.percentile(r_outer, 90))
        # Comet-tail index: single dominant long protrusion (r_max / r_med) + dipole asymmetry |FFT(k=1)| / DC
        fft_mag = np.abs(np.fft.rfft(r_outer))
        dc = max(fft_mag[0], 1e-6)
        dipole_ratio = float(fft_mag[1] / dc)
        tail_ratio = float(r_max / max(r_med, 1.0))
        has_tail = 1 if (tail_ratio > 1.75 and dipole_ratio > 0.14) else 0

        # Ray/Point count estimation via Polar FFT harmonics k = 5, 6, 7, 8, 9 (and peak counting on smoothed R(theta))
        # Smooth r_outer circularly with 3-tap kernel & clamp extreme tail to p90 so tail doesn't pollute FFT!
        r_clamped = np.minimum(r_outer, r_p90 * 1.15)
        r_sm = 0.25 * np.roll(r_clamped, -1) + 0.50 * r_clamped + 0.25 * np.roll(r_clamped, 1)
        fft_rays = np.abs(np.fft.rfft(r_sm - r_sm.mean()))
        harm_scores = {k: float(fft_rays[k]) for k in (5, 6, 7, 8, 9)}
        dom_k = max(harm_scores, key=harm_scores.get)
        # Also count local maxima in r_sm above 0.92 * median
        peaks = 0
        for ti in range(72):
            if r_sm[ti] >= r_sm[(ti - 1) % 72] and r_sm[ti] > r_sm[(ti + 1) % 72] and r_sm[ti] > 0.95 * r_med:
                peaks += 1
        # Harmonic clarity (SNR of dominant ray harmonic k=6..8 vs mean of k=4..12)
        ray_snr = float(fft_rays[dom_k] / max(np.mean(fft_rays[4:13]), 1e-6))

        stars.append({
            "folio": fid, "y_rel": round(y_rel, 4), "cx_norm": round(cx_img / W, 4),
            "r_med_norm": round(r_med / W, 4), "r_p90_norm": round(r_p90 / W, 4),
            "core_r_norm": round(core_r / W, 4),
            "core_dA": round(core_dA, 2), "core_dB": round(core_dB, 2), "core_dL": round(core_dL, 2),
            "pig_class": pig_class,
            "tail_ratio": round(tail_ratio, 3), "dipole_ratio": round(dipole_ratio, 4), "has_tail": has_tail,
            "fft_dom_k": dom_k, "peak_count": peaks, "ray_snr": round(ray_snr, 3),
            "h6_over_h7": round(float(fft_rays[6] / max(fft_rays[7], 1e-6)), 3),
            "h8_over_h7": round(float(fft_rays[8] / max(fft_rays[7], 1e-6)), 3),
        })

    # Sort top to bottom and deduplicate vertically close fragments (< 0.018 y_rel)
    stars.sort(key=lambda s: s["y_rel"])
    dedup = []
    for st_i in stars:
        if dedup and abs(st_i["y_rel"] - dedup[-1]["y_rel"]) < 0.018:
            if st_i["r_p90_norm"] > dedup[-1]["r_p90_norm"]:
                dedup[-1] = st_i
        else:
            dedup.append(st_i)
    return dedup

def main():
    t0 = time.time()
    folio_paras = parse_quire_t_paragraphs(os.path.join(DATA_DIR, "ZL3b-n.txt"))
    all_stars = []
    matched_pairs = []
    folio_summary = []

    for fid, bif in QUIRE_T_FOLIOS:
        img_p, res_w = find_quire_t_image(fid)
        if not img_p or fid not in folio_paras:
            continue
        stars = detect_stars_highres(img_p, fid)
        for s in stars:
            s["B"] = bif
            s["res_w"] = res_w
        all_stars.extend(stars)

        paras = folio_paras[fid]["paras"]
        # 1-to-1 greedy nearest y_rel matching within |dy| < 0.045
        used_p = set()
        n_m = 0
        for s in stars:
            best_j, best_dy = -1, 1e9
            for j, p in enumerate(paras):
                if j in used_p:
                    continue
                dy = abs(s["y_rel"] - p["y_rel"])
                if dy < best_dy:
                    best_dy, best_j = dy, j
            if best_j >= 0 and best_dy < 0.048:
                used_p.add(best_j)
                n_m += 1
                matched_pairs.append({"star": s, "para": paras[best_j], "dy": round(best_dy, 4), "B": bif, "folio": fid})

        pig_c = Counter(s["pig_class"] for s in stars)
        k_c = Counter(s["fft_dom_k"] for s in stars)
        folio_summary.append({
            "folio": fid, "B": bif, "n_stars": len(stars), "n_paras": len(paras), "n_matched": n_m,
            "red": pig_c["red"], "yellow": pig_c["yellow"], "plain": pig_c["plain"],
            "n_tailed": sum(s["has_tail"] for s in stars),
            "mean_r_norm": round(float(np.mean([s["r_med_norm"] for s in stars])), 4) if stars else 0.0,
            "mean_peaks": round(float(np.mean([s["peak_count"] for s in stars])), 2) if stars else 0.0,
            "dom_k_counts": dict(k_c),
        })

    print(f"Detected {len(all_stars)} stars across {len(folio_summary)} Quire T folios; matched {len(matched_pairs)} star-paragraph pairs ({time.time()-t0:.1f}s)")
    pig_tot = Counter(s["pig_class"] for s in all_stars)
    k_tot = Counter(s["fft_dom_k"] for s in all_stars)
    pk_tot = Counter(s["peak_count"] for s in all_stars)
    print(f"  Pigment classes: {dict(pig_tot)} | Tailed stars: {sum(s['has_tail'] for s in all_stars)}/{len(all_stars)} ({100*np.mean([s['has_tail'] for s in all_stars]):.1f}%)")
    print(f"  Polar-FFT dominant ray harmonic k: {dict(sorted(k_tot.items()))}")
    print(f"  Radial peak count distribution: {dict(sorted(pk_tot.items()))}")

    # Test 4A: Fine-grained star traits vs Paragraph Text Features!
    print("\n=== TEST 4A: FINE-GRAINED STAR MORPHOLOGY vs PARAGRAPH TEXT (n=%d pairs) ===" % len(matched_pairs))
    text_metrics = ["n_words", "has_pf_init", "has_tk_init", "qo_rate", "edy_rate", "mean_wlen", "daiin_rate"]
    assoc_results = {}

    # 1. Tailed vs Untailed stars
    tailed = [m for m in matched_pairs if m["star"]["has_tail"] == 1]
    untailed = [m for m in matched_pairs if m["star"]["has_tail"] == 0]
    assoc_results["tailed_vs_untailed"] = {"n_tailed": len(tailed), "n_untailed": len(untailed), "tests": {}}
    print(f"  [Tailed (n={len(tailed)}) vs Untailed (n={len(untailed)})]:")
    for tm in text_metrics:
        va = [m["para"][tm] for m in tailed]
        vb = [m["para"][tm] for m in untailed]
        _, pv = stats.mannwhitneyu(va, vb, alternative="two-sided") if (len(va) >= 5 and len(vb) >= 5) else (0, 1.0)
        assoc_results["tailed_vs_untailed"]["tests"][tm] = {"m_tail": round(float(np.mean(va)), 4), "m_no": round(float(np.mean(vb)), 4), "p": round(float(pv), 5)}
        print(f"    {tm:14s}: tail={np.mean(va):.4f} vs no={np.mean(vb):.4f} (p={pv:.4f})")

    # 2. 3-Class Pigment (Red vs Yellow-tinted vs Plain) Kruskal-Wallis
    assoc_results["pigment_3class_kw"] = {}
    print("  [3-Class Pigment: Red vs Yellow vs Plain (Kruskal-Wallis)]:")
    for tm in text_metrics:
        grps = [[m["para"][tm] for m in matched_pairs if m["star"]["pig_class"] == c] for c in ("red", "yellow", "plain")]
        grps_valid = [g for g in grps if len(g) >= 5]
        _, pv = stats.kruskal(*grps_valid) if len(grps_valid) >= 2 else (0, 1.0)
        assoc_results["pigment_3class_kw"][tm] = {
            "red": round(float(np.mean(grps[0])), 4) if grps[0] else None,
            "yellow": round(float(np.mean(grps[1])), 4) if grps[1] else None,
            "plain": round(float(np.mean(grps[2])), 4) if grps[2] else None,
            "p": round(float(pv), 5)
        }
        print(f"    {tm:14s}: red={np.mean(grps[0]):.4f} yel={np.mean(grps[1]) if grps[1] else 0:.4f} pln={np.mean(grps[2]):.4f} (p={pv:.4f})")

    # 3. Continuous Star Size (r_med_norm), Ray Count (peak_count & fft_dom_k), and Core Yellow/Red vs Text (Spearman)
    assoc_results["continuous_spearman"] = {}
    print("  [Continuous Star Size / Ray-Count / Tail-Ratio vs Text (Spearman)]:")
    for sk in ("r_med_norm", "peak_count", "tail_ratio", "core_dA", "core_dB"):
        assoc_results["continuous_spearman"][sk] = {}
        sx = [m["star"][sk] for m in matched_pairs]
        line_str = []
        for tm in text_metrics:
            ty = [m["para"][tm] for m in matched_pairs]
            rho, pv = stats.spearmanr(sx, ty)
            assoc_results["continuous_spearman"][sk][tm] = {"rho": round(float(rho), 4), "p": round(float(pv), 5)}
            if pv < 0.05:
                line_str.append(f"{tm}:rho={rho:+.3f}(p={pv:.4f})*")
        print(f"    {sk:14s}: " + (", ".join(line_str) if line_str else "all p >= 0.05 (null)"))

    # Test 4B: Physical Bifolio ($B=1..6) Clustering of Fine-Grained Star Morphology!
    print("\n=== TEST 4B: BIFOLIO ($B=1..6) CLUSTERING OF STAR MORPHOLOGY ===")
    bif_tests = {}
    for sk in ("r_med_norm", "peak_count", "tail_ratio", "core_dA", "core_dB"):
        grps = [[s[sk] for s in all_stars if s["B"] == b] for b in range(1, 7)]
        H_stat, pv = stats.kruskal(*grps)
        means = {f"B{b}": round(float(np.mean(grps[b - 1])), 4) for b in range(1, 7)}
        bif_tests[sk] = {"H": round(float(H_stat), 3), "p": float(f"{pv:.3e}"), "means": means}
        print(f"  {sk:14s}: Kruskal H={H_stat:6.2f} p={pv:.3e} | " + " ".join(f"{k}={v:.3f}" for k, v in means.items()))

    # Test 4C: Consecutive Star Alternation on Pigment (Red vs Non-Red) & Tails & Size Autocorrelation
    same_red, tot_adj = 0, 0
    same_tail, tot_adj_t = 0, 0
    sz_a, sz_b = [], []
    by_f = defaultdict(list)
    for s in all_stars:
        by_f[s["folio"]].append(s)
    for fid, sl in by_f.items():
        for a, b in zip(sl, sl[1:]):
            tot_adj += 1
            if (a["pig_class"] == "red") == (b["pig_class"] == "red"):
                same_red += 1
            tot_adj_t += 1
            if a["has_tail"] == b["has_tail"]:
                same_tail += 1
            sz_a.append(a["r_med_norm"]); sz_b.append(b["r_med_norm"])
    p_red_rate = np.mean([s["pig_class"] == "red" for s in all_stars])
    exp_same_red = p_red_rate**2 + (1 - p_red_rate)**2
    # Exact binomial test for alternation (observed same_red < expected)
    z_alt = (same_red - tot_adj * exp_same_red) / math.sqrt(tot_adj * exp_same_red * (1 - exp_same_red))
    p_alt = float(stats.binomtest(same_red, tot_adj, exp_same_red, alternative="two-sided").pvalue)
    sz_rho, sz_p = stats.spearmanr(sz_a, sz_b)
    print(f"\n=== TEST 4C: ADJACENT STAR RHYTHM ===")
    print(f"  Red/Non-Red same-class adj: {same_red}/{tot_adj} ({same_red/tot_adj:.3f} vs exp {exp_same_red:.3f}, z={z_alt:+.2f}, p={p_alt:.3e})")
    print(f"  Adjacent star size lag-1 Spearman: rho={sz_rho:+.4f} (p={sz_p:.4e})")

    out = {
        "n_folios": len(folio_summary),
        "n_stars": len(all_stars),
        "n_matched_pairs": len(matched_pairs),
        "pigment_counts": dict(pig_tot),
        "fft_dom_k_counts": dict(k_tot),
        "peak_counts": dict(pk_tot),
        "tailed_frac": round(float(np.mean([s["has_tail"] for s in all_stars])), 4),
        "test4a_star_text_assoc": assoc_results,
        "test4b_bifolio_clustering": bif_tests,
        "test4c_adjacent_rhythm": {
            "same_red": same_red, "tot_adj": tot_adj, "obs_rate": round(same_red / max(tot_adj, 1), 4),
            "exp_rate": round(float(exp_same_red), 4), "z": round(float(z_alt), 3), "p": float(f"{p_alt:.3e}"),
            "size_lag1_rho": round(float(sz_rho), 4), "size_lag1_p": float(f"{sz_p:.3e}"),
        },
        "folio_summary": folio_summary,
    }
    with open(os.path.join(DATA_DIR, "exp4_results.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved Exp 4 results in {time.time()-t0:.1f}s")

if __name__ == "__main__":
    main()
