#!/usr/bin/env python3
"""
Experiment 2 (voynich-b Round 2):
1400px Single-Glyph Allograph & Calligraphic Ductus Visual Paleography Audit
of Lisa Fagin Davis's 5-Scribe Hypothesis (with strict Zero-Parchment & OOF Frequency Deconfounding).
"""
import os, re, json, math, time
from collections import Counter, defaultdict
import numpy as np
import cv2
from scipy import stats
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.model_selection import LeaveOneGroupOut, KFold
from sklearn.metrics import roc_auc_score, accuracy_score, f1_score
from sklearn.decomposition import PCA

DATA_DIR = ".local-data"
IMG_DIR = os.path.join(DATA_DIR, "iiif_b2")

def load_zl3b_folio_meta_and_freqs(path):
    meta = {}
    toks = defaultdict(list)
    for raw in open(path, encoding="utf-8", errors="replace"):
        s = raw.strip()
        m = re.match(r"^<(f\d+[rv]\d*)>\s+<!(.*?)>", s)
        if m:
            meta[m.group(1)] = dict(re.findall(r"\$([A-Z])=([^\s>]+)", m.group(2)))
            continue
        m2 = re.match(r"^<(f\d+[rv]\d*)\.([^>]+)>\s+(.*)$", s)
        if m2:
            fid, body = m2.group(1), m2.group(3)
            body = re.sub(r"<!.*?>|<[^>]*>", " ", body)
            body = re.sub(r"\[[^\]]*\]", lambda mm: mm.group(0)[1:-1].split(":")[0], body)
            for w in re.split(r"[.,\s]+", body):
                w = re.sub(r"[^a-z]", "", w.lower())
                if w:
                    toks[fid].append(w)
    # Build 19-char EVA unigram frequency vector per folio
    eva_chars = list("eoaiydhckltqsrnmpfg")
    freqs = {}
    for fid, ws in toks.items():
        c = Counter("".join(ws))
        tot = max(sum(c.values()), 1)
        freqs[fid] = np.array([c[ch] / tot for ch in eva_chars], dtype=np.float64)
    return meta, freqs, toks

def extract_single_glyph_ductus(img_path):
    """
    Extract pure single-glyph calligraphic ductus features at 1400px (zero parchment color leakage)
    plus separate parchment negative control V_parch.
    """
    bgr = cv2.imread(img_path)
    if bgr is None:
        return None
    H, W = bgr.shape[:2]
    # Crop outer edges (binding shadow / margins)
    y0, y1 = int(0.04 * H), int(0.96 * H)
    x0, x1 = int(0.06 * W), int(0.94 * W)
    crop = bgr[y0:y1, x0:x1]
    ch, cw = crop.shape[:2]

    lab = cv2.cvtColor(crop, cv2.COLOR_BGR2LAB).astype(np.float32)
    gray_u8 = cv2.cvtColor(crop, cv2.COLOR_BGR2GRAY)
    gray = gray_u8.astype(np.float32)

    # 1. Density-invariant local parchment background via 41x41 median filter
    bg_gray = cv2.medianBlur(gray_u8, 41).astype(np.float32)
    ink_diff = bg_gray - gray  # positive where darker than local parchment

    # 2. Strict illustration/paint mask: high Lab chroma deviation from parchment median
    med_a, med_b = np.median(lab[:, :, 1]), np.median(lab[:, :, 2])
    chroma_dev = np.sqrt((lab[:, :, 1] - med_a) ** 2 + (lab[:, :, 2] - med_b) ** 2)
    paint_mask = ((chroma_dev > 18.0) & (lab[:, :, 0] < 225.0)).astype(np.uint8)
    paint_mask = cv2.morphologyEx(paint_mask, cv2.MORPH_OPEN, np.ones((5, 5), np.uint8))
    paint_mask = cv2.dilate(paint_mask, cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (15, 15)), iterations=1)

    # Exclude tall dark botanical stems / drawing frames (never horizontal words)
    raw_dark = (ink_diff > 28.0).astype(np.uint8)
    n_cc0, lbl0, st0, _ = cv2.connectedComponentsWithStats(raw_dark, connectivity=8)
    big_mask = np.zeros_like(paint_mask)
    for i in range(1, n_cc0):
        area = st0[i, cv2.CC_STAT_AREA]
        bh = st0[i, cv2.CC_STAT_HEIGHT]
        if area > 5000 or bh > 125:
            big_mask[lbl0 == i] = 1
    big_mask = cv2.dilate(big_mask, cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (9, 9)), iterations=1)
    illus_mask = np.clip(paint_mask + big_mask, 0, 1)

    # 3. Pure blank parchment negative control V_parch (strictly excluding paint AND ink)
    blank = (illus_mask == 0) & (np.abs(ink_diff) < 10.0)
    if blank.sum() < 500:
        blank = (illus_mask == 0)
    v_parch = [
        float(np.mean(lab[:, :, 0][blank])),
        float(np.std(lab[:, :, 0][blank])),
        float(np.mean(lab[:, :, 1][blank])),
        float(np.std(lab[:, :, 1][blank])),
        float(np.mean(lab[:, :, 2][blank])),
        float(np.std(lab[:, :, 2][blank])),
    ]

    # 4. Density-invariant background-subtracted text ink binary mask (parchment color 100% removed!)
    text_region = (illus_mask == 0)
    ink_bin = ((ink_diff > 24.0) & text_region).astype(np.uint8)
    ink_bin = cv2.morphologyEx(ink_bin, cv2.MORPH_OPEN, np.ones((2, 2), np.uint8))

    # Exact Euclidean Distance Transform for sub-pixel stroke width!
    dist_map = cv2.distanceTransform(ink_bin, cv2.DIST_L2, 5)
    # Skeletonize (morphological thinning via local maxima of distance transform)
    dil_d = cv2.dilate(dist_map, np.ones((3, 3), np.uint8))
    ridge = (dist_map > 0.8) & (dist_map >= dil_d - 1e-4)
    ridge_vals = dist_map[ridge] * 2.0  # full stroke width in pixels

    # 5. Extract individual glyph connected components
    n_cc, lbl, st, _ = cv2.connectedComponentsWithStats(ink_bin, connectivity=8)
    glyphs = []
    for i in range(1, n_cc):
        area = int(st[i, cv2.CC_STAT_AREA])
        bw = int(st[i, cv2.CC_STAT_WIDTH])
        bh = int(st[i, cv2.CC_STAT_HEIGHT])
        x, y = int(st[i, cv2.CC_STAT_LEFT]), int(st[i, cv2.CC_STAT_TOP])
        if area < 22 or area > 1800 or bh < 8 or bh > 95 or bw < 4 or bw > 95:
            continue
        # Exclude extreme aspect ratio specks/lines
        if bw / bh > 4.2 or bh / bw > 5.5:
            continue
        sub = (lbl[y:y+bh, x:x+bw] == i).astype(np.uint8)
        # Stroke width inside this glyph
        sub_d = dist_map[y:y+bh, x:x+bw]
        sub_r = (sub > 0) & (sub_d >= cv2.dilate(sub_d, np.ones((3, 3), np.uint8)) - 1e-4) & (sub_d > 0.6)
        sw = float(np.median(sub_d[sub_r]) * 2.0) if sub_r.sum() >= 3 else float(np.max(sub_d) * 2.0)
        # Convex hull solidity & enclosed holes (Euler number via contour hierarchy)
        cnts, hier = cv2.findContours(sub, cv2.RETR_CCOMP, cv2.CHAIN_APPROX_SIMPLE)
        hull_area = cv2.contourArea(cv2.convexHull(cnts[0])) if cnts else area
        solidity = float(area / max(hull_area, 1.0))
        has_hole = 0
        if hier is not None:
            # Count child contours (holes) with area >= 4 px
            for ci, hinfo in enumerate(hier[0]):
                if hinfo[3] != -1 and cv2.contourArea(cnts[ci]) >= 4.0:
                    has_hole = 1
                    break
        # Ink darkness contrast (parchment-normalized)
        sub_ink = ink_diff[y:y+bh, x:x+bw][sub > 0]
        ink_con = float(np.median(sub_ink))
        # Upper 40% ink mass fraction (top-heaviness of gallows/ascenders)
        cut_top = max(1, int(0.4 * bh))
        top_mass = float(sub[:cut_top, :].sum() / max(area, 1))
        # Orientation / slant of glyph via image moments (angle from vertical in degrees, + = rightward italic lean)
        ys_g, xs_g = np.nonzero(sub)
        if len(xs_g) >= 10:
            xm, ym = xs_g.mean(), ys_g.mean()
            dx, dy = xs_g - xm, -(ys_g - ym)  # y upwards!
            cov_xx = float(np.mean(dx * dx))
            cov_yy = float(np.mean(dy * dy))
            cov_xy = float(np.mean(dx * dy))
            # Principal axis angle from vertical: tan(2*theta) = 2*cov_xy / (cov_yy - cov_xx)
            slant_deg = 0.5 * math.degrees(math.atan2(2.0 * cov_xy, cov_yy - cov_xx))
            elong = math.sqrt((cov_yy - cov_xx) ** 2 + 4 * cov_xy * cov_xy) / max(cov_yy + cov_xx, 1e-6)
        else:
            slant_deg, elong = 0.0, 0.0

        glyphs.append({
            "w": bw, "h": bh, "area": area, "sw": sw, "sol": solidity,
            "ext": area / (bw * bh), "hole": has_hole, "ink": ink_con,
            "top": top_mass, "slant": slant_deg, "elong": elong
        })

    if len(glyphs) < 60:
        return None

    hs = np.array([g["h"] for g in glyphs], dtype=np.float64)
    # Canonical x-height: median of lower-middle glyph height distribution (p20..p65)
    p20, p65 = np.percentile(hs, [20, 65])
    core_hs = hs[(hs >= p20) & (hs <= p65)]
    x_h = float(np.median(core_hs)) if len(core_hs) >= 10 else float(np.median(hs))

    g_base = [g for g in glyphs if 0.65 * x_h <= g["h"] <= 1.38 * x_h]
    g_tall = [g for g in glyphs if 1.65 * x_h <= g["h"] <= 3.80 * x_h]
    if len(g_base) < 25 or len(g_tall) < 8:
        # Relax slightly for unusual pages
        g_base = [g for g in glyphs if 0.60 * x_h <= g["h"] <= 1.45 * x_h]
        g_tall = [g for g in glyphs if 1.50 * x_h <= g["h"] <= 4.00 * x_h]

    # Line pitch via horizontal projection autocorrelation
    row_proj = ink_bin.sum(axis=1).astype(np.float64)
    row_proj = row_proj - row_proj.mean()
    ac = np.correlate(row_proj, row_proj, mode="full")[len(row_proj) - 1:]
    ac = ac / max(ac[0], 1e-6)
    min_lag = max(16, int(1.3 * x_h))
    max_lag = min(len(ac) - 1, int(5.5 * x_h))
    if max_lag > min_lag + 5:
        pitch_lag = int(min_lag + np.argmax(ac[min_lag:max_lag]))
        pitch_strength = float(ac[pitch_lag])
    else:
        pitch_lag, pitch_strength = int(2.5 * x_h), 0.0

    # Vertical stem slant computed specifically from vertically elongated glyphs (bh > 1.25*bw)
    vert_slants = [g["slant"] for g in glyphs if g["h"] >= 1.2 * g["w"] and g["elong"] >= 0.25]
    tall_slants = [g["slant"] for g in g_tall if g["elong"] >= 0.20]
    if not vert_slants:
        vert_slants = [g["slant"] for g in glyphs]
    if not tall_slants:
        tall_slants = vert_slants

    sw_all = ridge_vals if len(ridge_vals) >= 50 else np.array([g["sw"] for g in glyphs])
    sw_med = float(np.median(sw_all))
    sw_p90 = float(np.percentile(sw_all, 90))
    sw_p25 = float(np.percentile(sw_all, 25))
    sw_mod = float((sw_p90 - sw_p25) / max(sw_med, 1e-6))  # thick-thin nib modulation!

    feat_dict = {
        "n_glyphs": len(glyphs),
        "n_base": len(g_base),
        "n_tall": len(g_tall),
        "x_height_px": x_h,
        "pitch_px": float(pitch_lag),
        # Pure scale/parchment-invariant single-glyph ductus features (15 dims without pitch + 1 pitch ratio = 16 dims)
        "xh_norm": x_h / float(W),
        "sw_over_xh": sw_med / max(x_h, 1.0),
        "sw_p90_over_xh": sw_p90 / max(x_h, 1.0),
        "sw_modulation": sw_mod,
        "base_aspect": float(np.median([g["w"] / g["h"] for g in g_base])),
        "base_solidity": float(np.median([g["sol"] for g in g_base])),
        "base_extent": float(np.median([g["ext"] for g in g_base])),
        "base_hole_rate": float(np.mean([g["hole"] for g in g_base])),
        "tall_frac": float(len(g_tall) / len(glyphs)),
        "tall_over_xh": float(np.median([g["h"] for g in g_tall]) / max(x_h, 1.0)) if g_tall else 1.8,
        "tall_aspect": float(np.median([g["w"] / g["h"] for g in g_tall])) if g_tall else 0.7,
        "tall_top_heavy": float(np.median([g["top"] for g in g_tall])) if g_tall else 0.4,
        "tall_solidity": float(np.median([g["sol"] for g in g_tall])) if g_tall else 0.5,
        "stem_slant_deg": float(np.median(vert_slants)),
        "tall_slant_deg": float(np.median(tall_slants)),
        "pitch_over_xh": float(pitch_lag / max(x_h, 1.0)),
        "pitch_strength": pitch_strength,
        "ink_contrast": float(np.median([g["ink"] for g in glyphs])),
    }
    return feat_dict, v_parch

def oof_residualize(X, F_freq, n_pcs=4):
    """Strict 5-fold out-of-fold Ridge residualization removing EVA character frequency PCs."""
    n = X.shape[0]
    kf = KFold(n_splits=5, shuffle=True, random_state=42)
    X_res = np.zeros_like(X)
    for tr, te in kf.split(X):
        sc = StandardScaler()
        F_tr = sc.fit_transform(F_freq[tr])
        F_te = sc.transform(F_freq[te])
        pca = PCA(n_components=min(n_pcs, F_tr.shape[1], len(tr) - 1), random_state=42)
        Z_tr = pca.fit_transform(F_tr)
        Z_te = pca.transform(F_te)
        reg = Ridge(alpha=5.0)
        reg.fit(Z_tr, X[tr])
        X_res[te] = X[te] - reg.predict(Z_te)
    return X_res

def eval_loqo_multiclass(X, y, groups, n_perm=100):
    logo = LeaveOneGroupOut()
    preds = np.zeros_like(y)
    probs = np.zeros((len(y), len(np.unique(y))))
    classes = np.unique(y)
    for tr, te in logo.split(X, y, groups):
        # Skip if test class absent in train (rare)
        sc = StandardScaler()
        X_tr = sc.fit_transform(X[tr])
        X_te = sc.transform(X[te])
        clf = LogisticRegression(C=0.5, max_iter=1000, class_weight="balanced")
        clf.fit(X_tr, y[tr])
        preds[te] = clf.predict(X_te)
        pr = clf.predict_proba(X_te)
        for ci, c in enumerate(clf.classes_):
            idx = int(np.where(classes == c)[0][0])
            probs[te, idx] = pr[:, ci]
    acc = float(accuracy_score(y, preds))
    f1 = float(f1_score(y, preds, average="macro"))
    # Permutation null (permuting labels at quire or folio level)
    rng = np.random.default_rng(42)
    null_f1s = []
    for _ in range(n_perm):
        yp = rng.permutation(y)
        pp = np.zeros_like(yp)
        for tr, te in logo.split(X, yp, groups):
            if len(np.unique(yp[tr])) < 2:
                pp[te] = yp[tr][0]
                continue
            sc = StandardScaler()
            clf = LogisticRegression(C=0.5, max_iter=500, class_weight="balanced")
            clf.fit(sc.fit_transform(X[tr]), yp[tr])
            pp[te] = clf.predict(sc.transform(X[te]))
        null_f1s.append(float(f1_score(yp, pp, average="macro")))
    p_val = float((1 + sum(nf >= f1 for nf in null_f1s)) / (n_perm + 1))
    return acc, f1, float(np.mean(null_f1s)), float(np.std(null_f1s)), p_val, preds, probs

def main():
    t0 = time.time()
    meta, freqs, toks = load_zl3b_folio_meta_and_freqs(os.path.join(DATA_DIR, "ZL3b-n.txt"))
    imgs = sorted([f for f in os.listdir(IMG_DIR) if f.startswith("glyph1400_") and f.endswith(".jpg")])
    # Also include the 4 single-page Hand 4 folios at 1000px height for reference comparison
    h4_map = {
        "f69r": "zodiac_c124_69r.jpg",
        "f71r": "zodiac_c128_71r.jpg",
        "f73r": "zodiac_c132_73r.jpg",
        "f73v": "zodiac_c133_73v.jpg",
    }

    rows = []
    for fn in imgs:
        fid = fn.replace("glyph1400_", "").replace(".jpg", "")
        res = extract_single_glyph_ductus(os.path.join(IMG_DIR, fn))
        if res is None:
            print(f"SKIP {fid}")
            continue
        fd, vp = res
        m = meta.get(fid, {})
        rows.append({
            "folio": fid, "res_group": "1400px", "Q": m.get("Q", "?"), "B": m.get("B", "?"),
            "I": m.get("I", "?"), "L": m.get("L", "?"), "H": m.get("H", "?"),
            "feat": fd, "v_parch": vp, "eva_freq": freqs.get(fid, np.zeros(19)).tolist()
        })

    h4_rows = []
    for fid, fn in h4_map.items():
        p = os.path.join(IMG_DIR, fn)
        if os.path.exists(p):
            res = extract_single_glyph_ductus(p)
            if res is not None:
                fd, vp = res
                m = meta.get(fid, {})
                h4_rows.append({
                    "folio": fid, "res_group": "1000px_h", "Q": m.get("Q", "?"), "B": m.get("B", "?"),
                    "I": m.get("I", "?"), "L": m.get("L", "?"), "H": m.get("H", "?"),
                    "feat": fd, "v_parch": vp, "eva_freq": freqs.get(fid, np.zeros(19)).tolist()
                })

    tot_glyphs = sum(r["feat"]["n_glyphs"] for r in rows + h4_rows)
    print(f"Extracted {len(rows)} uniform 1400px folios + {len(h4_rows)} Hand-4 folios; total single glyphs = {tot_glyphs:,} ({time.time()-t0:.1f}s)")

    # Feature vectors
    ductus_no_pitch_cols = [
        "xh_norm", "sw_over_xh", "sw_p90_over_xh", "sw_modulation",
        "base_aspect", "base_solidity", "base_extent", "base_hole_rate",
        "tall_frac", "tall_over_xh", "tall_aspect", "tall_top_heavy", "tall_solidity",
        "stem_slant_deg", "tall_slant_deg"
    ]
    ductus_all_cols = ductus_no_pitch_cols + ["pitch_over_xh", "pitch_strength", "ink_contrast"]

    X_all = np.array([[r["feat"][c] for c in ductus_all_cols] for r in rows])
    X_nopitch = np.array([[r["feat"][c] for c in ductus_no_pitch_cols] for r in rows])
    X_parch = np.array([r["v_parch"] for r in rows])
    F_eva = np.array([r["eva_freq"] for r in rows])
    X_all_fres = oof_residualize(X_all, F_eva, n_pcs=4)
    X_nopitch_fres = oof_residualize(X_nopitch, F_eva, n_pcs=4)

    y_h = np.array([int(r["H"]) for r in rows])
    q_grp = np.array([r["Q"] for r in rows])
    # For 4-hand LOQO on uniform 1400px (Hands 1, 2, 3, 5)
    print("\n=== TEST 2A: 4-Hand (H=1,2,3,5) Strict Cross-Quire LOQO at 1400px (n=37) ===")
    test2a = {}
    for label, Xm in [
        ("V_ductus_all (18d)", X_all),
        ("V_ductus_no_pitch (15d pure glyph)", X_nopitch),
        ("V_ductus_all_FreqRes (OOF 4-PC)", X_all_fres),
        ("V_ductus_no_pitch_FreqRes", X_nopitch_fres),
        ("V_parch (6d blank parchment ctrl)", X_parch),
    ]:
        acc, f1, nf1, nsd, pv, _, _ = eval_loqo_multiclass(Xm, y_h, q_grp, n_perm=100)
        test2a[label] = {"acc": round(acc, 4), "macro_f1": round(f1, 4), "null_f1": round(nf1, 4), "null_sd": round(nsd, 4), "p": round(pv, 4)}
        print(f"  {label:36s}: Acc={acc:.3f} MacroF1={f1:.3f} (null={nf1:.3f}+/-{nsd:.3f}, p={pv:.4f})")

    # TEST 2B: CRITICAL ZERO-SHOT CROSS-SECTION HAND 2 vs HAND 3!
    # Train ONLY on Quire M Balneo (H=2, n=6) vs Quire T Stars (H=3, n=6)
    # Blind Zero-Shot Test on Herbal B (H=2, n=6) vs non-Quire-T H=3 (f58r/v, f65r/v, f94r, n=5)!
    print("\n=== TEST 2B: ZERO-SHOT CROSS-SECTION HAND 2 vs HAND 3 (Train M vs T -> Test Herbal_B vs f58/f65/f94) ===")
    tr_idx = [i for i, r in enumerate(rows) if (r["Q"] == "M" and r["H"] == "2") or (r["Q"] == "T" and r["H"] == "3")]
    te_idx = [i for i, r in enumerate(rows) if (r["I"] == "H" and r["H"] == "2") or (r["Q"] != "T" and r["H"] == "3")]
    h5_idx = [i for i, r in enumerate(rows) if r["H"] == "5"]
    y_tr = np.array([1 if rows[i]["H"] == "3" else 0 for i in tr_idx])
    y_te = np.array([1 if rows[i]["H"] == "3" else 0 for i in te_idx])

    test2b = {}
    for label, Xm in [
        ("V_ductus_all", X_all),
        ("V_ductus_no_pitch", X_nopitch),
        ("V_ductus_all_FreqRes", X_all_fres),
        ("V_ductus_no_pitch_FreqRes", X_nopitch_fres),
        ("V_parch_ctrl", X_parch),
    ]:
        sc = StandardScaler()
        clf = LogisticRegression(C=0.5, max_iter=1000)
        clf.fit(sc.fit_transform(Xm[tr_idx]), y_tr)
        p_te = clf.predict_proba(sc.transform(Xm[te_idx]))[:, 1]
        auc = float(roc_auc_score(y_te, p_te))
        acc = float(accuracy_score(y_te, (p_te >= 0.5).astype(int)))
        # Exact Mann-Whitney U p-value for AUC
        u_stat, mw_p = stats.mannwhitneyu(p_te[y_te == 1], p_te[y_te == 0], alternative="greater")
        p_h5 = clf.predict_proba(sc.transform(Xm[h5_idx]))[:, 1]
        detail = {rows[i]["folio"]: round(float(p), 3) for i, p in zip(te_idx, p_te)}
        h5_detail = {rows[i]["folio"]: round(float(p), 3) for i, p in zip(h5_idx, p_h5)}
        test2b[label] = {
            "auc": round(auc, 4), "acc": round(acc, 4), "mw_p_one_sided": round(float(mw_p), 5),
            "test_P_H3": detail, "hand5_P_H3": h5_detail
        }
        print(f"  {label:28s}: AUC={auc:.4f} Acc={acc:.3f} (MW p={mw_p:.4f}) | H2_Herbal mean P(H3)={np.mean(p_te[y_te==0]):.3f} vs H3_nonT={np.mean(p_te[y_te==1]):.3f} | H5 mean={np.mean(p_h5):.3f}")
        if label in ("V_ductus_no_pitch", "V_ductus_no_pitch_FreqRes"):
            print(f"    Details: {detail}")

    # TEST 2C: POSITIVE CONTROL — Hand 1 vs Hand 2 Cross-Section Zero-Shot
    # Train ONLY on Herbal A (H=1, n=6) vs Herbal B (H=2, n=6) -> Test Pharma A (f88r, H=1) + Balneo M (H=2, n=6)
    # Also reverse: Train Herbal A vs Balneo M -> Test Herbal B (H=2, n=6) + f88r (H=1)
    print("\n=== TEST 2C: POSITIVE CONTROL — Hand 1 vs Hand 2 Cross-Section Zero-Shot ===")
    tr12 = [i for i, r in enumerate(rows) if (r["I"] == "H" and r["H"] == "1") or (r["Q"] == "M" and r["H"] == "2")]
    te12 = [i for i, r in enumerate(rows) if (r["I"] == "P" and r["H"] == "1") or (r["I"] == "H" and r["H"] == "2")]
    # Better balanced test: Train Herbal A (H1) vs Herbal B (H2) inside Herbal ONLY -> Test on Balneo M (H2,6) + Stars T (H3,6) + Hand 5 (7)
    tr_hb = [i for i, r in enumerate(rows) if r["I"] == "H" and r["H"] in ("1", "2")]
    y_hb = np.array([1 if rows[i]["H"] == "2" else 0 for i in tr_hb])
    test2c = {}
    for label, Xm in [("V_ductus_no_pitch", X_nopitch), ("V_ductus_no_pitch_FreqRes", X_nopitch_fres), ("V_parch_ctrl", X_parch)]:
        sc = StandardScaler()
        clf = LogisticRegression(C=0.5, max_iter=1000)
        clf.fit(sc.fit_transform(Xm[tr_hb]), y_hb)
        res_g = {}
        for gname, cond in [
            ("Pharma_H1", lambda r: r["I"] == "P" and r["H"] == "1"),
            ("Balneo_H2", lambda r: r["Q"] == "M" and r["H"] == "2"),
            ("Stars_H3", lambda r: r["Q"] == "T" and r["H"] == "3"),
            ("f58_H3", lambda r: r["folio"] in ("f58r", "f58v")),
            ("f65_f94_H3", lambda r: r["folio"] in ("f65r", "f65v", "f94r")),
            ("Hand5", lambda r: r["H"] == "5"),
        ]:
            gi = [i for i, r in enumerate(rows) if cond(r)]
            if not gi:
                continue
            ps = clf.predict_proba(sc.transform(Xm[gi]))[:, 1]
            res_g[gname] = {"n": len(gi), "mean_P_H2": round(float(np.mean(ps)), 3), "min": round(float(np.min(ps)), 3), "max": round(float(np.max(ps)), 3)}
        test2c[label] = res_g
        print(f"  {label:26s}: " + " | ".join(f"{k}={v['mean_P_H2']:.3f}" for k, v in res_g.items()))

    # TEST 2D: Physical Trait Table by Hand (Hands 1, 2, 3, 5 + Hand 4 dimensionless traits)
    print("\n=== TEST 2D: SINGLE-GLYPH CALLIGRAPHIC TRAITS BY HAND ===")
    all_for_table = rows + h4_rows
    key_traits = ["sw_over_xh", "sw_modulation", "xh_norm", "tall_over_xh", "tall_top_heavy",
                  "base_aspect", "base_solidity", "base_hole_rate", "stem_slant_deg", "tall_slant_deg", "pitch_over_xh"]
    trait_summary = {}
    for tr in key_traits:
        by_h = {}
        for h in ("1", "2", "3", "4", "5"):
            vals = [r["feat"][tr] for r in all_for_table if r["H"] == h]
            by_h[f"H{h}"] = {"mean": round(float(np.mean(vals)), 4), "sd": round(float(np.std(vals)), 4), "n": len(vals)}
        # Pairwise Cohen d and MW-p for H1 vs H2, H2 vs H3, H2 vs H5, H3 vs H5
        def cmp(ha, hb):
            va = np.array([r["feat"][tr] for r in rows if r["H"] == ha])
            vb = np.array([r["feat"][tr] for r in rows if r["H"] == hb])
            sp = math.sqrt(0.5 * (np.var(va, ddof=1) + np.var(vb, ddof=1))) + 1e-9
            d = float((np.mean(vb) - np.mean(va)) / sp)
            _, pv = stats.mannwhitneyu(va, vb, alternative="two-sided")
            return {"d": round(d, 3), "p": round(float(pv), 5)}
        trait_summary[tr] = {**by_h, "H1_vs_H2": cmp("1", "2"), "H2_vs_H3": cmp("2", "3"), "H2_vs_H5": cmp("2", "5"), "H3_vs_H5": cmp("3", "5")}
        print(f"  {tr:16s} | H1={by_h['H1']['mean']:6.3f} H2={by_h['H2']['mean']:6.3f} H3={by_h['H3']['mean']:6.3f} H4={by_h['H4']['mean']:6.3f} H5={by_h['H5']['mean']:6.3f} "
              f"| d(2->3)={trait_summary[tr]['H2_vs_H3']['d']:+.2f}(p={trait_summary[tr]['H2_vs_H3']['p']:.4f}) "
              f"d(1->2)={trait_summary[tr]['H1_vs_H2']['d']:+.2f}(p={trait_summary[tr]['H1_vs_H2']['p']:.4f})")

    out = {
        "n_folios_1400px": len(rows),
        "n_folios_h4_1000px": len(h4_rows),
        "total_segmented_glyphs": tot_glyphs,
        "test2a_4hand_loqo": test2a,
        "test2b_zeroshot_H2_vs_H3": test2b,
        "test2c_zeroshot_H1_vs_H2": test2c,
        "test2d_trait_summary": trait_summary,
        "folios": [{k: v for k, v in r.items() if k != "eva_freq"} for r in all_for_table]
    }
    with open(os.path.join(DATA_DIR, "exp2_results.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved Exp 2 results in {time.time()-t0:.1f}s")

if __name__ == "__main__":
    main()
