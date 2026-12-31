#!/usr/bin/env python3
"""
Experiment 3 (voynich-b Round 2):
1000px Zodiac & Astronomical Circular Wheel Multimodal Geometry &
360-Degree Ring-Text / Nymph-Label Sequential & Wrap-Around Audit (f67r-f73v, Hand 4).
"""
import os, re, json, math, time
from collections import Counter, defaultdict
import numpy as np
import cv2
from scipy import stats

DATA_DIR = ".local-data"
IMG_DIR = os.path.join(DATA_DIR, "iiif_b2")
SEED = 20261231

ZODIAC_ORDER = [
    ("f70v2", "Pisces",      "J", 1, "zodiac_c126_70v_part.jpg",    (0.00, 1.00)),
    ("f70v1", "Aries_dark",  "J", 2, "zodiac_c127_70v_part.jpg",    (0.00, 1.00)),
    ("f71r",  "Aries_light", "K", 3, "zodiac_c128_71r.jpg",         (0.00, 1.00)),
    ("f71v",  "Taurus_dark", "K", 4, "zodiac_c129_71v_and_72r.jpg", (0.00, 0.25)),
    ("f72r1", "Taurus_light","K", 5, "zodiac_c129_71v_and_72r.jpg", (0.25, 0.50)),
    ("f72r2", "Gemini",      "K", 6, "zodiac_c129_71v_and_72r.jpg", (0.50, 0.75)),
    ("f72r3", "Cancer",      "K", 7, "zodiac_c129_71v_and_72r.jpg", (0.75, 1.00)),
    ("f72v3", "Leo",         "K", 8, "zodiac_c130_72v_part.jpg",    (0.00, 0.50)),
    ("f72v2", "Virgo",       "K", 9, "zodiac_c130_72v_part.jpg",    (0.50, 1.00)),
    ("f72v1", "Libra",       "K",10, "zodiac_c131_72v_part.jpg",    (0.00, 1.00)),
    ("f73r",  "Scorpio",     "L",11, "zodiac_c132_73r.jpg",         (0.00, 1.00)),
    ("f73v",  "Sagittarius", "L",12, "zodiac_c133_73v.jpg",         (0.00, 1.00)),
]

def levenshtein(a, b):
    if a == b:
        return 0
    la, lb = len(a), len(b)
    if la == 0: return lb
    if lb == 0: return la
    prev = list(range(lb + 1))
    for i, ca in enumerate(a, 1):
        cur = [i] + [0] * lb
        for j, cb in enumerate(b, 1):
            cur[j] = min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (0 if ca == cb else 1))
        prev = cur
    return prev[lb]

def char2_vec(tokens):
    c = Counter()
    for w in tokens:
        s = "#" + w + "$"
        for i in range(len(s) - 1):
            c[s[i : i + 2]] += 1
    norm = math.sqrt(sum(v * v for v in c.values()))
    return {k: v / norm for k, v in c.items()} if norm > 0 else {}

def cos_d(a, b):
    if len(a) > len(b):
        a, b = b, a
    return sum(v * b.get(k, 0.0) for k, v in a.items())

def clean_body_tokens(body):
    body = re.sub(r"<!.*?>", "", body)
    body = re.sub(r"<[^>]*>", " ", body)
    body = re.sub(r"\[[^\]]*\]", lambda mm: mm.group(0)[1:-1].split(":")[0], body)
    body = re.sub(r"\{[^}]*\}", "", body)
    toks = []
    for w in re.split(r"[.,\s]+", body):
        w = re.sub(r"[^a-z]", "", w.lower())
        if w:
            toks.append(w)
    return toks

def parse_zodiac_and_currier_lm(path):
    """Parse all folios from ZL3b/IT2a; extract Zodiac rings (@Cc) & nymph-label rings (@Lz/&Lz) with clock angles,
    and fit an out-of-sample Currier B-vs-A char_3gram LLR scorer on strictly non-Hand-4 folios."""
    meta = {}
    folio_all_toks = defaultdict(list)
    folio_ring_cc = defaultdict(list)     # list of (angle_deg_or_None, tokens)
    folio_nymph_rings = defaultdict(list) # list of rings; each ring is list of (angle_deg_or_None, tokens)

    for raw in open(path, encoding="utf-8", errors="replace"):
        s = raw.strip()
        if not s or s.startswith("#"):
            continue
        m = re.match(r"^<(f\d+[rv]\d*)>\s+<!(.*?)>", s)
        if m:
            meta[m.group(1)] = dict(re.findall(r"\$([A-Z])=([^\s>]+)", m.group(2)))
            continue
        m2 = re.match(r"^<(f\d+[rv]\d*)\.([^>]+)>\s+(.*)$", s)
        if not m2:
            continue
        fid, loc, body = m2.group(1), m2.group(2), m2.group(3)
        # Extract clock angle <!HH:MM> if present
        ma = re.search(r"<!(\d{2}):(\d{2})>", body)
        ang = None
        if ma:
            hh, mm = int(ma.group(1)), int(ma.group(2))
            ang = ((hh % 12) * 30.0 + mm * 0.5) % 360.0
        toks = clean_body_tokens(body)
        if not toks:
            continue
        folio_all_toks[fid].extend(toks)
        if "@Cc" in loc or "+Cc" in loc:
            folio_ring_cc[fid].append((ang, toks))
        elif "@Lz" in loc:
            folio_nymph_rings[fid].append([(ang, toks)])
        elif "&Lz" in loc:
            if not folio_nymph_rings[fid]:
                folio_nymph_rings[fid].append([])
            folio_nymph_rings[fid][-1].append((ang, toks))

    # Fit strict out-of-sample Currier A vs Currier B char_3gram WB LM on non-Hand-4 folios!
    toks_A, toks_B = [], []
    for fid, m in meta.items():
        if m.get("H") == "4":
            continue
        if m.get("L") == "A":
            toks_A.extend(folio_all_toks[fid])
        elif m.get("L") == "B":
            toks_B.extend(folio_all_toks[fid])

    def build_c3(words):
        c3, c2, c1 = defaultdict(Counter), defaultdict(Counter), Counter()
        t3, t2 = defaultdict(int), defaultdict(int)
        for w in words:
            ss = "##" + w + "$"
            for i in range(len(w) + 1):
                ch = ss[i + 2]
                c1[ch] += 1
                c2[ss[i + 1]][ch] += 1
                t2[ss[i + 1]] += 1
                c3[ss[i : i + 2]][ch] += 1
                t3[ss[i : i + 2]] += 1
        V = len(c1) + 1
        tot1 = sum(c1.values())
        return c3, t3, c2, t2, c1, tot1, V

    lmA = build_c3(toks_A)
    lmB = build_c3(toks_B)

    def score_word(w, lm):
        c3, t3, c2, t2, c1, tot1, V = lm
        ss = "##" + w + "$"
        lp = 0.0
        for i in range(len(w) + 1):
            ch = ss[i + 2]
            p = (c1.get(ch, 0) + 0.5) / (tot1 + 0.5 * V)
            k2 = ss[i + 1]
            if t2[k2] > 0:
                ty2 = len(c2[k2])
                p = (c2[k2].get(ch, 0) + ty2 * p) / (t2[k2] + ty2)
            k3 = ss[i : i + 2]
            if t3[k3] > 0:
                ty3 = len(c3[k3])
                p = (c3[k3].get(ch, 0) + ty3 * p) / (t3[k3] + ty3)
            lp += math.log2(max(p, 1e-300))
        return lp

    def folio_llr_ba(words):
        if not words:
            return 0.0
        # Mean log2 P_B(w) - log2 P_A(w) per token (positive = more Currier B)
        return float(np.mean([score_word(w, lmB) - score_word(w, lmA) for w in words]))

    return meta, folio_all_toks, folio_ring_cc, folio_nymph_rings, folio_llr_ba

def rayleigh_test(angles_deg):
    """Exact Rayleigh test for circular uniformity on angles in degrees."""
    rad = np.deg2rad(angles_deg)
    n = len(rad)
    C = float(np.sum(np.cos(rad)))
    S = float(np.sum(np.sin(rad)))
    R_bar = math.hypot(C, S) / max(n, 1)
    Z = n * R_bar * R_bar
    # Accurate Rayleigh p-value approximation (Berens / Zar)
    p = math.exp(-Z) * (1.0 + (2.0 * Z - Z * Z) / (4.0 * n) - (24.0 * Z - 132.0 * Z * Z + 76.0 * Z**3 - 9.0 * Z**4) / (288.0 * n * n))
    p = max(0.0, min(1.0, p))
    mean_ang = (math.degrees(math.atan2(S, C)) + 360.0) % 360.0
    # Convert mean angle to clock hour:min
    hr = int(mean_ang // 30)
    mn = int(round((mean_ang % 30) * 2))
    if mn == 60:
        hr = (hr + 1) % 12
        mn = 0
    return {"n": n, "R_bar": round(R_bar, 4), "Z": round(Z, 3), "p": float(f"{p:.3e}"),
            "mean_deg": round(mean_ang, 1), "mean_clock": f"{hr:02d}:{mn:02d}"}

def analyze_zodiac_text(path, tag="ZL3b"):
    meta, all_toks, ring_cc, nymph_rings, llr_fn = parse_zodiac_and_currier_lm(path)
    z_fids = [x[0] for x in ZODIAC_ORDER]

    # 3A: Clock-angle phase lock of @Cc ring starts and @Lz nymph-ring starts
    cc_starts = [ang for fid in z_fids for ang, _ in ring_cc[fid] if ang is not None]
    lz_starts = [ring[0][0] for fid in z_fids for ring in nymph_rings[fid] if ring and ring[0][0] is not None]
    ray_cc = rayleigh_test(cc_starts) if cc_starts else None
    ray_lz = rayleigh_test(lz_starts) if lz_starts else None

    # 3B: 360-degree Circular Lag-k Self-Similarity & Wrap-Around Seam Audit across all nymph rings (len >= 5)
    # Use the primary (first) word of each nymph label (most are 1-word labels; also record full-label Char2)
    rings_clean = []
    for fid in z_fids:
        for r_idx, ring in enumerate(nymph_rings[fid]):
            if len(ring) >= 5:
                w1s = [toks[0] for _, toks in ring]
                c2s = [char2_vec(toks) for _, toks in ring]
                rings_clean.append((fid, r_idx, w1s, c2s))

    def ring_pair_stats(rings_list):
        lag1_ed1, seam_ed1, mid_ed1, far_ed1 = [], [], [], []
        lag1_c2, seam_c2, mid_c2, far_c2 = [], [], [], []
        lag1_pref, seam_pref, far_pref = [], [], []
        for _, _, w1s, c2s in rings_list:
            N = len(w1s)
            for i in range(N):
                for j in range(i + 1, N):
                    lin_d = j - i
                    circ_d = min(lin_d, N - lin_d)
                    ed = levenshtein(w1s[i], w1s[j])
                    is_ed1 = 1.0 if ed <= 1 else 0.0
                    c2 = cos_d(c2s[i], c2s[j])
                    sh_p = 1.0 if (len(w1s[i]) >= 2 and len(w1s[j]) >= 2 and w1s[i][:2] == w1s[j][:2]) else 0.0
                    if lin_d == 1:
                        lag1_ed1.append(is_ed1); lag1_c2.append(c2); lag1_pref.append(sh_p)
                    elif i == 0 and j == N - 1:
                        seam_ed1.append(is_ed1); seam_c2.append(c2); seam_pref.append(sh_p)
                    elif circ_d in (2, 3):
                        mid_ed1.append(is_ed1); mid_c2.append(c2)
                    elif circ_d >= 4:
                        far_ed1.append(is_ed1); far_c2.append(c2); far_pref.append(sh_p)
        return {
            "n_lag1": len(lag1_ed1), "n_seam": len(seam_ed1), "n_far": len(far_ed1),
            "lag1_ed1": float(np.mean(lag1_ed1)), "seam_ed1": float(np.mean(seam_ed1)),
            "mid_ed1": float(np.mean(mid_ed1)), "far_ed1": float(np.mean(far_ed1)),
            "lag1_c2": float(np.mean(lag1_c2)), "seam_c2": float(np.mean(seam_c2)),
            "mid_c2": float(np.mean(mid_c2)), "far_c2": float(np.mean(far_c2)),
            "lag1_pref2": float(np.mean(lag1_pref)), "seam_pref2": float(np.mean(seam_pref)),
            "far_pref2": float(np.mean(far_pref)),
        }

    obs_circ = ring_pair_stats(rings_clean)
    # 2,000 within-ring label permutation tests
    rng = np.random.default_rng(SEED)
    null_lag1_c2, null_lag1_ed1, null_lag1_pref, null_diff_ls = [], [], [], []
    for _ in range(2000):
        perm_rings = []
        for fid, r_idx, w1s, c2s in rings_clean:
            p = rng.permutation(len(w1s))
            perm_rings.append((fid, r_idx, [w1s[k] for k in p], [c2s[k] for k in p]))
        st = ring_pair_stats(perm_rings)
        null_lag1_c2.append(st["lag1_c2"] - st["far_c2"])
        null_lag1_ed1.append(st["lag1_ed1"] - st["far_ed1"])
        null_lag1_pref.append(st["lag1_pref2"] - st["far_pref2"])
        null_diff_ls.append(st["lag1_c2"] - st["seam_c2"])

    obs_d_c2 = obs_circ["lag1_c2"] - obs_circ["far_c2"]
    obs_d_ed1 = obs_circ["lag1_ed1"] - obs_circ["far_ed1"]
    obs_d_pref = obs_circ["lag1_pref2"] - obs_circ["far_pref2"]
    obs_d_ls = obs_circ["lag1_c2"] - obs_circ["seam_c2"]

    def z_p(obs, arr):
        arr = np.array(arr)
        z = float((obs - arr.mean()) / (arr.std() + 1e-12))
        p = float((1 + np.sum(arr >= obs)) / (len(arr) + 1))
        return round(z, 3), round(p, 5)

    circ_test = {
        "n_rings": len(rings_clean),
        "n_labels_in_rings": sum(len(x[2]) for x in rings_clean),
        **{k: (round(v, 4) if isinstance(v, float) else v) for k, v in obs_circ.items()},
        "lag1_vs_far_c2_zp": z_p(obs_d_c2, null_lag1_c2),
        "lag1_vs_far_ed1_zp": z_p(obs_d_ed1, null_lag1_ed1),
        "lag1_vs_far_pref2_zp": z_p(obs_d_pref, null_lag1_pref),
        "lag1_vs_seam_c2_zp": z_p(obs_d_ls, null_diff_ls),
    }

    # 3C: Ring Prose (@Cc) <-> Nymph Labels (@Lz) Same-Folio Alignment (Exact Word vs Char2 Style)
    cc_by_f = {fid: [w for _, ws in ring_cc[fid] for w in ws] for fid in z_fids}
    lz_by_f = {fid: [w for ring in nymph_rings[fid] for _, ws in ring for w in ws] for fid in z_fids}
    cc_sets = {fid: set(cc_by_f[fid]) for fid in z_fids}
    cc_c2s = {fid: char2_vec(cc_by_f[fid]) for fid in z_fids}
    lz_c2s = {fid: char2_vec(lz_by_f[fid]) for fid in z_fids}

    def align_score(perm_fids):
        exact_hits, c2_sims = [], []
        for fi, fj in zip(z_fids, perm_fids):
            ws = lz_by_f[fi]
            exact_hits.append(sum(1 for w in ws if w in cc_sets[fj]) / max(len(ws), 1))
            c2_sims.append(cos_d(lz_c2s[fi], cc_c2s[fj]))
        return float(np.mean(exact_hits)), float(np.mean(c2_sims))

    obs_ex, obs_c2 = align_score(z_fids)
    null_ex, null_c2 = [], []
    for _ in range(2000):
        pf = [z_fids[k] for k in rng.permutation(len(z_fids))]
        ex, c2 = align_score(pf)
        null_ex.append(ex); null_c2.append(c2)
    ring_label_align = {
        "exact_hit_same": round(obs_ex, 4), "exact_hit_null": round(float(np.mean(null_ex)), 4),
        "exact_zp": z_p(obs_ex, null_ex),
        "char2_same": round(obs_c2, 4), "char2_null": round(float(np.mean(null_c2)), 4),
        "char2_zp": z_p(obs_c2, null_c2),
    }

    # 3D: Hand 4 Currier B-vs-A Dialect Drift across ALL 26 Hand 4 folios (f67r1..f73v)
    h4_fids = [fid for fid, m in meta.items() if m.get("H") == "4"]
    h4_drift = []
    for idx, fid in enumerate(h4_fids):
        ws = all_toks[fid]
        cc_w = [w for _, tok in ring_cc[fid] for w in tok]
        lz_w = [w for ring in nymph_rings[fid] for _, tok in ring for w in tok]
        h4_drift.append({
            "idx": idx + 1, "folio": fid, "Q": meta[fid].get("Q", "?"), "I": meta[fid].get("I", "?"),
            "n_toks": len(ws),
            "llr_all": round(llr_fn(ws), 4),
            "llr_cc": round(llr_fn(cc_w), 4) if cc_w else None,
            "llr_lz": round(llr_fn(lz_w), 4) if lz_w else None,
            "o_init_lz": round(sum(1 for w in lz_w if w.startswith("o")) / max(len(lz_w), 1), 4) if lz_w else None,
            "edy_rate": round(sum(1 for w in ws if w.endswith("edy")) / max(len(ws), 1), 4),
        })

    # Monotonic calendar drift on the 12 Zodiac folios (Pisces=1 .. Sagittarius=12)
    z_rows = [r for r in h4_drift if r["folio"] in z_fids]
    z_map = {r["folio"]: r for r in z_rows}
    cal_idx = np.arange(1, 13)
    cal_llr_all = np.array([z_map[f]["llr_all"] for f in z_fids])
    cal_llr_cc = np.array([z_map[f]["llr_cc"] for f in z_fids])
    cal_llr_lz = np.array([z_map[f]["llr_lz"] for f in z_fids])
    rho_all, p_all = stats.spearmanr(cal_idx, cal_llr_all)
    rho_cc, p_cc = stats.spearmanr(cal_idx, cal_llr_cc)
    rho_lz, p_lz = stats.spearmanr(cal_idx, cal_llr_lz)
    # Also all 26 Hand 4 folios from Q=I to Q=L
    rho_h4, p_h4 = stats.spearmanr([r["idx"] for r in h4_drift], [r["llr_all"] for r in h4_drift])

    return {
        "tag": tag,
        "rayleigh_cc_starts": ray_cc,
        "rayleigh_lz_starts": ray_lz,
        "circular_lag_audit": circ_test,
        "ring_vs_label_align": ring_label_align,
        "hand4_drift_all26": h4_drift,
        "zodiac_calendar_drift": {
            "all_rho": round(float(rho_all), 4), "all_p": round(float(p_all), 5),
            "cc_rho": round(float(rho_cc), 4), "cc_p": round(float(p_cc), 5),
            "lz_rho": round(float(rho_lz), 4), "lz_p": round(float(p_lz), 5),
            "h4_all26_rho": round(float(rho_h4), 4), "h4_all26_p": float(f"{p_h4:.3e}"),
        },
        "z_char2": {fid: char2_vec(all_toks[fid]) for fid in z_fids},
    }

# ============================================================
# 3E: 1000px Polar Visual Geometry of ALL 12 Zodiac Wheels
# ============================================================
def extract_zodiac_wheel_visual(img_path, x_frac):
    bgr = cv2.imread(img_path)
    H, W = bgr.shape[:2]
    x0, x1 = int(x_frac[0] * W), int(x_frac[1] * W)
    # Trim 3% vertical margins
    panel = bgr[int(0.03 * H):int(0.97 * H), x0:x1]
    ph, pw = panel.shape[:2]

    lab = cv2.cvtColor(panel, cv2.COLOR_BGR2LAB).astype(np.float32)
    hsv = cv2.cvtColor(panel, cv2.COLOR_BGR2HSV).astype(np.float32)
    gray = cv2.cvtColor(panel, cv2.COLOR_BGR2GRAY).astype(np.float32)
    bg = cv2.GaussianBlur(gray, (45, 45), 0)
    ink_diff = bg - gray

    # Estimate blank parchment Lab from the 4 corners (outside inscribed wheel!)
    yy, xx = np.mgrid[0:ph, 0:pw]
    cy0, cx0 = ph * 0.50, pw * 0.50
    R0 = min(ph, pw) * 0.45
    rr0 = np.hypot(xx - cx0, yy - cy0)
    corner_mask = (rr0 > R0 * 0.98) & (np.abs(ink_diff) < 12.0)
    if corner_mask.sum() < 500:
        corner_mask = (rr0 > R0 * 0.90)
    parch_L = float(np.median(lab[:, :, 0][corner_mask]))
    parch_a = float(np.median(lab[:, :, 1][corner_mask]))
    parch_b = float(np.median(lab[:, :, 2][corner_mask]))
    v_parch = [
        parch_L, float(np.std(lab[:, :, 0][corner_mask])),
        parch_a, float(np.std(lab[:, :, 1][corner_mask])),
        parch_b, float(np.std(lab[:, :, 2][corner_mask])),
    ]

    # Detect exact wheel center via ink+chroma centroid inside central 80% box
    chroma = np.sqrt((lab[:, :, 1] - parch_a) ** 2 + (lab[:, :, 2] - parch_b) ** 2)
    content = ((ink_diff > 18.0) | (chroma > 14.0)) & (rr0 < R0 * 1.05)
    # Refine center & outer radius by maximizing radial symmetry of ink/ring structure
    ys_c, xs_c = np.nonzero(content)
    cx = float(np.median(xs_c)) if len(xs_c) > 200 else cx0
    cy = float(np.median(ys_c)) if len(ys_c) > 200 else cy0
    rr = np.hypot(xx - cx, yy - cy)
    # Outer wheel radius = 94th percentile of content radial distance
    R = float(np.percentile(rr[content], 94)) if content.sum() > 200 else R0
    R = max(0.28 * min(ph, pw), min(0.49 * min(ph, pw), R))

    # Polar coordinates: angle 0 deg = 12 o'clock (top: dx=0, dy<0), clockwise!
    theta_deg = (np.rad2deg(np.arctan2(xx - cx, -(yy - cy))) + 360.0) % 360.0
    r_norm = rr / R

    # Pigment masks (strictly non-parchment colored pixels; lower chroma 9.5 captures pale Zodiac washes!)
    is_paint = (chroma > 9.5) & (lab[:, :, 0] < 228.0) & (ink_diff < 22.0)
    is_ink = (ink_diff > 22.0)
    # Hue classes (OpenCV HSV H in [0, 180)): red/ochre, green, blue
    H_ch = hsv[:, :, 0]
    is_green = is_paint & (H_ch >= 34) & (H_ch <= 86)
    is_blue = is_paint & (H_ch > 86) & (H_ch <= 136)
    is_red_ochre = is_paint & ((H_ch < 34) | (H_ch > 136))

    # 1. Radial profile in 5 concentric zones:
    # Z0: medallion [0, 0.24], Z1: inner ring [0.24, 0.45], Z2: mid nymphs [0.45, 0.68],
    # Z3: outer nymphs [0.68, 0.90], Z4: outer rim [0.90, 1.05]
    zones = [(0.0, 0.24), (0.24, 0.45), (0.45, 0.68), (0.68, 0.90), (0.90, 1.05)]
    v_medallion = []
    v_pigment_rings = []
    for zi, (ra, rb) in enumerate(zones):
        zm = (r_norm >= ra) & (r_norm < rb)
        cnt = max(zm.sum(), 1)
        f_paint = float((is_paint & zm).sum() / cnt)
        f_green = float((is_green & zm).sum() / cnt)
        f_blue = float((is_blue & zm).sum() / cnt)
        f_red = float((is_red_ochre & zm).sum() / cnt)
        f_ink = float((is_ink & zm).sum() / cnt)
        dL = float(np.mean(lab[:, :, 0][zm]) - parch_L)
        if zi == 0:
            v_medallion = [f_paint, f_green, f_blue, f_red, f_ink, dL]
        else:
            v_pigment_rings.extend([f_paint, f_green, f_blue, f_red, f_ink])

    # 2. Angular ink-density profile in 24 sectors (15 deg each) inside text/nymph annulus [0.25, 0.95]
    ann = (r_norm >= 0.25) & (r_norm <= 0.95)
    ang_ink = []
    for k in range(24):
        a0, a1 = k * 15.0, (k + 1) * 15.0
        sm = ann & (theta_deg >= a0) & (theta_deg < a1)
        ang_ink.append(float((is_ink & sm).sum() / max(sm.sum(), 1)))
    # Find minimum ink sector (gap angle) and maximum ink sector
    min_sec = int(np.argmin(ang_ink))
    gap_deg = min_sec * 15.0 + 7.5
    ang_cv = float(np.std(ang_ink) / max(np.mean(ang_ink), 1e-6))

    return {
        "panel_shape": [pw, ph],
        "center": [round(cx, 1), round(cy, 1)],
        "radius_px": round(R, 1),
        "R_over_min": round(R / min(pw, ph), 3),
        "medallion_paint": round(v_medallion[0], 4),
        "medallion_green": round(v_medallion[1], 4),
        "medallion_blue": round(v_medallion[2], 4),
        "medallion_red_ochre": round(v_medallion[3], 4),
        "annulus_paint": round(float(np.mean([v_pigment_rings[i*5] for i in range(4)])), 4),
        "annulus_green": round(float(np.mean([v_pigment_rings[i*5+1] for i in range(4)])), 4),
        "annulus_blue": round(float(np.mean([v_pigment_rings[i*5+2] for i in range(4)])), 4),
        "annulus_red": round(float(np.mean([v_pigment_rings[i*5+3] for i in range(4)])), 4),
        "ink_gap_deg": gap_deg,
        "ang_ink_cv": round(ang_cv, 4),
        "ang_ink_24": [round(x, 4) for x in ang_ink],
        "v_medallion": v_medallion,
        "v_pigment_rings": v_pigment_rings,
        "v_parch": v_parch,
    }

def mantel_test(D1, D2, n_perm=2000, seed=42):
    n = D1.shape[0]
    iu = np.triu_indices(n, 1)
    v1, v2 = D1[iu], D2[iu]
    r_obs = float(np.corrcoef(v1, v2)[0, 1])
    rng = np.random.default_rng(seed)
    nulls = []
    for _ in range(n_perm):
        p = rng.permutation(n)
        D2p = D2[np.ix_(p, p)]
        nulls.append(float(np.corrcoef(v1, D2p[iu])[0, 1]))
    nulls = np.array(nulls)
    z = float((r_obs - nulls.mean()) / (nulls.std() + 1e-12))
    p_val = float((1 + np.sum(nulls >= r_obs)) / (n_perm + 1))
    return {"r": round(r_obs, 4), "z": round(z, 3), "p": round(p_val, 5)}

def main():
    t0 = time.time()
    zl_res = analyze_zodiac_text(os.path.join(DATA_DIR, "ZL3b-n.txt"), "ZL3b")
    it_res = analyze_zodiac_text(os.path.join(DATA_DIR, "IT2a-n.txt"), "IT2a")

    print("=== 3A: CLOCK-ANGLE PHASE LOCK (ZL3b) ===")
    print("  @Cc ring starts:", zl_res["rayleigh_cc_starts"])
    print("  @Lz nymph starts:", zl_res["rayleigh_lz_starts"])

    print("\n=== 3B: 360-DEG CIRCULAR LAG-K & WRAP-AROUND SEAM AUDIT ===")
    for res in (zl_res, it_res):
        c = res["circular_lag_audit"]
        print(f"  [{res['tag']}] rings={c['n_rings']} labels={c['n_labels_in_rings']} | "
              f"Char2: lag1={c['lag1_c2']:.4f} seam={c['seam_c2']:.4f} mid={c['mid_c2']:.4f} far={c['far_c2']:.4f} "
              f"| lag1>far z,p={c['lag1_vs_far_c2_zp']} | lag1>seam z,p={c['lag1_vs_seam_c2_zp']}")
        print(f"         ED<=1: lag1={c['lag1_ed1']:.4f} seam={c['seam_ed1']:.4f} far={c['far_ed1']:.4f} (z,p={c['lag1_vs_far_ed1_zp']}) "
              f"| Pref2: lag1={c['lag1_pref2']:.4f} seam={c['seam_pref2']:.4f} far={c['far_pref2']:.4f} (z,p={c['lag1_vs_far_pref2_zp']})")

    print("\n=== 3C: SAME-FOLIO @Cc RING PROSE <-> @Lz NYMPH LABELS DOUBLE DISSOCIATION ===")
    for res in (zl_res, it_res):
        a = res["ring_vs_label_align"]
        print(f"  [{res['tag']}] Exact: {a['exact_hit_same']:.4f} vs null {a['exact_hit_null']:.4f} z,p={a['exact_zp']} "
              f"| Char2: {a['char2_same']:.4f} vs null {a['char2_null']:.4f} z,p={a['char2_zp']}")

    print("\n=== 3D: HAND 4 DIALECT DRIFT ACROSS CALENDAR MONTHS & QUIRES ===")
    for res in (zl_res, it_res):
        print(f"  [{res['tag']}] {res['zodiac_calendar_drift']}")
    for r in zl_res["hand4_drift_all26"]:
        if r["I"] == "Z":
            print(f"    {r['folio']:6s} Q={r['Q']} n={r['n_toks']:3d} LLR_all={r['llr_all']:+.3f} LLR_cc={r['llr_cc']:+.3f} LLR_lz={r['llr_lz']:+.3f} o_init={r['o_init_lz']:.3f}")

    # 3E: Visual polar analysis of all 12 Zodiac wheels
    print("\n=== 3E: 1000px POLAR VISUAL GEOMETRY OF ALL 12 ZODIAC WHEELS ===")
    wheel_vis = []
    for fid, sign, q, m_idx, fn, xf in ZODIAC_ORDER:
        vis = extract_zodiac_wheel_visual(os.path.join(IMG_DIR, fn), xf)
        vis["folio"] = fid
        vis["sign"] = sign
        vis["Q"] = q
        vis["month_idx"] = m_idx
        wheel_vis.append(vis)
        print(f"  {m_idx:2d} {fid:6s} ({sign:12s}, Q={q}): R={vis['radius_px']:5.1f}px med_paint={vis['medallion_paint']:.3f} "
              f"(G={vis['medallion_green']:.2f},B={vis['medallion_blue']:.2f},R={vis['medallion_red_ochre']:.2f}) "
              f"ann_paint={vis['annulus_paint']:.3f} gap_deg={vis['ink_gap_deg']:5.1f}")

    # Rayleigh test on pixel-detected ink gap angle across the 12 wheels
    ray_gap = rayleigh_test([w["ink_gap_deg"] for w in wheel_vis])
    print("  Pixel ink-gap Rayleigh test:", ray_gap)

    # Mantel tests: Visual wheel pigment vs Zodiac text (ZL3b Char2) + Parchment negative control
    z_fids = [x[0] for x in ZODIAC_ORDER]
    n = len(z_fids)
    D_txt = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            D_txt[i, j] = 1.0 - cos_d(zl_res["z_char2"][z_fids[i]], zl_res["z_char2"][z_fids[j]])

    def zscore_dist(mat):
        mat = np.array(mat, dtype=np.float64)
        mu = mat.mean(axis=0)
        sd = mat.std(axis=0) + 1e-9
        Z = (mat - mu) / sd
        D = np.zeros((n, n))
        for i in range(n):
            for j in range(n):
                D[i, j] = float(np.linalg.norm(Z[i] - Z[j]))
        return D

    D_med = zscore_dist([w["v_medallion"] for w in wheel_vis])
    D_rings = zscore_dist([w["v_pigment_rings"] for w in wheel_vis])
    D_parch = zscore_dist([w["v_parch"] for w in wheel_vis])
    # Calendar distance |m_i - m_j| and Same-Quire matrix
    D_cal = np.abs(np.arange(n)[:, None] - np.arange(n)[None, :]).astype(np.float64)

    mantel_res = {
        "Calendar_vs_TextChar2": mantel_test(D_cal, D_txt),
        "Medallion_vs_TextChar2": mantel_test(D_med, D_txt),
        "PigmentRings_vs_TextChar2": mantel_test(D_rings, D_txt),
        "Parchment_vs_TextChar2": mantel_test(D_parch, D_txt),
        "Parchment_vs_Calendar": mantel_test(D_parch, D_cal),
    }
    print("\n=== 3E MANTEL TESTS (12 Zodiac Wheels) ===")
    for k, v in mantel_res.items():
        print(f"  {k:28s}: r={v['r']:+.4f} z={v['z']:+.3f} p={v['p']:.5f}")

    # Also test visual features vs Hand 4 LLR(B-A)
    z_map = {r["folio"]: r for r in zl_res["hand4_drift_all26"]}
    llrs = np.array([z_map[f]["llr_all"] for f in z_fids])
    vis_llr_corr = {}
    for feat_k in ("medallion_paint", "annulus_paint", "annulus_green", "annulus_blue", "annulus_red", "R_over_min"):
        vals = np.array([w[feat_k] for w in wheel_vis])
        rho, pv = stats.spearmanr(vals, llrs)
        vis_llr_corr[feat_k] = {"rho": round(float(rho), 4), "p": round(float(pv), 5)}
    print("  Visual features vs Hand-4 LLR(B-A):", vis_llr_corr)

    out = {
        "ZL3b": {k: v for k, v in zl_res.items() if k != "z_char2"},
        "IT2a": {k: v for k, v in it_res.items() if k != "z_char2"},
        "visual_wheels_12": wheel_vis,
        "pixel_ink_gap_rayleigh": ray_gap,
        "mantel_12_wheels": mantel_res,
        "vis_vs_llr_spearman": vis_llr_corr,
    }
    with open(os.path.join(DATA_DIR, "exp3_results.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved Exp 3 results in {time.time()-t0:.1f}s")

if __name__ == "__main__":
    main()
