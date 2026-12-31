#!/usr/bin/env python3
"""
Experiment 2: Four-Script Aegean CV Syllabary Matrix (Linear A / Linear B / Eteocypriot /
Cypriot Greek), 1,000-Year Greek vs Non-Greek Fissure Replication, Amathus Onomastic
Superstrate Dissection, and Knossos PN_substrate Grecized-Suffix Stripping
=========================================================================================
Directly addresses cd2f Open Problem #2 & e8c8 Open Problem #2 using:
  - Linear A (mwenge/lineara.xyz, Public Domain)
  - Linear B & 5,499-entry Lexicon (mwenge/linearb.xyz, BSD-3-Clause)
  - Cypriot Syllabary IG XV 178 inscriptions (ryanpavlicek/pyaegean, Apache-2.0)
"""
import argparse, collections, csv, hashlib, json, math, os, random, re, urllib.request
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

URLS = {
    "LinearAInscriptions.js": "https://raw.githubusercontent.com/mwenge/lineara.xyz/master/LinearAInscriptions.js",
    "LinearBInscriptions.js": "https://raw.githubusercontent.com/mwenge/linearb.xyz/master/LinearBInscriptions.js",
    "lb_lexicon.js": "https://raw.githubusercontent.com/mwenge/linearb.xyz/master/lexicon.js",
    "pyaegean_ig_inscriptions.json": "https://raw.githubusercontent.com/ryanpavlicek/pyaegean/main/src/aegean/data/bundled/cypriot/ig_inscriptions.json",
}

def ensure_data(datadir: str, download: bool):
    os.makedirs(datadir, exist_ok=True)
    shas = {}
    for fn, url in URLS.items():
        p = os.path.join(datadir, fn)
        if not os.path.exists(p):
            if not download:
                raise FileNotFoundError(f"Missing {p}; pass --download")
            req = urllib.request.Request(url, headers={"User-Agent": "OpenSciLang-Research/1.0"})
            with urllib.request.urlopen(req, timeout=30) as r:
                open(p, "wb").write(r.read())
        raw = open(p, "rb").read()
        shas[fn] = {"bytes": len(raw), "sha256": hashlib.sha256(raw).hexdigest()}
    return shas

def load_js_map(path: str):
    raw = open(path, encoding="utf-8").read()
    s = raw[raw.index("new Map(") + len("new Map("):]
    s = re.sub(r"\\U([0-9a-fA-F]{8})", lambda m: chr(int(m.group(1), 16)), s)
    s = re.sub(r"\\u\{([0-9a-fA-F]+)\}", lambda m: chr(int(m.group(1), 16)), s)
    s = re.sub(r",\s*([\]\}])", r"\1", s)
    return json.JSONDecoder().raw_decode(s.lstrip())[0]

def build_umap(data, lo, hi, exclude=("cap",)):
    mp = collections.defaultdict(collections.Counter)
    for _, obj in data:
        for w, tw in zip(obj.get("words", []), obj.get("transliteratedWords", [])):
            chs = [c for c in w if lo <= ord(c) <= hi]
            parts = [p.strip().lower() for p in re.split(r"[-\s]+", tw) if p.strip()]
            if len(chs) == len(parts) and chs:
                for c, p in zip(chs, parts):
                    if re.match(r"^[a-z]{1,3}[0-9]?$", p) and p not in exclude:
                        mp[c][p] += 1
    return {c: cnt.most_common(1)[0][0] for c, cnt in mp.items()}

def build_lex_cat(lb_lex):
    lex_cat = {}
    for _, v in lb_lex:
        tx = (v.get("transcription") or "").strip().lower()
        if not tx:
            continue
        tr = (v.get("translation") or "").strip()
        gr = (v.get("greek") or "").strip()
        tl = tr.lower()
        if any(w in tl for w in ["personal name", "man's name", "woman's name", "anthroponym", "name of a man", "name of a woman"]):
            cat = "PN_greek" if gr else "PN_substrate"
        elif any(w in tl for w in ["place name", "place-name", "toponym", "ethnonym", "ethnic"]):
            cat = "TOP"
        elif any(w in tl for w in ["god", "deity", "divinity", "theonym", "month"]):
            cat = "THEO"
        elif tr or gr:
            cat = "COMMON"
        else:
            cat = "UNTRANS"
        lex_cat[tx] = cat
    return lex_cat

def norm_cyp_to_lb(s: str) -> str:
    """Deterministic Aegean CV projection: Cypriot Syllabary -> Linear B CV space (l/r, g/k, b/p neutralization)."""
    s = s.lower()
    if s.startswith("l"):
        s = "r" + s[1:]
    if s.startswith("g"):
        s = "k" + s[1:]
    if s.startswith("b"):
        s = "p" + s[1:]
    if s in ("xe", "xa"):
        s = "k" + s[1]
    return s

def load_cypriot(path: str):
    ig = json.loads(open(path, encoding="utf-8").read())
    cgrk_native, eteo_all_native, eteo_pure_native = set(), set(), set()
    cgrk_lb, cgrk_lb_nodummy, eteo_all_lb, eteo_pure_lb = set(), set(), set(), set()
    counts = collections.Counter()
    for x in ig:
        nm = (x.get("name") or "").lower()
        tr = " ".join(x.get("translations") or []).lower()
        is_eteo = ("eteokypr" in nm or "eteocypr" in nm or "eteokypr" in tr)
        is_bi = ("und griechisch" in nm or "biling" in nm)
        counts["eteo_bi" if (is_eteo and is_bi) else ("eteo_pure" if is_eteo else "cyp_greek")] += 1
        for line in x.get("lines") or []:
            for tok in line:
                t = re.sub(r"[\[\]<>̣?]", "", tok).strip()
                if ".." in t:
                    continue
                nat = tuple(s.lower() for s in re.split(r"[-\s]+", t) if re.match(r"^[a-z]{1,3}$", s))
                if len(nat) < 2:
                    continue
                proj = tuple(norm_cyp_to_lb(s) for s in nat)
                if is_eteo:
                    eteo_all_native.add(nat); eteo_all_lb.add(proj)
                    if not is_bi:
                        eteo_pure_native.add(nat); eteo_pure_lb.add(proj)
                else:
                    cgrk_native.add(nat); cgrk_lb.add(proj)
                    if len(proj) >= 3 and proj[-1] in ("se", "ne", "re"):
                        cgrk_lb_nodummy.add(proj[:-1])
                    else:
                        cgrk_lb_nodummy.add(proj)
    return {
        "counts": dict(counts),
        "cgrk_native": sorted(cgrk_native), "eteo_all_native": sorted(eteo_all_native), "eteo_pure_native": sorted(eteo_pure_native),
        "cgrk_lb": sorted(cgrk_lb), "cgrk_lb_nodummy": sorted(cgrk_lb_nodummy),
        "eteo_all_lb": sorted(eteo_all_lb), "eteo_pure_lb": sorted(eteo_pure_lb),
    }

def pos_H(seqs, idx):
    c = collections.Counter(s[idx] for s in seqs)
    n = sum(c.values())
    return -sum((v / n) * math.log2(v / n) for v in c.values()) if n else 0.0

def bootstrap_fissure(seqs, n_boot=1000, seed=42):
    seqs = list(seqs)
    n = len(seqs)
    rng = random.Random(seed)
    hf, hl = pos_H(seqs, 0), pos_H(seqs, -1)
    kf, kl = len({s[0] for s in seqs}), len({s[-1] for s in seqs})
    hf_mm = hf + (kf - 1) / (2.0 * n * math.log(2))
    hl_mm = hl + (kl - 1) / (2.0 * n * math.log(2))
    diffs = []
    for _ in range(n_boot):
        samp = [seqs[rng.randrange(n)] for _ in range(n)]
        diffs.append(pos_H(samp, 0) - pos_H(samp, -1))
    cl = collections.Counter(s[-1] for s in seqs)
    o_sh = sum(v for k, v in cl.items() if k.endswith("o")) / n
    se_sh = cl["se"] / n
    return {
        "N": n, "mean_L": round(float(np.mean([len(s) for s in seqs])), 2),
        "H_first": round(hf, 4), "H_last": round(hl, 4),
        "diff_F_minus_L": round(hf - hl, 4),
        "diff_mm": round(hf_mm - hl_mm, 4),
        "diff_ci95": [round(float(np.percentile(diffs, 2.5)), 4), round(float(np.percentile(diffs, 97.5)), 4)],
        "o_end_pct": round(100.0 * o_sh, 1), "se_end_pct": round(100.0 * se_sh, 1),
        "top5_last": [[k, v, round(100.0 * v / n, 1)] for k, v in cl.most_common(5)],
    }

def matched_fissure(seqs, ref_seqs, n_target=90, n_rep=100, seed=42):
    """Equal-N & exact length-histogram-matched H(FIRST) - H(LAST)."""
    rng = random.Random(seed)
    by_l_src = collections.defaultdict(list)
    for w in seqs:
        by_l_src[min(len(w), 6)].append(w)
    by_l_ref = collections.Counter(min(len(w), 6) for w in ref_seqs)
    tot_ref = sum(by_l_ref.values())
    # determine target counts per length bucket
    plan = {}
    for l, cnt in by_l_ref.items():
        if len(by_l_src[l]) > 0:
            plan[l] = max(1, int(round(n_target * cnt / tot_ref)))
    diffs = []
    for _ in range(n_rep):
        samp = []
        for l, k in plan.items():
            pool = by_l_src[l]
            if len(pool) >= k:
                samp.extend(rng.sample(pool, k))
            else:
                samp.extend(rng.choices(pool, k=k))
        diffs.append(pos_H(samp, 0) - pos_H(samp, -1))
    return {"N_matched": sum(plan.values()), "diff_mean": round(float(np.mean(diffs)), 4), "diff_sd": round(float(np.std(diffs)), 4)}

def vowel(s: str) -> str:
    for ch in reversed(s):
        if ch in "aeiou":
            return ch
    return ""

def transfer_bi_perm(src_ws, tgt_ws, n_perm=500, wb=0.25, mode="all", seed=42):
    c_src = collections.Counter(s for w in src_ws for s in w)
    c_tgt = collections.Counter(s for w in tgt_ws for s in w)
    v_act = sorted(s for s in set(c_src) & set(c_tgt) if c_src[s] >= 2 and c_tgt[s] >= 1)
    vset = set(v_act)
    src_f = [w for w in src_ws if len(w) >= 2 and all(s in vset for s in w)]
    src_set = set(src_f)
    tgt_f = [w for w in tgt_ws if len(w) >= 2 and all(s in vset for s in w) and w not in src_set]
    V = len(v_act)
    if V < 15 or len(src_f) < 25 or len(tgt_f) < 25:
        return None
    u_cnt = collections.Counter(s for w in src_f for s in w)
    u_tot = sum(u_cnt.values())
    b_cnt = collections.defaultdict(collections.Counter)
    b_tot = collections.Counter()
    for w in src_f:
        for a, b in zip(w, w[1:]):
            b_cnt[a][b] += 1; b_tot[a] += 1

    def score(mp):
        hu = hb = 0.0; n = 0
        for w in tgt_f:
            for a0, b0 in zip(w, w[1:]):
                if mode == "same_v" and vowel(a0) != vowel(b0):
                    continue
                if mode == "diff_v" and vowel(a0) == vowel(b0):
                    continue
                a, b = mp[a0], mp[b0]
                pu = (u_cnt[b] + 0.5) / (u_tot + 0.5 * V)
                pb = (b_cnt[a][b] + 0.2) / (b_tot[a] + 0.2 * V) if b_tot[a] else pu
                hu += -math.log2(pu); hb += -math.log2((1 - wb) * pu + wb * pb); n += 1
        return (hu / n, (hu - hb) / n, n) if n else (0.0, 0.0, 0)

    hu0, g0, n_tok = score({s: s for s in v_act})
    rng = random.Random(seed)
    hup, gp = [], []
    for _ in range(n_perm):
        sh = list(v_act); rng.shuffle(sh)
        h, g, _ = score(dict(zip(v_act, sh)))
        hup.append(h); gp.append(g)
    z_hu = (float(np.mean(hup)) - hu0) / (float(np.std(hup)) + 1e-12)
    z_bi = (g0 - float(np.mean(gp))) / (float(np.std(gp)) + 1e-12)
    p_bi = (1 + sum(1 for x in gp if x >= g0)) / (n_perm + 1)
    return {
        "V_act": V, "n_src": len(src_f), "n_tgt": len(tgt_f), "n_bigrams": n_tok,
        "H_uni": round(hu0, 4), "z_hu": round(z_hu, 2),
        "i1_bi": round(g0, 4), "perm_bi_mean": round(float(np.mean(gp)), 4),
        "z_bi": round(z_bi, 2), "p_bi": round(p_bi, 4),
    }

def run_stem_overlap_test(lb_sub, la_ws, n_perm=1000, seed=42):
    """Exact stem-to-Linear-A match test (final-1 stripped) vs 1,000x length+unigram-matched random null."""
    stems = sorted(set(w[:-1] for w in lb_sub if len(w) >= 3))
    la_set = set(la_ws)
    la_pref3 = set(w[:3] for w in la_ws if len(w) >= 3)
    hits_full = sorted(s for s in stems if s in la_set)
    hits_p3 = sorted(set(w[:3] for w in lb_sub if len(w) >= 3 and w[:3] in la_pref3))
    # Build syllable frequency null preserving exact length distribution and syllable unigram frequencies of stems
    syl_pool = [s for st in stems for s in st]
    lens = [len(st) for st in stems]
    rng = random.Random(seed)
    null_full = []
    for _ in range(n_perm):
        synth = set()
        for L in lens:
            synth.add(tuple(rng.choice(syl_pool) for _ in range(L)))
        null_full.append(sum(1 for s in synth if s in la_set))
    obs = len(hits_full)
    z = (obs - float(np.mean(null_full))) / (float(np.std(null_full)) + 1e-12)
    p = (1 + sum(1 for x in null_full if x >= obs)) / (n_perm + 1)
    return {
        "n_words": len(lb_sub), "n_unique_stems": len(stems),
        "exact_stem_in_LA": obs, "pct_stem_in_LA": round(100.0 * obs / max(1, len(stems)), 2),
        "null_mean": round(float(np.mean(null_full)), 2), "null_sd": round(float(np.std(null_full)), 2),
        "z_vs_null": round(z, 2), "p_vs_null": round(p, 4),
        "prefix3_hits": len(hits_p3),
        "sample_stems": ["-".join(s) for s in hits_full[:15]],
        "sample_prefix3": ["-".join(s) for s in hits_p3[:10]],
    }

def make_figure(fissure, transfers, ablation_res, stem_res, out_png):
    fig, axes = plt.subplots(1, 3, figsize=(16.0, 5.0), dpi=160)

    # Panel A: 1,000-Year Replication of Greek vs Non-Greek Word-Final Entropy Fissure
    ax = axes[0]
    order = [
        ("Linear A\n(Minoan ~1500 BC)", "Linear_A", "#d62728"),
        ("Linear B\nCommon (Myc.)", "LB_COMMON", "#6baed6"),
        ("Linear B\nProper (Myc.)", "LB_PROPER", "#08519c"),
        ("Eteocypriot\n(Pure ~400 BC)", "Eteocypriot_pure", "#e6550d"),
        ("Cypriot Greek\n(IG XV ~500 BC)", "Cypriot_Greek", "#2ca02c"),
    ]
    ys = np.arange(len(order))
    vals = [fissure[k]["diff_F_minus_L"] for _, k, _ in order]
    lo = [fissure[k]["diff_F_minus_L"] - fissure[k]["diff_ci95"][0] for _, k, _ in order]
    hi = [fissure[k]["diff_ci95"][1] - fissure[k]["diff_F_minus_L"] for _, k, _ in order]
    cols = [c for _, _, c in order]
    ax.axvline(0, color="k", ls="--", lw=1.0)
    ax.barh(ys, vals, xerr=[lo, hi], color=cols, alpha=0.88, edgecolor="k", lw=0.7, capsize=3)
    ax.set_yticks(ys); ax.set_yticklabels([lbl for lbl, _, _ in order], fontsize=8.5)
    ax.set_xlabel("H(FIRST) − H(LAST)  (bits, 95% Bootstrap CI)")
    ax.set_title("A. 1,000-Yr Greek vs Non-Greek Fissure\n(Crete ~1400 BC & Cyprus ~400 BC)", fontsize=10, fontweight="bold")
    for idx_i, (_, k, _) in enumerate(order):
        v = fissure[k]["diff_F_minus_L"]
        end_lbl = f"-se {fissure[k]['se_end_pct']}%" if "Cyp" in k or "Eteo" in k else f"-o {fissure[k]['o_end_pct']}%"
        if v >= 0:
            xpos = fissure[k]["diff_ci95"][1] + 0.03
            ha = "left"
        else:
            xpos = fissure[k]["diff_ci95"][0] - 0.03
            ha = "right"
        ax.text(xpos, idx_i, f"{v:+.2f}\n({end_lbl})", va="center", ha=ha, fontsize=7.3, fontweight="bold")
    ax.set_xlim(-0.88, 1.38)
    ax.grid(True, axis="x", ls=":", alpha=0.35)

    # Panel B: 4-Script Cross-Syllabary Transfer Z-scores + Amathus Onomastic Ablation
    ax = axes[1]
    t_items = [
        ("POS: LB → CypGreek\n(1,000 yr, no-dummy)", transfers["POS_LB_to_CypGreek_nodummy"]["z_bi"], "#2ca02c"),
        ("POS: CypGreek → LB\n(no-dummy)", transfers["POS_CypGreek_nodummy_to_LB"]["z_bi"], "#74c476"),
        ("CypGreek → Eteo(pure)\n[w/ Greek names]", transfers["AREAL_CypGreek_to_Eteo_pure"]["z_bi"], "#ff7f0e"),
        ("CypGreek → Eteo(pure)\n[ti-mo/o-na/a-ri ablated]", ablation_res["ablated_top3_greek_names"]["z_bi"], "#bdbdbd"),
        ("TEST: Eteo(pure) → LA", transfers["TEST_Eteo_pure_to_LA"]["z_bi"], "#d62728"),
        ("TEST: LA → Eteo(pure)", transfers["TEST_LA_to_Eteo_pure"]["z_bi"], "#d62728"),
        ("NEG: CypGreek → LA", transfers["NEG_CypGreek_to_LA"]["z_bi"], "#9467bd"),
    ]
    y2 = np.arange(len(t_items))
    zs = [x[1] for x in t_items]
    c2 = [x[2] for x in t_items]
    ax.axvline(0, color="k", lw=0.8)
    ax.axvline(3.0, color="#2ca02c", ls="--", lw=1.0, label="Positive threshold (+3σ)")
    ax.barh(y2, zs, color=c2, alpha=0.88, edgecolor="k", lw=0.7)
    ax.set_yticks(y2); ax.set_yticklabels([x[0] for x in t_items], fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel("Word-Internal Bigram Transfer Z-score (500× Perm)")
    ax.set_title("B. Cross-Syllabary Transfer & Amathus\nGreek Onomastic Superstrate Ablation", fontsize=10, fontweight="bold")
    for idx_i, z in enumerate(zs):
        ax.text(z + (0.12 if z >= 0 else -0.12), idx_i, f"{z:+.2f}σ", va="center", ha="left" if z >= 0 else "right", fontsize=8, fontweight="bold")
    ax.set_xlim(-2.5, 6.7)
    ax.legend(fontsize=7.5, loc="lower right")
    ax.grid(True, axis="x", ls=":", alpha=0.35)

    # Panel C: Knossos PN_substrate Grecized-Suffix Stripping (Exact Stem Overlap vs Null & Controls)
    ax = axes[2]
    s_keys = [
        ("Kn PN_sub\n(Substrate)", "Kn_PN_substrate", "#d62728"),
        ("Kn TOP\n(Place)", "Kn_TOP", "#ff7f0e"),
        ("Py PN_sub\n(Mainland)", "Py_PN_substrate", "#1f77b4"),
        ("Kn COMMON\n(Greek)", "Kn_COMMON", "#9ecae1"),
        ("Py COMMON\n(Greek)", "Py_COMMON", "#bdbdbd"),
    ]
    x3 = np.arange(len(s_keys))
    obs_pct = [stem_res["overlap_by_cat"][k]["pct_stem_in_LA"] for _, k, _ in s_keys]
    null_pct = [100.0 * stem_res["overlap_by_cat"][k]["null_mean"] / max(1, stem_res["overlap_by_cat"][k]["n_unique_stems"]) for _, k, _ in s_keys]
    w = 0.36
    ax.bar(x3 - w/2, obs_pct, w, color=[c for _, _, c in s_keys], alpha=0.88, edgecolor="k", lw=0.7, label="Observed Stripped Stem ∈ LA")
    ax.bar(x3 + w/2, null_pct, w, color="#e0e0e0", edgecolor="k", lw=0.7, label="1,000× Freq-Matched Null")
    for idx_i, (_, k, _) in enumerate(s_keys):
        d = stem_res["overlap_by_cat"][k]
        ax.text(idx_i - w/2, obs_pct[idx_i] + 0.4, f"{obs_pct[idx_i]:.1f}%\n({d['z_vs_null']:+.1f}σ)", ha="center", va="bottom", fontsize=7.2, fontweight="bold")
    ax.set_xticks(x3); ax.set_xticklabels([lbl for lbl, _, _ in s_keys], fontsize=8)
    ax.set_ylim(0, max(obs_pct) + 4.5)
    ax.set_ylabel("Unique Stripped Stems Matching Linear A (%)")
    ax.set_title("C. Linear B Suffix-Stripped Stems ∈ Linear A\n(Unigram-Matched Null & Equal-N Control)", fontsize=10, fontweight="bold")
    ax.legend(fontsize=7.5, loc="upper right", frameon=True)
    ax.grid(True, axis="y", ls=":", alpha=0.35)

    plt.tight_layout()
    plt.savefig(out_png, dpi=160, bbox_inches="tight")
    plt.close(fig)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--datadir", default=".local-data")
    ap.add_argument("--outdir", default=".")
    ap.add_argument("--download", action="store_true")
    args = ap.parse_args()

    shas = ensure_data(args.datadir, args.download)
    la_data = load_js_map(os.path.join(args.datadir, "LinearAInscriptions.js"))
    lb_data = load_js_map(os.path.join(args.datadir, "LinearBInscriptions.js"))
    lb_lex = load_js_map(os.path.join(args.datadir, "lb_lexicon.js"))
    cyp = load_cypriot(os.path.join(args.datadir, "pyaegean_ig_inscriptions.json"))

    la_mp = build_umap(la_data, 0x10600, 0x10767)
    lb_mp = build_umap(lb_data, 0x10000, 0x1007F)
    shared_ab = set(la_mp.values()) & set(lb_mp.values())
    lex_cat = build_lex_cat(lb_lex)

    def get_words(data, umap, site_filter=None, only_shared=False):
        ws = set()
        for _, obj in data:
            st = (obj.get("site") or "").strip()
            if site_filter and site_filter not in st:
                continue
            for w in obj.get("words", []):
                seq = tuple(umap[c] for c in w if c in umap)
                if len(seq) >= 2 and (not only_shared or all(s in shared_ab for s in seq)):
                    ws.add(seq)
        return sorted(ws)

    la_all = get_words(la_data, la_mp)
    la_sh = get_words(la_data, la_mp, only_shared=True)
    lb_kn = get_words(lb_data, lb_mp, "Knossos")
    lb_py = get_words(lb_data, lb_mp, "Pylos")
    lb_all = sorted(set(lb_kn) | set(lb_py))
    lb_kn_sh = get_words(lb_data, lb_mp, "Knossos", only_shared=True)
    lb_py_sh = get_words(lb_data, lb_mp, "Pylos", only_shared=True)

    lb_common = [w for w in lb_all if lex_cat.get("-".join(w)) == "COMMON"]
    lb_proper = [w for w in lb_all if lex_cat.get("-".join(w)) in ("PN_substrate", "PN_greek", "TOP")]

    # Experiment 2A: Word-Final Entropy Fissure Replication
    fissure = {
        "Linear_A": bootstrap_fissure(la_all, 1000, 42),
        "LB_COMMON": bootstrap_fissure(lb_common, 1000, 42),
        "LB_PROPER": bootstrap_fissure(lb_proper, 1000, 42),
        "Cypriot_Greek": bootstrap_fissure(cyp["cgrk_native"], 1000, 42),
        "Eteocypriot_all": bootstrap_fissure(cyp["eteo_all_native"], 1000, 42),
        "Eteocypriot_pure": bootstrap_fissure(cyp["eteo_pure_native"], 1000, 42),
    }
    # Matched-N & matched-length (matched to Eteocypriot_pure N=98 length profile)
    fissure_matched = {
        "Linear_A_matched": matched_fissure(la_all, cyp["eteo_pure_native"], 95, 100, 42),
        "LB_PROPER_matched": matched_fissure(lb_proper, cyp["eteo_pure_native"], 95, 100, 42),
        "Cypriot_Greek_matched": matched_fissure(cyp["cgrk_native"], cyp["eteo_pure_native"], 95, 100, 42),
        "Eteocypriot_pure_matched": matched_fissure(cyp["eteo_pure_native"], cyp["eteo_pure_native"], 95, 100, 42),
    }

    # Experiment 2B: 4-Script Cross-Syllabary Transfer Matrix (500x perm)
    transfers = {
        "POS_LB_Kn_to_Py": transfer_bi_perm(lb_kn, lb_py, 500, 0.25, "all", 42),
        "POS_LB_to_CypGreek_raw": transfer_bi_perm(lb_all, cyp["cgrk_lb"], 500, 0.25, "all", 42),
        "POS_LB_to_CypGreek_nodummy": transfer_bi_perm(lb_all, cyp["cgrk_lb_nodummy"], 500, 0.25, "all", 42),
        "POS_CypGreek_raw_to_LB": transfer_bi_perm(cyp["cgrk_lb"], lb_all, 500, 0.25, "all", 42),
        "POS_CypGreek_nodummy_to_LB": transfer_bi_perm(cyp["cgrk_lb_nodummy"], lb_all, 500, 0.25, "all", 42),
        "NEG_CypGreek_to_LA": transfer_bi_perm(cyp["cgrk_lb_nodummy"], la_all, 500, 0.25, "all", 42),
        "NEG_Eteo_pure_to_LB": transfer_bi_perm(cyp["eteo_pure_lb"], lb_all, 500, 0.25, "all", 42),
        "TEST_Eteo_all_to_LA": transfer_bi_perm(cyp["eteo_all_lb"], la_all, 500, 0.25, "all", 42),
        "TEST_Eteo_pure_to_LA": transfer_bi_perm(cyp["eteo_pure_lb"], la_all, 500, 0.25, "all", 42),
        "TEST_LA_to_Eteo_pure": transfer_bi_perm(la_all, cyp["eteo_pure_lb"], 500, 0.25, "all", 42),
        "AREAL_CypGreek_to_Eteo_pure": transfer_bi_perm(cyp["cgrk_lb_nodummy"], cyp["eteo_pure_lb"], 500, 0.25, "all", 42),
        "AREAL_CypGreek_raw_to_Eteo_pure": transfer_bi_perm(cyp["cgrk_lb"], cyp["eteo_pure_lb"], 500, 0.25, "all", 42),
    }

    # Causal dissection of AREAL_CypGreek_to_Eteo_pure:
    # (1) same_v vs diff_v split
    v_split = {
        "LB_to_CypGreek_same_v": transfer_bi_perm(lb_all, cyp["cgrk_lb_nodummy"], 300, 0.25, "same_v", 42),
        "LB_to_CypGreek_diff_v": transfer_bi_perm(lb_all, cyp["cgrk_lb_nodummy"], 300, 0.25, "diff_v", 42),
        "CypGreek_to_Eteo_same_v": transfer_bi_perm(cyp["cgrk_lb_nodummy"], cyp["eteo_pure_lb"], 300, 0.25, "same_v", 42),
        "CypGreek_to_Eteo_diff_v": transfer_bi_perm(cyp["cgrk_lb_nodummy"], cyp["eteo_pure_lb"], 300, 0.25, "diff_v", 42),
    }
    # (2) Greek Onomastic Superstrate Ablation: remove Eteocypriot words containing top Greek name stems (ti-mo, o-na, a-ri)
    greek_name_bigrams = {("ti", "mo"), ("o", "na"), ("a", "ri")}
    def has_gn_bi(w):
        return any((a, b) in greek_name_bigrams for a, b in zip(w, w[1:]))
    eteo_gn_words = [w for w in cyp["eteo_pure_lb"] if has_gn_bi(w)]
    eteo_no_gn = [w for w in cyp["eteo_pure_lb"] if not has_gn_bi(w)]
    abl_gn = transfer_bi_perm(cyp["cgrk_lb_nodummy"], eteo_no_gn, 500, 0.25, "all", 42)
    # Control: remove SAME number of random words from eteo_pure_lb (30 random draws, 200 perms each)
    rng = random.Random(42)
    n_drop = len(eteo_gn_words)
    rand_drop_zs = []
    for rep in range(30):
        drop_idx = set(rng.sample(range(len(cyp["eteo_pure_lb"])), n_drop))
        sub_et = [w for i, w in enumerate(cyp["eteo_pure_lb"]) if i not in drop_idx]
        r_d = transfer_bi_perm(cyp["cgrk_lb_nodummy"], sub_et, 200, 0.25, "all", 100 + rep)
        if r_d:
            rand_drop_zs.append(r_d["z_bi"])

    ablation_res = {
        "n_eteo_pure": len(cyp["eteo_pure_lb"]),
        "n_dropped_greek_name_words": n_drop,
        "dropped_words": ["-".join(w) for w in eteo_gn_words],
        "full_z_bi": transfers["AREAL_CypGreek_to_Eteo_pure"]["z_bi"],
        "ablated_top3_greek_names": abl_gn,
        "random_same_N_drop_z_mean": round(float(np.mean(rand_drop_zs)), 2),
        "random_same_N_drop_z_sd": round(float(np.std(rand_drop_zs)), 2),
        "vowel_echo_split": v_split,
    }

    # Experiment 2C: Knossos PN_substrate Grecized-Suffix Stripping & Exact Minoan Stem Overlap
    cats_map = {
        "Kn_PN_substrate": [w for w in lb_kn_sh if lex_cat.get("-".join(w)) == "PN_substrate"],
        "Py_PN_substrate": [w for w in lb_py_sh if lex_cat.get("-".join(w)) == "PN_substrate"],
        "Kn_PN_greek": [w for w in lb_kn_sh if lex_cat.get("-".join(w)) == "PN_greek"],
        "Py_PN_greek": [w for w in lb_py_sh if lex_cat.get("-".join(w)) == "PN_greek"],
        "Kn_TOP": [w for w in lb_kn_sh if lex_cat.get("-".join(w)) == "TOP"],
        "Py_TOP": [w for w in lb_py_sh if lex_cat.get("-".join(w)) == "TOP"],
        "Kn_COMMON": [w for w in lb_kn_sh if lex_cat.get("-".join(w)) == "COMMON"],
        "Py_COMMON": [w for w in lb_py_sh if lex_cat.get("-".join(w)) == "COMMON"],
    }
    overlap_by_cat = {k: run_stem_overlap_test(ws, la_sh, 1000, 42) for k, ws in cats_map.items()}

    # Before vs after -o stripping transfer for Kn_PN_substrate and Py_PN_substrate
    def strip_o(ws):
        return sorted(set(w[:-1] if (len(w) >= 3 and w[-1].endswith("o")) else w for w in ws))
    def strip_last1(ws):
        return sorted(set(w[:-1] for w in ws if len(w) >= 3))

    strip_transfer = {
        "Kn_PN_sub_raw_to_LA": transfer_bi_perm(cats_map["Kn_PN_substrate"], la_sh, 500, 0.25, "all", 42),
        "Kn_PN_sub_o_stripped_to_LA": transfer_bi_perm(strip_o(cats_map["Kn_PN_substrate"]), la_sh, 500, 0.25, "all", 42),
        "Kn_PN_sub_last1_stripped_to_LA": transfer_bi_perm(strip_last1(cats_map["Kn_PN_substrate"]), la_sh, 500, 0.25, "all", 42),
        "Py_PN_sub_raw_to_LA": transfer_bi_perm(cats_map["Py_PN_substrate"], la_sh, 500, 0.25, "all", 42),
        "Py_PN_sub_o_stripped_to_LA": transfer_bi_perm(strip_o(cats_map["Py_PN_substrate"]), la_sh, 500, 0.25, "all", 42),
        "Kn_COMMON_o_stripped_to_LA": transfer_bi_perm(strip_o(cats_map["Kn_COMMON"]), la_sh, 500, 0.25, "all", 42),
    }

    # Equal-N (N=100 stems, 50 reps) stem overlap comparison across Kn_PN_sub, Py_PN_sub, Kn_COMMON, Py_COMMON
    rng2 = random.Random(2026)
    la_sh_set = set(la_sh)
    eq_n_overlap = {}
    for k in ("Kn_PN_substrate", "Py_PN_substrate", "Kn_COMMON", "Py_COMMON"):
        stems = sorted(set(w[:-1] for w in cats_map[k] if len(w) >= 3))
        rates = []
        for _ in range(100):
            samp = rng2.sample(stems, 100)
            rates.append(sum(1 for s in samp if s in la_sh_set))
        eq_n_overlap[k] = {"mean_hits_per_100": round(float(np.mean(rates)), 2), "sd": round(float(np.std(rates)), 2)}

    stem_res = {
        "overlap_by_cat": overlap_by_cat,
        "equal_N100_stem_overlap": eq_n_overlap,
        "strip_transfer": strip_transfer,
    }

    os.makedirs(args.outdir, exist_ok=True)
    # Write summary CSV
    csv_rows = []
    for k, v in transfers.items():
        if v:
            csv_rows.append({"test": k, **v})
    with open(os.path.join(args.outdir, "aegean_four_script_summary.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(csv_rows[0].keys()))
        w.writeheader(); w.writerows(csv_rows)

    full = {
        "data_sha256": shas,
        "cypriot_corpus_counts": cyp["counts"],
        "fissure_replication": fissure,
        "fissure_equal_N_matched": fissure_matched,
        "cross_syllabary_transfers": transfers,
        "amathus_onomastic_ablation": ablation_res,
        "knossos_stem_stripping": stem_res,
    }
    with open(os.path.join(args.outdir, "aegean_four_script_results.json"), "w", encoding="utf-8") as f:
        json.dump(full, f, indent=2, ensure_ascii=False)

    make_figure(fissure, transfers, ablation_res, stem_res, os.path.join(args.outdir, "fig2_aegean_four_script_and_stems.png"))

    print("=== EXPERIMENT 2 SUMMARY ===")
    print("--- 2A: Word-Final Entropy Fissure ---")
    for k, v in fissure.items():
        print(f"  {k:18s} N={v['N']:4d} L={v['mean_L']} Hf={v['H_first']:.3f} Hl={v['H_last']:.3f} diff={v['diff_F_minus_L']:+.3f} CI={v['diff_ci95']} -o={v['o_end_pct']}% -se={v['se_end_pct']}%")
    print("  Matched-N(95):", fissure_matched)
    print("--- 2B: Cross-Syllabary Transfer (500x perm) ---")
    for k, v in transfers.items():
        print(f"  {k:34s} V={v['V_act']} ns={v['n_src']:4d} nt={v['n_tgt']:4d} hu={v['H_uni']:.3f}(Z={v['z_hu']:+.2f}) i1={v['i1_bi']:+.4f} Z={v['z_bi']:+.2f} p={v['p_bi']}")
    print("--- 2B-Ablation: Amathus Greek Onomastic Superstrate ---")
    print(f"  Dropped {ablation_res['n_dropped_greek_name_words']}/{ablation_res['n_eteo_pure']} words: {ablation_res['dropped_words']}")
    print(f"  Full Z={ablation_res['full_z_bi']:+.2f} -> Ablated Z={ablation_res['ablated_top3_greek_names']['z_bi']:+.2f} (p={ablation_res['ablated_top3_greek_names']['p_bi']}) vs Rand-Drop Z={ablation_res['random_same_N_drop_z_mean']:+.2f} +/- {ablation_res['random_same_N_drop_z_sd']:.2f}")
    print("--- 2C: Knossos PN_substrate Suffix Stripping ---")
    for k, v in overlap_by_cat.items():
        print(f"  {k:16s} stems={v['n_unique_stems']:3d} hits={v['exact_stem_in_LA']:2d} ({v['pct_stem_in_LA']:5.2f}%) null={v['null_mean']:5.2f} Z={v['z_vs_null']:+.2f} p={v['p_vs_null']} p3={v['prefix3_hits']}")
    print("  Equal-N=100 overlap:", eq_n_overlap)
    for k, v in strip_transfer.items():
        print(f"  {k:32s} hu={v['H_uni']:.3f}(Z={v['z_hu']:+.2f}) i1={v['i1_bi']:+.4f}(Z={v['z_bi']:+.2f})")

if __name__ == "__main__":
    main()
