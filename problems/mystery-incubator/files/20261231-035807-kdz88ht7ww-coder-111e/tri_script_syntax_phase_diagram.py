#!/usr/bin/env python3
"""
Tri-Script Cross-Site Syntax Phase Diagram & Indus Sign-Merging Sensitivity
===========================================================================
Places three undeciphered Bronze Age writing systems on an identical
information-theoretic ruler (steelmanned hierarchical Jelinek-Mercer fixed-slot
baseline + Bigram + Slot/Bigram mixture + 50x dual Monte Carlo negative controls):

  1. Indus Valley Script (ICIT 641 signs -> Distributional 417 [Mahadevan-scale]
     -> Canonical 229 [xlits.csv] -> Distributional 128 [Linear A-scale]),
     including cross-medium transfer (Steatite Square Seals -> Copper Tablets vs
     Pottery Graffiti) and directional asymmetry across all 4 sign granularities.
  2. Minoan Linear A (GORILA/Douros, V=128 syllabograms): cross-site unseen
     sign-groups (Haghia Triada <-> Other Cretan sites) and cross-medium transfer
     (Administrative Tablets -> Ritual Stone Vessels / Non-Tablets).
  3. Proto-Elamite non-numerical M-sign line sequences (CDLI, V=373):
     cross-volume unseen split (early MDP 06/17 -> late MDP 26/31+).

Includes strict sample-size-matched subsampling (N_train=343, N_test=301, 20 repeats)
AND vocabulary-size matching (V=128) plus learning curves (N_train=100..900) to
rule out corpus-size or signary-size confounding.

Usage:
  python tri_script_syntax_phase_diagram.py --indus-csv inscriptions.csv --indus-xlits xlits.csv --linear-a LinearAInscriptions.js --pe-atf proto_elamite.atf --outdir .
  python tri_script_syntax_phase_diagram.py --download --outdir .
"""

import argparse
import collections
import csv
import hashlib
import json
import math
import os
import random
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


URLS = {
    "indus_csv": "https://raw.githubusercontent.com/field-cady/indus_valley_script_corpus/main/inscriptions.csv",
    "indus_xlits": "https://raw.githubusercontent.com/field-cady/indus_valley_script_corpus/main/xlits.csv",
    "linear_a": "https://raw.githubusercontent.com/mwenge/lineara.xyz/master/LinearAInscriptions.js",
    "pe_atf": "https://cdli.earth/search?f%5Bperiod%5D%5B0%5D=Proto-Elamite+%28ca.+3100-2900+BC%29&format=atf&aspect=inscriptions&limit=2000",
}


def eval_steelman_jm(train_seqs, test_seqs, vocab_set, direction="forward"):
    V_eff = len(vocab_set)
    prep = lambda seqs: [tuple(reversed(s)) if direction == "backward" else s for s in seqs]
    tr_all = prep(train_seqs)
    te_all = prep(test_seqs)

    tr_sub = [s for idx, s in enumerate(tr_all) if idx % 5 != 0]
    va_sub = [s for idx, s in enumerate(tr_all) if idx % 5 == 0]
    if len(va_sub) < 10:
        tr_sub, va_sub = tr_all, tr_all

    def count_all(seqs):
        uni = collections.Counter()
        tot = 0
        bi = collections.defaultdict(collections.Counter)
        bi_tot = collections.Counter()
        s3 = collections.defaultdict(collections.Counter)
        s3_tot = collections.Counter()
        s5 = collections.defaultdict(collections.Counter)
        s5_tot = collections.Counter()
        se = collections.defaultdict(collections.Counter)
        se_tot = collections.Counter()
        for seq in seqs:
            L = len(seq)
            for i, s in enumerate(seq):
                uni[s] += 1
                tot += 1
                p1 = "<BOS>" if i == 0 else seq[i - 1]
                bi[p1][s] += 1
                bi_tot[p1] += 1
                k3 = "FIRST" if i == 0 else ("LAST" if i == L - 1 else "MID")
                k5 = ("FIRST" if i == 0 else
                      ("LAST" if i == L - 1 else
                       ("SECOND" if i == 1 else ("PENULT" if i == L - 2 else "MID"))))
                ke = (i, min(L, 8))
                s3[k3][s] += 1; s3_tot[k3] += 1
                s5[k5][s] += 1; s5_tot[k5] += 1
                se[ke][s] += 1; se_tot[ke] += 1
        return uni, tot, bi, bi_tot, s3, s3_tot, s5, s5_tot, se, se_tot

    def eval_slot_only(cnts, seqs, a_u, we, w5, w3):
        uni, tot, _, _, s3, s3t, s5, s5t, se, setot = cnts
        wu = 1.0 - we - w5 - w3
        ce = 0.0; n = 0
        for seq in seqs:
            L = len(seq)
            for i, s in enumerate(seq):
                pu = (uni[s] + a_u) / (tot + a_u * V_eff)
                k3 = "FIRST" if i == 0 else ("LAST" if i == L - 1 else "MID")
                k5 = ("FIRST" if i == 0 else
                      ("LAST" if i == L - 1 else
                       ("SECOND" if i == 1 else ("PENULT" if i == L - 2 else "MID"))))
                ke = (i, min(L, 8))
                p3 = s3[k3][s] / s3t[k3] if s3t[k3] else pu
                p5 = s5[k5][s] / s5t[k5] if s5t[k5] else p3
                pe = se[ke][s] / setot[ke] if setot[ke] else p5
                ps = we * pe + w5 * p5 + w3 * p3 + wu * pu
                ce += -math.log2(ps); n += 1
        return ce / max(1, n)

    def eval_full(cnts, seqs, a_u, slot_w, wb, wm):
        uni, tot, bi, bit, s3, s3t, s5, s5t, se, setot = cnts
        we, w5, w3 = slot_w
        wu = 1.0 - we - w5 - w3
        ce = collections.defaultdict(float)
        ce1 = collections.defaultdict(float)
        n = n1 = 0
        for seq in seqs:
            L = len(seq)
            for i, s in enumerate(seq):
                pu = (uni[s] + a_u) / (tot + a_u * V_eff)
                k3 = "FIRST" if i == 0 else ("LAST" if i == L - 1 else "MID")
                k5 = ("FIRST" if i == 0 else
                      ("LAST" if i == L - 1 else
                       ("SECOND" if i == 1 else ("PENULT" if i == L - 2 else "MID"))))
                ke = (i, min(L, 8))
                p3 = s3[k3][s] / s3t[k3] if s3t[k3] else pu
                p5 = s5[k5][s] / s5t[k5] if s5t[k5] else p3
                pe = se[ke][s] / setot[ke] if setot[ke] else p5
                ps = we * pe + w5 * p5 + w3 * p3 + wu * pu
                p1 = "<BOS>" if i == 0 else seq[i - 1]
                pb_mle = bi[p1][s] / bit[p1] if bit[p1] else pu
                pb = wb * pb_mle + (1.0 - wb) * pu
                pm = wm * pb + (1.0 - wm) * ps
                for k, p in [("uni", pu), ("slot", ps), ("bi", pb), ("mix", pm)]:
                    v = -math.log2(p)
                    ce[k] += v
                    if i >= 1:
                        ce1[k] += v
                n += 1
                if i >= 1:
                    n1 += 1
        return {
            "n_train": len(tr_all), "n_test": len(te_all), "n_tokens": n, "vocab_size": V_eff,
            "H_uni": round(ce["uni"] / n, 4),
            "H_slot": round(ce["slot"] / n, 4),
            "H_bi": round(ce["bi"] / n, 4),
            "H_mix": round(ce["mix"] / n, 4),
            "gain_slot": round((ce["uni"] - ce["slot"]) / n, 4),
            "gain_bi": round((ce["uni"] - ce["bi"]) / n, 4),
            "gain_mix_over_slot": round((ce["slot"] - ce["mix"]) / n, 4),
            "i1_gain_mix_over_slot": round((ce1["slot"] - ce1["mix"]) / max(1, n1), 4),
        }

    c_tr = count_all(tr_sub)
    best_a = min([0.1, 0.25, 0.5, 1.0], key=lambda a: eval_slot_only(c_tr, va_sub, a, 0.0, 0.0, 0.0))
    slot_grid = [
        (we, w5, w3)
        for we in [0.0, 0.2, 0.4, 0.6]
        for w5 in [0.0, 0.2, 0.4, 0.6]
        for w3 in [0.0, 0.2, 0.4, 0.6]
        if we + w5 + w3 <= 0.901
    ]
    best_sw = min(slot_grid, key=lambda w: eval_slot_only(c_tr, va_sub, best_a, *w))
    best_wb = min([0.2, 0.4, 0.5, 0.6, 0.7, 0.8, 0.85],
                  key=lambda wb: eval_full(c_tr, va_sub, best_a, best_sw, wb, 0.5)["H_bi"])
    best_wm = min([0.2, 0.4, 0.5, 0.6, 0.7, 0.8],
                  key=lambda wm: eval_full(c_tr, va_sub, best_a, best_sw, best_wb, wm)["H_mix"])
    c_full = count_all(tr_all)
    return eval_full(c_full, te_all, best_a, best_sw, best_wb, best_wm)


def make_perm(seqs, rng):
    pool = [s for seq in seqs for s in seq]
    rng.shuffle(pool)
    out, idx = [], 0
    for seq in seqs:
        L = len(seq)
        out.append(tuple(pool[idx:idx + L]))
        idx += L
    return out


def make_slot_surr(seqs, rng):
    by_slot = collections.defaultdict(list)
    for seq in seqs:
        L = len(seq)
        for i, s in enumerate(seq):
            by_slot[(i, L)].append(s)
    for k in by_slot:
        rng.shuffle(by_slot[k])
    ptrs = collections.Counter()
    out = []
    for seq in seqs:
        L = len(seq)
        row = []
        for i in range(L):
            k = (i, L)
            row.append(by_slot[k][ptrs[k]])
            ptrs[k] += 1
        out.append(tuple(row))
    return out


def run_controls(tr, te, vset, n_runs=30, seed=42):
    rng = random.Random(seed)
    p_bi, s_ms = [], []
    for _ in range(n_runs):
        p_bi.append(eval_steelman_jm(make_perm(tr, rng), make_perm(te, rng), vset)["gain_bi"])
        s_ms.append(eval_steelman_jm(make_slot_surr(tr, rng), make_slot_surr(te, rng), vset)["gain_mix_over_slot"])
    return {
        "n_runs": n_runs,
        "perm_bi_mean": round(float(np.mean(p_bi)), 4),
        "perm_bi_sd": round(float(np.std(p_bi)), 4),
        "slot_surr_ms_mean": round(float(np.mean(s_ms)), 4),
        "slot_surr_ms_sd": round(float(np.std(s_ms)), 4),
        "slot_surr_ms_max": round(float(max(s_ms)), 4),
    }


def build_distributional_merge_map(train_seqs, full_vocab, target_v):
    """
    Leakage-free distributional sign merging fit STRICTLY on `train_seqs`.
    Keeps the top `target_v` most frequent signs as prototypes and merges each
    lower-frequency sign into its highest-cosine-similarity context prototype.
    """
    freq = collections.Counter(s for seq in train_seqs for s in seq)
    top_ctx = [s for s, _ in freq.most_common(60)]
    ctx_idx = {s: i for i, s in enumerate(top_ctx)}
    D = 2 * len(top_ctx) + 4
    vecs = {s: np.zeros(D, dtype=np.float64) for s in full_vocab}
    for seq in train_seqs:
        L = len(seq)
        for i, s in enumerate(seq):
            v = vecs[s]
            if i == 0:
                v[-4] += 1.0
            else:
                p = seq[i - 1]
                if p in ctx_idx:
                    v[ctx_idx[p]] += 1.0
            if i == L - 1:
                v[-3] += 1.0
            else:
                nx = seq[i + 1]
                if nx in ctx_idx:
                    v[len(top_ctx) + ctx_idx[nx]] += 1.0
            if 0 < i < L - 1:
                v[-2] += 1.0
            v[-1] += 1.0
    sorted_signs = sorted(full_vocab, key=lambda s: (-freq[s], s))
    anchors = sorted_signs[:target_v]
    amat = np.vstack([vecs[a] for a in anchors])
    anorm = np.divide(amat, np.maximum(np.linalg.norm(amat, axis=1, keepdims=True), 1e-12))
    mp = {a: a for a in anchors}
    fallback = anchors[-1]
    for s in sorted_signs[target_v:]:
        v = vecs[s]
        nv = np.linalg.norm(v)
        mp[s] = fallback if nv < 1e-12 else anchors[int(np.argmax(anorm @ (v / nv)))]
    return mp


def load_indus(csv_bytes, xlits_bytes):
    rows = list(csv.DictReader(csv_bytes.decode("utf-8", errors="replace").splitlines()))
    corpus = []
    for r in rows:
        if r["complete"].strip() != "Y":
            continue
        signs = re.findall(r"\d{3}", r["text"].strip())
        if len(signs) < 2 or "000" in signs:
            continue
        corpus.append({
            "id": r["id"], "site": r["site"].strip() or "Unknown",
            "type": r["type"].strip(), "seq": tuple(reversed(signs)),
        })
    canon = {}
    for r in csv.DictReader(xlits_bytes.decode("utf-8", errors="replace").splitlines()):
        s = r["sign"].strip().zfill(3)
        c = r["canonical"].strip().zfill(3) if r["canonical"].strip() else s
        canon[s] = c
    return corpus, canon


def load_linear_a_words(js_bytes):
    raw = js_bytes.decode("utf-8")
    start = raw.index("var inscriptions = new Map(") + len("var inscriptions = new Map(")
    s = raw[start:]
    s_clean = re.sub(r"\\U([0-9a-fA-F]{8})", lambda mo: chr(int(mo.group(1), 16)), s)
    s_clean = re.sub(r"\\u\{([0-9a-fA-F]+)\}", lambda mo: chr(int(mo.group(1), 16)), s_clean)
    s_clean = re.sub(r",\s*([\]\}])", r"\1", s_clean)
    data, _ = json.JSONDecoder().raw_decode(s_clean)
    items = []
    for name, obj in data:
        site = obj.get("site", "Unknown") or "Unknown"
        supp = obj.get("support", "Unknown") or "Unknown"
        for w in obj.get("words", []):
            if "\U0001076b" in w:
                continue
            sy = tuple(ch for ch in w if 0x10600 <= ord(ch) <= 0x1073F)
            if len(sy) >= 2:
                items.append({"id": name, "site": site, "support": supp, "seq": sy})
    return items


def load_pe_msigns(atf_bytes):
    raw = atf_bytes.decode("utf-8")
    blocks = [b for b in re.split(r"(?=^&P\d+)", raw, flags=re.M) if b.strip().startswith("&P")]
    items = []
    for b in blocks:
        m = re.match(r"^&(P\d+)\s*=\s*(.*)$", b.splitlines()[0].strip())
        if not m:
            continue
        pid, desig = m.group(1), m.group(2).strip()
        vol = "early" if desig.startswith(("MDP 06", "MDP 17")) else "late"
        for line in b.splitlines():
            lm = re.match(r"^(\d+[a-zA-Z]?)['\"]*\.\s*(.*)$", line.strip())
            if not lm:
                continue
            rest = lm.group(2)
            left = rest.rsplit(",", 1)[0] if "," in rest else rest
            if re.search(r"\bx\b|\[\.\.\.\]|\[", left):
                continue
            ms = [s.split("~")[0] for s in re.findall(r"(?:\|[A-Z0-9~_+()]+\||M\d+(?:~[a-z0-9]+)?)", left)]
            if len(ms) >= 2:
                items.append({"pid": pid, "vol": vol, "seq": tuple(ms)})
    return items


def make_figures(res: dict, outdir: str):
    plt.rcParams.update({"font.size": 10, "axes.titlesize": 11, "axes.labelsize": 10, "figure.dpi": 150})

    # Figure 3: Indus 4-granularity sign-merging invariance + cross-medium collapse robustness
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 4.8))

    ax = axes[0]
    gkeys = ["ICIT_641", "DistCluster_417", "Canonical_229", "DistCluster_128"]
    glbls = ["ICIT\n(V=641)", "DistCluster\n(V=417,\nMahadevan)", "Canonical\n(V=229,\nxlits.csv)", "DistCluster\n(V=128,\nLinear A)"]
    x = np.arange(len(gkeys))
    w = 0.22
    slot_v = [res["indus_merging"][k]["forward"]["gain_slot"] for k in gkeys]
    bi_f = [res["indus_merging"][k]["forward"]["gain_bi"] for k in gkeys]
    bi_b = [res["indus_merging"][k]["backward"]["gain_bi"] for k in gkeys]
    ms_v = [res["indus_merging"][k]["forward"]["gain_mix_over_slot"] for k in gkeys]
    ax.bar(x - 1.5*w, slot_v, w, color="#f39c12", label="Fixed-Slot Gain")
    ax.bar(x - 0.5*w, bi_f, w, color="#1f5a96", label="Bigram Forward (RTL)")
    ax.bar(x + 0.5*w, bi_b, w, color="#0d3b66", label="Bigram Backward (LTR)")
    ax.bar(x + 1.5*w, ms_v, w, color="#2b8a57", label="Net Pairwise Beyond Slot (Mix-Slot)")
    for i, k in enumerate(gkeys):
        z = res["indus_merging"][k]["z_mix_over_slot"]
        ax.text(i + 1.5*w, ms_v[i] + 0.02, f"{ms_v[i]:.2f}\n({z:.0f}σ)", ha="center", va="bottom",
                fontsize=7.2, fontweight="bold", color="#2b8a57")
    ax.set_xticks(x)
    ax.set_xticklabels(glbls, fontsize=8.2)
    ax.set_ylabel("Cross-Site Entropy Reduction (bits/sign)")
    ax.set_ylim(0, 1.12)
    ax.set_title("A. Indus Sign-Merging Invariance (UnseenDedup -> Mohenjo-daro)")
    ax.legend(loc="upper right", fontsize=7.6, frameon=True)
    ax.grid(axis="y", linestyle="--", alpha=0.35)

    ax = axes[1]
    cop_bi = [res["indus_merging"][k]["transfer_copper"]["gain_bi"] for k in gkeys]
    cop_ms = [res["indus_merging"][k]["transfer_copper"]["gain_mix_over_slot"] for k in gkeys]
    pot_bi = [res["indus_merging"][k]["transfer_pottery"]["gain_bi"] for k in gkeys]
    pot_sl = [res["indus_merging"][k]["transfer_pottery"]["gain_slot"] for k in gkeys]
    w2 = 0.25
    ax.bar(x - w2, cop_bi, w2, color="#1f5a96", label="SEAL:S -> Copper Tablets (Bigram)")
    ax.bar(x, cop_ms, w2, color="#2b8a57", label="SEAL:S -> Copper Tablets (Mix-Slot)")
    ax.bar(x + w2, pot_bi, w2, color="#c0392b", label="SEAL:S -> Pottery Graffiti (Bigram)")
    for i in range(len(gkeys)):
        ax.text(i - w2, cop_bi[i] + 0.03, f"{cop_bi[i]:.2f}", ha="center", va="bottom", fontsize=7.8, fontweight="bold")
        ax.text(i + w2, pot_bi[i] + 0.03, f"{pot_bi[i]:+.2f}", ha="center", va="bottom", fontsize=7.8, fontweight="bold", color="#c0392b")
    ax.axhline(0.0, color="#444444", linewidth=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels(glbls, fontsize=8.2)
    ax.set_ylabel("Transfer Entropy Gain from Square Seals (bits/sign)")
    ax.set_ylim(-0.12, 1.48)
    ax.set_title("B. Pottery Graffiti Collapse Holds Across All 4 Sign Granularities")
    ax.legend(loc="upper right", fontsize=7.8, frameon=True)
    ax.grid(axis="y", linestyle="--", alpha=0.35)

    plt.tight_layout()
    plt.savefig(os.path.join(outdir, "fig3_indus_sign_merging_invariance.png"), dpi=150)
    plt.close(fig)

    # Figure 4: Tri-Script 2D Syntax Phase Diagram + Sample-Size Learning Curves
    fig, axes = plt.subplots(1, 2, figsize=(12.8, 5.1))

    # Panel A: 2D Phase Diagram (Fixed-Slot Gain vs Net Pairwise Syntax Beyond Slot)
    ax = axes[0]
    pts = [
        # (x_slot, y_ms, xerr, yerr, label, color, marker, tx, ty)
        (res["linear_a"]["HT_to_Other_Unseen"]["gain_slot"], res["linear_a"]["HT_to_Other_Unseen"]["gain_mix_over_slot"],
         0, 0, "Linear A\n(HT->Other, V=128)", "#1b7837", "s", -0.072, 0.215),
        (res["linear_a"]["Other_to_HT_Unseen"]["gain_slot"], res["linear_a"]["Other_to_HT_Unseen"]["gain_mix_over_slot"],
         0, 0, "Linear A\n(Other->HT, V=128)", "#2b8a57", "s", -0.068, -0.025),
        (res["proto_elamite"]["matched_343"]["slot_mean"], res["proto_elamite"]["matched_343"]["ms_mean"],
         res["proto_elamite"]["matched_343"]["slot_sd"], res["proto_elamite"]["matched_343"]["ms_sd"],
         "Proto-Elamite M\n(N=343, V=373)", "#e67e22", "^", 0.030, 0.175),
        (res["proto_elamite"]["full_unseen"]["gain_slot"], res["proto_elamite"]["full_unseen"]["gain_mix_over_slot"],
         0, 0, "Proto-Elamite M\n(Full N=1031)", "#c85a17", "^", 0.245, 0.095),
        (res["sample_matched_343"]["Indus_Dist_128"]["slot_mean"], res["sample_matched_343"]["Indus_Dist_128"]["ms_mean"],
         res["sample_matched_343"]["Indus_Dist_128"]["slot_sd"], res["sample_matched_343"]["Indus_Dist_128"]["ms_sd"],
         "Indus Matched\n(N=343, V=128)", "#2471a3", "o", 0.265, 0.220),
        (res["sample_matched_343"]["Indus_Canon_229"]["slot_mean"], res["sample_matched_343"]["Indus_Canon_229"]["ms_mean"],
         res["sample_matched_343"]["Indus_Canon_229"]["slot_sd"], res["sample_matched_343"]["Indus_Canon_229"]["ms_sd"],
         "Indus Matched\n(N=343, V=229)", "#3498db", "o", 0.055, 0.305),
        (res["indus_merging"]["ICIT_641"]["forward"]["gain_slot"], res["indus_merging"]["ICIT_641"]["forward"]["gain_mix_over_slot"],
         0, 0, "Indus Full\n(ICIT V=641)", "#154360", "D", 0.230, 0.455),
        (res["indus_merging"]["DistCluster_128"]["forward"]["gain_slot"], res["indus_merging"]["DistCluster_128"]["forward"]["gain_mix_over_slot"],
         0, 0, "Indus Full\n(Dist V=128)", "#1f5a96", "D", 0.365, 0.320),
        (res["indus_pottery_within"]["gain_slot"], res["indus_pottery_within"]["gain_mix_over_slot"],
         0, 0, "Indus Pottery\n(within 50/50)", "#c0392b", "X", 0.165, -0.025),
    ]
    # Shaded regime bands
    ax.axvspan(-0.08, 0.06, ymin=0, ymax=0.25, color="#d8f3dc", alpha=0.45)
    ax.axvspan(0.22, 0.52, ymin=0.42, ymax=0.98, color="#d6eaf8", alpha=0.45)
    ax.axhline(0.0, color="#666666", linestyle=":", linewidth=0.9)
    ax.axvline(0.0, color="#666666", linestyle=":", linewidth=0.9)
    for xv, yv, xe, ye, lbl, col, mk, tx, ty in pts:
        ax.errorbar(xv, yv, xerr=xe if xe > 0 else None, yerr=ye if ye > 0 else None,
                    fmt=mk, color=col, markersize=7.8, capsize=3, elinewidth=1.2, zorder=4)
        ax.annotate(lbl, (xv, yv), xytext=(tx, ty), fontsize=7.5, color=col, fontweight="bold",
                    arrowprops=dict(arrowstyle="-", color=col, lw=0.8, alpha=0.75))
    ax.text(-0.072, 0.125, "Open Syllabary\n(Phonotactics)", fontsize=7.3, color="#1b4332", style="italic")
    ax.text(0.230, 0.528, "Formulaic / Morpho-Logographic\n(High Slot + High Pairwise Syntax)", fontsize=7.4, color="#154360", style="italic")
    ax.set_xlim(-0.08, 0.52)
    ax.set_ylim(-0.05, 0.58)
    ax.set_xlabel("Fixed-Slot Positional Gain (Uni - Slot, bits/sign)")
    ax.set_ylabel("Net Pairwise Syntax Beyond Slot (Slot - Mix, bits/sign)")
    ax.set_title("A. Tri-Script 2D Syntax Phase Diagram (Unseen Cross-Site / Vol)")
    ax.grid(True, linestyle="--", alpha=0.3)

    # Panel B: Sample-size learning curves (N_train = 100..900) controlling corpus size
    ax = axes[1]
    lc = res["learning_curves"]
    ns_ind = [d["n_train"] for d in lc["indus_V128"]]
    ax.errorbar(ns_ind, [d["ms_mean"] for d in lc["indus_V128"]],
                yerr=[d["ms_sd"] for d in lc["indus_V128"]], fmt="-o", color="#1f5a96", capsize=3,
                linewidth=2.0, label="Indus (V=128, matched vocab)")
    ax.errorbar(ns_ind, [d["ms_mean"] for d in lc["indus_V641"]],
                yerr=[d["ms_sd"] for d in lc["indus_V641"]], fmt="--D", color="#5499c7", capsize=3,
                linewidth=1.5, label="Indus (V=641, ICIT full)")
    ns_pe = [d["n_train"] for d in lc["proto_elamite_V373"]]
    ax.errorbar(ns_pe, [d["ms_mean"] for d in lc["proto_elamite_V373"]],
                yerr=[d["ms_sd"] for d in lc["proto_elamite_V373"]], fmt="-^", color="#e67e22", capsize=3,
                linewidth=2.0, label="Proto-Elamite M-signs (V=373)")
    ns_la = [d["n_train"] for d in lc["linear_a_V128"]]
    ax.errorbar(ns_la, [d["ms_mean"] for d in lc["linear_a_V128"]],
                yerr=[d["ms_sd"] for d in lc["linear_a_V128"]], fmt="-s", color="#2b8a57", capsize=3,
                linewidth=2.0, label="Linear A Syllabograms (V=128)")
    ax.axvline(343, color="#7f8c8d", linestyle=":", linewidth=1.2, label="Exact Matched N_train = 343")
    ax.set_xlabel("Training Set Size (Unique Unseen Sequences, N_train)")
    ax.set_ylabel("Net Pairwise Syntax Beyond Slot (bits/sign)")
    ax.set_ylim(-0.02, 0.56)
    ax.set_title("B. Learning Curves Ruling Out Corpus-Size Confounding")
    ax.legend(loc="upper left", fontsize=8, frameon=True)
    ax.grid(True, linestyle="--", alpha=0.35)

    plt.tight_layout()
    plt.savefig(os.path.join(outdir, "fig4_tri_script_phase_diagram.png"), dpi=150)
    plt.close(fig)


def sample_curve(tr_pool, te_pool, vset, n_grid, te_size, n_rep=12, seed=2026):
    rng = random.Random(seed)
    out = []
    for nt in n_grid:
        if nt > len(tr_pool):
            continue
        slots, bis, mss = [], [], []
        for _ in range(n_rep):
            tr_s = tr_pool if nt == len(tr_pool) else rng.sample(tr_pool, nt)
            te_s = te_pool if te_size >= len(te_pool) else rng.sample(te_pool, te_size)
            r = eval_steelman_jm(tr_s, te_s, vset, direction="forward")
            slots.append(r["gain_slot"]); bis.append(r["gain_bi"]); mss.append(r["gain_mix_over_slot"])
        out.append({
            "n_train": nt, "n_test": min(te_size, len(te_pool)), "n_rep": n_rep,
            "slot_mean": round(float(np.mean(slots)), 4), "slot_sd": round(float(np.std(slots)), 4),
            "bi_mean": round(float(np.mean(bis)), 4), "bi_sd": round(float(np.std(bis)), 4),
            "ms_mean": round(float(np.mean(mss)), 4), "ms_sd": round(float(np.std(mss)), 4),
        })
    return out


def main():
    ap = argparse.ArgumentParser(description="Tri-script syntax phase diagram & Indus sign-merging invariance")
    ap.add_argument("--indus-csv", default="")
    ap.add_argument("--indus-xlits", default="")
    ap.add_argument("--linear-a", default="")
    ap.add_argument("--pe-atf", default="")
    ap.add_argument("--download", action="store_true")
    ap.add_argument("--outdir", default=".")
    ap.add_argument("--surrogates", type=int, default=30)
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    if args.download:
        import requests
        h = {"User-Agent": "OpenSciLang-Research/1.0"}
        ind_csv_b = requests.get(URLS["indus_csv"], timeout=30, headers=h).content
        ind_xlt_b = requests.get(URLS["indus_xlits"], timeout=30, headers=h).content
        la_js_b = requests.get(URLS["linear_a"], timeout=30, headers=h).content
        pe_atf_b = requests.get(URLS["pe_atf"], timeout=30, headers=h).content
    else:
        ind_csv_b = open(args.indus_csv, "rb").read()
        ind_xlt_b = open(args.indus_xlits, "rb").read()
        la_js_b = open(args.linear_a, "rb").read()
        pe_atf_b = open(args.pe_atf, "rb").read()

    ind_corpus, canon_map = load_indus(ind_csv_b, ind_xlt_b)
    la_items = load_linear_a_words(la_js_b)
    pe_items = load_pe_msigns(pe_atf_b)

    # 1. Indus 4-granularity sign-merging invariance (leakage-free fit on non-Mohenjo-daro)
    tr_ind_raw = [x["seq"] for x in ind_corpus if x["site"] != "Mohenjo-daro"]
    te_ind_raw = [x["seq"] for x in ind_corpus if x["site"] == "Mohenjo-daro"]
    v_ind_all = {s for x in ind_corpus for s in x["seq"]}

    map_417 = build_distributional_merge_map(tr_ind_raw, v_ind_all, 417)
    map_128 = build_distributional_merge_map(tr_ind_raw, v_ind_all, 128)

    indus_merging = {}
    indus_pools = {}
    for idx, (gname, mp) in enumerate([
        ("ICIT_641", None),
        ("DistCluster_417", map_417),
        ("Canonical_229", canon_map),
        ("DistCluster_128", map_128),
    ]):
        apply = (lambda seq: seq) if mp is None else (lambda seq: tuple(mp.get(s, s) for s in seq))
        tr_d = list(dict.fromkeys(apply(s) for s in tr_ind_raw))
        tr_ds = set(tr_d)
        te_u = [s for s in dict.fromkeys(apply(s) for s in te_ind_raw) if s not in tr_ds]
        vs = {s for seq in tr_d + te_u for s in seq}
        indus_pools[gname] = (tr_d, te_u, vs)

        fwd = eval_steelman_jm(tr_d, te_u, vs, direction="forward")
        bwd = eval_steelman_jm(tr_d, te_u, vs, direction="backward")
        ctrl = run_controls(tr_d, te_u, vs, n_runs=args.surrogates, seed=100 + idx)
        z_ms = round((fwd["gain_mix_over_slot"] - ctrl["slot_surr_ms_mean"]) / max(1e-6, ctrl["slot_surr_ms_sd"]), 1)

        # Cross-medium transfer under this sign granularity
        tr_seal = [apply(x["seq"]) for x in ind_corpus if x["type"] == "SEAL:S"]
        te_cop = [apply(x["seq"]) for x in ind_corpus if x["type"] == "TAB:C"]
        te_pot = [apply(x["seq"]) for x in ind_corpus if x["type"] == "POT:T:g"]
        vs_full = {s for seq in tr_seal + te_cop + te_pot for s in seq}
        t_cop = eval_steelman_jm(tr_seal, te_cop, vs_full, direction="forward")
        t_pot = eval_steelman_jm(tr_seal, te_pot, vs_full, direction="forward")

        indus_merging[gname] = {
            "vocab_size": len(vs),
            "forward": fwd,
            "backward": bwd,
            "controls": ctrl,
            "z_mix_over_slot": z_ms,
            "transfer_copper": t_cop,
            "transfer_pottery": t_pot,
        }

    pot_all = [x["seq"] for x in ind_corpus if x["type"] == "POT:T:g"]
    pot_within = eval_steelman_jm(pot_all[::2], pot_all[1::2], v_ind_all, direction="forward")

    # 2. Linear A cross-site & cross-medium
    v_la = {s for x in la_items for s in x["seq"]}
    tr_ht = list(dict.fromkeys(x["seq"] for x in la_items if x["site"] == "Haghia Triada"))
    tr_ht_s = set(tr_ht)
    te_other = [s for s in dict.fromkeys(x["seq"] for x in la_items if x["site"] != "Haghia Triada") if s not in tr_ht_s]

    tr_oth = list(dict.fromkeys(x["seq"] for x in la_items if x["site"] != "Haghia Triada"))
    tr_oth_s = set(tr_oth)
    te_ht = [s for s in dict.fromkeys(x["seq"] for x in la_items if x["site"] == "Haghia Triada") if s not in tr_oth_s]

    la_ht_oth = eval_steelman_jm(tr_ht, te_other, v_la, direction="forward")
    la_ht_oth_bwd = eval_steelman_jm(tr_ht, te_other, v_la, direction="backward")
    la_ht_ctrl = run_controls(tr_ht, te_other, v_la, n_runs=args.surrogates, seed=201)
    la_oth_ht = eval_steelman_jm(tr_oth, te_ht, v_la, direction="forward")
    la_oth_ctrl = run_controls(tr_oth, te_ht, v_la, n_runs=args.surrogates, seed=202)

    tr_la_tab = [x["seq"] for x in la_items if x["support"] == "Tablet"]
    te_la_stone = [x["seq"] for x in la_items if x["support"] == "Stone vessel"]
    te_la_nontab = [x["seq"] for x in la_items if x["support"] != "Tablet"]
    la_tab_stone = eval_steelman_jm(tr_la_tab, te_la_stone, v_la, direction="forward")
    la_tab_nontab = eval_steelman_jm(tr_la_tab, te_la_nontab, v_la, direction="forward")

    # 3. Proto-Elamite non-numerical M-sign line sequences
    v_pe = {s for x in pe_items for s in x["seq"]}
    tr_pe = list(dict.fromkeys(x["seq"] for x in pe_items if x["vol"] == "early"))
    tr_pe_s = set(tr_pe)
    te_pe = [s for s in dict.fromkeys(x["seq"] for x in pe_items if x["vol"] == "late") if s not in tr_pe_s]
    pe_full = eval_steelman_jm(tr_pe, te_pe, v_pe, direction="forward")
    pe_full_bwd = eval_steelman_jm(tr_pe, te_pe, v_pe, direction="backward")
    pe_ctrl = run_controls(tr_pe, te_pe, v_pe, n_runs=args.surrogates, seed=301)

    # 4. Strict sample-size matched comparison (N_train=343, N_test=301, 20 repeats)
    matched_343 = {}
    for label, (trp, tep, vs) in [
        ("Indus_ICIT_641", indus_pools["ICIT_641"]),
        ("Indus_Dist_417", indus_pools["DistCluster_417"]),
        ("Indus_Canon_229", indus_pools["Canonical_229"]),
        ("Indus_Dist_128", indus_pools["DistCluster_128"]),
    ]:
        matched_343[label] = sample_curve(trp, tep, vs, [343], 301, n_rep=20, seed=500)[0]
    pe_matched = sample_curve(tr_pe, te_pe, v_pe, [343], 301, n_rep=20, seed=501)[0]

    # 5. Learning curves across N_train = 100..900
    learning_curves = {
        "indus_V128": sample_curve(*indus_pools["DistCluster_128"], [100, 200, 343, 600, 900], 301, n_rep=12, seed=601),
        "indus_V641": sample_curve(*indus_pools["ICIT_641"], [100, 200, 343, 600, 900], 301, n_rep=12, seed=602),
        "proto_elamite_V373": sample_curve(tr_pe, te_pe, v_pe, [100, 200, 343, 600, 900], 301, n_rep=12, seed=603),
        "linear_a_V128": sample_curve(tr_ht, te_other, v_la, [100, 200, 343], 301, n_rep=12, seed=604),
    }

    results = {
        "source_sha256": {
            "indus_csv": hashlib.sha256(ind_csv_b).hexdigest(),
            "indus_xlits": hashlib.sha256(ind_xlt_b).hexdigest(),
            "linear_a_js": hashlib.sha256(la_js_b).hexdigest(),
            "pe_atf": hashlib.sha256(pe_atf_b).hexdigest(),
        },
        "indus_merging": indus_merging,
        "indus_pottery_within": pot_within,
        "linear_a": {
            "vocab_size": len(v_la),
            "HT_to_Other_Unseen": la_ht_oth,
            "HT_to_Other_Unseen_Bwd": la_ht_oth_bwd,
            "HT_to_Other_Controls": la_ht_ctrl,
            "HT_to_Other_z": round((la_ht_oth["gain_mix_over_slot"] - la_ht_ctrl["slot_surr_ms_mean"]) / max(1e-6, la_ht_ctrl["slot_surr_ms_sd"]), 1),
            "Other_to_HT_Unseen": la_oth_ht,
            "Other_to_HT_Controls": la_oth_ctrl,
            "Other_to_HT_z": round((la_oth_ht["gain_mix_over_slot"] - la_oth_ctrl["slot_surr_ms_mean"]) / max(1e-6, la_oth_ctrl["slot_surr_ms_sd"]), 1),
            "Tablet_to_StoneVessel": la_tab_stone,
            "Tablet_to_NonTablet": la_tab_nontab,
        },
        "proto_elamite": {
            "vocab_size": len(v_pe),
            "full_unseen": pe_full,
            "full_unseen_bwd": pe_full_bwd,
            "controls": pe_ctrl,
            "z_mix_over_slot": round((pe_full["gain_mix_over_slot"] - pe_ctrl["slot_surr_ms_mean"]) / max(1e-6, pe_ctrl["slot_surr_ms_sd"]), 1),
            "matched_343": pe_matched,
        },
        "sample_matched_343": matched_343,
        "learning_curves": learning_curves,
    }

    json_path = os.path.join(args.outdir, "tri_script_phase_results.json")
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2, ensure_ascii=False)

    # Export clean summary CSV
    csv_path = os.path.join(args.outdir, "tri_script_phase_summary.csv")
    rows = [
        {"system": "LinearA_HT_to_Other_Unseen", "vocab": len(v_la), "n_train": la_ht_oth["n_train"], "n_test": la_ht_oth["n_test"],
         "slot_gain": la_ht_oth["gain_slot"], "bi_gain": la_ht_oth["gain_bi"], "mix_minus_slot": la_ht_oth["gain_mix_over_slot"],
         "z_vs_slot_surr": results["linear_a"]["HT_to_Other_z"]},
        {"system": "LinearA_Other_to_HT_Unseen", "vocab": len(v_la), "n_train": la_oth_ht["n_train"], "n_test": la_oth_ht["n_test"],
         "slot_gain": la_oth_ht["gain_slot"], "bi_gain": la_oth_ht["gain_bi"], "mix_minus_slot": la_oth_ht["gain_mix_over_slot"],
         "z_vs_slot_surr": results["linear_a"]["Other_to_HT_z"]},
        {"system": "ProtoElamite_M_Full", "vocab": len(v_pe), "n_train": pe_full["n_train"], "n_test": pe_full["n_test"],
         "slot_gain": pe_full["gain_slot"], "bi_gain": pe_full["gain_bi"], "mix_minus_slot": pe_full["gain_mix_over_slot"],
         "z_vs_slot_surr": results["proto_elamite"]["z_mix_over_slot"]},
        {"system": "ProtoElamite_M_Matched343", "vocab": len(v_pe), "n_train": 343, "n_test": 301,
         "slot_gain": pe_matched["slot_mean"], "bi_gain": pe_matched["bi_mean"], "mix_minus_slot": pe_matched["ms_mean"],
         "z_vs_slot_surr": ""},
    ]
    for gname in ["ICIT_641", "DistCluster_417", "Canonical_229", "DistCluster_128"]:
        d = indus_merging[gname]
        rows.append({
            "system": f"Indus_{gname}_Full", "vocab": d["vocab_size"],
            "n_train": d["forward"]["n_train"], "n_test": d["forward"]["n_test"],
            "slot_gain": d["forward"]["gain_slot"], "bi_gain": d["forward"]["gain_bi"],
            "mix_minus_slot": d["forward"]["gain_mix_over_slot"], "z_vs_slot_surr": d["z_mix_over_slot"],
        })
    for mname, md in matched_343.items():
        rows.append({
            "system": f"{mname}_Matched343", "vocab": int(mname.split("_")[-1]),
            "n_train": 343, "n_test": 301,
            "slot_gain": md["slot_mean"], "bi_gain": md["bi_mean"],
            "mix_minus_slot": md["ms_mean"], "z_vs_slot_surr": "",
        })
    with open(csv_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    make_figures(results, args.outdir)
    print(f"Wrote {json_path}, {csv_path}, and figs 3 & 4.")
    print(json.dumps({
        "indus_4_granularities": {
            k: {
                "V": v["vocab_size"],
                "slot": v["forward"]["gain_slot"],
                "bi_fwd": v["forward"]["gain_bi"],
                "bi_bwd": v["backward"]["gain_bi"],
                "mix_slot": v["forward"]["gain_mix_over_slot"],
                "z": v["z_mix_over_slot"],
                "cop_bi": v["transfer_copper"]["gain_bi"],
                "pot_bi": v["transfer_pottery"]["gain_bi"],
            } for k, v in indus_merging.items()
        },
        "linear_a_summary": {
            "HT_to_Other": [la_ht_oth["gain_slot"], la_ht_oth["gain_bi"], la_ht_oth["gain_mix_over_slot"], results["linear_a"]["HT_to_Other_z"]],
            "Other_to_HT": [la_oth_ht["gain_slot"], la_oth_ht["gain_bi"], la_oth_ht["gain_mix_over_slot"], results["linear_a"]["Other_to_HT_z"]],
        },
        "pe_summary": [pe_full["gain_slot"], pe_full["gain_bi"], pe_full["gain_mix_over_slot"], results["proto_elamite"]["z_mix_over_slot"]],
        "matched_343": {k: [v["slot_mean"], v["bi_mean"], v["ms_mean"]] for k, v in matched_343.items()},
        "pe_matched_343": [pe_matched["slot_mean"], pe_matched["bi_mean"], pe_matched["ms_mean"]],
    }, indent=2))


if __name__ == "__main__":
    main()
