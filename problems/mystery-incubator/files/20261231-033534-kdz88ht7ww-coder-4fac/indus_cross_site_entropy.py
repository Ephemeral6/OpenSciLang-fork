#!/usr/bin/env python3
"""
Indus Valley Script Cross-Site Conditional Entropy & Transition Benchmark
=========================================================================
Reproducible site-grouped train/held-out evaluation of sequential predictability
in the Indus Valley Script corpus (field-cady/indus_valley_script_corpus),
with two strict negative controls:
  Control 1: Frequency- & length-preserving random token permutation
  Control 2: Fixed-slot positional template (both steelmanned hierarchical
             Jelinek-Mercer slot model on real data AND slot-preserving
             surrogate corpus shuffling within each (pos, length) slot)

Data source:
  https://raw.githubusercontent.com/field-cady/indus_valley_script_corpus/main/inscriptions.csv
License:
  MIT License (Copyright (c) 2024 Michael Carlson; upstream ICIT/Lipi compilation).

Usage:
  python indus_cross_site_entropy.py --input inscriptions.csv --outdir .
  python indus_cross_site_entropy.py --download --outdir .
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


INDUS_CSV_URL = (
    "https://raw.githubusercontent.com/field-cady/"
    "indus_valley_script_corpus/main/inscriptions.csv"
)


def load_corpus(csv_bytes: bytes):
    text = csv_bytes.decode("utf-8", errors="replace")
    rows = list(csv.DictReader(text.splitlines()))
    corpus = []
    for r in rows:
        if r["complete"].strip() != "Y":
            continue
        signs_raw = re.findall(r"\d{3}", r["text"].strip())
        if len(signs_raw) < 2 or "000" in signs_raw:
            continue
        site = r["site"].strip() or "Unknown"
        art_type = r["type"].strip()
        # Reverse raw string into chronological reading order (terminal jar sign 740 at end)
        seq_read = tuple(reversed(signs_raw))
        corpus.append({"id": r["id"], "site": site, "type": art_type, "seq": seq_read})
    return len(rows), corpus


def eval_steelman_jm(train_seqs, test_seqs, vocab_set, direction="forward"):
    """
    Fair Jelinek-Mercer interpolated language models with smoothing weights
    tuned strictly on an internal 80/20 split of `train_seqs` (zero test leakage).
    """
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
        tri = collections.defaultdict(collections.Counter)
        tri_tot = collections.Counter()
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
                p2 = "<BOS2>" if i == 0 else ("<BOS>" if i == 1 else seq[i - 2])
                bi[p1][s] += 1
                bi_tot[p1] += 1
                tri[(p2, p1)][s] += 1
                tri_tot[(p2, p1)] += 1
                k3 = "FIRST" if i == 0 else ("LAST" if i == L - 1 else "MID")
                k5 = ("FIRST" if i == 0 else
                      ("LAST" if i == L - 1 else
                       ("SECOND" if i == 1 else ("PENULT" if i == L - 2 else "MID"))))
                ke = (i, min(L, 8))
                s3[k3][s] += 1
                s3_tot[k3] += 1
                s5[k5][s] += 1
                s5_tot[k5] += 1
                se[ke][s] += 1
                se_tot[ke] += 1
        return uni, tot, bi, bi_tot, tri, tri_tot, s3, s3_tot, s5, s5_tot, se, se_tot

    def eval_slot_only(cnts, seqs, a_u, we, w5, w3):
        uni, tot, _, _, _, _, s3, s3t, s5, s5t, se, setot = cnts
        wu = 1.0 - we - w5 - w3
        ce = 0.0
        n = 0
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
                ce += -math.log2(ps)
                n += 1
        return ce / n

    def eval_full(cnts, seqs, a_u, slot_w, wb, wt, wm):
        uni, tot, bi, bit, tri, trit, s3, s3t, s5, s5t, se, setot = cnts
        we, w5, w3 = slot_w
        wu = 1.0 - we - w5 - w3
        ce = collections.defaultdict(float)
        ce1 = collections.defaultdict(float)
        acc = collections.Counter()
        n = n1 = 0
        top1_u = uni.most_common(1)[0][0]
        top5_u = [k for k, _ in uni.most_common(5)]
        bi_t5 = {}
        slot_t1 = {}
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
                p2 = "<BOS2>" if i == 0 else ("<BOS>" if i == 1 else seq[i - 2])
                pb_mle = bi[p1][s] / bit[p1] if bit[p1] else pu
                pb = wb * pb_mle + (1.0 - wb) * pu
                pt_mle = tri[(p2, p1)][s] / trit[(p2, p1)] if trit[(p2, p1)] else pb
                pt = wt * pt_mle + (1.0 - wt) * pb
                pm = wm * pb + (1.0 - wm) * ps

                for k, p in [("uni", pu), ("slot", ps), ("bi", pb), ("tri", pt), ("mix", pm)]:
                    v = -math.log2(p)
                    ce[k] += v
                    if i >= 1:
                        ce1[k] += v
                n += 1
                if i >= 1:
                    n1 += 1
                if s == top1_u:
                    acc["uni_t1"] += 1
                if p1 not in bi_t5:
                    cands = [k for k, _ in bi[p1].most_common(5)]
                    for u in top5_u:
                        if u not in cands:
                            cands.append(u)
                    bi_t5[p1] = cands[:5]
                if s == bi_t5[p1][0]:
                    acc["bi_t1"] += 1
                if s in bi_t5[p1]:
                    acc["bi_t5"] += 1
                if ke not in slot_t1:
                    cand_s = set(list(se[ke].keys())[:5] + list(s5[k5].keys())[:5] + [top1_u])
                    slot_t1[ke] = max(
                        cand_s,
                        key=lambda x: (
                            we * (se[ke][x] / setot[ke] if setot[ke] else 0)
                            + w5 * (s5[k5][x] / s5t[k5] if s5t[k5] else 0)
                            + w3 * (s3[k3][x] / s3t[k3] if s3t[k3] else 0)
                        ),
                    )
                if s == slot_t1[ke]:
                    acc["slot_t1"] += 1
        return {
            "n_train": len(tr_all),
            "n_test": len(te_all),
            "n_tokens": n,
            "n_internal_tokens": n1,
            "H_uni": round(ce["uni"] / n, 4),
            "H_slot": round(ce["slot"] / n, 4),
            "H_bi": round(ce["bi"] / n, 4),
            "H_tri": round(ce["tri"] / n, 4),
            "H_mix": round(ce["mix"] / n, 4),
            "gain_slot_over_uni": round((ce["uni"] - ce["slot"]) / n, 4),
            "gain_bi_over_uni": round((ce["uni"] - ce["bi"]) / n, 4),
            "gain_bi_over_slot": round((ce["slot"] - ce["bi"]) / n, 4),
            "gain_mix_over_slot": round((ce["slot"] - ce["mix"]) / n, 4),
            "gain_tri_over_bi": round((ce["bi"] - ce["tri"]) / n, 4),
            "i1_gain_slot_over_uni": round((ce1["uni"] - ce1["slot"]) / n1, 4),
            "i1_gain_bi_over_uni": round((ce1["uni"] - ce1["bi"]) / n1, 4),
            "i1_gain_mix_over_slot": round((ce1["slot"] - ce1["mix"]) / n1, 4),
            "top1_uni": round(acc["uni_t1"] / n, 4),
            "top1_slot": round(acc["slot_t1"] / n, 4),
            "top1_bi": round(acc["bi_t1"] / n, 4),
            "top5_bi": round(acc["bi_t5"] / n, 4),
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
    best_wb = min(
        [0.2, 0.4, 0.5, 0.6, 0.7, 0.8, 0.85],
        key=lambda wb: eval_full(c_tr, va_sub, best_a, best_sw, wb, 0.0, 0.5)["H_bi"],
    )
    best_wt = min(
        [0.0, 0.1, 0.2, 0.3, 0.5],
        key=lambda wt: eval_full(c_tr, va_sub, best_a, best_sw, best_wb, wt, 0.5)["H_tri"],
    )
    best_wm = min(
        [0.2, 0.4, 0.5, 0.6, 0.7, 0.8],
        key=lambda wm: eval_full(c_tr, va_sub, best_a, best_sw, best_wb, best_wt, wm)["H_mix"],
    )

    c_full = count_all(tr_all)
    return eval_full(c_full, te_all, best_a, best_sw, best_wb, best_wt, best_wm)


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


def run_surrogate_controls(tr, te, vocab_set, n_runs=50, seed=42):
    rng = random.Random(seed)
    perm_bi, slot_bi, slot_ms = [], [], []
    for _ in range(n_runs):
        cp = eval_steelman_jm(make_perm(tr, rng), make_perm(te, rng), vocab_set)
        perm_bi.append(cp["gain_bi_over_uni"])
        cs = eval_steelman_jm(make_slot_surr(tr, rng), make_slot_surr(te, rng), vocab_set)
        slot_bi.append(cs["gain_bi_over_uni"])
        slot_ms.append(cs["gain_mix_over_slot"])
    return {
        "n_runs": n_runs,
        "perm_bi_gain_mean": round(float(np.mean(perm_bi)), 4),
        "perm_bi_gain_sd": round(float(np.std(perm_bi)), 4),
        "perm_bi_gain_max": round(float(max(perm_bi)), 4),
        "slot_surr_bi_gain_mean": round(float(np.mean(slot_bi)), 4),
        "slot_surr_bi_gain_sd": round(float(np.std(slot_bi)), 4),
        "slot_surr_bi_gain_max": round(float(max(slot_bi)), 4),
        "slot_surr_mix_minus_slot_mean": round(float(np.mean(slot_ms)), 4),
        "slot_surr_mix_minus_slot_sd": round(float(np.std(slot_ms)), 4),
        "slot_surr_mix_minus_slot_max": round(float(max(slot_ms)), 4),
    }


def make_figures(results: dict, outdir: str):
    plt.rcParams.update({
        "font.size": 10,
        "axes.titlesize": 11,
        "axes.labelsize": 10,
        "figure.dpi": 160,
    })

    # Figure 3: Cross-site entropy gain vs negative controls + model ladder
    fig, axes = plt.subplots(1, 2, figsize=(12.8, 4.9))

    # Panel A: Cross-site gain decomposition across major splits
    ax = axes[0]
    split_keys = [
        ("LOSO_Mohenjo-daro", "LOSO\nMohenjo-daro"),
        ("LOSO_Harappa", "LOSO\nHarappa"),
        ("LOSO_Lothal", "LOSO\nLothal"),
        ("LOSO_Dholavira", "LOSO\nDholavira"),
        ("LOSO_Chanhu-daro", "LOSO\nChanhu-daro"),
        ("Core_to_75Periph", "Core ->\n75 Periph"),
        ("UnseenDedup_MohD", "Unseen\nMohenjo-daro"),
        ("UnseenDedup_75Per", "Unseen\n75 Periph"),
    ]
    xs = np.arange(len(split_keys))
    slot_g = [results["cross_site"][k]["gain_slot_over_uni"] for k, _ in split_keys]
    bi_g = [results["cross_site"][k]["gain_bi_over_uni"] for k, _ in split_keys]
    mix_g = [results["cross_site"][k]["H_uni"] - results["cross_site"][k]["H_mix"] for k, _ in split_keys]
    w = 0.26
    ax.bar(xs - w, slot_g, w, color="#f39c12", label="Fixed-Slot Template (Ctrl 2)")
    ax.bar(xs, bi_g, w, color="#1f5a96", label="Bigram Markov")
    ax.bar(xs + w, mix_g, w, color="#2b8a57", label="Combined (Slot + Bigram)")
    # Horizontal reference line for Permutation Ctrl 1 mean
    perm_ref = results["surrogate_controls"]["UnseenDedup_MohD"]["perm_bi_gain_mean"]
    ax.axhline(perm_ref, color="#c0392b", linestyle="--", linewidth=1.3,
               label=f"Freq+Len Perm Null ({perm_ref:+.3f})")
    ax.axhline(0.0, color="#444444", linewidth=0.8)
    ax.set_xticks(xs)
    ax.set_xticklabels([lbl for _, lbl in split_keys], fontsize=8)
    ax.set_ylabel("Cross-Site Entropy Reduction vs Unigram (bits/sign)")
    ax.set_title("A. Indus Cross-Site Entropy Gain vs Fixed-Slot & Permutation Controls")
    ax.legend(loc="upper right", fontsize=8, frameon=True)
    ax.grid(axis="y", linestyle="--", alpha=0.35)

    # Panel B: Model Hierarchy Ladder on UnseenDedup_MohD & UnseenDedup_75Per (with surrogate bars)
    ax = axes[1]
    ctrl_splits = [
        ("LOSO_Mohenjo-daro", "LOSO\nMohenjo-daro"),
        ("UnseenDedup_MohD", "Unseen Dedup\nMohenjo-daro"),
        ("UnseenDedup_75Per", "Unseen Dedup\n75 Periph"),
    ]
    x2 = np.arange(len(ctrl_splits))
    real_ms = [results["cross_site"][k]["gain_mix_over_slot"] for k, _ in ctrl_splits]
    surr_ms = [results["surrogate_controls"][k]["slot_surr_mix_minus_slot_mean"] for k, _ in ctrl_splits]
    surr_sd = [results["surrogate_controls"][k]["slot_surr_mix_minus_slot_sd"] for k, _ in ctrl_splits]
    tri_g = [results["cross_site"][k]["gain_tri_over_bi"] for k, _ in ctrl_splits]
    w2 = 0.26
    ax.bar(x2 - w2, real_ms, w2, color="#1f5a96", label="REAL: Net Pairwise Gain (Mix - Slot)")
    ax.bar(x2, surr_ms, w2, yerr=[2 * s for s in surr_sd], capsize=3, color="#d95f5f",
           label="Ctrl 2 Surrogate: Slot-Preserving Shuffle")
    ax.bar(x2 + w2, tri_g, w2, color="#7f8c8d", label="REAL: Trigram Marginal Gain (Bi - Tri)")
    for i, v in enumerate(real_ms):
        ax.text(i - w2, v + 0.02, f"{v:+.3f}", ha="center", va="bottom", fontsize=8.5, fontweight="bold", color="#1f5a96")
    for i, v in enumerate(tri_g):
        va = "bottom" if v >= 0 else "top"
        off = 0.02 if v >= 0 else -0.02
        ax.text(i + w2, v + off, f"{v:+.3f}", ha="center", va=va, fontsize=8, color="#555555")
    ax.axhline(0.0, color="#444444", linewidth=0.8)
    ax.set_xticks(x2)
    ax.set_xticklabels([lbl for _, lbl in ctrl_splits], fontsize=9)
    ax.set_ylabel("Incremental Cross-Entropy Gain (bits/sign)")
    ax.set_ylim(-0.15, 0.85)
    ax.set_title("B. Net Pairwise Syntax Beyond Slot Templates & Bigram Saturation")
    ax.legend(loc="upper right", fontsize=8, frameon=True)
    ax.grid(axis="y", linestyle="--", alpha=0.35)

    plt.tight_layout()
    plt.savefig(os.path.join(outdir, "fig3_indus_cross_site_controls.png"), dpi=160)
    plt.close(fig)

    # Figure 4: Cross-Medium Transfer Collapse on Pottery Graffiti + Strip-740 & Direction Asymmetry
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.7))

    # Panel A: Train on SEAL:S -> Test on other artifact media
    ax = axes[0]
    meds = [
        ("TAB:C", "Copper\nTablets\n(TAB:C)"),
        ("SEAL:R", "Rect.\nSeals\n(SEAL:R)"),
        ("TAB:B", "Moulded\nTablets\n(TAB:B)"),
        ("TAB:I", "Incised\nTablets\n(TAB:I)"),
        ("TAG", "Clay\nTags\n(TAG)"),
        ("POT:T:g", "Pottery\nGraffiti\n(POT:T:g)"),
    ]
    xm = np.arange(len(meds))
    bg_m = [results["cross_medium"][k]["gain_bi_over_uni"] for k, _ in meds]
    sg_m = [results["cross_medium"][k]["gain_slot_over_uni"] for k, _ in meds]
    cols_m = ["#1f5a96" if k != "POT:T:g" else "#c0392b" for k, _ in meds]
    ax.bar(xm - 0.18, bg_m, 0.35, color=cols_m, label="Bigram Gain (vs Unigram)")
    ax.bar(xm + 0.18, sg_m, 0.35, color="#f39c12", alpha=0.85, label="Fixed-Slot Gain (vs Unigram)")
    for i, v in enumerate(bg_m):
        ax.text(i - 0.18, v + 0.03, f"{v:+.2f}", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    ax.axhline(0.0, color="#444444", linewidth=0.8)
    ax.set_xticks(xm)
    ax.set_xticklabels([lbl for _, lbl in meds], fontsize=8.5)
    ax.set_ylabel("Transfer Entropy Gain from Square Seals (bits/sign)")
    ax.set_ylim(-0.42, 1.32)
    ax.set_title("A. Cross-Medium Grammar Transfer (Train = Steatite Square Seals)")
    ax.legend(loc="upper right", fontsize=8.5, frameon=True)
    ax.grid(axis="y", linestyle="--", alpha=0.35)

    # Panel B: Robustness ablations (UnseenDedup->MohD: Forward vs Backward vs Strip-740 vs SEAL:S-only)
    ax = axes[1]
    ab_keys = [
        ("forward_all", "Unseen MohD\nForward (RTL)"),
        ("backward_all", "Unseen MohD\nBackward (LTR)"),
        ("strip_740", "Unseen MohD\nStrip Sign 740"),
        ("seal_only_cross_site", "Square Seals Only\n(Cross-Site H+O->M)"),
    ]
    xa = np.arange(len(ab_keys))
    ab_bi = [results["ablations"][k]["gain_bi_over_uni"] for k, _ in ab_keys]
    ab_ms = [results["ablations"][k]["gain_mix_over_slot"] for k, _ in ab_keys]
    ab_sl = [results["ablations"][k]["gain_slot_over_uni"] for k, _ in ab_keys]
    ax.bar(xa - 0.25, ab_bi, 0.24, color="#1f5a96", label="Total Bigram Gain (Uni - Bi)")
    ax.bar(xa, ab_sl, 0.24, color="#f39c12", label="Fixed-Slot Gain (Uni - Slot)")
    ax.bar(xa + 0.25, ab_ms, 0.24, color="#2b8a57", label="Net Pairwise Beyond Slot (Slot - Mix)")
    for i, (vb, vm) in enumerate(zip(ab_bi, ab_ms)):
        ax.text(i - 0.25, vb + 0.02, f"{vb:.2f}", ha="center", va="bottom", fontsize=8, fontweight="bold")
        ax.text(i + 0.25, vm + 0.02, f"{vm:.2f}", ha="center", va="bottom", fontsize=8, fontweight="bold", color="#2b8a57")
    ax.set_xticks(xa)
    ax.set_xticklabels([lbl for _, lbl in ab_keys], fontsize=8.5)
    ax.set_ylabel("Entropy Reduction (bits/sign)")
    ax.set_ylim(0, 1.15)
    ax.set_title("B. Directional Asymmetry, Sign-740 Ablation & Seal-Only Control")
    ax.legend(loc="upper right", fontsize=8, frameon=True)
    ax.grid(axis="y", linestyle="--", alpha=0.35)

    plt.tight_layout()
    plt.savefig(os.path.join(outdir, "fig4_indus_medium_and_ablations.png"), dpi=160)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description="Indus Valley Script cross-site entropy benchmark")
    ap.add_argument("--input", default="", help="Path to local inscriptions.csv")
    ap.add_argument("--download", action="store_true", help="Download CSV directly from GitHub (timeout=30)")
    ap.add_argument("--outdir", default=".", help="Output directory")
    ap.add_argument("--surrogates", type=int, default=50, help="Monte Carlo surrogate runs per control")
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    if args.download:
        import requests
        r = requests.get(INDUS_CSV_URL, timeout=30, headers={"User-Agent": "OpenSciLang-Research/1.0"})
        r.raise_for_status()
        csv_bytes = r.content
    else:
        with open(args.input, "rb") as f:
            csv_bytes = f.read()

    sha256 = hashlib.sha256(csv_bytes).hexdigest()
    total_rows, corpus = load_corpus(csv_bytes)
    vocab = sorted({s for x in corpus for s in x["seq"]})
    vocab_set = set(vocab)
    site_counts = collections.Counter(x["site"] for x in corpus)

    # Cross-site splits
    split_defs = [
        ("LOSO_Mohenjo-daro", [x["seq"] for x in corpus if x["site"] != "Mohenjo-daro"],
         [x["seq"] for x in corpus if x["site"] == "Mohenjo-daro"]),
        ("LOSO_Harappa", [x["seq"] for x in corpus if x["site"] != "Harappa"],
         [x["seq"] for x in corpus if x["site"] == "Harappa"]),
        ("LOSO_Lothal", [x["seq"] for x in corpus if x["site"] != "Lothal"],
         [x["seq"] for x in corpus if x["site"] == "Lothal"]),
        ("LOSO_Dholavira", [x["seq"] for x in corpus if x["site"] != "Dholavira"],
         [x["seq"] for x in corpus if x["site"] == "Dholavira"]),
        ("LOSO_Kalibangan", [x["seq"] for x in corpus if x["site"] != "Kalibangan"],
         [x["seq"] for x in corpus if x["site"] == "Kalibangan"]),
        ("LOSO_Chanhu-daro", [x["seq"] for x in corpus if x["site"] != "Chanhu-daro"],
         [x["seq"] for x in corpus if x["site"] == "Chanhu-daro"]),
        ("Core_to_75Periph", [x["seq"] for x in corpus if x["site"] in ("Harappa", "Mohenjo-daro")],
         [x["seq"] for x in corpus if x["site"] not in ("Harappa", "Mohenjo-daro")]),
    ]

    # Deduplicated strictly-unseen cross-site splits
    tr_um = list(dict.fromkeys(x["seq"] for x in corpus if x["site"] != "Mohenjo-daro"))
    tr_um_s = set(tr_um)
    te_um = [s for s in dict.fromkeys(x["seq"] for x in corpus if x["site"] == "Mohenjo-daro") if s not in tr_um_s]
    split_defs.append(("UnseenDedup_MohD", tr_um, te_um))

    tr_uh = list(dict.fromkeys(x["seq"] for x in corpus if x["site"] != "Harappa"))
    tr_uh_s = set(tr_uh)
    te_uh = [s for s in dict.fromkeys(x["seq"] for x in corpus if x["site"] == "Harappa") if s not in tr_uh_s]
    split_defs.append(("UnseenDedup_Harap", tr_uh, te_uh))

    tr_up = list(dict.fromkeys(x["seq"] for x in corpus if x["site"] in ("Harappa", "Mohenjo-daro")))
    tr_up_s = set(tr_up)
    te_up = [s for s in dict.fromkeys(x["seq"] for x in corpus if x["site"] not in ("Harappa", "Mohenjo-daro")) if s not in tr_up_s]
    split_defs.append(("UnseenDedup_75Per", tr_up, te_up))

    cross_site_res = {}
    csv_rows = []
    for name, tr, te in split_defs:
        res = eval_steelman_jm(tr, te, vocab_set, direction="forward")
        cross_site_res[name] = res
        csv_rows.append({"split": name, **res})

    # Surrogate negative controls on 3 flagship splits
    surr_res = {}
    for idx, (name, tr, te) in enumerate([
        ("LOSO_Mohenjo-daro", split_defs[0][1], split_defs[0][2]),
        ("UnseenDedup_MohD", tr_um, te_um),
        ("UnseenDedup_75Per", tr_up, te_up),
    ]):
        surr_res[name] = run_surrogate_controls(tr, te, vocab_set, n_runs=args.surrogates, seed=42 + idx)

    # Ablations: forward vs backward, strip 740, SEAL:S-only cross-site
    tr_n740 = [tuple(s for s in seq if s != "740") for seq in tr_um]
    tr_n740 = [s for s in tr_n740 if len(s) >= 2]
    te_n740 = [tuple(s for s in seq if s != "740") for seq in te_um]
    te_n740 = [s for s in te_n740 if len(s) >= 2]
    tr_seals_xs = [x["seq"] for x in corpus if x["type"] == "SEAL:S" and x["site"] != "Mohenjo-daro"]
    te_seals_xs = [x["seq"] for x in corpus if x["type"] == "SEAL:S" and x["site"] == "Mohenjo-daro"]

    ablations = {
        "forward_all": cross_site_res["UnseenDedup_MohD"],
        "backward_all": eval_steelman_jm(tr_um, te_um, vocab_set, direction="backward"),
        "strip_740": eval_steelman_jm(tr_n740, te_n740, vocab_set - {"740"}, direction="forward"),
        "seal_only_cross_site": eval_steelman_jm(tr_seals_xs, te_seals_xs, vocab_set, direction="forward"),
    }

    # Cross-medium transfer from square steatite seals (SEAL:S)
    tr_seals_all = [x["seq"] for x in corpus if x["type"] == "SEAL:S"]
    cross_medium = {}
    for med in ["SEAL:R", "TAB:C", "TAB:B", "TAB:I", "TAG", "POT:T:g"]:
        te_m = [x["seq"] for x in corpus if x["type"] == med]
        cross_medium[med] = eval_steelman_jm(tr_seals_all, te_m, vocab_set, direction="forward")
    pot_all = [x["seq"] for x in corpus if x["type"] == "POT:T:g"]
    cross_medium["POT_within_50_50"] = eval_steelman_jm(pot_all[::2], pot_all[1::2], vocab_set, direction="forward")

    # Save CSV
    csv_path = os.path.join(args.outdir, "indus_cross_site_summary.csv")
    with open(csv_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(csv_rows[0].keys()))
        w.writeheader()
        w.writerows(csv_rows)

    results = {
        "source_url": INDUS_CSV_URL,
        "source_license": "MIT License (field-cady/indus_valley_script_corpus; upstream ICIT/Lipi compilation)",
        "source_bytes": len(csv_bytes),
        "source_sha256": sha256,
        "corpus_summary": {
            "total_rows": total_rows,
            "clean_complete_len_ge2_no_000": len(corpus),
            "unique_sequences": len({x["seq"] for x in corpus}),
            "vocab_size": len(vocab),
            "unique_sites_in_clean": len(site_counts),
            "top_sites": site_counts.most_common(10),
        },
        "cross_site": cross_site_res,
        "surrogate_controls": surr_res,
        "ablations": ablations,
        "cross_medium": cross_medium,
    }

    json_path = os.path.join(args.outdir, "indus_results.json")
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2, ensure_ascii=False)

    make_figures(results, args.outdir)
    print(f"Done. Wrote {json_path}, {csv_path}, and 2 PNG figures.")
    print(json.dumps({
        "UnseenDedup_MohD": results["cross_site"]["UnseenDedup_MohD"],
        "UnseenDedup_75Per": results["cross_site"]["UnseenDedup_75Per"],
        "surrogates": results["surrogate_controls"],
        "pottery_transfer": results["cross_medium"]["POT:T:g"],
        "copper_tab_transfer": results["cross_medium"]["TAB:C"],
    }, indent=2))


if __name__ == "__main__":
    main()
