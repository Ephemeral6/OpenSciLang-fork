#!/usr/bin/env python3
"""
Linear A <-> Deciphered Linear B Cross-Script Homomorph Transfer Referee
========================================================================
Tests the canonical paleographic AB homomorph mapping (53 shared syllabograms)
between deciphered Mycenaean Greek Linear B (mwenge/linearb.xyz) and
undeciphered Minoan Linear A (mwenge/lineara.xyz) against:
  - Positive Control: Same-language Mycenaean Greek transfer (Knossos <-> Pylos
    on the exact same 53 shared AB signs, stripping all shared words).
  - Negative Control: 500x random bijective permutations of the 53-sign AB map.
  - Cretan Substrate Test: Matched-N (N_train=1,171, 20x) Knossos (Crete) vs
    Pylos (Mainland Greece) transfer onto Linear A (All & NoOverlap).
  - Orthographic Mechanism Audit: Word-initial pure-vowel sign concentration
    (a, e, i, o, u) in Linear A vs Linear B.

Usage:
  python linear_ab_transfer_referee.py --datadir .local-data --outdir .local-data/out
  python linear_ab_transfer_referee.py --download --outdir .
"""

import argparse
import collections
import csv
import json
import math
import os
import random
import re
import urllib.request

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


URLS = {
    "LinearBInscriptions.js": "https://raw.githubusercontent.com/mwenge/linearb.xyz/master/LinearBInscriptions.js",
    "LinearAInscriptions.js": "https://raw.githubusercontent.com/mwenge/lineara.xyz/master/LinearAInscriptions.js",
}
PURE_VOWELS = {"a", "e", "i", "o", "u"}


def ensure_downloads(datadir: str):
    os.makedirs(datadir, exist_ok=True)
    for fname, url in URLS.items():
        path = os.path.join(datadir, fname)
        if not os.path.exists(path):
            req = urllib.request.Request(url, headers={"User-Agent": "OpenSciLang-Research/1.0"})
            with urllib.request.urlopen(req, timeout=30) as r:
                open(path, "wb").write(r.read())


def load_js_map(path: str):
    raw = open(path, "r", encoding="utf-8").read()
    start = raw.index("var inscriptions = new Map(") + len("var inscriptions = new Map(")
    s = raw[start:]
    s = re.sub(r"\\U([0-9a-fA-F]{8})", lambda m: chr(int(m.group(1), 16)), s)
    s = re.sub(r"\\u\{([0-9a-fA-F]+)\}", lambda m: chr(int(m.group(1), 16)), s)
    s = re.sub(r",\s*([\]\}])", r"\1", s)
    data, _ = json.JSONDecoder().raw_decode(s.lstrip())
    return data


def build_umap(data, lo, hi, exclude):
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


def get_words(data, umap, lo, hi, sh_set):
    out = []
    for name, obj in data:
        site = obj.get("site", "")
        supp = obj.get("support", "")
        for w in obj.get("words", []):
            ws = w.strip()
            chs = [c for c in ws if lo <= ord(c) <= hi]
            if len(chs) >= 2 and len(chs) == len(ws) and all(c in umap and umap[c] in sh_set for c in chs):
                out.append((name, site, supp, tuple(umap[c] for c in chs)))
    return out


def xent_eval(train_seqs, test_seqs, vocab_list):
    V = len(vocab_list)
    uni = collections.Counter(); tot = 0
    bi = collections.defaultdict(collections.Counter); bit = collections.Counter()
    s3 = collections.defaultdict(collections.Counter); s3t = collections.Counter()
    for seq in train_seqs:
        L = len(seq)
        for i, s in enumerate(seq):
            uni[s] += 1; tot += 1
            p1 = "<BOS>" if i == 0 else seq[i - 1]
            bi[p1][s] += 1; bit[p1] += 1
            k3 = "FIRST" if i == 0 else ("LAST" if i == L - 1 else "MID")
            s3[k3][s] += 1; s3t[k3] += 1
    h_uni = h_slot = h_bi = h_mix = 0.0; n = 0
    h_uni1 = h_slot1 = h_bi1 = h_mix1 = 0.0; n1 = 0
    for seq in test_seqs:
        L = len(seq)
        for i, s in enumerate(seq):
            pu = (uni[s] + 0.5) / (tot + 0.5 * V)
            k3 = "FIRST" if i == 0 else ("LAST" if i == L - 1 else "MID")
            p3 = (s3[k3][s] + 0.5) / (s3t[k3] + 0.5 * V)
            ps = 0.5 * p3 + 0.5 * pu
            p1 = "<BOS>" if i == 0 else seq[i - 1]
            pb = 0.5 * ((bi[p1][s] + 0.25) / (bit[p1] + 0.25 * V)) + 0.5 * pu
            pm = 0.5 * pb + 0.5 * ps
            h_uni += -math.log2(pu); h_slot += -math.log2(ps); h_bi += -math.log2(pb); h_mix += -math.log2(pm); n += 1
            if i >= 1:
                h_uni1 += -math.log2(pu); h_slot1 += -math.log2(ps); h_bi1 += -math.log2(pb); h_mix1 += -math.log2(pm); n1 += 1
    ovlp = len(set(train_seqs) & set(test_seqs)) / max(1, len(set(test_seqs)))
    return {
        "H_uni": h_uni / n, "H_slot": h_slot / n, "H_bi": h_bi / n, "H_mix": h_mix / n,
        "gain_slot": (h_uni - h_slot) / n,
        "gain_bi": (h_uni - h_bi) / n,
        "gain_ms": (h_slot - h_mix) / n,
        "i1_gain_bi": (h_uni1 - h_bi1) / n1,
        "i1_gain_ms": (h_slot1 - h_mix1) / n1,
        "exact_ovlp": ovlp,
    }


def run_perm_referee(tr, te, shared, n_perm=500, seed=42):
    real = xent_eval(tr, te, shared)
    rng = random.Random(seed)
    nulls = collections.defaultdict(list)
    for _ in range(n_perm):
        p = list(shared); rng.shuffle(p)
        mp = dict(zip(shared, p))
        te_p = [tuple(mp[c] for c in seq) for seq in te]
        r = xent_eval(tr, te_p, shared)
        for k, v in r.items():
            nulls[k].append(v)
    metrics = {}
    for k in ["H_uni", "H_bi", "gain_slot", "gain_bi", "gain_ms", "i1_gain_bi", "exact_ovlp"]:
        m = float(np.mean(nulls[k]))
        sd = max(1e-6, float(np.std(nulls[k])))
        if k.startswith("H_"):
            z = (m - real[k]) / sd
            pval = (sum(1 for x in nulls[k] if x <= real[k]) + 1) / (n_perm + 1)
        else:
            z = (real[k] - m) / sd
            pval = (sum(1 for x in nulls[k] if x >= real[k]) + 1) / (n_perm + 1)
        metrics[k] = {
            "real": round(real[k], 4),
            "null_mean": round(m, 4),
            "null_sd": round(sd, 4),
            "z": round(z, 2),
            "p": round(pval, 4),
        }
    return {"n_train": len(tr), "n_test": len(te), "n_perm": n_perm, "metrics": metrics}


def vowel_position_stats(seqs):
    c_pos = collections.defaultdict(lambda: [0, 0])  # [vowel_cnt, total_cnt]
    for seq in seqs:
        L = len(seq)
        for i, s in enumerate(seq):
            k = "FIRST" if i == 0 else ("LAST" if i == L - 1 else "MID")
            c_pos[k][1] += 1
            if s in PURE_VOWELS:
                c_pos[k][0] += 1
    return {k: {"vowel": v[0], "total": v[1], "rate": round(v[0] / max(1, v[1]), 4)} for k, v in c_pos.items()}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--datadir", default=".local-data")
    ap.add_argument("--outdir", default=".local-data/out")
    ap.add_argument("--download", action="store_true")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    if args.download:
        ensure_downloads(args.datadir)

    la = load_js_map(os.path.join(args.datadir, "LinearAInscriptions.js"))
    lb = load_js_map(os.path.join(args.datadir, "LinearBInscriptions.js"))

    excl = {"gra", "vin", "ole", "cyp", "fic", "far", "bos", "cap", "sus", "equ", "vir", "mul", "niv", "tal", "aes", "arom", "oliv"}
    sa = build_umap(la, 0x10600, 0x10736, excl)
    sb = build_umap(lb, 0x10000, 0x1005D, excl)
    shared = sorted(set(sa.values()) & set(sb.values()))
    sh_set = set(shared)

    wa = get_words(la, sa, 0x10600, 0x10736, sh_set)
    wb = get_words(lb, sb, 0x10000, 0x1005D, sh_set)
    ua = sorted(set(x[3] for x in wa))
    ub_all = sorted(set(x[3] for x in wb))
    ub_kn = sorted(set(x[3] for x in wb if x[1] == "Knossos"))
    ub_py = sorted(set(x[3] for x in wb if x[1] == "Pylos"))
    ua_noov = [w for w in ua if w not in set(ub_all)]
    ua_ht = sorted(set(x[3] for x in wa if x[1] == "Haghia Triada"))
    ua_rit = sorted(set(x[3] for x in wa if "Stone" in x[2] or "vessel" in x[2].lower() or "libation" in x[2].lower()))
    py_noov = [w for w in ub_py if w not in set(ub_kn)]
    kn_noov = [w for w in ub_kn if w not in set(ub_py)]

    exact_shared_words = sorted(["-".join(w) for w in (set(ua) & set(ub_all))])
    print(f"Shared AB inventory: {len(shared)} signs; LinA={len(ua)} unique ({len(ua_noov)} no-overlap, {len(exact_shared_words)} shared); "
          f"LinB={len(ub_all)} (Knossos={len(ub_kn)}, Pylos={len(ub_py)})")

    tests = [
        ("POS_LinB_Kn2Py_NoOverlap", "Positive Control", ub_kn, py_noov),
        ("POS_LinB_Py2Kn_NoOverlap", "Positive Control", ub_py, kn_noov),
        ("TEST_LinB_All2LinA_All", "Cross-Script (All)", ub_all, ua),
        ("TEST_LinB_All2LinA_NoOverlap", "Cross-Script (NoOverlap)", ub_all, ua_noov),
        ("TEST_LinB_Kn2LinA_All", "Cretan Knossos (All)", ub_kn, ua),
        ("TEST_LinB_Py2LinA_All", "Mainland Pylos (All)", ub_py, ua),
        ("TEST_LinB_Kn2LinA_NoOverlap", "Cretan Knossos (NoOverlap)", ub_kn, ua_noov),
        ("TEST_LinB_Py2LinA_NoOverlap", "Mainland Pylos (NoOverlap)", ub_py, ua_noov),
        ("TEST_LinB_All2LinA_Ritual", "Cross-Script (Ritual)", ub_all, ua_rit),
        ("REV_LinA2LinB_Kn_NoOverlap", "Reverse (A->Kn NoOv)", ua, [w for w in ub_kn if w not in set(ua)]),
        ("REV_LinA2LinB_Py_NoOverlap", "Reverse (A->Py NoOv)", ua, [w for w in ub_py if w not in set(ua)]),
    ]

    results = {}
    csv_rows = []
    for key, cat, tr, te in tests:
        res = run_perm_referee(tr, te, shared, n_perm=500, seed=42)
        results[key] = {"category": cat, **res}
        m = res["metrics"]
        csv_rows.append({
            "key": key, "category": cat, "n_train": res["n_train"], "n_test": res["n_test"],
            "H_uni": m["H_uni"]["real"], "H_uni_z": m["H_uni"]["z"],
            "H_bi": m["H_bi"]["real"], "H_bi_z": m["H_bi"]["z"],
            "gain_slot": m["gain_slot"]["real"], "gain_slot_z": m["gain_slot"]["z"],
            "gain_bi": m["gain_bi"]["real"], "gain_bi_z": m["gain_bi"]["z"],
            "i1_gain_bi": m["i1_gain_bi"]["real"], "i1_gain_bi_z": m["i1_gain_bi"]["z"],
            "exact_ovlp": m["exact_ovlp"]["real"], "exact_ovlp_z": m["exact_ovlp"]["z"],
        })
        print(f"  {key:<30s} H_uni={m['H_uni']['real']:.3f}({m['H_uni']['z']:+.1f}s) "
              f"Slot={m['gain_slot']['real']:+.4f}({m['gain_slot']['z']:+.1f}s) "
              f"i1_Bi={m['i1_gain_bi']['real']:+.4f}({m['i1_gain_bi']['z']:+.1f}s) "
              f"ovlp={m['exact_ovlp']['real']:.3f}")

    # Strictly matched-N Knossos vs Pylos substrate test (N_train = len(ub_py) = 1171, 30 random draws of Knossos)
    rng = random.Random(77)
    kn_all_hbi, kn_noov_hbi, kn_all_ovlp = [], [], []
    for _ in range(30):
        kn_s = rng.sample(ub_kn, len(ub_py))
        r1 = xent_eval(kn_s, ua, shared)
        r2 = xent_eval(kn_s, ua_noov, shared)
        kn_all_hbi.append(r1["H_bi"])
        kn_noov_hbi.append(r2["H_bi"])
        kn_all_ovlp.append(r1["exact_ovlp"])
    py_all = xent_eval(ub_py, ua, shared)
    py_noov_e = xent_eval(ub_py, ua_noov, shared)

    substrate_matched = {
        "n_train_matched": len(ub_py),
        "n_draws_knossos": 30,
        "knossos_all_H_bi_mean": round(float(np.mean(kn_all_hbi)), 4),
        "knossos_all_H_bi_sd": round(float(np.std(kn_all_hbi)), 4),
        "pylos_all_H_bi": round(py_all["H_bi"], 4),
        "delta_all_H_bi_Py_minus_Kn": round(py_all["H_bi"] - float(np.mean(kn_all_hbi)), 4),
        "knossos_noov_H_bi_mean": round(float(np.mean(kn_noov_hbi)), 4),
        "knossos_noov_H_bi_sd": round(float(np.std(kn_noov_hbi)), 4),
        "pylos_noov_H_bi": round(py_noov_e["H_bi"], 4),
        "delta_noov_H_bi_Py_minus_Kn": round(py_noov_e["H_bi"] - float(np.mean(kn_noov_hbi)), 4),
        "knossos_all_exact_ovlp_mean": round(float(np.mean(kn_all_ovlp)), 4),
        "pylos_all_exact_ovlp": round(py_all["exact_ovlp"], 4),
    }
    print("\nMatched-N=1171 Cretan Substrate Test (Knossos vs Pylos -> Linear A):")
    print(" ", substrate_matched)

    # Pure-vowel word-initial orthographic check
    vp_a = vowel_position_stats(ua)
    vp_b = vowel_position_stats(ub_all)
    vp_a_noov = vowel_position_stats(ua_noov)
    print("\nPure-vowel sign (a,e,i,o,u) positional rate:")
    print("  Linear A (All)      :", vp_a)
    print("  Linear A (NoOverlap):", vp_a_noov)
    print("  Linear B (All)      :", vp_b)

    out_json = {
        "shared_ab_inventory": shared,
        "n_shared_signs": len(shared),
        "exact_shared_words": exact_shared_words,
        "transfer_tests": results,
        "cretan_substrate_matched_N1171": substrate_matched,
        "pure_vowel_position_orthography": {
            "linear_a_all": vp_a,
            "linear_a_noov": vp_a_noov,
            "linear_b_all": vp_b,
        },
    }
    with open(os.path.join(args.outdir, "linear_ab_transfer_results.json"), "w", encoding="utf-8") as f:
        json.dump(out_json, f, indent=2, ensure_ascii=False)
    with open(os.path.join(args.outdir, "linear_ab_transfer_summary.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(csv_rows[0].keys()))
        w.writeheader()
        w.writerows(csv_rows)

    # Plot Figure 2 (2 panels)
    plt.rcParams.update({"font.size": 9.5, "axes.titlesize": 11, "axes.labelsize": 10})
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.6), dpi=160)

    # Panel A: Decomposition of Transfer Z-scores (Same-Language Greek vs Cross-Script LinB->LinA NoOverlap)
    metric_keys = ["H_uni", "gain_slot", "gain_bi", "i1_gain_bi"]
    metric_lbls = ["Unigram Freq.\n(H_uni)", "Word-Boundary\nSlot Orthography", "Full Bigram\n(incl. <BOS>)", "Internal Bigram\n(i >= 1, Grammar)"]
    x = np.arange(len(metric_keys))
    w_bar = 0.25
    z_pos = [results["POS_LinB_Kn2Py_NoOverlap"]["metrics"][k]["z"] for k in metric_keys]
    z_lin = [results["TEST_LinB_All2LinA_NoOverlap"]["metrics"][k]["z"] for k in metric_keys]
    z_kn  = [results["TEST_LinB_Kn2LinA_NoOverlap"]["metrics"][k]["z"] for k in metric_keys]

    b1 = ax1.bar(x - w_bar, z_pos, w_bar, label="Positive Ctrl: LinB Knossos -> LinB Pylos (NoOv)", color="#2980b9", edgecolor="black", lw=0.6)
    b2 = ax1.bar(x,         z_lin, w_bar, label="Cross-Script: LinB All -> LinA (NoOv, N=369)", color="#e67e22", edgecolor="black", lw=0.6)
    b3 = ax1.bar(x + w_bar, z_kn,  w_bar, label="Cross-Script: LinB Knossos -> LinA (NoOv)", color="#c0392b", edgecolor="black", lw=0.6)

    ax1.axhline(0, color="black", lw=0.9)
    ax1.axhline(1.96, color="#7f8c8d", lw=0.9, ls="--", label="95% Null Threshold (Z = +1.96)")
    ax1.set_xticks(x)
    ax1.set_xticklabels(metric_lbls, fontsize=8.8)
    ax1.set_ylabel("Z-Score vs 500x Random Sign-Bijection Null")
    ax1.set_title("A. Shared Script Orthography Survives; Internal Grammar Collapses")
    ax1.legend(fontsize=7.8, loc="upper right")
    ax1.grid(True, axis="y", alpha=0.25)
    for bars in (b1, b2, b3):
        for bar in bars:
            h = bar.get_height()
            va = "bottom" if h >= 0 else "top"
            off = 0.12 if h >= 0 else -0.15
            ax1.text(bar.get_x() + bar.get_width() / 2, h + off, f"{h:+.1f}σ", ha="center", va=va, fontsize=7.5, fontweight="bold")
    ax1.set_ylim(-1.5, 7.6)

    # Panel B: Two-part visual -> Cretan Substrate (Knossos vs Pylos at matched N=1171) + Pure-Vowel Word-Initial Rate
    cats = ["Word-Initial\nPure Vowel Rate\n(FIRST)", "Word-Medial\nPure Vowel Rate\n(MID)", "Word-Final\nPure Vowel Rate\n(LAST)"]
    x2 = np.arange(len(cats))
    r_a = [vp_a_noov[k]["rate"] * 100 for k in ["FIRST", "MID", "LAST"]]
    r_b = [vp_b[k]["rate"] * 100 for k in ["FIRST", "MID", "LAST"]]
    w2 = 0.34
    ba = ax2.bar(x2 - w2 / 2, r_a, w2, label="Linear A (NoOverlap, N=369)", color="#e67e22", edgecolor="black", lw=0.6)
    bb = ax2.bar(x2 + w2 / 2, r_b, w2, label="Deciphered Linear B (All, N=2,580)", color="#2980b9", edgecolor="black", lw=0.6)
    for bars in (ba, bb):
        for bar in bars:
            h = bar.get_height()
            ax2.text(bar.get_x() + bar.get_width() / 2, h + 0.7, f"{h:.1f}%", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    ax2.set_xticks(x2)
    ax2.set_xticklabels(cats, fontsize=8.8)
    ax2.set_ylabel("Share of Pure-Vowel Syllabograms {a,e,i,o,u} (%)")
    ax2.set_title("B. Orthographic Mechanism & Cretan Substrate (Knossos vs Pylos)")
    ax2.set_ylim(0, 42)
    ax2.legend(fontsize=8.2, loc="upper right")
    ax2.grid(True, axis="y", alpha=0.25)

    # Inset box summarizing matched-N=1171 Cretan Substrate Gradient
    ratio_ovlp = substrate_matched["knossos_all_exact_ovlp_mean"] / max(1e-6, substrate_matched["pylos_all_exact_ovlp"])
    box_txt = (
        f"Matched-N=1,171 Substrate Test (-> Linear A):\n"
        f"  Exact Overlap: Knossos {substrate_matched['knossos_all_exact_ovlp_mean']*100:.1f}% vs Pylos {substrate_matched['pylos_all_exact_ovlp']*100:.1f}% ({ratio_ovlp:.2f}x)\n"
        f"  All Words H_bi: Kn {substrate_matched['knossos_all_H_bi_mean']:.3f} vs Py {substrate_matched['pylos_all_H_bi']:.3f} ({substrate_matched['delta_all_H_bi_Py_minus_Kn']:+.3f} b)\n"
        f"  NoOverlap H_bi: Kn {substrate_matched['knossos_noov_H_bi_mean']:.3f} vs Py {substrate_matched['pylos_noov_H_bi']:.3f} ({substrate_matched['delta_noov_H_bi_Py_minus_Kn']:+.3f} b)"
    )
    ax2.text(0.67, 0.78, box_txt, transform=ax2.transAxes, fontsize=7.6,
             verticalalignment="top", horizontalalignment="center",
             bbox=dict(boxstyle="round,pad=0.45", facecolor="#fef9e7", edgecolor="#d4ac0d", alpha=0.95))

    plt.tight_layout()
    plt.savefig(os.path.join(args.outdir, "fig2_linear_ab_transfer_referee.png"), dpi=160)
    plt.close()
    print("\nSaved linear_ab_transfer_results.json, summary.csv, and fig2_linear_ab_transfer_referee.png")


if __name__ == "__main__":
    main()
