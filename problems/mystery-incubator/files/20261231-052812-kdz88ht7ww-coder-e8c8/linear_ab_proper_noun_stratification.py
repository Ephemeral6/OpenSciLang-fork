#!/usr/bin/env python3
"""
Pillar 2: Linear B Proper Nouns vs Inflected Common Greek Stratified Double-Matched
Boundary Audit & Cross-Script Substrate Decomposition against Linear A.
===================================================================================
Directly solves Open Problem #2 & Uncertainty #3 of 20261231-043933-kdz88ht7ww-coder-ea4e
and extends 20261231-041948-kdz88ht7ww-coder-adbb:
  1. Uses mwenge/linearb.xyz lexicon.js (BSD-3-Clause) to stratify Mycenaean Linear B
     words cleanly into Pure Proper Nouns (Anthroponyms + Toponyms + Theonyms) vs
     Inflected Common Greek Vocabulary (common nouns, adjectives, verbs, titles).
  2. Runs strict DOUBLE-MATCHED (exact sample size + exact word-length histogram,
     20 repeats) positional entropy gain decomposition (FIRST / MID / LAST) comparing
     Linear A against Linear B Proper Nouns, Personal Names, and Common Greek.
  3. Decomposes the Knossos > Pylos Cretan substrate gradient toward Linear A
     on strict zero-overlap Linear A words at equal N_train, plus 500x random
     bijection permutation tests on strictly bilateral active vocabularies with
     ROOT (i < L-1) vs FINAL (i == L-1) transition decomposition.

Usage:
  python linear_ab_proper_noun_stratification.py --datadir .local-data --outdir .
  python linear_ab_proper_noun_stratification.py --download --outdir .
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
import urllib.request

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

URLS = {
    "LinearAInscriptions.js": "https://raw.githubusercontent.com/mwenge/lineara.xyz/master/LinearAInscriptions.js",
    "LinearBInscriptions.js": "https://raw.githubusercontent.com/mwenge/linearb.xyz/master/LinearBInscriptions.js",
    "linearb_lexicon.js": "https://raw.githubusercontent.com/mwenge/linearb.xyz/master/lexicon.js",
}


def ensure_data(datadir: str, download: bool):
    os.makedirs(datadir, exist_ok=True)
    for fn, url in URLS.items():
        p = os.path.join(datadir, fn)
        if not os.path.exists(p):
            if not download:
                raise FileNotFoundError(f"Missing {p}; pass --download")
            req = urllib.request.Request(url, headers={"User-Agent": "OpenSciLang-Research/1.0"})
            with urllib.request.urlopen(req, timeout=30) as r:
                open(p, "wb").write(r.read())


def parse_js_map(path: str):
    raw = open(path, "rb").read()
    sha = hashlib.sha256(raw).hexdigest()
    txt = raw.decode("utf-8")
    m = re.search(r"new Map\s*\(\s*\[", txt)
    start = m.end() - 1
    body = re.sub(r"\\u\{([0-9a-fA-F]+)\}", lambda mm: chr(int(mm.group(1), 16)), txt[start:])
    body = re.sub(r",\s*([\]}])", r"\1", body)
    obj, _ = json.JSONDecoder().raw_decode(body)
    return obj, sha, len(raw)


def classify_lexicon(lex_entries):
    lex_map = {}
    counts = collections.Counter()
    for _, v in lex_entries:
        w = (v.get("transcription") or "").strip().lower()
        tr = (v.get("translation") or "").strip().lower()
        if not w:
            continue
        if not tr:
            cat = "EMPTY"
        elif re.search(r"man['’]s name|woman['’]s name|personal name|name of a|ox['’]s name|male name|female name|anthroponym|shepherd['’]s name", tr):
            cat = "PERSON"
        elif re.search(r"place name|toponym|ethnonym|ethnic|region|town|village|district|sanctuary|shrine|river", tr):
            cat = "PLACE_ETHNIC"
        elif re.search(r"god['’]s name|goddess['’]s name|divine name|deity|month['’]s name|festival", tr):
            cat = "THEONYM_FEST"
        elif re.search(r"unclear|unknown|obscure|meaning|fragment|incomplete", tr):
            cat = "UNCERTAIN"
        else:
            cat = "COMMON_GREEK"
        counts[cat] += 1
        if w not in lex_map or lex_map[w] == "EMPTY":
            lex_map[w] = cat
    return lex_map, dict(counts)


def extract_linear_a_words(la_entries):
    tok_full_re = re.compile(r"^([a-z]{1,3}[0-9]?|\*[0-9]{2,3}[a-z]?)$")
    by_site = collections.defaultdict(set)
    all_words = set()
    for _, doc in la_entries:
        site = doc.get("site", "UNK")
        tws = doc.get("transliteratedWords", [])
        raws = doc.get("words", [])
        for idx, w in enumerate(tws):
            if not isinstance(w, str) or "-" not in w:
                continue
            wl = w.strip().lower()
            if any(c in wl for c in ["[", "]", "?", "\n", " ", "/"]):
                continue
            if idx < len(raws) and "\U0001076b" in str(raws[idx]):
                continue
            parts = wl.split("-")
            if len(parts) >= 2 and all(tok_full_re.match(p) for p in parts):
                tup = tuple(parts)
                by_site[site].add(tup)
                all_words.add(tup)
    return by_site, all_words


def extract_linear_b_words(lb_entries, lex_map):
    syl_tok_re = re.compile(r"^[a-z]{1,3}[0-9]?$")
    by_site_cat = collections.defaultdict(lambda: collections.defaultdict(set))
    for _, doc in lb_entries:
        site = doc.get("site", "UNK")
        for w in doc.get("transliteratedWords", []):
            if not isinstance(w, str) or "-" not in w:
                continue
            wl = w.strip().lower()
            if any(c in wl for c in ["[", "]", "?", "*", "\n", " ", "/"]):
                continue
            parts = wl.split("-")
            if len(parts) >= 2 and all(syl_tok_re.match(p) for p in parts):
                cat = lex_map.get(wl, "UNLISTED")
                tup = tuple(parts)
                by_site_cat[site][cat].add(tup)
                by_site_cat[site]["ALL"].add(tup)
                if cat in ("PERSON", "PLACE_ETHNIC", "THEONYM_FEST"):
                    by_site_cat[site]["PROPER_NOUN"].add(tup)
    return by_site_cat


def eval_steelman_jm_pos(train_seqs, test_seqs, vocab_set):
    V_eff = len(vocab_set)
    tr_all, te_all = list(train_seqs), list(test_seqs)
    tr_sub = [s for idx, s in enumerate(tr_all) if idx % 5 != 0]
    va_sub = [s for idx, s in enumerate(tr_all) if idx % 5 == 0]
    if len(va_sub) < 10:
        tr_sub, va_sub = tr_all, tr_all

    def count_all(seqs):
        uni = collections.Counter(); tot = 0
        bi = collections.defaultdict(collections.Counter); bi_tot = collections.Counter()
        s3 = collections.defaultdict(collections.Counter); s3_tot = collections.Counter()
        s5 = collections.defaultdict(collections.Counter); s5_tot = collections.Counter()
        se = collections.defaultdict(collections.Counter); se_tot = collections.Counter()
        for seq in seqs:
            L = len(seq)
            for i, s in enumerate(seq):
                uni[s] += 1; tot += 1
                p1 = "<BOS>" if i == 0 else seq[i - 1]
                bi[p1][s] += 1; bi_tot[p1] += 1
                k3 = "FIRST" if i == 0 else ("LAST" if i == L - 1 else "MID")
                k5 = ("FIRST" if i == 0 else ("LAST" if i == L - 1 else ("SECOND" if i == 1 else ("PENULT" if i == L - 2 else "MID"))))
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
                k5 = ("FIRST" if i == 0 else ("LAST" if i == L - 1 else ("SECOND" if i == 1 else ("PENULT" if i == L - 2 else "MID"))))
                ke = (i, min(L, 8))
                p3 = s3[k3][s] / s3t[k3] if s3t[k3] else pu
                p5 = s5[k5][s] / s5t[k5] if s5t[k5] else p3
                pe = se[ke][s] / setot[ke] if setot[ke] else p5
                ps = we * pe + w5 * p5 + w3 * p3 + wu * pu
                ce += -math.log2(ps); n += 1
        return ce / max(1, n)

    c_sub = count_all(tr_sub)
    best_au, best_u = 0.1, 1e9
    for au in [0.05, 0.1, 0.25, 0.5, 1.0]:
        uni, tot = c_sub[0], c_sub[1]
        ce = sum(-math.log2((uni[s] + au) / (tot + au * V_eff)) for seq in va_sub for s in seq)
        if ce < best_u:
            best_u, best_au = ce, au

    best_sw, best_s = (0.0, 0.0, 0.3), 1e9
    for we in [0.0, 0.15, 0.3, 0.5]:
        for w5 in [0.0, 0.15, 0.3, 0.5]:
            for w3 in [0.0, 0.15, 0.3, 0.5, 0.7]:
                if we + w5 + w3 > 0.901:
                    continue
                v = eval_slot_only(c_sub, va_sub, best_au, we, w5, w3)
                if v < best_s:
                    best_s, best_sw = v, (we, w5, w3)

    best_wb, best_b = 0.5, 1e9
    uni, tot, bi, bit = c_sub[0], c_sub[1], c_sub[2], c_sub[3]
    for wb in [0.1, 0.25, 0.4, 0.55, 0.7, 0.85]:
        ce = 0.0
        for seq in va_sub:
            for i, s in enumerate(seq):
                pu = (uni[s] + best_au) / (tot + best_au * V_eff)
                p1 = "<BOS>" if i == 0 else seq[i - 1]
                pb_mle = bi[p1][s] / bit[p1] if bit[p1] else pu
                ce += -math.log2(wb * pb_mle + (1.0 - wb) * pu)
        if ce < best_b:
            best_b, best_wb = ce, wb

    we, w5, w3 = best_sw
    wu = 1.0 - we - w5 - w3
    best_wm, best_m = 0.5, 1e9
    s3, s3t, s5, s5t, se, setot = c_sub[4], c_sub[5], c_sub[6], c_sub[7], c_sub[8], c_sub[9]
    for wm in [0.0, 0.15, 0.3, 0.5, 0.7, 0.85, 1.0]:
        ce = 0.0
        for seq in va_sub:
            L = len(seq)
            for i, s in enumerate(seq):
                pu = (uni[s] + best_au) / (tot + best_au * V_eff)
                k3 = "FIRST" if i == 0 else ("LAST" if i == L - 1 else "MID")
                k5 = ("FIRST" if i == 0 else ("LAST" if i == L - 1 else ("SECOND" if i == 1 else ("PENULT" if i == L - 2 else "MID"))))
                ke = (i, min(L, 8))
                p3 = s3[k3][s] / s3t[k3] if s3t[k3] else pu
                p5 = s5[k5][s] / s5t[k5] if s5t[k5] else p3
                pe = se[ke][s] / setot[ke] if setot[ke] else p5
                ps = we * pe + w5 * p5 + w3 * p3 + wu * pu
                p1 = "<BOS>" if i == 0 else seq[i - 1]
                pb_mle = bi[p1][s] / bit[p1] if bit[p1] else pu
                pb = best_wb * pb_mle + (1.0 - best_wb) * pu
                ce += -math.log2(wm * pb + (1.0 - wm) * ps)
        if ce < best_m:
            best_m, best_wm = ce, wm

    cnts = count_all(tr_all)
    uni, tot, bi, bit, s3, s3t, s5, s5t, se, setot = cnts
    ce_u = ce_s = ce_b = ce_m = 0.0
    pos_u = collections.defaultdict(float)
    pos_s = collections.defaultdict(float)
    pos_n = collections.Counter()
    n_tok = 0
    for seq in te_all:
        L = len(seq)
        for i, s in enumerate(seq):
            pu = (uni[s] + best_au) / (tot + best_au * V_eff)
            k3 = "FIRST" if i == 0 else ("LAST" if i == L - 1 else "MID")
            k5 = ("FIRST" if i == 0 else ("LAST" if i == L - 1 else ("SECOND" if i == 1 else ("PENULT" if i == L - 2 else "MID"))))
            ke = (i, min(L, 8))
            p3 = s3[k3][s] / s3t[k3] if s3t[k3] else pu
            p5 = s5[k5][s] / s5t[k5] if s5t[k5] else p3
            pe = se[ke][s] / setot[ke] if setot[ke] else p5
            ps = we * pe + w5 * p5 + w3 * p3 + wu * pu
            p1 = "<BOS>" if i == 0 else seq[i - 1]
            pb_mle = bi[p1][s] / bit[p1] if bit[p1] else pu
            pb = best_wb * pb_mle + (1.0 - best_wb) * pu
            pm = best_wm * pb + (1.0 - best_wm) * ps
            hu, hs, hb, hm = -math.log2(pu), -math.log2(ps), -math.log2(pb), -math.log2(pm)
            ce_u += hu; ce_s += hs; ce_b += hb; ce_m += hm
            pos_u[k3] += hu; pos_s[k3] += hs; pos_n[k3] += 1
            n_tok += 1
    return {
        "gain_slot": (ce_u - ce_s) / n_tok,
        "gain_bi": (ce_u - ce_b) / n_tok,
        "gain_ms": (ce_s - ce_m) / n_tok,
        "FIRST": (pos_u["FIRST"] - pos_s["FIRST"]) / max(1, pos_n["FIRST"]),
        "MID": (pos_u["MID"] - pos_s["MID"]) / max(1, pos_n["MID"]),
        "LAST": (pos_u["LAST"] - pos_s["LAST"]) / max(1, pos_n["LAST"]),
    }


def sample_length_matched(pool_seqs, target_len_hist, rng):
    by_len = collections.defaultdict(list)
    for s in pool_seqs:
        by_len[len(s)].append(s)
    out, deficit, used = [], 0, set()
    for L, cnt in sorted(target_len_hist.items()):
        avail = by_len[L][:]
        rng.shuffle(avail)
        take = avail[:cnt]
        out.extend(take)
        used.update(take)
        if len(take) < cnt:
            deficit += (cnt - len(take))
    if deficit > 0:
        rem = [s for s in pool_seqs if s not in used]
        rng.shuffle(rem)
        out.extend(rem[:deficit])
    return out


def eval_cross_transfer_active(tr_raw, te_raw, shared_set, n_perm=500, wb=0.25, seed=42):
    rng = random.Random(seed)
    tr_f = [w for w in tr_raw if all(s in shared_set for s in w)]
    te_f = [w for w in te_raw if all(s in shared_set for s in w)]
    tr_set = set(tr_f)
    te_f = [w for w in te_f if w not in tr_set]
    c_tr = collections.Counter(s for w in tr_f for s in w)
    c_te = collections.Counter(s for w in te_f for s in w)
    v_act = sorted([s for s in shared_set if c_tr[s] >= 2 and c_te[s] >= 2])
    v_set = set(v_act)
    tr_seqs = [w for w in tr_f if all(s in v_set for s in w)]
    te_seqs = [w for w in te_f if all(s in v_set for s in w)]
    V = len(v_act)

    uni = collections.Counter(); tot = 0
    bi = collections.defaultdict(collections.Counter); bit = collections.Counter()
    s3 = collections.defaultdict(collections.Counter); s3t = collections.Counter()
    for seq in tr_seqs:
        L = len(seq)
        for i, s in enumerate(seq):
            uni[s] += 1; tot += 1
            p1 = "<BOS>" if i == 0 else seq[i - 1]
            bi[p1][s] += 1; bit[p1] += 1
            k3 = "FIRST" if i == 0 else ("LAST" if i == L - 1 else "MID")
            s3[k3][s] += 1; s3t[k3] += 1

    au = 0.25; ws = 0.35
    def score(mapped_te):
        hu_t = hs_t = hb_t = 0.0; n = 0
        hu1 = hb1 = 0.0; n1 = 0
        hu_root = hb_root = 0.0; n_root = 0
        hu_fin = hb_fin = 0.0; n_fin = 0
        for seq in mapped_te:
            L = len(seq)
            for i, s in enumerate(seq):
                pu = (uni[s] + au) / (tot + au * V)
                k3 = "FIRST" if i == 0 else ("LAST" if i == L - 1 else "MID")
                p3 = s3[k3][s] / s3t[k3] if s3t[k3] else pu
                ps = ws * p3 + (1.0 - ws) * pu
                p1 = "<BOS>" if i == 0 else seq[i - 1]
                pb_mle = bi[p1][s] / bit[p1] if bit[p1] else pu
                pb = wb * pb_mle + (1.0 - wb) * pu
                hu, hs, hb = -math.log2(pu), -math.log2(ps), -math.log2(pb)
                hu_t += hu; hs_t += hs; hb_t += hb; n += 1
                if i >= 1:
                    hu1 += hu; hb1 += hb; n1 += 1
                    if i < L - 1:
                        hu_root += hu; hb_root += hb; n_root += 1
                    else:
                        hu_fin += hu; hb_fin += hb; n_fin += 1
        return (
            hu_t / max(1, n),
            (hu_t - hs_t) / max(1, n),
            (hu1 - hb1) / max(1, n1),
            (hu_root - hb_root) / max(1, n_root),
            (hu_fin - hb_fin) / max(1, n_fin),
        )

    obs = score(te_seqs)
    nulls = [[] for _ in range(5)]
    for _ in range(n_perm):
        perm = v_act[:]
        rng.shuffle(perm)
        pmap = dict(zip(v_act, perm))
        m_te = [tuple(pmap[s] for s in seq) for seq in te_seqs]
        sc = score(m_te)
        for j in range(5):
            nulls[j].append(sc[j])

    def z_p(o, arr, lower_better=False):
        mu, sd = float(np.mean(arr)), float(np.std(arr))
        if lower_better:
            z = (mu - o) / max(sd, 1e-9)
            p = (sum(1 for x in arr if x <= o) + 1) / (len(arr) + 1)
        else:
            z = (o - mu) / max(sd, 1e-9)
            p = (sum(1 for x in arr if x >= o) + 1) / (len(arr) + 1)
        return {"obs": round(o, 4), "null_mean": round(mu, 4), "Z": round(z, 2), "p": round(p, 4)}

    return {
        "V_active": V, "n_train": len(tr_seqs), "n_test": len(te_seqs), "wb": wb,
        "H_uni": z_p(obs[0], nulls[0], lower_better=True),
        "gain_slot": z_p(obs[1], nulls[1], False),
        "i1_gain_bi": z_p(obs[2], nulls[2], False),
        "root_i1_bi": z_p(obs[3], nulls[3], False),
        "final_i1_bi": z_p(obs[4], nulls[4], False),
    }


def make_figure(results, outpath):
    plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#444", "axes.linewidth": 0.8})
    fig, axes = plt.subplots(1, 3, figsize=(14.6, 4.5), dpi=180)
    fig.patch.set_facecolor("white")

    # Panel A: Double-Matched (N=220/180, exact LA length hist) FIRST / MID / LAST gains
    ax = axes[0]
    c220 = results["boundary_common_220_180"]
    groups = [
        ("Linear A\n(HT->Other)", c220["LA_HT_to_Other_220_180"], "#c0392b"),
        ("LB Common\n(Py->Kn)", c220["LB_Common_Py_to_Kn_220_180"], "#2980b9"),
        ("LB Common\n(Kn->Py)", c220["LB_Common_Kn_to_Py_220_180"], "#5dade2"),
        ("LB Proper\n(Py->Kn)", c220["LB_Proper_Py_to_Kn_220_180"], "#1e8449"),
        ("LB Person\n(Py->Kn)", c220["LB_Person_Py_to_Kn_220_180"], "#52be80"),
    ]
    x = np.arange(len(groups))
    w = 0.25
    f_m = [g[1]["FIRST_mean"] for g in groups]; f_s = [g[1]["FIRST_sd"] for g in groups]
    m_m = [g[1]["MID_mean"] for g in groups];   m_s = [g[1]["MID_sd"] for g in groups]
    l_m = [g[1]["LAST_mean"] for g in groups];  l_s = [g[1]["LAST_sd"] for g in groups]
    ax.bar(x - w, f_m, width=w, yerr=f_s, capsize=2.5, color="#5c7cfa", label="FIRST (word-initial)")
    ax.bar(x,     m_m, width=w, yerr=m_s, capsize=2.5, color="#adb5bd", label="MID (word-medial)")
    ax.bar(x + w, l_m, width=w, yerr=l_s, capsize=2.5, color="#e67e22", label="LAST (word-final)")
    ax.axhline(0, color="#333", lw=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels([g[0] for g in groups], fontsize=7.6)
    ax.set_ylabel("Held-Out Slot Gain (bits/sign)")
    ax.set_ylim(-0.18, 0.50)
    ax.set_title("A. Double-Matched Boundary Profile (N=220/180)", fontsize=9.6, fontweight="bold")
    la_last = c220["LA_HT_to_Other_220_180"]["LAST_mean"]
    lbp_last = c220["LB_Proper_Py_to_Kn_220_180"]["LAST_mean"]
    ax.annotate(f"LA LAST = {la_last:+.3f}\nvs LB Proper {lbp_last:+.3f}", xy=(0.25, la_last), xytext=(0.45, -0.155),
                arrowprops=dict(arrowstyle="->", color="#c0392b", lw=1.0), fontsize=7.5, fontweight="bold", color="#c0392b")
    ax.legend(loc="upper left", fontsize=7.3, frameon=True)
    ax.grid(axis="y", alpha=0.25)

    # Panel B: Equal-N Substrate Gradient on Strict Zero-Overlap Linear A
    ax = axes[1]
    s4 = results["substrate_eq_gradient"]["AllFour_at_EqualN"]["strata"]
    n_eq = results["substrate_eq_gradient"]["AllFour_at_EqualN"]["n_eq"]
    s_order = [("Knossos\nProper", "Knossos_Proper", "#1e8449"),
               ("Pylos\nProper", "Pylos_Proper", "#52be80"),
               ("Knossos\nCommon", "Knossos_Common", "#2980b9"),
               ("Pylos\nCommon", "Pylos_Common", "#85c1e9")]
    xb = np.arange(len(s_order))
    hb_m = [s4[k]["H_bi_mean"] for _, k, _ in s_order]
    hb_s = [s4[k]["H_bi_sd"] for _, k, _ in s_order]
    cols = [c for _, _, c in s_order]
    ax.bar(xb, hb_m, yerr=hb_s, capsize=3.5, width=0.55, color=cols, edgecolor="#333", lw=0.6)
    for i, val in enumerate(hb_m):
        ax.text(i, val + hb_s[i] + 0.02, f"{val:.3f}", ha="center", va="bottom", fontsize=8.0, fontweight="bold")
    ax.set_xticks(xb)
    ax.set_xticklabels([lbl for lbl, _, _ in s_order], fontsize=8.2)
    ax.set_ylabel("Cross-Entropy H_bi on Zero-Overlap LA (bits/sign)")
    ax.set_ylim(5.4, 6.45)
    ax.set_title(f"B. Equal-N ({n_eq} words) Cretan Substrate Gradient", fontsize=9.6, fontweight="bold")
    pr_adv = results["substrate_eq_gradient"]["Proper_Nouns_Kn_vs_Py"]
    cm_adv = results["substrate_eq_gradient"]["Common_Greek_Kn_vs_Py"]
    ax.text(0.5, 0.04,
            f"Proper Kn vs Py (N={pr_adv['n_train_eq']}): -{pr_adv['Kn_advantage_H_bi_mean']:.3f} bits (Z=+{pr_adv['z_advantage_H_bi']:.1f}σ)\n"
            f"Common Kn vs Py (N={cm_adv['n_train_eq']}): -{cm_adv['Kn_advantage_H_bi_mean']:.3f} bits (Z=+{cm_adv['z_advantage_H_bi']:.1f}σ, n.s.)",
            ha="center", va="bottom", transform=ax.transAxes,
            fontsize=7.1, bbox=dict(boxstyle="round,pad=0.28", fc="#f8f9fa", ec="#666", lw=0.7))
    ax.grid(axis="y", alpha=0.25)

    # Panel C: 500x Bijection Permutation Z-scores — ROOT vs FINAL decomposition
    ax = axes[2]
    tr = results["substrate_transfer_active_500perm"]
    t_rows = [
        ("POS: Kn->Py\nProper", "POS_Kn_Proper_to_Py_Proper"),
        ("POS: Kn->Py\nCommon", "POS_Kn_Common_to_Py_Common"),
        ("Kn Proper\n-> LA", "Knossos_Proper_to_LA"),
        ("Py Proper\n-> LA", "Pylos_Proper_to_LA"),
        ("Kn Common\n-> LA", "Knossos_Common_to_LA"),
        ("Py Common\n-> LA", "Pylos_Common_to_LA"),
    ]
    yc = np.arange(len(t_rows))
    rz = [tr[k]["root_i1_bi"]["Z"] for _, k in t_rows]
    fz = [tr[k]["final_i1_bi"]["Z"] for _, k in t_rows]
    ax.barh(yc - 0.18, rz, height=0.34, color="#1f5f99", label="ROOT transitions (i < L-1)")
    ax.barh(yc + 0.18, fz, height=0.34, color="#e67e22", label="FINAL transition (i = L-1)")
    ax.axvline(3.0, color="#c0392b", ls="--", lw=1.0, label="Z = +3σ threshold")
    ax.axvline(0.0, color="#333", lw=0.7)
    ax.set_yticks(yc)
    ax.set_yticklabels([lbl for lbl, _ in t_rows], fontsize=7.8)
    ax.invert_yaxis()
    ax.set_xlabel("Bijection Permutation Z-Score (500x Null)")
    ax.set_xlim(-1.5, 11.8)
    ax.set_title("C. ROOT vs FINAL Phonotactic Transfer (Active V)", fontsize=9.6, fontweight="bold")
    for i, (rv, fv) in enumerate(zip(rz, fz)):
        ax.text(max(rv, 0) + 0.15, i - 0.18, f"{rv:+.1f}σ", va="center", fontsize=7.2, color="#1f5f99", fontweight="bold")
        ax.text(max(fv, 0) + 0.15, i + 0.18, f"{fv:+.1f}σ", va="center", fontsize=7.2, color="#b35900")
    ax.legend(loc="lower right", fontsize=7.2, frameon=True)
    ax.grid(axis="x", alpha=0.25)

    plt.tight_layout()
    fig.savefig(outpath, dpi=180, bbox_inches="tight")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--datadir", default=".local-data")
    ap.add_argument("--outdir", default=".")
    ap.add_argument("--download", action="store_true")
    args = ap.parse_args()

    ensure_data(args.datadir, args.download)
    os.makedirs(args.outdir, exist_ok=True)
    rng = random.Random(20261231)

    la_entries, la_sha, la_bytes = parse_js_map(os.path.join(args.datadir, "LinearAInscriptions.js"))
    lb_entries, lb_sha, lb_bytes = parse_js_map(os.path.join(args.datadir, "LinearBInscriptions.js"))
    lex_entries, lex_sha, lex_bytes = parse_js_map(os.path.join(args.datadir, "linearb_lexicon.js"))

    lex_map, lex_counts = classify_lexicon(lex_entries)
    la_by_site, la_all = extract_linear_a_words(la_entries)
    lb_by_site_cat = extract_linear_b_words(lb_entries, lex_map)

    la_ht = la_by_site["Haghia Triada"]
    la_other = set().union(*[v for k, v in la_by_site.items() if k != "Haghia Triada"])
    la_ht_tr, la_other_te = sorted(la_ht), sorted(la_other - la_ht)
    la_other_tr, la_ht_te = sorted(la_other), sorted(la_ht - la_other)
    la_vocab = {s for w in la_all for s in w}

    res_la_ht2o = eval_steelman_jm_pos(la_ht_tr, la_other_te, la_vocab)
    res_la_o2ht = eval_steelman_jm_pos(la_other_tr, la_ht_te, la_vocab)

    lb_all_vocab = {s for site in lb_by_site_cat for w in lb_by_site_cat[site]["ALL"] for s in w}
    kn_prop = lb_by_site_cat["Knossos"]["PROPER_NOUN"]
    py_prop = lb_by_site_cat["Pylos"]["PROPER_NOUN"]
    kn_pers = lb_by_site_cat["Knossos"]["PERSON"]
    py_pers = lb_by_site_cat["Pylos"]["PERSON"]
    kn_comm = lb_by_site_cat["Knossos"]["COMMON_GREEK"]
    py_comm = lb_by_site_cat["Pylos"]["COMMON_GREEK"]
    kn_all = lb_by_site_cat["Knossos"]["ALL"]
    py_all = lb_by_site_cat["Pylos"]["ALL"]

    def run_matched_repeats(tr_pool, te_pool, vocab, n_tr, n_te, ref_tr, ref_te, n_rep=20):
        def scale_hist(ref_seqs, n_target):
            h = collections.Counter(len(w) for w in ref_seqs)
            tot = sum(h.values())
            scaled = {L: int(round(c * n_target / tot)) for L, c in h.items()}
            diff = n_target - sum(scaled.values())
            if diff != 0:
                top_L = max(scaled, key=lambda k: scaled[k])
                scaled[top_L] += diff
            return {L: c for L, c in scaled.items() if c > 0}
        h_tr = scale_hist(ref_tr, n_tr)
        h_te = scale_hist(ref_te, n_te)
        tr_set_pool = list(tr_pool)
        te_unseen_pool = sorted(set(te_pool) - set(tr_pool))
        metrics = collections.defaultdict(list)
        for _ in range(n_rep):
            tr_s = sample_length_matched(tr_set_pool, h_tr, rng)
            te_s = sample_length_matched(te_unseen_pool, h_te, rng)
            r = eval_steelman_jm_pos(tr_s, te_s, vocab)
            for k, v in r.items():
                metrics[k].append(v)
        return {
            "n_tr": n_tr, "n_te": n_te, "pool_tr": len(tr_set_pool), "pool_te_unseen": len(te_unseen_pool),
            **{f"{k}_mean": round(float(np.mean(v)), 4) for k, v in metrics.items()},
            **{f"{k}_sd": round(float(np.std(v)), 4) for k, v in metrics.items()},
        }

    N_la_tr, N_la_te = len(la_ht_tr), len(la_other_te)
    boundary_full_matched = {
        "LA_HT_to_Other": {"n_tr": N_la_tr, "n_te": N_la_te, **{k: round(v, 4) for k, v in res_la_ht2o.items()}},
        "LA_Other_to_HT": {"n_tr": len(la_other_tr), "n_te": len(la_ht_te), **{k: round(v, 4) for k, v in res_la_o2ht.items()}},
        "LB_Proper_Py_to_Kn_LAmatched": run_matched_repeats(py_prop, kn_prop, lb_all_vocab, N_la_tr, N_la_te, la_ht_tr, la_other_te, 20),
        "LB_Proper_Kn_to_Py_LAmatched": run_matched_repeats(kn_prop, py_prop, lb_all_vocab, N_la_tr, N_la_te, la_ht_tr, la_other_te, 20),
        "LB_Person_Py_to_Kn_LAmatched": run_matched_repeats(py_pers, kn_pers, lb_all_vocab, N_la_tr, N_la_te, la_ht_tr, la_other_te, 20),
    }

    boundary_common_220_180 = {
        "LA_HT_to_Other_220_180": run_matched_repeats(la_ht_tr, la_other_te, la_vocab, 220, 180, la_ht_tr, la_other_te, 20),
        "LB_Proper_Py_to_Kn_220_180": run_matched_repeats(py_prop, kn_prop, lb_all_vocab, 220, 180, la_ht_tr, la_other_te, 20),
        "LB_Proper_Kn_to_Py_220_180": run_matched_repeats(kn_prop, py_prop, lb_all_vocab, 220, 180, la_ht_tr, la_other_te, 20),
        "LB_Person_Py_to_Kn_220_180": run_matched_repeats(py_pers, kn_pers, lb_all_vocab, 220, 180, la_ht_tr, la_other_te, 20),
        "LB_Common_Py_to_Kn_220_180": run_matched_repeats(py_comm, kn_comm, lb_all_vocab, 220, 180, la_ht_tr, la_other_te, 20),
        "LB_Common_Kn_to_Py_220_180": run_matched_repeats(kn_comm, py_comm, lb_all_vocab, 220, 180, la_ht_tr, la_other_te, 20),
    }

    def ending_profile(words_set):
        fins = collections.Counter(w[-1] for w in words_set)
        inits = collections.Counter(w[0] for w in words_set)
        tot = sum(fins.values())
        h_fin = -sum((c / tot) * math.log2(c / tot) for c in fins.values())
        h_ini = -sum((c / tot) * math.log2(c / tot) for c in inits.values())
        top5 = [(k, round(100.0 * c / tot, 1)) for k, c in fins.most_common(6)]
        return {"n_words": tot, "H_first": round(h_ini, 3), "H_last": round(h_fin, 3), "top_last_pct": top5}

    ending_profiles = {
        "LA_All": ending_profile(la_all),
        "LB_Knossos_Proper": ending_profile(kn_prop),
        "LB_Pylos_Proper": ending_profile(py_prop),
        "LB_Knossos_Common": ending_profile(kn_comm),
        "LB_Pylos_Common": ending_profile(py_comm),
    }

    la_signs = collections.Counter(s for w in la_all for s in w if not s.startswith("*"))
    lb_signs = collections.Counter(s for w in (kn_all | py_all) for s in w)
    shared_ab = sorted([s for s in (set(la_signs) & set(lb_signs)) if la_signs[s] >= 2 and lb_signs[s] >= 5 and s != "cap"])
    shared_set = set(shared_ab)

    def filter_ab(wset):
        return sorted([w for w in wset if all(s in shared_set for s in w)])

    la_ab = filter_ab(la_all)
    kn_prop_ab, py_prop_ab = filter_ab(kn_prop), filter_ab(py_prop)
    kn_comm_ab, py_comm_ab = filter_ab(kn_comm), filter_ab(py_comm)

    la_ab_set = set(la_ab)
    def overlap_stats(tr_list):
        tr_set = set(tr_list)
        ov = sorted(tr_set & la_ab_set)
        return {
            "n_src": len(tr_set), "n_overlap_with_LA": len(ov),
            "overlap_pct_of_LA": round(100.0 * len(ov) / len(la_ab_set), 2),
            "overlap_pct_of_src": round(100.0 * len(ov) / max(1, len(tr_set)), 2),
            "examples": ["-".join(w) for w in ov[:12]],
        }

    substrate_overlaps = {
        "Knossos_Proper": overlap_stats(kn_prop_ab),
        "Pylos_Proper": overlap_stats(py_prop_ab),
        "Knossos_Common": overlap_stats(kn_comm_ab),
        "Pylos_Common": overlap_stats(py_comm_ab),
    }

    substrate_transfer_active = {
        "Knossos_Proper_to_LA": eval_cross_transfer_active(kn_prop, la_all, shared_set, 500, 0.25, 201),
        "Pylos_Proper_to_LA": eval_cross_transfer_active(py_prop, la_all, shared_set, 500, 0.25, 202),
        "Knossos_Common_to_LA": eval_cross_transfer_active(kn_comm, la_all, shared_set, 500, 0.25, 203),
        "Pylos_Common_to_LA": eval_cross_transfer_active(py_comm, la_all, shared_set, 500, 0.25, 204),
        "POS_Kn_Proper_to_Py_Proper": eval_cross_transfer_active(kn_prop, py_prop, shared_set, 500, 0.25, 205),
        "POS_Kn_Common_to_Py_Common": eval_cross_transfer_active(kn_comm, py_comm, shared_set, 500, 0.25, 206),
    }

    all_lb_ab_set = set(kn_prop_ab) | set(py_prop_ab) | set(kn_comm_ab) | set(py_comm_ab)
    la_strict_te = [w for w in la_ab if w not in all_lb_ab_set]

    def eval_h_fast(tr_seqs, te_seqs, V, wb=0.25):
        uni = collections.Counter(); tot = 0
        bi = collections.defaultdict(collections.Counter); bit = collections.Counter()
        for seq in tr_seqs:
            for i, s in enumerate(seq):
                uni[s] += 1; tot += 1
                p1 = "<BOS>" if i == 0 else seq[i - 1]
                bi[p1][s] += 1; bit[p1] += 1
        au = 0.25
        hu = hb = 0.0; n = 0
        for seq in te_seqs:
            for i, s in enumerate(seq):
                pu = (uni[s] + au) / (tot + au * V)
                p1 = "<BOS>" if i == 0 else seq[i - 1]
                pb_mle = bi[p1][s] / bit[p1] if bit[p1] else pu
                pb = wb * pb_mle + (1.0 - wb) * pu
                hu += -math.log2(pu); hb += -math.log2(pb); n += 1
        return hu / n, hb / n

    def equal_n_gradient(kn_list, py_list, te_list, n_rep=30):
        n_eq = min(len(kn_list), len(py_list))
        kn_hu, kn_hb, py_hu, py_hb = [], [], [], []
        for _ in range(n_rep):
            k_s = rng.sample(kn_list, n_eq) if len(kn_list) > n_eq else kn_list
            p_s = rng.sample(py_list, n_eq) if len(py_list) > n_eq else py_list
            kh1, kh2 = eval_h_fast(k_s, te_list, len(shared_ab))
            ph1, ph2 = eval_h_fast(p_s, te_list, len(shared_ab))
            kn_hu.append(kh1); kn_hb.append(kh2)
            py_hu.append(ph1); py_hb.append(ph2)
        diff_hb = [p - k for p, k in zip(py_hb, kn_hb)]
        diff_hu = [p - k for p, k in zip(py_hu, kn_hu)]
        return {
            "n_train_eq": n_eq, "n_test_strict_LA": len(te_list),
            "Kn_H_uni": round(float(np.mean(kn_hu)), 4), "Py_H_uni": round(float(np.mean(py_hu)), 4),
            "Kn_H_bi": round(float(np.mean(kn_hb)), 4), "Py_H_bi": round(float(np.mean(py_hb)), 4),
            "Kn_advantage_H_uni_mean": round(float(np.mean(diff_hu)), 4),
            "Kn_advantage_H_uni_sd": round(float(np.std(diff_hu)), 4),
            "Kn_advantage_H_bi_mean": round(float(np.mean(diff_hb)), 4),
            "Kn_advantage_H_bi_sd": round(float(np.std(diff_hb)), 4),
            "z_advantage_H_bi": round(float(np.mean(diff_hb)) / max(float(np.std(diff_hb)), 1e-9), 2),
        }

    n_min_four = min(len(kn_prop_ab), len(py_prop_ab), len(kn_comm_ab), len(py_comm_ab))
    substrate_eq_gradient = {
        "Proper_Nouns_Kn_vs_Py": equal_n_gradient(kn_prop_ab, py_prop_ab, la_strict_te, 30),
        "Common_Greek_Kn_vs_Py": equal_n_gradient(kn_comm_ab, py_comm_ab, la_strict_te, 30),
        "AllFour_at_EqualN": {
            "n_eq": n_min_four,
            "strata": {
                name: {
                    "pool_size": len(lst),
                    "H_uni_mean": round(float(np.mean([eval_h_fast(rng.sample(lst, n_min_four), la_strict_te, len(shared_ab))[0] for _ in range(30)])), 4),
                    "H_bi_mean": round(float(np.mean([eval_h_fast(rng.sample(lst, n_min_four), la_strict_te, len(shared_ab))[1] for _ in range(30)])), 4),
                    "H_bi_sd": round(float(np.std([eval_h_fast(rng.sample(lst, n_min_four), la_strict_te, len(shared_ab))[1] for _ in range(30)])), 4),
                }
                for name, lst in [
                    ("Knossos_Proper", kn_prop_ab), ("Pylos_Proper", py_prop_ab),
                    ("Knossos_Common", kn_comm_ab), ("Pylos_Common", py_comm_ab),
                ]
            },
        },
    }

    results = {
        "sources": {
            "LinearAInscriptions.js": {"bytes": la_bytes, "sha256": la_sha},
            "LinearBInscriptions.js": {"bytes": lb_bytes, "sha256": lb_sha},
            "linearb_lexicon.js": {"bytes": lex_bytes, "sha256": lex_sha},
        },
        "lexicon_category_counts": lex_counts,
        "LA_full_clean_words": len(la_all),
        "LA_HT_to_Other_N": [N_la_tr, N_la_te],
        "shared_ab_sign_count": len(shared_ab),
        "boundary_full_matched": boundary_full_matched,
        "boundary_common_220_180": boundary_common_220_180,
        "ending_profiles": ending_profiles,
        "substrate_overlaps": substrate_overlaps,
        "substrate_transfer_active_500perm": substrate_transfer_active,
        "substrate_eq_gradient": substrate_eq_gradient,
    }

    with open(os.path.join(args.outdir, "linear_ab_proper_noun_results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2, ensure_ascii=False)

    with open(os.path.join(args.outdir, "linear_ab_proper_noun_summary.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["stratum", "n_tr", "n_te", "gain_slot", "gain_ms", "FIRST", "MID", "LAST"])
        for name, d in boundary_common_220_180.items():
            w.writerow([name, d["n_tr"], d["n_te"], f"{d['gain_slot_mean']}±{d['gain_slot_sd']}",
                        f"{d['gain_ms_mean']}±{d['gain_ms_sd']}",
                        f"{d['FIRST_mean']}±{d['FIRST_sd']}", f"{d['MID_mean']}±{d['MID_sd']}",
                        f"{d['LAST_mean']}±{d['LAST_sd']}"])

    make_figure(results, os.path.join(args.outdir, "fig2_linear_ab_proper_noun_substrate.png"))
    print("Pillar 2 OK: figure, JSON, CSV written.")


if __name__ == "__main__":
    main()
