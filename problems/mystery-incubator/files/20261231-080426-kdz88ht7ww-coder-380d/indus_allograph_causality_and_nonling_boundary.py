#!/usr/bin/env python3
"""
Pillar 2 (Route B Round 2): Causal Validation of Indus Paleographic Allograph Maps
(Mahadevan-1977 / Parpola / Canon-229 vs 100x Partition-Matched Random Merges)
and Multi-Corpus Real Non-Linguistic Boundary Calibration (Pre-Columbian Inka Khipus,
European Heraldic Blazons, Archaic Numerals, and Isolated Rongorongo).
======================================================================================
Exp 2A (Causal Paleographic Allograph Test):
  Decomposes the change Metric(M) - Metric(ICIT-641) into:
    (1) Vocabulary-shrinkage sparsity bias: E[Metric(M_rand)] - Metric(ICIT-641)
    (2) True paleographic allograph gain:   Metric(M) - E[Metric(M_rand)]
  using BOTH 100x uniform random equal-partition merges AND 100x frequency-quartile-
  stratified random equal-partition merges for Parpola-396, Mahadevan-M77, and Canon-229.

Exp 2B (Real Historical Non-Linguistic Boundary Calibration):
  Unified held-out cross-site/cross-provenience evaluation across 11 authentic corpora
  (Indus x3, Deciphered Natural Language x3, Real Non-Linguistic x5 including newly
  added Pre-Columbian Inka Khipu Color Clusters, Inka Khipu Knot-Tier Sequences, and
  European Heraldic Blazons), with both full cross-site splits AND strictly length- and
  sample-size-matched splits (L in [3,8], N_tr=300, N_te=200, 20 repeats).

Usage:
  python indus_allograph_causality_and_nonling_boundary.py --datadir .local-data --outdir .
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
import sqlite3
import zipfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


# ---------------------------------------------------------------------------
# Core held-out sequence metrics (exact zero-leakage Jelinek-Mercer framework)
# ---------------------------------------------------------------------------

def pos_bin(i: int, L: int) -> int:
    if i == 0:
        return 0
    if i == L - 1:
        return 4
    if i == 1:
        return 1
    if i == L - 2:
        return 3
    return 2


def fit_lm_counts(seqs):
    uni = collections.Counter()
    bi = collections.defaultdict(collections.Counter)
    bi_tot = collections.Counter()
    tri = collections.defaultdict(collections.Counter)
    tri_tot = collections.Counter()
    slot = [collections.Counter() for _ in range(5)]
    slot_tot = [0] * 5
    tot = 0
    for s in seqs:
        L = len(s)
        for i, tok in enumerate(s):
            uni[tok] += 1
            tot += 1
            b = pos_bin(i, L)
            slot[b][tok] += 1
            slot_tot[b] += 1
            prev = "<BOS>" if i == 0 else s[i - 1]
            bi[prev][tok] += 1
            bi_tot[prev] += 1
            if i >= 2:
                ctx2 = (s[i - 2], s[i - 1])
                tri[ctx2][tok] += 1
                tri_tot[ctx2] += 1
    return {
        "uni": uni, "tot": tot, "V": max(len(uni) + 1, 2),
        "bi": bi, "bi_tot": bi_tot,
        "tri": tri, "tri_tot": tri_tot,
        "slot": slot, "slot_tot": slot_tot,
    }


def eval_models_on_test(lm, test_seqs, lam_slot=0.75, lam_bi=0.65, lam_tri=0.25, alpha_u=0.5, alpha_b=0.5):
    """Evaluate Unigram, Slot, Bigram, Mix(Slot+Bi), and Tri(w_tri) cross-entropies (bits/tok)."""
    uni, tot, V = lm["uni"], lm["tot"], lm["V"]
    bi, bi_tot = lm["bi"], lm["bi_tot"]
    tri, tri_tot = lm["tri"], lm["tri_tot"]
    slot, slot_tot = lm["slot"], lm["slot_tot"]

    denom_u = tot + alpha_u * V
    h_uni = h_slot = h_bi = h_mix = 0.0
    n_all = 0
    h_bi_i2 = h_mix_i2 = h_tri_i2 = 0.0
    n_i2 = 0

    for s in test_seqs:
        L = len(s)
        for i, tok in enumerate(s):
            pu = (uni.get(tok, 0) + alpha_u) / denom_u
            b = pos_bin(i, L)
            if slot_tot[b] > 0:
                ps = lam_slot * (slot[b].get(tok, 0) / slot_tot[b]) + (1.0 - lam_slot) * pu
            else:
                ps = pu

            prev = "<BOS>" if i == 0 else s[i - 1]
            c_prev = bi_tot.get(prev, 0)
            if c_prev > 0:
                pb = lam_bi * (bi[prev].get(tok, 0) / c_prev) + (1.0 - lam_bi) * pu
            else:
                pb = pu

            pm = 0.5 * ps + 0.5 * pb

            h_uni -= math.log2(pu)
            h_slot -= math.log2(ps)
            h_bi -= math.log2(pb)
            h_mix -= math.log2(pm)
            n_all += 1

            if i >= 2:
                ctx2 = (s[i - 2], s[i - 1])
                c2 = tri_tot.get(ctx2, 0)
                if c2 > 0:
                    pt = lam_tri * (tri[ctx2].get(tok, 0) / c2) + (1.0 - lam_tri) * pb
                else:
                    pt = pb
                h_bi_i2 -= math.log2(pb)
                h_mix_i2 -= math.log2(pm)
                h_tri_i2 -= math.log2(pt)
                n_i2 += 1

    if n_all == 0:
        return None
    res = {
        "H_uni": h_uni / n_all,
        "H_slot": h_slot / n_all,
        "H_bi": h_bi / n_all,
        "H_mix": h_mix / n_all,
        "Slot": (h_uni - h_slot) / n_all,
        "Bi": (h_uni - h_bi) / n_all,
        "Mix_Slot": (h_slot - h_mix) / n_all,
        "n_tok": n_all,
        "n_i2": n_i2,
    }
    if n_i2 > 0:
        res["Tri_gt_Bi_fix"] = (h_bi_i2 - h_tri_i2) / n_i2
    else:
        res["Tri_gt_Bi_fix"] = 0.0
    return res


def tune_tri_weight_and_eval(train_seqs, test_seqs, rng, n_boot=500):
    """Zero-leakage internal 80/20 train-val split to tune w_tri in [0, 0.05..0.50], eval on test."""
    idx = list(range(len(train_seqs)))
    rng.shuffle(idx)
    cut = max(1, int(0.8 * len(idx)))
    sub_tr = [train_seqs[i] for i in idx[:cut]]
    sub_va = [train_seqs[i] for i in idx[cut:]]
    lm_sub = fit_lm_counts(sub_tr)
    best_w, best_g = 0.0, -1e9
    for w in [0.0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.35, 0.50]:
        r = eval_models_on_test(lm_sub, sub_va, lam_tri=w)
        if r and r["Tri_gt_Bi_fix"] > best_g:
            best_g = r["Tri_gt_Bi_fix"]
            best_w = w
    lm_full = fit_lm_counts(train_seqs)
    # Per-sequence Tri > Bi for bootstrap CI
    per_seq = []
    uni, tot, V = lm_full["uni"], lm_full["tot"], lm_full["V"]
    bi, bi_tot = lm_full["bi"], lm_full["bi_tot"]
    tri, tri_tot = lm_full["tri"], lm_full["tri_tot"]
    denom_u = tot + 0.5 * V
    for s in test_seqs:
        if len(s) < 3:
            continue
        db = 0.0
        cnt = 0
        for i in range(2, len(s)):
            tok = s[i]
            pu = (uni.get(tok, 0) + 0.5) / denom_u
            prev = s[i - 1]
            c_prev = bi_tot.get(prev, 0)
            pb = (0.65 * (bi[prev].get(tok, 0) / c_prev) + 0.35 * pu) if c_prev > 0 else pu
            ctx2 = (s[i - 2], prev)
            c2 = tri_tot.get(ctx2, 0)
            pt = (best_w * (tri[ctx2].get(tok, 0) / c2) + (1.0 - best_w) * pb) if c2 > 0 else pb
            db += (-math.log2(pb)) - (-math.log2(pt))
            cnt += 1
        per_seq.append((db, cnt))
    if not per_seq:
        return best_w, 0.0, [0.0, 0.0]
    tot_db = sum(x[0] for x in per_seq)
    tot_c = sum(x[1] for x in per_seq)
    point = tot_db / tot_c
    boots = []
    n_ps = len(per_seq)
    arr_db = np.array([x[0] for x in per_seq])
    arr_c = np.array([x[1] for x in per_seq])
    np_rng = np.random.default_rng(20261231)
    idxs = np_rng.integers(0, n_ps, size=(n_boot, n_ps))
    boots = arr_db[idxs].sum(axis=1) / np.maximum(arr_c[idxs].sum(axis=1), 1)
    ci = [float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))]
    return best_w, float(point), ci


def bwd_fwd_asymmetry(train_seqs, test_seqs):
    lm_f = fit_lm_counts(train_seqs)
    rf = eval_models_on_test(lm_f, test_seqs)
    lm_b = fit_lm_counts([tuple(reversed(s)) for s in train_seqs])
    rb = eval_models_on_test(lm_b, [tuple(reversed(s)) for s in test_seqs])
    if not rf or not rb:
        return 0.0
    return rb["Bi"] - rf["Bi"]


def topk_dag_purity(train_seqs, test_seqs, K=15, n_perm=200, rng=None):
    """Identify Top-K final signs on train ONLY, fit topological order on train, evaluate on test."""
    fin = collections.Counter(s[-1] for s in train_seqs if len(s) >= 2)
    topk = [k for k, _ in fin.most_common(K)]
    if len(topk) < 4:
        return {"purity": 0.0, "z": 0.0, "n_pairs": 0}
    top_set = set(topk)
    # Count ordered pairs on train
    tr_ord = collections.Counter()
    for s in train_seqs:
        pos = [x for x in s if x in top_set]
        for i in range(len(pos)):
            for j in range(i + 1, len(pos)):
                if pos[i] != pos[j]:
                    tr_ord[(pos[i], pos[j])] += 1
    # Greedy + 2-opt topological order maximizing forward pair counts on train
    # Initialize by mean relative position on train
    rel_pos = collections.defaultdict(list)
    for s in train_seqs:
        L = len(s)
        for i, x in enumerate(s):
            if x in top_set:
                rel_pos[x].append(i / max(L - 1, 1))
    order = sorted(topk, key=lambda x: np.mean(rel_pos[x]) if rel_pos[x] else 0.5)

    def score_order(ord_list, pair_cnt):
        rk = {x: i for i, x in enumerate(ord_list)}
        good = sum(c for (a, b), c in pair_cnt.items() if rk[a] < rk[b])
        return good

    improved = True
    while improved:
        improved = False
        cur = score_order(order, tr_ord)
        for i in range(len(order)):
            for j in range(i + 1, len(order)):
                order[i], order[j] = order[j], order[i]
                sc = score_order(order, tr_ord)
                if sc > cur:
                    cur = sc
                    improved = True
                else:
                    order[i], order[j] = order[j], order[i]

    rk = {x: i for i, x in enumerate(order)}

    def eval_purity(seqs):
        good = tot = 0
        for s in seqs:
            pos = [x for x in s if x in top_set]
            for i in range(len(pos)):
                for j in range(i + 1, len(pos)):
                    if pos[i] != pos[j]:
                        tot += 1
                        if rk[pos[i]] < rk[pos[j]]:
                            good += 1
        return (good / tot if tot > 0 else 0.0), tot

    obs_p, n_pairs = eval_purity(test_seqs)
    if n_pairs == 0 or rng is None:
        return {"purity": obs_p, "z": 0.0, "n_pairs": n_pairs}
    nulls = []
    for _ in range(n_perm):
        shuf = []
        for s in test_seqs:
            lst = list(s)
            rng.shuffle(lst)
            shuf.append(tuple(lst))
        p, _ = eval_purity(shuf)
        nulls.append(p)
    mu, sd = float(np.mean(nulls)), float(np.std(nulls))
    z = (obs_p - mu) / sd if sd > 0 else 0.0
    return {"purity": obs_p, "z": z, "n_pairs": n_pairs, "null_mean": mu}


def sample_slot_surrogate(seqs, rng):
    """Exact fixed-slot surrogate preserving length distribution and per-bin marginals."""
    by_bin = [collections.Counter() for _ in range(5)]
    for s in seqs:
        L = len(s)
        for i, tok in enumerate(s):
            by_bin[pos_bin(i, L)][tok] += 1
    tables = []
    for c in by_bin:
        items = list(c.keys())
        w = np.array(list(c.values()), dtype=float)
        cdf = np.cumsum(w / w.sum()) if len(items) else np.array([])
        tables.append((items, cdf))
    out = []
    for s in seqs:
        L = len(s)
        ns = []
        for i in range(L):
            items, cdf = tables[pos_bin(i, L)]
            u = rng.random()
            idx = int(np.searchsorted(cdf, u))
            if idx >= len(items):
                idx = len(items) - 1
            ns.append(items[idx])
        out.append(tuple(ns))
    return out


def sample_markov1_surrogate(train_seqs, test_seqs, rng):
    """Exact 1st-order Markov surrogate preserving exact start distribution, 1st-order transitions, and lengths."""
    all_seqs = train_seqs + test_seqs
    starts = collections.Counter(s[0] for s in all_seqs)
    trans = collections.defaultdict(collections.Counter)
    for s in all_seqs:
        for i in range(len(s) - 1):
            trans[s[i]][s[i + 1]] += 1
    uni = collections.Counter(tok for s in all_seqs for tok in s)

    def mk_tab(c):
        ks = list(c.keys())
        w = np.array(list(c.values()), dtype=float)
        return ks, np.cumsum(w / w.sum())

    st_tab = mk_tab(starts)
    u_tab = mk_tab(uni)
    tr_tabs = {k: mk_tab(v) for k, v in trans.items()}

    def draw(tab):
        ks, cdf = tab
        idx = int(np.searchsorted(cdf, rng.random()))
        return ks[min(idx, len(ks) - 1)]

    def gen(ref):
        out = []
        for s in ref:
            L = len(s)
            seq = [draw(st_tab)]
            for _ in range(L - 1):
                nxt = draw(tr_tabs[seq[-1]]) if seq[-1] in tr_tabs else draw(u_tab)
                seq.append(nxt)
            out.append(tuple(seq))
        return out

    return gen(train_seqs), gen(test_seqs)


def evaluate_corpus_full(name, train_seqs, test_seqs, rng, n_slot_null=30, n_m1_null=50, n_dag_perm=200):
    lm = fit_lm_counts(train_seqs)
    ev = eval_models_on_test(lm, test_seqs)
    asym = bwd_fwd_asymmetry(train_seqs, test_seqs)
    dag = topk_dag_purity(train_seqs, test_seqs, K=15, n_perm=n_dag_perm, rng=rng)
    best_w, tri_tuned, tri_ci = tune_tri_weight_and_eval(train_seqs, test_seqs, rng, n_boot=500)

    # Slot-surrogate null for Mix-Slot
    ms_null = []
    for _ in range(n_slot_null):
        s_tr = sample_slot_surrogate(train_seqs, rng)
        s_te = sample_slot_surrogate(test_seqs, rng)
        r = eval_models_on_test(fit_lm_counts(s_tr), s_te)
        if r:
            ms_null.append(r["Mix_Slot"])
    ms_mu, ms_sd = float(np.mean(ms_null)), float(np.std(ms_null))
    ms_z = (ev["Mix_Slot"] - ms_mu) / ms_sd if ms_sd > 1e-9 else 0.0

    # Exact Markov-1 surrogate null for fixed-weight Tri > Bi (w=0.25)
    m1_null = []
    for _ in range(n_m1_null):
        m_tr, m_te = sample_markov1_surrogate(train_seqs, test_seqs, rng)
        r = eval_models_on_test(fit_lm_counts(m_tr), m_te, lam_tri=0.25)
        if r:
            m1_null.append(r["Tri_gt_Bi_fix"])
    m1_mu, m1_sd = float(np.mean(m1_null)), float(np.std(m1_null))
    fix_ex = ev["Tri_gt_Bi_fix"] - m1_mu
    fix_z = fix_ex / m1_sd if m1_sd > 1e-9 else 0.0
    fix_p = (1 + sum(1 for x in m1_null if x >= ev["Tri_gt_Bi_fix"])) / (len(m1_null) + 1)

    V_all = len(set(t for s in train_seqs + test_seqs for t in s))
    return {
        "name": name,
        "V": V_all,
        "n_train": len(train_seqs),
        "n_test": len(test_seqs),
        "mean_len": float(np.mean([len(s) for s in train_seqs + test_seqs])),
        "Slot": ev["Slot"],
        "Bi": ev["Bi"],
        "Mix_Slot": ev["Mix_Slot"],
        "Mix_Slot_Z": ms_z,
        "Asym_BF": asym,
        "DAG_purity": dag["purity"],
        "DAG_Z": dag["z"],
        "DAG_pairs": dag["n_pairs"],
        "Tri_best_w": best_w,
        "Tri_tuned": tri_tuned,
        "Tri_tuned_CI": tri_ci,
        "Tri_fix025_raw": ev["Tri_gt_Bi_fix"],
        "Tri_fix025_M1_null": m1_mu,
        "Tri_fix025_excess": fix_ex,
        "Tri_fix025_Z": fix_z,
        "Tri_fix025_p": fix_p,
    }


# ---------------------------------------------------------------------------
# Data Loaders (100% authentic public corpora)
# ---------------------------------------------------------------------------

def load_indus_maps(datadir: str):
    """Load ICIT-641 inscriptions plus real Mahadevan-1977, Parpola, and xlits Canon-229 maps."""
    canon_map = {}
    with open(os.path.join(datadir, "indus_xlits.csv"), encoding="utf-8") as f:
        for r in csv.DictReader(f):
            k = re.sub(r"[^0-9]", "", r["sign"])
            v = re.sub(r"[^0-9]", "", r["canonical"])
            if k and v:
                canon_map[k] = v

    m77_map = {}
    parp_map = {}
    zpath = os.path.join(datadir, "mayig_indus.zip")
    with zipfile.ZipFile(zpath) as zf:
        for name in zf.namelist():
            if "/features/P" in name and name.endswith(".json"):
                d = json.loads(zf.read(name).decode("utf-8"))
                p_id = str(d.get("id", "")).strip()
                m_list = d.get("mahadevan_graphemes") or []
                w_list = d.get("wells_graphemes") or []
                m_id = str(m_list[0]).strip() if m_list else ""
                for w in w_list:
                    digs = re.sub(r"[^0-9]", "", str(w))
                    if not digs:
                        continue
                    ws = digs.zfill(3)
                    if p_id and p_id != "P000":
                        parp_map[ws] = p_id
                    if m_id:
                        m77_map[ws] = m_id

    rows = list(csv.DictReader(open(os.path.join(datadir, "indus_inscriptions.csv"), encoding="utf-8")))
    raw_items = []
    for r in rows:
        if r.get("complete", "").strip() != "Y":
            continue
        txt = r.get("text", "").strip()
        if not txt or "/" in txt:
            continue
        toks = [re.sub(r"[^0-9]", "", t).zfill(3) for t in txt.split("-") if re.sub(r"[^0-9]", "", t)]
        if len(toks) < 2:
            continue
        site = r.get("site", "").strip()
        seq = tuple(reversed(toks))  # RTL reading order (740 at FINAL)
        raw_items.append((site, seq))

    def split_mapped(mp):
        tr, te = [], []
        seen_tr, seen_te = set(), set()
        for site, seq in raw_items:
            ms = tuple(mp.get(t, t) for t in seq)
            if "Mohenjo" in site:
                if ms not in seen_te:
                    seen_te.add(ms)
                    te.append(ms)
            else:
                if ms not in seen_tr:
                    seen_tr.add(ms)
                    tr.append(ms)
        # strict unseen split
        te = [s for s in te if s not in seen_tr]
        return tr, te

    tr_icit, te_icit = split_mapped({})
    tr_parp, te_parp = split_mapped(parp_map)
    tr_m77, te_m77 = split_mapped(m77_map)
    # Normalize canon_map keys to 3-digit zero-padded to match toks
    canon_pad = {k.zfill(3): v.zfill(3) for k, v in canon_map.items()}
    tr_canon, te_canon = split_mapped(canon_pad)
    return {
        "raw_items": raw_items,
        "maps": {"Parpola-396": parp_map, "Mahadevan-M77": m77_map, "Canon-229": canon_pad},
        "splits": {
            "Indus ICIT-641": (tr_icit, te_icit),
            "Indus Parpola-396": (tr_parp, te_parp),
            "Indus Mahadevan-M77": (tr_m77, te_m77),
            "Indus Canon-229": (tr_canon, te_canon),
        },
    }


def load_khipu(datadir: str):
    """Load authentic pre-Columbian Inka Khipu cord-color clusters AND cord knot-tier sequences."""
    con = sqlite3.connect(os.path.join(datadir, "khipu.db"))
    cur = con.cursor()
    km = {r[0]: (r[1] or "", r[2] or "") for r in cur.execute("SELECT KHIPU_ID, PROVENANCE, REGION FROM khipu_main").fetchall()}
    cord_col = {}
    for cid, c1, op1, c2 in cur.execute("SELECT CORD_ID, COLOR_CD_1, OPERATOR_1, COLOR_CD_2 FROM ascher_cord_color ORDER BY color_id").fetchall():
        if cid not in cord_col and c1 and c1.strip():
            tok = c1.strip()
            if op1 and op1.strip() and c2 and c2.strip():
                tok = f"{tok}{op1.strip()}{c2.strip()}"
            cord_col[cid] = tok

    # 1. Cord-color sequences within level-1 pendant cord clusters (L in [3, 12])
    clusters = collections.defaultdict(list)
    for kid, clid, clord, cid in cur.execute("""
        SELECT KHIPU_ID, CLUSTER_ID, CLUSTER_ORDINAL, CORD_ID
        FROM cord
        WHERE CORD_LEVEL = 1 AND CLUSTER_ID IS NOT NULL
        ORDER BY KHIPU_ID, CLUSTER_ID, CLUSTER_ORDINAL, CORD_ORDINAL
    """).fetchall():
        if cid in cord_col:
            clusters[(kid, clid)].append(cord_col[cid])

    # Cross-archaeological-site split: Non-Pachacamac -> Pachacamac (strictly disjoint khipus & unseen sequences)
    col_tr, col_te = [], []
    seen_tr, seen_te = set(), set()
    for (kid, _), seq in clusters.items():
        if not (3 <= len(seq) <= 12):
            continue
        tup = tuple(seq)
        prov = km.get(kid, ("", ""))[0]
        if prov == "Pachacamac":
            if tup not in seen_te:
                seen_te.add(tup)
                col_te.append(tup)
        else:
            if tup not in seen_tr:
                seen_tr.add(tup)
                col_tr.append(tup)
    col_te = [s for s in col_te if s not in seen_tr]

    # 2. Cord-level decimal knot sequences (knot TYPE_CODE + NUM_TURNS down each cord, L in [3, 12])
    cord_kid = dict(cur.execute("SELECT CORD_ID, KHIPU_ID FROM cord WHERE CORD_LEVEL = 1").fetchall())
    cord_knots = collections.defaultdict(list)
    for cid, tc, nt, dr in cur.execute("""
        SELECT CORD_ID, TYPE_CODE, NUM_TURNS, DIRECTION
        FROM knot
        WHERE TYPE_CODE IS NOT NULL AND TYPE_CODE != ''
        ORDER BY CORD_ID, CLUSTER_ORDINAL, KNOT_ORDINAL
    """).fetchall():
        if cid in cord_kid:
            t_str = f"{tc.strip()}_{int(nt) if nt else 0}_{(dr or 'U').strip()}"
            cord_knots[cid].append(t_str)

    kn_tr, kn_te = [], []
    kseen_tr, kseen_te = set(), set()
    for cid, seq in cord_knots.items():
        if not (3 <= len(seq) <= 12):
            continue
        tup = tuple(seq)
        prov = km.get(cord_kid[cid], ("", ""))[0]
        if prov == "Pachacamac":
            if tup not in kseen_te:
                kseen_te.add(tup)
                kn_te.append(tup)
        else:
            if tup not in kseen_tr:
                kseen_tr.add(tup)
                kn_tr.append(tup)
    kn_te = [s for s in kn_te if s not in kseen_tr]
    con.close()
    return (col_tr, col_te), (kn_tr, kn_te)


def load_heraldry(datadir: str):
    """Load CC BY-SA 4.0 Wikipedia European Heraldic Blazons (UK/IE -> Continental EU)."""
    d = json.load(open(os.path.join(datadir, "wikipedia_heraldry_armorials.json"), encoding="utf-8"))
    HERALDIC_MULTI = [
        ("per pale", "DIV_PER_PALE"), ("per fess", "DIV_PER_FESS"), ("per fesse", "DIV_PER_FESS"),
        ("per bend", "DIV_PER_BEND"), ("per chevron", "DIV_PER_CHEVRON"), ("per saltire", "DIV_PER_SALTIRE"),
        ("fleur-de-lis", "CHG_FLEUR"), ("fleur-de-lys", "CHG_FLEUR"), ("fleurs-de-lis", "CHG_FLEUR"), ("fleurs-de-lys", "CHG_FLEUR"),
        ("in chief", "POS_IN_CHIEF"), ("in base", "POS_IN_BASE"), ("in fess", "POS_IN_FESS"), ("in fesse", "POS_IN_FESS"),
        ("in pale", "POS_IN_PALE"), ("in bend", "POS_IN_BEND"), ("in saltire", "POS_IN_SALTIRE"),
        ("on a chief", "POS_ON_CHIEF"), ("on a fess", "POS_ON_FESS"), ("on a bend", "POS_ON_BEND"),
        ("on a chevron", "POS_ON_CHEVRON"), ("on a cross", "POS_ON_CROSS"), ("on a pile", "POS_ON_PILE"),
        ("on a bordure", "POS_ON_BORDURE"), ("on a canton", "POS_ON_CANTON"),
        ("double-headed", "MOD_DOUBLE_HEADED"), ("two-headed", "MOD_DOUBLE_HEADED"),
        ("cross crosslet", "CHG_CROSSLET"), ("cross patonce", "CHG_CROSS_PATONCE"), ("cross moline", "CHG_CROSS_MOLINE"),
        ("cross pattee", "CHG_CROSS_PATTEE"), ("cross patty", "CHG_CROSS_PATTEE"), ("cross fleury", "CHG_CROSS_FLEURY"),
        ("cross flory", "CHG_CROSS_FLEURY"), ("maltese cross", "CHG_CROSS_MALTESE"),
        ("passant guardant", "PST_PASS_GUARD"), ("passant gardant", "PST_PASS_GUARD"),
        ("lion rampant", "CHG_LION_RAMP"), ("lions rampant", "CHG_LION_RAMP"),
        ("lion passant", "CHG_LION_PASS"), ("lions passant", "CHG_LION_PASS"),
        ("a chief", "ORD_CHIEF"), ("a fess", "ORD_FESS"), ("a fesse", "ORD_FESS"),
        ("a bend", "ORD_BEND"), ("a pale", "ORD_PALE"), ("a chevron", "ORD_CHEVRON"),
        ("a cross", "ORD_CROSS"), ("a saltire", "ORD_SALTIRE"), ("a bordure", "ORD_BORDURE"),
        ("a border", "ORD_BORDURE"), ("a pile", "ORD_PILE"), ("a canton", "ORD_CANTON"),
    ]
    TINCTURES = {"or": "T_OR", "argent": "T_ARGENT", "gules": "T_GULES", "azure": "T_AZURE", "sable": "T_SABLE", "vert": "T_VERT", "purpure": "T_PURPURE", "ermine": "T_ERMINE", "erminois": "T_ERMINOIS", "pean": "T_PEAN", "vair": "T_VAIR", "proper": "T_PROPER", "tenne": "T_TENNE", "murrey": "T_MURREY", "sanguine": "T_SANGUINE"}
    DIVISIONS = {"quarterly": "DIV_QUARTERLY", "barry": "DIV_BARRY", "bendy": "DIV_BENDY", "paly": "DIV_PALY", "chequy": "DIV_CHEQUY", "checky": "DIV_CHEQUY", "lozengy": "DIV_LOZENGY", "gyronny": "DIV_GYRONNY", "semy": "DIV_SEMY", "seme": "DIV_SEMY", "tierced": "DIV_TIERCED", "impaling": "DIV_IMPALING", "dimidiated": "DIV_DIMID"}
    ORDINARIES = {"chief": "ORD_CHIEF", "fess": "ORD_FESS", "fesse": "ORD_FESS", "pale": "ORD_PALE", "bend": "ORD_BEND", "bendlet": "ORD_BENDLET", "chevron": "ORD_CHEVRON", "chevronel": "ORD_CHEVRON", "saltire": "ORD_SALTIRE", "cross": "ORD_CROSS", "bordure": "ORD_BORDURE", "border": "ORD_BORDURE", "pile": "ORD_PILE", "canton": "ORD_CANTON", "orle": "ORD_ORLE", "tressure": "ORD_TRESSURE", "label": "ORD_LABEL", "bar": "ORD_BAR", "bars": "ORD_BAR", "barrulet": "ORD_BAR", "flaunch": "ORD_FLAUNCH", "inescutcheon": "ORD_INESCUTCHEON", "escutcheon": "ORD_INESCUTCHEON", "pall": "ORD_PALL"}
    POSTURES = {"rampant": "PST_RAMPANT", "passant": "PST_PASSANT", "guardant": "PST_GUARDANT", "gardant": "PST_GUARDANT", "reguardant": "PST_REGUARDANT", "statant": "PST_STATANT", "sejant": "PST_SEJANT", "couchant": "PST_COUCHANT", "salient": "PST_SALIENT", "courant": "PST_COURANT", "displayed": "PST_DISPLAYED", "volant": "PST_VOLANT", "rising": "PST_RISING", "close": "PST_CLOSE", "naiant": "PST_NAIANT", "hauriant": "PST_HAURIANT", "segreant": "PST_SEGREANT", "demi": "PST_DEMI", "erased": "PST_ERASED", "couped": "PST_COUPED", "eradicated": "PST_ERADICATED", "cabossed": "PST_CABOSSED", "affronty": "PST_AFFRONTY", "addorsed": "PST_ADDORSED", "combatant": "PST_COMBATANT", "respectant": "PST_RESPECTANT", "issuant": "PST_ISSUANT"}
    LINES = {"engrailed": "LN_ENGRAILED", "invected": "LN_INVECTED", "indented": "LN_INDENTED", "dancetty": "LN_DANCETTY", "wavy": "LN_WAVY", "nebuly": "LN_NEBULY", "embattled": "LN_EMBATTLED", "raguly": "LN_RAGULY", "dovetailed": "LN_DOVETAILED", "potent": "LN_POTENT", "compony": "LN_COMPONY", "counterchanged": "LN_COUNTERCHANGED", "fimbriated": "LN_FIMBRIATED", "cotised": "LN_COTISED", "voided": "LN_VOIDED"}
    raw_chg = ["lion", "lions", "eagle", "eagles", "leopard", "leopards", "griffin", "griffins", "dragon", "dragons", "boar", "boars", "stag", "stags", "hart", "buck", "horse", "bull", "wolf", "bear", "hound", "talbot", "ram", "lamb", "sheep", "swan", "swans", "dove", "doves", "martlet", "martlets", "chough", "raven", "crow", "falcon", "hawk", "pelican", "peacock", "cock", "owl", "heron", "crane", "stork", "fish", "fishes", "dolphin", "dolphins", "salmon", "herring", "pike", "scallop", "escallop", "escallops", "shell", "bee", "bees", "serpent", "snake", "rose", "roses", "trefoil", "trefoils", "quatrefoil", "cinquefoil", "cinquefoils", "thistle", "shamrock", "oak", "tree", "trees", "branch", "leaf", "leaves", "acorn", "wheat", "garb", "garbs", "sheaf", "lily", "lilies", "vine", "grapes", "pomegranate", "pine", "palm", "olive", "mullet", "mullets", "estoile", "star", "stars", "sun", "crescent", "crescents", "annulet", "annulets", "bezant", "bezants", "plate", "plates", "roundel", "roundels", "torteau", "torteaux", "pellet", "pellets", "hurt", "hurts", "lozenge", "lozenges", "fusil", "mascle", "billet", "billets", "fountain", "crown", "crowns", "coronet", "mitre", "mitres", "crosier", "crozier", "key", "keys", "sword", "swords", "dagger", "spear", "lance", "arrow", "arrows", "bow", "axe", "battleaxe", "halberd", "hammer", "tower", "towers", "castle", "castles", "gate", "bridge", "church", "mill", "wheel", "wheels", "ship", "ships", "lymphad", "boat", "anchor", "anchors", "horn", "horns", "bugle", "bell", "bells", "book", "books", "chalice", "cup", "harp", "trumpet", "scale", "scales", "balance", "plough", "shuttle", "torch", "hand", "hands", "arm", "head", "heads", "skull", "heart", "hearts", "wing", "wings", "feather", "feathers", "maunch", "buckle", "spur", "horseshoe", "stirrup", "portcullis", "fetterlock", "caltrap", "pheon", "water-bouget", "bouget"]
    cset = set(raw_chg)
    SING = {k: "CHG_" + (k[:-2] if k.endswith("es") and k[:-2] in cset else (k[:-1] if k.endswith("s") and k[:-1] in cset else k)).upper() for k in raw_chg}
    NUMS = {"two": "NUM_2", "three": "NUM_3", "four": "NUM_4", "five": "NUM_5", "six": "NUM_6", "seven": "NUM_7", "eight": "NUM_8", "nine": "NUM_9", "ten": "NUM_10"}
    REL = {"between": "REL_BETWEEN", "charged": "REL_CHARGED", "overall": "REL_OVERALL", "within": "REL_WITHIN", "surmounted": "REL_SURMOUNTED", "supporting": "REL_SUPPORTING", "holding": "REL_HOLDING", "armed": "REL_ARMED", "langued": "REL_LANGUED", "crowned": "REL_CROWNED", "collared": "REL_COLLARED", "gorged": "REL_GORGED", "chained": "REL_CHAINED", "barbed": "REL_BARBED", "seeded": "REL_SEEDED", "slipped": "REL_SLIPPED", "leaved": "REL_LEAVED"}
    LEX = {}
    for m in (TINCTURES, DIVISIONS, ORDINARIES, POSTURES, LINES, SING, NUMS, REL):
        LEX.update(m)

    def clean_wiki(s):
        s = re.sub(r"<ref[^>]*>.*?</ref>", " ", s, flags=re.S)
        s = re.sub(r"<ref[^/>]*/>", " ", s)
        s = re.sub(r"\[\[(?:File|Image):[^\]]+\]\]", " ", s, flags=re.I)
        s = re.sub(r"\[\[[^|\]]+\|([^\]]+)\]\]", r"\1", s)
        s = re.sub(r"\[\[([^\]]+)\]\]", r"\1", s)
        s = re.sub(r"\{\{[^}]+\}\}", " ", s)
        s = re.sub(r"''+", " ", s)
        return s

    def extract(pages_dict):
        seqs, seen = [], set()
        for _, wt in pages_dict.items():
            txt = clean_wiki(wt)
            for line in txt.splitlines():
                for cell in re.split(r"\|\|", line):
                    cell = re.sub(r"^[\s|*:#!]+", "", cell).strip()
                    if not (12 <= len(cell) <= 600):
                        continue
                    cell = re.sub(r"^(?:blazon|escutcheon|arms|shield|coat of arms)\s*:\s*", "", cell, flags=re.I)
                    tmp = cell.lower()
                    for pat, tok in HERALDIC_MULTI:
                        tmp = re.sub(r"\b" + re.escape(pat) + r"\b", " " + tok + " ", tmp)
                    words = re.findall(r"[A-Z0-9_]+|[a-z-]+", tmp)
                    toks = [w if w.startswith(("DIV_", "CHG_", "POS_", "MOD_", "PST_", "ORD_")) else LEX[w]
                            for w in words if w.startswith(("DIV_", "CHG_", "POS_", "MOD_", "PST_", "ORD_")) or w in LEX]
                    if (any(x.startswith("T_") for x in toks) and any(x.startswith(("ORD_", "CHG_")) for x in toks)
                            and 3 <= len(toks) <= 15 and toks[0].startswith(("T_", "DIV_", "ORD_"))
                            and len(toks) / max(1, len(words)) >= 0.35):
                        tup = tuple(toks)
                        if tup not in seen:
                            seen.add(tup)
                            seqs.append(tup)
        return seqs

    tr = extract(d["uk_ie"])
    te = extract(d["continental_eu"])
    tr_set = set(tr)
    te = [s for s in te if s not in tr_set]
    return tr, te


def load_ur3_admin_and_seals(datadir: str):
    """Load Ur III Sumerian Admin body lines (4 cities -> Nippur) and Cylinder Seals (Non-Umma -> Umma)."""
    def parse_atf_lines(path):
        body, seals = [], []
        txt = open(path, encoding="utf-8").read()
        for tab in re.split(r"(?=^&P\d+)", txt, flags=re.M):
            if not tab.startswith("&P"):
                continue
            in_seal = False
            seal_toks = []
            for l in tab.splitlines():
                if l.startswith("@seal"):
                    if len(seal_toks) >= 3:
                        seals.append(tuple(seal_toks[:12]))
                    seal_toks = []
                    in_seal = True
                    continue
                if l.startswith("@") and not l.startswith("@column"):
                    if in_seal and len(seal_toks) >= 3:
                        seals.append(tuple(seal_toks[:12]))
                    seal_toks = []
                    in_seal = False
                    continue
                if re.match(r"^\d+[a-z]*\.", l):
                    s = re.sub(r"^\d+[a-z]*\.\s*", "", l)
                    if "[" in s or "x" in s.split():
                        continue
                    toks = [t.strip("#?!") for t in re.split(r"[\s\-]+", s) if t.strip("#?!") and not re.match(r"^\d+\(", t)]
                    toks = [t for t in toks if re.match(r"^[A-Za-z0-9~]+$", t)]
                    if in_seal:
                        seal_toks.extend(toks)
                    elif 3 <= len(toks) <= 10:
                        body.append(tuple(toks))
            if in_seal and len(seal_toks) >= 3:
                seals.append(tuple(seal_toks[:12]))
        return body, seals

    cities = ["umma", "girsu", "drehem", "nippur", "ur"]
    b_by, s_by = {}, {}
    for c in cities:
        b, s = parse_atf_lines(os.path.join(datadir, f"ur3_seals_{c}.atf"))
        b_by[c] = list(dict.fromkeys(b))
        s_by[c] = list(dict.fromkeys(s))

    adm_tr = list(dict.fromkeys(x for c in ["umma", "girsu", "drehem", "ur"] for x in b_by[c]))
    adm_tr_set = set(adm_tr)
    adm_te = [x for x in b_by["nippur"] if x not in adm_tr_set]

    sl_tr = list(dict.fromkeys(x for c in ["girsu", "drehem", "nippur", "ur"] for x in s_by[c]))
    sl_tr_set = set(sl_tr)
    sl_te = [x for x in s_by["umma"] if x not in sl_tr_set]
    return (adm_tr, adm_te), (sl_tr, sl_te)


def load_linear_b(datadir: str):
    raw = open(os.path.join(datadir, "LinearBInscriptions.js"), encoding="utf-8").read()
    s = raw[raw.index("new Map(") + len("new Map("):]
    s = re.sub(r"\\U([0-9a-fA-F]{8})", lambda m: chr(int(m.group(1), 16)), s)
    s = re.sub(r"\\u\{([0-9a-fA-F]+)\}", lambda m: chr(int(m.group(1), 16)), s)
    s = re.sub(r",\s*([\]\}])", r"\1", s)
    data, _ = json.JSONDecoder().raw_decode(s.lstrip())
    mp = collections.defaultdict(collections.Counter)
    for _, obj in data:
        for w, tw in zip(obj.get("words", []), obj.get("transliteratedWords", [])):
            chs = [c for c in w if 0x10000 <= ord(c) <= 0x1005D]
            parts = [p.strip().lower() for p in re.split(r"[-\s]+", tw) if p.strip()]
            if len(chs) == len(parts) and chs:
                for c, p in zip(chs, parts):
                    if re.match(r"^[a-z]{1,3}[0-9]?$", p) and p != "cap":
                        mp[c][p] += 1
    umap = {c: cnt.most_common(1)[0][0] for c, cnt in mp.items()}
    kn_w, py_w = [], []
    for _, obj in data:
        site = obj.get("site", "")
        if site not in ("Knossos", "Pylos"):
            continue
        for w in obj.get("words", []):
            ws = w.strip()
            chs = [c for c in ws if 0x10000 <= ord(c) <= 0x1005D]
            if len(chs) == len(ws) and len(chs) >= 2 and all(c in umap for c in chs):
                seq = tuple(umap[c] for c in chs)
                (kn_w if site == "Knossos" else py_w).append(seq)
    tr = list(dict.fromkeys(kn_w))
    trs = set(tr)
    te = list(dict.fromkeys(x for x in py_w if x not in trs))
    return tr, te


def load_pe_numerals(datadir: str):
    txt = open(os.path.join(datadir, "proto_elamite.atf"), encoding="utf-8").read()
    tr, te = [], []
    seen_tr, seen_te = set(), set()
    for tab in re.split(r"(?=^&P\d+)", txt, flags=re.M):
        m = re.match(r"^&(P\d+)", tab)
        if not m:
            continue
        pid = m.group(1)
        is_te = int(hashlib.sha256(pid.encode()).hexdigest()[:8], 16) % 2 == 1
        for l in tab.splitlines():
            if not re.match(r"^\d+[a-z]*\.", l) or "[" in l:
                continue
            toks = re.findall(r"\d+\(N\d+[A-Z0-9~a-z@]*\)", l)
            if 3 <= len(toks) <= 10:
                tup = tuple(toks)
                if is_te:
                    if tup not in seen_te:
                        seen_te.add(tup)
                        te.append(tup)
                else:
                    if tup not in seen_tr:
                        seen_tr.add(tup)
                        tr.append(tup)
    te = [s for s in te if s not in seen_tr]
    return tr, te


def load_rongorongo_isolated(datadir: str):
    d = json.load(open(os.path.join(datadir, "rongorongo_unified.json"), encoding="utf-8"))
    tr, te = [], []
    seen_tr, seen_te = set(), set()
    ghpq = {"G", "H", "P", "Q"}
    for tcode, tab in d.items():
        if not isinstance(tab, dict):
            continue
        tc = str(tab.get("code", tcode)).strip().upper()[:1]
        for ln in tab.get("lines", []):
            intact = ln.get("intact", [])
            atoms = []
            for g in intact:
                for p in re.split(r"[.\-]", str(g)):
                    p = re.sub(r"[^0-9a-zA-Z]", "", p)
                    if p:
                        atoms.append(p)
            for i in range(0, len(atoms) - 5, 6):
                tup = tuple(atoms[i:i + 6])
                if tc in ghpq:
                    if tup not in seen_te:
                        seen_te.add(tup)
                        te.append(tup)
                else:
                    if tup not in seen_tr:
                        seen_tr.add(tup)
                        tr.append(tup)
    te = [s for s in te if s not in seen_tr]
    return tr, te


# ---------------------------------------------------------------------------
# Exp 2A: Causal Paleographic Allograph Validation
# ---------------------------------------------------------------------------

def run_exp2a_causal_allographs(indus_data, rng, n_rand=100):
    raw_items = indus_data["raw_items"]
    # Count active ICIT sign frequencies across corpus
    sign_freq = collections.Counter(t for _, seq in raw_items for t in seq)
    active_signs = sorted(sign_freq.keys())
    # Quartile bins for frequency-stratified random merges
    sorted_by_f = sorted(active_signs, key=lambda s: sign_freq[s])
    q_size = max(1, len(sorted_by_f) // 4)
    sign_q = {s: min(3, i // q_size) for i, s in enumerate(sorted_by_f)}

    def eval_mapping_fast(mp, do_dag=True):
        tr, te = [], []
        seen_tr, seen_te = set(), set()
        for site, seq in raw_items:
            ms = tuple(mp.get(t, t) for t in seq)
            if "Mohenjo" in site:
                if ms not in seen_te:
                    seen_te.add(ms)
                    te.append(ms)
            else:
                if ms not in seen_tr:
                    seen_tr.add(ms)
                    tr.append(ms)
        te = [s for s in te if s not in seen_tr]
        lm = fit_lm_counts(tr)
        ev = eval_models_on_test(lm, te, lam_tri=0.25)
        asym = bwd_fwd_asymmetry(tr, te)
        dag = topk_dag_purity(tr, te, K=15, n_perm=0) if do_dag else {"purity": 0.0}
        V_eff = len(set(t for s in tr + te for t in s))
        return {
            "V": V_eff, "n_tr": len(tr), "n_te": len(te),
            "Slot": ev["Slot"], "Bi": ev["Bi"], "Mix_Slot": ev["Mix_Slot"],
            "Asym_BF": asym, "Tri_fix025": ev["Tri_gt_Bi_fix"], "DAG_purity": dag["purity"],
        }

    base_icit = eval_mapping_fast({})
    results = {"ICIT_641_baseline": base_icit, "maps": {}}

    for mname, mp in indus_data["maps"].items():
        real_ev = eval_mapping_fast(mp)
        # Extract exact merge partition structure over active_signs
        clusters = collections.defaultdict(list)
        for s in active_signs:
            clusters[mp.get(s, s)].append(s)
        merge_sizes = sorted([len(v) for v in clusters.values() if len(v) >= 2], reverse=True)
        n_merged_signs = sum(merge_sizes)

        # (1) 100x Uniform Random Equal-Partition Merges
        unif_recs = []
        for _ in range(n_rand):
            pool = list(active_signs)
            rng.shuffle(pool)
            rmap = {}
            pos = 0
            for cid, sz in enumerate(merge_sizes):
                lbl = f"R{cid}"
                for s in pool[pos:pos + sz]:
                    rmap[s] = lbl
                pos += sz
            unif_recs.append(eval_mapping_fast(rmap))

        # (2) 100x Frequency-Quartile-Stratified Random Equal-Partition Merges
        # Preserve each cluster's quartile multiset!
        cluster_q_sigs = [[sign_q[s] for s in v] for v in clusters.values() if len(v) >= 2]
        by_q = {q: [s for s in active_signs if sign_q[s] == q] for q in range(4)}
        fstrat_recs = []
        for _ in range(n_rand):
            q_pools = {q: list(v) for q, v in by_q.items()}
            for q in range(4):
                rng.shuffle(q_pools[q])
            q_ptr = {q: 0 for q in range(4)}
            rmap = {}
            for cid, qsig in enumerate(cluster_q_sigs):
                lbl = f"F{cid}"
                for q in qsig:
                    s = q_pools[q][q_ptr[q]]
                    q_ptr[q] += 1
                    rmap[s] = lbl
            fstrat_recs.append(eval_mapping_fast(rmap))

        metrics = ["Slot", "Mix_Slot", "Asym_BF", "Tri_fix025", "DAG_purity"]
        comp = {}
        for met in metrics:
            rv = real_ev[met]
            bv = base_icit[met]
            u_vals = [r[met] for r in unif_recs]
            f_vals = [r[met] for r in fstrat_recs]
            u_mu, u_sd = float(np.mean(u_vals)), float(np.std(u_vals))
            f_mu, f_sd = float(np.mean(f_vals)), float(np.std(f_vals))
            comp[met] = {
                "icit_base": bv,
                "real": rv,
                "delta_total": rv - bv,
                "unif_mean": u_mu, "unif_sd": u_sd,
                "unif_z": (rv - u_mu) / u_sd if u_sd > 1e-9 else 0.0,
                "unif_p": (1 + sum(1 for x in u_vals if x >= rv)) / (len(u_vals) + 1),
                "fstrat_mean": f_mu, "fstrat_sd": f_sd,
                "fstrat_z": (rv - f_mu) / f_sd if f_sd > 1e-9 else 0.0,
                "fstrat_p": (1 + sum(1 for x in f_vals if x >= rv)) / (len(f_vals) + 1),
                "shrinkage_bias_fstrat": f_mu - bv,
                "true_paleo_gain_fstrat": rv - f_mu,
            }
        results["maps"][mname] = {
            "V_eff": real_ev["V"],
            "n_merge_clusters": len(merge_sizes),
            "n_merged_signs": n_merged_signs,
            "max_cluster_size": max(merge_sizes) if merge_sizes else 1,
            "metrics": comp,
        }
    return results


# ---------------------------------------------------------------------------
# Exp 2B: Length- and Sample-Size-Matched Control
# ---------------------------------------------------------------------------

def run_matched_window(corpora, rng, L_min=3, L_max=8, n_tr=250, n_te=180, n_rep=20):
    out = {}
    for name, (tr, te) in corpora.items():
        tr_f = [s for s in tr if L_min <= len(s) <= L_max]
        te_f = [s for s in te if L_min <= len(s) <= L_max]
        if len(tr_f) < n_tr or len(te_f) < n_te:
            out[name] = {"eligible": False, "n_tr_elig": len(tr_f), "n_te_elig": len(te_f)}
            continue
        slots, mss, asyms, tris, dags = [], [], [], [], []
        for _ in range(n_rep):
            str_s = rng.sample(tr_f, n_tr)
            ste_s = rng.sample(te_f, n_te)
            lm = fit_lm_counts(str_s)
            ev = eval_models_on_test(lm, ste_s, lam_tri=0.25)
            slots.append(ev["Slot"])
            mss.append(ev["Mix_Slot"])
            asyms.append(bwd_fwd_asymmetry(str_s, ste_s))
            # Markov-1 excess on matched sample (10x fast per rep)
            m1_vals = []
            for _ in range(5):
                m_tr, m_te = sample_markov1_surrogate(str_s, ste_s, rng)
                m1_vals.append(eval_models_on_test(fit_lm_counts(m_tr), m_te, lam_tri=0.25)["Tri_gt_Bi_fix"])
            tris.append(ev["Tri_gt_Bi_fix"] - float(np.mean(m1_vals)))
            dags.append(topk_dag_purity(str_s, ste_s, K=15, n_perm=0)["purity"])
        out[name] = {
            "eligible": True, "n_tr_elig": len(tr_f), "n_te_elig": len(te_f),
            "Slot_mean": float(np.mean(slots)), "Slot_sd": float(np.std(slots)),
            "Mix_Slot_mean": float(np.mean(mss)), "Mix_Slot_sd": float(np.std(mss)),
            "Asym_BF_mean": float(np.mean(asyms)), "Asym_BF_sd": float(np.std(asyms)),
            "Tri_ex_mean": float(np.mean(tris)), "Tri_ex_sd": float(np.std(tris)),
            "DAG_mean": float(np.mean(dags)), "DAG_sd": float(np.std(dags)),
        }
    return out


def make_figure(res2a, full_2b, matched_2b, outpath):
    fig, axes = plt.subplots(1, 3, figsize=(16.0, 5.2), dpi=160)

    # Panel A: Causal Decomposition of Paleographic Allograph Merges (Shrinkage Bias vs True Gain)
    ax = axes[0]
    maps = ["Parpola-396", "Mahadevan-M77", "Canon-229"]
    x = np.arange(len(maps))
    w = 0.25
    # Show Mix-Slot and Tri_fix025 Z-scores vs Frequency-Stratified 100x Random Merges!
    z_ms = [res2a["maps"][m]["metrics"]["Mix_Slot"]["fstrat_z"] for m in maps]
    z_tri = [res2a["maps"][m]["metrics"]["Tri_fix025"]["fstrat_z"] for m in maps]
    z_dag = [res2a["maps"][m]["metrics"]["DAG_purity"]["fstrat_z"] for m in maps]
    ax.bar(x - w, z_ms, w, color="#264653", label="Mix-Slot vs 100x Rand")
    ax.bar(x, z_tri, w, color="#2a9d8f", label="Tri>Bi vs 100x Rand")
    ax.bar(x + w, z_dag, w, color="#e76f51", label="Top-15 DAG vs 100x Rand")
    ax.axhline(1.96, color="#333333", linestyle="--", linewidth=0.9, label="Z = +1.96")
    ax.axhline(0, color="#000000", linewidth=0.7)
    for i in range(len(maps)):
        ax.text(x[i] - w, z_ms[i] + 0.35, f"{z_ms[i]:+.1f}σ", ha="center", fontsize=7.5, fontweight="bold")
        ax.text(x[i], z_tri[i] + 0.35, f"{z_tri[i]:+.1f}σ", ha="center", fontsize=7.5, fontweight="bold")
        ax.text(x[i] + w, z_dag[i] + 0.35, f"{z_dag[i]:+.1f}σ", ha="center", fontsize=7.5, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels(maps, fontsize=8.8)
    ax.set_ylim(0, max(max(z_ms), max(z_tri)) + 2.0)
    ax.set_ylabel("Z-score vs 100x Freq-Matched Random Merges")
    ax.set_title("A. Causal Allograph Validation (Shrinkage Controlled)", fontsize=10, fontweight="bold")
    ax.legend(fontsize=7.0, loc="upper center", ncol=2, frameon=True)
    ax.grid(axis="y", alpha=0.25)

    # Panel B: 2D Phase Plane (Slot vs Mix-Slot) — Indus vs Deciphered vs Real Non-Linguistic
    ax = axes[1]
    style = {
        "Indus": ("#c1121f", "o", 85),
        "Deciphered": ("#1d3557", "s", 75),
        "NonLing": ("#e9c46a", "^", 90),
    }
    offsets_b = {
        "Indus ICIT-641": (-58, -14),
        "Indus Mahadevan-M77": (-10, 8),
        "Indus Canon-229": (-12, 8),
        "European Heraldic Blazons": (-55, -14),
        "Ur III Sumerian Seals": (6, -3),
        "Ur III Sumerian Admin": (-45, -14),
    }
    for r in full_2b:
        nm = r["name"]
        if nm.startswith("Indus"):
            grp = "Indus"
        elif nm.startswith(("Ur III", "Linear B")):
            grp = "Deciphered"
        else:
            grp = "NonLing"
        col, mk, sz = style[grp]
        ax.scatter(r["Slot"], r["Mix_Slot"], c=col, marker=mk, s=sz, edgecolors="black", linewidths=0.6, zorder=4)
        short = nm.replace("Indus ", "Ind:").replace("Ur III Sumerian ", "Sum:").replace("Inka Khipu ", "Khipu:").replace("European Heraldic Blazons", "Heraldry").replace("Proto-Elamite Pure ", "PE:").replace("Rongorongo Isolated", "Rongorongo").replace("Linear B Greek Words", "LinB")
        ox, oy = offsets_b.get(nm, (5, 4))
        ax.annotate(short, (r["Slot"], r["Mix_Slot"]), xytext=(ox, oy), textcoords="offset points", fontsize=7.3)
    for lbl, (col, mk, _) in [("Indus (3 sign lists)", style["Indus"]), ("Deciphered Natural Lang.", style["Deciphered"]), ("Real Non-Linguistic Systems", style["NonLing"])]:
        ax.scatter([], [], c=col, marker=mk, s=65, edgecolors="black", linewidths=0.6, label=lbl)
    ax.set_xlim(-0.32, 0.48)
    ax.set_xlabel("Fixed-Slot Gain (bits/sign)")
    ax.set_ylabel("Beyond-Slot Sequential Gain Mix-Slot (bits/sign)")
    ax.set_title("B. Real Non-Linguistic Boundary (Full Cross-Site)", fontsize=10, fontweight="bold")
    ax.legend(fontsize=7.3, loc="upper left")
    ax.grid(alpha=0.25)

    # Panel C: Matched-Window (L in [3,8], 250/180) Asymmetry vs Tri>Bi Excess
    ax = axes[2]
    offsets_c = {
        "Indus Mahadevan-M77": (-48, 8),
        "Indus ICIT-641": (-35, -14),
        "Indus Canon-229": (-45, 7),
        "Ur III Sumerian Admin": (-42, -13),
        "Linear B Greek Words": (5, 5),
        "European Heraldic Blazons": (5, 4),
    }
    for nm, m in matched_2b.items():
        if not m.get("eligible"):
            continue
        if nm.startswith("Indus"):
            grp = "Indus"
        elif nm.startswith(("Ur III", "Linear B")):
            grp = "Deciphered"
        else:
            grp = "NonLing"
        col, mk, sz = style[grp]
        ax.errorbar(m["Asym_BF_mean"], m["Tri_ex_mean"], xerr=m["Asym_BF_sd"], yerr=m["Tri_ex_sd"],
                    fmt=mk, color=col, ecolor=col, alpha=0.85, markersize=7, markeredgecolor="black", capsize=2.5)
        short = nm.replace("Indus ", "Ind:").replace("Ur III Sumerian ", "Sum:").replace("Inka Khipu ", "Khipu:").replace("European Heraldic Blazons", "Heraldry").replace("Proto-Elamite Pure ", "PE:").replace("Rongorongo Isolated", "Rongorongo").replace("Linear B Greek Words", "LinB")
        ox, oy = offsets_c.get(nm, (5, 4))
        ax.annotate(short, (m["Asym_BF_mean"], m["Tri_ex_mean"]), xytext=(ox, oy), textcoords="offset points", fontsize=7.3)
    ax.axvline(0, color="#444444", linestyle="--", linewidth=0.9)
    ax.axhline(0, color="#444444", linestyle="--", linewidth=0.9)
    ax.set_xlim(-0.072, 0.138)
    ax.set_xlabel("Matched Direction Asymmetry Bwd - Fwd (bits)")
    ax.set_ylabel("Matched Tri>Bi Excess vs Markov-1 (bits)")
    ax.set_title("C. Matched Window (L∈[3,8], 250/180, 20x)", fontsize=10, fontweight="bold")
    ax.grid(alpha=0.25)

    plt.tight_layout()
    plt.savefig(outpath, dpi=160)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--datadir", default=".local-data")
    ap.add_argument("--outdir", default=".local-data/out_p2")
    ap.add_argument("--n-rand", type=int, default=100)
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    rng = random.Random(20261231)

    indus = load_indus_maps(args.datadir)
    print("Running Exp 2A: Causal Paleographic Allograph Validation...")
    res2a = run_exp2a_causal_allographs(indus, rng, n_rand=args.n_rand)

    print("Loading multi-corpus non-linguistic & deciphered controls...")
    khipu_col, khipu_knot = load_khipu(args.datadir)
    heraldry = load_heraldry(args.datadir)
    ur3_adm, ur3_seal = load_ur3_admin_and_seals(args.datadir)
    linb = load_linear_b(args.datadir)
    pe_num = load_pe_numerals(args.datadir)
    rongo = load_rongorongo_isolated(args.datadir)

    corpora = {
        "Indus ICIT-641": indus["splits"]["Indus ICIT-641"],
        "Indus Mahadevan-M77": indus["splits"]["Indus Mahadevan-M77"],
        "Indus Canon-229": indus["splits"]["Indus Canon-229"],
        "Ur III Sumerian Admin": ur3_adm,
        "Ur III Sumerian Seals": ur3_seal,
        "Linear B Greek Words": linb,
        "Inka Khipu Color Clusters": khipu_col,
        "Inka Khipu Knot-Tier Cords": khipu_knot,
        "European Heraldic Blazons": heraldry,
        "Proto-Elamite Pure Numerals": pe_num,
        "Rongorongo Isolated": rongo,
    }

    print("Running Exp 2B: Full Cross-Site 11-Corpus Benchmark...")
    full_2b = []
    for name, (tr, te) in corpora.items():
        r = evaluate_corpus_full(name, tr, te, rng, n_slot_null=30, n_m1_null=50, n_dag_perm=200)
        full_2b.append(r)
        print(f"  {name:28s} | V={r['V']:4d} {r['n_train']:4d}/{r['n_test']:4d} | Slot={r['Slot']:+.4f} MS={r['Mix_Slot']:+.4f}({r['Mix_Slot_Z']:+.1f}σ) Asym={r['Asym_BF']:+.4f} DAG={r['DAG_purity']:.3f}({r['DAG_Z']:+.1f}σ) TriT={r['Tri_tuned']:+.4f} FixEx={r['Tri_fix025_excess']:+.4f}({r['Tri_fix025_Z']:+.1f}σ)")

    print("Running Exp 2B-Matched (L in [3,8], 250/180, 20 repeats)...")
    matched_2b = run_matched_window(corpora, rng, L_min=3, L_max=8, n_tr=250, n_te=180, n_rep=20)
    for name, m in matched_2b.items():
        if m["eligible"]:
            print(f"  MATCH {name:26s} | Slot={m['Slot_mean']:+.4f}±{m['Slot_sd']:.3f} MS={m['Mix_Slot_mean']:+.4f}±{m['Mix_Slot_sd']:.3f} Asym={m['Asym_BF_mean']:+.4f}±{m['Asym_BF_sd']:.3f} TriEx={m['Tri_ex_mean']:+.4f}±{m['Tri_ex_sd']:.3f} DAG={m['DAG_mean']:.3f}")
        else:
            print(f"  MATCH {name:26s} | INELIGIBLE ({m['n_tr_elig']}/{m['n_te_elig']})")

    # Print Exp 2A summary
    print("\n=== EXP 2A: CAUSAL PALEOGRAPHIC ALLOGRAPH DECOMPOSITION (vs 100x Freq-Matched Rand) ===")
    for mname, md in res2a["maps"].items():
        print(f"  {mname} (V={md['V_eff']}, clusters={md['n_merge_clusters']}, merged_signs={md['n_merged_signs']}):")
        for met in ["Slot", "Mix_Slot", "Asym_BF", "Tri_fix025", "DAG_purity"]:
            c = md["metrics"][met]
            print(f"    {met:11s}: base={c['icit_base']:+.4f} -> real={c['real']:+.4f} | fstrat_rand={c['fstrat_mean']:+.4f}±{c['fstrat_sd']:.4f} (Z={c['fstrat_z']:+.2f}σ, p={c['fstrat_p']:.3f}) | shrink_bias={c['shrinkage_bias_fstrat']:+.4f}, true_gain={c['true_paleo_gain_fstrat']:+.4f}")

    # Save outputs
    out = {"exp2a_causal_allographs": res2a, "exp2b_full_benchmark": full_2b, "exp2b_matched_window": matched_2b}
    with open(os.path.join(args.outdir, "indus_allograph_khipu_heraldry_results.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, ensure_ascii=False)

    with open(os.path.join(args.outdir, "indus_nonling_boundary_summary.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["system", "V", "n_train", "n_test", "mean_len", "Slot", "Mix_Slot", "Mix_Slot_Z", "Asym_BF", "DAG_purity", "DAG_Z", "Tri_tuned", "Tri_CI_lo", "Tri_CI_hi", "Tri_fix025_excess", "Tri_fix025_Z", "Tri_fix025_p"])
        for r in full_2b:
            w.writerow([r["name"], r["V"], r["n_train"], r["n_test"], round(r["mean_len"], 2),
                        round(r["Slot"], 4), round(r["Mix_Slot"], 4), round(r["Mix_Slot_Z"], 2),
                        round(r["Asym_BF"], 4), round(r["DAG_purity"], 4), round(r["DAG_Z"], 2),
                        round(r["Tri_tuned"], 4), round(r["Tri_tuned_CI"][0], 4), round(r["Tri_tuned_CI"][1], 4),
                        round(r["Tri_fix025_excess"], 4), round(r["Tri_fix025_Z"], 2), round(r["Tri_fix025_p"], 4)])

    make_figure(res2a, full_2b, matched_2b, os.path.join(args.outdir, "fig2_indus_allograph_khipu_heraldry.png"))


if __name__ == "__main__":
    main()
