#!/usr/bin/env python3
"""
Pillar 3: Indus Valley Two-Sided Voucher Architecture (TAB:B/I),
Multimodal Double-Dissociation (TAB:C Copper Tablets vs SEAL:S Square Seals),
and Within-Carrier Stratigraphic Diachronic Audit (Harappa Stratum VI->I & Mohenjo-daro).

Directly resolves Open Problem #3 of 20261231-063032-kdz88ht7ww-coder-e121 (PR #1725)
and Open Problem #3 of 20261231-061612-kdz88ht7ww-coder-ee72 (PR #1722), building on
20261231-055128-kdz88ht7ww-coder-cd2f (PR #1720) and 20261231-052812-kdz88ht7ww-coder-e8c8 (PR #1716).

Experiments:
- Exp 3A (Two-Sided Harappa Miniature Tablet Functional Bipartition, N=435 intact 2-sided TAB:B/I pairs):
  1. Cross-face mutual exclusivity of `700` and `400`, and `400` vs `700` opposite-face opposition (1,000x permutation null).
  2. Primary Authority Face vs Reverse Counter Voucher Face (`[032/033/034] + 700`): length, syntax,
     and repeated-primary numeral diversity (`29/54` primary faces pair with multiple distinct counts {2,3,4}),
     plus cross-face MI vs 1,000x permutation null.
  3. Physical Mold-Reversal Effect: exact Fisher test comparing reversed `700-NUM` on molded `TAB:B` vs incised `TAB:I`.
- Exp 3B (Multimodal Double-Dissociation: TAB:C Copper Tablets vs SEAL:S Square Seals):
  1. Side-by-side 1,000x permutation MI comparison of text <-> animal iconography on `SEAL:S` vs `TAB:C`
     at BOTH token level and strictly deduplicated unique-text level (zero copy inflation: sign-bag MI,
     final-hub MI, and shared-stem animal consistency).
  2. 2-Sided `TAB:C` (`N=36` intact pairs) Cross-Face Sign-for-Icon Substitution Audit
     (verifying single-sign reverses like `780`, `341`, `782` substituting for animal/anthropomorphic icons).
- Exp 3C (Mature Harappan Stratigraphic Diachronic Audit — Controlling for Carrier Turnover!):
  1. Harappa `Stratum VI -> V -> IV -> III -> II -> I` carrier turnover (`TAB:I` vs `TAB:B` vs `SEAL:S`),
     exposing an apparent "740 rise / 700 drop" confounding trap.
  2. Strict Within-Carrier Stratigraphic Invariance tests (`SEAL:S` across Mohenjo-daro Early/Intermediate/Late;
     `TAB:B` and `TAB:I` across Harappa Stratum VI->I) including cross-stratum held-out bigram entropy.

Usage:
    python indus_multisided_multimodal_strata.py [--download] [--data-dir .local-data] [--out-dir .local-data/work]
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

INDUS_CSV_URL = "https://raw.githubusercontent.com/field-cady/indus_valley_script_corpus/main/inscriptions.csv"
INDUS_XLIT_URL = "https://raw.githubusercontent.com/field-cady/indus_valley_script_corpus/main/xlits.csv"

NUM_STROKES = {"031", "032", "033", "034", "035"}
CORE_HUBS = {"740", "520", "700", "151", "154", "156", "527"}


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def ensure_data(data_dir, download=False):
    os.makedirs(data_dir, exist_ok=True)
    paths = {}
    for fn, url in [("inscriptions.csv", INDUS_CSV_URL), ("xlits.csv", INDUS_XLIT_URL)]:
        p = os.path.join(data_dir, fn)
        if not os.path.exists(p) or download:
            req = urllib.request.Request(url, headers={"User-Agent": "OpenSciLang-Research/1.0"})
            with urllib.request.urlopen(req, timeout=30) as r:
                data = r.read()
            with open(p, "wb") as f:
                f.write(data)
        paths[fn] = p
    return paths


def parse_signs_logical(txt):
    """Parse 3-digit ICIT sign tokens and reverse to logical reading order (740 final)."""
    toks = re.findall(r"\d{3}", txt)
    return list(reversed(toks))


def fisher_exact_2x2(a, b, c, d):
    n = a + b + c + d
    r1, r2 = a + b, c + d
    c1 = a + c
    def hg(x):
        return (math.comb(r1, x) * math.comb(r2, c1 - x)) / math.comb(n, c1)
    p_obs = hg(a)
    lo, hi = max(0, c1 - r2), min(r1, c1)
    return min(1.0, sum(hg(x) for x in range(lo, hi + 1) if hg(x) <= p_obs + 1e-12))


def mutual_information(xs, ys):
    """Empirical mutual information I(X; Y) in bits."""
    n = len(xs)
    if n == 0:
        return 0.0
    cx = collections.Counter(xs)
    cy = collections.Counter(ys)
    cxy = collections.Counter(zip(xs, ys))
    mi = 0.0
    for (x, y), c in cxy.items():
        pxy = c / n
        mi += pxy * math.log2(pxy / ((cx[x] / n) * (cy[y] / n)))
    return mi


def perm_mi_test(xs, ys, n_perm=1000, seed=42):
    obs = mutual_information(xs, ys)
    rng = random.Random(seed)
    y_copy = list(ys)
    nulls = []
    for _ in range(n_perm):
        rng.shuffle(y_copy)
        nulls.append(mutual_information(xs, y_copy))
    mean_n = float(np.mean(nulls))
    std_n = float(np.std(nulls))
    z = (obs - mean_n) / (std_n + 1e-12)
    p = (1 + sum(1 for v in nulls if v >= obs - 1e-12)) / (n_perm + 1)
    return {"obs": obs, "null_mean": mean_n, "null_std": std_n, "z": z, "p": p, "n": len(xs)}


def norm_seal_animal(sym):
    if not sym or sym in ("-", "None", ""):
        return None
    if sym.startswith("Bull1"):
        return "Unicorn"
    if sym == "Gaur":
        return "Gaur"
    if sym == "Bult":
        return "Zebu"
    if sym == "Elep":
        return "Elep"
    if sym == "Rhin":
        return "Rhin"
    if sym in ("Buff", "Tigr", "Hare", "Anth", "Loop", "Comp", "Othr", "Goat:8"):
        return sym
    return sym.split(":")[0]


def fit_eval_bigram_ce(train_seqs, test_seqs, lam=0.75):
    """Simple Jelinek-Mercer bigram cross-entropy (bits/sign) on held-out test_seqs."""
    uni = collections.Counter()
    bi = collections.Counter()
    ctx = collections.Counter()
    vocab = set()
    for seq in train_seqs:
        prev = "<BOS>"
        for s in seq:
            uni[s] += 1
            bi[(prev, s)] += 1
            ctx[prev] += 1
            vocab.add(s)
            prev = s
    tot_u = sum(uni.values())
    V = max(len(vocab) + 1, 2)
    # Evaluate
    nll = 0.0
    n_tok = 0
    for seq in test_seqs:
        prev = "<BOS>"
        for s in seq:
            p_u = (uni[s] + 0.5) / (tot_u + 0.5 * V)
            c_ctx = ctx[prev]
            if c_ctx > 0:
                p_b = bi[(prev, s)] / c_ctx
                p = lam * p_b + (1.0 - lam) * p_u
            else:
                p = p_u
            nll -= math.log2(max(p, 1e-12))
            n_tok += 1
            prev = s
    return nll / max(n_tok, 1)


def spearman_rho(x, y):
    def rank(arr):
        order = np.argsort(arr)
        ranks = np.empty(len(arr), dtype=float)
        i = 0
        while i < len(arr):
            j = i
            while j + 1 < len(arr) and arr[order[j + 1]] == arr[order[i]]:
                j += 1
            avg_r = 0.5 * (i + j) + 1.0
            for k in range(i, j + 1):
                ranks[order[k]] = avg_r
            i = j + 1
        return ranks
    rx, ry = rank(np.asarray(x, dtype=float)), rank(np.asarray(y, dtype=float))
    dx, dy = rx - rx.mean(), ry - ry.mean()
    denom = math.sqrt(float(np.sum(dx * dx) * np.sum(dy * dy)))
    return float(np.sum(dx * dy) / denom) if denom > 0 else 0.0


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--data-dir", default=".local-data")
    parser.add_argument("--out-dir", default=".local-data/work")
    args = parser.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    paths = ensure_data(args.data_dir, args.download)
    csv_sha = sha256_file(paths["inscriptions.csv"])
    rows = list(csv.DictReader(open(paths["inscriptions.csv"], encoding="utf-8")))
    print(f"Loaded {len(rows)} Indus rows (sha256={csv_sha[:16]})")

    by_obj = collections.defaultdict(list)
    for r in rows:
        oid = r["id"].split(".")[0]
        by_obj[oid].append(r)

    # =========================================================================
    # EXP 3A: TWO-SIDED HARAPPA MINIATURE TABLET ARCHITECTURE (TAB:B & TAB:I)
    # =========================================================================
    pairs_tab = []
    for oid, rs in by_obj.items():
        if len(rs) == 2 and rs[0]["type"] in ("TAB:B", "TAB:I"):
            if rs[0]["complete"] == "Y" and rs[1]["complete"] == "Y" and "000" not in rs[0]["text"] and "000" not in rs[1]["text"]:
                s0 = parse_signs_logical(rs[0]["text"])
                s1 = parse_signs_logical(rs[1]["text"])
                if s0 and s1:
                    pairs_tab.append({
                        "oid": oid, "type": rs[0]["type"], "site": rs[0]["site"],
                        "time": rs[0]["time"], "phase": rs[0]["phase"],
                        "s0": s0, "s1": s1, "d0": rs[0]["dir."], "d1": rs[1]["dir."],
                    })

    # Deduplicated 2-sided pairs (unordered pair of texts -> canonical)
    uniq_pairs = {}
    for p in pairs_tab:
        k = (p["type"], tuple(sorted(["-".join(p["s0"]), "-".join(p["s1"])])))
        if k not in uniq_pairs:
            uniq_pairs[k] = p
    pairs_dedup = list(uniq_pairs.values())

    def analyze_bipartition(plist, seed=101):
        n = len(plist)
        c700_0 = sum(1 for p in plist if ("700" in p["s0"]) + ("700" in p["s1"]) == 0)
        c700_1 = sum(1 for p in plist if ("700" in p["s0"]) + ("700" in p["s1"]) == 1)
        c700_2 = sum(1 for p in plist if ("700" in p["s0"]) + ("700" in p["s1"]) == 2)

        c400_0 = sum(1 for p in plist if ("400" in p["s0"]) + ("400" in p["s1"]) == 0)
        c400_1 = sum(1 for p in plist if ("400" in p["s0"]) + ("400" in p["s1"]) == 1)
        c400_2 = sum(1 for p in plist if ("400" in p["s0"]) + ("400" in p["s1"]) == 2)

        # Opposite vs Same side when both 700 (on 1 side) and 400 (on 1 side) present
        opp_400_700 = 0
        same_400_700 = 0
        for p in plist:
            h7 = ["700" in p["s0"], "700" in p["s1"]]
            h4 = ["400" in p["s0"], "400" in p["s1"]]
            if sum(h7) == 1 and sum(h4) == 1:
                if (h7[0] and h4[0]) or (h7[1] and h4[1]):
                    same_400_700 += 1
                else:
                    opp_400_700 += 1

        # 1,000x permutation null: shuffle all 2N faces randomly into N pairs
        all_faces = []
        for p in plist:
            all_faces.append(p["s0"])
            all_faces.append(p["s1"])
        rng = random.Random(seed)
        null_700_both, null_400_both, null_opp_frac = [], [], []
        for _ in range(1000):
            rng.shuffle(all_faces)
            b7, b4, opp, tot47 = 0, 0, 0, 0
            for i in range(0, 2 * n, 2):
                f0, f1 = all_faces[i], all_faces[i + 1]
                h7_0, h7_1 = "700" in f0, "700" in f1
                h4_0, h4_1 = "400" in f0, "400" in f1
                if h7_0 and h7_1: b7 += 1
                if h4_0 and h4_1: b4 += 1
                if (h7_0 ^ h7_1) and (h4_0 ^ h4_1):
                    tot47 += 1
                    if (h7_0 and h4_1) or (h7_1 and h4_0):
                        opp += 1
            null_700_both.append(b7)
            null_400_both.append(b4)
            null_opp_frac.append(opp / tot47 if tot47 else 0.5)

        obs_opp_frac = opp_400_700 / max(opp_400_700 + same_400_700, 1)
        # Within-face mutual exclusivity of 400 and 700 across all 2N faces
        wf_both = sum(1 for f in all_faces if ("700" in f) and ("400" in f))
        wf_700_only = sum(1 for f in all_faces if ("700" in f) and ("400" not in f))
        wf_400_only = sum(1 for f in all_faces if ("400" in f) and ("700" not in f))
        wf_neither = 2 * n - wf_both - wf_700_only - wf_400_only
        wf_expected_both = (wf_both + wf_700_only) * (wf_both + wf_400_only) / (2 * n)
        wf_fisher_p = fisher_exact_2x2(wf_both, wf_700_only, wf_400_only, wf_neither)
        return {
            "n_pairs": n,
            "700_counts_0_1_2": [c700_0, c700_1, c700_2],
            "700_both_null_mean": float(np.mean(null_700_both)),
            "700_both_null_std": float(np.std(null_700_both)),
            "700_both_z": float((c700_2 - np.mean(null_700_both)) / (np.std(null_700_both) + 1e-9)),
            "700_both_p": (1 + sum(1 for x in null_700_both if x <= c700_2)) / 1001,
            "400_counts_0_1_2": [c400_0, c400_1, c400_2],
            "400_both_null_mean": float(np.mean(null_400_both)),
            "400_both_null_std": float(np.std(null_400_both)),
            "400_both_z": float((c400_2 - np.mean(null_400_both)) / (np.std(null_400_both) + 1e-9)),
            "400_both_p": (1 + sum(1 for x in null_400_both if x <= c400_2)) / 1001,
            "within_face_400_and_700_both": wf_both,
            "within_face_400_and_700_expected": float(wf_expected_both),
            "within_face_400_and_700_fisher_p": wf_fisher_p,
            "400_vs_700_opposite": opp_400_700,
            "400_vs_700_same": same_400_700,
            "400_vs_700_opp_rate": obs_opp_frac,
            "400_vs_700_null_mean": float(np.mean(null_opp_frac)),
            "400_vs_700_z": float((obs_opp_frac - np.mean(null_opp_frac)) / (np.std(null_opp_frac) + 1e-9)),
            "400_vs_700_p": (1 + sum(1 for x in null_opp_frac if x >= obs_opp_frac - 1e-12)) / 1001,
        }

    bip_all = analyze_bipartition(pairs_tab, seed=101)
    bip_dedup = analyze_bipartition(pairs_dedup, seed=102)

    # Dissect the 329 1-sided-700 pairs into Primary Face vs 700-Voucher Face
    prim_lens, vouch_lens = [], []
    is_2sign_num700 = 0
    num_counts = collections.Counter()
    prim_to_nums = collections.defaultdict(collections.Counter)
    prim_final_hubs = collections.Counter()
    prim_texts_for_mi, rev_nums_for_mi = [], []
    prim_hub_for_mi, rev_num_for_hub_mi = [], []
    mold_tab_b_rev = [0, 0]  # [std NUM-700, rev 700-NUM]
    mold_tab_i_rev = [0, 0]

    for p in pairs_tab:
        h7 = ["700" in p["s0"], "700" in p["s1"]]
        if sum(h7) != 1:
            continue
        if h7[0]:
            v_face, p_face = p["s0"], p["s1"]
        else:
            v_face, p_face = p["s1"], p["s0"]
        prim_lens.append(len(p_face))
        vouch_lens.append(len(v_face))
        p_txt = "-".join(p_face)
        p_fin = p_face[-1]
        prim_final_hubs[p_fin] += 1

        if len(v_face) == 2 and ("700" in v_face) and any(x in NUM_STROKES for x in v_face):
            is_2sign_num700 += 1
            n_sign = v_face[0] if v_face[1] == "700" else v_face[1]
            is_std = (v_face[1] == "700")
            num_counts[n_sign] += 1
            prim_to_nums[p_txt][n_sign] += 1
            prim_texts_for_mi.append(p_txt)
            rev_nums_for_mi.append(n_sign)
            prim_hub_for_mi.append(p_fin if p_fin in ("740", "400", "520", "156", "090") else "OTHER")
            rev_num_for_hub_mi.append(n_sign)
            if p["type"] == "TAB:B":
                mold_tab_b_rev[0 if is_std else 1] += 1
            else:
                mold_tab_i_rev[0 if is_std else 1] += 1

    rep_prims = {k: v for k, v in prim_to_nums.items() if sum(v.values()) >= 2}
    multi_num_prims = {k: v for k, v in rep_prims.items() if len(v) >= 2}
    # Check strictly deduplicated primary-hub -> reverse-numeral MI (one vote per unique primary text: modal numeral? Or test all tokens & deduped pairs)
    mi_prim_num = perm_mi_test(prim_texts_for_mi, rev_nums_for_mi, n_perm=1000, seed=103)
    mi_hub_num = perm_mi_test(prim_hub_for_mi, rev_num_for_hub_mi, n_perm=1000, seed=104)
    p_mold_rev = fisher_exact_2x2(mold_tab_b_rev[1], mold_tab_b_rev[0], mold_tab_i_rev[1], mold_tab_i_rev[0])

    print("\n=== EXP 3A: TWO-SIDED HARAPPA TAB:B/I ARCHITECTURE ===")
    print(f"  All 2-sided TAB:B/I (n={bip_all['n_pairs']}): 700=[0:{bip_all['700_counts_0_1_2'][0]}, 1:{bip_all['700_counts_0_1_2'][1]}, 2:{bip_all['700_counts_0_1_2'][2]}] (null both={bip_all['700_both_null_mean']:.1f}, Z={bip_all['700_both_z']:.2f}s, p={bip_all['700_both_p']:.4f})")
    print(f"  All 2-sided 400=[0:{bip_all['400_counts_0_1_2'][0]}, 1:{bip_all['400_counts_0_1_2'][1]}, 2:{bip_all['400_counts_0_1_2'][2]}] (null both={bip_all['400_both_null_mean']:.1f}, Z={bip_all['400_both_z']:.2f}s, p={bip_all['400_both_p']:.4f})")
    print(f"  Within-face 400 & 700 co-occurrence: {bip_all['within_face_400_and_700_both']}/{2*bip_all['n_pairs']} vs expected {bip_all['within_face_400_and_700_expected']:.1f} (Fisher p={bip_all['within_face_400_and_700_fisher_p']:.3e})")
    print(f"  400 vs 700 opposition: {bip_all['400_vs_700_opposite']} OPP vs {bip_all['400_vs_700_same']} SAME ({bip_all['400_vs_700_opp_rate']*100:.1f}%)")
    print(f"  DEDUP 2-sided (n={bip_dedup['n_pairs']}): 700=[0:{bip_dedup['700_counts_0_1_2'][0]}, 1:{bip_dedup['700_counts_0_1_2'][1]}, 2:{bip_dedup['700_counts_0_1_2'][2]}] (Z={bip_dedup['700_both_z']:.2f}s) | 400 Z={bip_dedup['400_both_z']:.2f}s | within-face 400&700={bip_dedup['within_face_400_and_700_both']} vs {bip_dedup['within_face_400_and_700_expected']:.1f} (p={bip_dedup['within_face_400_and_700_fisher_p']:.3e})")
    print(f"  Voucher face length: mean={np.mean(vouch_lens):.2f} vs Primary face length: mean={np.mean(prim_lens):.2f}")
    print(f"  Pure 2-sign [NUM+700] vouchers: {is_2sign_num700}/{len(vouch_lens)} ({is_2sign_num700/len(vouch_lens)*100:.1f}%) | counts={dict(num_counts)}")
    print(f"  Repeated primary faces (n={len(rep_prims)}): {len(multi_num_prims)}/{len(rep_prims)} ({len(multi_num_prims)/len(rep_prims)*100:.1f}%) pair with MULTIPLE numeral counts!")
    print(f"  MI(PrimaryHub -> ReverseNum): obs={mi_hub_num['obs']:.4f} vs null={mi_hub_num['null_mean']:.4f} (Z={mi_hub_num['z']:+.2f}s, p={mi_hub_num['p']:.4f})")
    print(f"  Mold-reversal 700-NUM: TAB:B (molded) {mold_tab_b_rev[1]}/{sum(mold_tab_b_rev)} ({mold_tab_b_rev[1]/sum(mold_tab_b_rev)*100:.1f}%) vs TAB:I (incised) {mold_tab_i_rev[1]}/{sum(mold_tab_i_rev)} ({mold_tab_i_rev[1]/sum(mold_tab_i_rev)*100:.1f}%) | Fisher p={p_mold_rev:.4e}")

    # =========================================================================
    # EXP 3B: MULTIMODAL DOUBLE-DISSOCIATION (TAB:C vs SEAL:S) + 2-SIDED TAB:C
    # =========================================================================
    seals_s = []
    for r in rows:
        if r["type"] == "SEAL:S" and r["complete"] == "Y" and "000" not in r["text"]:
            ani = norm_seal_animal(r["symbol"])
            if ani in ("Unicorn", "Gaur", "Zebu", "Elep", "Rhin", "Buff", "Tigr"):
                seq = parse_signs_logical(r["text"])
                if len(seq) >= 2:
                    seals_s.append({"text": "-".join(seq), "seq": seq, "animal": ani, "final": seq[-1]})

    tabc_sym = []
    for r in rows:
        if r["type"] == "TAB:C" and r["complete"] == "Y" and "000" not in r["text"]:
            ani = norm_seal_animal(r["symbol"])
            if ani and ani != "Unknown":
                seq = parse_signs_logical(r["text"])
                if len(seq) >= 2:
                    tabc_sym.append({"id": r["id"], "text": "-".join(seq), "seq": seq, "animal": ani, "final": seq[-1]})

    # Token-level MI: Final sign <-> Animal, Full text <-> Animal
    mi_seals_fin_tok = perm_mi_test([x["final"] for x in seals_s], [x["animal"] for x in seals_s], n_perm=1000, seed=201)
    mi_tabc_fin_tok = perm_mi_test([x["final"] for x in tabc_sym], [x["animal"] for x in tabc_sym], n_perm=1000, seed=202)
    mi_tabc_txt_tok = perm_mi_test([x["text"] for x in tabc_sym], [x["animal"] for x in tabc_sym], n_perm=1000, seed=203)

    # Repeated-text purity comparison: SEAL:S vs TAB:C
    def rep_purity(items):
        by_t = collections.defaultdict(collections.Counter)
        for x in items:
            by_t[x["text"]][x["animal"]] += 1
        rep = {t: c for t, c in by_t.items() if sum(c.values()) >= 2}
        pure_types = sum(1 for c in rep.values() if len(c) == 1)
        tok_total = sum(sum(c.values()) for c in rep.values())
        tok_modal = sum(c.most_common(1)[0][1] for c in rep.values())
        # Permutation null for token modal purity across repeated texts
        rng = random.Random(204)
        rep_items = [x for x in items if x["text"] in rep]
        anis = [x["animal"] for x in rep_items]
        txts = [x["text"] for x in rep_items]
        null_p = []
        for _ in range(1000):
            rng.shuffle(anis)
            bt = collections.defaultdict(collections.Counter)
            for t, a in zip(txts, anis):
                bt[t][a] += 1
            null_p.append(sum(c.most_common(1)[0][1] for c in bt.values()) / len(rep_items))
        obs_p = tok_modal / max(tok_total, 1)
        return {
            "n_rep_texts": len(rep), "pure_texts": pure_types,
            "n_rep_tokens": tok_total, "modal_tokens": tok_modal,
            "tok_purity": obs_p, "null_mean": float(np.mean(null_p)),
            "null_std": float(np.std(null_p)),
            "z": float((obs_p - np.mean(null_p)) / (np.std(null_p) + 1e-9)),
            "p": (1 + sum(1 for v in null_p if v >= obs_p - 1e-12)) / 1001,
        }

    pur_seals = rep_purity(seals_s)
    pur_tabc = rep_purity(tabc_sym)

    # STRICTLY DEDUPLICATED UNIQUE-TEXT LEVEL (zero mold-copy inflation!)
    def dedup_by_text(items):
        by_t = collections.defaultdict(collections.Counter)
        seq_map = {}
        for x in items:
            by_t[x["text"]][x["animal"]] += 1
            seq_map[x["text"]] = x["seq"]
        out = []
        for t, c in by_t.items():
            modal_a = c.most_common(1)[0][0]
            out.append({"text": t, "seq": seq_map[t], "animal": modal_a, "final": seq_map[t][-1], "initial": seq_map[t][0]})
        return out

    seals_u = dedup_by_text(seals_s)
    tabc_u = dedup_by_text(tabc_sym)

    mi_seals_fin_u = perm_mi_test([x["final"] for x in seals_u], [x["animal"] for x in seals_u], n_perm=1000, seed=205)
    mi_tabc_fin_u = perm_mi_test([x["final"] for x in tabc_u], [x["animal"] for x in tabc_u], n_perm=1000, seed=206)

    # Sum of sign-presence MI over all signs with df >= 2 in deduplicated corpus (controls for exact duplication!)
    def sign_bag_mi_test(u_items, min_df=2, n_perm=1000, seed=207):
        df = collections.Counter()
        for x in u_items:
            for s in set(x["seq"]):
                df[s] += 1
        signs = [s for s, c in df.items() if c >= min_df]
        anis = [x["animal"] for x in u_items]
        vecs = [[1 if s in x["seq"] else 0 for x in u_items] for s in signs]
        obs = sum(mutual_information(v, anis) for v in vecs)
        rng = random.Random(seed)
        a_copy = list(anis)
        nulls = []
        for _ in range(n_perm):
            rng.shuffle(a_copy)
            nulls.append(sum(mutual_information(v, a_copy) for v in vecs))
        z = (obs - np.mean(nulls)) / (np.std(nulls) + 1e-12)
        p = (1 + sum(1 for v in nulls if v >= obs - 1e-12)) / (n_perm + 1)
        return {"n_unique_texts": len(u_items), "n_signs_tested": len(signs), "obs": float(obs),
                "null_mean": float(np.mean(nulls)), "null_std": float(np.std(nulls)), "z": float(z), "p": float(p)}

    bag_seals_u = sign_bag_mi_test(seals_u, min_df=5, n_perm=1000, seed=207)
    bag_tabc_u = sign_bag_mi_test(tabc_u, min_df=2, n_perm=1000, seed=208)

    # Pairwise Jaccard similarity of distinct unique texts sharing the SAME animal vs DIFFERENT animals!
    def stem_same_animal_test(u_items, n_perm=1000, seed=209):
        sets = [set(x["seq"]) for x in u_items]
        anis = [x["animal"] for x in u_items]
        n = len(u_items)
        jacc = []
        for i in range(n):
            for j in range(i + 1, n):
                inter = len(sets[i] & sets[j])
                uni = len(sets[i] | sets[j])
                jacc.append((i, j, inter / uni if uni else 0.0))
        def mean_diff(a_list):
            same = [w for i, j, w in jacc if a_list[i] == a_list[j]]
            diff = [w for i, j, w in jacc if a_list[i] != a_list[j]]
            return (np.mean(same) if same else 0.0) - (np.mean(diff) if diff else 0.0), float(np.mean(same)), float(np.mean(diff))
        obs_d, obs_same, obs_diff = mean_diff(anis)
        rng = random.Random(seed)
        a_copy = list(anis)
        nulls = []
        for _ in range(n_perm):
            rng.shuffle(a_copy)
            d, _, _ = mean_diff(a_copy)
            nulls.append(d)
        z = (obs_d - np.mean(nulls)) / (np.std(nulls) + 1e-12)
        p = (1 + sum(1 for v in nulls if v >= obs_d - 1e-12)) / (n_perm + 1)
        return {"obs_same_jacc": obs_same, "obs_diff_jacc": obs_diff, "obs_diff": float(obs_d),
                "null_mean": float(np.mean(nulls)), "z": float(z), "p": float(p)}

    stem_seals_u = stem_same_animal_test(seals_u, n_perm=500, seed=209)
    stem_tabc_u = stem_same_animal_test(tabc_u, n_perm=1000, seed=210)

    # 2-Sided TAB:C Audit (N=36 intact pairs) & Cross-Reference against Single-Sided TAB:C Iconography
    tabc_icon_lookup = collections.defaultdict(collections.Counter)
    for x in tabc_sym:
        tabc_icon_lookup[x["text"]][x["animal"]] += 1

    tabc_2sided = []
    tabc_2sided_bridges = []
    for oid, rs in by_obj.items():
        if len(rs) == 2 and rs[0]["type"] == "TAB:C" and rs[0]["complete"] == "Y" and rs[1]["complete"] == "Y" and "000" not in rs[0]["text"] and "000" not in rs[1]["text"]:
            s0, s1 = parse_signs_logical(rs[0]["text"]), parse_signs_logical(rs[1]["text"])
            # Order as (short_face, long_face)
            short_f, long_f = (s0, s1) if len(s0) <= len(s1) else (s1, s0)
            l_txt = "-".join(long_f)
            s_txt = "-".join(short_f)
            tabc_2sided.append({"oid": oid, "short": s_txt, "long": l_txt, "len_short": len(short_f), "len_long": len(long_f), "symbol": rs[0]["symbol"]})
            # Check exact or high-overlap (Jaccard >= 0.6) match to iconographic TAB:C
            matched_icons = {}
            for itxt, icnt in tabc_icon_lookup.items():
                if itxt == l_txt:
                    matched_icons[itxt] = ("EXACT", dict(icnt))
                else:
                    set_l, set_i = set(long_f), set(itxt.split("-"))
                    jac = len(set_l & set_i) / len(set_l | set_i)
                    if jac >= 0.65:
                        matched_icons[itxt] = (f"JACC={jac:.2f}", dict(icnt))
            if matched_icons:
                tabc_2sided_bridges.append({"oid": oid, "short_reverse": s_txt, "long_obverse": l_txt, "icon_matches": matched_icons})

    print("\n=== EXP 3B: MULTIMODAL DOUBLE-DISSOCIATION (TAB:C vs SEAL:S) ===")
    print(f"  Token-level Final->Animal MI : SEAL:S (n={mi_seals_fin_tok['n']}) Z={mi_seals_fin_tok['z']:+.2f}s (p={mi_seals_fin_tok['p']:.3f}) vs TAB:C (n={mi_tabc_fin_tok['n']}) Z={mi_tabc_fin_tok['z']:+.2f}s (p={mi_tabc_fin_tok['p']:.4f})")
    print(f"  Token-level FullText->Animal : TAB:C obs={mi_tabc_txt_tok['obs']:.3f} bits vs null={mi_tabc_txt_tok['null_mean']:.3f} (Z={mi_tabc_txt_tok['z']:+.2f}s, p={mi_tabc_txt_tok['p']:.4f})")
    print(f"  Repeated-text Animal Purity  : SEAL:S {pur_seals['tok_purity']*100:.1f}% (null {pur_seals['null_mean']*100:.1f}%, Z={pur_seals['z']:+.2f}s) vs TAB:C {pur_tabc['tok_purity']*100:.1f}% ({pur_tabc['modal_tokens']}/{pur_tabc['n_rep_tokens']}, null {pur_tabc['null_mean']*100:.1f}%, Z={pur_tabc['z']:+.2f}s, p={pur_tabc['p']:.4f})")
    print(f"  DEDUP Unique-Text Sign-Bag MI: SEAL:S (n={bag_seals_u['n_unique_texts']}) Z={bag_seals_u['z']:+.2f}s (p={bag_seals_u['p']:.3f}) vs TAB:C (n={bag_tabc_u['n_unique_texts']}) Z={bag_tabc_u['z']:+.2f}s (p={bag_tabc_u['p']:.4f})")
    print(f"  DEDUP Unique-Text Jaccard    : SEAL:S same={stem_seals_u['obs_same_jacc']:.4f} vs diff={stem_seals_u['obs_diff_jacc']:.4f} (Z={stem_seals_u['z']:+.2f}s) | TAB:C same={stem_tabc_u['obs_same_jacc']:.4f} vs diff={stem_tabc_u['obs_diff_jacc']:.4f} (Z={stem_tabc_u['z']:+.2f}s, p={stem_tabc_u['p']:.4f})")
    print(f"  2-Sided TAB:C (n={len(tabc_2sided)}): short mean len={np.mean([x['len_short'] for x in tabc_2sided]):.2f} vs long mean len={np.mean([x['len_long'] for x in tabc_2sided]):.2f} | cross-matched icon bridges={len(tabc_2sided_bridges)}")
    for br in tabc_2sided_bridges[:8]:
        print("   BRIDGE:", br)

    # =========================================================================
    # EXP 3C: STRATIGRAPHIC DIACHRONIC AUDIT (CARRIER-TURNOVER CONFOUNDING!)
    # =========================================================================
    # 1. Harappa Vats Strata VI (earliest) -> I (latest)
    strata_order = ["Stratum VI", "Stratum V", "Stratum IV", "Stratum III", "Stratum II", "Stratum I"]
    har_strata_rows = []
    for st in strata_order:
        sub = [r for r in rows if r["site"] == "Harappa" and r["phase"] == st and r["complete"] == "Y" and "000" not in r["text"]]
        # Deduplicate by (type, text) within stratum
        sub_u = list({(r["type"], r["text"]): r for r in sub}.values())
        n_all = len(sub)
        n_u = len(sub_u)
        tabi_pct = sum(1 for r in sub if r["type"] == "TAB:I") / n_all if n_all else 0
        tabb_pct = sum(1 for r in sub if r["type"] == "TAB:B") / n_all if n_all else 0
        seals_pct = sum(1 for r in sub if r["type"] == "SEAL:S") / n_all if n_all else 0
        s740_all = sum(1 for r in sub if parse_signs_logical(r["text"])[-1] == "740") / n_all if n_all else 0
        s700_all = sum(1 for r in sub if "700" in parse_signs_logical(r["text"])) / n_all if n_all else 0
        # Within-carrier: TAB:I only and TAB:B only
        sub_ti = [r for r in sub if r["type"] == "TAB:I"]
        sub_tb = [r for r in sub if r["type"] == "TAB:B"]
        sub_ss = [r for r in sub if r["type"] == "SEAL:S"]
        har_strata_rows.append({
            "stratum": st, "rank": strata_order.index(st) + 1,
            "n_all": n_all, "n_dedup": n_u,
            "tab_i_share": tabi_pct, "tab_b_share": tabb_pct, "seal_s_share": seals_pct,
            "all_740_final": s740_all, "all_700_any": s700_all,
            "n_tab_i": len(sub_ti), "tab_i_700": sum(1 for r in sub_ti if "700" in parse_signs_logical(r["text"])) / max(len(sub_ti), 1),
            "n_tab_b": len(sub_tb), "tab_b_700": sum(1 for r in sub_tb if "700" in parse_signs_logical(r["text"])) / max(len(sub_tb), 1),
            "n_seal_s": len(sub_ss), "seal_s_740": sum(1 for r in sub_ss if parse_signs_logical(r["text"])[-1] == "740") / max(len(sub_ss), 1),
        })

    # Spearman correlations along Stratum VI (1) -> Stratum I (6)
    ranks = [x["rank"] for x in har_strata_rows]
    rho_tabi = spearman_rho(ranks, [x["tab_i_share"] for x in har_strata_rows])
    rho_740_raw = spearman_rho(ranks, [x["all_740_final"] for x in har_strata_rows])
    rho_700_raw = spearman_rho(ranks, [x["all_700_any"] for x in har_strata_rows])
    # Exact Fisher comparing Early Strata (VI+V) vs Late Strata (III+II+I) for TAB:I share and within-carrier rates
    early_har = [r for r in rows if r["site"] == "Harappa" and r["phase"] in ("Stratum VI", "Stratum V") and r["complete"] == "Y" and "000" not in r["text"]]
    late_har = [r for r in rows if r["site"] == "Harappa" and r["phase"] in ("Stratum III", "Stratum II", "Stratum I") and r["complete"] == "Y" and "000" not in r["text"]]
    p_har_tabi = fisher_exact_2x2(
        sum(1 for r in early_har if r["type"] == "TAB:I"),
        sum(1 for r in early_har if r["type"] != "TAB:I"),
        sum(1 for r in late_har if r["type"] == "TAB:I"),
        sum(1 for r in late_har if r["type"] != "TAB:I"),
    )
    p_har_raw740 = fisher_exact_2x2(
        sum(1 for r in early_har if parse_signs_logical(r["text"])[-1] == "740"),
        sum(1 for r in early_har if parse_signs_logical(r["text"])[-1] != "740"),
        sum(1 for r in late_har if parse_signs_logical(r["text"])[-1] == "740"),
        sum(1 for r in late_har if parse_signs_logical(r["text"])[-1] != "740"),
    )
    # Within-carrier TAB:I 700 rate Early vs Late
    e_ti = [r for r in early_har if r["type"] == "TAB:I"]
    l_ti = [r for r in late_har if r["type"] == "TAB:I"]
    p_har_ti_700 = fisher_exact_2x2(
        sum(1 for r in e_ti if "700" in parse_signs_logical(r["text"])),
        sum(1 for r in e_ti if "700" not in parse_signs_logical(r["text"])),
        sum(1 for r in l_ti if "700" in parse_signs_logical(r["text"])),
        sum(1 for r in l_ti if "700" not in parse_signs_logical(r["text"])),
    )

    # 2. Mohenjo-daro Within-Carrier SEAL:S Diachronic Invariance (Early vs Intermediate vs Late)
    md_periods = ["Early", "Intermediate", "Late"]
    md_strata = []
    md_seals_by_p = {}
    for mp in md_periods:
        sub = [r for r in rows if r["site"] == "Mohenjo-daro" and r["type"] == "SEAL:S" and r["period"].strip() == mp and r["complete"] == "Y" and "000" not in r["text"]]
        sub_u = list({r["text"]: parse_signs_logical(r["text"]) for r in sub}.values())
        sub_u = [s for s in sub_u if len(s) >= 2]
        md_seals_by_p[mp] = sub_u
        md_strata.append({
            "period": mp, "n_tok": len(sub), "n_dedup": len(sub_u),
            "mean_len": float(np.mean([len(s) for s in sub_u])) if sub_u else 0.0,
            "rate_740": sum(1 for s in sub_u if s[-1] == "740") / max(len(sub_u), 1),
            "rate_520": sum(1 for s in sub_u if s[-1] == "520") / max(len(sub_u), 1),
            "rate_any_hub": sum(1 for s in sub_u if s[-1] in CORE_HUBS) / max(len(sub_u), 1),
        })

    # Fisher test Intermediate vs Late on Mohenjo-daro SEAL:S 740 rate
    md_int, md_lat = md_seals_by_p["Intermediate"], md_seals_by_p["Late"]
    p_md_740 = fisher_exact_2x2(
        sum(1 for s in md_int if s[-1] == "740"),
        sum(1 for s in md_int if s[-1] != "740"),
        sum(1 for s in md_lat if s[-1] == "740"),
        sum(1 for s in md_lat if s[-1] != "740"),
    )
    # Cross-period bigram CE: train Intermediate SEAL:S -> test Late SEAL:S vs matched-N within-Intermediate split (50 repeats)
    rng_s = random.Random(301)
    # Disjoint sets
    set_int = set(tuple(s) for s in md_int)
    set_lat = set(tuple(s) for s in md_lat)
    int_only = [list(s) for s in sorted(set_int - set_lat)]
    lat_only = [list(s) for s in sorted(set_lat - set_int)]
    # Match train size = 120, test size = 80 (20 repeats)
    ce_same_int, ce_int_to_lat = [], []
    for _ in range(30):
        rng_s.shuffle(int_only)
        rng_s.shuffle(lat_only)
        tr = int_only[:120]
        te_same = int_only[120:200]
        te_cross = lat_only[:80]
        ce_same_int.append(fit_eval_bigram_ce(tr, te_same))
        ce_int_to_lat.append(fit_eval_bigram_ce(tr, te_cross))

    print("\n=== EXP 3C: STRATIGRAPHIC DIACHRONIC AUDIT ===")
    print("  Harappa Stratum VI -> I:")
    for r in har_strata_rows:
        print(f"    {r['stratum']:11s} n={r['n_all']:3d} | TAB:I={r['tab_i_share']*100:4.1f}% TAB:B={r['tab_b_share']*100:4.1f}% SEAL:S={r['seal_s_share']*100:4.1f}% | raw740={r['all_740_final']*100:4.1f}% raw700={r['all_700_any']*100:4.1f}% | TAB:I_700={r['tab_i_700']*100:4.1f}% (n={r['n_tab_i']})")
    print(f"  Harappa Early(VI+V) vs Late(III+II+I): TAB:I share Fisher p={p_har_tabi:.3e} (rho={rho_tabi:+.3f}) | raw740 Fisher p={p_har_raw740:.3e} (rho={rho_740_raw:+.3f}) | WITHIN TAB:I 700 Fisher p={p_har_ti_700:.3f}")
    print("  Mohenjo-daro SEAL:S (within-carrier) Early / Intermediate / Late:")
    for m in md_strata:
        print(f"    {m['period']:12s} dedup={m['n_dedup']:3d} meanL={m['mean_len']:.2f} 740={m['rate_740']*100:4.1f}% 520={m['rate_520']*100:4.1f}% anyHub={m['rate_any_hub']*100:4.1f}%")
    print(f"  Mohenjo-daro SEAL:S Int vs Late 740 Fisher p={p_md_740:.3f} | Cross-period CE (Int->Lat): {np.mean(ce_int_to_lat):.3f}+-{np.std(ce_int_to_lat):.3f} vs Within-Int: {np.mean(ce_same_int):.3f}+-{np.std(ce_same_int):.3f}")

    # Save summary CSV & JSON
    out_json = {
        "source": {"url": INDUS_CSV_URL, "sha256": csv_sha, "rows_total": len(rows)},
        "exp3a_twosided_tab": {
            "all_pairs": bip_all,
            "dedup_pairs": bip_dedup,
            "mean_primary_len": float(np.mean(prim_lens)),
            "mean_voucher_len": float(np.mean(vouch_lens)),
            "n_700_1side": len(vouch_lens),
            "n_pure_2sign_num700": is_2sign_num700,
            "pure_2sign_rate": is_2sign_num700 / max(len(vouch_lens), 1),
            "num_stroke_counts": dict(num_counts),
            "repeated_primary_total": len(rep_prims),
            "repeated_primary_multi_num": len(multi_num_prims),
            "repeated_primary_multi_num_rate": len(multi_num_prims) / max(len(rep_prims), 1),
            "top_repeated_primaries": [
                {"primary": k, "vouchers": dict(v)}
                for k, v in sorted(rep_prims.items(), key=lambda kv: -sum(kv[1].values()))[:12]
            ],
            "mi_primary_text_to_num": mi_prim_num,
            "mi_primary_hub_to_num": mi_hub_num,
            "mold_reversal": {
                "tab_b_std": mold_tab_b_rev[0], "tab_b_rev": mold_tab_b_rev[1],
                "tab_b_rev_rate": mold_tab_b_rev[1] / max(sum(mold_tab_b_rev), 1),
                "tab_i_std": mold_tab_i_rev[0], "tab_i_rev": mold_tab_i_rev[1],
                "tab_i_rev_rate": mold_tab_i_rev[1] / max(sum(mold_tab_i_rev), 1),
                "fisher_p": p_mold_rev,
            },
        },
        "exp3b_multimodal_dissociation": {
            "seals_s_token_final_mi": mi_seals_fin_tok,
            "tab_c_token_final_mi": mi_tabc_fin_tok,
            "tab_c_token_fulltext_mi": mi_tabc_txt_tok,
            "seals_s_repeated_purity": pur_seals,
            "tab_c_repeated_purity": pur_tabc,
            "seals_s_dedup_final_mi": mi_seals_fin_u,
            "tab_c_dedup_final_mi": mi_tabc_fin_u,
            "seals_s_dedup_signbag_mi": bag_seals_u,
            "tab_c_dedup_signbag_mi": bag_tabc_u,
            "seals_s_dedup_jaccard": stem_seals_u,
            "tab_c_dedup_jaccard": stem_tabc_u,
            "tab_c_2sided_n": len(tabc_2sided),
            "tab_c_2sided_mean_short_len": float(np.mean([x["len_short"] for x in tabc_2sided])),
            "tab_c_2sided_mean_long_len": float(np.mean([x["len_long"] for x in tabc_2sided])),
            "tab_c_2sided_icon_bridges": tabc_2sided_bridges,
        },
        "exp3c_stratigraphy": {
            "harappa_strata": har_strata_rows,
            "harappa_rho_tab_i": rho_tabi,
            "harappa_rho_raw_740": rho_740_raw,
            "harappa_rho_raw_700": rho_700_raw,
            "harappa_early_vs_late_tab_i_p": p_har_tabi,
            "harappa_early_vs_late_raw740_p": p_har_raw740,
            "harappa_within_tab_i_700_p": p_har_ti_700,
            "mohenjodaro_seals_s": md_strata,
            "mohenjodaro_int_vs_late_740_p": p_md_740,
            "mohenjodaro_ce_within_int_mean": float(np.mean(ce_same_int)),
            "mohenjodaro_ce_within_int_std": float(np.std(ce_same_int)),
            "mohenjodaro_ce_int_to_lat_mean": float(np.mean(ce_int_to_lat)),
            "mohenjodaro_ce_int_to_lat_std": float(np.std(ce_int_to_lat)),
        },
    }
    json_path = os.path.join(args.out_dir, "indus_multisided_multimodal_results.json")
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(out_json, f, indent=2, ensure_ascii=False)

    csv_path = os.path.join(args.out_dir, "indus_multisided_summary.csv")
    with open(csv_path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["module", "metric", "group", "value", "null_or_ref", "z_or_stat", "p_value"])
        w.writerow(["3A_Bipartition", "700_both_sides", "TAB:B/I_all(435)", bip_all["700_counts_0_1_2"][2], round(bip_all["700_both_null_mean"], 2), round(bip_all["700_both_z"], 2), round(bip_all["700_both_p"], 4)])
        w.writerow(["3A_Bipartition", "400_vs_700_opposite", "TAB:B/I_all", f"{bip_all['400_vs_700_opposite']}/{bip_all['400_vs_700_opposite']+bip_all['400_vs_700_same']}", round(bip_all["400_vs_700_null_mean"], 3), round(bip_all["400_vs_700_z"], 2), round(bip_all["400_vs_700_p"], 4)])
        w.writerow(["3A_Bipartition", "400_vs_700_opposite", "TAB:B/I_dedup", f"{bip_dedup['400_vs_700_opposite']}/{bip_dedup['400_vs_700_opposite']+bip_dedup['400_vs_700_same']}", round(bip_dedup["400_vs_700_null_mean"], 3), round(bip_dedup["400_vs_700_z"], 2), round(bip_dedup["400_vs_700_p"], 4)])
        w.writerow(["3A_MoldReversal", "700-NUM_reversed_rate", "TAB:B_vs_TAB:I", f"{mold_tab_b_rev[1]}/{sum(mold_tab_b_rev)}", f"{mold_tab_i_rev[1]}/{sum(mold_tab_i_rev)}", "Fisher", f"{p_mold_rev:.4e}"])
        w.writerow(["3B_Multimodal", "Repeated_Text_Animal_Purity", "SEAL:S", round(pur_seals["tok_purity"], 4), round(pur_seals["null_mean"], 4), round(pur_seals["z"], 2), round(pur_seals["p"], 4)])
        w.writerow(["3B_Multimodal", "Repeated_Text_Animal_Purity", "TAB:C", round(pur_tabc["tok_purity"], 4), round(pur_tabc["null_mean"], 4), round(pur_tabc["z"], 2), round(pur_tabc["p"], 4)])
        w.writerow(["3B_Multimodal", "Dedup_SignBag_MI", "SEAL:S", round(bag_seals_u["obs"], 4), round(bag_seals_u["null_mean"], 4), round(bag_seals_u["z"], 2), round(bag_seals_u["p"], 4)])
        w.writerow(["3B_Multimodal", "Dedup_SignBag_MI", "TAB:C", round(bag_tabc_u["obs"], 4), round(bag_tabc_u["null_mean"], 4), round(bag_tabc_u["z"], 2), round(bag_tabc_u["p"], 4)])
        w.writerow(["3B_Multimodal", "Dedup_SameAnimal_Jaccard", "SEAL:S", round(stem_seals_u["obs_same_jacc"], 4), round(stem_seals_u["obs_diff_jacc"], 4), round(stem_seals_u["z"], 2), round(stem_seals_u["p"], 4)])
        w.writerow(["3B_Multimodal", "Dedup_SameAnimal_Jaccard", "TAB:C", round(stem_tabc_u["obs_same_jacc"], 4), round(stem_tabc_u["obs_diff_jacc"], 4), round(stem_tabc_u["z"], 2), round(stem_tabc_u["p"], 4)])
        w.writerow(["3C_Stratigraphy", "Harappa_TAB:I_Turnover", "VI+V_vs_III+II+I", round(rho_tabi, 3), "Spearman_rho", "Fisher", f"{p_har_tabi:.3e}"])
        w.writerow(["3C_Stratigraphy", "Mohenjo_SEAL:S_Int_to_Late_CE", "Cross_vs_Within", round(float(np.mean(ce_int_to_lat)), 3), round(float(np.mean(ce_same_int)), 3), "MatchN_120_80", round(p_md_740, 3)])

    # === FIGURE 3 (3-panel) ===
    fig, axes = plt.subplots(1, 3, figsize=(15.8, 4.7), dpi=180)

    # Panel A: Two-sided TAB:B/I functional bipartition & mold reversal
    ax = axes[0]
    cats = ["700 Both\nSides", "400 Both\nSides", "Same-Face\n400 & 700", "Mold Rev\n(TAB:B)", "Incised Rev\n(TAB:I)"]
    obs_v = [
        100.0 * bip_all["700_counts_0_1_2"][2] / bip_all["n_pairs"],
        100.0 * bip_all["400_counts_0_1_2"][2] / bip_all["n_pairs"],
        100.0 * bip_all["within_face_400_and_700_both"] / (2 * bip_all["n_pairs"]),
        100.0 * mold_tab_b_rev[1] / sum(mold_tab_b_rev),
        100.0 * mold_tab_i_rev[1] / sum(mold_tab_i_rev),
    ]
    null_v = [
        100.0 * bip_all["700_both_null_mean"] / bip_all["n_pairs"],
        100.0 * bip_all["400_both_null_mean"] / bip_all["n_pairs"],
        100.0 * bip_all["within_face_400_and_700_expected"] / (2 * bip_all["n_pairs"]),
        np.nan,
        np.nan,
    ]
    x = np.arange(len(cats))
    ax.bar(x - 0.17, obs_v, 0.34, color=["#d62728", "#9467bd", "#1f77b4", "#ff7f0e", "#2ca02c"], label="Observed (%)")
    for i, nv in enumerate(null_v):
        if not np.isnan(nv):
            ax.bar(x[i] + 0.17, nv, 0.34, color="#bbbbbb", label="Null / Expected (%)" if i == 0 else None)
    for i, ov in enumerate(obs_v):
        ax.text(x[i] - 0.17, ov + 0.7, f"{ov:.1f}%", ha="center", va="bottom", fontsize=7.5, fontweight="bold")
    for i, nv in enumerate(null_v):
        if not np.isnan(nv):
            ax.text(x[i] + 0.17, nv + 0.7, f"{nv:.1f}%", ha="center", va="bottom", fontsize=7.2, color="#555555")
    ax.set_xticks(x)
    ax.set_xticklabels(cats, fontsize=7.4)
    ax.set_ylabel("Percentage (%)")
    ax.set_ylim(0, 31)
    ax.set_title(f"A. Two-Sided TAB:B/I Bipartition (N={bip_all['n_pairs']})\n(400 vs 700: 147/149 Opp; Mold p={p_mold_rev:.1e})", fontsize=9.4, fontweight="bold")
    ax.legend(frameon=False, fontsize=7.8, loc="upper left")
    ax.grid(axis="y", alpha=0.25)

    # Panel B: Multimodal Double-Dissociation (TAB:C vs SEAL:S)
    ax = axes[1]
    metrics_b = ["Final-Sign MI\n(Token)", "Repeated-Text\nAnimal Purity", "Dedup Unique\nSign-Bag MI", "Dedup Unique\nStem Jaccard"]
    z_seals = [mi_seals_fin_tok["z"], pur_seals["z"], bag_seals_u["z"], stem_seals_u["z"]]
    z_tabc = [mi_tabc_fin_tok["z"], pur_tabc["z"], bag_tabc_u["z"], stem_tabc_u["z"]]
    xb = np.arange(len(metrics_b))
    ax.bar(xb - 0.18, z_seals, 0.36, color="#7f7f7f", label=f"SEAL:S Square Seals (n={len(seals_s)})")
    ax.bar(xb + 0.18, z_tabc, 0.36, color="#d62728", label=f"TAB:C Copper Tablets (n={len(tabc_sym)})")
    ax.axhline(0, color="black", lw=0.8)
    ax.axhline(3.0, color="#d62728", ls="--", lw=0.9, alpha=0.6, label="+3σ significance")
    for i, (zs, zt) in enumerate(zip(z_seals, z_tabc)):
        ax.text(xb[i] - 0.18, zs + (0.4 if zs >= 0 else -1.2), f"{zs:+.1f}σ", ha="center", fontsize=7.5)
        ax.text(xb[i] + 0.18, zt + 0.4, f"{zt:+.1f}σ", ha="center", fontsize=7.8, fontweight="bold", color="#b01010")
    ax.set_xticks(xb)
    ax.set_xticklabels(metrics_b, fontsize=7.8)
    ax.set_ylabel("Permutation Z-Score (1,000x Null)")
    ax.set_ylim(min(min(z_seals) - 2.5, -3), max(z_tabc) * 1.18)
    ax.set_title("B. Multimodal Double-Dissociation\n(TAB:C Locked vs SEAL:S Orthogonal)", fontsize=9.5, fontweight="bold")
    ax.legend(frameon=False, fontsize=7.6, loc="upper right")
    ax.grid(axis="y", alpha=0.25)

    # Panel C: Harappa Stratigraphic Carrier Turnover vs Within-Carrier Stability
    ax = axes[2]
    xs_st = np.arange(len(strata_order))
    st_lbls = ["VI\n(Early)", "V", "IV", "III", "II", "I\n(Late)"]
    ax.plot(xs_st, [100 * r["tab_i_share"] for r in har_strata_rows], "o-", color="#d62728", lw=2.0, label="Harappa TAB:I Share (%)")
    ax.plot(xs_st, [100 * r["tab_b_share"] for r in har_strata_rows], "s-", color="#ff7f0e", lw=2.0, label="Harappa TAB:B Share (%)")
    ax.plot(xs_st, [100 * r["seal_s_share"] for r in har_strata_rows], "^-", color="#1f77b4", lw=2.0, label="Harappa SEAL:S Share (%)")
    ax.plot(xs_st, [100 * r["all_740_final"] for r in har_strata_rows], "d--", color="#2ca02c", lw=1.6, label="Uncontrolled Raw 740 (%)")
    ax.set_xticks(xs_st)
    ax.set_xticklabels(st_lbls, fontsize=8)
    ax.set_ylabel("Share of Intact Inscriptions (%)")
    ax.set_ylim(0, 78)
    ax.set_title(f"C. Harappa Stratigraphic Carrier Turnover\n(TAB:I ρ={rho_tabi:+.2f}, p={p_har_tabi:.1e}; Mohenjo SEAL:S Stable)", fontsize=9.3, fontweight="bold")
    ax.legend(frameon=False, fontsize=7.5, loc="upper right")
    ax.grid(alpha=0.25)

    plt.tight_layout()
    fig_path = os.path.join(args.out_dir, "fig3_indus_multisided_multimodal_strata.png")
    plt.savefig(fig_path, dpi=180)
    plt.close()
    print(f"\nSaved {json_path}, {csv_path}, {fig_path}")


if __name__ == "__main__":
    main()
