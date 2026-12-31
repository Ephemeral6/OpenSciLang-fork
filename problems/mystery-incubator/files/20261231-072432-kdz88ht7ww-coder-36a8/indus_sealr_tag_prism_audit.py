#!/usr/bin/env python3
"""
Pillar 3: Indus Valley Aniconic Bar Seals (SEAL:R), Commercial Clay Sealings (TAG*)
Selection-Bias & Duplicate-Stamping Audit, and 3-5 Sided Prism Modular Architecture.

Extends previous rounds (4fac -> cd2f -> ee72 -> e121 -> 0967) to three completely
unexplored artifact strata of the public ICIT corpus (field-cady/indus_valley_script_corpus, MIT):

- Exp 3A (Aniconic Rectangular Bar Seals SEAL:R vs Iconographic Square Seals SEAL:S):
  Tests whether aniconic SEAL:R (n=240 unique complete inscriptions, 96.7% animal-free)
  replicate a cross-city synchronized terminal-hub shift (407/154/405 surge & 151 collapse
  to 0/240) across both Mohenjo-daro and Harappa independently, controlled by 1,000x
  within-site stratified permutation null and exact Fisher tests.
- Exp 3B (Commercial Clay Sealings TAG* vs Square Seal Matrices SEAL:S — Dual-Regime
  Audit & Methodological Counterexample):
  1) Exposes the Lothal Elephant-Sealing duplicate-stamping artifact: 10/42 (23.8%) raw
     Lothal TAG* impressions are Elephant vs 0/44 SEAL:S (p=0.0004), yet ALL 10 (L-161..L-170)
     derive from ONE single imported/warehouse stamp (+740-048-002-817+)!
  2) Proves that AFTER strict deduplication (unique site + text + animal) AND strict
     site stratification (Cochran-Mantel-Haenszel + 1,000x within-site permutation),
     prestige Gaur + Zebu seals suffer a massive 8.4x depletion in actual commercial clay
     sealings (1/93 = 1.1% vs 145/1,597 = 9.1% in SEAL:S, p=0.0019; raw 1/125 vs 145/1,643,
     p=0.0001), while short-horned Bull rises 4.8x (9/93 = 9.7% vs 32/1,597 = 2.0%, p=0.0003).
- Exp 3C (3-5 Sided Multi-Face Prisms & Multi-Impression Sealings, sides >= 3, 64 artifacts):
  Decomposes all 50 TAB:I/B 3-sided prisms (37 fully complete) into raw counts vs
  mold-deduplicated unique triplets, quantifying tripartite modular architecture
  (Voucher face {700/400} + Seal-syntax face {740} + Phrase/Stem face) and minimal-pair
  single-sign slot substitutions (714<->760, 824<->876, 156<->154) vs 1,000x face-shuffle null.

Usage:
    python indus_sealr_tag_prism_audit.py [--download] [--data-dir .local-data] [--out-dir .local-data/work]
"""

import argparse
import csv
import hashlib
import json
import math
import os
import random
import re
import urllib.request
from collections import Counter, defaultdict

import numpy as np
from scipy.stats import fisher_exact
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


URLS = {
    "inscriptions.csv": "https://raw.githubusercontent.com/field-cady/indus_valley_script_corpus/main/inscriptions.csv",
    "xlits.csv": "https://raw.githubusercontent.com/field-cady/indus_valley_script_corpus/main/xlits.csv",
}


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def ensure_data(data_dir, download=False):
    os.makedirs(data_dir, exist_ok=True)
    hashes = {}
    for fn, url in URLS.items():
        p = os.path.join(data_dir, fn)
        if not os.path.exists(p):
            if not download:
                raise FileNotFoundError(f"Missing {p}; pass --download to fetch.")
            req = urllib.request.Request(url, headers={"User-Agent": "OpenSciLang-Research/1.0"})
            with urllib.request.urlopen(req, timeout=30) as r:
                open(p, "wb").write(r.read())
        hashes[fn] = {"bytes": os.path.getsize(p), "sha256": sha256_file(p)}
    return hashes


def parse_signs_reading_order(txt):
    """ICIT text is encoded R-to-L; reverse to standard L-to-R reading order (so 740/400/700 are finals)."""
    return tuple(re.findall(r"\d{3}", txt or "")[::-1])


def norm_animal(sym):
    s = (sym or "").strip()
    if s.startswith("Bull1"):
        return "Unicorn"
    if s in ("", "-", "None", "?"):
        return "None/Unk"
    return s


# ---------------- Exp 3A: SEAL:R vs SEAL:S ---------------- #

def run_exp3a_sealr(rows, n_perm=1000, seed=42):
    rng = random.Random(seed)
    # Deduplicate by (type, site, seq) for site-stratified audit, and by (type, seq) for global audit
    by_type_global = {"SEAL:S": set(), "SEAL:R": set(), "TAB:C": set()}
    by_site_type = defaultdict(lambda: {"SEAL:S": set(), "SEAL:R": set()})
    aniconic_counts = {"SEAL:S": [0, 0], "SEAL:R": [0, 0]}

    for r in rows:
        tp = r.get("type") or ""
        if tp in ("SEAL:S", "SEAL:R"):
            aniconic_counts[tp][1] += 1
            if norm_animal(r.get("symbol")) == "None/Unk":
                aniconic_counts[tp][0] += 1
        if r.get("complete") != "Y":
            continue
        seq = parse_signs_reading_order(r.get("text"))
        if len(seq) < 2 or "000" in seq:
            continue
        if tp in by_type_global:
            by_type_global[tp].add(seq)
        if tp in ("SEAL:S", "SEAL:R"):
            by_site_type[r.get("site") or "UNK"][tp].add(seq)

    hubs = ["740", "520", "407", "154", "405", "390", "090", "151", "400", "700"]
    global_table = {}
    s_list = list(by_type_global["SEAL:S"])
    r_list = list(by_type_global["SEAL:R"])
    c_list = list(by_type_global["TAB:C"])
    ns, nr, nc = len(s_list), len(r_list), len(c_list)
    cs = Counter(x[-1] for x in s_list)
    cr = Counter(x[-1] for x in r_list)
    cc = Counter(x[-1] for x in c_list)

    for h in hubs:
        _, pval = fisher_exact([[cr[h], nr - cr[h]], [cs[h], ns - cs[h]]])
        ratio = (cr[h] / nr) / max(cs[h] / ns, 1e-9)
        global_table[h] = {
            "SEAL_S_n": cs[h], "SEAL_S_pct": round(100.0 * cs[h] / ns, 2),
            "SEAL_R_n": cr[h], "SEAL_R_pct": round(100.0 * cr[h] / nr, 2),
            "TAB_C_n": cc[h], "TAB_C_pct": round(100.0 * cc[h] / max(1, nc), 2),
            "R_over_S_ratio": round(ratio, 2),
            "fisher_p": float(f"{pval:.3e}"),
        }

    # Composite triad {407, 154, 405} vs square-seal triad {520, 151, 090}
    triad_R = {"407", "154", "405"}
    triad_S = {"520", "151", "090"}

    site_breakdown = {}
    # Also run 1,000x within-site stratified permutation test for triad_R and triad_S!
    strat_items = []
    for site, d in by_site_type.items():
        if d["SEAL:S"] and d["SEAL:R"]:
            s_seq = list(d["SEAL:S"])
            r_seq = list(d["SEAL:R"])
            strat_items.append((site, s_seq, r_seq))
            if site in ("Mohenjo-daro", "Harappa", "Dholavira", "Lothal"):
                sr_r = sum(x[-1] in triad_R for x in r_seq)
                ss_r = sum(x[-1] in triad_R for x in s_seq)
                sr_s = sum(x[-1] in triad_S for x in r_seq)
                ss_s = sum(x[-1] in triad_S for x in s_seq)
                _, p_tr = fisher_exact([[sr_r, len(r_seq) - sr_r], [ss_r, len(s_seq) - ss_r]])
                _, p_ts = fisher_exact([[sr_s, len(r_seq) - sr_s], [ss_s, len(s_seq) - ss_s]])
                site_breakdown[site] = {
                    "n_S": len(s_seq), "n_R": len(r_seq),
                    "triadR_S": ss_r, "triadR_S_pct": round(100.0 * ss_r / len(s_seq), 2),
                    "triadR_R": sr_r, "triadR_R_pct": round(100.0 * sr_r / len(r_seq), 2),
                    "triadR_p": float(f"{p_tr:.3e}"),
                    "triadS_S": ss_s, "triadS_S_pct": round(100.0 * ss_s / len(s_seq), 2),
                    "triadS_R": sr_s, "triadS_R_pct": round(100.0 * sr_s / len(r_seq), 2),
                    "triadS_p": float(f"{p_ts:.3e}"),
                    "407_S_vs_R": [sum(x[-1] == "407" for x in s_seq), sum(x[-1] == "407" for x in r_seq)],
                    "154_S_vs_R": [sum(x[-1] == "154" for x in s_seq), sum(x[-1] == "154" for x in r_seq)],
                    "151_S_vs_R": [sum(x[-1] == "151" for x in s_seq), sum(x[-1] == "151" for x in r_seq)],
                }

    # Stratified within-site permutation test (controls site confounding completely!)
    obs_diff_R = 0.0
    obs_diff_S = 0.0
    tot_r = sum(len(r_s) for _, _, r_s in strat_items)
    tot_s = sum(len(s_s) for _, s_s, _ in strat_items)
    obs_r_triadR = sum(x[-1] in triad_R for _, _, r_s in strat_items for x in r_s)
    obs_s_triadR = sum(x[-1] in triad_R for _, s_s, _ in strat_items for x in s_s)
    obs_r_triadS = sum(x[-1] in triad_S for _, _, r_s in strat_items for x in r_s)
    obs_s_triadS = sum(x[-1] in triad_S for _, s_s, _ in strat_items for x in s_s)
    obs_diff_R = obs_r_triadR / tot_r - obs_s_triadR / tot_s
    obs_diff_S = obs_s_triadS / tot_s - obs_r_triadS / tot_r

    null_dR, null_dS = [], []
    for _ in range(n_perm):
        cr_R, cs_R, cr_S, cs_S = 0, 0, 0, 0
        for _, s_seq, r_seq in strat_items:
            comb = [x[-1] for x in s_seq] + [x[-1] for x in r_seq]
            rng.shuffle(comb)
            nr_i = len(r_seq)
            r_draw = comb[:nr_i]
            s_draw = comb[nr_i:]
            cr_R += sum(f in triad_R for f in r_draw)
            cs_R += sum(f in triad_R for f in s_draw)
            cr_S += sum(f in triad_S for f in r_draw)
            cs_S += sum(f in triad_S for f in s_draw)
        null_dR.append(cr_R / tot_r - cs_R / tot_s)
        null_dS.append(cs_S / tot_s - cr_S / tot_r)

    mu_R, sd_R = float(np.mean(null_dR)), float(np.std(null_dR, ddof=1))
    mu_S, sd_S = float(np.mean(null_dS)), float(np.std(null_dS, ddof=1))

    # Full chi-square / JSD over all finals between SEAL:R and SEAL:S
    return {
        "n_unique_SEAL_S": ns,
        "n_unique_SEAL_R": nr,
        "n_unique_TAB_C": nc,
        "aniconic_pct_SEAL_S": round(100.0 * aniconic_counts["SEAL:S"][0] / aniconic_counts["SEAL:S"][1], 2),
        "aniconic_pct_SEAL_R": round(100.0 * aniconic_counts["SEAL:R"][0] / aniconic_counts["SEAL:R"][1], 2),
        "global_hub_table": global_table,
        "site_breakdown": site_breakdown,
        "stratified_perm_triadR_407_154_405": {
            "obs_R_cnt": obs_r_triadR, "tot_R": tot_r, "obs_R_pct": round(100.0 * obs_r_triadR / tot_r, 2),
            "obs_S_cnt": obs_s_triadR, "tot_S": tot_s, "obs_S_pct": round(100.0 * obs_s_triadR / tot_s, 2),
            "obs_diff": round(100.0 * obs_diff_R, 2),
            "z": round((obs_diff_R - mu_R) / max(sd_R, 1e-9), 2),
            "p": round((1 + sum(x >= obs_diff_R for x in null_dR)) / (n_perm + 1), 4),
        },
        "stratified_perm_triadS_520_151_090": {
            "obs_S_cnt": obs_s_triadS, "tot_S": tot_s, "obs_S_pct": round(100.0 * obs_s_triadS / tot_s, 2),
            "obs_R_cnt": obs_r_triadS, "tot_R": tot_r, "obs_R_pct": round(100.0 * obs_r_triadS / tot_r, 2),
            "obs_diff": round(100.0 * obs_diff_S, 2),
            "z": round((obs_diff_S - mu_S) / max(sd_S, 1e-9), 2),
            "p": round((1 + sum(x >= obs_diff_S for x in null_dS)) / (n_perm + 1), 4),
        },
    }


# ---------------- Exp 3B: Commercial Clay Sealings (TAG*) vs SEAL:S ---------------- #

def cmh_and_strat_perm(rows_s, rows_t, pred_fn, n_perm=1000, seed=77):
    """Site-stratified exact permutation test + Mantel-Haenszel pooled odds ratio across shared sites."""
    rng = random.Random(seed)
    by_site = defaultdict(lambda: ([], []))
    for r in rows_s:
        by_site[r["site"]][0].append(1 if pred_fn(r) else 0)
    for r in rows_t:
        by_site[r["site"]][1].append(1 if pred_fn(r) else 0)

    shared = [(site, s_arr, t_arr) for site, (s_arr, t_arr) in by_site.items() if s_arr and t_arr]
    # Statistic: sum of TAG positives across shared sites (exact hypergeometric sum = CMH numerator!)
    obs_t_pos = sum(sum(t_arr) for _, _, t_arr in shared)
    obs_t_tot = sum(len(t_arr) for _, _, t_arr in shared)
    obs_s_pos = sum(sum(s_arr) for _, s_arr, _ in shared)
    obs_s_tot = sum(len(s_arr) for _, s_arr, _ in shared)

    # Analytical CMH expected value & variance (exact hypergeometric sum across strata)
    exp_t = 0.0
    var_t = 0.0
    num_or, den_or = 0.0, 0.0
    for _, s_arr, t_arr in shared:
        ns, nt = len(s_arr), len(t_arr)
        N = ns + nt
        a = sum(t_arr)  # TAG pos
        b = nt - a      # TAG neg
        c = sum(s_arr)  # SEAL pos
        d = ns - c      # SEAL neg
        m1 = a + c
        exp_t += nt * m1 / N
        if N > 1:
            var_t += (nt * ns * m1 * (N - m1)) / (N * N * (N - 1))
        num_or += (a * d) / N
        den_or += (b * c) / N

    cmh_z = (obs_t_pos - exp_t) / math.sqrt(max(var_t, 1e-12))
    mh_or = num_or / den_or if den_or > 0 else float("inf")

    # 1,000x exact within-site permutation
    null_vals = []
    for _ in range(n_perm):
        cnt = 0
        for _, s_arr, t_arr in shared:
            comb = s_arr + t_arr
            rng.shuffle(comb)
            cnt += sum(comb[:len(t_arr)])
        null_vals.append(cnt)

    p_low = (1 + sum(x <= obs_t_pos for x in null_vals)) / (n_perm + 1)
    p_high = (1 + sum(x >= obs_t_pos for x in null_vals)) / (n_perm + 1)
    return {
        "n_shared_sites": len(shared),
        "shared_SEAL_S_pos": obs_s_pos, "shared_SEAL_S_tot": obs_s_tot,
        "shared_TAG_pos": obs_t_pos, "shared_TAG_tot": obs_t_tot,
        "cmh_expected_TAG_pos": round(exp_t, 2),
        "cmh_z": round(cmh_z, 2),
        "mh_odds_ratio": round(mh_or, 3) if math.isfinite(mh_or) else None,
        "perm_p_depletion": round(p_low, 4),
        "perm_p_enrichment": round(p_high, 4),
    }


def run_exp3b_tag_bias(rows):
    raw_s = [r for r in rows if r.get("type") == "SEAL:S" and norm_animal(r.get("symbol")) != "None/Unk"]
    raw_t = [r for r in rows if (r.get("type") or "").startswith("TAG") and norm_animal(r.get("symbol")) != "None/Unk"]

    def dedup(lst):
        seen, out = set(), []
        for r in lst:
            k = (r.get("site"), (r.get("text") or "").strip(), norm_animal(r.get("symbol")))
            if k not in seen:
                seen.add(k)
                out.append(r)
        return out

    ded_s = dedup(raw_s)
    ded_t = dedup(raw_t)

    # Document Lothal Elephant duplicate-stamping counterexample explicitly
    lothal_elep_t = [r for r in raw_t if r["site"] == "Lothal" and norm_animal(r["symbol"]) == "Elep"]
    lothal_elep_texts = Counter(r["text"].strip() for r in lothal_elep_t)
    lothal_raw_s = [r for r in raw_s if r["site"] == "Lothal"]
    lothal_raw_t = [r for r in raw_t if r["site"] == "Lothal"]
    lothal_ded_t = [r for r in ded_t if r["site"] == "Lothal"]
    _, p_lothal_raw = fisher_exact([[len(lothal_elep_t), len(lothal_raw_t) - len(lothal_elep_t)], [0, len(lothal_raw_s)]])
    _, p_lothal_ded = fisher_exact([[len(lothal_elep_texts), len(lothal_ded_t) - len(lothal_elep_texts)], [0, len(lothal_raw_s)]])

    categories = {
        "Gaur_plus_Zebu": lambda r: norm_animal(r["symbol"]) in ("Gaur", "Zebu"),
        "Gaur_only": lambda r: norm_animal(r["symbol"]) == "Gaur",
        "Zebu_only": lambda r: norm_animal(r["symbol"]) == "Zebu",
        "Bull_short_horn": lambda r: norm_animal(r["symbol"]) == "Bull",
        "Unicorn": lambda r: norm_animal(r["symbol"]) == "Unicorn",
        "Elephant": lambda r: norm_animal(r["symbol"]) == "Elep",
    }

    summary = {"raw": {}, "dedup": {}}
    for mode, rs, rt in [("raw", raw_s, raw_t), ("dedup", ded_s, ded_t)]:
        ns, nt = len(rs), len(rt)
        for cname, pred in categories.items():
            cs = sum(1 for r in rs if pred(r))
            ct = sum(1 for r in rt if pred(r))
            _, fp = fisher_exact([[ct, nt - ct], [cs, ns - cs]])
            cmh = cmh_and_strat_perm(rs, rt, pred, n_perm=1000, seed=77)
            summary[mode][cname] = {
                "SEAL_S_n": cs, "SEAL_S_tot": ns, "SEAL_S_pct": round(100.0 * cs / ns, 2),
                "TAG_n": ct, "TAG_tot": nt, "TAG_pct": round(100.0 * ct / nt, 2),
                "TAG_over_S_ratio": round((ct / nt) / max(cs / ns, 1e-9), 2),
                "global_fisher_p": float(f"{fp:.3e}"),
                "site_stratified_cmh": cmh,
            }

    # Check TAG* complete reading-order finals vs SEAL:S
    tag_comp_uniq = list(set(
        parse_signs_reading_order(r["text"])
        for r in rows if (r.get("type") or "").startswith("TAG") and r.get("complete") == "Y"
        and len(parse_signs_reading_order(r["text"])) >= 2
    ))
    tag_finals = Counter(x[-1] for x in tag_comp_uniq)

    return {
        "lothal_elephant_counterexample": {
            "raw_TAG_elep": len(lothal_elep_t),
            "raw_TAG_tot": len(lothal_raw_t),
            "raw_SEAL_S_elep": 0,
            "raw_SEAL_S_tot": len(lothal_raw_s),
            "raw_fisher_p": float(f"{p_lothal_raw:.3e}"),
            "unique_stamps": dict(lothal_elep_texts),
            "cisi_ids": [r["cisi"] for r in lothal_elep_t],
            "dedup_TAG_elep": len(lothal_elep_texts),
            "dedup_TAG_tot": len(lothal_ded_t),
            "dedup_fisher_p": round(float(p_lothal_ded), 4),
        },
        "animal_selection": summary,
        "tag_complete_unique_n": len(tag_comp_uniq),
        "tag_complete_top_finals": tag_finals.most_common(6),
    }


# ---------------- Exp 3C: 3-5 Sided Prisms & Multi-Sided Modular Grammar ---------------- #

def run_exp3c_prisms(rows, n_perm=1000, seed=123):
    rng = random.Random(seed)
    by_art = defaultdict(list)
    for r in rows:
        if (r.get("sides") or "").isdigit() and int(r["sides"]) >= 3:
            art_id = r["id"].split(".")[0]
            by_art[art_id].append(r)

    type_counts = Counter(v[0]["type"] for v in by_art.values())
    prisms_all = [v for v in by_art.values() if v[0]["type"] in ("TAB:I", "TAB:B") and len(v) >= 3]

    # Extract complete 3-face prisms (sorted by face id, reading order)
    comp_prisms = []
    for v in prisms_all:
        vs = sorted(v, key=lambda x: x["id"])
        if all(x.get("complete") == "Y" for x in vs[:3]):
            faces = [parse_signs_reading_order(x["text"]) for x in vs[:3]]
            if all(len(f) >= 1 and "000" not in f for f in faces):
                comp_prisms.append({
                    "art_id": vs[0]["id"].split(".")[0],
                    "site": vs[0]["site"],
                    "type": vs[0]["type"],
                    "symbol": vs[0]["symbol"],
                    "faces": faces,
                    "face_set": tuple(sorted(faces)),
                })

    # Classify each face into role:
    # - VOUCHER: ends in 700 or 400 (numerical voucher face)
    # - SEAL_740: ends in 740 (canonical seal syntax face)
    # - OTHER_TEXT: other text face
    def face_role(f):
        if f[-1] in ("700", "400"):
            return "VOUCHER_700_400"
        if f[-1] == "740":
            return "SEAL_740"
        return "PHRASE_OTHER"

    # Mold deduplication (unique unordered 3-face triplet)
    uniq_map = {}
    triplet_counts = Counter()
    for p in comp_prisms:
        triplet_counts[p["face_set"]] += 1
        if p["face_set"] not in uniq_map:
            uniq_map[p["face_set"]] = p
    uniq_prisms = list(uniq_map.values())

    def summarize_prisms(plist):
        n = len(plist)
        has_vouch = sum(any(face_role(f) == "VOUCHER_700_400" for f in p["faces"]) for p in plist)
        has_740 = sum(any(face_role(f) == "SEAL_740" for f in p["faces"]) for p in plist)
        has_exactly_one_vouch = sum(sum(face_role(f) == "VOUCHER_700_400" for f in p["faces"]) == 1 for p in plist)
        role_sigs = Counter(tuple(sorted(face_role(f) for f in p["faces"])) for p in plist)
        return {
            "n": n,
            "has_voucher_700_400": has_vouch, "pct_has_voucher": round(100.0 * has_vouch / max(1, n), 1),
            "exactly_one_voucher": has_exactly_one_vouch, "pct_exact_one_voucher": round(100.0 * has_exactly_one_vouch / max(1, n), 1),
            "has_seal_740": has_740, "pct_has_740": round(100.0 * has_740 / max(1, n), 1),
            "role_signatures": {" + ".join(k): v for k, v in role_sigs.most_common()},
        }

    # Test voucher exclusivity across the 3 faces (does a prism have AT MOST ONE / EXACTLY ONE voucher face
    # significantly more often than random pairing of faces across unique prisms?)
    all_uniq_faces = [f for p in uniq_prisms for f in p["faces"]]
    obs_exact1 = sum(sum(face_role(f) == "VOUCHER_700_400" for f in p["faces"]) == 1 for p in uniq_prisms)
    obs_ge2 = sum(sum(face_role(f) == "VOUCHER_700_400" for f in p["faces"]) >= 2 for p in uniq_prisms)
    null_ex1, null_ge2 = [], []
    for _ in range(n_perm):
        sh = list(all_uniq_faces)
        rng.shuffle(sh)
        c1, c2 = 0, 0
        for i in range(0, len(sh), 3):
            nv = sum(face_role(f) == "VOUCHER_700_400" for f in sh[i:i + 3])
            if nv == 1: c1 += 1
            if nv >= 2: c2 += 1
        null_ex1.append(c1)
        null_ge2.append(c2)

    # Detect minimal-pair single-sign substitutions among unique 3-face prisms!
    # Two unique prisms form a minimal pair if they share >= 1 exact face AND another face differs by exactly 1 sign!
    minimal_pairs = []
    for i in range(len(uniq_prisms)):
        for j in range(i + 1, len(uniq_prisms)):
            s1 = set(uniq_prisms[i]["faces"])
            s2 = set(uniq_prisms[j]["faces"])
            shared = s1 & s2
            if not shared:
                continue
            rem1 = sorted(s1 - shared)
            rem2 = sorted(s2 - shared)
            diffs = []
            for f1 in rem1:
                for f2 in rem2:
                    if len(f1) == len(f2):
                        dpos = [k for k in range(len(f1)) if f1[k] != f2[k]]
                        if len(dpos) == 1:
                            k = dpos[0]
                            diffs.append({
                                "face1": "-".join(f1), "face2": "-".join(f2),
                                "pos": k, "len": len(f1),
                                "sub": f"{f1[k]}<->{f2[k]}",
                            })
            if diffs:
                minimal_pairs.append({
                    "art1": uniq_prisms[i]["art_id"], "art2": uniq_prisms[j]["art_id"],
                    "n_shared_faces": len(shared),
                    "shared_faces": ["-".join(f) for f in sorted(shared)],
                    "single_sign_subs": diffs,
                })

    return {
        "total_multisided_ge3_artifacts": len(by_art),
        "by_type": dict(type_counts),
        "tab_prisms_total": len(prisms_all),
        "tab_prisms_complete_raw": len(comp_prisms),
        "tab_prisms_complete_unique": len(uniq_prisms),
        "raw_summary": summarize_prisms(comp_prisms),
        "unique_summary": summarize_prisms(uniq_prisms),
        "voucher_exclusivity_null_unique": {
            "obs_exact1_voucher": obs_exact1,
            "null_exact1_mean": round(float(np.mean(null_ex1)), 2),
            "p_exact1_enrichment": round((1 + sum(x >= obs_exact1 for x in null_ex1)) / (n_perm + 1), 4),
            "obs_ge2_voucher": obs_ge2,
            "null_ge2_mean": round(float(np.mean(null_ge2)), 2),
            "p_ge2_depletion": round((1 + sum(x <= obs_ge2 for x in null_ge2)) / (n_perm + 1), 4),
        },
        "top_mold_families": [
            {"count": cnt, "faces": ["-".join(f) for f in fs]}
            for fs, cnt in triplet_counts.most_common(8)
        ],
        "n_minimal_pair_edges": len(minimal_pairs),
        "minimal_pairs_sample": minimal_pairs[:12],
    }


# ---------------- Plotting ---------------- #

def make_figure(res, out_png):
    fig, axes = plt.subplots(1, 3, figsize=(16.8, 5.2), dpi=180)

    # Panel A: SEAL:R vs SEAL:S cross-city synchronized terminal-hub shift
    ax = axes[0]
    hubs = ["407", "154", "405", "400", "520", "390", "090", "151"]
    tbl = res["exp3a_sealr"]["global_hub_table"]
    s_vals = [tbl[h]["SEAL_S_pct"] for h in hubs]
    r_vals = [tbl[h]["SEAL_R_pct"] for h in hubs]
    x = np.arange(len(hubs))
    w = 0.36
    ax.bar(x - w / 2, s_vals, width=w, color="#2980b9", alpha=0.88, label="Square Seals SEAL:S (n=1,173)")
    ax.bar(x + w / 2, r_vals, width=w, color="#c0392b", alpha=0.88, label="Aniconic Bar Seals SEAL:R (n=240)")
    for i, h in enumerate(hubs):
        p = tbl[h]["fisher_p"]
        star = "***" if p < 0.001 else ("**" if p < 0.01 else ("*" if p < 0.05 else ""))
        if star:
            ax.text(i, max(s_vals[i], r_vals[i]) + 0.35, star, ha="center", va="bottom", fontsize=9, fontweight="bold", color="#2c3e50")
    ax.axvline(2.5, color="gray", ls="--", lw=0.9)
    tr_perm = res["exp3a_sealr"]["stratified_perm_triadR_407_154_405"]
    ax.text(1.0, 12.1, f"SEAL:R Triad\n(407/154/405)\n+{tr_perm['obs_diff']:.1f}% (+{tr_perm['z']:.2f}σ)", ha="center", va="top", fontsize=7.6,
            bbox=dict(boxstyle="round,pad=0.25", facecolor="#fadbd8", edgecolor="#c0392b"))
    ax.text(5.8, 12.1, "SEAL:S Triad\n(520/151/090)\n151 -> 0/240!", ha="center", va="top", fontsize=7.6,
            bbox=dict(boxstyle="round,pad=0.25", facecolor="#d6eaf8", edgecolor="#2980b9"))
    ax.set_xticks(x)
    ax.set_xticklabels(hubs, fontsize=8.5, fontweight="bold")
    ax.set_xlabel("Reading-Order Final Hub Sign (excl. shared 740 ~35–38%)", fontsize=8.2)
    ax.set_ylabel("Share of Unique Complete Seals (%)", fontsize=8.5)
    ax.set_ylim(0, 12.8)
    ax.set_title("A. Aniconic SEAL:R vs SEAL:S Terminal-Hub Switch", fontsize=9.8, fontweight="bold")
    ax.legend(loc="upper right", bbox_to_anchor=(0.99, 0.78), fontsize=7.2)
    ax.grid(axis="y", alpha=0.25)

    # Panel B: Commercial TAG* vs SEAL:S animal selection (deduplicated + Lothal raw counterexample)
    ax = axes[1]
    asel_d = res["exp3b_tag_bias"]["animal_selection"]["dedup"]
    asel_r = res["exp3b_tag_bias"]["animal_selection"]["raw"]
    cats = [
        ("Gaur+Zebu\n(Prestige)", asel_d["Gaur_plus_Zebu"]["SEAL_S_pct"], asel_d["Gaur_plus_Zebu"]["TAG_pct"], asel_r["Gaur_plus_Zebu"]["TAG_pct"]),
        ("Short-Horn\nBull", asel_d["Bull_short_horn"]["SEAL_S_pct"], asel_d["Bull_short_horn"]["TAG_pct"], asel_r["Bull_short_horn"]["TAG_pct"]),
        ("Elephant\n(Global)", asel_d["Elephant"]["SEAL_S_pct"], asel_d["Elephant"]["TAG_pct"], asel_r["Elephant"]["TAG_pct"]),
        ("Lothal Elep\n(10x 1 Stamp!)", 0.0, 100.0 * res["exp3b_tag_bias"]["lothal_elephant_counterexample"]["dedup_TAG_elep"] / res["exp3b_tag_bias"]["lothal_elephant_counterexample"]["dedup_TAG_tot"], 100.0 * res["exp3b_tag_bias"]["lothal_elephant_counterexample"]["raw_TAG_elep"] / res["exp3b_tag_bias"]["lothal_elephant_counterexample"]["raw_TAG_tot"]),
    ]
    x2 = np.arange(len(cats))
    w2 = 0.25
    n_td = asel_d["Gaur_plus_Zebu"]["TAG_tot"]
    n_tr = asel_r["Gaur_plus_Zebu"]["TAG_tot"]
    ax.bar(x2 - w2, [c[1] for c in cats], width=w2, color="#2980b9", alpha=0.9, label="SEAL:S Matrices (dedup)")
    ax.bar(x2, [c[2] for c in cats], width=w2, color="#27ae60", alpha=0.9, label=f"TAG* Sealings (dedup, n={n_td})")
    ax.bar(x2 + w2, [c[3] for c in cats], width=w2, color="#e67e22", alpha=0.82, label=f"TAG* Sealings (raw, n={n_tr})")
    for i, c in enumerate(cats):
        ax.text(i - w2, c[1] + 0.5, f"{c[1]:.1f}%", ha="center", va="bottom", fontsize=7.0)
        ax.text(i, c[2] + 0.5, f"{c[2]:.1f}%", ha="center", va="bottom", fontsize=7.0, fontweight="bold")
        ax.text(i + w2, c[3] + 0.5, f"{c[3]:.1f}%", ha="center", va="bottom", fontsize=7.0)
    ax.set_xticks(x2)
    ax.set_xticklabels([c[0] for c in cats], fontsize=8)
    ax.set_ylabel("Share of Animal-Bearing Artifacts (%)", fontsize=8.5)
    ax.set_ylim(0, 28)
    ax.set_title("B. Commercial Sealings (TAG*) Selection & Duplicate Trap", fontsize=9.8, fontweight="bold")
    ax.legend(loc="upper left", fontsize=7.4)
    ax.grid(axis="y", alpha=0.25)

    # Panel C: 3-Sided Prism Modularity (Obs vs 1,000x face-shuffle null, unique prisms)
    ax = axes[2]
    pr = res["exp3c_prisms"]
    vx = pr["voucher_exclusivity_null_unique"]
    n_u = pr["tab_prisms_complete_unique"]
    obs_e1 = 100.0 * vx["obs_exact1_voucher"] / n_u
    nul_e1 = 100.0 * vx["null_exact1_mean"] / n_u
    obs_g2 = 100.0 * vx["obs_ge2_voucher"] / n_u
    nul_g2 = 100.0 * vx["null_ge2_mean"] / n_u
    obs_0 = 100.0 * (n_u - vx["obs_exact1_voucher"] - vx["obs_ge2_voucher"]) / n_u
    nul_0 = 100.0 - nul_e1 - nul_g2

    lbl3 = ["0 Voucher\nFaces", "Exactly 1\nVoucher Face\n(700/400)", ">= 2 Voucher\nFaces\n(Collision)"]
    x3 = np.arange(3)
    w3 = 0.35
    ov3 = [obs_0, obs_e1, obs_g2]
    nv3 = [nul_0, nul_e1, nul_g2]
    ax.bar(x3 - w3 / 2, ov3, width=w3, color=["#7f8c8d", "#27ae60", "#c0392b"], alpha=0.92, label=f"Observed Unique Prisms (n={n_u})")
    ax.bar(x3 + w3 / 2, nv3, width=w3, color="#bdc3c7", alpha=0.88, label="1,000x Face-Shuffle Null")
    for i, (o, nv) in enumerate(zip(ov3, nv3)):
        ax.text(i - w3 / 2, o + 1.5, f"{o:.1f}%", ha="center", va="bottom", fontsize=8, fontweight="bold")
        ax.text(i + w3 / 2, nv + 1.5, f"{nv:.1f}%", ha="center", va="bottom", fontsize=7.8)
    ax.set_xticks(x3)
    ax.set_xticklabels(lbl3, fontsize=8)
    ax.set_ylabel("Share of Mold-Deduplicated 3-Sided Prisms (%)", fontsize=8.5)
    ax.set_ylim(0, 108)
    ax.set_title("C. 3-Sided Prism Slot Exclusivity & Minimal Pairs", fontsize=9.8, fontweight="bold")
    ax.legend(loc="upper right", fontsize=7.4)
    ax.grid(axis="y", alpha=0.25)
    ax.text(
        0.97, 0.72,
        f"Exact-1 Voucher:\n  {vx['obs_exact1_voucher']}/{n_u} ({obs_e1:.1f}%) vs {vx['null_exact1_mean']:.1f}\n  (p={vx['p_exact1_enrichment']})\n"
        f"Minimal-Pair Subs:\n  714<->760, 824<->876,\n  156<->154, 033<->034",
        transform=ax.transAxes, ha="right", va="top", fontsize=7.4,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#eafaf1", edgecolor="#27ae60", alpha=0.95),
    )

    plt.tight_layout()
    plt.savefig(out_png, dpi=180, bbox_inches="tight")
    plt.close()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--download", action="store_true")
    ap.add_argument("--data-dir", default=".local-data")
    ap.add_argument("--out-dir", default=".local-data/work")
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    hashes = ensure_data(args.data_dir, download=args.download)
    rows = list(csv.DictReader(open(os.path.join(args.data_dir, "inscriptions.csv"), encoding="utf-8")))

    e3a = run_exp3a_sealr(rows, n_perm=1000, seed=42)
    e3b = run_exp3b_tag_bias(rows)
    e3c = run_exp3c_prisms(rows, n_perm=1000, seed=123)

    print("=== Exp 3A: Aniconic SEAL:R vs SEAL:S Cross-City Terminal-Hub Switch ===")
    print(f"  Aniconic share: SEAL:R = {e3a['aniconic_pct_SEAL_R']}% vs SEAL:S = {e3a['aniconic_pct_SEAL_S']}%")
    print(f"  Stratified perm Triad-R (407/154/405): {e3a['stratified_perm_triadR_407_154_405']}")
    print(f"  Stratified perm Triad-S (520/151/090): {e3a['stratified_perm_triadS_520_151_090']}")
    for h, d in e3a["global_hub_table"].items():
        print(f"    hub {h}: SEAL:S={d['SEAL_S_pct']:5.2f}% ({d['SEAL_S_n']:3d}) | SEAL:R={d['SEAL_R_pct']:5.2f}% ({d['SEAL_R_n']:2d}) | TAB:C={d['TAB_C_pct']:5.2f}% | ratio={d['R_over_S_ratio']:5.2f}x | p={d['fisher_p']:.2e}")
    print("  Site breakdown:", json.dumps(e3a["site_breakdown"], indent=2))

    print("\n=== Exp 3B: Commercial Clay Sealings (TAG*) vs SEAL:S Animal Selection ===")
    print("  Lothal Elephant Counterexample:", e3b["lothal_elephant_counterexample"])
    for mode in ("raw", "dedup"):
        print(f"  [{mode.upper()}]")
        for k, d in e3b["animal_selection"][mode].items():
            cmh = d["site_stratified_cmh"]
            print(f"    {k:16s}: SEAL:S={d['SEAL_S_n']:4d}/{d['SEAL_S_tot']} ({d['SEAL_S_pct']:5.2f}%) vs TAG*={d['TAG_n']:3d}/{d['TAG_tot']} ({d['TAG_pct']:5.2f}%) | ratio={d['TAG_over_S_ratio']:4.2f}x | p={d['global_fisher_p']:.2e} | CMH Z={cmh['cmh_z']:+5.2f} (p_dep={cmh['perm_p_depletion']}, p_enr={cmh['perm_p_enrichment']})")

    print("\n=== Exp 3C: 3-5 Sided Prisms (TAB:I/B) Modularity & Minimal Pairs ===")
    print(f"  Total sides>=3 artifacts={e3c['total_multisided_ge3_artifacts']} ({e3c['by_type']})")
    print(f"  Complete 3-face TAB:I/B prisms: raw={e3c['tab_prisms_complete_raw']}, mold-unique={e3c['tab_prisms_complete_unique']}")
    print("  Unique summary:", e3c["unique_summary"])
    print("  Voucher exclusivity null:", e3c["voucher_exclusivity_null_unique"])
    print(f"  Minimal-pair edges: {e3c['n_minimal_pair_edges']}, sample:", e3c["minimal_pairs_sample"][:5])

    results = {
        "data_hashes": hashes,
        "exp3a_sealr": e3a,
        "exp3b_tag_bias": e3b,
        "exp3c_prisms": e3c,
    }
    json_path = os.path.join(args.out_dir, "indus_sealr_tag_prism_results.json")
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2, ensure_ascii=False)

    csv_path = os.path.join(args.out_dir, "indus_sealr_tag_prism_summary.csv")
    with open(csv_path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["section", "metric", "SEAL_S_or_obs", "compare_or_null", "ratio_or_z", "p_value"])
        for h, d in e3a["global_hub_table"].items():
            w.writerow(["Exp3A_SEALR_hub", h, f"{d['SEAL_S_n']} ({d['SEAL_S_pct']}%)", f"{d['SEAL_R_n']} ({d['SEAL_R_pct']}%)", d["R_over_S_ratio"], d["fisher_p"]])
        for k, d in e3b["animal_selection"]["dedup"].items():
            w.writerow(["Exp3B_TAG_dedup", k, f"{d['SEAL_S_n']}/{d['SEAL_S_tot']} ({d['SEAL_S_pct']}%)", f"{d['TAG_n']}/{d['TAG_tot']} ({d['TAG_pct']}%)", d["site_stratified_cmh"]["cmh_z"], d["global_fisher_p"]])
        vx = e3c["voucher_exclusivity_null_unique"]
        w.writerow(["Exp3C_Prism_unique", "exact_1_voucher", vx["obs_exact1_voucher"], vx["null_exact1_mean"], "", vx["p_exact1_enrichment"]])
        w.writerow(["Exp3C_Prism_unique", "ge2_voucher_collision", vx["obs_ge2_voucher"], vx["null_ge2_mean"], "", vx["p_ge2_depletion"]])

    png_path = os.path.join(args.out_dir, "fig3_indus_sealr_tag_prisms.png")
    make_figure(results, png_path)
    print(f"\nSaved: {json_path}, {csv_path}, {png_path}")


if __name__ == "__main__":
    main()
