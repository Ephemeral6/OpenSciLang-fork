#!/usr/bin/env python3
"""
Pillar 3 (Route B): Independent Adversarial Stress-Test & Counterexample Audit
of Merged Route A Core Claims (e8c8 & cd2f).
==============================================================================
  Exp 3A (Audit of e8c8's -13.05σ 7-Hub Mutual Exclusivity):
    Decomposes the Position-Slot Pigeonhole Artifact in e8c8's position-blind
    permutation null by comparing Position-Blind Null vs Exact (pos, L)
    Slot-Preserving Null (500 permutations each) across:
      - Indus ICIT-641 Tier-2 Rival Hubs {740,520,700,151,154,156,527} (All & Held-Out MohD)
      - Indus ICIT-641 Raw Top-7 Finals (mixing Tier-2 hubs & Tier-3 enclitics 400/090)
      - Real Epigraphic Mahadevan-M77 mapped Tier-2 Rival Hubs & Raw Top-7
      - Indus Canon-229 mapped Tier-2 Rival Hubs & Raw Top-7
      - Deciphered Mycenaean Linear B Top-7 inflected suffixes (positive control)
      - Non-linguistic Proto-Elamite pure numerals Top-7
      - Easter Island Rongorongo Top-7 (atom6)
      - Synthetic Non-Linguistic 7-Guild Order-0 Mixture Top-7

  Exp 3B (Constructive Counterexample & Empirical EM Mixture Stress-Test of cd2f's Tri>Bi):
    (i)  Constructive Counterexample: A zero-grammar, purely non-linguistic 7-Guild
         Order-0 Fixed-Slot Mixture destroys cd2f's exact 50x Order-1 Markov surrogate
         referee (Tri>Bi > +0.20 bits/sign, > +15σ!), proving Tri>Bi > Markov-1 is
         NOT sufficient to separate natural language from latent-class non-linguistic
         emblem templates.
    (ii) Empirical EM K-Component Order-0 Latent-Class Slot Mixture (K=1, 3, 7, 15)
         fitted directly to REAL Indus ICIT-641, Mahadevan-M77, and Canon-229: tests
         whether REAL Indus actually collapses into K<=15 Order-0 latent templates.
    (iii) Within-Hub Stratification (740-only, 740-stripped stem s[:-1], non-740)
         quantifies how much of Indus Tri>Bi is terminal-hub coupling vs genuine
         stem-internal Order-2 phrase structure.

Usage:
  python route_a_adversarial_stress_test.py --datadir .local-data --outdir .
  python route_a_adversarial_stress_test.py --download --outdir .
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
import zipfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


URLS = {
    "indus_inscriptions.csv": "https://raw.githubusercontent.com/field-cady/indus_valley_script_corpus/main/inscriptions.csv",
    "indus_xlits.csv": "https://raw.githubusercontent.com/field-cady/indus_valley_script_corpus/main/xlits.csv",
    "mayig_indus.zip": "https://github.com/mayig/indus-valley-script-corpus/archive/refs/heads/main.zip",
    "LinearBInscriptions.js": "https://raw.githubusercontent.com/mwenge/linearb.xyz/master/LinearBInscriptions.js",
    "proto_elamite.atf": "https://cdli.earth/search?f%5Bperiod%5D%5B0%5D=Proto-Elamite+%28ca.+3100-2900+BC%29&format=atf&aspect=inscriptions&limit=2000",
    "rongorongo_unified.json": "https://raw.githubusercontent.com/KubaFracek/rongorongo-decipherment-lab/main/data/processed/rongorongo_unified.json",
}

E8C8_TIER2_HUBS = {"740", "520", "700", "151", "154", "156", "527"}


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


def load_crosswalks(datadir: str):
    zf = zipfile.ZipFile(os.path.join(datadir, "mayig_indus.zip"))
    w2m = {}
    for fn in sorted(zf.namelist()):
        if "/features/P" in fn and fn.endswith(".json"):
            d = json.loads(zf.read(fn).decode("utf-8"))
            ms = sorted(d.get("mahadevan_graphemes", []))
            for w in d.get("wells_graphemes", []):
                wn = w.lstrip("W").zfill(3)
                if ms and wn not in w2m:
                    w2m[wn] = ms[0]
    canon = {}
    for r in csv.DictReader(open(os.path.join(datadir, "indus_xlits.csv"), encoding="utf-8")):
        k = re.sub(r"[^0-9]", "", r["sign"])
        v = re.sub(r"[^0-9]", "", r["canonical"])
        if k and v:
            canon[k] = v
    return w2m, canon


def load_indus(datadir: str, map_dict=None):
    rows = list(csv.DictReader(open(os.path.join(datadir, "indus_inscriptions.csv"), encoding="utf-8")))
    tr_r, te_r = [], []
    for r in rows:
        if r.get("complete", "").strip().upper() != "Y":
            continue
        parts = [p for p in r.get("text", "").strip().strip("+").split("-") if p]
        if len(parts) < 2 or "000" in parts:
            continue
        seq = tuple(reversed(parts))
        if map_dict is not None:
            seq = tuple(map_dict.get(x, x) for x in seq)
        (te_r if r.get("site", "") == "Mohenjo-daro" else tr_r).append(seq)
    tr = list(dict.fromkeys(tr_r)); trs = set(tr)
    te = list(dict.fromkeys(s for s in te_r if s not in trs))
    return tr, te


def load_linear_b_words(datadir: str):
    txt = open(os.path.join(datadir, "LinearBInscriptions.js"), encoding="utf-8").read()
    m = re.search(r"new Map\s*\(\s*\[", txt)
    body = re.sub(r"\\u\{([0-9a-fA-F]+)\}", lambda mm: chr(int(mm.group(1), 16)), txt[m.end() - 1:])
    body = re.sub(r",\s*([\]}])", r"\1", body)
    entries, _ = json.JSONDecoder().raw_decode(body)
    syl_re = re.compile(r"^[a-z]{1,3}[0-9]?$")
    by_site = collections.defaultdict(set)
    for _, doc in entries:
        site = doc.get("site", "UNK")
        for w in doc.get("transliteratedWords", []):
            if not isinstance(w, str) or "-" not in w:
                continue
            wl = w.strip().lower()
            if any(c in wl for c in ["[", "]", "?", "*", "\n", " ", "/"]):
                continue
            parts = wl.split("-")
            if len(parts) >= 2 and all(syl_re.match(p) for p in parts):
                by_site[site].add(tuple(parts))
    tr = sorted(by_site["Pylos"]); trs = set(tr)
    te = sorted(by_site["Knossos"] - trs)
    return tr, te


def load_pe_numerals(datadir: str):
    txt = open(os.path.join(datadir, "proto_elamite.atf"), encoding="utf-8", errors="replace").read()
    tabs = [t for t in re.split(r"(?=^&P\d+)", txt, flags=re.M) if t.startswith("&P")]
    seqs = []
    for t in tabs:
        for ln in t.splitlines():
            ls = ln.strip()
            if not re.match(r"^\d+[a-z0-9\.]*['\"]*\.\s", ls) or any(c in ls for c in "[]#?") or "n(" in ls:
                continue
            body = re.sub(r"\|[^|]*\|", "", ls)
            nums = [sg for _, sg in re.findall(r"(\d+)\((N[A-Za-z0-9@~_]+)\)", body)]
            if len(nums) >= 3:
                seqs.append(tuple(nums))
    return list(dict.fromkeys(seqs))


def load_rr_atom6(datadir: str):
    rr = json.load(open(os.path.join(datadir, "rongorongo_unified.json"), encoding="utf-8"))
    seqs = []
    for _, tab in sorted(rr.items()):
        for ln in tab.get("lines", []):
            raw = [x for x in ln.get("intact", []) if x and x != "?" and "x" not in x.lower()]
            atom = []
            for x in raw:
                for a in x.replace("--", ".").split("."):
                    m = re.match(r"^(\d{3})", a)
                    if m:
                        atom.append(m.group(1))
            for i in range(0, len(atom) - 6 + 1, 6):
                seqs.append(tuple(atom[i:i + 6]))
    return list(dict.fromkeys(seqs))


def make_synthetic_7guild_order0(n_tr=1080, n_te=1030, seed=123):
    """
    Constructive Non-Linguistic Counterexample:
    7 guilds; within each guild, all 5 slots are drawn INDEPENDENTLY (Order-0, zero syntax!).
    Slot 4 holds the guild's own mutually exclusive terminal hub (85%) or shared enclitic (15%).
    """
    rng = random.Random(seed)
    K, V_syn = 7, 120
    guild_dists = []
    for k in range(K):
        sd = []
        for pos in range(5):
            if pos == 4:
                probs = {f"HUB_{k}": 0.85, "ENCL_0": 0.10, "ENCL_1": 0.05}
            else:
                base = k * 14 + pos * 3
                syms = [f"S_{(base + j) % V_syn}" for j in range(6)]
                ws = [0.35, 0.25, 0.18, 0.10, 0.07, 0.05]
                probs = dict(zip(syms, ws))
            sd.append((list(probs.keys()), list(probs.values())))
        guild_dists.append(sd)

    seen = set()
    all_s = []
    while len(all_s) < n_tr + n_te:
        k = rng.randrange(K)
        seq = tuple(rng.choices(syms, weights=ws, k=1)[0] for syms, ws in guild_dists[k])
        if seq not in seen:
            seen.add(seq)
            all_s.append(seq)
    return all_s[:n_tr], all_s[n_tr:], {f"HUB_{k}" for k in range(K)}


def audit_exclusivity(name, seqs, sub_set, n_perm=500, seed=777):
    """
    Directly compares e8c8's Position-Blind Permutation Null vs Exact (pos, L)
    Slot-Preserving Permutation Null.
    """
    rng = random.Random(seed)
    obs = sum(1 for s in seqs if len({x for x in s if x in sub_set}) >= 2)
    # Also compute final-slot share of sub_set tokens
    tot_occ = fin_occ = 0
    for s in seqs:
        for i, x in enumerate(s):
            if x in sub_set:
                tot_occ += 1
                if i == len(s) - 1:
                    fin_occ += 1
    pct_final = 100.0 * fin_occ / max(1, tot_occ)

    # Null 1: Position-Blind (exact e8c8 algorithm)
    toks = [x for s in seqs for x in s]
    lens = [len(s) for s in seqs]
    n_blind = []
    for _ in range(n_perm):
        sh = toks[:]
        rng.shuffle(sh)
        p = mc = 0
        for L in lens:
            if len({x for x in sh[p:p + L] if x in sub_set}) >= 2:
                mc += 1
            p += L
        n_blind.append(mc)

    # Null 2: Exact (pos, L) Slot-Preserving Permutation
    buckets = collections.defaultdict(list)
    for s in seqs:
        L = len(s)
        for i, x in enumerate(s):
            buckets[(i, L)].append(x)
    n_slot = []
    for _ in range(n_perm):
        shb = {k: rng.sample(v, len(v)) for k, v in buckets.items()}
        idx = collections.Counter()
        mc = 0
        for L in lens:
            row = []
            for i in range(L):
                row.append(shb[(i, L)][idx[(i, L)]]); idx[(i, L)] += 1
            if len({x for x in row if x in sub_set}) >= 2:
                mc += 1
        n_slot.append(mc)

    b_mu, b_sd = float(np.mean(n_blind)), max(float(np.std(n_blind)), 1e-6)
    s_mu, s_sd = float(np.mean(n_slot)), max(float(np.std(n_slot)), 1e-6)
    z_blind = (obs - b_mu) / b_sd
    z_slot = (obs - s_mu) / s_sd
    p_slot = (1 + sum(x <= obs for x in n_slot)) / (n_perm + 1)
    # Inflation factor: how much of blind Z was pure slot-pigeonhole
    pigeonhole_drop_pct = round(100.0 * (b_mu - s_mu) / max(b_mu, 1e-6), 1)
    return {
        "name": name, "n_seqs": len(seqs), "set_size": len(sub_set),
        "pct_occ_at_final": round(pct_final, 1),
        "obs_cooc": obs,
        "blind_null_mean": round(b_mu, 2), "blind_null_sd": round(b_sd, 2),
        "blind_ratio": round(obs / max(b_mu, 1e-9), 3), "blind_z": round(z_blind, 2),
        "slot_null_mean": round(s_mu, 2), "slot_null_sd": round(s_sd, 2),
        "slot_ratio": round(obs / max(s_mu, 1e-9), 3), "slot_z": round(z_slot, 2),
        "slot_p_repulsion": round(p_slot, 4),
        "null_expectation_drop_pct": pigeonhole_drop_pct,
    }


def eval_order2_cd2f_exact(tr_seqs, te_seqs, n_m1=50, seed=42):
    """Exact cd2f Steelman JM evaluator + 50x exact Order-1 Markov surrogate."""
    vset = {x for s in tr_seqs + te_seqs for x in s}
    V = len(vset)

    def score_pair(tr_s, te_s, fixed_wt=None):
        tr_sub = [s for i, s in enumerate(tr_s) if i % 5 != 0]
        va_sub = [s for i, s in enumerate(tr_s) if i % 5 == 0]
        if len(va_sub) < 10:
            tr_sub, va_sub = tr_s, tr_s

        def fit_c(seqs):
            uni = collections.Counter(); tot = 0
            bi = collections.defaultdict(collections.Counter); bit = collections.Counter()
            tri = collections.defaultdict(collections.Counter); trit = collections.Counter()
            s5 = collections.defaultdict(collections.Counter); s5t = collections.Counter()
            for seq in seqs:
                L = len(seq)
                for i, s in enumerate(seq):
                    uni[s] += 1; tot += 1
                    p1 = "<BOS>" if i == 0 else seq[i - 1]
                    bi[p1][s] += 1; bit[p1] += 1
                    k5 = "FIRST" if i == 0 else ("LAST" if i == L - 1 else ("SECOND" if i == 1 else ("PENULT" if i == L - 2 else "MID")))
                    s5[k5][s] += 1; s5t[k5] += 1
                    if i >= 2:
                        tri[(seq[i - 2], seq[i - 1])][s] += 1; trit[(seq[i - 2], seq[i - 1])] += 1
            return uni, tot, bi, bit, tri, trit, s5, s5t

        def sc(cnts, seqs, a_u, ws, wb, wm, wt):
            uni, tot, bi, bit, tri, trit, s5, s5t = cnts
            hu = hs = hb = hm = hb2 = ht2 = 0.0; n = n2 = 0
            for seq in seqs:
                L = len(seq)
                for i, s in enumerate(seq):
                    pu = (uni[s] + a_u) / (tot + a_u * V)
                    k5 = "FIRST" if i == 0 else ("LAST" if i == L - 1 else ("SECOND" if i == 1 else ("PENULT" if i == L - 2 else "MID")))
                    ps = ws * (s5[k5][s] / s5t[k5] if s5t[k5] else pu) + (1.0 - ws) * pu
                    p1 = "<BOS>" if i == 0 else seq[i - 1]
                    pb = wb * (bi[p1][s] / bit[p1] if bit[p1] else pu) + (1.0 - wb) * pu
                    pm = wm * pb + (1.0 - wm) * ps
                    hu += -math.log2(pu); hs += -math.log2(ps); hb += -math.log2(pb); hm += -math.log2(pm); n += 1
                    if i >= 2:
                        p2 = (seq[i - 2], seq[i - 1])
                        pt = wt * (tri[p2][s] / trit[p2] if trit[p2] else pb) + (1.0 - wt) * pb
                        hb2 += -math.log2(pb); ht2 += -math.log2(pt); n2 += 1
            return {
                "H_uni": hu / max(1, n), "gain_slot": (hu - hs) / max(1, n),
                "gain_bi": (hu - hb) / max(1, n), "mix_minus_slot": (hs - hm) / max(1, n),
                "tri_over_bi": (hb2 - ht2) / max(1, n2), "n2": n2,
            }

        ct = fit_c(tr_sub)
        ba = min([0.1, 0.25, 0.5, 1.0], key=lambda a: sc(ct, va_sub, a, 0.5, 0.5, 0.5, 0.0)["H_uni"])
        bws = min([0.0, 0.2, 0.4, 0.6, 0.8], key=lambda w: sc(ct, va_sub, ba, w, 0.5, 0.5, 0.0)["H_uni"] - sc(ct, va_sub, ba, w, 0.5, 0.5, 0.0)["gain_slot"])
        bwb = min([0.1, 0.25, 0.4, 0.55, 0.7, 0.85], key=lambda w: -sc(ct, va_sub, ba, bws, w, 0.5, 0.0)["gain_bi"])
        bwm = min([0.2, 0.4, 0.5, 0.6, 0.8], key=lambda w: -sc(ct, va_sub, ba, bws, bwb, w, 0.0)["mix_minus_slot"])
        bwt = min([0.0, 0.05, 0.1, 0.2, 0.3, 0.45, 0.6], key=lambda w: -sc(ct, va_sub, ba, bws, bwb, bwm, w)["tri_over_bi"]) if fixed_wt is None else fixed_wt
        r = sc(fit_c(tr_s), te_s, ba, bws, bwb, bwm, bwt)
        r["tuned_w_tri"] = bwt
        return r

    real_t = score_pair(tr_seqs, te_seqs, fixed_wt=None)
    real_f = score_pair(tr_seqs, te_seqs, fixed_wt=0.25)

    rng = random.Random(seed)
    def gen_m1(seqs):
        bi = collections.defaultdict(list); starts = []
        for s in seqs:
            starts.append(s[0])
            for i in range(len(s) - 1):
                bi[s[i]].append(s[i + 1])
        out = []
        for s in seqs:
            cur = rng.choice(starts); row = [cur]
            for _ in range(len(s) - 1):
                nxt = bi.get(cur)
                cur = rng.choice(nxt) if nxt else rng.choice(starts)
                row.append(cur)
            out.append(tuple(row))
        return out

    m1_f = [score_pair(gen_m1(tr_seqs), gen_m1(te_seqs), fixed_wt=0.25)["tri_over_bi"] for _ in range(n_m1)]
    mu, sd = float(np.mean(m1_f)), max(float(np.std(m1_f)), 1e-6)
    ex = real_f["tri_over_bi"] - mu
    return {
        "n_train": len(tr_seqs), "n_test": len(te_seqs), "n_pos2": real_t["n2"],
        "gain_slot": round(real_t["gain_slot"], 4),
        "mix_minus_slot": round(real_t["mix_minus_slot"], 4),
        "tuned_tri_over_bi": round(real_t["tri_over_bi"], 4),
        "tuned_w_tri": real_t["tuned_w_tri"],
        "fix025_tri_over_bi": round(real_f["tri_over_bi"], 4),
        "fix025_m1_null_mean": round(mu, 4),
        "fix025_excess": round(ex, 4),
        "fix025_z": round(ex / sd, 1),
        "fix025_p": round((1 + sum(x >= real_f["tri_over_bi"] for x in m1_f)) / (n_m1 + 1), 4),
    }


def fit_and_eval_em_order0_mixture(tr_seqs, te_seqs, K_list=(1, 3, 7, 15), n_surr=20, seed=42):
    """
    Fits an empirical K-component Latent-Class Order-0 5-Slot Mixture directly to
    REAL training sequences via EM, generates n_surr matched train/test surrogate
    corpora, and evaluates Mix-Slot & Tri>Bi(w=0.25) against REAL data.
    """
    vocab = sorted({x for s in tr_seqs + te_seqs for x in s})
    v2i = {v: i for i, v in enumerate(vocab)}
    V = len(vocab)
    s2i = {"FIRST": 0, "SECOND": 1, "MID": 2, "PENULT": 3, "LAST": 4}

    def get_slots(L):
        return [s2i["FIRST" if i == 0 else ("LAST" if i == L - 1 else ("SECOND" if i == 1 else ("PENULT" if i == L - 2 else "MID")))] for i in range(L)]

    def fast_ms_tb(tr_s, te_s):
        uni = collections.Counter(); tot = 0
        bi = collections.defaultdict(collections.Counter); bit = collections.Counter()
        s5 = collections.defaultdict(collections.Counter); s5t = collections.Counter()
        tri = collections.defaultdict(collections.Counter); trit = collections.Counter()
        for seq in tr_s:
            L = len(seq)
            for i, s in enumerate(seq):
                uni[s] += 1; tot += 1
                p1 = "<BOS>" if i == 0 else seq[i - 1]
                bi[p1][s] += 1; bit[p1] += 1
                k5 = "FIRST" if i == 0 else ("LAST" if i == L - 1 else ("SECOND" if i == 1 else ("PENULT" if i == L - 2 else "MID")))
                s5[k5][s] += 1; s5t[k5] += 1
                if i >= 2:
                    tri[(seq[i - 2], seq[i - 1])][s] += 1; trit[(seq[i - 2], seq[i - 1])] += 1
        hs = hm = hb2 = ht2 = 0.0; n = n2 = 0
        for seq in te_s:
            L = len(seq)
            for i, s in enumerate(seq):
                pu = (uni[s] + 0.25) / (tot + 0.25 * V)
                k5 = "FIRST" if i == 0 else ("LAST" if i == L - 1 else ("SECOND" if i == 1 else ("PENULT" if i == L - 2 else "MID")))
                ps = 0.6 * (s5[k5][s] / s5t[k5] if s5t[k5] else pu) + 0.4 * pu
                p1 = "<BOS>" if i == 0 else seq[i - 1]
                pb = 0.55 * (bi[p1][s] / bit[p1] if bit[p1] else pu) + 0.45 * pu
                pm = 0.6 * pb + 0.4 * ps
                hs += -math.log2(ps); hm += -math.log2(pm); n += 1
                if i >= 2:
                    p2 = (seq[i - 2], seq[i - 1])
                    pt = 0.25 * (tri[p2][s] / trit[p2] if trit[p2] else pb) + 0.75 * pb
                    hb2 += -math.log2(pb); ht2 += -math.log2(pt); n2 += 1
        return (hs - hm) / max(1, n), (hb2 - ht2) / max(1, n2)

    real_ms, real_tb = fast_ms_tb(tr_seqs, te_seqs)
    enc = [([v2i[x] for x in s], get_slots(len(s))) for s in tr_seqs]
    tr_lens = [len(s) for s in tr_seqs]
    te_lens = [len(s) for s in te_seqs]
    N = len(enc)

    results = {"real_mix_slot": round(real_ms, 4), "real_tri_bi_fix025": round(real_tb, 4), "by_K": {}}
    for K in K_list:
        rng = random.Random(seed + K * 17)
        resp = np.array([[rng.random() + 0.1 for _ in range(K)] for _ in range(N)], dtype=np.float64)
        resp /= resp.sum(axis=1, keepdims=True)
        for _ in range(20):
            pi = (resp.sum(axis=0) + 1.0) / (N + K)
            cnt = np.full((K, 5, V), 0.05, dtype=np.float64)
            for ni, (vs, ss) in enumerate(enc):
                rv = resp[ni]
                for v, sl in zip(vs, ss):
                    cnt[:, sl, v] += rv
            probs = cnt / cnt.sum(axis=2, keepdims=True)
            logp = np.log(probs); logpi = np.log(pi)
            for ni, (vs, ss) in enumerate(enc):
                lp = logpi.copy()
                for v, sl in zip(vs, ss):
                    lp += logp[:, sl, v]
                lp -= lp.max()
                ex = np.exp(lp)
                resp[ni] = ex / ex.sum()

        # Generate n_surr matched surrogates
        nrng = np.random.default_rng(seed + K * 101)
        ms_l, tb_l = [], []
        for _ in range(n_surr):
            def gen(lens):
                ks = nrng.choice(K, size=len(lens), p=pi)
                out = []
                for L, k in zip(lens, ks):
                    out.append(tuple(vocab[nrng.choice(V, p=probs[k, sl])] for sl in get_slots(L)))
                return out
            m, t = fast_ms_tb(gen(tr_lens), gen(te_lens))
            ms_l.append(m); tb_l.append(t)
        ms_mu, ms_sd = float(np.mean(ms_l)), max(float(np.std(ms_l)), 1e-6)
        tb_mu, tb_sd = float(np.mean(tb_l)), max(float(np.std(tb_l)), 1e-6)
        results["by_K"][f"K={K}"] = {
            "mix_slot_mean": round(ms_mu, 4), "mix_slot_sd": round(ms_sd, 4),
            "mix_slot_z_real_vs_em": round((real_ms - ms_mu) / ms_sd, 1),
            "tri_bi_mean": round(tb_mu, 4), "tri_bi_sd": round(tb_sd, 4),
            "tri_bi_z_real_vs_em": round((real_tb - tb_mu) / tb_sd, 1),
        }
    return results


def make_figure(res, outpath):
    plt.rcParams.update({"font.size": 8.5, "axes.edgecolor": "#444", "axes.linewidth": 0.8})
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8), dpi=180)
    fig.patch.set_facecolor("white")

    # Panel A: e8c8 Position-Blind vs Slot-Preserving Null Audit (Z-scores)
    ax = axes[0]
    items = res["exp3a_pigeonhole_audit"]
    short_lbl = {
        "Indus_ICIT_Tier2Hubs_All": "Indus ICIT\n7 Hubs (All)",
        "Indus_ICIT_Tier2Hubs_MohD": "Indus ICIT\n7 Hubs (MohD)",
        "Indus_M77_Tier2Hubs_All": "Indus M77\n7 Hubs (All)",
        "Indus_ICIT_RawTop7_All": "Indus ICIT\nRaw Top-7",
        "LinearB_Top7_Suffixes": "Linear B\nTop-7 Suffixes",
        "ProtoElamite_Num_Top7": "PE Numerals\nTop-7",
        "Rongorongo_Atom6_Top7": "Rongorongo\nTop-7",
        "Synth_7Guild_Order0_Hubs": "7-Guild Order-0\n(Non-Ling)",
    }
    chosen = [it for it in items if it["name"] in short_lbl]
    y = np.arange(len(chosen))
    zb = [it["blind_z"] for it in chosen]
    zs = [it["slot_z"] for it in chosen]
    ax.barh(y - 0.18, zb, 0.34, label="Position-Blind Null (e8c8)", color="#e74c3c", alpha=0.85)
    ax.barh(y + 0.18, zs, 0.34, label="Slot-Preserving (pos,L) Null", color="#2980b9", alpha=0.90)
    ax.axvline(0, color="#222", lw=0.9)
    for i in range(len(chosen)):
        ax.text(zb[i] + (-0.4 if zb[i] < 0 else 0.4), y[i] - 0.18, f"{zb[i]:+.1f}σ",
                va="center", ha="right" if zb[i] < 0 else "left", fontsize=6.7, color="#922b21", fontweight="bold")
        ax.text(zs[i] + (-0.4 if zs[i] < 0 else 0.4), y[i] + 0.18, f"{zs[i]:+.1f}σ",
                va="center", ha="right" if zs[i] < 0 else "left", fontsize=6.7, color="#1b4f72", fontweight="bold")
    ax.set_yticks(y)
    ax.set_yticklabels([short_lbl[it["name"]] for it in chosen], fontsize=7.4)
    ax.invert_yaxis()
    ax.set_xlim(-35, 16)
    ax.set_xlabel("Co-occurrence Z-score (< 0: Repulsion, > 0: Attraction)")
    ax.set_title("A. Audit of e8c8: Slot-Pigeonhole Inflation", fontsize=9.4, fontweight="bold")
    ax.legend(fontsize=7.0, loc="lower right", frameon=True)
    ax.grid(axis="x", alpha=0.25)

    # Panel B: Constructive Non-Linguistic 7-Guild Order-0 Counterexample vs Real Indus Stratification
    ax = axes[1]
    b_data = res["exp3b_order2_stress"]
    b_keys = [
        ("Synth_7Guild_Order0_Counterexample", "7-Guild Order-0\n(Zero Syntax!)", "#8e44ad"),
        ("Indus_ICIT_Full", "Indus ICIT\nFull (MohD)", "#c0392b"),
        ("Indus_M77_Full", "Indus M77\nFull (MohD)", "#e74c3c"),
        ("Indus_ICIT_740_Only", "Indus ICIT\n740-Final Only", "#d35400"),
        ("Indus_ICIT_740_StrippedStem", "Indus 740\nStem s[:-1]", "#e67e22"),
        ("Indus_ICIT_Non740_Only", "Indus ICIT\nNon-740 Only", "#2980b9"),
    ]
    xb = np.arange(len(b_keys))
    tuned_v = [b_data[k]["tuned_tri_over_bi"] for k, _, _ in b_keys]
    ex_v = [b_data[k]["fix025_excess"] for k, _, _ in b_keys]
    zs_v = [b_data[k]["fix025_z"] for k, _, _ in b_keys]
    cols = [c for _, _, c in b_keys]
    ax.bar(xb - 0.18, tuned_v, 0.34, color=cols, alpha=0.90, label="Tuned Tri > Bi (bits)")
    ax.bar(xb + 0.18, ex_v, 0.34, color=cols, alpha=0.45, hatch="//", edgecolor="#222", lw=0.6, label="Fixed w=0.25 Excess vs M1")
    ax.axhline(0, color="#333", lw=0.8)
    for i in range(len(b_keys)):
        ax.text(xb[i] + 0.18, max(ex_v[i], 0) + 0.008, f"{zs_v[i]:+.1f}σ", ha="center", va="bottom", fontsize=6.8, fontweight="bold")
    ax.set_xticks(xb)
    ax.set_xticklabels([lb for _, lb, _ in b_keys], fontsize=7.0)
    ax.set_ylim(-0.02, 0.31)
    ax.set_ylabel("Order-2 Gain / Excess (bits/sign)")
    ax.set_title("B. cd2f Counterexample & Indus Hub Stratification", fontsize=9.3, fontweight="bold")
    ax.legend(fontsize=7.0, loc="upper right", frameon=True)
    ax.grid(axis="y", alpha=0.25)

    # Panel C: Empirical EM K-Component Order-0 Latent Mixture Fitted to REAL Indus (K=1..15)
    ax = axes[2]
    ks = [1, 3, 7, 15]
    for label, key, col, mk in [
        ("Indus ICIT-641", "Indus_ICIT_641", "#c0392b", "o"),
        ("Indus M77 (Epig.)", "Indus_Mahadevan_M77", "#2980b9", "s"),
        ("Indus Canon-229", "Indus_Canon_229", "#27ae60", "D"),
    ]:
        em = res["exp3b_em_mixture_null"][key]
        em_tb = [em["by_K"][f"K={k}"]["tri_bi_mean"] for k in ks]
        em_sd = [em["by_K"][f"K={k}"]["tri_bi_sd"] for k in ks]
        ax.errorbar(ks, em_tb, yerr=em_sd, fmt=f"-{mk}", color=col, capsize=3, lw=1.4, label=f"{label} EM Order-0 Surr.")
        ax.axhline(em["real_tri_bi_fix025"], linestyle="--", color=col, lw=1.3, alpha=0.85)
        ax.text(15.2, em["real_tri_bi_fix025"], f"Real {em['real_tri_bi_fix025']:+.3f}", va="center", fontsize=6.8, color=col, fontweight="bold")
    ax.axhline(0, color="#666", lw=0.7, ls=":")
    ax.set_xticks(ks)
    ax.set_xlim(0.2, 18.2)
    ax.set_xlabel("Latent-Class Order-0 Mixture Components (K)")
    ax.set_ylabel("Fixed w=0.25 Tri > Bi (bits/sign)")
    ax.set_title("C. Real Indus vs Empirical EM Order-0 Mixture", fontsize=9.4, fontweight="bold")
    ax.legend(fontsize=6.9, loc="lower right", frameon=True)
    ax.grid(alpha=0.25)

    plt.tight_layout()
    plt.savefig(outpath, dpi=180, bbox_inches="tight")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--datadir", default=".local-data")
    ap.add_argument("--outdir", default=".local-data/out")
    ap.add_argument("--download", action="store_true")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    shas = ensure_data(args.datadir, args.download)
    w2m, canon = load_crosswalks(args.datadir)

    tr_ic, te_ic = load_indus(args.datadir, None)
    tr_m77, te_m77 = load_indus(args.datadir, w2m)
    tr_can, te_can = load_indus(args.datadir, canon)
    tr_lb, te_lb = load_linear_b_words(args.datadir)
    pe_nums = load_pe_numerals(args.datadir)
    rr_a6 = load_rr_atom6(args.datadir)
    syn_tr, syn_te, syn_hubs = make_synthetic_7guild_order0()

    # Exp 3A: Slot-Pigeonhole Confound Audit across 10 benchmark targets
    all_ic = tr_ic + te_ic
    all_m77 = tr_m77 + te_m77
    all_can = tr_can + te_can
    all_lb = tr_lb + te_lb

    m77_hubs = {w2m.get(h, h) for h in E8C8_TIER2_HUBS}
    can_hubs = {canon.get(h, h) for h in E8C8_TIER2_HUBS}
    raw_top7_ic = {k for k, _ in collections.Counter(s[-1] for s in tr_ic).most_common(7)}
    raw_top7_m77 = {k for k, _ in collections.Counter(s[-1] for s in tr_m77).most_common(7)}
    lb_top7 = {k for k, _ in collections.Counter(s[-1] for s in tr_lb).most_common(7)}
    pe_top7 = {k for k, _ in collections.Counter(s[-1] for s in pe_nums).most_common(7)}
    rr_top7 = {k for k, _ in collections.Counter(s[-1] for s in rr_a6).most_common(7)}

    audit_targets = [
        ("Indus_ICIT_Tier2Hubs_All", all_ic, E8C8_TIER2_HUBS),
        ("Indus_ICIT_Tier2Hubs_MohD", te_ic, E8C8_TIER2_HUBS),
        ("Indus_M77_Tier2Hubs_All", all_m77, m77_hubs),
        ("Indus_Canon_Tier2Hubs_All", all_can, can_hubs),
        ("Indus_ICIT_RawTop7_All", all_ic, raw_top7_ic),
        ("Indus_M77_RawTop7_All", all_m77, raw_top7_m77),
        ("LinearB_Top7_Suffixes", all_lb, lb_top7),
        ("ProtoElamite_Num_Top7", pe_nums, pe_top7),
        ("Rongorongo_Atom6_Top7", rr_a6, rr_top7),
        ("Synth_7Guild_Order0_Hubs", syn_tr + syn_te, syn_hubs),
    ]
    exp3a = []
    print("=== EXP 3A: e8c8 POSITION-BLIND vs SLOT-PRESERVING NULL AUDIT ===")
    for nm, sqs, sset in audit_targets:
        r = audit_exclusivity(nm, sqs, sset, n_perm=500, seed=777)
        exp3a.append(r)
        print(f"  {nm:28s} | %fin={r['pct_occ_at_final']:4.1f}% | obs={r['obs_cooc']:3d} | blind={r['blind_null_mean']:5.1f} ({r['blind_z']:+6.2f}s) -> slot={r['slot_null_mean']:5.1f} ({r['slot_z']:+6.2f}s, p={r['slot_p_repulsion']:.4f})")

    # Exp 3B (i & iii): Counterexample + Indus Within-Hub Stratification
    print("\n=== EXP 3B: cd2f COUNTEREXAMPLE & INDUS STRATIFICATION ===")
    tr_740 = [s for s in tr_ic if s[-1] == "740"]
    te_740 = [s for s in te_ic if s[-1] == "740"]
    tr_740_st = [s[:-1] for s in tr_740 if len(s) >= 4]
    te_740_st = [s[:-1] for s in te_740 if len(s) >= 4]
    tr_non740 = [s for s in tr_ic if s[-1] != "740"]
    te_non740 = [s for s in te_ic if s[-1] != "740"]

    stress_sets = {
        "Synth_7Guild_Order0_Counterexample": (syn_tr, syn_te),
        "Indus_ICIT_Full": (tr_ic, te_ic),
        "Indus_M77_Full": (tr_m77, te_m77),
        "Indus_Canon_Full": (tr_can, te_can),
        "Indus_ICIT_740_Only": (tr_740, te_740),
        "Indus_ICIT_740_StrippedStem": (tr_740_st, te_740_st),
        "Indus_ICIT_Non740_Only": (tr_non740, te_non740),
    }
    exp3b_stress = {}
    for nm, (trs, tes) in stress_sets.items():
        r = eval_order2_cd2f_exact(trs, tes, n_m1=50, seed=42)
        exp3b_stress[nm] = r
        print(f"  {nm:34s} | N={r['n_train']:4d}/{r['n_test']:4d} | Mix-S={r['mix_minus_slot']:+.3f} | TunedTri={r['tuned_tri_over_bi']:+.4f} | FixEx={r['fix025_excess']:+.4f} ({r['fix025_z']:+5.1f}s, p={r['fix025_p']:.3f})")

    # Exp 3B (ii): Empirical EM Order-0 Mixture Null fitted to REAL Indus (ICIT, M77, Canon)
    print("\n=== EXP 3B: EMPIRICAL EM K-COMPONENT ORDER-0 MIXTURE NULL ON REAL INDUS ===")
    exp3b_em = {}
    for nm, (trs, tes) in [
        ("Indus_ICIT_641", (tr_ic, te_ic)),
        ("Indus_Mahadevan_M77", (tr_m77, te_m77)),
        ("Indus_Canon_229", (tr_can, te_can)),
    ]:
        r = fit_and_eval_em_order0_mixture(trs, tes, K_list=(1, 3, 7, 15), n_surr=20, seed=42)
        exp3b_em[nm] = r
        print(f"  {nm:20s}: Real Tri>Bi={r['real_tri_bi_fix025']:+.4f}, Mix-S={r['real_mix_slot']:+.4f} | K=15 EM Tri>Bi={r['by_K']['K=15']['tri_bi_mean']:+.4f}±{r['by_K']['K=15']['tri_bi_sd']:.4f} (Z={r['by_K']['K=15']['tri_bi_z_real_vs_em']:+.1f}s)")

    bundle = {
        "sources": shas,
        "exp3a_pigeonhole_audit": exp3a,
        "exp3b_order2_stress": exp3b_stress,
        "exp3b_em_mixture_null": exp3b_em,
    }
    json.dump(bundle, open(os.path.join(args.outdir, "route_a_adversarial_stress_results.json"), "w", encoding="utf-8"), indent=2, ensure_ascii=False)

    with open(os.path.join(args.outdir, "route_a_pigeonhole_audit.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["name", "n_seqs", "pct_final", "obs_cooc", "blind_null", "blind_z", "slot_null", "slot_z", "slot_p", "null_drop_pct"])
        for r in exp3a:
            w.writerow([r["name"], r["n_seqs"], r["pct_occ_at_final"], r["obs_cooc"], r["blind_null_mean"], r["blind_z"], r["slot_null_mean"], r["slot_z"], r["slot_p_repulsion"], r["null_expectation_drop_pct"]])

    make_figure(bundle, os.path.join(args.outdir, "fig3_route_a_adversarial_stress_test.png"))


if __name__ == "__main__":
    main()
