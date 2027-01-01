#!/usr/bin/env python3
"""
Pillar 2: Cypro-Minoan Zero-Phonetic Stem-Stripping, Inflectional Productivity,
and Cross-Subcorpus Stem Continuity Referee (CM1_ball vs CM1_nonball vs CM2 vs CM3)
against Six Aegean/Indus Anchors.

Zero phonetic assumptions & zero circularity:
- Uses ONLY raw paleographic Cypro-Minoan sign numbers (CM001..CM114) from
  plasma-ai/kaphtor (Apache-2.0 / CC BY 4.0) cm_lexicon.json, cm_catalogue.json,
  and raw corpus word orders from cm_translations.json (all speculative readings,
  glosses, etymologies, and translations are strictly ignored).
- Positive/negative cross-script anchors:
  * Linear B (mwenge/linearb.xyz, BSD-3-Clause): Knossos/Pylos Proper & Common Greek
    (including exact sample-size & word-length matched downsampling to CM1/CM2 scale
    for statistical power calibration).
  * Linear A (mwenge/lineara.xyz, Public Domain).
  * Cypriot Greek & pure monolingual Eteocypriot (ryanpavlicek/pyaegean, Apache-2.0).
  * Indus Valley Script ICIT-641 Square Seals (field-cady/indus_valley_script_corpus, MIT).

Usage:
    python cypro_minoan_stem_paradigm_audit.py [--download] [--data-dir .local-data] [--out-dir .local-data/work]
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
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


URLS = {
    "cm_catalogue.json": "https://raw.githubusercontent.com/plasma-ai/kaphtor/main/data/ane/cypro-minoan/catalogue.json",
    "cm_lexicon.json": "https://raw.githubusercontent.com/plasma-ai/kaphtor/main/data/ane/cypro-minoan/lexicon.json",
    "cm_translations.json": "https://raw.githubusercontent.com/plasma-ai/kaphtor/main/data/ane/cypro-minoan/translations.json",
    "LinearAInscriptions.js": "https://raw.githubusercontent.com/mwenge/lineara.xyz/master/LinearAInscriptions.js",
    "LinearBInscriptions.js": "https://raw.githubusercontent.com/mwenge/linearb.xyz/master/LinearBInscriptions.js",
    "linearb_lexicon.js": "https://raw.githubusercontent.com/mwenge/linearb.xyz/master/lexicon.js",
    "ig_inscriptions.json": "https://raw.githubusercontent.com/ryanpavlicek/pyaegean/main/src/aegean/data/bundled/cypriot/ig_inscriptions.json",
    "inscriptions.csv": "https://raw.githubusercontent.com/field-cady/indus_valley_script_corpus/main/inscriptions.csv",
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
                raise FileNotFoundError(f"Missing {p}; pass --download to fetch public sources.")
            req = urllib.request.Request(url, headers={"User-Agent": "OpenSciLang-Research/1.0"})
            with urllib.request.urlopen(req, timeout=30) as r:
                data = r.read()
            with open(p, "wb") as f:
                f.write(data)
        hashes[fn] = {"bytes": os.path.getsize(p), "sha256": sha256_file(p)}
    return hashes


# ---------------- Corpus Parsers (Strict Raw Tokens) ---------------- #

def load_cypro_minoan(data_dir):
    cat = json.load(open(os.path.join(data_dir, "cm_catalogue.json"), encoding="utf-8"))
    lex = json.load(open(os.path.join(data_dir, "cm_lexicon.json"), encoding="utf-8"))
    tr = json.load(open(os.path.join(data_dir, "cm_translations.json"), encoding="utf-8"))["translations"]

    groups = defaultdict(set)
    word_attest = defaultdict(list)
    for e in lex["entries"]:
        for att in e.get("attestations", []):
            sig = att.get("siglum", "")
            cm = att.get("cypro_minoan") or ""
            toks = [t.strip() for t in cm.split("-") if t.strip()]
            if not toks or any(not t.isdigit() for t in toks):
                continue
            tup = tuple(toks)
            meta = cat.get(sig, {})
            sc = meta.get("subcorpus") or meta.get("traditional_subcorpus") or "UNK"
            tc = meta.get("type_code") or "UNK"
            site = meta.get("site_code") or "UNK"
            groups[sc].add(tup)
            if sc == "CM 1":
                groups["CM1_ball" if tc == "Abou" else "CM1_nonball"].add(tup)
            word_attest[tup].append({"siglum": sig, "subcorpus": sc, "type_code": tc, "site": site})

    # Raw corpus sequences (strictly text=='corpus' or None, ignoring all emendations & phonetic values)
    inscr_seqs = defaultdict(list)
    for sig, obj in tr.items():
        meta = cat.get(sig, {})
        sc = meta.get("subcorpus") or meta.get("traditional_subcorpus") or "UNK"
        tc = meta.get("type_code") or "UNK"
        seq = []
        for w in obj.get("words", []):
            if w.get("text") not in ("corpus", None):
                continue
            cm = w.get("cypro_minoan") or ""
            toks = [t.strip() for t in cm.split("-") if t.strip()]
            if toks and all(t.isdigit() for t in toks):
                seq.append(tuple(toks))
        if len(seq) >= 2:
            inscr_seqs[sc].append({"siglum": sig, "type_code": tc, "seq": seq})

    return groups, word_attest, inscr_seqs


def parse_js_object(path):
    txt = open(path, encoding="utf-8", errors="replace").read()
    m = re.search(r"=\s*(\{.*)", txt, flags=re.S)
    if not m:
        raise ValueError(f"Could not find JS object in {path}")
    body = m.group(1).strip().rstrip(";").strip()
    return json.loads(body)


def load_linear_a(data_dir):
    txt = open(os.path.join(data_dir, "LinearAInscriptions.js"), encoding="utf-8", errors="replace").read()
    # Extract transliteratedWords arrays cleanly
    words = set()
    for m in re.finditer(r'"transliteratedWords"\s*:\s*\[(.*?)\]', txt, flags=re.S):
        for wm in re.finditer(r'"([^"]+)"', m.group(1)):
            w = wm.group(1).strip()
            if not w or any(c in w for c in ["?", "[", "]", "*", "𐄇", "0", "1", "2", "3", "4", "5", "6", "7", "8", "9"]):
                continue
            toks = [t.lower() for t in w.split("-") if t and re.fullmatch(r"[a-z]{1,4}", t.lower())]
            if len(toks) >= 2 and len(toks) == len(w.split("-")):
                words.add(tuple(toks))
    return words


def load_linear_b_stratified(data_dir):
    # Parse linearb_lexicon.js: uses "transcription" and "translation"
    lex_txt = open(os.path.join(data_dir, "linearb_lexicon.js"), encoding="utf-8", errors="replace").read()
    proper_set, common_set = set(), set()
    for m in re.finditer(r'\{[^{}]*"transcription"\s*:\s*"([^"]+)"[^{}]*\}', lex_txt):
        block = m.group(0)
        w = m.group(1).strip().lower()
        mt = re.search(r'"translation"\s*:\s*"([^"]*)"', block)
        trans = (mt.group(1) if mt else "").strip().lower()
        if not trans:
            continue
        is_prop = any(k in trans for k in [
            "personal name", "man’s name", "man's name", "woman’s name", "woman's name",
            "place name", "place-name", "toponym", "ethnonym", "ethnic", "theonym",
            "deity", "goddess", "god’s name", "god's name", "month name", "month-name",
            "festival", "ox name", "ox’s name", "ox's name", "name of a", "proper name"
        ])
        if is_prop:
            proper_set.add(w)
        else:
            common_set.add(w)

    # Parse LinearBInscriptions.js: site + parsedInscription
    lb_txt = open(os.path.join(data_dir, "LinearBInscriptions.js"), encoding="utf-8", errors="replace").read()
    by_site = {"Knossos": set(), "Pylos": set()}
    for m in re.finditer(r'"parsedInscription"\s*:\s*"((?:[^"\\]|\\.)*)".*?"site"\s*:\s*"([^"]+)"', lb_txt, flags=re.S):
        ins = m.group(1)
        site = m.group(2)
        if site not in by_site:
            continue
        # Extract clean hyphenated syllabic words not touching brackets or ?
        for raw_w in re.split(r'[\s,\\/|\n]+', ins):
            w = raw_w.strip().lower()
            if not w or "-" not in w or any(c in w for c in ["[", "]", "?", "*", "(", ")", "·", "𐀀"]):
                continue
            toks = w.split("-")
            if len(toks) >= 2 and all(re.fullmatch(r"[a-z]{1,4}\d?", t) for t in toks):
                by_site[site].add((w, tuple(toks)))

    res = {
        "LB_Kn_Proper": set(t for w, t in by_site["Knossos"] if w in proper_set),
        "LB_Py_Proper": set(t for w, t in by_site["Pylos"] if w in proper_set),
        "LB_Kn_Common": set(t for w, t in by_site["Knossos"] if w in common_set),
        "LB_Py_Common": set(t for w, t in by_site["Pylos"] if w in common_set),
        "LB_All": set(t for s in by_site.values() for _, t in s),
    }
    return res


def load_cypriot(data_dir):
    ig = json.load(open(os.path.join(data_dir, "ig_inscriptions.json"), encoding="utf-8"))
    items = ig if isinstance(ig, list) else ig.get("inscriptions", list(ig.values()))
    cg, ec = set(), set()
    for it in items:
        if not isinstance(it, dict):
            continue
        name = (it.get("name") or "").lower()
        has_ec = "eteokypr" in name or "eteocyp" in name
        has_gr = "griech" in name or "greek" in name
        # Exclude bilinguals
        if has_ec and has_gr:
            continue
        if has_ec:
            target = ec
        else:
            target = cg
        lines = it.get("lines") or []
        for ln in lines:
            chunks = ln if isinstance(ln, list) else [str(ln)]
            for chunk in chunks:
                clean = chunk.replace("\u0323", "").replace("·", " ").replace("∙", " ")
                for raw_w in re.split(r"[\s/|:,.;\n]+", clean):
                    w = raw_w.strip().lower()
                    if not w or "-" not in w or any(c in w for c in ["[", "]", "?", ".", "…", "(", ")"]):
                        continue
                    toks = w.split("-")
                    if len(toks) >= 2 and all(re.fullmatch(r"[a-z]{1,4}", t) for t in toks):
                        target.add(tuple(toks))
    return cg, ec


def load_indus_seals(data_dir):
    rows = list(csv.DictReader(open(os.path.join(data_dir, "inscriptions.csv"), encoding="utf-8")))
    seals = set()
    for r in rows:
        if r.get("type") == "SEAL:S" and r.get("complete") == "Y":
            toks = re.findall(r"\d{3}", r.get("text") or "")[::-1]
            if len(toks) >= 2:
                seals.add(tuple(toks))
    return seals


# ---------------- Core Zero-Phonetic Stem-Paradigm Metrics ---------------- #

def productive_stem_stats(words, min_stem_len=2):
    """
    A stem S (len >= min_stem_len) is productive if it appears with >= 2 distinct endings
    among {<ZERO> (exact word == S), or any 1-sign suffix x where S + (x,) is in words}.
    """
    stem_ends = defaultdict(set)
    for w in words:
        if len(w) >= min_stem_len:
            stem_ends[w].add("<ZERO>")
        if len(w) >= min_stem_len + 1:
            stem_ends[w[:-1]].add(w[-1])
    total_stems = len(stem_ends)
    prod = {st: sorted(ends) for st, ends in stem_ends.items() if len(ends) >= 2}
    n_prod = len(prod)
    rate = n_prod / total_stems if total_stems else 0.0
    # Count suffix alternation pairs
    pairs = Counter()
    for ends in prod.values():
        for i in range(len(ends)):
            for j in range(i + 1, len(ends)):
                pairs[(ends[i], ends[j])] += 1
    return {
        "n_words": len(words),
        "n_stems": total_stems,
        "n_prod": n_prod,
        "prod_rate": rate,
        "prod_dict": prod,
        "top_pairs": [(f"{a}<->{b}", c) for (a, b), c in pairs.most_common(10)],
    }


def position_preserving_null_prod(words, min_stem_len=2, n_perm=1000, seed=42):
    """
    Null model preserving exact word length distribution AND exact sign marginals
    at every slot (first, internal slots, and last slot!).
    Specifically, we group words by length L and shuffle columns independently within
    each length (or globally by (pos==0, pos==L-1, mid) slot).
    Here we do an even stricter length-stratified column shuffle: within each word length L,
    every column c in 0..L-1 is independently permuted! This preserves:
      - Exact length histogram
      - Exact sign frequency at EVERY position c for EVERY length L
      - Exact H(FIRST), H(MID), H(LAST)
    while breaking genuine stem-suffix coherence!
    """
    rng = random.Random(seed)
    by_len = defaultdict(list)
    for w in words:
        by_len[len(w)].append(w)

    obs = productive_stem_stats(words, min_stem_len=min_stem_len)
    null_counts = []
    null_rates = []
    for _ in range(n_perm):
        synth = set()
        for L, wlist in by_len.items():
            cols = [[w[c] for w in wlist] for c in range(L)]
            for c in range(L):
                rng.shuffle(cols[c])
            for i in range(len(wlist)):
                synth.add(tuple(cols[c][i] for c in range(L)))
        st = productive_stem_stats(synth, min_stem_len=min_stem_len)
        null_counts.append(st["n_prod"])
        null_rates.append(st["prod_rate"])

    mu_c = float(np.mean(null_counts))
    sd_c = float(np.std(null_counts, ddof=1)) if len(null_counts) > 1 else 1e-9
    z_c = (obs["n_prod"] - mu_c) / max(sd_c, 1e-9)
    p_c = (1 + sum(x >= obs["n_prod"] for x in null_counts)) / (n_perm + 1)

    mu_r = float(np.mean(null_rates))
    sd_r = float(np.std(null_rates, ddof=1)) if len(null_rates) > 1 else 1e-9
    z_r = (obs["prod_rate"] - mu_r) / max(sd_r, 1e-9)
    p_r = (1 + sum(x >= obs["prod_rate"] for x in null_rates)) / (n_perm + 1)

    return {
        "n_words": obs["n_words"],
        "n_stems": obs["n_stems"],
        "obs_prod": obs["n_prod"],
        "obs_rate": round(obs["prod_rate"], 5),
        "null_prod_mean": round(mu_c, 3),
        "null_prod_sd": round(sd_c, 3),
        "z_prod": round(z_c, 2),
        "p_prod": round(p_c, 4),
        "null_rate_mean": round(mu_r, 5),
        "z_rate": round(z_r, 2),
        "p_rate": round(p_r, 4),
        "ratio": round(obs["prod_rate"] / max(mu_r, 1e-9), 2),
        "top_pairs": obs["top_pairs"],
        "prod_examples": {
            "-".join(k): v for k, v in sorted(obs["prod_dict"].items(), key=lambda kv: (-len(kv[1]), -len(kv[0])))[:12]
        },
    }


def matched_length_prod_rate(words, target_len_hist, min_stem_len=2, n_rep=50, seed=101):
    """Subsample words to match target_len_hist exactly (with replacement only if bin lacks items, else without)."""
    rng = random.Random(seed)
    by_len = defaultdict(list)
    for w in words:
        by_len[len(w)].append(w)
    rates, counts = [], []
    for _ in range(n_rep):
        sub = set()
        for L, k in target_len_hist.items():
            pool = by_len.get(L, [])
            if len(pool) >= k:
                sub.update(rng.sample(pool, k))
            elif pool:
                sub.update(pool)
        st = productive_stem_stats(sub, min_stem_len=min_stem_len)
        rates.append(st["prod_rate"])
        counts.append(st["n_prod"])
    return {
        "n_matched": sum(min(len(by_len.get(L, [])), k) for L, k in target_len_hist.items()),
        "prod_mean": round(float(np.mean(counts)), 2),
        "prod_sd": round(float(np.std(counts, ddof=1)), 2),
        "rate_mean": round(float(np.mean(rates)), 5),
        "rate_sd": round(float(np.std(rates, ddof=1)), 5),
    }


# ---------------- Cross-Subcorpus Stem Continuity & Bijection Referee ---------------- #

def stem_map(words, min_stem=2, strip_set=None):
    """Map stem -> set of endings ('<ZERO>' or suffix sign)."""
    m = defaultdict(set)
    for w in words:
        if len(w) >= min_stem:
            m[w].add("<ZERO>")
        if len(w) >= min_stem + 1:
            if strip_set is None or w[-1] in strip_set:
                m[w[:-1]].add(w[-1])
    return m


def cross_stem_overlap_test(w1, w2, n_perm=1000, seed=77, strip_set=None):
    """
    Tests cross-subcorpus continuity on:
      - exact_words (len>=2, len>=3)
      - shared_stems (len>=2, len>=3) EXCLUDING identical single-ending exact matches,
        plus ALL shared stems (including exact matches).
    Null model: 1,000 random bijections permuting the union sign alphabet of w2
    (destroying shared lexical/stem identity while strictly preserving w2's internal
    word lengths, sign frequency distribution, and internal n-gram structure!).
    """
    rng = random.Random(seed)
    w1_f = [w for w in w1 if len(w) >= 2]
    w2_f = [w for w in w2 if len(w) >= 2]
    s1_set = set(w1_f)
    s2_set = set(w2_f)

    def calc(a_set, b_set):
        exact2 = len([w for w in (a_set & b_set) if len(w) >= 2])
        exact3 = len([w for w in (a_set & b_set) if len(w) >= 3])
        m1 = stem_map(a_set, min_stem=2, strip_set=strip_set)
        m2 = stem_map(b_set, min_stem=2, strip_set=strip_set)
        sh_all2 = [st for st in (set(m1) & set(m2)) if len(st) >= 2]
        sh_all3 = [st for st in sh_all2 if len(st) >= 3]
        sh_diff2 = [st for st in sh_all2 if not (m1[st] == m2[st] and len(m1[st]) == 1)]
        sh_diff3 = [st for st in sh_diff2 if len(st) >= 3]
        return exact2, exact3, len(sh_all2), len(sh_all3), len(sh_diff2), len(sh_diff3), m1, m2, sh_diff3

    e2, e3, a2, a3, d2, d3, m1, m2, sh_diff3_list = calc(s1_set, s2_set)

    # Bijection null over union vocabulary of w1 and w2
    vocab = sorted(set(s for w in (w1_f + w2_f) for s in w))
    n_e2, n_e3, n_a2, n_a3, n_d2, n_d3 = [], [], [], [], [], []
    for _ in range(n_perm):
        perm = list(vocab)
        rng.shuffle(perm)
        bmap = dict(zip(vocab, perm))
        b_perm = set(tuple(bmap[s] for s in w) for w in w2_f)
        pe2, pe3, pa2, pa3, pd2, pd3, _, _, _ = calc(s1_set, b_perm)
        n_e2.append(pe2); n_e3.append(pe3)
        n_a2.append(pa2); n_a3.append(pa3)
        n_d2.append(pd2); n_d3.append(pd3)

    def summ(obs, arr):
        mu = float(np.mean(arr))
        sd = float(np.std(arr, ddof=1))
        z = (obs - mu) / max(sd, 1e-9)
        p = (1 + sum(x >= obs for x in arr)) / (n_perm + 1)
        return {"obs": obs, "null_mean": round(mu, 3), "null_sd": round(sd, 3), "z": round(z, 2), "p": round(p, 4)}

    examples = []
    for st in sorted(sh_diff3_list, key=lambda x: -len(x))[:8]:
        examples.append({"stem": "-".join(st), "ends_1": sorted(m1[st]), "ends_2": sorted(m2[st])})

    return {
        "n1": len(w1_f),
        "n2": len(w2_f),
        "exact_ge2": summ(e2, n_e2),
        "exact_ge3": summ(e3, n_e3),
        "shared_stem_all_ge2": summ(a2, n_a2),
        "shared_stem_all_ge3": summ(a3, n_a3),
        "shared_stem_diff_ge2": summ(d2, n_d2),
        "shared_stem_diff_ge3": summ(d3, n_d3),
        "diff_ge3_examples": examples,
    }


def root_bigram_transfer(src_words, tgt_words, n_perm=500, seed=123, wb=0.25):
    """
    Zero-overlap, bilaterally active vocabulary V_act stem-internal (ROOT: i < L-1)
    bigram transfer H_bi(src -> tgt) vs 500x random bijection over V_act.
    """
    rng = random.Random(seed)
    # Strip last sign to isolate pure stem (ROOT), keeping stems of length >= 2
    src_roots = [w[:-1] for w in src_words if len(w) >= 3]
    tgt_roots = [w[:-1] for w in tgt_words if len(w) >= 3]
    # Remove exact root overlaps
    src_set = set(src_roots)
    tgt_roots = [r for r in set(tgt_roots) if r not in src_set]
    src_roots = list(src_set)

    v_src = set(s for w in src_roots for s in w)
    v_tgt = set(s for w in tgt_roots for s in w)
    v_act = sorted(v_src & v_tgt)
    if len(v_act) < 10 or len(src_roots) < 15 or len(tgt_roots) < 15:
        return {"n_v_act": len(v_act), "n_src": len(src_roots), "n_tgt": len(tgt_roots), "insufficient": True}

    v_set = set(v_act)
    # Filter bigrams strictly inside V_act
    src_bi = Counter()
    src_uni = Counter()
    for w in src_roots:
        for s in w:
            if s in v_set:
                src_uni[s] += 1
        for a, b in zip(w, w[1:]):
            if a in v_set and b in v_set:
                src_bi[(a, b)] += 1

    tgt_pairs = []
    for w in tgt_roots:
        for a, b in zip(w, w[1:]):
            if a in v_set and b in v_set:
                tgt_pairs.append((a, b))
    if len(tgt_pairs) < 15:
        return {"n_v_act": len(v_act), "n_tgt_pairs": len(tgt_pairs), "insufficient": True}

    V = len(v_act)
    tot_uni = sum(src_uni.values())
    row_tot = Counter()
    for (a, b), c in src_bi.items():
        row_tot[a] += c

    def eval_ce(pairs):
        ce_uni, ce_bi = 0.0, 0.0
        for a, b in pairs:
            p_u = (src_uni[b] + 0.5) / (tot_uni + 0.5 * V)
            p_b = (src_bi[(a, b)] + 0.1) / (row_tot[a] + 0.1 * V)
            p_m = (1.0 - wb) * p_u + wb * p_b
            ce_uni += -math.log2(p_u)
            ce_bi += -math.log2(p_m)
        n = len(pairs)
        return ce_uni / n, ce_bi / n, (ce_uni - ce_bi) / n

    h_u, h_b, gain = eval_ce(tgt_pairs)
    null_u, null_b, null_g = [], [], []
    for _ in range(n_perm):
        perm = list(v_act)
        rng.shuffle(perm)
        bm = dict(zip(v_act, perm))
        pp = [(bm[a], bm[b]) for a, b in tgt_pairs]
        nu, nb, ng = eval_ce(pp)
        null_u.append(nu); null_b.append(nb); null_g.append(ng)

    def z_low(obs, arr):
        mu, sd = float(np.mean(arr)), float(np.std(arr, ddof=1))
        z = (mu - obs) / max(sd, 1e-9)
        p = (1 + sum(x <= obs for x in arr)) / (n_perm + 1)
        return round(obs, 4), round(mu, 4), round(z, 2), round(p, 4)

    def z_high(obs, arr):
        mu, sd = float(np.mean(arr)), float(np.std(arr, ddof=1))
        z = (obs - mu) / max(sd, 1e-9)
        p = (1 + sum(x >= obs for x in arr)) / (n_perm + 1)
        return round(obs, 4), round(mu, 4), round(z, 2), round(p, 4)

    hu_s = z_low(h_u, null_u)
    hb_s = z_low(h_b, null_b)
    gn_s = z_high(gain, null_g)
    return {
        "n_v_act": V,
        "n_src": len(src_roots),
        "n_tgt": len(tgt_roots),
        "n_tgt_pairs": len(tgt_pairs),
        "H_uni": {"obs": hu_s[0], "null": hu_s[1], "z": hu_s[2], "p": hu_s[3]},
        "H_bi": {"obs": hb_s[0], "null": hb_s[1], "z": hb_s[2], "p": hb_s[3]},
        "gain_bi": {"obs": gn_s[0], "null": gn_s[1], "z": gn_s[2], "p": gn_s[3]},
    }


def adjacency_suffix_agreement(inscr_seqs, n_perm=1000, seed=55):
    """Test if adjacent words in full CM corpus inscriptions share identical final signs more than random word order."""
    rng = random.Random(seed)
    out = {}
    for sc, lst in sorted(inscr_seqs.items()):
        long_inscr = [x for x in lst if len(x["seq"]) >= 4]
        if not long_inscr:
            continue
        obs_same = 0
        tot_adj = 0
        for x in long_inscr:
            s = x["seq"]
            for a, b in zip(s, s[1:]):
                if len(a) >= 2 and len(b) >= 2:
                    tot_adj += 1
                    if a[-1] == b[-1]:
                        obs_same += 1
        if tot_adj < 5:
            continue
        null_same = []
        for _ in range(n_perm):
            cnt = 0
            for x in long_inscr:
                s = list(x["seq"])
                rng.shuffle(s)
                for a, b in zip(s, s[1:]):
                    if len(a) >= 2 and len(b) >= 2 and a[-1] == b[-1]:
                        cnt += 1
            null_same.append(cnt)
        mu = float(np.mean(null_same))
        sd = float(np.std(null_same, ddof=1))
        z = (obs_same - mu) / max(sd, 1e-9)
        p = (1 + sum(x >= obs_same for x in null_same)) / (n_perm + 1)
        out[sc] = {
            "n_inscriptions": len(long_inscr),
            "inscriptions": [(x["siglum"], len(x["seq"])) for x in long_inscr],
            "tot_adj": tot_adj,
            "obs_same_final": obs_same,
            "obs_rate": round(obs_same / tot_adj, 4),
            "null_mean": round(mu, 3),
            "z": round(z, 2),
            "p": round(p, 4),
        }
    return out


# ---------------- Plotting ---------------- #

def make_figure(res, out_png):
    fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.2), dpi=180)

    # Panel A: Productive stem rate (Obs vs 1,000x slot-preserving null) across CM & Aegean/Indus anchors
    ax = axes[0]
    order = [
        ("CM 2", "CM 2\n(Enkomi tab)"),
        ("CM 1", "CM 1\n(All island)"),
        ("CM1_ball", "CM1\nBalls"),
        ("CM1_nonball", "CM1\nNon-ball"),
        ("CM 3", "CM 3\n(Ugarit)"),
        ("LB_Kn_Proper", "Linear B\nKn Proper"),
        ("LB_Py_Common", "Linear B\nPy Common"),
        ("Linear_A", "Linear A\n(All)"),
        ("Cypriot_Greek", "Cypriot\nGreek"),
        ("Eteocypriot", "Eteocypriot\n(Pure)"),
        ("Indus_SEAL_S", "Indus\nSEAL:S"),
    ]
    labels, obs_r, null_r, zs = [], [], [], []
    for k, lbl in order:
        if k in res["exp2a_productivity_ge2"]:
            d = res["exp2a_productivity_ge2"][k]
            labels.append(lbl)
            obs_r.append(100.0 * d["obs_rate"])
            null_r.append(100.0 * d["null_rate_mean"])
            zs.append(d["z_prod"])

    y = np.arange(len(labels))
    h = 0.36
    colors = ["#c0392b" if "CM 2" in l else ("#e67e22" if "CM" in l else ("#2980b9" if "Linear B" in l or "Cypriot\nGreek" in l else "#7f8c8d")) for l in labels]
    ax.barh(y - h / 2, obs_r, height=h, color=colors, alpha=0.92, label="Observed ProdSt (%)")
    ax.barh(y + h / 2, null_r, height=h, color="#bdc3c7", alpha=0.85, label="1,000x Slot-Null Mean (%)")
    for i, (ov, zv) in enumerate(zip(obs_r, zs)):
        sig = "***" if zv >= 3.3 else ("**" if zv >= 2.5 else ("*" if zv >= 1.96 else ""))
        ax.text(ov + 0.35, i - h / 2, f"{ov:.1f}% ({zv:+.1f}σ{sig})", va="center", fontsize=7.5, fontweight="bold" if zv >= 2.5 else "normal")
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel("Productive Stem Rate (% stems with >=2 endings, L>=2)", fontsize=8.5)
    ax.set_title("A. Zero-Phonetic Stem Productivity vs 1,000x Slot-Null", fontsize=10, fontweight="bold")
    ax.set_xlim(0, max(obs_r) * 1.48)
    ax.legend(loc="lower right", fontsize=7.5)
    ax.grid(axis="x", alpha=0.25)

    # Panel B: Cross-subcorpus stripped-stem overlap Z-scores (CM pairs vs downsampled Linear B power anchor)
    ax = axes[1]
    pair_order = [
        ("CM1_ball <-> CM1_nonball", "CM1 Ball <->\nCM1 Non-ball\n(-023 switch)"),
        ("CM 1 <-> CM 2", "CM 1 <-> CM 2\n(Island vs\nEnkomi tab)"),
        ("CM1_nonball <-> CM 2", "CM1 Non-ball\n<-> CM 2"),
        ("CM 1 <-> CM 3", "CM 1 <-> CM 3\n(Island vs\nUgarit)"),
        ("CM 2 <-> CM 3", "CM 2 <-> CM 3\n(Enkomi vs\nUgarit)"),
        ("LB_Kn_Proper <-> LB_Py_Proper (CM-matched)", "Power Anchor:\nLB Kn<->Py Prop\n(N=128 vs 177)"),
        ("LB_Kn_Proper <-> LB_Py_Common (CM-matched)", "Power Anchor:\nLB Prop<->Comm\n(N=128 vs 177)"),
    ]
    plbls, z_sh3, obs_sh3, null_sh3 = [], [], [], []
    for k, lbl in pair_order:
        if k in res["exp2b_cross_stem"]:
            d = res["exp2b_cross_stem"][k]["shared_stem_all_ge3"]
            plbls.append(lbl)
            z_sh3.append(d["z"])
            obs_sh3.append(d["obs"])
            null_sh3.append(d["null_mean"])
        elif k in res["exp2b_power_anchors"]:
            d = res["exp2b_power_anchors"][k]
            plbls.append(lbl)
            z_sh3.append(d["mean_z_all_ge3"])
            obs_sh3.append(d["mean_obs_all_ge3"])
            null_sh3.append(d["mean_null_all_ge3"])

    y2 = np.arange(len(plbls))
    c2 = ["#27ae60" if "Ball" in l else ("#2980b9" if "Power" in l else "#c0392b") for l in plbls]
    ax.barh(y2, z_sh3, color=c2, alpha=0.88, height=0.58)
    ax.axvline(0, color="black", lw=0.8)
    ax.axvline(1.96, color="gray", ls="--", lw=0.9, label="p=0.05 (+1.96σ)")
    for i, (zv, ov, nv) in enumerate(zip(z_sh3, obs_sh3, null_sh3)):
        xpos = max(zv, 0) + 0.35
        ax.text(xpos, i, f"{zv:+.1f}σ ({ov:.1f} vs {nv:.2f})", va="center", fontsize=7.5, fontweight="bold" if zv >= 2.0 else "normal")
    ax.set_yticks(y2)
    ax.set_yticklabels(plbls, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel("Bijection-Null Z-score (Shared Stems Len >= 3)", fontsize=8.5)
    ax.set_title("B. Cross-Subcorpus Stem Continuity & Power Anchor", fontsize=10, fontweight="bold")
    ax.set_xlim(min(min(z_sh3) - 1.0, -1.5), max(z_sh3) * 1.48)
    ax.legend(loc="lower right", fontsize=7.5)
    ax.grid(axis="x", alpha=0.25)

    # Panel C: CM2 vs CM1 productive suffix alternation profile
    ax = axes[2]
    cm2_p = res["exp2a_productivity_ge2"]["CM 2"]["top_pairs"][:8]
    cm1_p = res["exp2a_productivity_ge2"]["CM 1"]["top_pairs"][:5]
    comb_lbls = [f"CM2: {p[0]}" for p in cm2_p] + [f"CM1: {p[0]}" for p in cm1_p]
    comb_vals = [p[1] for p in cm2_p] + [p[1] for p in cm1_p]
    comb_cols = ["#c0392b"] * len(cm2_p) + ["#e67e22"] * len(cm1_p)
    y3 = np.arange(len(comb_lbls))
    ax.barh(y3, comb_vals, color=comb_cols, alpha=0.88, height=0.62)
    for i, v in enumerate(comb_vals):
        ax.text(v + 0.1, i, f"{v} stems", va="center", fontsize=8)
    ax.set_yticks(y3)
    ax.set_yticklabels(comb_lbls, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel("Number of Productive Stems Sharing Suffix Pair", fontsize=8.5)
    ax.set_title("C. Orthogonal Suffix Alternation Paradigms (CM2 vs CM1)", fontsize=10, fontweight="bold")
    ax.set_xlim(0, max(comb_vals) + 1.5)
    ax.grid(axis="x", alpha=0.25)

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

    cm_groups, word_attest, inscr_seqs = load_cypro_minoan(args.data_dir)
    la_words = load_linear_a(args.data_dir)
    lb = load_linear_b_stratified(args.data_dir)
    cg_words, ec_words = load_cypriot(args.data_dir)
    indus_seals = load_indus_seals(args.data_dir)

    corpora = {
        "CM 1": cm_groups["CM 1"],
        "CM1_ball": cm_groups["CM1_ball"],
        "CM1_nonball": cm_groups["CM1_nonball"],
        "CM 2": cm_groups["CM 2"],
        "CM 3": cm_groups["CM 3"],
        "LB_Kn_Proper": lb["LB_Kn_Proper"],
        "LB_Py_Proper": lb["LB_Py_Proper"],
        "LB_Kn_Common": lb["LB_Kn_Common"],
        "LB_Py_Common": lb["LB_Py_Common"],
        "Linear_A": la_words,
        "Cypriot_Greek": cg_words,
        "Eteocypriot": ec_words,
        "Indus_SEAL_S": indus_seals,
    }

    print("=== Exp 2A: Zero-Phonetic Stem Productivity vs 1,000x Length-Stratified Slot-Null ===")
    exp2a_ge2 = {}
    exp2a_ge3 = {}
    for k, ws in corpora.items():
        w2 = set(w for w in ws if len(w) >= 2)
        exp2a_ge2[k] = position_preserving_null_prod(w2, min_stem_len=2, n_perm=1000, seed=42)
        exp2a_ge3[k] = position_preserving_null_prod(w2, min_stem_len=3, n_perm=1000, seed=43)
        d2, d3 = exp2a_ge2[k], exp2a_ge3[k]
        print(f"  {k:15s} (N={d2['n_words']:4d}): L>=2 prod={d2['obs_prod']:3d}/{d2['n_stems']:4d} ({100*d2['obs_rate']:5.2f}% vs null {100*d2['null_rate_mean']:4.2f}%, Z={d2['z_prod']:+6.2f}, p={d2['p_prod']:.4f}) | L>=3 prod={d3['obs_prod']:3d} (Z={d3['z_prod']:+6.2f}, p={d3['p_prod']:.4f})")

    # Exact length-histogram matched comparison to CM 2 (N_ge2 = len(CM 2 with len>=2))
    cm2_w2 = [w for w in corpora["CM 2"] if len(w) >= 2]
    cm2_len_hist = Counter(len(w) for w in cm2_w2)
    exp2a_matched = {}
    print(f"\n=== Exp 2A-Matched: Exact Match to CM 2 Length Histogram (N={len(cm2_w2)}, 50 reps) ===")
    for k in ["CM 2", "CM 1", "LB_Kn_Proper", "LB_Py_Proper", "LB_Kn_Common", "LB_Py_Common", "Linear_A", "Indus_SEAL_S"]:
        w2 = [w for w in corpora[k] if len(w) >= 2]
        mres = matched_length_prod_rate(w2, cm2_len_hist, min_stem_len=2, n_rep=50, seed=101)
        exp2a_matched[k] = mres
        print(f"  {k:15s} (n={mres['n_matched']:3d}): prod={mres['prod_mean']:5.2f} ± {mres['prod_sd']:.2f}, rate={100*mres['rate_mean']:5.2f}% ± {100*mres['rate_sd']:.2f}%")

    # Exp 2B: Cross-subcorpus stem overlap (CM pairs + CM-scale downsampled Linear B power anchors)
    print("\n=== Exp 2B: Cross-Subcorpus Stem Continuity (1,000x Random Bijection Null) ===")
    exp2b_cross = {}
    cm_pairs = [
        ("CM1_ball <-> CM1_nonball", corpora["CM1_ball"], corpora["CM1_nonball"]),
        ("CM 1 <-> CM 2", corpora["CM 1"], corpora["CM 2"]),
        ("CM1_nonball <-> CM 2", corpora["CM1_nonball"], corpora["CM 2"]),
        ("CM 1 <-> CM 3", corpora["CM 1"], corpora["CM 3"]),
        ("CM 2 <-> CM 3", corpora["CM 2"], corpora["CM 3"]),
    ]
    for pname, a, b in cm_pairs:
        r = cross_stem_overlap_test(a, b, n_perm=1000, seed=77)
        exp2b_cross[pname] = r
        s3 = r["shared_stem_all_ge3"]
        d3 = r["shared_stem_diff_ge3"]
        s2 = r["shared_stem_all_ge2"]
        print(f"  {pname:26s} ({r['n1']:3d} vs {r['n2']:3d}): stem>=3 all={s3['obs']:2d} (null {s3['null_mean']:.3f}, Z={s3['z']:+6.2f}, p={s3['p']:.4f}) | diff={d3['obs']:2d} (Z={d3['z']:+6.2f}, p={d3['p']:.4f}) | stem>=2 all={s2['obs']:2d} (Z={s2['z']:+5.2f}, p={s2['p']:.4f})")

    # Power calibration: Downsample Linear B cross-site/cross-genre pairs to EXACT CM1/CM2 word counts & length distributions!
    cm1_len_hist = Counter(len(w) for w in corpora["CM 1"] if len(w) >= 2)
    rng_pw = random.Random(2026)
    exp2b_power = {}
    print("\n=== Exp 2B-Power: Linear B Same-Language Anchors Downsampled to Exact CM1/CM2 Size (20 reps x 200 perms) ===")
    for pname, a_full, b_full in [
        ("LB_Kn_Proper <-> LB_Py_Proper (CM-matched)", corpora["LB_Kn_Proper"], corpora["LB_Py_Proper"]),
        ("LB_Kn_Proper <-> LB_Py_Common (CM-matched)", corpora["LB_Kn_Proper"], corpora["LB_Py_Common"]),
        ("LB_Kn_Common <-> LB_Py_Common (CM-matched)", corpora["LB_Kn_Common"], corpora["LB_Py_Common"]),
    ]:
        by_a = defaultdict(list)
        for w in a_full: by_a[len(w)].append(w)
        by_b = defaultdict(list)
        for w in b_full: by_b[len(w)].append(w)
        obs3, null3, p3s, obs_d3, null_d3, p_d3s = [], [], [], [], [], []
        all_null3_pool, all_nulld3_pool = [], []
        for rep in range(20):
            sa = set()
            for L, k in cm1_len_hist.items():
                pool = by_a.get(L, [])
                if pool: sa.update(rng_pw.sample(pool, min(len(pool), k)))
            sb = set()
            for L, k in cm2_len_hist.items():
                pool = by_b.get(L, [])
                if pool: sb.update(rng_pw.sample(pool, min(len(pool), k)))
            rr = cross_stem_overlap_test(sa, sb, n_perm=200, seed=300 + rep)
            obs3.append(rr["shared_stem_all_ge3"]["obs"])
            null3.append(rr["shared_stem_all_ge3"]["null_mean"])
            p3s.append(rr["shared_stem_all_ge3"]["p"])
            obs_d3.append(rr["shared_stem_diff_ge3"]["obs"])
            null_d3.append(rr["shared_stem_diff_ge3"]["null_mean"])
            p_d3s.append(rr["shared_stem_diff_ge3"]["p"])
            # Pooled SD estimate from Poisson/mean variance across reps
            all_null3_pool.append(rr["shared_stem_all_ge3"]["null_sd"])
            all_nulld3_pool.append(rr["shared_stem_diff_ge3"]["null_sd"])
        m_obs3, m_null3 = float(np.mean(obs3)), float(np.mean(null3))
        sd_null3 = max(float(np.sqrt(np.mean([s * s for s in all_null3_pool]))), math.sqrt(max(m_null3, 0.005)))
        m_obs_d3, m_null_d3 = float(np.mean(obs_d3)), float(np.mean(null_d3))
        sd_null_d3 = max(float(np.sqrt(np.mean([s * s for s in all_nulld3_pool]))), math.sqrt(max(m_null_d3, 0.005)))
        exp2b_power[pname] = {
            "mean_obs_all_ge3": round(m_obs3, 2),
            "mean_null_all_ge3": round(m_null3, 3),
            "mean_z_all_ge3": round((m_obs3 - m_null3) / sd_null3, 2),
            "frac_sig_p05": round(float(np.mean([p <= 0.05 for p in p3s])), 3),
            "mean_obs_diff_ge3": round(m_obs_d3, 2),
            "mean_null_diff_ge3": round(m_null_d3, 3),
            "mean_z_diff_ge3": round((m_obs_d3 - m_null_d3) / sd_null_d3, 2),
            "frac_sig_diff_p05": round(float(np.mean([p <= 0.05 for p in p_d3s])), 3),
        }
        pw = exp2b_power[pname]
        print(f"  {pname:44s}: stem>=3 all={pw['mean_obs_all_ge3']:5.2f} vs null {pw['mean_null_all_ge3']:.3f} (Z={pw['mean_z_all_ge3']:+6.2f}, power@0.05={100*pw['frac_sig_p05']:.0f}%) | diff={pw['mean_obs_diff_ge3']:.2f} (Z={pw['mean_z_diff_ge3']:+5.2f})")

    # Exp 2C: Root-internal bigram transfer (500x bijection over V_act)
    print("\n=== Exp 2C: Stripped-Root Internal Bigram Transfer (500x Bijection over V_act) ===")
    exp2c_root = {}
    for pname, a, b in [
        ("CM 1 -> CM 2", corpora["CM 1"], corpora["CM 2"]),
        ("CM 2 -> CM 1", corpora["CM 2"], corpora["CM 1"]),
        ("CM1_ball -> CM1_nonball", corpora["CM1_ball"], corpora["CM1_nonball"]),
        ("CM 2 -> CM 3", corpora["CM 2"], corpora["CM 3"]),
        ("CM 1 -> CM 3", corpora["CM 1"], corpora["CM 3"]),
        ("LB_Kn_Proper -> LB_Py_Proper (Positive)", corpora["LB_Kn_Proper"], corpora["LB_Py_Proper"]),
        ("LB_Kn_Proper -> LB_Py_Common (Cross-Genre)", corpora["LB_Kn_Proper"], corpora["LB_Py_Common"]),
    ]:
        r = root_bigram_transfer(a, b, n_perm=500, seed=123)
        exp2c_root[pname] = r
        if not r.get("insufficient"):
            print(f"  {pname:44s} (V={r['n_v_act']:2d}, pairs={r['n_tgt_pairs']:3d}): H_uni Z={r['H_uni']['z']:+5.2f} (p={r['H_uni']['p']:.3f}) | H_bi Z={r['H_bi']['z']:+5.2f} | gain_bi Z={r['gain_bi']['z']:+5.2f} (p={r['gain_bi']['p']:.3f})")
        else:
            print(f"  {pname:44s}: insufficient ({r})")

    # Exp 2D: Full-inscription adjacent-word final-sign agreement
    exp2d_adj = adjacency_suffix_agreement(inscr_seqs, n_perm=1000, seed=55)
    print("\n=== Exp 2D: Full-Inscription Adjacent-Word Final-Sign Agreement (1,000x Word-Order Null) ===")
    for sc, d in exp2d_adj.items():
        print(f"  {sc}: {d['n_inscriptions']} inscr, {d['tot_adj']} adj pairs, same_final={d['obs_same_final']} ({100*d['obs_rate']:.1f}%) vs null {d['null_mean']:.2f} (Z={d['z']:+5.2f}, p={d['p']:.4f})")

    results = {
        "data_hashes": hashes,
        "exp2a_productivity_ge2": exp2a_ge2,
        "exp2a_productivity_ge3": exp2a_ge3,
        "exp2a_matched_to_cm2": exp2a_matched,
        "exp2b_cross_stem": exp2b_cross,
        "exp2b_power_anchors": exp2b_power,
        "exp2c_root_bigram": exp2c_root,
        "exp2d_adjacent_agreement": exp2d_adj,
    }

    json_path = os.path.join(args.out_dir, "cypro_minoan_stem_results.json")
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2, ensure_ascii=False)

    csv_path = os.path.join(args.out_dir, "cypro_minoan_stem_summary.csv")
    with open(csv_path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["corpus", "n_words", "n_stems_ge2", "obs_prod_ge2", "obs_rate_ge2", "null_rate_ge2", "z_prod_ge2", "p_prod_ge2", "obs_prod_ge3", "z_prod_ge3", "p_prod_ge3"])
        for k in corpora:
            d2, d3 = exp2a_ge2[k], exp2a_ge3[k]
            w.writerow([k, d2["n_words"], d2["n_stems"], d2["obs_prod"], d2["obs_rate"], d2["null_rate_mean"], d2["z_prod"], d2["p_prod"], d3["obs_prod"], d3["z_prod"], d3["p_prod"]])

    png_path = os.path.join(args.out_dir, "fig2_cypro_minoan_stem_paradigm.png")
    make_figure(results, png_path)
    print(f"\nSaved: {json_path}, {csv_path}, {png_path}")


if __name__ == "__main__":
    main()
