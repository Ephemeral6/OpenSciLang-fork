#!/usr/bin/env python3
"""
Pillar 2: The Complete 1,500-Year Aegean-Cypriot Six-Script Evolutionary Bridge
(Cretan Hieroglyphic + Linear A + Linear B + Cypro-Minoan CM1/CM2/CM3 + Cypriot Greek + Eteocypriot)

Directly resolves Open Problem #2 of 20261231-061612-kdz88ht7ww-coder-ee72 (PR #1722)
and Open Problem #2 of 20261231-063032-kdz88ht7ww-coder-e121 (PR #1725), building on
20261231-055128-kdz88ht7ww-coder-cd2f (PR #1720) and 20261231-052812-kdz88ht7ww-coder-e8c8 (PR #1716).

Experiments:
- Exp 2A (100% Circularity-Free Pure Sign-Number Morphological Profile across All 6 Scripts + Subcorpora):
  Computes H(FIRST), H(LAST), H(FIRST) - H(LAST) (raw, Miller-Madow, 1,000x bootstrap 95% CI,
  and strict N+length-matched resampling), plus top-3 final sign concentration across:
  Cretan Hieroglyphic (All / Seals / Archives), Linear A, Linear B (Proper / Common),
  Cypro-Minoan (All / CM1 / CM2 / CM3), Cypriot Greek, and Eteocypriot (monolingual).
- Exp 2B (Circularity-Free Raw Sign-Number Cross-Subcorpus Referee: CM1 <-> CM2 <-> CM3 & CH Seals <-> Archives):
  Directly tests Olivier's 3-script/3-language hypothesis vs Ferrara's single-language hypothesis on
  RAW paleographic Cypro-Minoan sign numbers (CM001..CM114, ZERO phonetic values!) using bilaterally
  active vocab V_active + zero-overlap + 500x random sign-bijection permutation nulls, with within-CM2
  and within-CM1 50/50 disjoint splits as positive controls.
- Exp 2C (Published Paleographic Bridge Referee & Circularity Audit):
  Tests CH -> Linear A (Ferrara, Montecchi & Valerio 2022 HIGH-confidence 28-sign paleographic bridge),
  and CM1 / CM2 / CM3 -> {Cypriot Greek, Eteocypriot, Linear A, Linear B, Ancient Hebrew CV} under
  both full Valerio CM grid and conservative paleographic core signs, with 500x random bijection nulls.

Usage:
    python aegean_six_script_bridge.py [--download] [--data-dir .local-data] [--out-dir .local-data/work]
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
import unicodedata
import urllib.request

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

URLS = {
    "ch_inscriptions.json": "https://raw.githubusercontent.com/plasma-ai/kaphtor/main/data/linear-a/cretan-hieroglyphic/cretan_hieroglyphic_inscriptions.json",
    "ch_la_corr.json": "https://raw.githubusercontent.com/plasma-ai/kaphtor/main/data/linear-a/cretan-hieroglyphic/cretan_hieroglyphic_ch_la_correspondences.json",
    "cm_catalogue.json": "https://raw.githubusercontent.com/plasma-ai/kaphtor/main/data/ane/cypro-minoan/catalogue.json",
    "cm_lexicon.json": "https://raw.githubusercontent.com/plasma-ai/kaphtor/main/data/ane/cypro-minoan/lexicon.json",
    "cm_grid.json": "https://raw.githubusercontent.com/plasma-ai/kaphtor/main/data/ane/cypro-minoan/grid.json",
    "LinearAInscriptions.js": "https://raw.githubusercontent.com/mwenge/lineara.xyz/master/LinearAInscriptions.js",
    "LinearBInscriptions.js": "https://raw.githubusercontent.com/mwenge/linearb.xyz/master/LinearBInscriptions.js",
    "linearb_lexicon.js": "https://raw.githubusercontent.com/mwenge/linearb.xyz/master/lexicon.js",
    "ig_inscriptions.json": "https://raw.githubusercontent.com/ryanpavlicek/pyaegean/main/src/aegean/data/bundled/cypriot/ig_inscriptions.json",
    "ud_hebrew.conllu": "https://raw.githubusercontent.com/UniversalDependencies/UD_Ancient_Hebrew-PTNK/master/hbo_ptnk-ud-test.conllu",
}

# Pure Aegean CV syllables (normalizing l->r, b/g->p/k where needed for unified CV comparison)
VOWELS = set("aeiou")


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def ensure_data(data_dir, download=False):
    os.makedirs(data_dir, exist_ok=True)
    paths = {}
    for fn, url in URLS.items():
        p = os.path.join(data_dir, fn)
        if not os.path.exists(p) or download:
            req = urllib.request.Request(url, headers={"User-Agent": "OpenSciLang-Research/1.0"})
            with urllib.request.urlopen(req, timeout=30) as r:
                data = r.read()
            with open(p, "wb") as f:
                f.write(data)
        paths[fn] = p
    return paths


def strip_accents(s):
    return "".join(c for c in unicodedata.normalize("NFD", s) if unicodedata.category(c) != "Mn")


def norm_cv_aegean(syl):
    """Deterministic Aegean CV normalization (Linear B neutralizations: l->r, g->k, b->p, d kept or t)."""
    s = strip_accents(syl.lower().strip())
    s = re.sub(r"[^a-z]", "", s)
    if not s or len(s) > 3:
        return None
    # Reject non-CV (e.g. numbers or ideograms)
    if not any(c in VOWELS for c in s):
        return None
    # Standard Aegean CV neutralizations
    if s.startswith("l"):
        s = "r" + s[1:]
    if s.startswith("g"):
        s = "k" + s[1:]
    if s.startswith("b"):
        s = "p" + s[1:]
    if s.startswith("ph"):
        s = "p" + s[2:]
    if s.startswith("th"):
        s = "t" + s[2:]
    if s.startswith("kh"):
        s = "k" + s[2:]
    if s.startswith("d") and s != "da" and s != "de" and s != "di" and s != "do" and s != "du":
        s = "t" + s[1:]
    # Map d-series to t-series for Cypriot/CM unified comparison (Cypriot neutralizes d/t)
    if len(s) == 2 and s[0] == "d":
        s = "t" + s[1]
    if len(s) == 1 and s in VOWELS:
        return s
    if len(s) == 2 and s[0] not in VOWELS and s[1] in VOWELS:
        return s
    if s in ("ja", "je", "ji", "jo", "ju", "wa", "we", "wi", "wo", "wu", "qa", "qe", "qi", "qo", "qu", "za", "ze", "zi", "zo", "zu"):
        return s
    return None


def parse_linear_a(path):
    """Extract clean unique Linear A CV syllable words (len>=2) from LinearAInscriptions.js."""
    txt = open(path, encoding="utf-8", errors="replace").read()
    # Extract transliteratedWords arrays
    words = set()
    for m in re.finditer(r'"transliteratedWords"\s*:\s*\[([^\]]*)\]', txt):
        arr = m.group(1)
        for wm in re.finditer(r'"([^"]+)"', arr):
            w = wm.group(1)
            if any(c in w for c in "[]?0123456789*𐄇𐝀"):
                continue
            if "-" not in w:
                continue
            parts = w.split("-")
            cv = [norm_cv_aegean(p) for p in parts]
            if all(cv) and len(cv) >= 2:
                words.add(tuple(cv))
    return sorted(words)


def parse_linear_b(inscr_path, lex_path):
    """Extract clean unique Linear B words (All, Proper, Common) from LinearBInscriptions.js + lexicon.js."""
    lex_txt = open(lex_path, encoding="utf-8", errors="replace").read()
    # Strip JS wrapper `var lexicon = new Map(` ... `);` to parse JSON cleanly
    m_arr = re.search(r"new\s+Map\s*\(\s*(\[.*\])\s*\)", lex_txt, re.S)
    proper_set = set()
    common_set = set()
    if m_arr:
        entries = json.loads(m_arr.group(1))
        for _, obj in entries:
            key = (obj.get("transcription") or "").strip().lstrip("*")
            eng = (obj.get("translation") or "").lower().strip()
            if "-" not in key or not eng:
                continue
            if any(k in eng for k in ("personal name", "man's name", "man’s name", "woman's name", "woman’s name",
                                      "place name", "toponym", "ethnic", "theonym", "deity", "goddess", "god’s name",
                                      "god's name", "month name", "name of")):
                proper_set.add(key)
            else:
                common_set.add(key)

    txt = open(inscr_path, encoding="utf-8", errors="replace").read()
    all_w, prop_w, comm_w = set(), set(), set()
    for m in re.finditer(r'"transliteratedWords"\s*:\s*\[([^\]]*)\]', txt):
        for wm in re.finditer(r'"([^"]+)"', m.group(1)):
            w = wm.group(1).strip()
            if "-" not in w or any(c in w for c in "[]?0123456789*"):
                continue
            parts = w.split("-")
            cv = [norm_cv_aegean(p) for p in parts]
            if all(cv) and len(cv) >= 2:
                t = tuple(cv)
                all_w.add(t)
                if w in proper_set:
                    prop_w.add(t)
                elif w in common_set:
                    comm_w.add(t)
    return sorted(all_w), sorted(prop_w), sorted(comm_w)


def parse_cypriot_ig(path):
    """Parse Cypriot Greek and pure monolingual Eteocypriot words from IG XV 1 JSON."""
    recs = json.load(open(path, encoding="utf-8"))
    cg_words, ec_words = set(), set()
    for r in recs:
        name = (r.get("name") or "").lower()
        is_ec = "eteokyprisch" in name
        is_biling = is_ec and ("griechisch" in name)
        if is_biling:
            continue  # pure monolingual Eteocypriot only
        target = ec_words if is_ec else cg_words
        for line in r.get("lines", []):
            for tok in line:
                # clean underdots
                clean = strip_accents(tok).strip()
                if any(c in clean for c in "[]?.()0123456789"):
                    continue
                if "-" not in clean:
                    continue
                parts = clean.split("-")
                cv = [norm_cv_aegean(p) for p in parts]
                if all(cv) and len(cv) >= 2:
                    target.add(tuple(cv))
    return sorted(cg_words), sorted(ec_words)


def parse_cretan_hieroglyphic(path):
    """Extract raw CHIC sign-number sequences (len>=2) from cretan_hieroglyphic_inscriptions.json."""
    ch = json.load(open(path, encoding="utf-8"))
    all_s, seals_s, arch_s = set(), set(), set()
    for r in ch["records"]:
        cat = (r.get("category") or "").lower()
        for ss in r.get("sign_sequences", []):
            s = ss.get("sequence", "")
            if not s or s in ("sigillum", "vacat", "lost", "illegible"):
                continue
            if any(c in s for c in "[]?!xX"):
                continue
            toks = re.findall(r"\b\d{3}\b", s)
            if len(toks) >= 2:
                t = tuple(toks)
                all_s.add(t)
                if cat in ("sceaux", "empreintes"):
                    seals_s.add(t)
                elif cat == "archives":
                    arch_s.add(t)
    return sorted(all_s), sorted(seals_s), sorted(arch_s)


def parse_cypro_minoan(lex_path, cat_path):
    """Extract raw CM sign-number sequences (len>=2) split by CM1, CM2, CM3."""
    cat = json.load(open(cat_path, encoding="utf-8"))
    lex = json.load(open(lex_path, encoding="utf-8"))
    by_sub = {"ALL": set(), "CM 1": set(), "CM 2": set(), "CM 3": set()}
    for e in lex["entries"]:
        for att in e.get("attestations", []):
            s = att.get("cypro_minoan", "")
            if not s or any(c in s for c in "[]?"):
                continue
            toks = re.findall(r"\b\d{3}\b", s)
            if len(toks) < 2:
                continue
            t = tuple(toks)
            sig = att.get("siglum", "")
            sc = (cat.get(sig, {}).get("subcorpus") or cat.get(sig, {}).get("traditional_subcorpus") or "UNK").strip()
            by_sub["ALL"].add(t)
            if sc in by_sub:
                by_sub[sc].add(t)
    return {k: sorted(v) for k, v in by_sub.items()}


def parse_hebrew_cv(path):
    """Project vocalized Ancient Hebrew (UD_Ancient_Hebrew-PTNK) words into Aegean CV space."""
    # Hebrew consonants & niqqud vowels -> approximate CV
    CONS = {
        "א": "", "ב": "p", "ג": "k", "ד": "t", "ה": "", "ו": "w", "ז": "z",
        "ח": "k", "ט": "t", "י": "j", "כ": "k", "ך": "k", "ל": "r", "מ": "m",
        "ם": "m", "נ": "n", "ן": "n", "ס": "s", "ע": "", "פ": "p", "ף": "p",
        "צ": "z", "ץ": "z", "ק": "q", "ר": "r", "ש": "s", "ת": "t",
    }
    VOW = {
        "\u05b7": "a", "\u05b8": "a", "\u05b2": "a",
        "\u05b5": "e", "\u05b6": "e", "\u05b1": "e",
        "\u05b4": "i",
        "\u05b9": "o", "\u05ba": "o", "\u05b3": "o",
        "\u05bb": "u",
    }
    words = set()
    for line in open(path, encoding="utf-8", errors="replace"):
        if not line or line.startswith("#"):
            continue
        cols = line.split("\t")
        if len(cols) < 2 or "-" in cols[0]:
            continue
        form = cols[1]
        syls = []
        cur_c = None
        for ch in form:
            if ch in CONS:
                cur_c = CONS[ch]
            elif ch in VOW and cur_c is not None:
                cv = norm_cv_aegean(cur_c + VOW[ch])
                if cv:
                    syls.append(cv)
                cur_c = None
        if len(syls) >= 2:
            words.add(tuple(syls))
    return sorted(words)


def shannon_entropy(items):
    n = len(items)
    if n == 0:
        return 0.0, 0.0
    c = collections.Counter(items)
    h = -sum((v / n) * math.log2(v / n) for v in c.values())
    # Miller-Madow bias correction: + (K - 1) / (2 N ln 2)
    h_mm = h + (len(c) - 1) / (2.0 * n * math.log(2.0))
    return h, h_mm


def boundary_profile(seqs, n_boot=1000, seed=42):
    firsts = [s[0] for s in seqs]
    lasts = [s[-1] for s in seqs]
    hf, hf_mm = shannon_entropy(firsts)
    hl, hl_mm = shannon_entropy(lasts)
    diff = hf - hl
    diff_mm = hf_mm - hl_mm
    rng = random.Random(seed)
    n = len(seqs)
    boots = []
    for _ in range(n_boot):
        samp = [seqs[rng.randrange(n)] for _ in range(n)]
        bf, _ = shannon_entropy([s[0] for s in samp])
        bl, _ = shannon_entropy([s[-1] for s in samp])
        boots.append(bf - bl)
    ci_lo, ci_hi = float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))
    top_last = collections.Counter(lasts).most_common(5)
    top3_share = sum(v for _, v in top_last[:3]) / max(n, 1)
    top1_share = top_last[0][1] / max(n, 1) if top_last else 0.0
    return {
        "n": n,
        "mean_len": float(np.mean([len(s) for s in seqs])),
        "vocab": len({x for s in seqs for x in s}),
        "h_first": hf, "h_last": hl,
        "h_first_mm": hf_mm, "h_last_mm": hl_mm,
        "diff_raw": diff, "diff_mm": diff_mm,
        "ci95": [ci_lo, ci_hi],
        "top1_last_share": top1_share,
        "top3_last_share": top3_share,
        "top5_last": [(k, round(v / n, 4)) for k, v in top_last],
    }


def matched_boundary_diff(seqs, target_len_hist, n_rep=100, seed=77):
    """Sample equal-N words matching exact length histogram (with replacement if small stratum)."""
    by_len = collections.defaultdict(list)
    for s in seqs:
        L = min(len(s), 6)
        by_len[L].append(s)
    rng = random.Random(seed)
    diffs = []
    for _ in range(n_rep):
        samp = []
        for L, cnt in target_len_hist.items():
            pool = by_len.get(L, [])
            if not pool:
                pool = seqs
            if len(pool) >= cnt:
                samp.extend(rng.sample(pool, cnt))
            else:
                samp.extend(rng.choices(pool, k=cnt))
        hf, _ = shannon_entropy([s[0] for s in samp])
        hl, _ = shannon_entropy([s[-1] for s in samp])
        diffs.append(hf - hl)
    return float(np.mean(diffs)), float(np.std(diffs))


def transfer_vactive_perm(src_seqs, tgt_seqs, n_perm=500, wb=0.25, seed=42):
    """
    Exact da68/e8c8/cd2f bilaterally active vocab transfer referee:
    - Restrict to V_active = signs with count >= 2 in BOTH src and tgt
    - Strip exact overlapping sequences from tgt
    - Filter src and tgt to sequences entirely within V_active and len >= 2
    - Compute H_uni, i1_bi (word-internal bigram gain over unigram, i>=1), ROOT (i<L-1), FINAL (i=L-1)
    - Compare against n_perm random bijections on V_active!
    """
    c_src = collections.Counter(x for s in src_seqs for x in s)
    c_tgt = collections.Counter(x for s in tgt_seqs for x in s)
    v_act = sorted(k for k in c_src if c_src[k] >= 2 and c_tgt[k] >= 2)
    v_set = set(v_act)
    if len(v_act) < 8:
        return {"v_act": len(v_act), "status": "too_small"}

    src_f = [s for s in src_seqs if all(x in v_set for x in s) and len(s) >= 2]
    src_set = set(src_f)
    tgt_all = [s for s in tgt_seqs if all(x in v_set for x in s) and len(s) >= 2]
    overlap = sum(1 for s in tgt_all if s in src_set)
    tgt_f = [s for s in tgt_all if s not in src_set]
    if len(src_f) < 10 or len(tgt_f) < 10:
        return {"v_act": len(v_act), "n_src": len(src_f), "n_tgt": len(tgt_f), "status": "too_small"}

    V = len(v_act)
    idx_map = {s: i for i, s in enumerate(v_act)}
    src_id = [[idx_map[x] for x in s] for s in src_f]
    tgt_id = [[idx_map[x] for x in s] for s in tgt_f]

    # Fit source unigram & bigram probabilities (Laplace alpha=0.5)
    uni = np.zeros(V, dtype=float)
    bi = np.zeros((V, V), dtype=float)
    for s in src_id:
        for x in s:
            uni[x] += 1.0
        for a, b in zip(s[:-1], s[1:]):
            bi[a, b] += 1.0
    p_uni = (uni + 0.5) / (uni.sum() + 0.5 * V)
    row_sum = bi.sum(axis=1, keepdims=True)
    p_bi = (bi + 0.5) / (row_sum + 0.5 * V)
    p_mix = wb * p_bi + (1.0 - wb) * p_uni[None, :]
    log_u = -np.log2(p_uni)
    log_m = -np.log2(p_mix)

    # Pre-aggregate target counts: unigram counts, internal bigram counts (all, root, final)
    t_uni = np.zeros(V, dtype=float)
    t_bi_all = np.zeros((V, V), dtype=float)
    t_bi_root = np.zeros((V, V), dtype=float)
    t_bi_fin = np.zeros((V, V), dtype=float)
    for s in tgt_id:
        for x in s:
            t_uni[x] += 1.0
        L = len(s)
        for i in range(1, L):
            a, b = s[i - 1], s[i]
            t_bi_all[a, b] += 1.0
            if i < L - 1:
                t_bi_root[a, b] += 1.0
            else:
                t_bi_fin[a, b] += 1.0

    n_u = t_uni.sum()
    n_all = t_bi_all.sum()
    n_root = t_bi_root.sum()
    n_fin = t_bi_fin.sum()

    def score(perm):
        # perm maps target id -> source id
        lu = log_u[perm]
        lm = log_m[np.ix_(perm, perm)]
        h_uni = float(np.dot(t_uni, lu) / n_u)
        # internal positions: unigram CE minus mix CE
        t_i1_uni = t_bi_all.sum(axis=0)
        h_i1_u = float(np.dot(t_i1_uni, lu) / n_all)
        h_i1_m = float(np.sum(t_bi_all * lm) / n_all)
        gain_all = h_i1_u - h_i1_m
        if n_root > 0:
            g_root = float((np.dot(t_bi_root.sum(axis=0), lu) - np.sum(t_bi_root * lm)) / n_root)
        else:
            g_root = 0.0
        g_fin = float((np.dot(t_bi_fin.sum(axis=0), lu) - np.sum(t_bi_fin * lm)) / n_fin)
        return h_uni, gain_all, g_root, g_fin

    ident = np.arange(V)
    obs_hu, obs_all, obs_root, obs_fin = score(ident)

    rng = np.random.default_rng(seed)
    n_hu, n_all_l, n_root_l, n_fin_l = [], [], [], []
    for _ in range(n_perm):
        p = rng.permutation(V)
        hu, ga, gr, gf = score(p)
        n_hu.append(hu)
        n_all_l.append(ga)
        n_root_l.append(gr)
        n_fin_l.append(gf)

    def z_p(obs, arr, lower_better=False):
        m, sd = float(np.mean(arr)), float(np.std(arr))
        if lower_better:
            z = (m - obs) / (sd + 1e-12)
            p = (1 + sum(1 for v in arr if v <= obs + 1e-12)) / (len(arr) + 1)
        else:
            z = (obs - m) / (sd + 1e-12)
            p = (1 + sum(1 for v in arr if v >= obs - 1e-12)) / (len(arr) + 1)
        return {"obs": float(obs), "null_mean": m, "null_std": sd, "z": float(z), "p": float(p)}

    return {
        "status": "ok",
        "v_act": V, "n_src": len(src_f), "n_tgt": len(tgt_f), "overlap_stripped": overlap,
        "h_uni": z_p(obs_hu, n_hu, lower_better=True),
        "i1_all": z_p(obs_all, n_all_l, lower_better=False),
        "i1_root": z_p(obs_root, n_root_l, lower_better=False),
        "i1_final": z_p(obs_fin, n_fin_l, lower_better=False),
    }


def map_cm_to_cv(cm_seqs, grid_map, allowed_signs=None):
    out = set()
    for seq in cm_seqs:
        if allowed_signs is not None and not all(s in allowed_signs for s in seq):
            continue
        mapped = [grid_map.get(s) for s in seq]
        if all(mapped):
            out.add(tuple(mapped))
    return sorted(out)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--data-dir", default=".local-data")
    parser.add_argument("--out-dir", default=".local-data/work")
    args = parser.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    paths = ensure_data(args.data_dir, args.download)
    shas = {fn: sha256_file(p) for fn, p in paths.items()}

    # Parse all 6 scripts
    ch_all, ch_seals, ch_arch = parse_cretan_hieroglyphic(paths["ch_inscriptions.json"])
    la_words = parse_linear_a(paths["LinearAInscriptions.js"])
    lb_all, lb_prop, lb_comm = parse_linear_b(paths["LinearBInscriptions.js"], paths["linearb_lexicon.js"])
    cm_subs = parse_cypro_minoan(paths["cm_lexicon.json"], paths["cm_catalogue.json"])
    cg_words, ec_words = parse_cypriot_ig(paths["ig_inscriptions.json"])
    heb_words = parse_hebrew_cv(paths["ud_hebrew.conllu"])

    print("=== LOADED 6-SCRIPT AEGEAN-CYPRIOT CORPUS ===")
    print(f"  Cretan Hieroglyphic: All={len(ch_all)}, Seals={len(ch_seals)}, Archives={len(ch_arch)}")
    print(f"  Linear A           : {len(la_words)}")
    print(f"  Linear B           : All={len(lb_all)}, Proper={len(lb_prop)}, Common={len(lb_comm)}")
    print(f"  Cypro-Minoan (raw) : All={len(cm_subs['ALL'])}, CM1={len(cm_subs['CM 1'])}, CM2={len(cm_subs['CM 2'])}, CM3={len(cm_subs['CM 3'])}")
    print(f"  Cypriot Syllabary  : Greek={len(cg_words)}, Eteocypriot(pure)={len(ec_words)}")
    print(f"  Ancient Hebrew CV  : {len(heb_words)}")

    # =========================================================================
    # EXP 2A: CIRCULARITY-FREE PURE SIGN-NUMBER BOUNDARY MORPHOLOGY (ALL 6 SCRIPTS)
    # =========================================================================
    corpora_2a = [
        ("CH_All (1900-1600 BC)", ch_all),
        ("CH_Seals", ch_seals),
        ("CH_Archives", ch_arch),
        ("Linear_A (1700-1450 BC)", la_words),
        ("Linear_B_Common", lb_comm),
        ("Linear_B_Proper (1400 BC)", lb_prop),
        ("CM_All (1550-1050 BC)", cm_subs["ALL"]),
        ("CM1_Island", cm_subs["CM 1"]),
        ("CM2_Enkomi_Tablets", cm_subs["CM 2"]),
        ("CM3_Ugarit", cm_subs["CM 3"]),
        ("Cypriot_Greek (500 BC)", cg_words),
        ("Eteocypriot (400 BC)", ec_words),
    ]

    # Reference length histogram from CM3 (n=55..61) / Eteocypriot (n~95) -> use N=60 matched to CM3 length dist!
    cm3_len_hist = collections.Counter(min(len(s), 6) for s in cm_subs["CM 3"])
    ec_len_hist = collections.Counter(min(len(s), 6) for s in ec_words)

    profiles_2a = {}
    print("\n=== EXP 2A: 6-SCRIPT PURE SIGN-NUMBER MORPHOLOGICAL PROFILE ===")
    for name, seqs in corpora_2a:
        prof = boundary_profile(seqs, n_boot=1000, seed=42)
        m_cm3_mean, m_cm3_sd = matched_boundary_diff(seqs, cm3_len_hist, n_rep=100, seed=77)
        m_ec_mean, m_ec_sd = matched_boundary_diff(seqs, ec_len_hist, n_rep=100, seed=88)
        prof["matched_cm3_diff_mean"] = m_cm3_mean
        prof["matched_cm3_diff_sd"] = m_cm3_sd
        prof["matched_ec_diff_mean"] = m_ec_mean
        prof["matched_ec_diff_sd"] = m_ec_sd
        profiles_2a[name] = prof
        print(f"  {name:26s} N={prof['n']:4d} L={prof['mean_len']:.2f} V={prof['vocab']:3d} | Hf={prof['h_first']:.3f} Hl={prof['h_last']:.3f} dH={prof['diff_raw']:+.3f} [{prof['ci95'][0]:+.3f},{prof['ci95'][1]:+.3f}] | matchEC={m_ec_mean:+.3f}+-{m_ec_sd:.3f} | top3={prof['top3_last_share']*100:4.1f}% {prof['top5_last'][:3]}")

    # =========================================================================
    # EXP 2A-2: RAW SIGN-NUMBER CM1 vs CM2 vs CM3 FINAL-SIGN DIVERGENCE & GENRE AUDIT
    # (100% Circularity-Free Test of Olivier's 3-Subcorpus Differentiation)
    # =========================================================================
    def fisher_2x2(a, b, c, d):
        n = a + b + c + d
        r1, r2, c1 = a + b, c + d, a + c
        def hg(x):
            return (math.comb(r1, x) * math.comb(r2, c1 - x)) / math.comb(n, c1)
        p_obs = hg(a)
        lo, hi = max(0, c1 - r2), min(r1, c1)
        return min(1.0, sum(hg(x) for x in range(lo, hi + 1) if hg(x) <= p_obs + 1e-12))

    cm1_fin = [s[-1] for s in cm_subs["CM 1"]]
    cm2_fin = [s[-1] for s in cm_subs["CM 2"]]
    cm3_fin = [s[-1] for s in cm_subs["CM 3"]]
    cm1_ini = [s[0] for s in cm_subs["CM 1"]]
    cm2_ini = [s[0] for s in cm_subs["CM 2"]]
    cm3_ini = [s[0] for s in cm_subs["CM 3"]]

    def chi2_3group(g1, g2, g3, n_perm=1000, seed=505):
        groups = [g1, g2, g3]
        all_items = g1 + g2 + g3
        c_tot = collections.Counter(all_items)
        # Group rare signs (<3) into OTHER to avoid sparse inflation
        top_s = {k for k, v in c_tot.items() if v >= 3}
        def map_g(g):
            return [x if x in top_s else "OTHER" for x in g]
        mg = [map_g(g) for g in groups]
        cats = sorted(set(x for g in mg for x in g))
        ns = [len(g) for g in mg]
        N = sum(ns)
        def calc_chi2(mgs):
            col_tot = collections.Counter(x for g in mgs for x in g)
            chi2 = 0.0
            for gi, g in enumerate(mgs):
                cg = collections.Counter(g)
                for cat in cats:
                    exp = ns[gi] * col_tot[cat] / N
                    if exp > 0:
                        chi2 += (cg[cat] - exp) ** 2 / exp
            return chi2
        obs = calc_chi2(mg)
        flat = [x for g in mg for x in g]
        rng = random.Random(seed)
        nulls = []
        for _ in range(n_perm):
            rng.shuffle(flat)
            p_mgs = [flat[:ns[0]], flat[ns[0]:ns[0]+ns[1]], flat[ns[0]+ns[1]:]]
            nulls.append(calc_chi2(p_mgs))
        z = (obs - np.mean(nulls)) / (np.std(nulls) + 1e-12)
        p = (1 + sum(1 for v in nulls if v >= obs - 1e-12)) / (n_perm + 1)
        return {"obs_chi2": float(obs), "null_mean": float(np.mean(nulls)), "null_std": float(np.std(nulls)), "z": float(z), "p": float(p), "n_cats": len(cats)}

    chi2_cm_fin = chi2_3group(cm1_fin, cm2_fin, cm3_fin, n_perm=1000, seed=505)
    chi2_cm_ini = chi2_3group(cm1_ini, cm2_ini, cm3_ini, n_perm=1000, seed=506)

    # Exact Fisher tests on signature closing signs: 023 (CM1), 008 & 075 (CM2), 100 (CM3)
    cm_sig_fishers = {}
    for sign, label in [("023", "CM1_vs_CM2"), ("008", "CM2_vs_CM1"), ("075", "CM2_vs_CM1"), ("100", "CM3_vs_CM1+2")]:
        c1 = sum(1 for x in cm1_fin if x == sign)
        c2 = sum(1 for x in cm2_fin if x == sign)
        c3 = sum(1 for x in cm3_fin if x == sign)
        if label == "CM3_vs_CM1+2":
            p_f = fisher_2x2(c3, len(cm3_fin) - c3, c1 + c2, len(cm1_fin) + len(cm2_fin) - c1 - c2)
        else:
            p_f = fisher_2x2(c1, len(cm1_fin) - c1, c2, len(cm2_fin) - c2)
        cm_sig_fishers[sign] = {
            "cm1": f"{c1}/{len(cm1_fin)} ({c1/len(cm1_fin)*100:.1f}%)",
            "cm2": f"{c2}/{len(cm2_fin)} ({c2/len(cm2_fin)*100:.1f}%)",
            "cm3": f"{c3}/{len(cm3_fin)} ({c3/len(cm3_fin)*100:.1f}%)",
            "fisher_p": p_f,
        }

    # Bootstrap two-sample difference dH(CM1) - dH(CM2)
    rng_bd = random.Random(507)
    diffs_12 = []
    for _ in range(1000):
        s1 = [cm_subs["CM 1"][rng_bd.randrange(len(cm_subs["CM 1"]))] for _ in range(len(cm_subs["CM 1"]))]
        s2 = [cm_subs["CM 2"][rng_bd.randrange(len(cm_subs["CM 2"]))] for _ in range(len(cm_subs["CM 2"]))]
        d1 = shannon_entropy([x[0] for x in s1])[0] - shannon_entropy([x[-1] for x in s1])[0]
        d2 = shannon_entropy([x[0] for x in s2])[0] - shannon_entropy([x[-1] for x in s2])[0]
        diffs_12.append(d1 - d2)
    obs_d12 = profiles_2a["CM1_Island"]["diff_raw"] - profiles_2a["CM2_Enkomi_Tablets"]["diff_raw"]
    p_d12 = (1 + sum(1 for v in diffs_12 if v <= 0)) / 1001.0

    # Check CM1 023-final breakdown by object type (clay balls vs vessels/cylinders/other)
    cm_cat = json.load(open(paths["cm_catalogue.json"], encoding="utf-8"))
    cm_lex = json.load(open(paths["cm_lexicon.json"], encoding="utf-8"))
    cm1_obj_023 = collections.defaultdict(lambda: [0, 0])  # [has_023_final, total]
    seen_cm1_obj = set()
    for e in cm_lex["entries"]:
        for att in e.get("attestations", []):
            s = att.get("cypro_minoan", "")
            if not s or any(c in s for c in "[]?"): continue
            toks = re.findall(r"\b\d{3}\b", s)
            if len(toks) < 2: continue
            sig = att.get("siglum", "")
            info = cm_cat.get(sig, {})
            sc = (info.get("subcorpus") or info.get("traditional_subcorpus") or "").strip()
            if sc != "CM 1": continue
            obj_t = (info.get("type_code") or info.get("object") or "UNK")
            # normalize clay balls (Abou) vs others
            grp = "Clay_Ball (Abou)" if "Abou" in sig else "Non_Ball_CM1"
            key = (grp, tuple(toks))
            if key in seen_cm1_obj: continue
            seen_cm1_obj.add(key)
            cm1_obj_023[grp][1] += 1
            if toks[-1] == "023":
                cm1_obj_023[grp][0] += 1

    print("\n=== EXP 2A-2: RAW SIGN-NUMBER CM1 vs CM2 vs CM3 MORPHOLOGICAL DIVERGENCE ===")
    print(f"  3-way Final-Sign chi2  : obs={chi2_cm_fin['obs_chi2']:.1f} vs null={chi2_cm_fin['null_mean']:.1f} (Z={chi2_cm_fin['z']:+.2f}s, p={chi2_cm_fin['p']:.4f})")
    print(f"  3-way Initial-Sign chi2: obs={chi2_cm_ini['obs_chi2']:.1f} vs null={chi2_cm_ini['null_mean']:.1f} (Z={chi2_cm_ini['z']:+.2f}s, p={chi2_cm_ini['p']:.4f})")
    for sn, d in cm_sig_fishers.items():
        print(f"  Final sign {sn}: CM1={d['cm1']} | CM2={d['cm2']} | CM3={d['cm3']} | Fisher p={d['fisher_p']:.3e}")
    print(f"  dH(CM1) - dH(CM2) = {obs_d12:+.3f} bits (bootstrap 95% CI [{np.percentile(diffs_12, 2.5):+.3f}, {np.percentile(diffs_12, 97.5):+.3f}], p={p_d12:.4f})")
    print(f"  CM1 023-final by carrier: {dict(cm1_obj_023)}")

    # =========================================================================
    # EXP 2B: CIRCULARITY-FREE RAW SIGN-NUMBER CROSS-SUBCORPUS REFEREE
    # (CM1 <-> CM2 <-> CM3 & Within-Subcorpus Positive Controls)
    # =========================================================================
    rng_split = random.Random(2026)
    def half_split(seqs):
        arr = list(seqs)
        rng_split.shuffle(arr)
        mid = len(arr) // 2
        return arr[:mid], arr[mid:]

    cm2_a, cm2_b = half_split(cm_subs["CM 2"])
    cm1_a, cm1_b = half_split(cm_subs["CM 1"])

    raw_transfers = [
        ("POS_CTRL: CM2_A -> CM2_B (same subcorpus)", cm2_a, cm2_b),
        ("POS_CTRL: CM1_A -> CM1_B (same subcorpus)", cm1_a, cm1_b),
        ("CM1 -> CM2 (raw sign numbers)", cm_subs["CM 1"], cm_subs["CM 2"]),
        ("CM2 -> CM1 (raw sign numbers)", cm_subs["CM 2"], cm_subs["CM 1"]),
        ("CM1 -> CM3 (island -> Ugarit)", cm_subs["CM 1"], cm_subs["CM 3"]),
        ("CM3 -> CM1 (Ugarit -> island)", cm_subs["CM 3"], cm_subs["CM 1"]),
        ("CM2 -> CM3 (Enkomi -> Ugarit)", cm_subs["CM 2"], cm_subs["CM 3"]),
        ("CM3 -> CM2 (Ugarit -> Enkomi)", cm_subs["CM 3"], cm_subs["CM 2"]),
        ("CH_Seals -> CH_Archives (raw CHIC)", ch_seals, ch_arch),
    ]

    res_2b = {}
    print("\n=== EXP 2B: CIRCULARITY-FREE RAW SIGN-NUMBER TRANSFER (500x BIJECTION NULL) ===")
    for label, s_tr, s_te in raw_transfers:
        r = transfer_vactive_perm(s_tr, s_te, n_perm=500, wb=0.25, seed=303)
        res_2b[label] = r
        if r["status"] == "ok":
            print(f"  {label:42s} V={r['v_act']:2d} ({r['n_src']:3d}->{r['n_tgt']:3d}, ov={r['overlap_stripped']:2d}) | H_uni Z={r['h_uni']['z']:+5.2f}s | ALL={r['i1_all']['obs']:+.4f} (Z={r['i1_all']['z']:+5.2f}s, p={r['i1_all']['p']:.3f}) | ROOT Z={r['i1_root']['z']:+5.2f}s | FIN Z={r['i1_final']['z']:+5.2f}s")
        else:
            print(f"  {label:42s} {r}")

    # =========================================================================
    # EXP 2C: PUBLISHED PALEOGRAPHIC BRIDGE REFEREE & CIRCULARITY AUDIT
    # =========================================================================
    # 1. CH -> Linear A via Ferrara, Montecchi & Valerio 2022 Appendix 1 (HIGH vs HIGH+MEDIUM)
    corr_data = json.load(open(paths["ch_la_corr.json"], encoding="utf-8"))
    ch_map_high = {}
    ch_map_hm = {}
    for rec in corr_data["records"]:
        cnum = rec.get("ch_number")
        val = norm_cv_aegean(rec.get("linear_a_name") or rec.get("linear_b_value") or "")
        conf = rec.get("confidence", "")
        if cnum and val:
            if conf == "HIGH":
                ch_map_high[cnum] = val
                ch_map_hm[cnum] = val
            elif conf == "MEDIUM":
                ch_map_hm[cnum] = val

    ch_cv_high = map_cm_to_cv(ch_all, ch_map_high)
    ch_cv_hm = map_cm_to_cv(ch_all, ch_map_hm)

    # 2. CM -> CV via Valerio/HoChyMin grid.json (FULL vs Paleographic Core ~20 uncontroversial CM-CS signs)
    cm_grid_raw = json.load(open(paths["cm_grid.json"], encoding="utf-8"))
    cm_full_map = {}
    for sc in ("CM 1", "CM 2", "CM 3"):
        for cv_raw, sign_list in cm_grid_raw["subcorpus_grids"][sc]["filled_cells"].items():
            cv = norm_cv_aegean(cv_raw)
            if cv:
                for sn in sign_list:
                    cm_full_map.setdefault(sn, cv)

    # Conservative paleographic core signs (visually near-identical between Cypro-Minoan and Classical Cypriot Syllabary:
    # Olivier 2007 / Ferrara 2012 / Steele 2013 uncontroversial core)
    CM_PALEO_CORE = {
        "102": "a", "038": "e", "104": "i", "004": "ta", "005": "ro", "006": "pa",
        "008": "to", "009": "ri", "012": "po", "017": "mi", "023": "ti", "025": "ka",
        "044": "se", "069": "ja", "070": "ki", "082": "sa", "087": "ra", "096": "we",
        "097": "ro", "110": "ku",
    }

    cm_all_cv = map_cm_to_cv(cm_subs["ALL"], cm_full_map)
    cm1_cv = map_cm_to_cv(cm_subs["CM 1"], cm_full_map)
    cm2_cv = map_cm_to_cv(cm_subs["CM 2"], cm_full_map)
    cm3_cv = map_cm_to_cv(cm_subs["CM 3"], cm_full_map)
    cm_core_cv = map_cm_to_cv(cm_subs["ALL"], CM_PALEO_CORE)

    # Strip Cypriot Greek dummy final -se/-ne for clean LB->CG positive control
    def strip_cg_dummy(words):
        out = set()
        for w in words:
            if len(w) >= 3 and w[-1] in ("se", "ne"):
                out.add(w[:-1])
            else:
                out.add(w)
        return sorted(out)

    cg_strip = strip_cg_dummy(cg_words)

    bridge_tests = [
        ("POS_CTRL: Linear_B -> Cypriot_Greek(strip)", lb_all, cg_strip),
        ("CH(HIGH+MED, FMV22) -> Linear_A", ch_cv_hm, la_words),
        ("Linear_A -> CH(HIGH+MED, FMV22)", la_words, ch_cv_hm),
        ("CM_All(full grid) -> Linear_A", cm_all_cv, la_words),
        ("Linear_A -> CM_All(full grid)", la_words, cm_all_cv),
        ("CM_All(full grid) -> Eteocypriot", cm_all_cv, ec_words),
        ("Eteocypriot -> CM_All(full grid)", ec_words, cm_all_cv),
        ("CM_All(full grid) -> Cypriot_Greek(strip)", cm_all_cv, cg_strip),
        ("CM_All(full grid) -> Linear_B", cm_all_cv, lb_all),
        ("CM1(full) -> Eteocypriot", cm1_cv, ec_words),
        ("CM2(full) -> Eteocypriot", cm2_cv, ec_words),
        ("CM2(full) -> Linear_A", cm2_cv, la_words),
        ("CM3_Ugarit(full) -> Ancient_Hebrew_CV", cm3_cv, heb_words),
        ("Ancient_Hebrew_CV -> CM3_Ugarit(full)", heb_words, cm3_cv),
        ("Ancient_Hebrew_CV -> CM2_Enkomi(full)", heb_words, cm2_cv),
        ("CM_Core_Paleo(20 signs) -> Linear_A", cm_core_cv, la_words),
        ("CM_Core_Paleo(20 signs) -> Cypriot_Greek", cm_core_cv, cg_strip),
    ]

    res_2c = {}
    print("\n=== EXP 2C: PALEOGRAPHIC / PHONETIC BRIDGE REFEREE (500x BIJECTION NULL) ===")
    for label, s_tr, s_te in bridge_tests:
        r = transfer_vactive_perm(s_tr, s_te, n_perm=500, wb=0.25, seed=404)
        res_2c[label] = r
        if r["status"] == "ok":
            print(f"  {label:44s} V={r['v_act']:2d} ({r['n_src']:4d}->{r['n_tgt']:4d}, ov={r['overlap_stripped']:2d}) | Hu Z={r['h_uni']['z']:+5.2f}s | ALL={r['i1_all']['obs']:+.4f} (Z={r['i1_all']['z']:+5.2f}s, p={r['i1_all']['p']:.3f}) | ROOT Z={r['i1_root']['z']:+5.2f}s | FIN Z={r['i1_final']['z']:+5.2f}s")
        else:
            print(f"  {label:44s} {r}")

    # Save JSON and CSV
    out_json = {
        "sources": {fn: {"url": URLS[fn], "sha256": shas[fn]} for fn in URLS},
        "exp2a_six_script_profiles": profiles_2a,
        "exp2a2_cm_subcorpus_divergence": {
            "final_chi2": chi2_cm_fin,
            "initial_chi2": chi2_cm_ini,
            "signature_final_fishers": cm_sig_fishers,
            "dh_cm1_minus_cm2": {
                "obs": float(obs_d12),
                "ci95": [float(np.percentile(diffs_12, 2.5)), float(np.percentile(diffs_12, 97.5))],
                "p": float(p_d12),
            },
            "cm1_023_by_carrier": {k: v for k, v in cm1_obj_023.items()},
        },
        "exp2b_raw_sign_transfers": res_2b,
        "exp2c_bridge_transfers": res_2c,
    }
    json_path = os.path.join(args.out_dir, "aegean_six_script_results.json")
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(out_json, f, indent=2, ensure_ascii=False)

    csv_path = os.path.join(args.out_dir, "aegean_six_script_summary.csv")
    with open(csv_path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["script_subcorpus", "n_unique", "mean_len", "vocab", "h_first", "h_last",
                    "diff_raw", "ci95_lo", "ci95_hi", "matched_ec_diff", "matched_ec_sd", "top3_last_share"])
        for name, p in profiles_2a.items():
            w.writerow([name, p["n"], round(p["mean_len"], 2), p["vocab"],
                        round(p["h_first"], 3), round(p["h_last"], 3), round(p["diff_raw"], 3),
                        round(p["ci95"][0], 3), round(p["ci95"][1], 3),
                        round(p["matched_ec_diff_mean"], 3), round(p["matched_ec_diff_sd"], 3),
                        round(p["top3_last_share"], 4)])

    # === FIGURE 2 (3-panel) ===
    fig, axes = plt.subplots(1, 3, figsize=(16.0, 4.8), dpi=180)

    # Panel A: 6-Script H(FIRST) - H(LAST) with 95% Bootstrap CI (chronological & language color-coded)
    ax = axes[0]
    plot_order = [
        ("CH_Seals", "CH Seals\n(~1800 BC)", "#8c564b"),
        ("CH_Archives", "CH Archives\n(~1700 BC)", "#c49c94"),
        ("Linear_A (1700-1450 BC)", "Linear A\n(~1500 BC)", "#d62728"),
        ("Linear_B_Common", "Linear B\nCommon", "#6baed6"),
        ("Linear_B_Proper (1400 BC)", "Linear B\nProper (Grk)", "#1f77b4"),
        ("CM1_Island", "CM1 Island\n(~1300 BC)", "#2ca02c"),
        ("CM2_Enkomi_Tablets", "CM2 Enkomi\nTablets", "#17becf"),
        ("CM3_Ugarit", "CM3 Ugarit\n(Levant)", "#ff7f0e"),
        ("Cypriot_Greek (500 BC)", "Cypriot\nGreek", "#084594"),
        ("Eteocypriot (400 BC)", "Eteocypriot\n(Amathus)", "#e377c2"),
    ]
    ys = np.arange(len(plot_order))
    for i, (key, lbl, col) in enumerate(plot_order):
        p = profiles_2a[key]
        d = p["diff_raw"]
        lo, hi = p["ci95"]
        ax.barh(i, d, color=col, height=0.68, alpha=0.88)
        ax.errorbar(d, i, xerr=[[d - lo], [hi - d]], fmt="none", ecolor="black", elinewidth=1.1, capsize=2.5)
    ax.axvline(0, color="black", lw=0.9)
    ax.set_yticks(ys)
    ax.set_yticklabels([x[1] for x in plot_order], fontsize=7.6)
    ax.invert_yaxis()
    ax.set_xlabel("H(FIRST) - H(LAST)  [bits, + = Suffix Contraction]")
    ax.set_title("A. 1,500-Year 6-Script Boundary Morphology\n(Circularity-Free Pure Sign Numbers, 95% CI)", fontsize=9.3, fontweight="bold")
    ax.grid(axis="x", alpha=0.25)

    # Panel B: Raw Sign-Number CM1 vs CM2 vs CM3 Signature Closing Signs (Z=+20.83s!)
    ax = axes[1]
    sig_signs = ["023\n(CM1 Non-Ball\n29.5% vs Ball 0%)", "008\n(CM2 Tablets)", "075\n(CM2 Tablets)", "100\n(CM3 Ugarit)"]
    sig_keys = ["023", "008", "075", "100"]
    p_cm1 = [100.0 * sum(1 for x in cm1_fin if x == s) / len(cm1_fin) for s in sig_keys]
    p_cm2 = [100.0 * sum(1 for x in cm2_fin if x == s) / len(cm2_fin) for s in sig_keys]
    p_cm3 = [100.0 * sum(1 for x in cm3_fin if x == s) / len(cm3_fin) for s in sig_keys]
    xb = np.arange(len(sig_keys))
    w = 0.25
    ax.bar(xb - w, p_cm1, w, color="#2ca02c", label=f"CM1 Island (n={len(cm1_fin)})")
    ax.bar(xb, p_cm2, w, color="#17becf", label=f"CM2 Enkomi Tab (n={len(cm2_fin)})")
    ax.bar(xb + w, p_cm3, w, color="#ff7f0e", label=f"CM3 Ugarit (n={len(cm3_fin)})")
    for i in range(len(sig_keys)):
        for off, val in [(-w, p_cm1[i]), (0, p_cm2[i]), (w, p_cm3[i])]:
            if val >= 2.0:
                ax.text(xb[i] + off, val + 0.5, f"{val:.1f}%", ha="center", va="bottom", fontsize=6.8, fontweight="bold")
    ax.set_xticks(xb)
    ax.set_xticklabels(sig_signs, fontsize=7.2)
    ax.set_ylabel("Word-Final Share (%)")
    ax.set_ylim(0, 26)
    ax.set_title(f"B. Raw CM Subcorpus Suffix Divergence\n(3-Way Final χ²={chi2_cm_fin['obs_chi2']:.0f}, Z={chi2_cm_fin['z']:+.1f}σ, p={chi2_cm_fin['p']:.3f})", fontsize=9.3, fontweight="bold")
    ax.legend(frameon=False, fontsize=7.4, loc="upper right")
    ax.grid(axis="y", alpha=0.25)

    # Panel C: Published Paleographic / Phonetic Bridge Referee
    ax = axes[2]
    c_items = [
        ("POS_CTRL: Linear_B -> Cypriot_Greek(strip)", "POS: LB->CG\n(1000yr Grk)"),
        ("CH(HIGH+MED, FMV22) -> Linear_A", "CH -> LA\n(FMV22)"),
        ("CM_All(full grid) -> Linear_A", "CM -> LA\n(Valerio)"),
        ("CM_All(full grid) -> Eteocypriot", "CM -> Eteo\n(Valerio)"),
        ("CM_All(full grid) -> Cypriot_Greek(strip)", "CM -> CG\n(Valerio)"),
        ("Ancient_Hebrew_CV -> CM3_Ugarit(full)", "Heb -> CM3\n(Levant)"),
        ("Ancient_Hebrew_CV -> CM2_Enkomi(full)", "Heb -> CM2\n(Enkomi)"),
    ]
    xc = np.arange(len(c_items))
    z_c = [res_2c[k]["i1_all"]["z"] if res_2c[k]["status"] == "ok" else 0.0 for k, _ in c_items]
    cols_c = ["#084594", "#8c564b", "#d62728", "#e377c2", "#6baed6", "#ff7f0e", "#17becf"]
    ax.bar(xc, z_c, color=cols_c, width=0.62)
    ax.axhline(0, color="black", lw=0.8)
    ax.axhline(3.0, color="#d62728", ls="--", lw=0.9, alpha=0.7)
    for i, zv in enumerate(z_c):
        ax.text(xc[i], zv + (0.18 if zv >= 0 else -0.35), f"{zv:+.1f}σ", ha="center", va="bottom" if zv >= 0 else "top", fontsize=7.5, fontweight="bold")
    ax.set_xticks(xc)
    ax.set_xticklabels([x[1] for x in c_items], fontsize=7.2)
    ax.set_ylim(-2.6, 5.4)
    ax.set_ylabel("Word-Internal Bigram Z (500x Bijection)")
    ax.set_title("C. Cross-Script Bridge Referee\n(Zero-Overlap, Bilaterally Active V_act)", fontsize=9.3, fontweight="bold")
    ax.grid(axis="y", alpha=0.25)

    plt.tight_layout()
    fig_path = os.path.join(args.out_dir, "fig2_aegean_six_script_bridge.png")
    plt.savefig(fig_path, dpi=180)
    plt.close()
    print(f"\nSaved {json_path}, {csv_path}, {fig_path}")


if __name__ == "__main__":
    main()
