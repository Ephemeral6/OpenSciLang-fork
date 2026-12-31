#!/usr/bin/env python3
"""
Pillar 2: Linear A Sacred Libation Prose vs Palatial Administrative Tablets,
Phaistos Disc Prefix-Contraction Mirror, Cross-Sanctuary Libation DAG,
and Sacred-vs-Admin Phonotactic Continuity Referee
===========================================================================
All analyses operate on pure open syllabogram sequences (zero speculative
decipherments). Evaluates:
- Exp 2A: Genre-stratified boundary morphology (H(FIRST), H(LAST), H(F)-H(L) with
  Miller-Madow correction & 1,000x bootstrap 95% CI), strict N+length-histogram
  matched resampling (LA_Admin matched to LA_Sacred), and Prefix-Stem vs Suffix-Stem
  productivity Z-scores against 1,000x length-stratified slot-permutation nulls across:
  Linear A (Sacred, Clay Vessels, Admin), Phaistos Disc (raw sign numbers),
  Cretan Hieroglyphic (Seals, Archives), and Linear B (Religious offerings, Common, Proper).
- Exp 2B: Cross-Sanctuary Minoan Libation Formula Directed Acyclic Graph (DAG):
  Leave-one-sanctuary-out (LOSO) ordered-pair accuracy on both raw exact words and
  deterministic morphological stem families, benchmarked against 1,000x within-inscription
  word-order permutation nulls.
- Exp 2C: Sacred-vs-Admin Phonotactic Continuity Referee:
  Zero-overlap, bilaterally active V_active cross-entropy & word-internal bigram gain
  (500x random sign-bijection permutation null) testing LA_Admin <-> LA_Sacred &
  LA_Admin -> LA_ClayVessel against Linear B same-language positive controls (full &
  exact-N downsampled) and Linear B / Ancient Hebrew CV negative controls.

Usage:
    python linear_a_sacred_vs_admin_phaistos.py [--download] [--data-dir .local-data] [--out-dir .local-data/work]
"""
import argparse, collections, csv, hashlib, json, math, os, random, re, unicodedata, urllib.request
from collections import Counter, defaultdict

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

URLS = {
    "LinearAInscriptions.js": "https://raw.githubusercontent.com/mwenge/lineara.xyz/master/LinearAInscriptions.js",
    "LinearBInscriptions.js": "https://raw.githubusercontent.com/mwenge/linearb.xyz/master/LinearBInscriptions.js",
    "lb_lexicon.js": "https://raw.githubusercontent.com/mwenge/linearb.xyz/master/lexicon.js",
    "phaistos_disc.json": "https://raw.githubusercontent.com/plasma-ai/kaphtor/main/data/linear-a/phaistos_disc.json",
    "ch_inscriptions.json": "https://raw.githubusercontent.com/plasma-ai/kaphtor/main/data/linear-a/cretan-hieroglyphic/cretan_hieroglyphic_inscriptions.json",
    "ud_hebrew.conllu": "https://raw.githubusercontent.com/UniversalDependencies/UD_Ancient_Hebrew-PTNK/master/hbo_ptnk-ud-test.conllu",
}

NON_SYL = {
    "cap", "vir", "mul", "gra", "vin", "ole", "fic", "oliv", "bos", "ovis", "sus",
    "tel", "ku-ro", "ki-ro", "a-ro2-a", "equ", "cer", "cyp", "far", "hord", "mel",
    "lana", "aes", "aur", "vas", "rot", "big", "cur", "capm", "capf", "ovism", "ovisf",
}

def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for ch in iter(lambda: f.read(65536), b""):
            h.update(ch)
    return h.hexdigest()

def ensure_data(data_dir, download=False):
    os.makedirs(data_dir, exist_ok=True)
    hashes = {}
    for fn, url in URLS.items():
        p = os.path.join(data_dir, fn)
        if not os.path.exists(p) or os.path.getsize(p) == 0:
            if not download:
                raise FileNotFoundError(f"Missing {p}; pass --download")
            req = urllib.request.Request(url, headers={"User-Agent": "OpenSciLang-Research/1.0"})
            with urllib.request.urlopen(req, timeout=30) as r:
                open(p, "wb").write(r.read())
        hashes[fn] = {"bytes": os.path.getsize(p), "sha256": sha256_file(p)}
    return hashes

def load_js_map(path):
    raw = open(path, encoding="utf-8").read()
    s = raw[raw.index("new Map(") + len("new Map("):]
    s = re.sub(r"\\U([0-9a-fA-F]{8})", lambda m: chr(int(m.group(1), 16)), s)
    s = re.sub(r"\\u\{([0-9a-fA-F]+)\}", lambda m: chr(int(m.group(1), 16)), s)
    s = re.sub(r",\s*([\]\}])", r"\1", s)
    data, _ = json.JSONDecoder().raw_decode(s.lstrip())
    return data

def parse_la_word(tw, allow_star=True):
    if not tw or "[" in tw or "]" in tw or "?" in tw:
        return None
    parts = [p.strip().lower() for p in re.split(r"[-\s]+", tw) if p.strip()]
    out = []
    for p in parts:
        if re.match(r"^[a-z]{1,3}[0-9]?$", p) and p not in NON_SYL:
            out.append(p)
        elif allow_star and re.match(r"^\*\d+$", p):
            out.append(p)
        else:
            return None
    return tuple(out) if len(out) >= 2 else None

def parse_lb_word(tw):
    if not tw or "[" in tw or "]" in tw or "?" in tw:
        return None
    parts = [p.strip().lower() for p in re.split(r"[-\s]+", tw) if p.strip()]
    out = []
    for p in parts:
        if re.match(r"^[a-z]{1,3}[0-9]?$", p) and p not in NON_SYL:
            out.append(p)
        else:
            return None
    return tuple(out) if len(out) >= 2 else None

def load_hebrew_cv(path):
    """Deterministic Ancient Hebrew CV projection into Aegean open-syllable inventory."""
    C_MAP = {
        "\u05d0": "", "\u05e2": "", "\u05d4": "", "\u05d7": "",
        "\u05d1": "p", "\u05e4": "p", "\u05e3": "p",
        "\u05d2": "k", "\u05db": "k", "\u05da": "k", "\u05e7": "q",
        "\u05d3": "d", "\u05d8": "t", "\u05ea": "t",
        "\u05d6": "z", "\u05e1": "s", "\u05e6": "z", "\u05e5": "z", "\u05e9": "s",
        "\u05d5": "w", "\u05d9": "j", "\u05dc": "r", "\u05e8": "r",
        "\u05de": "m", "\u05dd": "m", "\u05e0": "n", "\u05df": "n",
    }
    V_MAP = {
        "\u05b7": "a", "\u05b8": "a", "\u05b2": "a",
        "\u05b5": "e", "\u05b6": "e", "\u05b1": "e",
        "\u05b4": "i",
        "\u05b9": "o", "\u05ba": "o", "\u05b3": "o",
        "\u05bb": "u", "\u05bc": "",
    }
    words = []
    for line in open(path, encoding="utf-8"):
        if not line or line.startswith("#"): continue
        cols = line.split("\t")
        if len(cols) < 2 or "-" in cols[0] or "." in cols[0]: continue
        form = unicodedata.normalize("NFD", cols[1])
        syls = []
        cur_c = None
        for ch in form:
            if ch in C_MAP:
                cur_c = C_MAP[ch]
            elif ch in V_MAP and V_MAP[ch]:
                v = V_MAP[ch]
                syl = (cur_c or "") + v
                if syl:
                    syls.append(syl)
                cur_c = None
        if len(syls) >= 2:
            words.append(tuple(syls))
    return sorted(set(words))

def pos_entropy(seqs, idx):
    cnt = Counter(s[idx] for s in seqs)
    tot = sum(cnt.values())
    return -sum((c / tot) * math.log2(c / tot) for c in cnt.values()) if tot else 0.0

def bootstrap_profile(seqs, n_boot=1000, seed=42):
    seqs = list(seqs)
    n = len(seqs)
    rng = random.Random(seed)
    hf = pos_entropy(seqs, 0)
    hl = pos_entropy(seqs, -1)
    diff = hf - hl
    kf = len({s[0] for s in seqs}); kl = len({s[-1] for s in seqs})
    hf_mm = hf + (kf - 1) / (2.0 * n * math.log(2))
    hl_mm = hl + (kl - 1) / (2.0 * n * math.log(2))
    diffs = []
    for _ in range(n_boot):
        samp = [seqs[rng.randrange(n)] for _ in range(n)]
        diffs.append(pos_entropy(samp, 0) - pos_entropy(samp, -1))
    lo, hi = float(np.percentile(diffs, 2.5)), float(np.percentile(diffs, 97.5))
    cf = Counter(s[0] for s in seqs); cl = Counter(s[-1] for s in seqs)
    top3_f = sum(v for _, v in cf.most_common(3)) / n
    top3_l = sum(v for _, v in cl.most_common(3)) / n
    voc_pref = sum(v for k, v in cf.items() if k in ("a", "i", "ja", "u")) / n
    return {
        "N": n, "mean_len": round(float(np.mean([len(s) for s in seqs])), 3),
        "H_first": round(hf, 4), "H_last": round(hl, 4),
        "diff_raw": round(diff, 4), "diff_mm": round(hf_mm - hl_mm, 4),
        "ci95": [round(lo, 4), round(hi, 4)],
        "top3_first_share": round(100.0 * top3_f, 2),
        "top3_last_share": round(100.0 * top3_l, 2),
        "aijau_first_share": round(100.0 * voc_pref, 2),
        "top5_first": [(k, v) for k, v in cf.most_common(5)],
        "top5_last": [(k, v) for k, v in cl.most_common(5)],
    }

def stem_affix_productivity(seqs, n_null=1000, seed=42):
    """
    Compute Prefix-Stem Productivity (sharing right-hand stem w[1:] of len>=2 with >=2 prefixes)
    and Suffix-Stem Productivity (sharing left-hand stem w[:-1] of len>=2 with >=2 suffixes),
    tested against 1,000x length-stratified slot-permutation nulls.
    """
    w3 = [s for s in seqs if len(s) >= 3]
    if len(w3) < 10:
        return {"n_l3": len(w3)}

    def calc(words):
        rstems = defaultdict(set)
        lstems = defaultdict(set)
        for w in words:
            rstems[w[1:]].add(w[0])
            lstems[w[:-1]].add(w[-1])
        n_pref = sum(1 for w in words if len(rstems[w[1:]]) >= 2)
        n_suff = sum(1 for w in words if len(lstems[w[:-1]]) >= 2)
        n_rstem_prod = sum(1 for st, ps in rstems.items() if len(ps) >= 2)
        n_lstem_prod = sum(1 for st, ss in lstems.items() if len(ss) >= 2)
        return n_pref / len(words), n_suff / len(words), n_pref, n_suff, n_rstem_prod, n_lstem_prod

    obs_p, obs_s, np_cnt, ns_cnt, nr_st, nl_st = calc(w3)
    obs_asym = obs_p - obs_s

    # Length-stratified slot permutation null
    by_len = defaultdict(list)
    for w in w3:
        by_len[len(w)].append(w)
    rng = random.Random(seed)
    null_p, null_s, null_asym = [], [], []
    for _ in range(n_null):
        synth = []
        for L, grp in by_len.items():
            cols = [[w[i] for w in grp] for i in range(L)]
            for c in cols:
                rng.shuffle(c)
            for j in range(len(grp)):
                synth.append(tuple(cols[i][j] for i in range(L)))
        # deduplicate? keep exact length-matched multiset (or set) -> evaluate on unique
        uniq_s = list(set(synth))
        if not uniq_s: continue
        p0, s0, _, _, _, _ = calc(uniq_s)
        null_p.append(p0); null_s.append(s0); null_asym.append(p0 - s0)

    def z_p(obs, arr):
        mu = float(np.mean(arr)); sd = float(np.std(arr))
        z = (obs - mu) / sd if sd > 1e-12 else 0.0
        p_hi = (1 + sum(1 for x in arr if x >= obs)) / (len(arr) + 1)
        p_lo = (1 + sum(1 for x in arr if x <= obs)) / (len(arr) + 1)
        return round(mu, 4), round(z, 2), round(min(p_hi, p_lo), 4), round(p_hi, 4)

    mp, zp, _, pp = z_p(obs_p, null_p)
    ms, zs, _, ps = z_p(obs_s, null_s)
    ma, za, pa2, pa_hi = z_p(obs_asym, null_asym)
    return {
        "n_l3": len(w3),
        "pref_prod": round(obs_p, 4), "pref_words": np_cnt, "pref_stems": nr_st,
        "pref_null": mp, "pref_z": zp, "pref_p": pp,
        "suff_prod": round(obs_s, 4), "suff_words": ns_cnt, "suff_stems": nl_st,
        "suff_null": ms, "suff_z": zs, "suff_p": ps,
        "asym_P_minus_S": round(obs_asym, 4), "asym_null": ma, "asym_z": za, "asym_p_2sided_min": pa2,
    }

def matched_admin_vs_sacred(admin_uniq, sacred_uniq, n_reps=200, seed=42):
    """Subsample LA_Admin 200x to exact N and exact word-length histogram of LA_Sacred."""
    rng = random.Random(seed)
    sac_lens = Counter(len(w) for w in sacred_uniq)
    adm_by_len = defaultdict(list)
    for w in admin_uniq:
        adm_by_len[len(w)].append(w)
    # Match achievable histogram (cap at available admin count per length)
    target_hist = {L: min(c, len(adm_by_len[L])) for L, c in sac_lens.items() if len(adm_by_len[L]) > 0}
    sac_by_len = defaultdict(list)
    for w in sacred_uniq:
        sac_by_len[len(w)].append(w)
    adm_diffs, sac_diffs = [], []
    adm_aij, sac_aij = [], []
    for _ in range(n_reps):
        a_samp, s_samp = [], []
        for L, k in target_hist.items():
            a_samp.extend(rng.sample(adm_by_len[L], k))
            s_samp.extend(rng.sample(sac_by_len[L], k))
        adm_diffs.append(pos_entropy(a_samp, 0) - pos_entropy(a_samp, -1))
        sac_diffs.append(pos_entropy(s_samp, 0) - pos_entropy(s_samp, -1))
        adm_aij.append(sum(1 for w in a_samp if w[0] in ("a", "i", "ja", "u")) / len(a_samp))
        sac_aij.append(sum(1 for w in s_samp if w[0] in ("a", "i", "ja", "u")) / len(s_samp))
    n_tot = sum(target_hist.values())
    gap = [s - a for s, a in zip(sac_diffs, adm_diffs)]
    return {
        "matched_N": n_tot,
        "length_hist": dict(sorted(target_hist.items())),
        "sacred_diff_mean": round(float(np.mean(sac_diffs)), 4),
        "sacred_diff_sd": round(float(np.std(sac_diffs)), 4),
        "admin_diff_mean": round(float(np.mean(adm_diffs)), 4),
        "admin_diff_sd": round(float(np.std(adm_diffs)), 4),
        "gap_mean": round(float(np.mean(gap)), 4),
        "gap_sd": round(float(np.std(gap)), 4),
        "p_sacred_lt_admin": round((1 + sum(1 for g in gap if g >= 0)) / (n_reps + 1), 4),
        "sacred_aijau_pct": round(100.0 * float(np.mean(sac_aij)), 2),
        "admin_aijau_pct": round(100.0 * float(np.mean(adm_aij)), 2),
    }

def libation_stem_cluster(word_tuple):
    """Deterministic stem-based grouping of canonical Minoan Libation Formula lexemes."""
    w = "-".join(word_tuple)
    if re.search(r"ta-i-.*wa-ja", w) or re.search(r"ta-i-\*301", w) or w in ("a-ta-i-jo-wa-ja", "ja-ta-i-jo-wa-ja", "a-ta-i-*301-wa-ja", "ja-ta-i-*301-wa-ja", "a-ta-i-*301-de-ka"):
        return "SLOT_ATAIWAJA"
    if "sa-sa-ra" in w:
        return "SLOT_SASARAME"
    if "na-ka-na" in w or "na-ru-ka-na" in w:
        return "SLOT_UNAKANASI"
    if "pi-na-m" in w:
        return "SLOT_IPINAMA"
    if "si-ru-t" in w:
        return "SLOT_SIRUTE"
    if "di-ki-t" in w:
        return "SLOT_DIKTE"
    if "u-ti-nu" in w or "u-ti-no" in w:
        return "SLOT_UTINU"
    return None

def eval_libation_dag(sacred_inscr, n_perm=1000, seed=42):
    """
    Evaluate cross-sanctuary Libation Formula directed word-order DAG:
    1) Leave-one-sanctuary-out (LOSO) ordered-pair accuracy on deterministic formula stem classes.
    2) Raw exact word-pair LOSO accuracy (no clustering).
    Both tested against 1,000x within-inscription word-order shuffles.
    """
    # Filter inscriptions with >=2 formula stem slots
    slot_inscr = []
    for name, site, sup, ws in sacred_inscr:
        slots = [libation_stem_cluster(w) for w in ws]
        slots = [s for s in slots if s is not None]
        # deduplicate consecutive identical if any
        if len(set(slots)) >= 2:
            slot_inscr.append((name, site, slots))

    def ordered_pairs(inscr_list):
        c = Counter()
        for _, _, seq in inscr_list:
            for i in range(len(seq)):
                for j in range(i + 1, len(seq)):
                    if seq[i] != seq[j]:
                        c[(seq[i], seq[j])] += 1
        return c

    # LOSO evaluation on sanctuary sites
    def loso_acc(inscr_list):
        sites = sorted(set(s for _, s, _ in inscr_list))
        correct, total = 0, 0
        for held_site in sites:
            tr = [x for x in inscr_list if x[1] != held_site]
            te = [x for x in inscr_list if x[1] == held_site]
            tr_c = ordered_pairs(tr)
            te_c = ordered_pairs(te)
            for (a, b), cnt in te_c.items():
                fwd = tr_c.get((a, b), 0)
                rev = tr_c.get((b, a), 0)
                if fwd + rev == 0:
                    continue
                if fwd > rev:
                    correct += cnt; total += cnt
                elif rev > fwd:
                    total += cnt
        return correct, total

    obs_c, obs_t = loso_acc(slot_inscr)
    obs_acc = obs_c / obs_t if obs_t else 0.0
    rng = random.Random(seed)
    null_accs = []
    for _ in range(n_perm):
        shuf = []
        for nm, st, seq in slot_inscr:
            s2 = list(seq); rng.shuffle(s2)
            shuf.append((nm, st, s2))
        nc, nt = loso_acc(shuf)
        null_accs.append(nc / nt if nt else 0.5)
    mu = float(np.mean(null_accs)); sd = float(np.std(null_accs))
    z = (obs_acc - mu) / sd if sd > 1e-12 else 0.0
    p = (1 + sum(1 for x in null_accs if x >= obs_acc)) / (n_perm + 1)

    # Full-corpus pairwise directed matrix & DAG topological order
    all_pairs = ordered_pairs(slot_inscr)
    nodes = sorted(set(s for _, _, seq in slot_inscr for s in seq))
    directed_edges = []
    for i in range(len(nodes)):
        for j in range(i + 1, len(nodes)):
            a, b = nodes[i], nodes[j]
            f, r = all_pairs.get((a, b), 0), all_pairs.get((b, a), 0)
            if f + r > 0:
                if f >= r:
                    directed_edges.append({"src": a, "dst": b, "fwd": f, "rev": r, "purity": round(100.0 * f / (f + r), 1)})
                else:
                    directed_edges.append({"src": b, "dst": a, "fwd": r, "rev": f, "purity": round(100.0 * r / (f + r), 1)})
    # Compute mean normalized position of each slot
    slot_pos = defaultdict(list)
    for _, _, seq in slot_inscr:
        L = len(seq)
        for idx, s in enumerate(seq):
            slot_pos[s].append(idx / max(1, L - 1))
    slot_order = sorted(nodes, key=lambda s: float(np.mean(slot_pos[s])))

    # Also raw exact-word LOSO (zero clustering!)
    raw_inscr = [(nm, st, ["-".join(w) for w in ws]) for nm, st, _, ws in sacred_inscr if len(ws) >= 2]
    rc, rt = loso_acc(raw_inscr)
    raw_acc = rc / rt if rt else 0.0
    raw_nulls = []
    for _ in range(n_perm):
        shuf = []
        for nm, st, seq in raw_inscr:
            s2 = list(seq); rng.shuffle(s2)
            shuf.append((nm, st, s2))
        nc, nt = loso_acc(shuf)
        raw_nulls.append(nc / nt if nt else 0.5)
    rmu, rsd = float(np.mean(raw_nulls)), float(np.std(raw_nulls))
    rz = (raw_acc - rmu) / rsd if rsd > 1e-12 else 0.0
    rp = (1 + sum(1 for x in raw_nulls if x >= raw_acc)) / (n_perm + 1)

    return {
        "n_formula_inscr": len(slot_inscr),
        "n_sanctuaries": len(set(s for _, s, _ in slot_inscr)),
        "sanctuaries": sorted(set(s for _, s, _ in slot_inscr)),
        "slot_order": [(s, round(float(np.mean(slot_pos[s])), 3), len(slot_pos[s])) for s in slot_order],
        "loso_stem_correct": obs_c, "loso_stem_total": obs_t,
        "loso_stem_acc": round(100.0 * obs_acc, 2),
        "loso_stem_null": round(100.0 * mu, 2), "loso_stem_z": round(z, 2), "loso_stem_p": round(p, 4),
        "directed_edges": sorted(directed_edges, key=lambda e: -(e["fwd"] + e["rev"])),
        "raw_loso_correct": rc, "raw_loso_total": rt,
        "raw_loso_acc": round(100.0 * raw_acc, 2),
        "raw_loso_null": round(100.0 * rmu, 2), "raw_loso_z": round(rz, 2), "raw_loso_p": round(rp, 4),
    }

def transfer_referee(src_words, tgt_words, n_perm=500, alpha_dir=5.0, seed=42):
    """
    Zero-overlap, bilaterally active V_active transfer referee with 500x random
    sign-bijection permutation null and proper Dirichlet backoff to unigram pu
    (eliminating rare-sign uniform-smoothing artifacts under random permutations).
    Evaluates H_uni (unigram cross-entropy) and i1_gain_bi (word-internal bigram gain
    over unigram at positions i >= 1), vectorized for speed.
    """
    src_set = set(src_words)
    tgt_raw = sorted(set(tgt_words))
    overlap = len(src_set & set(tgt_raw))
    tgt_clean = [w for w in tgt_raw if w not in src_set]

    c_src = Counter(s for w in src_set for s in w)
    c_tgt = Counter(s for w in tgt_clean for s in w)
    v_act = sorted(s for s in set(c_src) & set(c_tgt) if c_src[s] >= 2 and c_tgt[s] >= 1)
    v_set = set(v_act)
    V = len(v_act)
    if V < 10:
        return {"status": "too_small", "V_act": V}

    src_f = [w for w in src_set if all(s in v_set for s in w)]
    tgt_f = [w for w in tgt_clean if all(s in v_set for s in w)]
    if len(src_f) < 15 or len(tgt_f) < 15:
        return {"status": "too_small", "V_act": V, "n_src": len(src_f), "n_tgt": len(tgt_f)}

    idx_map = {s: i for i, s in enumerate(v_act)}
    uni = np.zeros(V, dtype=float)
    bi = np.zeros((V, V), dtype=float)
    for w in src_f:
        wi = [idx_map[s] for s in w]
        for i, x in enumerate(wi):
            uni[x] += 1.0
            if i >= 1:
                bi[wi[i - 1], x] += 1.0
    pu = (uni + 0.5) / (uni.sum() + 0.5 * V)
    # Dirichlet backoff to pu: when row sum rs is small, pb backs off cleanly to pu (never uniform 1/V!)
    pb = np.zeros((V, V), dtype=float)
    for r in range(V):
        rs = bi[r].sum()
        pb[r] = (bi[r] + alpha_dir * pu) / (rs + alpha_dir)
    log_pu = -np.log2(pu)
    log_pb = -np.log2(pb)

    t_uni = np.zeros(V, dtype=float)
    t_i1_uni = np.zeros(V, dtype=float)
    t_i1_bi = np.zeros((V, V), dtype=float)
    for w in tgt_f:
        wi = [idx_map[s] for s in w]
        for i, x in enumerate(wi):
            t_uni[x] += 1.0
            if i >= 1:
                t_i1_uni[x] += 1.0
                t_i1_bi[wi[i - 1], x] += 1.0
    N_tok = float(t_uni.sum())
    N_i1 = float(t_i1_uni.sum())

    def score_perm(perm):
        p = np.asarray(perm)
        hu = float(np.dot(t_uni, log_pu[p])) / N_tok
        hi1_u = float(np.dot(t_i1_uni, log_pu[p])) / N_i1
        hi1_b = float(np.sum(t_i1_bi * log_pb[p][:, p])) / N_i1
        return hu, hi1_u - hi1_b

    id_p = list(range(V))
    obs_hu, obs_bi = score_perm(id_p)

    rng = random.Random(seed)
    null_hu, null_bi = [], []
    for _ in range(n_perm):
        pm = list(id_p); rng.shuffle(pm)
        hu, bg = score_perm(pm)
        null_hu.append(hu); null_bi.append(bg)

    hu_mu, hu_sd = float(np.mean(null_hu)), float(np.std(null_hu))
    hu_z = (hu_mu - obs_hu) / hu_sd if hu_sd > 1e-12 else 0.0
    hu_p = (1 + sum(1 for x in null_hu if x <= obs_hu)) / (n_perm + 1)
    bi_mu, bi_sd = float(np.mean(null_bi)), float(np.std(null_bi))
    bi_z = (obs_bi - bi_mu) / bi_sd if bi_sd > 1e-12 else 0.0
    bi_p = (1 + sum(1 for x in null_bi if x >= obs_bi)) / (n_perm + 1)

    return {
        "status": "ok", "V_act": V, "n_src": len(src_f), "n_tgt": len(tgt_f), "overlap_stripped": overlap,
        "H_uni": round(obs_hu, 4), "H_uni_null": round(hu_mu, 4), "H_uni_z": round(hu_z, 2), "H_uni_p": round(hu_p, 4),
        "i1_gain_bi": round(obs_bi, 4), "i1_null": round(bi_mu, 4), "i1_z": round(bi_z, 2), "i1_p": round(bi_p, 4),
    }

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--download", action="store_true")
    ap.add_argument("--data-dir", default=".local-data")
    ap.add_argument("--out-dir", default=".local-data/work")
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    hashes = ensure_data(args.data_dir, download=args.download)

    # 1. Load Linear A stratified by support
    la_data = load_js_map(os.path.join(args.data_dir, "LinearAInscriptions.js"))
    sacred_sups = {"Stone vessel", "Stone object", "Metal object", "Architecture", "ivory object"}
    admin_sups = {"Tablet", "Roundel", "Nodule", "Lames (short thin tablet)", "Sealing", "3-sided bar", "4-sided bar"}

    la_sac_toks, la_adm_toks, la_clay_toks = [], [], []
    la_sac_inscr = []
    for name, obj in la_data:
        sup = obj.get("support", "")
        site = obj.get("site", "Unknown")
        ws = [parse_la_word(tw, allow_star=True) for tw in obj.get("transliteratedWords", [])]
        ws = [w for w in ws if w]
        if sup in sacred_sups:
            la_sac_toks.extend(ws)
            if ws:
                la_sac_inscr.append((name, site, sup, ws))
        elif sup in admin_sups:
            la_adm_toks.extend(ws)
        elif sup == "Clay vessel":
            la_clay_toks.extend(ws)

    la_sac_uniq = sorted(set(la_sac_toks))
    la_adm_uniq = sorted(set(la_adm_toks))
    la_clay_uniq = sorted(set(la_clay_toks))
    # Pure alphabetic (no *301) for cross-script transfer
    la_sac_pure = sorted(set(w for w in la_sac_uniq if all(not s.startswith("*") for s in w)))
    la_adm_pure = sorted(set(w for w in la_adm_uniq if all(not s.startswith("*") for s in w)))
    la_clay_pure = sorted(set(w for w in la_clay_uniq if all(not s.startswith("*") for s in w)))

    # 2. Load Phaistos Disc (pure raw sign numbers!)
    pd_obj = json.load(open(os.path.join(args.data_dir, "phaistos_disc.json"), encoding="utf-8"))
    pd_toks = []
    for side in ("side_A", "side_B"):
        for g in pd_obj["transcription"][side]:
            sgns = [f"PD{int(x):02d}" for x in g["signs"]]
            if len(sgns) >= 2:
                pd_toks.append(tuple(sgns))
    pd_uniq = sorted(set(pd_toks))

    # 3. Load Cretan Hieroglyphic (Seals vs Archives, pure raw sign numbers)
    ch_obj = json.load(open(os.path.join(args.data_dir, "ch_inscriptions.json"), encoding="utf-8"))
    ch_seals, ch_arch = [], []
    ch_list = ch_obj.get("inscriptions", ch_obj) if isinstance(ch_obj, dict) else ch_obj
    for rec in ch_list:
        if not isinstance(rec, dict): continue
        cat = (rec.get("support") or rec.get("category") or rec.get("object_type") or "").lower()
        is_seal = any(k in cat for k in ("seal", "prism", "signet", "cylinder", "stamp"))
        # parse sign groups
        raw_t = rec.get("signs") or rec.get("transcription") or rec.get("text") or ""
        if isinstance(raw_t, list):
            raw_t = " ".join(str(x) for x in raw_t)
        # split into words on spaces / | / ,
        for grp in re.split(r"[\s|,/]+", str(raw_t)):
            sgns = re.findall(r"\d{3}", grp)
            if len(sgns) >= 2:
                if is_seal: ch_seals.append(tuple(sgns))
                else: ch_arch.append(tuple(sgns))
    ch_seals_u = sorted(set(ch_seals))
    ch_arch_u = sorted(set(ch_arch))

    # 4. Load Linear B stratified: Religious Offering Series (Kn Fp/Fs/Gg/Ga/Oa & Py Fr/Tn/Un) vs Common vs Proper
    lb_data = load_js_map(os.path.join(args.data_dir, "LinearBInscriptions.js"))
    lb_lex = load_js_map(os.path.join(args.data_dir, "lb_lexicon.js"))
    lex_cat = {}
    for _, v in lb_lex:
        tx = (v.get("transcription") or "").strip().lower()
        if not tx: continue
        tr = (v.get("translation") or "").strip().lower()
        gr = (v.get("greek") or "").strip()
        if any(w in tr for w in ["personal name", "man's name", "woman's name", "anthroponym", "place name", "toponym", "ethnonym"]):
            lex_cat[tx] = "PROPER"
        elif any(w in tr for w in ["god", "deity", "divinity", "theonym", "month", "offering", "sanctuary", "shrine", "priest"]):
            lex_cat[tx] = "RELIGIOUS"
        elif tr or gr:
            lex_cat[tx] = "COMMON"

    lb_rel_toks, lb_kn_all, lb_py_all, lb_com, lb_prop = [], [], [], [], []
    REL_SERIES = ("KN Fp", "KN Fs", "KN Gg", "KN M ", "KN Oa", "KN Od", "PY Fr", "PY Tn", "PY Es")
    for name, obj in lb_data:
        site = obj.get("site", "")
        is_rel_tab = any(name.startswith(p) for p in REL_SERIES)
        for tw in obj.get("transliteratedWords", []):
            w = parse_lb_word(tw)
            if not w: continue
            wstr = "-".join(w)
            cat = lex_cat.get(wstr, "")
            if is_rel_tab or cat == "RELIGIOUS":
                lb_rel_toks.append(w)
            if site == "Knossos": lb_kn_all.append(w)
            elif site == "Pylos": lb_py_all.append(w)
            if cat == "COMMON": lb_com.append(w)
            elif cat == "PROPER": lb_prop.append(w)

    lb_rel_u = sorted(set(lb_rel_toks))
    lb_com_u = sorted(set(lb_com))
    lb_prop_u = sorted(set(lb_prop))
    lb_kn_u = sorted(set(lb_kn_all))
    lb_py_u = sorted(set(lb_py_all))
    heb_cv = load_hebrew_cv(os.path.join(args.data_dir, "ud_hebrew.conllu"))

    # === EXP 2A: MORPHOLOGY & PREFIX-VS-SUFFIX PRODUCTIVITY ===
    print("=== EXP 2A: Genre Boundary Morphology & Prefix-vs-Suffix Productivity ===")
    corpora = [
        ("LA_Sacred", la_sac_uniq),
        ("LA_ClayVessel", la_clay_uniq),
        ("LA_Admin", la_adm_uniq),
        ("Phaistos_Disc", pd_uniq),
        ("LB_Religious", lb_rel_u),
        ("LB_Common", lb_com_u),
        ("LB_Proper", lb_prop_u),
        ("CH_Seals", ch_seals_u),
        ("CH_Archives", ch_arch_u),
    ]
    exp2a = {}
    for lbl, seqs in corpora:
        if len(seqs) < 20: continue
        prof = bootstrap_profile(seqs, n_boot=1000, seed=42)
        prod = stem_affix_productivity(seqs, n_null=1000, seed=42)
        exp2a[lbl] = {"profile": prof, "productivity": prod}
        print(f"  {lbl:14s}: N={prof['N']:4d}, L={prof['mean_len']:.2f}, H(F)-H(L)={prof['diff_raw']:+.3f} {prof['ci95']} (MM {prof['diff_mm']:+.3f}), "
              f"Top3F={prof['top3_first_share']:4.1f}%/L={prof['top3_last_share']:4.1f}%, "
              f"Pref={prod.get('pref_prod',0):.3f}(Z={prod.get('pref_z',0):+.1f}) Suff={prod.get('suff_prod',0):.3f}(Z={prod.get('suff_z',0):+.1f}) "
              f"Asym={prod.get('asym_P_minus_S',0):+.3f}(Z={prod.get('asym_z',0):+.1f})")

    # Exact N + Length-Histogram matched LA_Admin vs LA_Sacred
    matched_res = matched_admin_vs_sacred(la_adm_uniq, la_sac_uniq, n_reps=200, seed=42)
    print(f"\n  Matched N+Length (N={matched_res['matched_N']}): LA_Sacred={matched_res['sacred_diff_mean']:+.4f}±{matched_res['sacred_diff_sd']:.4f} "
          f"vs LA_Admin={matched_res['admin_diff_mean']:+.4f}±{matched_res['admin_diff_sd']:.4f}, "
          f"gap={matched_res['gap_mean']:+.4f} (p={matched_res['p_sacred_lt_admin']}); "
          f"{{a,i,ja,u}}-initial: Sacred {matched_res['sacred_aijau_pct']}% vs Admin {matched_res['admin_aijau_pct']}%")

    # === EXP 2B: CROSS-SANCTUARY LIBATION FORMULA DAG ===
    print("\n=== EXP 2B: Cross-Sanctuary Minoan Libation Formula DAG ===")
    exp2b = eval_libation_dag(la_sac_inscr, n_perm=1000, seed=42)
    print(f"  Formula inscr={exp2b['n_formula_inscr']} across {exp2b['n_sanctuaries']} sanctuaries: {exp2b['sanctuaries']}")
    print(f"  Canonical slot order: {exp2b['slot_order']}")
    print(f"  LOSO stem-cluster acc: {exp2b['loso_stem_correct']}/{exp2b['loso_stem_total']} = {exp2b['loso_stem_acc']}% (null {exp2b['loso_stem_null']}%, Z={exp2b['loso_stem_z']:+.2f}σ, p={exp2b['loso_stem_p']})")
    print(f"  LOSO raw exact-word acc: {exp2b['raw_loso_correct']}/{exp2b['raw_loso_total']} = {exp2b['raw_loso_acc']}% (null {exp2b['raw_loso_null']}%, Z={exp2b['raw_loso_z']:+.2f}σ, p={exp2b['raw_loso_p']})")
    print("  Top directed edges:", exp2b["directed_edges"][:8])

    # === EXP 2C: SACRED vs ADMIN PHONOTACTIC CONTINUITY REFEREE ===
    print("\n=== EXP 2C: Linear A Sacred vs Admin Continuity Referee (Zero-Overlap, 500x Bijection) ===")
    rng = random.Random(42)
    # Exact-N downsampled positive control: LB_Kn(n=len(la_adm_pure)) -> LB_Py(n=len(la_sac_pure))
    ds_hu_z, ds_bi_z, ds_bi_val = [], [], []
    for rep in range(10):
        r_rep = random.Random(100 + rep)
        src_s = r_rep.sample(lb_kn_u, min(len(lb_kn_u), len(la_adm_pure)))
        tgt_s = r_rep.sample(lb_py_u, min(len(lb_py_u), len(la_sac_pure)))
        res = transfer_referee(src_s, tgt_s, n_perm=200, seed=200 + rep)
        if res.get("status") == "ok":
            ds_hu_z.append(res["H_uni_z"]); ds_bi_z.append(res["i1_z"]); ds_bi_val.append(res["i1_gain_bi"])

    pairs_2c = [
        ("POS_CTRL_Full: LB_Kn -> LB_Py", lb_kn_u, lb_py_u),
        ("LA_Admin -> LA_Sacred", la_adm_pure, la_sac_pure),
        ("LA_Sacred -> LA_Admin", la_sac_pure, la_adm_pure),
        ("LA_Admin -> LA_ClayVessel", la_adm_pure, la_clay_pure),
        ("NEG_LB_Common -> LA_Sacred", lb_com_u, la_sac_pure),
        ("NEG_LB_Proper -> LA_Sacred", lb_prop_u, la_sac_pure),
        ("NEG_LB_Religious -> LA_Sacred", lb_rel_u, la_sac_pure),
        ("NEG_Hebrew_CV -> LA_Sacred", heb_cv, la_sac_pure),
    ]
    exp2c = {}
    for lbl, src, tgt in pairs_2c:
        res = transfer_referee(src, tgt, n_perm=500, seed=42)
        exp2c[lbl] = res
        if res.get("status") == "ok":
            print(f"  {lbl:32s}: V={res['V_act']:2d} ({res['n_src']:4d}->{res['n_tgt']:3d}, ov={res['overlap_stripped']:2d}) | "
                  f"H_uni={res['H_uni']:.3f} (Z={res['H_uni_z']:+.2f}σ, p={res['H_uni_p']:.3f}) | "
                  f"i1_bi={res['i1_gain_bi']:+.4f} (Z={res['i1_z']:+.2f}σ, p={res['i1_p']:.3f})")
        else:
            print(f"  {lbl:32s}: {res}")
    exp2c["POS_CTRL_MatchedN_10reps: LB_Kn(admN) -> LB_Py(sacN)"] = {
        "n_reps": len(ds_bi_z),
        "H_uni_z_mean": round(float(np.mean(ds_hu_z)), 2), "H_uni_z_sd": round(float(np.std(ds_hu_z)), 2),
        "i1_gain_bi_mean": round(float(np.mean(ds_bi_val)), 4),
        "i1_z_mean": round(float(np.mean(ds_bi_z)), 2), "i1_z_sd": round(float(np.std(ds_bi_z)), 2),
        "power_p05": round(100.0 * sum(1 for z in ds_bi_z if z >= 1.96) / max(1, len(ds_bi_z)), 1),
    }
    print("  POS_CTRL Matched-N (10 reps):", exp2c["POS_CTRL_MatchedN_10reps: LB_Kn(admN) -> LB_Py(sacN)"])

    # Save JSON & CSV
    out = {
        "data_hashes": hashes,
        "exp2a_genre_morphology": exp2a,
        "exp2a_matched_admin_vs_sacred": matched_res,
        "exp2b_libation_dag": exp2b,
        "exp2c_continuity_referee": exp2c,
    }
    json_path = os.path.join(args.out_dir, "linear_a_sacred_vs_admin_results.json")
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, ensure_ascii=False)

    csv_path = os.path.join(args.out_dir, "linear_a_sacred_vs_admin_summary.csv")
    with open(csv_path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["corpus", "N_uniq", "mean_len", "H_first", "H_last", "diff_raw", "diff_mm", "ci95_lo", "ci95_hi", "top3_F_pct", "top3_L_pct", "pref_prod", "pref_z", "suff_prod", "suff_z", "asym_P_minus_S", "asym_z"])
        for lbl, d in exp2a.items():
            p, pr = d["profile"], d["productivity"]
            w.writerow([lbl, p["N"], p["mean_len"], p["H_first"], p["H_last"], p["diff_raw"], p["diff_mm"], p["ci95"][0], p["ci95"][1], p["top3_first_share"], p["top3_last_share"], pr.get("pref_prod",""), pr.get("pref_z",""), pr.get("suff_prod",""), pr.get("suff_z",""), pr.get("asym_P_minus_S",""), pr.get("asym_z","")])

    # === FIGURE 2 (3-panel) ===
    fig, axes = plt.subplots(1, 3, figsize=(15.6, 4.9))

    # Panel A: H(FIRST) - H(LAST) across Bronze Age Aegean genres + Phaistos Disc
    ax = axes[0]
    order_a = [
        ("Phaistos_Disc", "Phaistos Disc\n(55 uniq, raw)", "#9467bd"),
        ("LA_ClayVessel", "Linear A Clay Vessels\n(55 uniq, Zb/Zc)", "#e377c2"),
        ("LA_Sacred", "Linear A Sacred\n(129 uniq, Za/Zf)", "#d62728"),
        ("LA_Admin", "Linear A Admin\n(663 uniq, HT/KH)", "#ff9896"),
        ("CH_Seals", "Cretan Hiero Seals", "#8c564b"),
        ("LB_Common", "Linear B Common\n(Mycenaean Grk)", "#6baed6"),
        ("LB_Religious", "Linear B Religious\n(Offerings/Theonyms)", "#3182bd"),
        ("LB_Proper", "Linear B Proper\n(Mycenaean Grk)", "#08519c"),
    ]
    order_a = [x for x in order_a if x[0] in exp2a]
    ys = np.arange(len(order_a))
    for i, (k, lbl, col) in enumerate(order_a):
        p = exp2a[k]["profile"]
        d = p["diff_raw"]; lo, hi = p["ci95"]
        ax.barh(i, d, color=col, height=0.64, alpha=0.9)
        ax.errorbar(d, i, xerr=[[d - lo], [hi - d]], fmt="none", ecolor="black", elinewidth=1.1, capsize=2.5)
        tx = d - 0.04 if d < 0 else d + 0.04
        ax.text(hi + 0.05 if d >= 0 else lo - 0.05, i, f"{d:+.2f}", va="center", ha="left" if d >= 0 else "right", fontsize=7.4, fontweight="bold")
    ax.axvline(0, color="black", lw=0.9)
    ax.set_yticks(ys); ax.set_yticklabels([x[1] for x in order_a], fontsize=7.6)
    ax.invert_yaxis()
    ax.set_xlim(-1.65, 1.05)
    ax.set_xlabel("H(FIRST) - H(LAST)  [bits;  - = Prefixing,  + = Suffixing]", fontsize=8.3)
    ax.set_title("A. Minoan Prefixing Reversal in Sacred Prose\n(95% Bootstrap CI; Matched-N/L p=" + f"{matched_res['p_sacred_lt_admin']:.3f})", fontsize=9.0, fontweight="bold")
    ax.grid(axis="x", alpha=0.25)

    # Panel B: Prefix-Stem vs Suffix-Stem Productivity Z-Scores (1,000x Length-Stratified Slot Null)
    ax = axes[1]
    order_b = [
        ("LA_Sacred", "LA Sacred", "#d62728", "o"),
        ("LA_Admin", "LA Admin", "#ff7f0e", "s"),
        ("Phaistos_Disc", "Phaistos Disc", "#9467bd", "D"),
        ("LB_Religious", "LB Religious", "#3182bd", "^"),
        ("LB_Common", "LB Common", "#6baed6", "v"),
        ("LB_Proper", "LB Proper", "#08519c", "P"),
    ]
    order_b = [x for x in order_b if x[0] in exp2a and "pref_z" in exp2a[x[0]]["productivity"]]
    for k, lbl, col, mk in order_b:
        pr = exp2a[k]["productivity"]
        ax.scatter(pr["suff_z"], pr["pref_z"], s=95, color=col, marker=mk, edgecolors="black", linewidth=0.7, zorder=4)
        offsets = {
            "Phaistos_Disc": (-1.5, 2.2),
            "LA_Admin": (-4.8, 1.8),
            "LA_Sacred": (-3.8, -2.8),
            "LB_Proper": (0.8, 0.8),
            "LB_Common": (-4.5, 1.4),
            "LB_Religious": (-3.2, 2.0),
        }
        dx, dy = offsets.get(k, (0.4, 0.4))
        ax.annotate(f"{lbl}\n(P:{pr['pref_z']:+.1f}σ, S:{pr['suff_z']:+.1f}σ)", (pr["suff_z"], pr["pref_z"]),
                    xytext=(pr["suff_z"] + dx, pr["pref_z"] + dy), fontsize=7.0, fontweight="bold", color=col,
                    arrowprops=dict(arrowstyle="-", color=col, lw=0.6, alpha=0.6))
    ax.axhline(0, color="gray", ls=":", lw=0.8); ax.axvline(0, color="gray", ls=":", lw=0.8)
    lim_lo = -2.5
    lim_hi = 18.5
    ax.plot([lim_lo, lim_hi], [lim_lo, lim_hi], color="black", ls="--", lw=0.9, alpha=0.5, label="Prefix = Suffix")
    ax.set_xlim(-2.5, 19.0); ax.set_ylim(-2.5, 16.5)
    ax.set_xlabel("Suffix-Stem Productivity Z (1,000x Slot Null)", fontsize=8.3)
    ax.set_ylabel("Prefix-Stem Productivity Z (1,000x Slot Null)", fontsize=8.3)
    ax.set_title("B. Morphological Affixation Symmetry Phase Space\n(Above Diagonal = Prefixing; Below = Suffixing)", fontsize=9.0, fontweight="bold")
    ax.legend(frameon=False, fontsize=7.6, loc="lower right")
    ax.grid(alpha=0.25)

    # Panel C: Sacred <-> Admin Phonotactic Continuity Referee (H_uni Z & i1_bi Z) + Libation DAG callout
    ax = axes[2]
    c_keys = [
        ("POS_CTRL_Full: LB_Kn -> LB_Py", "POS: LB\nKn->Py", "#08519c"),
        ("LA_Admin -> LA_Sacred", "LA Admin\n->Sacred", "#d62728"),
        ("LA_Sacred -> LA_Admin", "LA Sacred\n->Admin", "#e6550d"),
        ("LA_Admin -> LA_ClayVessel", "LA Admin\n->ClayV", "#e377c2"),
        ("NEG_LB_Common -> LA_Sacred", "NEG: LB\nCom->Sac", "#9ecae1"),
        ("NEG_LB_Proper -> LA_Sacred", "NEG: LB\nProp->Sac", "#6baed6"),
        ("NEG_Hebrew_CV -> LA_Sacred", "NEG: Heb\nCV->Sac", "#7f7f7f"),
    ]
    c_keys = [x for x in c_keys if exp2c.get(x[0], {}).get("status") == "ok"]
    xc = np.arange(len(c_keys))
    w = 0.36
    z_u = [exp2c[k]["H_uni_z"] for k, *_ in c_keys]
    z_b = [exp2c[k]["i1_z"] for k, *_ in c_keys]
    ax.bar(xc - w/2, z_u, w, color="#fdae6b", edgecolor="black", lw=0.5, label="Unigram H_uni Z")
    ax.bar(xc + w/2, z_b, w, color="#d62728", edgecolor="black", lw=0.5, label="Internal Bigram i1_bi Z")
    ax.axhline(0, color="black", lw=0.8)
    ax.axhline(1.96, color="gray", ls="--", lw=0.9, label="p=0.025 (1.96σ)")
    for i in range(len(c_keys)):
        ax.text(xc[i] + w/2, z_b[i] + (0.18 if z_b[i] >= 0 else -0.45), f"{z_b[i]:+.1f}σ", ha="center", va="bottom" if z_b[i] >= 0 else "top", fontsize=7.0, fontweight="bold")
    ax.set_xticks(xc); ax.set_xticklabels([x[1] for x in c_keys], fontsize=7.1)
    ax.set_ylim(min(-2.2, min(z_b) - 1.5), max(z_b) + 2.5)
    ax.set_ylabel("500x Random Bijection Z-Score (Zero-Overlap)", fontsize=8.3)
    ax.set_title(f"C. Sacred vs Admin Continuity & Libation DAG\n(LOSO Formula DAG: {exp2b['loso_stem_acc']:.1f}%, Z={exp2b['loso_stem_z']:+.1f}σ)", fontsize=9.0, fontweight="bold")
    ax.legend(frameon=False, fontsize=7.3, loc="upper right")
    ax.grid(axis="y", alpha=0.25)

    plt.tight_layout()
    fig_path = os.path.join(args.out_dir, "fig2_linear_a_sacred_vs_admin_phaistos.png")
    plt.savefig(fig_path, dpi=180)
    plt.close()
    print(f"\nSaved {json_path}, {csv_path}, {fig_path}")

if __name__ == "__main__":
    main()
