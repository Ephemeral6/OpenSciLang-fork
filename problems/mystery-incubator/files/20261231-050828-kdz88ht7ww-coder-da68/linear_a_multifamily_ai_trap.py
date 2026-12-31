#!/usr/bin/env python3
"""
Experiment 2: Linear A Multi-Family Bronze Age Syllabic Phonotactic Referee
& Unsupervised AI Decipherment Overfitting ("Look-Elsewhere") Trap
===========================================================================
1. Proper cuneiform CV1-V1C syllabic normalization (collapsing plene/closed-syllable
   vowel doubling in Old Assyrian, Old Babylonian, Hittite, Sumerian).
2. Strictly active shared-vocabulary evaluation (eliminating zero-count smoothing bias).
3. Test 2A: Fixed-phonetic-value 500x bijection permutation referee across 6 language families
   (with same-language, cross-script, and cross-family positive & negative controls).
4. Test 2B: Unsupervised AI bijection optimizer (SA + 2-opt on 60% train -> 40% strictly
   held-out unseen words) quantifying in-sample hallucination vs held-out generalization
   across true positives, known unrelated pairs, 10x shuffled FakeLinearA nulls, and real Linear A.
"""
import collections, json, math, os, random, re, unicodedata
import numpy as np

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

def get_linear_words(data, umap, lo, hi, sh_set):
    out = []
    for name, obj in data:
        site = obj.get("site", "")
        for w in obj.get("words", []):
            ws = w.strip()
            chs = [c for c in ws if lo <= ord(c) <= hi]
            if len(chs) >= 2 and len(chs) == len(ws) and all(c in umap and umap[c] in sh_set for c in chs):
                out.append((site, tuple(umap[c] for c in chs)))
    return out

def normalize_cuneiform_word(tok: str) -> str:
    t = unicodedata.normalize("NFD", tok.lower())
    t = "".join(ch for ch in t if unicodedata.category(ch) != "Mn")
    t = re.sub(r"[0-9]+", "", t)
    t = t.replace("sz", "s").replace("sh", "s").replace("kh", "k").replace("ḫ", "k")
    parts = [p for p in t.split("-") if p]
    if not parts:
        return ""
    res = parts[0]
    for p in parts[1:]:
        if res and p and res[-1] in "aeiou" and p[0] == res[-1]:
            res += p[1:]
        elif res and p and res[-1] == p[0]:
            res += p[1:]
        else:
            res += p
    return res

def roman_to_cv_seq(word: str, sh_set: set):
    w = unicodedata.normalize("NFD", word.lower())
    w = "".join(ch for ch in w if unicodedata.category(ch) != "Mn")
    w = w.replace("sz", "s").replace("sh", "s").replace("kh", "k").replace("ch", "k")
    w = w.replace("ph", "p").replace("th", "t").replace("bh", "p").replace("dh", "d").replace("gh", "k")
    w = w.replace("kw", "q").replace("qu", "q").replace("ts", "z")
    w = re.sub(r"[^a-z]+", "", w)
    w = re.sub(r"([aeiou])\1+", r"\1", w)
    cmap = {
        "p": "p", "b": "p", "f": "p", "t": "t", "d": "d",
        "k": "k", "g": "k", "q": "q", "c": "k", "h": "", "x": "k",
        "m": "m", "n": "n", "r": "r", "l": "r", "s": "s", "z": "z",
        "w": "w", "v": "w", "y": "j", "j": "j",
    }
    vmap = {"a": "a", "e": "e", "i": "i", "o": "o", "u": "u"}
    seq = []
    pending_c = ""
    for ch in w:
        if ch in vmap:
            v = vmap[ch]
            if pending_c:
                cand = pending_c + v
                if cand in sh_set: seq.append(cand)
                elif pending_c == "q" and ("k" + v) in sh_set: seq.append("k" + v)
                elif pending_c == "z" and ("s" + v) in sh_set: seq.append("s" + v)
                elif pending_c == "d" and ("t" + v) in sh_set: seq.append("t" + v)
                elif pending_c in ("j", "w") and v in sh_set: seq.append(v)
                else: return None
                pending_c = ""
            else:
                if v in sh_set: seq.append(v)
                else: return None
        elif ch in cmap:
            c = cmap[ch]
            if c: pending_c = c
    if len(seq) < 2 or len(seq) > 8:
        return None
    return tuple(seq)

def greek_to_roman(word: str):
    w = unicodedata.normalize("NFD", word.lower())
    w = "".join(ch for ch in w if unicodedata.category(ch) != "Mn")
    gmap = {
        "α": "a", "ε": "e", "η": "e", "ι": "i", "ο": "o", "ω": "o", "υ": "u",
        "π": "p", "β": "p", "φ": "p", "τ": "t", "θ": "t", "δ": "d",
        "κ": "k", "γ": "k", "χ": "k", "μ": "m", "ν": "n", "λ": "r", "ρ": "r",
        "σ": "s", "ς": "s", "ζ": "z", "ξ": "ks", "ψ": "ps",
    }
    out = []
    for ch in w:
        if ch in gmap: out.append(gmap[ch])
        else: return None
    return "".join(out)

def parse_atf(path, sh_set, target_lang="akk"):
    txt = open(path, encoding="utf-8", errors="replace").read()
    tabs = [t for t in re.split(r"(?=^&P\d+)", txt, flags=re.M) if t.startswith("&P")]
    words = []
    for t in tabs:
        ml = re.search(r"^#atf:\s*lang\s+(\S+)", t, re.M)
        if ml and target_lang not in ml.group(1): continue
        for ln in t.splitlines():
            if not re.match(r"^\d+['\"]*\.\s", ln.strip()): continue
            body = re.sub(r"^\d+['\"]*\.\s*", "", ln.strip())
            for tok in body.split():
                if any(ch in tok for ch in "[]{}()<>?#!*/") or re.search(r"[A-Z]", tok) or "-" not in tok:
                    continue
                seq = roman_to_cv_seq(normalize_cuneiform_word(tok), sh_set)
                if seq: words.append(seq)
    return list(dict.fromkeys(words))

def parse_conllu(path, sh_set, mode="roman"):
    words = []
    for ln in open(path, encoding="utf-8", errors="replace"):
        if not ln or not ln[0].isdigit() or "\t" not in ln: continue
        cols = ln.rstrip("\n").split("\t")
        if "-" in cols[0] or "." in cols[0] or cols[3] == "PUNCT": continue
        form = cols[1]
        if mode == "greek":
            rom = greek_to_roman(form)
            if not rom: continue
            seq = roman_to_cv_seq(rom, sh_set)
        elif mode == "hebrew":
            m = re.search(r"Translit=([^|\s]+)", cols[9])
            if not m: continue
            seq = roman_to_cv_seq(m.group(1), sh_set)
        elif mode == "hittite":
            if re.search(r"[A-Z]", form): continue
            norm = normalize_cuneiform_word(form) if "-" in form else form
            seq = roman_to_cv_seq(norm, sh_set)
        else:
            if re.search(r"[0-9\[\]]", form): continue
            seq = roman_to_cv_seq(form, sh_set)
        if seq: words.append(seq)
    return list(dict.fromkeys(words))

def xent_eval_active(train_seqs, test_seqs, vocab):
    V = len(vocab)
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
    h_uni = h_slot = h_bi = 0.0; n = 0
    h_uni1 = h_bi1 = 0.0; n1 = 0
    for seq in test_seqs:
        L = len(seq)
        for i, s in enumerate(seq):
            pu = (uni[s] + 0.5) / (tot + 0.5 * V)
            k3 = "FIRST" if i == 0 else ("LAST" if i == L - 1 else "MID")
            ps = 0.5 * ((s3[k3][s] + 0.5) / (s3t[k3] + 0.5 * V)) + 0.5 * pu
            p1 = "<BOS>" if i == 0 else seq[i - 1]
            pb = 0.5 * ((bi[p1][s] + 0.25) / (bit[p1] + 0.25 * V)) + 0.5 * pu
            h_uni += -math.log2(pu); h_slot += -math.log2(ps); h_bi += -math.log2(pb); n += 1
            if i >= 1:
                h_uni1 += -math.log2(pu); h_bi1 += -math.log2(pb); n1 += 1
    return {
        "H_uni": h_uni / n, "H_bi": h_bi / n,
        "gain_slot": (h_uni - h_slot) / n,
        "gain_bi": (h_uni - h_bi) / n,
        "i1_gain_bi": (h_uni1 - h_bi1) / n1,
        "i1_H_bi": h_bi1 / n1,
    }

def get_active_pair(tr_raw, te_raw, strip_overlap=True):
    tr_cnt = collections.Counter(s for w in tr_raw for s in w)
    te_cnt = collections.Counter(s for w in te_raw for s in w)
    active = sorted(s for s in (set(tr_cnt) & set(te_cnt)) if tr_cnt[s] >= 2)
    aset = set(active)
    tr = [w for w in tr_raw if all(s in aset for s in w)]
    tr_set = set(tr)
    te = [w for w in te_raw if all(s in aset for s in w) and (not strip_overlap or w not in tr_set)]
    return tr, te, active

def run_perm_referee(tr_raw, te_raw, n_perm=500, seed=42, strip_overlap=True):
    tr, te, active = get_active_pair(tr_raw, te_raw, strip_overlap=strip_overlap)
    real = xent_eval_active(tr, te, active)
    rng = random.Random(seed)
    nulls = collections.defaultdict(list)
    for _ in range(n_perm):
        p = list(active); rng.shuffle(p)
        mp = dict(zip(active, p))
        te_p = [tuple(mp[s] for s in w) for w in te]
        r = xent_eval_active(tr, te_p, active)
        for k, v in r.items(): nulls[k].append(v)
    metrics = {}
    for k in ["H_uni", "i1_H_bi", "gain_slot", "gain_bi", "i1_gain_bi"]:
        lower = k.startswith("H_") or k.endswith("_H_bi")
        m = float(np.mean(nulls[k])); sd = max(1e-6, float(np.std(nulls[k])))
        z = (m - real[k]) / sd if lower else (real[k] - m) / sd
        pval = (sum(1 for x in nulls[k] if (x <= real[k] if lower else x >= real[k])) + 1) / (n_perm + 1)
        metrics[k] = {"real": round(real[k], 4), "null_mean": round(m, 4), "null_sd": round(sd, 4), "z": round(z, 2), "p": round(pval, 4)}
    return {"V_active": len(active), "n_train": len(tr), "n_test": len(te), "metrics": metrics}

# -------------------- Unsupervised AI Bijection Optimizer (STRICTLY Active Vocab!) --------------------
def build_bigram_logp_matrix(train_seqs, vocab):
    V = len(vocab)
    idx = {s: i + 1 for i, s in enumerate(vocab)}
    uni = np.zeros(V + 1, dtype=np.float64)
    bi = np.zeros((V + 1, V + 1), dtype=np.float64)
    for seq in train_seqs:
        p = 0
        for s in seq:
            c = idx[s]
            uni[c] += 1.0
            bi[p, c] += 1.0
            p = c
    tot = uni[1:].sum()
    pu = (uni[1:] + 0.5) / (tot + 0.5 * V)
    row_sum = bi.sum(axis=1, keepdims=True)
    pb_cond = (bi[:, 1:] + 0.25) / (row_sum + 0.25 * V)
    pb = 0.5 * pb_cond + 0.5 * pu[None, :]
    M = np.zeros((V + 1, V + 1), dtype=np.float64)
    M[:, 1:] = np.log2(pb)
    return M

def build_bigram_count_matrix(seqs, vocab):
    V = len(vocab)
    idx = {s: i + 1 for i, s in enumerate(vocab)}
    C = np.zeros((V + 1, V + 1), dtype=np.float64)
    for seq in seqs:
        p = 0
        for s in seq:
            c = idx[s]
            C[p, c] += 1.0
            p = c
    return C

def optimize_bijection_sa(src_train, tgt_train, vocab, n_restarts=8, n_steps=3500, seed=123):
    V = len(vocab)
    M = build_bigram_logp_matrix(src_train, vocab)
    C = build_bigram_count_matrix(tgt_train, vocab)
    rng = random.Random(seed)
    src_cnt = collections.Counter(s for w in src_train for s in w)
    tgt_cnt = collections.Counter(s for w in tgt_train for s in w)
    src_ord = [i + 1 for i, _ in sorted(enumerate(vocab), key=lambda x: -src_cnt[x[1]])]
    tgt_ord = [i + 1 for i, _ in sorted(enumerate(vocab), key=lambda x: -tgt_cnt[x[1]])]
    freq_perm = np.arange(V + 1, dtype=np.int64)
    for t_i, s_i in zip(tgt_ord, src_ord):
        freq_perm[t_i] = s_i

    best_score = -1e18
    best_perm = None
    def full_score(perm):
        return float(np.sum(C * M[np.ix_(perm, perm)]))

    for r in range(n_restarts):
        if r == 0:
            perm = freq_perm.copy()
        else:
            perm = np.arange(V + 1, dtype=np.int64)
            p_in = list(range(1, V + 1)); rng.shuffle(p_in)
            perm[1:] = p_in
        cur = full_score(perm)
        T0, T1 = 15.0, 0.05
        for step in range(n_steps):
            a = rng.randint(1, V)
            b = rng.randint(1, V - 1)
            if b >= a: b += 1
            pa, pb = perm[a], perm[b]
            old_val = (np.dot(C[a], M[pa, perm]) + np.dot(C[b], M[pb, perm])
                       + np.dot(C[:, a], M[perm, pa]) + np.dot(C[:, b], M[perm, pb])
                       - C[a, a]*M[pa, pa] - C[a, b]*M[pa, pb] - C[b, a]*M[pb, pa] - C[b, b]*M[pb, pb])
            perm[a], perm[b] = pb, pa
            new_val = (np.dot(C[a], M[pb, perm]) + np.dot(C[b], M[pa, perm])
                       + np.dot(C[:, a], M[perm, pb]) + np.dot(C[:, b], M[perm, pa])
                       - C[a, a]*M[pb, pb] - C[a, b]*M[pb, pa] - C[b, a]*M[pa, pb] - C[b, b]*M[pa, pa])
            delta = new_val - old_val
            T = T0 * ((T1 / T0) ** (step / n_steps))
            if delta >= 0 or rng.random() < math.exp(delta / max(T, 1e-6)):
                cur += delta
            else:
                perm[a], perm[b] = pa, pb
        improved = True
        while improved:
            improved = False
            for a in range(1, V + 1):
                for b in range(a + 1, V + 1):
                    pa, pb = perm[a], perm[b]
                    old_val = (np.dot(C[a], M[pa, perm]) + np.dot(C[b], M[pb, perm])
                               + np.dot(C[:, a], M[perm, pa]) + np.dot(C[:, b], M[perm, pb])
                               - C[a, a]*M[pa, pa] - C[a, b]*M[pa, pb] - C[b, a]*M[pb, pa] - C[b, b]*M[pb, pb])
                    perm[a], perm[b] = pb, pa
                    new_val = (np.dot(C[a], M[pb, perm]) + np.dot(C[b], M[pa, perm])
                               + np.dot(C[:, a], M[perm, pb]) + np.dot(C[:, b], M[perm, pa])
                               - C[a, a]*M[pb, pb] - C[a, b]*M[pb, pa] - C[b, a]*M[pa, pb] - C[b, b]*M[pa, pa])
                    if new_val > old_val + 1e-9:
                        cur += (new_val - old_val); improved = True
                    else:
                        perm[a], perm[b] = pa, pb
        if cur > best_score:
            best_score = cur
            best_perm = perm.copy()
    return {vocab[i - 1]: vocab[best_perm[i] - 1] for i in range(1, V + 1)}

def run_ai_trap_active(name, src_raw, tgt_raw, max_tgt=None, seed=77):
    src, tgt, active = get_active_pair(src_raw, tgt_raw, strip_overlap=True)
    rng = random.Random(seed)
    tgt_list = list(tgt)
    rng.shuffle(tgt_list)
    if max_tgt and len(tgt_list) > max_tgt:
        tgt_list = tgt_list[:max_tgt]
    cut = int(0.6 * len(tgt_list))
    tgt_tr, tgt_te = tgt_list[:cut], tgt_list[cut:]

    # Secret scramble of target script
    secret = list(active); rng.shuffle(secret)
    enc = dict(zip(active, secret))
    dec_true = {v: k for k, v in enc.items()}
    scr_tr = [tuple(enc[s] for s in w) for w in tgt_tr]
    scr_te = [tuple(enc[s] for s in w) for w in tgt_te]

    learned = optimize_bijection_sa(src, scr_tr, active, n_restarts=8, n_steps=3500, seed=seed)
    m_tr = [tuple(learned[s] for s in w) for w in scr_tr]
    m_te = [tuple(learned[s] for s in w) for w in scr_te]
    ev_tr = xent_eval_active(src, m_tr, active)
    ev_te = xent_eval_active(src, m_te, active)

    # Also compute true-identity reference (what the real known mapping scores on tgt_te)
    ev_true = xent_eval_active(src, tgt_te, active)

    tok_cnt = collections.Counter(s for w in tgt_list for s in w)
    acc_tok = sum(tok_cnt[dec_true[k]] for k, v in learned.items() if dec_true[k] == v) / max(1, sum(tok_cnt.values()))
    acc_type = sum(1 for k, v in learned.items() if dec_true[k] == v) / len(active)

    return {
        "name": name, "V_active": len(active), "n_tgt_tr": len(tgt_tr), "n_tgt_te": len(tgt_te),
        "in_i1_bi": round(ev_tr["i1_gain_bi"], 4),
        "out_i1_bi": round(ev_te["i1_gain_bi"], 4),
        "true_out_i1_bi": round(ev_true["i1_gain_bi"], 4),
        "gap_i1": round(ev_tr["i1_gain_bi"] - ev_te["i1_gain_bi"], 4),
        "in_H_bi": round(ev_tr["H_bi"], 4),
        "out_H_bi": round(ev_te["H_bi"], 4),
        "acc_tok": round(acc_tok, 4),
        "acc_type": round(acc_type, 4),
    }

def main():
    lb_data = load_js_map(".local-data/LinearBInscriptions.js")
    la_data = load_js_map(".local-data/LinearAInscriptions.js")
    umap_b = build_umap(lb_data, 0x10000, 0x1005F, {"", "n", "x", "cap"})
    umap_a = build_umap(la_data, 0x10600, 0x1073F, {"", "n", "x", "cap"})
    shared = sorted(set(umap_b.values()) & set(umap_a.values()))
    sh_set = set(shared)

    lb_raw = get_linear_words(lb_data, umap_b, 0x10000, 0x1005F, sh_set)
    la_raw = get_linear_words(la_data, umap_a, 0x10600, 0x1073F, sh_set)
    lb_all = list(dict.fromkeys(w for _, w in lb_raw))
    lb_kn = list(dict.fromkeys(w for s, w in lb_raw if "Knossos" in s))
    lb_py = list(dict.fromkeys(w for s, w in lb_raw if "Pylos" in s))
    la_all = list(dict.fromkeys(w for _, w in la_raw))

    greek_cv = parse_conllu(".local-data/ud_greek_test.conllu", sh_set, "greek")
    oa_akk = parse_atf(".local-data/old_assyrian.atf", sh_set, "akk")
    ob_akk = parse_atf(".local-data/ob_akkadian.atf", sh_set, "akk")
    na_akk = parse_conllu(".local-data/ud_akk_riao.conllu", sh_set, "roman")
    hebrew_cv = parse_conllu(".local-data/ud_hebrew_test.conllu", sh_set, "hebrew")
    hittite_cv = parse_conllu(".local-data/ud_hittite.conllu", sh_set, "hittite")
    vedic_cv = parse_conllu(".local-data/ud_vedic_test.conllu", sh_set, "roman")
    sumer_cv = list(dict.fromkeys(parse_atf(".local-data/ur3_umma_seals.atf", sh_set, "sux") +
                                  parse_atf(".local-data/ed3b_seals.atf", sh_set, "sux")))

    print("=== TEST 2A: Fixed-Phonetic-Value 500x Permutation Referee (Active Vocab, Overlap Stripped) ===")
    pairs_2a = [
        ("POS: LinearB_Kn -> LinearB_Py (Myc Greek)", lb_kn, lb_py),
        ("POS: OldAssyrian -> OB_Akkadian (Same Lang Akk)", oa_akk, ob_akk),
        ("POS: AncientGreek_CV -> LinearB_All (Cross-Script Hellenic)", greek_cv, lb_all),
        ("POS: OldAssyrian -> NeoAssyrian (Akk 1200yr span)", oa_akk, na_akk),
        ("POS: AncientHebrew -> OldAssyrian (Cross-Semitic)", hebrew_cv, oa_akk),
        ("NEG: OldAssyrian -> LinearB_All (Semitic vs Greek)", oa_akk, lb_all),
        ("NEG: AncientHebrew -> LinearB_All (Hebrew vs Greek)", hebrew_cv, lb_all),
        ("NEG: Hittite -> LinearB_All (Anatolian vs Greek)", hittite_cv, lb_all),
        ("NEG: Vedic -> LinearB_All (Vedic vs Greek)", vedic_cv, lb_all),
        ("NEG: Sumerian -> LinearB_All (Sumerian vs Greek)", sumer_cv, lb_all),
        ("LA: LinearB_All -> LinearA (Mycenaean Greek)", lb_all, la_all),
        ("LA: AncientGreek_CV -> LinearA (Classical Greek)", greek_cv, la_all),
        ("LA: OldAssyrian -> LinearA (East Semitic OA)", oa_akk, la_all),
        ("LA: NeoAssyrian -> LinearA (East Semitic NA)", na_akk, la_all),
        ("LA: AncientHebrew -> LinearA (West Semitic)", hebrew_cv, la_all),
        ("LA: Hittite -> LinearA (Anatolian IE)", hittite_cv, la_all),
        ("LA: Vedic -> LinearA (Indo-Aryan IE)", vedic_cv, la_all),
        ("LA: Sumerian -> LinearA (Isolate)", sumer_cv, la_all),
    ]
    res_2a = {}
    for label, tr, te in pairs_2a:
        r = run_perm_referee(tr, te, n_perm=500, seed=42, strip_overlap=True)
        res_2a[label] = r
        m = r["metrics"]
        print(f"  {label:56s} | V={r['V_active']:2d} N={r['n_test']:4d} | H_uni Z={m['H_uni']['z']:+5.2f} | slot Z={m['gain_slot']['z']:+5.2f} | i1_bi={m['i1_gain_bi']['real']:+.4f} (Z={m['i1_gain_bi']['z']:+5.2f}, p={m['i1_gain_bi']['p']:.4f})")

    print("\n=== TEST 2B: Unsupervised AI Decipherment Overfitting Trap (Strictly Active Vocab, 60/40 Split) ===")
    # Fake Shuffled Linear A helper
    def make_fake_la(seed_f):
        rr = random.Random(seed_f)
        toks = [s for w in la_all for s in w]; rr.shuffle(toks)
        out_f, p = [], 0
        for w in la_all:
            out_f.append(tuple(toks[p:p + len(w)])); p += len(w)
        return out_f

    trap_specs = [
        ("POS-FULL: Scrambled LinearB_Py -> LinearB_Kn", lb_kn, lb_py, None),
        ("POS-FULL: Scrambled OB_Akk -> OldAssyrian", oa_akk, ob_akk, None),
        ("POS-369: Scrambled LinearB_Py(369) -> LinearB_Kn", lb_kn, lb_py, 369),
        ("POS-369: Scrambled OB_Akk(369) -> OldAssyrian", oa_akk, ob_akk, 369),
        ("POS-XSCR: Scrambled LinearB(369) -> AncientGreek_CV", greek_cv, lb_all, 369),
        ("NEG-UNREL: Scrambled LinearB(369) -> OldAssyrian", oa_akk, lb_all, 369),
        ("NEG-UNREL: Scrambled LinearB(369) -> AncientHebrew", hebrew_cv, lb_all, 369),
        ("NEG-UNREL: Scrambled LinearB(369) -> VedicSanskrit", vedic_cv, lb_all, 369),
        ("REAL-LA: Unsupervised LinearA -> LinearB_All", lb_all, la_all, None),
        ("REAL-LA: Unsupervised LinearA -> AncientGreek_CV", greek_cv, la_all, None),
        ("REAL-LA: Unsupervised LinearA -> OldAssyrian", oa_akk, la_all, None),
        ("REAL-LA: Unsupervised LinearA -> AncientHebrew", hebrew_cv, la_all, None),
        ("REAL-LA: Unsupervised LinearA -> Hittite_CV", hittite_cv, la_all, None),
        ("REAL-LA: Unsupervised LinearA -> VedicSanskrit", vedic_cv, la_all, None),
        ("REAL-LA: Unsupervised LinearA -> Sumerian_CV", sumer_cv, la_all, None),
    ]
    res_2b = []
    for label, src, tgt, mxt in trap_specs:
        r = run_ai_trap_active(label, src, tgt, max_tgt=mxt, seed=77)
        res_2b.append(r)
        print(f"  {label:52s} | V={r['V_active']:2d} | IN={r['in_i1_bi']:+.4f} | OUT={r['out_i1_bi']:+.4f} | gap={r['gap_i1']:+.4f} | acc_tok={100*r['acc_tok']:5.1f}%")

    # 10x Null FakeLinearA replicates for 4 major target families
    null_2b = {}
    for sname, src in [("LinearB_All", lb_all), ("OldAssyrian", oa_akk), ("AncientHebrew", hebrew_cv), ("Hittite_CV", hittite_cv), ("VedicSanskrit", vedic_cv)]:
        ins, outs = [], []
        for rep in range(10):
            fla = make_fake_la(5000 + rep)
            rr = run_ai_trap_active(f"null_{rep}", src, fla, seed=6000 + rep)
            ins.append(rr["in_i1_bi"]); outs.append(rr["out_i1_bi"])
        null_2b[sname] = {
            "in_mean": round(float(np.mean(ins)), 4), "in_sd": round(float(np.std(ins)), 4),
            "out_mean": round(float(np.mean(outs)), 4), "out_sd": round(float(np.std(outs)), 4),
            "out_max": round(float(max(outs)), 4),
        }
        print(f"  [10x Null FakeLA -> {sname:14s}] IN={null_2b[sname]['in_mean']:+.4f}±{null_2b[sname]['in_sd']:.4f} | OUT={null_2b[sname]['out_mean']:+.4f}±{null_2b[sname]['out_sd']:.4f} (max {null_2b[sname]['out_max']:+.4f})")

    out = {
        "shared_ab_53": shared,
        "corpus_sizes": {
            "LinearB_Knossos": len(lb_kn), "LinearB_Pylos": len(lb_py), "LinearB_All": len(lb_all),
            "AncientGreek_CV": len(greek_cv), "OldAssyrian_Akk": len(oa_akk),
            "OB_Akkadian": len(ob_akk), "NeoAssyrian_Akk": len(na_akk),
            "AncientHebrew_CV": len(hebrew_cv), "Hittite_CV": len(hittite_cv),
            "VedicSanskrit_CV": len(vedic_cv), "Sumerian_CV": len(sumer_cv), "LinearA_All": len(la_all),
        },
        "test_2a_fixed_ventris": res_2a,
        "test_2b_ai_overfitting_trap": res_2b,
        "test_2b_null_replicates": null_2b,
    }
    with open(".local-data/exp2_clean_results.json", "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, ensure_ascii=False)
    print("\nSaved .local-data/exp2_clean_results.json")

if __name__ == "__main__":
    main()
