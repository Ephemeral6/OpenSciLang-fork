#!/usr/bin/env python3
"""
Experiment 1 (voynich-b Round 2):
Continuous Parameter-Space Pareto Sweep across 6 Historical Mechanism Families
& Information-Theoretic Double-Barrier Audit for Reversible Ciphers.
"""
import os, re, csv, json, math, time, hashlib, random
from collections import Counter, defaultdict
import numpy as np

DATA_DIR = ".local-data"
SEED = 20261231

# ============================================================
# 1. Parsing Voynich ZL3b / IT2a & Plaintext Corpora
# ============================================================
def parse_ivtff(path):
    meta = {}
    folio_tokens = defaultdict(list)
    folio_lines = defaultdict(list)
    for raw in open(path, encoding="utf-8", errors="replace"):
        s = raw.strip()
        if not s or s.startswith("#"):
            continue
        m = re.match(r"^<(f\d+[rv]\d*)>\s+<!(.*?)>", s)
        if m:
            fid = m.group(1)
            tags = dict(re.findall(r"\$([A-Z])=([^\s>]+)", m.group(2)))
            meta[fid] = tags
            continue
        m2 = re.match(r"^<(f\d+[rv]\d*)\.([^>]+)>\s+(.*)$", s)
        if not m2:
            continue
        fid, loc, body = m2.group(1), m2.group(2), m2.group(3)
        # Keep main paragraph prose lines (@P / +P / P0 / P1 etc.)
        if not re.search(r"[,.;]P|@P|\+P", loc):
            continue
        # Clean inline comments and markup
        body = re.sub(r"<!.*?>", "", body)
        body = re.sub(r"<[^>]*>", " ", body)
        body = re.sub(r"\[[^\]]*\]", lambda mm: mm.group(0)[1:-1].split(":")[0], body)
        body = body.replace(",", ".").replace(" ", ".")
        toks = []
        for w in body.split("."):
            w = re.sub(r"[^a-z]", "", w.lower())
            if w:
                toks.append(w)
        if toks:
            folio_lines[fid].append(toks)
            folio_tokens[fid].extend(toks)
    # Build ordered list of prose folios belonging to quires with >= 200 tokens
    q_counts = Counter()
    for fid, toks in folio_tokens.items():
        q = meta.get(fid, {}).get("Q", "?")
        q_counts[q] += len(toks)
    valid_quires = sorted([q for q, c in q_counts.items() if q != "?" and c >= 200])
    records = []
    for fid in meta:
        q = meta[fid].get("Q", "?")
        if q in valid_quires and folio_tokens[fid]:
            records.append({
                "folio": fid,
                "Q": q,
                "B": meta[fid].get("B", "?"),
                "I": meta[fid].get("I", "?"),
                "L": meta[fid].get("L", "?"),
                "H": meta[fid].get("H", "?"),
                "tokens": folio_tokens[fid],
                "lines": folio_lines[fid],
            })
    return records, valid_quires

def load_gutenberg_words(path, skip_head=800):
    txt = open(path, encoding="utf-8", errors="replace").read()
    start = txt.find("*** START OF")
    if start != -1:
        txt = txt[start:]
        nl = txt.find("\n")
        if nl != -1:
            txt = txt[nl+1:]
    end = txt.find("*** END OF")
    if end != -1:
        txt = txt[:end]
    # Remove accents to ASCII lowercase letters
    trans = str.maketrans("àáâãäåèéêëìíîïòóôõöùúûüçñýÿ", "aaaaaaeeeeiiiiooooouuuucnyy")
    txt = txt.lower().translate(trans)
    words = re.findall(r"[a-z]{1,25}", txt)
    return words[skip_head:] if len(words) > skip_head + 5000 else words

def pack_into_geometry(words, template_records):
    out = []
    idx = 0
    n_w = len(words)
    for rec in template_records:
        need = len(rec["tokens"])
        toks = []
        for _ in range(need):
            toks.append(words[idx % n_w])
            idx += 1
        # Also preserve line lengths
        lines = []
        pos = 0
        for ln in rec["lines"]:
            L = len(ln)
            lines.append(toks[pos:pos+L])
            pos += L
        out.append({**rec, "tokens": toks, "lines": lines})
    return out

# ============================================================
# 2. Fast Exact Witten-Bell N-gram & Causal Kraft=1 Evaluator
# ============================================================
class FastWBCharLM:
    """Exact Witten-Bell character n-gram model over words with boundary '#' and '$'."""
    def __init__(self, max_order=5, vocab=None):
        self.max_order = max_order
        self.vocab = sorted(set(vocab)) if vocab is not None else []
        self.V = len(self.vocab) + 1  # +1 for '$' end-of-word
        self.counts = [defaultdict(Counter) for _ in range(max_order)]
        self.totals = [defaultdict(int) for _ in range(max_order)]
        self.types = [defaultdict(int) for _ in range(max_order)]

    def fit(self, words):
        if not self.vocab:
            chars = sorted({ch for w in words for ch in w})
            self.vocab = chars
            self.V = len(self.vocab) + 1
        for w in words:
            s = "#" * (self.max_order - 1) + w + "$"
            L = len(w) + 1
            for i in range(L):
                ch = s[i + self.max_order - 1]
                for o in range(self.max_order):
                    ctx = s[i + self.max_order - 1 - o : i + self.max_order - 1]
                    c_dict = self.counts[o][ctx]
                    if c_dict[ch] == 0:
                        self.types[o][ctx] += 1
                    c_dict[ch] += 1
                    self.totals[o][ctx] += 1

    def char_prob(self, ctx, ch, order):
        # Order 1..max_order
        p = 1.0 / max(self.V, 2)
        for o in range(order):
            sub = ctx[-o:] if o > 0 else ""
            tot = self.totals[o].get(sub, 0)
            if tot == 0:
                continue
            t = self.types[o][sub]
            c = self.counts[o][sub].get(ch, 0)
            p = (c + t * p) / (tot + t)
        return p

    def word_nll_bits(self, word, order):
        s = "#" * (order - 1) + word + "$"
        nll = 0.0
        for i in range(len(word) + 1):
            ctx = s[i : i + order - 1] if order > 1 else ""
            ch = s[i + order - 1]
            p = self.char_prob(ctx, ch, order)
            nll -= math.log2(max(p, 1e-300))
        return nll

    def check_kraft_step(self, ctx, order):
        syms = self.vocab + ["$"]
        s = sum(self.char_prob(ctx, ch, order) for ch in syms)
        return abs(s - 1.0)

def eval_causal_adaptation_folio(base_lm, folio_tokens, lam_s=0.25, kap_s=25.0, lam_w=0.12, kap_w=40.0):
    """
    Exact Kraft=1 causal left-to-right online folio adaptation:
    - Base: base_lm (order=3)
    - +Subword: online folio char_2gram convex mixture per character
    - +WordCache: online folio word unigram cache convex mixture per word
    - +Both: exact convex mixture of +Subword word probability and +WordCache word probability
    Returns (nll_base, nll_sub, nll_wc, nll_both, max_kraft_err) in bits.
    """
    V = base_lm.V
    # Online char_2gram counts (context length 1: prev char or '#')
    c2_counts = defaultdict(Counter)
    c2_totals = defaultdict(int)
    c2_types = defaultdict(int)
    c1_counts = Counter()
    c1_total = 0
    c1_types = 0
    # Online word cache
    w_counts = Counter()
    w_total = 0

    nll_base = 0.0
    nll_sub = 0.0
    nll_wc = 0.0
    nll_both = 0.0
    max_kraft_err = 0.0

    for idx, w in enumerate(folio_tokens):
        s = "##" + w + "$"
        L = len(w) + 1
        # Weight for online subword adaptation (depends ONLY on past tokens!)
        a_s = lam_s * (c1_total / (c1_total + kap_s)) if c1_total > 0 else 0.0
        a_w = lam_w * (w_total / (w_total + kap_w)) if w_total > 0 else 0.0

        log_p_base = 0.0
        log_p_sub = 0.0
        for i in range(L):
            ctx2 = s[i : i + 2]
            prev = s[i + 1]
            ch = s[i + 2]
            pb = base_lm.char_prob(ctx2, ch, 3)
            # Online char_2gram WB probability (strictly causal)
            if a_s > 0.0:
                p_loc = 1.0 / V
                if c1_total > 0:
                    p_loc = (c1_counts.get(ch, 0) + c1_types * p_loc) / (c1_total + c1_types)
                tot2 = c2_totals.get(prev, 0)
                if tot2 > 0:
                    t2 = c2_types[prev]
                    p_loc = (c2_counts[prev].get(ch, 0) + t2 * p_loc) / (tot2 + t2)
                ps = (1.0 - a_s) * pb + a_s * p_loc
            else:
                ps = pb
            log_p_base += math.log(max(pb, 1e-300))
            log_p_sub += math.log(max(ps, 1e-300))

            # Verify exact Kraft sum on a few causal steps
            if idx in (0, 25, 80) and i == 0:
                syms = base_lm.vocab + ["$"]
                tot_s = 0.0
                for sym in syms:
                    pb_s = base_lm.char_prob(ctx2, sym, 3)
                    if a_s > 0.0:
                        pl = 1.0 / V
                        if c1_total > 0:
                            pl = (c1_counts.get(sym, 0) + c1_types * pl) / (c1_total + c1_types)
                        tot2 = c2_totals.get(prev, 0)
                        if tot2 > 0:
                            t2 = c2_types[prev]
                            pl = (c2_counts[prev].get(sym, 0) + t2 * pl) / (tot2 + t2)
                        tot_s += (1.0 - a_s) * pb_s + a_s * pl
                    else:
                        tot_s += pb_s
                max_kraft_err = max(max_kraft_err, abs(tot_s - 1.0))

        p_base_w = math.exp(log_p_base)
        p_sub_w = math.exp(log_p_sub)
        p_cache_w = (w_counts.get(w, 0) / w_total) if w_total > 0 else 0.0

        p_wc = (1.0 - a_w) * p_base_w + a_w * p_cache_w
        p_both = (1.0 - a_w) * p_sub_w + a_w * p_cache_w

        nll_base -= log_p_base / math.log(2.0)
        nll_sub -= log_p_sub / math.log(2.0)
        nll_wc -= math.log2(max(p_wc, 1e-300))
        nll_both -= math.log2(max(p_both, 1e-300))

        # Causal update AFTER scoring w
        for i in range(L):
            prev = s[i + 1]
            ch = s[i + 2]
            if c1_counts[ch] == 0:
                c1_types += 1
            c1_counts[ch] += 1
            c1_total += 1
            if c2_counts[prev][ch] == 0:
                c2_types[prev] += 1
            c2_counts[prev][ch] += 1
            c2_totals[prev] += 1
        w_counts[w] += 1
        w_total += 1

    return nll_base, nll_sub, nll_wc, nll_both, max_kraft_err

def compute_h2_within_word(words):
    c1 = Counter()
    c2 = Counter()
    for w in words:
        s = "#" + w + "$"
        for i in range(len(s) - 1):
            c1[s[i]] += 1
            c2[(s[i], s[i + 1])] += 1
    tot = sum(c2.values())
    h = 0.0
    for (a, b), cnt in c2.items():
        h -= (cnt / tot) * math.log2(cnt / c1[a])
    return h

def compute_word_bigram_gain_loqo(records, quires):
    """Nested zero-leakage LOQO word bigram gain over unigram (bits/token)."""
    # Global vocab of all tokens for consistent Laplace/WB unigram smoothing
    by_q = defaultdict(list)
    for r in records:
        by_q[r["Q"]].extend(r["tokens"])
    all_toks = [t for r in records for t in r["tokens"]]
    V_w = len(set(all_toks)) + 1

    total_gain = 0.0
    total_n = 0
    for q in quires:
        train = [t for qq in quires if qq != q for t in by_q[qq]]
        test = by_q[q]
        if len(test) < 10:
            continue
        # Inner split on train (85/15) to choose lambda without test leakage
        cut = int(0.85 * len(train))
        tr_in, val_in = train[:cut], train[cut:]
        u_in = Counter(tr_in)
        tot_in = len(tr_in)
        b_in = defaultdict(Counter)
        bt_in = Counter()
        for a, b in zip(tr_in, tr_in[1:]):
            b_in[a][b] += 1
            bt_in[a] += 1

        best_lam, best_nll = 0.0, 1e18
        for lam in (0.0, 0.02, 0.05, 0.12, 0.25, 0.45, 0.65):
            nll = 0.0
            for a, b in zip(val_in, val_in[1:]):
                pu = (u_in.get(b, 0) + 0.5) / (tot_in + 0.5 * V_w)
                if bt_in[a] > 0:
                    pb = b_in[a].get(b, 0) / bt_in[a]
                    p = (1.0 - lam) * pu + lam * pb
                else:
                    p = pu
                nll -= math.log2(max(p, 1e-300))
            if nll < best_nll:
                best_nll, best_lam = nll, lam

        # Refit on full train, score test
        u = Counter(train)
        tot = len(train)
        bi = defaultdict(Counter)
        bt = Counter()
        for a, b in zip(train, train[1:]):
            bi[a][b] += 1
            bt[a] += 1
        nll_u = 0.0
        nll_b = 0.0
        for a, b in zip(test, test[1:]):
            pu = (u.get(b, 0) + 0.5) / (tot + 0.5 * V_w)
            nll_u -= math.log2(max(pu, 1e-300))
            if bt[a] > 0:
                pb = bi[a].get(b, 0) / bt[a]
                p = (1.0 - best_lam) * pu + best_lam * pb
            else:
                p = pu
            nll_b -= math.log2(max(p, 1e-300))
        total_gain += (nll_u - nll_b)
        total_n += len(test) - 1
    return total_gain / max(total_n, 1)

def compute_in_bifolio_word_bigram_gain(records):
    """Word bigram gain evaluated strictly INSIDE each single physical bifolio (Q,B)
    via 50/50 chronological split — detects hidden plaintext syntax even when cipher keys rotate per bifolio!"""
    by_qb = defaultdict(list)
    for r in records:
        if r["B"] != "?":
            by_qb[(r["Q"], r["B"])].extend(r["tokens"])
    total_gain = 0.0
    total_n = 0
    for qb, toks in by_qb.items():
        if len(toks) < 120:
            continue
        mid = len(toks) // 2
        tr, te = toks[:mid], toks[mid:]
        V = len(set(toks)) + 1
        u = Counter(tr)
        tot = len(tr)
        bi = defaultdict(Counter)
        bt = Counter()
        for a, b in zip(tr, tr[1:]):
            bi[a][b] += 1
            bt[a] += 1
        # Inner 50/50 split on tr to pick non-negative lambda (zero test leakage)
        tmid = len(tr) // 2
        tr1, tr2 = tr[:tmid], tr[tmid:]
        u1 = Counter(tr1); tot1 = len(tr1)
        b1 = defaultdict(Counter); bt1 = Counter()
        for a, b in zip(tr1, tr1[1:]):
            b1[a][b] += 1; bt1[a] += 1
        best_lam, best_nll = 0.0, 1e18
        for lam in (0.0, 0.05, 0.15, 0.30, 0.50):
            nll = 0.0
            for a, b in zip(tr2, tr2[1:]):
                pu = (u1.get(b, 0) + 0.5) / (tot1 + 0.5 * V)
                p = ((1.0 - lam) * pu + lam * (b1[a].get(b, 0) / bt1[a])) if bt1[a] > 0 else pu
                nll -= math.log2(max(p, 1e-300))
            if nll < best_nll:
                best_nll, best_lam = nll, lam
        nll_u = 0.0
        nll_b = 0.0
        for a, b in zip(te, te[1:]):
            pu = (u.get(b, 0) + 0.5) / (tot + 0.5 * V)
            nll_u -= math.log2(max(pu, 1e-300))
            p = ((1.0 - best_lam) * pu + best_lam * (bi[a].get(b, 0) / bt[a])) if bt[a] > 0 else pu
            nll_b -= math.log2(max(p, 1e-300))
        total_gain += (nll_u - nll_b)
        total_n += len(te) - 1
    return total_gain / max(total_n, 1)

def char2_vec(tokens):
    c = Counter()
    for w in tokens:
        s = "#" + w + "$"
        for i in range(len(s) - 1):
            c[s[i : i + 2]] += 1
    norm = math.sqrt(sum(v * v for v in c.values()))
    if norm == 0:
        return {}
    return {k: v / norm for k, v in c.items()}

def cosine_dict(a, b):
    if len(a) > len(b):
        a, b = b, a
    return sum(v * b.get(k, 0.0) for k, v in a.items())

def compute_codicology_and_stars_macro(records, rng):
    # 1. Stars_B (Q == 'T', H == '3')
    stars = [r for r in records if r["Q"] == "T" and r["H"] == "3"]
    if len(stars) < 5:
        stars = [r for r in records if r["Q"] == "T"]
    # Excess MI I(Word; Folio)
    def calc_mi(folio_tok_lists):
        tot = sum(len(x) for x in folio_tok_lists)
        w_tot = Counter()
        for x in folio_tok_lists:
            w_tot.update(x)
        mi = 0.0
        for x in folio_tok_lists:
            nf = len(x)
            if nf == 0:
                continue
            cf = Counter(x)
            for w, c in cf.items():
                mi += (c / tot) * math.log2((c * tot) / (nf * w_tot[w]))
        return mi

    tok_lists = [r["tokens"] for r in stars]
    mi_obs = calc_mi(tok_lists)
    flat = [t for x in tok_lists for t in x]
    lens = [len(x) for x in tok_lists]
    mi_nulls = []
    for _ in range(15):
        shuf = flat[:]
        rng.shuffle(shuf)
        pos = 0
        pl = []
        for L in lens:
            pl.append(shuf[pos : pos + L])
            pos += L
        mi_nulls.append(calc_mi(pl))
    stars_iex = mi_obs - float(np.mean(mi_nulls))

    # KW >= 50%
    w_by_f = defaultdict(Counter)
    w_tot = Counter()
    for i, x in enumerate(tok_lists):
        for w in x:
            w_by_f[w][i] += 1
            w_tot[w] += 1
    ge3 = [w for w, c in w_tot.items() if c >= 3]
    kw50 = sum(1 for w in ge3 if max(w_by_f[w].values()) / w_tot[w] >= 0.5) / max(len(ge3), 1)

    # 2. Conjoint Bifolio minus Facing Spread (Char2 cosine) across Herbal_A + Stars_B
    def bif_cf(sub_recs):
        vecs = [char2_vec(r["tokens"]) for r in sub_recs]
        fids = [r["folio"] for r in sub_recs]
        # Leaf number extraction
        def leaf_num(fid):
            m = re.match(r"f(\d+)([rv])", fid)
            return (int(m.group(1)), m.group(2)) if m else (-1, "?")
        conj, face = [], []
        n = len(sub_recs)
        for i in range(n):
            li, si = leaf_num(fids[i])
            for j in range(i + 1, n):
                lj, sj = leaf_num(fids[j])
                if sub_recs[i]["Q"] != sub_recs[j]["Q"]:
                    continue
                # Skip same leaf recto-verso
                if li == lj:
                    continue
                sim = cosine_dict(vecs[i], vecs[j])
                is_face = (si == "v" and sj == "r" and lj == li + 1) or (sj == "v" and si == "r" and li == lj + 1)
                is_conj = (sub_recs[i]["B"] == sub_recs[j]["B"] and sub_recs[i]["B"] != "?" and not is_face)
                if is_conj:
                    conj.append(sim)
                elif is_face:
                    face.append(sim)
        return (float(np.mean(conj)) - float(np.mean(face))) if (conj and face) else 0.0

    herbal_a = [r for r in records if r["I"] == "H" and r["H"] == "1" and r["L"] == "A"]
    cf_h = bif_cf(herbal_a)
    cf_s = bif_cf(stars)
    return stars_iex, kw50, 0.5 * (cf_h + cf_s), cf_h, cf_s

def evaluate_corpus(name, family, params, records, quires, lossless=None, exp_ratio=None):
    rng = random.Random(SEED)
    by_q = defaultdict(list)
    by_q_recs = defaultdict(list)
    all_toks = []
    for r in records:
        by_q[r["Q"]].extend(r["tokens"])
        by_q_recs[r["Q"]].append(r)
        all_toks.extend(r["tokens"])

    vocab = sorted({ch for w in all_toks for ch in w})
    h2 = compute_h2_within_word(all_toks)
    dh_word = compute_word_bigram_gain_loqo(records, quires)
    inbif_dh = compute_in_bifolio_word_bigram_gain(records)
    stars_iex, stars_kw50, bif_cf, cf_h, cf_s = compute_codicology_and_stars_macro(records, rng)

    # 16-quire LOQO char 3, 4, 5 + exact causal Kraft=1 adaptation
    tot_bpt = {3: 0.0, 4: 0.0, 5: 0.0}
    c5_lt_c4 = 0
    tot_n = 0
    sum_base = sum_sub = sum_wc = sum_both = 0.0
    max_kraft = 0.0
    sub_gt0_q = 0

    for q in quires:
        train = [t for qq in quires if qq != q for t in by_q[qq]]
        test = by_q[q]
        lm = FastWBCharLM(max_order=5, vocab=vocab)
        lm.fit(train)
        q_nll = {3: 0.0, 4: 0.0, 5: 0.0}
        for w in test:
            for o in (3, 4, 5):
                q_nll[o] += lm.word_nll_bits(w, o)
        for o in (3, 4, 5):
            tot_bpt[o] += q_nll[o]
        if q_nll[5] < q_nll[4]:
            c5_lt_c4 += 1
        tot_n += len(test)

        # Causal adaptation per folio
        q_wc = q_both = 0.0
        for rec in by_q_recs[q]:
            nb, ns, nwc, nbo, mk = eval_causal_adaptation_folio(lm, rec["tokens"])
            sum_base += nb
            sum_sub += ns
            sum_wc += nwc
            sum_both += nbo
            q_wc += nwc
            q_both += nbo
            if mk > max_kraft:
                max_kraft = mk
        if (q_wc - q_both) > 0:
            sub_gt0_q += 1

    assert max_kraft < 1e-12, f"Kraft violation on {name}: {max_kraft}"
    b3 = tot_bpt[3] / tot_n
    b4 = tot_bpt[4] / tot_n
    b5 = tot_bpt[5] / tot_n
    d34 = b4 - b3
    d45 = b5 - b4
    sub_given_w = (sum_wc - sum_both) / tot_n
    w_given_sub = (sum_sub - sum_both) / tot_n

    return {
        "name": name,
        "family": family,
        "params": params,
        "n_tokens": tot_n,
        "mean_len": float(np.mean([len(w) for w in all_toks])),
        "vocab_V": len(vocab),
        "H2": round(h2, 4),
        "BPT_c3": round(b3, 4),
        "BPT_c4": round(b4, 4),
        "BPT_c5": round(b5, 4),
        "d34": round(d34, 4),
        "d45": round(d45, 4),
        "c5_lt_c4": c5_lt_c4,
        "dH_word_star": round(dh_word, 4),
        "InBif_dH_word": round(inbif_dh, 4),
        "Sub_given_W": round(sub_given_w, 4),
        "W_given_Sub": round(w_given_sub, 4),
        "Sub_gt0_quires": sub_gt0_q,
        "Stars_Iex": round(stars_iex, 4),
        "Stars_KW50": round(stars_kw50, 4),
        "Bif_CF": round(bif_cf, 4),
        "HerbalA_CF": round(cf_h, 4),
        "StarsB_CF": round(cf_s, 4),
        "Lossless": lossless,
        "ExpRatio": round(exp_ratio, 3) if exp_ratio is not None else None,
        "max_kraft_err": float(f"{max_kraft:.2e}"),
    }

# ============================================================
# 3. Historical Mechanism Generators & Reversible Ciphers
# ============================================================

# 3A. Voynich-like disjoint syllable pool for reversible historical ciphers
def build_voynich_disjoint_pool(zl3b_tokens, n_needed=350):
    """Build prefix-free / token-disjoint Voynich-phonotactic codewords."""
    freq = Counter(zl3b_tokens)
    # Pick genuine Voynich word types sorted by frequency (guaranteed Voynich phonotactics!)
    cands = [w for w, _ in freq.most_common() if 2 <= len(w) <= 8]
    # Ensure distinct
    pool = []
    seen = set()
    for w in cands:
        if w not in seen:
            pool.append(w)
            seen.add(w)
        if len(pool) >= n_needed:
            break
    return pool

def run_simonetta_homophonic_cipher(plain_words, template_records, voy_pool, m_hom=2, p_null=0.0,
                                    bifolio_drift=False, respace=False, seed=101):
    """
    15th-century Italian Diplomatic Homophonic + Null Cipher (Cicco Simonetta 1474 style).
    Maps each of 26 plaintext letters to `m_hom` DISJOINT Voynich-like syllable/word codes,
    plus a disjoint set of 12 null codes inserted at rate `p_null`.
    100% lossless round-trip verified!
    """
    rng = random.Random(seed)
    alphabet = "abcdefghijklmnopqrstuvwxyz"
    assert len(voy_pool) >= 26 * m_hom + 16
    enc_map = {}
    dec_map = {}
    pos = 0
    for ch in alphabet:
        codes = voy_pool[pos : pos + m_hom]
        pos += m_hom
        enc_map[ch] = codes
        for c in codes:
            dec_map[c] = ch
    null_codes = voy_pool[pos : pos + 12]
    for c in null_codes:
        dec_map[c] = ""  # null!

    # If respace=False: each plaintext word is encoded as a sequence of codes joined into 1 word?
    # Wait: if joined without delimiter, unique decodability requires prefix-free codes;
    # in 15th-century diplomatic ciphers (and Greshko Naibbe), each syllable code is a token OR
    # fixed-length / prefix-free 2-char syllable! Let's implement BOTH:
    # Mode 1 (respace=True, token-stream like Naibbe/diplomatic cipher): each letter -> 1 Voynich token,
    #         re-packed into template folios.
    # Mode 2 (respace=False, word-preserving): each letter -> 1 prefix-free 2-char Voynich-like bigram
    #         (using 10x26 or disjoint prefix-free syllables) so word boundaries match plaintext!
    if respace:
        need_total = sum(len(r["tokens"]) for r in template_records)
        # Generate bifolio weights if bifolio_drift
        qb_weights = {}
        out_recs = []
        p_idx = 0
        # Build flat character stream from plaintext words
        p_chars = [ch for w in plain_words for ch in w if ch in enc_map]
        orig_used = []
        decoded_chars = []
        for rec in template_records:
            qb = (rec["Q"], rec["B"])
            if bifolio_drift and qb not in qb_weights:
                # Per-bifolio preference across the m_hom homophones (still 100% uniquely decodable!)
                qb_weights[qb] = [math.exp(rng.gauss(0, 1.3)) for _ in range(m_hom)]
            wts = qb_weights.get(qb, [1.0] * m_hom)
            need = len(rec["tokens"])
            toks = []
            while len(toks) < need:
                if p_null > 0 and rng.random() < p_null:
                    toks.append(rng.choice(null_codes))
                else:
                    ch = p_chars[p_idx % len(p_chars)]
                    p_idx += 1
                    orig_used.append(ch)
                    code = rng.choices(enc_map[ch], weights=wts, k=1)[0]
                    toks.append(code)
            for t in toks:
                d = dec_map[t]
                if d:
                    decoded_chars.append(d)
            out_recs.append({**rec, "tokens": toks})
        assert decoded_chars == orig_used, "Simonetta respace round-trip FAILED!"
        c_len = sum(len(t) for r in out_recs for t in r["tokens"])
        exp_ratio = c_len / max(len(orig_used), 1)
        return out_recs, True, exp_ratio
    else:
        # Prefix-free 2-char Voynich-alphabet homophones (preserves plaintext word boundaries!)
        # Build disjoint 2-char syllables from top Voynich bigrams
        # Wait: 26 * m_hom distinct 2-char syllables need 26*m_hom pairs (max 16*16=256 for m<=8)
        voy_chars = list("eoaiydhckltqsrnmpf")  # 18 common EVA chars -> 324 distinct 2-char blocks!
        pairs = [a + b for a in voy_chars for b in voy_chars]
        # Order pairs by Voynich bigram realism
        rng_p = random.Random(seed + 7)
        rng_p.shuffle(pairs)
        pf_enc = {}
        pf_dec = {}
        p0 = 0
        for ch in alphabet:
            codes = pairs[p0 : p0 + m_hom]
            p0 += m_hom
            pf_enc[ch] = codes
            for c in codes:
                pf_dec[c] = ch
        pf_nulls = pairs[p0 : p0 + 12]
        for c in pf_nulls:
            pf_dec[c] = ""

        qb_weights = {}
        out_recs = []
        w_idx = 0
        orig_words = []
        dec_words = []
        for rec in template_records:
            qb = (rec["Q"], rec["B"])
            if bifolio_drift and qb not in qb_weights:
                qb_weights[qb] = [math.exp(rng.gauss(0, 1.3)) for _ in range(m_hom)]
            wts = qb_weights.get(qb, [1.0] * m_hom)
            toks = []
            for _ in range(len(rec["tokens"])):
                pw = plain_words[w_idx % len(plain_words)]
                w_idx += 1
                orig_words.append(pw)
                parts = []
                for ch in pw:
                    if ch in pf_enc:
                        parts.append(rng.choices(pf_enc[ch], weights=wts, k=1)[0])
                        if p_null > 0 and rng.random() < p_null:
                            parts.append(rng.choice(pf_nulls))
                cw = "".join(parts) if parts else pf_nulls[0]
                toks.append(cw)
                # Exact 2-char decode
                d_chs = []
                for k in range(0, len(cw), 2):
                    d_chs.append(pf_dec[cw[k : k + 2]])
                dec_words.append("".join(d_chs))
            out_recs.append({**rec, "tokens": toks})
        assert dec_words == orig_words, "Simonetta word-preserving round-trip FAILED!"
        c_len = sum(len(t) for r in out_recs for t in r["tokens"])
        p_len = sum(len(w) for w in orig_words)
        return out_recs, True, c_len / max(p_len, 1)

def run_alberti_disk_cipher(plain_words, template_records, cadence="bifolio", verbose_2char=False, seed=202):
    """
    15th-century Alberti Cipher Disk (1467) — Polyalphabetic substitution rotating at
    cadence in {'static', 'bifolio', 'folio', 'word'}.
    100% lossless round-trip verified!
    """
    rng = random.Random(seed)
    plain_alpha = "abcdefghijklmnopqrstuvwxyz"
    # Map plaintext alphabet onto Voynich character set (26 symbols) or 2-char Voynich syllables
    voy_alpha = list("eoaiydhckltqsrnmpfgvxzbjuw")
    if verbose_2char:
        # 26 high-frequency Voynich 2-char bigrams (all distinct, fixed-width 2 for lossless decode)
        voy_syms = ["ch","sh","qo","da","ol","al","ar","or","dy","ey","hy","ky","ty","py","fy",
                    "in","ai","ee","ok","ot","op","of","ek","et","od","ed"]
    else:
        voy_syms = voy_alpha

    # Permute outer disk once
    outer = voy_syms[:]
    rng.shuffle(outer)
    idx_map = {ch: i for i, ch in enumerate(plain_alpha)}
    sym_to_pos = {s: i for i, s in enumerate(outer)}

    out_recs = []
    w_idx = 0
    orig_words = []
    dec_words = []
    qb_shift = {}
    step_k = 0
    for f_i, rec in enumerate(template_records):
        qb = (rec["Q"], rec["B"])
        if qb not in qb_shift:
            qb_shift[qb] = rng.randrange(26)
        f_shift = rng.randrange(26)
        toks = []
        for _ in range(len(rec["tokens"])):
            pw = plain_words[w_idx % len(plain_words)]
            w_idx += 1
            orig_words.append(pw)
            if cadence == "static":
                sh = 0
            elif cadence == "bifolio":
                sh = qb_shift[qb]
            elif cadence == "folio":
                sh = f_shift
            elif cadence == "word":
                sh = step_k % 26
                step_k += 1
            else:
                raise ValueError(cadence)
            cw = "".join(outer[(idx_map[ch] + sh) % 26] for ch in pw if ch in idx_map)
            toks.append(cw)
            # Lossless decode
            step = 2 if verbose_2char else 1
            dw = "".join(plain_alpha[(sym_to_pos[cw[k : k + step]] - sh) % 26] for k in range(0, len(cw), step))
            dec_words.append(dw)
        out_recs.append({**rec, "tokens": toks})
    assert dec_words == orig_words, f"Alberti {cadence} round-trip FAILED!"
    c_len = sum(len(t) for r in out_recs for t in r["tokens"])
    p_len = sum(len(w) for w in orig_words)
    return out_recs, True, c_len / max(p_len, 1)

def load_naibbe_tables(csv_path):
    uni = defaultdict(dict)
    pre = defaultdict(dict)
    suf = defaultdict(dict)
    with open(csv_path, encoding="utf-8-sig") as f:
        for row in csv.DictReader(f):
            parts = row["code"].split("_")
            kind, tab, ch = parts[0], parts[1], parts[2]
            if kind == "unigram":
                uni[tab][ch] = row["glyphs"]
            elif kind == "prefix":
                pre[tab][ch] = row["glyphs"]
            elif kind == "suffix":
                suf[tab][ch] = row["glyphs"]
    return uni, pre, suf

def run_naibbe_variant(plain_words, template_records, naibbe_csv, mode="official_52", seed=303):
    """
    Exact Greshko (2025) Naibbe Cipher & Parametric Component Decomposition:
    - official_52: exact 6-table deck (20,8,8,8,4,4) + 17/36 respacing (unigram vs bigram)
    - bifolio_deck: physical bifolio ($Q,$B) shifts the 6-table deck weights (still 100% uniquely decodable!)
    - no_respace: keep plaintext word boundaries (split each word into 2-char/1-char Naibbe tokens)
    - short_1char_ablation: replace Naibbe's long Zattera strings with disjoint 2-char tokens (same 6 tables!)
    """
    rng = random.Random(seed)
    uni, pre, suf = load_naibbe_tables(naibbe_csv)
    tables = ["alpha", "beta1", "beta2", "beta3", "gamma1", "gamma2"]
    base_weights = [20.0, 8.0, 8.0, 8.0, 4.0, 4.0]
    valid_ch = sorted(uni["alpha"].keys())  # 21 Latin letters (j->i, k->c, w->u)
    norm_ch = {"j": "i", "k": "c", "w": "u"}

    if mode == "short_1char_ablation":
        # Replace long Zattera strings with unique short 2-char Voynich-like codes per (table, ch)
        # while keeping the exact same 6-table structure & 17/36 unigram/bigram split
        vc = list("eoaiydhckltqsrnmpf")
        pairs = [a + b for a in vc for b in vc]
        rng_p = random.Random(seed + 19)
        rng_p.shuffle(pairs)
        idx = 0
        uni_s, pre_s, suf_s = defaultdict(dict), defaultdict(dict), defaultdict(dict)
        for tab in tables:
            for ch in valid_ch:
                uni_s[tab][ch] = pairs[idx % len(pairs)]
                idx += 1
        # Keep disjoint 1-char prefix + 1-char suffix per table using disjoint subsets?
        # Use 2-char prefix + 1-char suffix = 3-char bigram token (strictly disjoint from 2-char unigram!)
        for tab in tables:
            for t_i, ch in enumerate(valid_ch):
                pre_s[tab][ch] = vc[(tables.index(tab) * 3 + t_i) % len(vc)] + vc[(t_i * 5 + 1) % len(vc)]
                suf_s[tab][ch] = vc[(t_i * 7 + tables.index(tab)) % len(vc)]
        uni, pre, suf = uni_s, pre_s, suf_s

    # Build reverse lookup for official Greshko tables to verify unique decodability!
    rev_map = {}
    ambiguous = set()
    for tab in tables:
        for ch, g in uni[tab].items():
            if g in rev_map and rev_map[g] != ch:
                ambiguous.add(g)
            rev_map[g] = ch
        for c1, g1 in pre[tab].items():
            for c2, g2 in suf[tab].items():
                g = g1 + g2
                if g in rev_map and rev_map[g] != c1 + c2:
                    ambiguous.add(g)
                rev_map[g] = c1 + c2

    # Clean plaintext stream into 21-letter Latin alphabet
    clean_words = []
    for w in plain_words:
        cw = "".join(norm_ch.get(ch, ch) for ch in w if norm_ch.get(ch, ch) in uni["alpha"])
        if cw:
            clean_words.append(cw)
    char_stream = "".join(clean_words)

    qb_wts = {}
    out_recs = []
    c_pos = 0
    w_pos = 0
    orig_plain = []
    dec_plain = []
    n_ambig_avoided = 0

    for rec in template_records:
        qb = (rec["Q"], rec["B"])
        if mode == "bifolio_deck" and qb not in qb_wts:
            qb_wts[qb] = [w * math.exp(rng.gauss(0, 1.4)) for w in base_weights]
        wts = qb_wts.get(qb, base_weights)
        need = len(rec["tokens"])
        toks = []
        if mode == "no_respace":
            while len(toks) < need:
                pw = clean_words[w_pos % len(clean_words)]
                w_pos += 1
                i = 0
                while i < len(pw) and len(toks) < need:
                    tab = rng.choices(tables, weights=wts, k=1)[0]
                    if i + 2 <= len(pw):
                        c1, c2 = pw[i], pw[i + 1]
                        g = pre[tab][c1] + suf[tab][c2]
                        orig_plain.append(c1 + c2)
                        toks.append(g)
                        i += 2
                    else:
                        c1 = pw[i]
                        g = uni[tab][c1]
                        orig_plain.append(c1)
                        toks.append(g)
                        i += 1
        else:
            while len(toks) < need:
                # Greshko 17/36 unigram vs 19/36 bigram respacing
                is_uni = rng.random() < (17.0 / 36.0)
                if is_uni:
                    c1 = char_stream[c_pos % len(char_stream)]
                    c_pos += 1
                    for _ in range(10):
                        tab = rng.choices(tables, weights=wts, k=1)[0]
                        g = uni[tab][c1]
                        if g not in ambiguous:
                            break
                        n_ambig_avoided += 1
                    orig_plain.append(c1)
                    toks.append(g)
                else:
                    c1 = char_stream[c_pos % len(char_stream)]
                    c2 = char_stream[(c_pos + 1) % len(char_stream)]
                    c_pos += 2
                    for _ in range(10):
                        tab = rng.choices(tables, weights=wts, k=1)[0]
                        g = pre[tab][c1] + suf[tab][c2]
                        if g not in ambiguous:
                            break
                        n_ambig_avoided += 1
                    orig_plain.append(c1 + c2)
                    toks.append(g)
        for t in toks:
            dec_plain.append(rev_map.get(t, "?"))
        out_recs.append({**rec, "tokens": toks})

    orig_str = "".join(orig_plain)
    dec_str = "".join(dec_plain)
    is_lossless = (orig_str == dec_str)
    c_len = sum(len(t) for r in out_recs for t in r["tokens"])
    return out_recs, is_lossless, c_len / max(len(orig_str), 1)

def run_medieval_latin_abbreviation(plain_words, template_records, intensity=0.5, bifolio_drift=False, seed=404):
    """
    Authentic Medieval Latin Cappelli Diplomatic Abbreviation / Contraction Sweep:
    Applies standard medieval scribal contractions/suspensions at probability `intensity`:
    - endings: -us, -is, -um, -em, -am, -er, -re, -nt, -tur, -que, -bus, -tion, -ment
    - prefixes: pro-, per-, pre-, con-, com-, dis-
    - medial nasal suspension (m/n before consonant) and medial vowel syncope.
    Optionally adds bifolio-level orthographic/abbreviation preference drift.
    """
    rng = random.Random(seed)
    suffix_rules = [
        ("tionem", "t"), ("tione", "t"), ("tio", "t"), ("mentum", "m"), ("tur", "t"),
        ("bus", "b"), ("que", "q"), ("rum", "r"), ("unt", "t"), ("ant", "t"), ("ent", "t"),
        ("um", "9"), ("us", "9"), ("is", "3"), ("em", "e"), ("am", "a"), ("er", "r"), ("re", "r")
    ]
    prefix_rules = [("pro", "p"), ("per", "p"), ("pre", "p"), ("con", "c"), ("com", "c"), ("sub", "s")]

    def abbrev_word(w, p_app, qb_pref=None):
        if p_app <= 0.0 or len(w) <= 2:
            return w
        res = w
        # 1. Prefix suspension
        for pref, rep in prefix_rules:
            if res.startswith(pref) and len(res) > len(pref) + 1:
                if rng.random() < p_app * (qb_pref[0] if qb_pref else 1.0):
                    res = rep + res[len(pref):]
                    break
        # 2. Suffix suspension (map abbreviation marks to single ASCII letters 'z'/'x' to keep clean alpha)
        for suf, rep in suffix_rules:
            if res.endswith(suf) and len(res) > len(suf) + 1:
                if rng.random() < p_app * (qb_pref[1] if qb_pref else 1.0):
                    rep_a = "x" if rep == "9" else ("z" if rep == "3" else rep)
                    res = res[:-len(suf)] + rep_a
                    break
        # 3. Nasal macron elision (m/n before consonant)
        if len(res) > 3 and rng.random() < p_app * 0.85:
            res = re.sub(r"([aeiou])[mn]([bcdfghklpqrstv])", r"\1\2", res)
        # 4. Medial vowel syncope at high intensity (>0.5)
        if p_app > 0.5 and len(res) > 4:
            p_v = (p_app - 0.5) * 1.4
            chars = [res[0]]
            for ch in res[1:-1]:
                if ch in "aeiou" and rng.random() < p_v:
                    continue
                chars.append(ch)
            chars.append(res[-1])
            res = "".join(chars)
        return res

    qb_prefs = {}
    out_recs = []
    w_idx = 0
    orig_len = 0
    new_len = 0
    for rec in template_records:
        qb = (rec["Q"], rec["B"])
        if bifolio_drift and qb not in qb_prefs:
            qb_prefs[qb] = (rng.uniform(0.4, 1.5), rng.uniform(0.4, 1.5))
        pref = qb_prefs.get(qb, None)
        toks = []
        for _ in range(len(rec["tokens"])):
            pw = plain_words[w_idx % len(plain_words)]
            w_idx += 1
            orig_len += len(pw)
            aw = abbrev_word(pw, intensity, pref)
            new_len += len(aw)
            toks.append(aw)
        out_recs.append({**rec, "tokens": toks})
    return out_recs, False, new_len / max(orig_len, 1)

def run_timm_schinner_2d(zl3b_records, p_copy=0.10, window_w=40, p_mut=0.55, seed=505):
    """
    Timm & Schinner (2020) Self-Citation Generator — Full 2D Parameter Sweep:
    - Generates words from a Voynich character-bigram base distribution
    - With probability `p_copy`, copies a word from the recent window `W` (or current folio/bifolio)
      and applies 0 or 1 Voynich-style glyph substitution/insertion/deletion (`p_mut`).
    """
    rng = random.Random(seed)
    all_toks = [t for r in zl3b_records for t in r["tokens"]]
    # Fit base char bigram table from real Voynich
    bg = defaultdict(Counter)
    for w in all_toks:
        s = "#" + w + "$"
        for a, b in zip(s, s[1:]):
            bg[a][b] += 1
    bg_choices = {a: (list(cnt.keys()), list(cnt.values())) for a, cnt in bg.items()}
    # Common Timm-style single-char substitution pairs (EVA visually/statistically close)
    sub_pairs = {
        "o": ["a", "y", "e"], "a": ["o", "e"], "e": ["o", "i", "a"],
        "y": ["n", "r", "l", "d"], "d": ["l", "r", "s", "t"], "k": ["t", "p", "f"],
        "t": ["k", "d", "p"], "c": ["s", "e"], "s": ["c", "d", "l"],
        "l": ["r", "d", "n"], "r": ["l", "n", "s"], "n": ["r", "m", "y"],
    }

    def gen_fresh():
        for _ in range(10):
            cur = "#"
            out = []
            while len(out) < 11:
                ks, ws = bg_choices[cur]
                nxt = rng.choices(ks, weights=ws, k=1)[0]
                if nxt == "$":
                    break
                out.append(nxt)
                cur = nxt
            if len(out) >= 2:
                return "".join(out)
        return "daiin"

    def mutate(w):
        if len(w) <= 1 or rng.random() > p_mut:
            return w
        op = rng.random()
        pos = rng.randrange(len(w))
        if op < 0.65:
            ch = w[pos]
            rep = rng.choice(sub_pairs.get(ch, ["o", "e", "y", "a"]))
            return w[:pos] + rep + w[pos + 1:]
        elif op < 0.85 and len(w) < 10:
            prev = w[pos - 1] if pos > 0 else "#"
            ks, ws = bg_choices.get(prev, (["o", "e", "y"], [1, 1, 1]))
            ins = rng.choices(ks, weights=ws, k=1)[0]
            if ins == "$":
                ins = "y"
            return w[:pos] + ins + w[pos:]
        elif len(w) > 2:
            return w[:pos] + w[pos + 1:]
        return w

    out_recs = []
    qb_mem = defaultdict(list)
    for rec in zl3b_records:
        qb = (rec["Q"], rec["B"])
        folio_mem = []
        toks = []
        for _ in range(len(rec["tokens"])):
            mem = qb_mem[qb] if window_w == "bifolio" else (folio_mem if window_w == "folio" else folio_mem[-window_w:])
            if mem and rng.random() < p_copy:
                src = rng.choice(mem)
                w = mutate(src)
            else:
                w = gen_fresh()
            toks.append(w)
            folio_mem.append(w)
            qb_mem[qb].append(w)
        out_recs.append({**rec, "tokens": toks})
    return out_recs, False, None

def run_rugg_cardan_grille(zl3b_records, plain_words, mode="rugg_static", grid_n=20, payload_frac=0.25, seed=606):
    """
    Dual-Mode Cardan Grille:
    - rugg_static / rugg_bifolio: Rugg (2004) meaningless syllable table (grid_n x grid_n) of
      prefix/core/suffix chunks read through 3-aperture sliding grille; in rugg_bifolio, each bifolio
      biases which rows/columns of the table are active.
    - cardan_stego: Authentic Cardan (1550) steganographic grille hiding real Medieval Latin plaintext
      at `payload_frac` of slots (encoded via disjoint Voynich-like codewords) amidst Voynich-like filler
      (100% lossless extraction via the grille aperture mask!).
    """
    rng = random.Random(seed)
    all_toks = [t for r in zl3b_records for t in r["tokens"]]
    # Extract realistic prefix/core/suffix chunks from real Voynich
    prefs = [w[:2] for w in all_toks if len(w) >= 4]
    cores = [w[1:-1] for w in all_toks if 3 <= len(w) <= 6]
    sufs = [w[-2:] for w in all_toks if len(w) >= 4]
    p_cnt, c_cnt, s_cnt = Counter(prefs), Counter(cores), Counter(sufs)
    top_p = [k for k, _ in p_cnt.most_common(grid_n)]
    top_c = [k for k, _ in c_cnt.most_common(grid_n)]
    top_s = [k for k, _ in s_cnt.most_common(grid_n)]

    if mode in ("rugg_static", "rugg_bifolio"):
        # Build grid_n x grid_n table where each cell holds (pref, core, suf)
        grid = [[(rng.choice(top_p), rng.choice(top_c), rng.choice(top_s)) for _ in range(grid_n)] for _ in range(grid_n)]
        # Fixed 3-aperture grille offsets
        apertures = [(0, 0), (1, 2), (2, 1)]
        qb_rows = {}
        out_recs = []
        for rec in zl3b_records:
            qb = (rec["Q"], rec["B"])
            if mode == "rugg_bifolio" and qb not in qb_rows:
                # Bifolio focuses on a subset of rows/cols (shifted grille sheet)
                qb_rows[qb] = [math.exp(rng.gauss(0, 1.4)) for _ in range(grid_n)]
            rwts = qb_rows.get(qb, [1.0] * grid_n)
            toks = []
            for _ in range(len(rec["tokens"])):
                r0 = rng.choices(range(grid_n), weights=rwts, k=1)[0]
                c0 = rng.randrange(grid_n)
                parts = []
                for dr, dc in apertures:
                    cell = grid[(r0 + dr) % grid_n][(c0 + dc) % grid_n]
                    # Take prefix from aperture 0, core from 1, suffix from 2 (sometimes omit 1)
                    if dr == 0:
                        parts.append(cell[0])
                    elif dr == 1 and rng.random() < 0.7:
                        parts.append(cell[1][:2])
                    elif dr == 2:
                        parts.append(cell[2])
                toks.append("".join(parts))
            out_recs.append({**rec, "tokens": toks})
        return out_recs, False, None
    else:
        # Cardan 1550 steganographic grille: deterministic mask places encoded plaintext tokens at
        # known grille positions (payload_frac) and null Voynich-bigram carrier words elsewhere.
        # Plaintext is encoded via 1-to-1 reversible Voynich-word map per letter (100% lossless via mask!).
        pool = build_voynich_disjoint_pool(all_toks, 120)
        alphabet = "abcdefghijklmnopqrstuvwxyz"
        enc = {ch: pool[i] for i, ch in enumerate(alphabet)}
        dec = {pool[i]: ch for i, ch in enumerate(alphabet)}
        # Filler generator from real Voynich char bigram
        bg = defaultdict(Counter)
        for w in all_toks:
            s = "#" + w + "$"
            for a, b in zip(s, s[1:]):
                bg[a][b] += 1
        bg_c = {a: (list(cnt.keys()), list(cnt.values())) for a, cnt in bg.items()}
        def gen_filler():
            cur, out = "#", []
            while len(out) < 9:
                ks, ws = bg_c[cur]
                nxt = rng.choices(ks, weights=ws, k=1)[0]
                if nxt == "$":
                    break
                out.append(nxt)
                cur = nxt
            return "".join(out) if out else "ol"

        p_chars = [ch for w in plain_words for ch in w if ch in enc]
        p_idx = 0
        orig_ch, dec_ch = [], []
        out_recs = []
        step_period = max(1, int(round(1.0 / payload_frac)))
        g_idx = 0
        for rec in zl3b_records:
            toks = []
            for _ in range(len(rec["tokens"])):
                if g_idx % step_period == 0:
                    ch = p_chars[p_idx % len(p_chars)]
                    p_idx += 1
                    orig_ch.append(ch)
                    code = enc[ch]
                    toks.append(code)
                    dec_ch.append(dec[code])
                else:
                    toks.append(gen_filler())
                g_idx += 1
            out_recs.append({**rec, "tokens": toks})
        assert dec_ch == orig_ch, "Cardan stego round-trip FAILED!"
        c_len = sum(len(t) for r in out_recs for t in r["tokens"])
        return out_recs, True, c_len / max(len(orig_ch), 1)

# ============================================================
# 4. Main Execution
# ============================================================
def main():
    t0 = time.time()
    zl3b_recs, quires = parse_ivtff(os.path.join(DATA_DIR, "ZL3b-n.txt"))
    it2a_recs, it_quires = parse_ivtff(os.path.join(DATA_DIR, "IT2a-n.txt"))
    # Align IT2a to same 16 quires
    it2a_recs = [r for r in it2a_recs if r["Q"] in quires]
    print(f"Loaded ZL3b: {len(zl3b_recs)} folios, {sum(len(r['tokens']) for r in zl3b_recs)} tokens, {len(quires)} quires: {quires}")

    dante_words = load_gutenberg_words(os.path.join(DATA_DIR, "italian_dante_pg1012.txt"))
    kempis_words = load_gutenberg_words(os.path.join(DATA_DIR, "latin_kempis_pg1653.txt"))
    apicius_words = load_gutenberg_words(os.path.join(DATA_DIR, "latin_apicius_pg16439.txt"))
    med_latin = kempis_words + apicius_words
    zl3b_all = [t for r in zl3b_recs for t in r["tokens"]]
    voy_pool = build_voynich_disjoint_pool(zl3b_all, 350)
    naibbe_csv = os.path.join(DATA_DIR, "naibbe_tables.csv")

    # Also load official Greshko Pliny ciphertext
    pliny_raw = open(os.path.join(DATA_DIR, "naibbe_pliny_pub.txt"), encoding="utf-8", errors="replace").read()
    pliny_toks = [re.sub(r"[^a-z]", "", w.lower()) for w in pliny_raw.split()]
    pliny_toks = [w for w in pliny_toks if w]

    results = []
    def add_eval(name, fam, params, recs, lossless=None, exp_ratio=None):
        res = evaluate_corpus(name, fam, params, recs, quires, lossless=lossless, exp_ratio=exp_ratio)
        results.append(res)
        print(f"  [{fam:14s}] {name:30s} | H2={res['H2']:.2f} d34={res['d34']:+.3f} c5<4={res['c5_lt_c4']:2d}/{len(quires)} "
              f"dHw={res['dH_word_star']:.3f} inB={res['InBif_dH_word']:.3f} "
              f"Sub|W={res['Sub_given_W']:+.3f} W|Sub={res['W_given_Sub']:+.3f} "
              f"Iex={res['Stars_Iex']:.3f} KW={res['Stars_KW50']:.2f} CF={res['Bif_CF']:+.3f} "
              f"Loss={str(res['Lossless']):5s} Exp={res['ExpRatio']}")

    print("\n=== 0. Real Voynich & Natural Language Anchors ===")
    add_eval("REAL_Voynich_ZL3b", "Real_Voynich", "EVA v3b", zl3b_recs)
    add_eval("REAL_Voynich_IT2a", "Real_Voynich", "EVA v2a", it2a_recs)
    add_eval("NL_MedievalLatin_15c", "Natural_Lang", "Kempis+Apicius", pack_into_geometry(med_latin, zl3b_recs))
    add_eval("NL_Italian_Dante_14c", "Natural_Lang", "Dante", pack_into_geometry(dante_words, zl3b_recs))

    print("\n=== 1. Family A: 15th-c. Simonetta Homophonic + Null Cipher Sweep (Lossless) ===")
    for m_hom in (1, 2, 4, 8):
        recs, ok, er = run_simonetta_homophonic_cipher(dante_words, zl3b_recs, voy_pool, m_hom=m_hom, p_null=0.0, bifolio_drift=False, respace=True, seed=100+m_hom)
        add_eval(f"Simonetta_Tok_m{m_hom}_Static", "Simonetta_Hom", f"m={m_hom},null=0,static", recs, ok, er)
    for m_hom in (2, 4, 8):
        recs, ok, er = run_simonetta_homophonic_cipher(dante_words, zl3b_recs, voy_pool, m_hom=m_hom, p_null=0.0, bifolio_drift=True, respace=True, seed=120+m_hom)
        add_eval(f"Simonetta_Tok_m{m_hom}_BifDrift", "Simonetta_Hom", f"m={m_hom},null=0,bif", recs, ok, er)
    for p_null in (0.20, 0.45):
        recs, ok, er = run_simonetta_homophonic_cipher(dante_words, zl3b_recs, voy_pool, m_hom=4, p_null=p_null, bifolio_drift=True, respace=True, seed=140+int(p_null*100))
        add_eval(f"Simonetta_Tok_m4_Null{int(p_null*100)}_Bif", "Simonetta_Hom", f"m=4,null={p_null},bif", recs, ok, er)
    for m_hom in (1, 4):
        recs, ok, er = run_simonetta_homophonic_cipher(med_latin, zl3b_recs, voy_pool, m_hom=m_hom, p_null=0.0, bifolio_drift=True, respace=False, seed=160+m_hom)
        add_eval(f"Simonetta_Word2c_m{m_hom}_Bif", "Simonetta_Hom", f"2char,m={m_hom},bif", recs, ok, er)

    print("\n=== 2. Family B: Alberti 1467 Polyalphabetic Cipher Disk Sweep (Lossless) ===")
    for cad in ("static", "bifolio", "folio", "word"):
        recs, ok, er = run_alberti_disk_cipher(dante_words, zl3b_recs, cadence=cad, verbose_2char=False, seed=200)
        add_eval(f"Alberti1c_{cad}", "Alberti_Disk", f"1char,{cad}", recs, ok, er)
    for cad in ("bifolio", "word"):
        recs, ok, er = run_alberti_disk_cipher(dante_words, zl3b_recs, cadence=cad, verbose_2char=True, seed=210)
        add_eval(f"Alberti2c_{cad}", "Alberti_Disk", f"2char,{cad}", recs, ok, er)

    print("\n=== 3. Family C: Greshko (2025) Naibbe Cipher Component Decomposition ===")
    add_eval("Naibbe_Official_PlinyPub", "Naibbe_2025", "published Pliny", pack_into_geometry(pliny_toks, zl3b_recs), True, 3.0)
    for mode in ("official_52", "bifolio_deck", "no_respace", "short_1char_ablation"):
        recs, ok, er = run_naibbe_variant(med_latin, zl3b_recs, naibbe_csv, mode=mode, seed=300)
        add_eval(f"Naibbe_Lat_{mode}", "Naibbe_2025", mode, recs, ok, er)

    print("\n=== 4. Family D: Authentic Medieval Latin Cappelli Abbreviation Sweep ===")
    for inten in (0.25, 0.50, 0.75, 1.00):
        recs, ok, er = run_medieval_latin_abbreviation(med_latin, zl3b_recs, intensity=inten, bifolio_drift=False, seed=400+int(inten*100))
        add_eval(f"MedLatin_Abbrev_{int(inten*100)}pct", "Med_Abbrev", f"inten={inten}", recs, ok, er)
    recs, ok, er = run_medieval_latin_abbreviation(med_latin, zl3b_recs, intensity=1.00, bifolio_drift=True, seed=499)
    add_eval("MedLatin_Abbrev_100pct_Bif", "Med_Abbrev", "inten=1.0,bif", recs, ok, er)

    print("\n=== 5. Family E: Timm-Schinner (2020) Self-Citation 2D Sweep ===")
    for pc in (0.03, 0.08, 0.16, 0.30):
        for win in (15, "folio", "bifolio"):
            recs, ok, er = run_timm_schinner_2d(zl3b_recs, p_copy=pc, window_w=win, p_mut=0.55, seed=500+int(pc*100))
            add_eval(f"Timm2D_p{int(pc*100)}_W{win}", "Timm_2020", f"p={pc},W={win}", recs, ok, er)

    print("\n=== 6. Family F: Rugg (2004) / Cardan (1550) Dual-Mode Grille Sweep ===")
    for gn in (12, 24, 36):
        recs, ok, er = run_rugg_cardan_grille(zl3b_recs, med_latin, mode="rugg_static", grid_n=gn, seed=600+gn)
        add_eval(f"Rugg_Static_G{gn}", "Rugg_Cardan", f"static,G={gn}", recs, ok, er)
    for gn in (16, 30):
        recs, ok, er = run_rugg_cardan_grille(zl3b_recs, med_latin, mode="rugg_bifolio", grid_n=gn, seed=640+gn)
        add_eval(f"Rugg_Bifolio_G{gn}", "Rugg_Cardan", f"bif,G={gn}", recs, ok, er)
    for pf in (0.10, 0.25, 0.50):
        recs, ok, er = run_rugg_cardan_grille(zl3b_recs, med_latin, mode="cardan_stego", payload_frac=pf, seed=680+int(pf*100))
        add_eval(f"Cardan1550_Stego_{int(pf*100)}pct", "Rugg_Cardan", f"stego={pf}", recs, ok, er)

    # Compute standardized 8-axis Pareto L2 distance to REAL_Voynich_ZL3b
    # Axes: H2, d34, d45, dH_word_star, InBif_dH_word, Sub_given_W, W_given_Sub, Stars_KW50 (plus Stars_Iex, Bif_CF -> 10 axes!)
    axes = ["H2", "d34", "d45", "dH_word_star", "InBif_dH_word", "Sub_given_W", "W_given_Sub", "Stars_Iex", "Stars_KW50", "Bif_CF"]
    scales = {"H2": 0.4, "d34": 0.3, "d45": 0.15, "dH_word_star": 0.10, "InBif_dH_word": 0.10,
              "Sub_given_W": 0.10, "W_given_Sub": 0.15, "Stars_Iex": 0.08, "Stars_KW50": 0.10, "Bif_CF": 0.015}
    ref = results[0]
    for r in results:
        dist2 = sum(((r[a] - ref[a]) / scales[a]) ** 2 for a in axes)
        r["Pareto_L2_10axis"] = round(math.sqrt(dist2 / len(axes)), 3)
        # Count pass on 6 strict Voynich barrier criteria:
        # B1: H2 <= 2.50, B2: c5_lt_c4 == 0 (or d34 >= -0.25), B3: dH_word_star <= 0.06 & InBif_dH_word <= 0.08,
        # B4: Sub_given_W >= +0.10, B5: W_given_Sub <= +0.20, B6: Stars_Iex >= 0.08 & Stars_KW50 <= 0.22
        b1 = r["H2"] <= 2.50
        b2 = (r["c5_lt_c4"] == 0) and (r["d34"] >= -0.25)
        b3 = (r["dH_word_star"] <= 0.06) and (r["InBif_dH_word"] <= 0.08)
        b4 = r["Sub_given_W"] >= 0.10
        b5 = (r["W_given_Sub"] <= 0.20) and (r["Sub_given_W"] > r["W_given_Sub"])
        b6 = (r["Stars_Iex"] >= 0.08) and (r["Stars_KW50"] <= 0.22)
        r["Barriers_Passed"] = int(b1) + int(b2) + int(b3) + int(b4) + int(b5) + int(b6)
        r["Barrier_Flags"] = "".join([
            "H" if b1 else ".", "O" if b2 else ".", "S" if b3 else ".",
            "D" if b4 else ".", "R" if b5 else ".", "M" if b6 else "."
        ])

    # Sort summary printout by Pareto_L2_10axis
    print("\n=== SUMMARY RANKED BY 10-AXIS PARETO L2 ===")
    for r in sorted(results, key=lambda x: x["Pareto_L2_10axis"]):
        print(f"  L2={r['Pareto_L2_10axis']:5.3f} [{r['Barriers_Passed']}/6 {r['Barrier_Flags']}] {r['name']:30s} ({r['family']})")

    out_path = os.path.join(DATA_DIR, "exp1_results.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved {len(results)} configs to {out_path} in {time.time()-t0:.1f}s")

if __name__ == "__main__":
    main()
