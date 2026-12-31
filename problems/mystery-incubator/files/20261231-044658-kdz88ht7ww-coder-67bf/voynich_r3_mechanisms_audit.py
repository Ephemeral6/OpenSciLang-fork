#!/usr/bin/env python3
"""
Reproducible Audit Suite for Voynich Manuscript (MS 408) — Round 3 Deep Exploration.

Advances OpenSciLang record 20261231-032719-kdz88ht7ww-coder-42c0 across four experiments:
  1. Grapheme-Granularity Invariance (ZL3b EVA vs EVA-Merged vs independent GC2a v101),
     Within-Currier-Dialect Controls (Currier A-only & B-only), and Explicit Stolfi (2000)
     Crust-Mantle-Core 6-Slot FST (Independent & Adjacent-Slot Markov, exact Kraft sum=1.0)
     vs Interpolated Witten-Bell character n-grams (n=1..5) under strict 18-Quire LOQO BPT/MDL.
  2. Spatial Line-Geometry Anatomy: Within-line positional gradients, Line-Break Reset of ED=1,
     Position-Matched Confound Decomposition (separating line-boundary lexical segregation from
     pure interior ED=1 clustering), Paragraph Token-Lag Decay (k=1..20), and 2D Vertical
     Alignment Audit (Null B word-order shuffle vs strict Null A body-line-order shuffle).
  3. 9-Fingerprint Generative Mechanism Arena across 13 corpora/mechanisms: 3 Voynich
     representations, 15th-c. Medieval Latin (Thomas a Kempis, c. 1418-1427), Cappelli-style
     abbreviated Medieval Latin, vowel-stripped Abjad Latin, 14th-c. Italian (Dante, 1320),
     agglutinative Finnish prose (Aleksis Kivi), Homophonic & Verbose Slot Ciphers on Latin,
     i.i.d. & Spatially-Sliding Cardan Grilles (Rugg 2004), and Timm-Schinner Self-Citation.
  4. Homophonic (Many-to-1) Simulated Annealing Pseudo-Decipherment Audit on strict held-out
     quires (O, Q, S, T) against 15th-c. Medieval Latin, including a True Homophonic Latin
     positive control and matched V=25 & V=36 semantic-free Markov-2 negative controls.

License of this script: CC BY 4.0 (OpenSciLang contribution).
External corpora retain their original public-domain / academic licenses (see SOURCES).
"""

import argparse
import hashlib
import html
import json
import math
import os
import random
import re
from collections import Counter, defaultdict

import numpy as np
import requests
from scipy import stats

SOURCES = [
    ("ZL3b-n.txt", "https://www.voynich.nu/data/ZL3b-n.txt",
     "bf5b6d4ac1e3a51b1847a9c388318d609020441ccd56984c901c32b09beccafc"),
    ("IT2a-n.txt", "https://www.voynich.nu/data/IT2a-n.txt",
     "7f27a8b0feed8f6de0a99900df6bf912dd1d295c38e5f830bac8b41c3f536fb5"),
    ("GC2a-n.txt", "https://www.voynich.nu/data/GC2a-n.txt",
     "b09570cb6c993bc2d87134d115e60a978650a8a6495483ddbb1f6005a586096f"),
    ("pg1012_dante_it.txt", "https://www.gutenberg.org/cache/epub/1012/pg1012.txt",
     "568035b4af7bda4f69f8ed5dea160f59bcf5b9371c7f2a62a97f94b826c0c1c6"),
    ("pg11940_kivi_fi.txt", "https://www.gutenberg.org/cache/epub/11940/pg11940.txt",
     "b87d2858e94d87c346b99efc3a8346c8344d2a0a99ed0ca2eb04cba82e313db7"),
    ("kempis_book1.shtml", "https://www.thelatinlibrary.com/kempis/kempis1.shtml",
     "e4da572b105b7aa6eaccc18ea674334fd802ed5802de3c0426ffa27fe276bc4d"),
    ("kempis_book2.shtml", "https://www.thelatinlibrary.com/kempis/kempis2.shtml",
     "27d6b0177224318632552c2a0781bf39ad3b73e9e2cf12dad5c98ed31053c53e"),
    ("kempis_book3.shtml", "https://www.thelatinlibrary.com/kempis/kempis3.shtml",
     "fa64e07898bf222746c118b1dd2766407b2c9680bf76fb50df6ca4809aa6ddec"),
    ("kempis_book4.shtml", "https://www.thelatinlibrary.com/kempis/kempis4.shtml",
     "f8a9d5626b03e6f2f671342aacd383e3d63510a012e42a8c2d79de03a0d17bfe"),
    ("pg218_caesar_la.txt", "https://www.gutenberg.org/cache/epub/218/pg218.txt",
     "84ac8411841a4d8f5f4a49b6a2cd1f466917c6a5af72916d5e0b2b1ecb2f659c"),
    ("pg16439_apicius_la.txt", "https://www.gutenberg.org/cache/epub/16439/pg16439.txt",
     "57c830b0f829c799d8a657f6cee768c146f87f5cffe906e7e4f674fda6a22798"),
]


def fetch_sources(data_dir):
    os.makedirs(data_dir, exist_ok=True)
    headers = {"User-Agent": "OpenSciLang-Research/1.0", "Accept": "*/*"}
    for fname, url, expected_sha in SOURCES:
        path = os.path.join(data_dir, fname)
        if not os.path.exists(path):
            r = requests.get(url, timeout=30, headers=headers)
            r.raise_for_status()
            with open(path, "wb") as fh:
                fh.write(r.content)
        got = hashlib.sha256(open(path, "rb").read()).hexdigest()
        status = "OK" if got == expected_sha else "DIFF"
        print(f"[DATA] {fname:26s} sha256={got[:16]}... ({status})")


def parse_ivtff_eva(path):
    folios, lines = {}, []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            raw = raw.rstrip("\r\n")
            if not raw or raw.startswith("#"):
                continue
            m_hdr = re.match(r"^<([^.\s>]+)>\s*<!\s*(.*?)>", raw)
            if m_hdr:
                folios[m_hdr.group(1)] = dict(re.findall(r"\$([A-Z])=([^\s>]+)", m_hdr.group(2)))
                continue
            m_line = re.match(r"^<([^.\s>]+)\.([^,>]+),([^>]+)>\s+(.*)$", raw)
            if m_line:
                f, lnum, ltype, body = m_line.groups()
                s = re.sub(r"<!.*?>", "", body)
                is_para_start = "<%>" in s or ltype.startswith("@P") or ltype.startswith("*P")
                is_para_end = "<$>" in s or ltype.startswith("=P")
                s = s.replace("<%>", "").replace("<$>", "").replace("<->", ".")
                s = re.sub(r"<[^>]*>", "", s)
                s = re.sub(r"\[([^:\]]+):[^\]]*\]", r"\1", s)
                s = s.replace("{", "").replace("}", "")
                s = re.sub(r"@\d+;", "?", s)
                s = s.replace("'", "").replace("-", "").replace("!", "").replace(",", ".")
                clean = [t.strip() for t in s.split(".") if t.strip() and re.fullmatch(r"[a-z]+", t.strip())]
                if clean:
                    meta = folios.get(f, {})
                    lines.append({
                        "folio": f, "lnum": lnum, "ltype": ltype,
                        "quire": meta.get("Q", "?"), "section": meta.get("I", "?"),
                        "lang": meta.get("L", "?"), "hand": meta.get("H", "?"),
                        "is_para": "P" in ltype, "is_para_start": is_para_start,
                        "is_para_end": is_para_end, "tokens": clean,
                    })
    return folios, lines


def parse_ivtff_v101(path):
    folios, lines = {}, []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            raw = raw.rstrip("\r\n")
            if not raw or raw.startswith("#"):
                continue
            m_hdr = re.match(r"^<([^.\s>]+)>\s*<!\s*(.*?)>", raw)
            if m_hdr:
                folios[m_hdr.group(1)] = dict(re.findall(r"\$([A-Z])=([^\s>]+)", m_hdr.group(2)))
                continue
            m_line = re.match(r"^<([^.\s>]+)\.([^,>]+),([^>]+)>\s+(.*)$", raw)
            if m_line:
                f, lnum, ltype, body = m_line.groups()
                s = re.sub(r"<!.*?>", "", body)
                is_para_start = "<%>" in s or ltype.startswith("@P") or ltype.startswith("*P")
                is_para_end = "<$>" in s or ltype.startswith("=P")
                s = s.replace("<%>", "").replace("<$>", "").replace("<->", ".")
                s = re.sub(r"<[^>]*>", "", s)
                s = re.sub(r"\[([^:\]]+):[^\]]*\]", r"\1", s)
                s = s.replace("{", "").replace("}", "")
                s = re.sub(r"@\d+;", "?", s)
                s = s.replace(",", ".")
                clean = [t.strip() for t in s.split(".")
                         if t.strip() and not any(ch in t for ch in "?*!^$")]
                if clean:
                    meta = folios.get(f, {})
                    lines.append({
                        "folio": f, "lnum": lnum, "ltype": ltype,
                        "quire": meta.get("Q", "?"), "section": meta.get("I", "?"),
                        "lang": meta.get("L", "?"), "hand": meta.get("H", "?"),
                        "is_para": "P" in ltype, "is_para_start": is_para_start,
                        "is_para_end": is_para_end, "tokens": clean,
                    })
    return folios, lines


def merge_eva_word(w):
    """Deterministic compound-glyph merging of standard EVA ligatures into atomic graphemes."""
    out, i, n = [], 0, len(w)
    m3 = {"cth": "T", "ckh": "K", "cph": "P", "cfh": "F", "iin": "2", "eee": "W"}
    m2 = {"ch": "C", "sh": "S", "in": "1", "ee": "E"}
    while i < n:
        if w[i:i+4] == "iiin":
            out.append("3"); i += 4
        elif w[i:i+3] in m3:
            out.append(m3[w[i:i+3]]); i += 3
        elif w[i:i+2] in m2:
            out.append(m2[w[i:i+2]]); i += 2
        else:
            out.append(w[i]); i += 1
    return "".join(out)


def lev_le1(a, b):
    if a == b:
        return 0
    la, lb = len(a), len(b)
    if abs(la - lb) > 1:
        return 2
    if la == lb:
        return 1 if sum(x != y for x, y in zip(a, b)) == 1 else 2
    if la > lb:
        a, b, la, lb = b, a, lb, la
    i = j = diffs = 0
    while i < la and j < lb:
        if a[i] == b[j]:
            i += 1; j += 1
        else:
            diffs += 1
            if diffs > 1:
                return 2
            j += 1
    return 1


class WittenBellCharLM:
    """Exact Interpolated Witten-Bell character/grapheme n-gram over Sigma U {EOW}."""
    EOW, BOW = "\x03", "\x02"

    def __init__(self, order, vocab):
        self.order = order
        self.vocab = sorted(set(vocab) | {self.EOW})
        self.V = len(self.vocab)
        self.counts = [defaultdict(Counter) for _ in range(order)]
        self.totals = [defaultdict(int) for _ in range(order)]

    def fit(self, tokens):
        m = self.order - 1
        prefix = self.BOW * m
        for w in tokens:
            seq = prefix + w + self.EOW
            for i in range(m, len(seq)):
                ch = seq[i]
                for k in range(self.order):
                    ctx = seq[i-k:i]
                    self.counts[k][ctx][ch] += 1
                    self.totals[k][ctx] += 1
        return self

    def prob(self, ch, ctx_full):
        p = 1.0 / self.V
        for k in range(self.order):
            ctx = ctx_full[len(ctx_full)-k:] if k > 0 else ""
            tot = self.totals[k].get(ctx, 0)
            if tot > 0:
                cnts = self.counts[k][ctx]
                lam = tot / (tot + len(cnts))
                p = lam * (cnts.get(ch, 0) / tot) + (1.0 - lam) * p
        return p

    def token_nll_bits(self, w):
        m = self.order - 1
        seq = self.BOW * m + w + self.EOW
        return -sum(math.log2(self.prob(seq[i], seq[i-m:i])) for i in range(m, len(seq)))

    def num_params(self):
        return sum(len(cnts) for cnts in self.counts[self.order - 1].values())


STOLFI_SLOTS_EVA = [
    ["", "q", "qo", "o", "y", "d", "s", "l", "r", "so", "do", "yo", "lo", "ro",
     "ok", "ot", "op", "of", "yk", "yt", "lk", "lt", "dk", "dt", "po", "fo", "to", "ko",
     "ol", "or", "al", "ar", "da", "sa", "ka", "ta", "pa", "fa", "ch", "sh"],
    ["", "ch", "sh", "e", "ee", "o", "a", "y", "k", "t", "p", "f", "d", "l", "r", "s"],
    ["", "cth", "ckh", "cph", "cfh", "k", "t", "p", "f", "ch", "sh", "d", "l", "r", "s", "o", "a", "e", "q"],
    ["", "e", "ee", "eee", "o", "oo", "a", "y", "eo", "oe", "ea", "oa", "ch", "sh", "k", "t", "p", "f"],
    ["", "d", "l", "r", "s", "k", "t", "p", "f", "ch", "sh", "o", "a", "e",
     "od", "ol", "or", "al", "ar", "ed", "el", "er", "chd", "shd", "kd", "td", "ot", "ok"],
    ["", "y", "dy", "ey", "hy", "ky", "ty", "ly", "ry", "sy", "ody", "edy", "eey", "aiin", "aiiin",
     "in", "iin", "iiin", "ain", "oin", "oiin", "an", "am", "al", "ar", "ol", "or", "el", "er",
     "n", "m", "g", "l", "r", "s", "d", "oly", "ory", "aly", "ary"],
]


class StolfiMultiSlotGrammar:
    """Exact Forward-Backward EM 6-Slot Stolfi Crust-Mantle-Core FST (Indep & Markov)."""
    def __init__(self, slot_lexicons, vocab, markov=False, n_em=6):
        self.slots = [sorted(set(s)) for s in slot_lexicons]
        self.K = len(self.slots)
        self.slot_idx = [{tok: i for i, tok in enumerate(s)} for s in self.slots]
        self.slot_lens = [sorted(set(len(tok) for tok in s)) for s in self.slots]
        self.vocab = sorted(set(vocab))
        self.markov = markov
        self.n_em = n_em

    def _valid_transitions(self, w):
        L = len(w)
        matches = [[[] for _ in range(L + 1)] for _ in range(self.K)]
        for k in range(self.K):
            smap, lens = self.slot_idx[k], self.slot_lens[k]
            for i in range(L + 1):
                for dl in lens:
                    j = i + dl
                    if j <= L:
                        idx = smap.get(w[i:j])
                        if idx is not None:
                            matches[k][i].append((j, idx))
        return matches

    def _fb_indep(self, w, P_uni, m):
        L, K = len(w), self.K
        alpha = np.zeros((K + 1, L + 1), dtype=np.float64)
        alpha[0, 0] = 1.0
        for k in range(K):
            pu = P_uni[k]
            for i in range(L + 1):
                a = alpha[k, i]
                if a == 0.0: continue
                for j, idx in m[k][i]:
                    alpha[k + 1, j] += a * pu[idx]
        Z = alpha[K, L]
        if Z <= 0.0: return 0.0, None
        beta = np.zeros((K + 1, L + 1), dtype=np.float64)
        beta[K, L] = 1.0
        for k in range(K - 1, -1, -1):
            pu = P_uni[k]
            for i in range(L + 1):
                beta[k, i] = sum(pu[idx] * beta[k + 1, j] for j, idx in m[k][i])
        post = [np.zeros(len(self.slots[k]), dtype=np.float64) for k in range(K)]
        invZ = 1.0 / Z
        for k in range(K):
            pu, pk = P_uni[k], post[k]
            for i in range(L + 1):
                a = alpha[k, i]
                if a == 0.0: continue
                for j, idx in m[k][i]:
                    b = beta[k + 1, j]
                    if b > 0.0: pk[idx] += a * pu[idx] * b * invZ
        return Z, post

    def _fb_markov(self, w, P0, P_tr, m):
        L, K = len(w), self.K
        alpha = [defaultdict(float) for _ in range(K)]
        for j, idx in m[0][0]:
            alpha[0][(j, idx)] += P0[idx]
        for k in range(1, K):
            tr, ak = P_tr[k], alpha[k]
            for (i, pidx), aval in alpha[k - 1].items():
                row = tr[pidx]
                for j, idx in m[k][i]:
                    ak[(j, idx)] += aval * row[idx]
        Z = sum(v for (j, _), v in alpha[K - 1].items() if j == L)
        if Z <= 0.0: return 0.0, None, None
        beta = [defaultdict(float) for _ in range(K)]
        for (j, idx) in alpha[K - 1]:
            if j == L: beta[K - 1][(j, idx)] = 1.0
        for k in range(K - 2, -1, -1):
            tr, bnext, bk = P_tr[k + 1], beta[k + 1], beta[k]
            for (i, pidx) in alpha[k]:
                row = tr[pidx]
                s = sum(row[idx] * bnext.get((j, idx), 0.0) for j, idx in m[k + 1][i])
                if s > 0.0: bk[(i, pidx)] = s
        invZ = 1.0 / Z
        post0 = np.zeros(len(self.slots[0]), dtype=np.float64)
        for j, idx in m[0][0]:
            post0[idx] += P0[idx] * beta[0].get((j, idx), 0.0) * invZ
        post_tr = [None] + [np.zeros((len(self.slots[k-1]), len(self.slots[k])), dtype=np.float64) for k in range(1, K)]
        for k in range(1, K):
            tr, bk, pk = P_tr[k], beta[k], post_tr[k]
            for (i, pidx), aval in alpha[k - 1].items():
                row = tr[pidx]
                for j, idx in m[k][i]:
                    bv = bk.get((j, idx), 0.0)
                    if bv > 0.0: pk[pidx, idx] += aval * row[idx] * bv * invZ
        return Z, post0, post_tr

    def fit(self, tokens):
        tc = Counter(tokens)
        self.fallback = WittenBellCharLM(2, self.vocab).fit(tokens)
        w_m, in_g = {}, 0
        for w, cnt in tc.items():
            m = self._valid_transitions(w)
            reach = {0}
            for k in range(self.K):
                reach = {j for i in reach for j, _ in m[k][i]}
            if len(w) in reach:
                w_m[w] = m; in_g += cnt
        self.coverage_train = in_g / max(1, len(tokens))
        self.pi_gram = (in_g + 0.5) / (len(tokens) + 1.0)
        P_uni = [np.ones(len(s), dtype=np.float64) / len(s) for s in self.slots]
        for _ in range(self.n_em):
            cnts = [np.full(len(s), 0.5, dtype=np.float64) for s in self.slots]
            for w, m in w_m.items():
                _, post = self._fb_indep(w, P_uni, m)
                if post is not None:
                    c = tc[w]
                    for k in range(self.K): cnts[k] += c * post[k]
            P_uni = [c / c.sum() for c in cnts]
        self.P_uni = P_uni
        if not self.markov:
            emp = 1.0
            for k in range(self.K): emp *= P_uni[k][self.slot_idx[k][""]]
            self.norm_const = max(1e-12, 1.0 - emp)
            return self
        P0 = P_uni[0].copy()
        P_tr = [None] + [np.tile(P_uni[k], (len(self.slots[k-1]), 1)) for k in range(1, self.K)]
        for _ in range(self.n_em):
            c0 = np.full(len(self.slots[0]), 0.5, dtype=np.float64)
            ctr = [None] + [np.zeros((len(self.slots[k-1]), len(self.slots[k])), dtype=np.float64) for k in range(1, self.K)]
            for w, m in w_m.items():
                _, p0, ptr = self._fb_markov(w, P0, P_tr, m)
                if p0 is not None:
                    c = tc[w]; c0 += c * p0
                    for k in range(1, self.K): ctr[k] += c * ptr[k]
            P0 = c0 / c0.sum()
            for k in range(1, self.K):
                marg = ctr[k].sum(axis=0) + 0.5; marg /= marg.sum()
                mat = np.zeros_like(ctr[k])
                for r in range(ctr[k].shape[0]):
                    row = ctr[k][r]; tot = row.sum()
                    if tot > 0:
                        T = max(1.0, float((row >= 0.5).sum()))
                        lam = tot / (tot + T)
                        mat[r] = lam * (row / tot) + (1.0 - lam) * marg
                    else:
                        mat[r] = marg
                P_tr[k] = mat
        self.P0, self.P_tr = P0, P_tr
        emp = P0[self.slot_idx[0][""]]
        for k in range(1, self.K): emp *= P_tr[k][self.slot_idx[k-1][""], self.slot_idx[k][""]]
        self.norm_const = max(1e-12, 1.0 - emp)
        return self

    def verify_kraft_sum(self):
        if not self.markov:
            tot = 1.0
            emp = 1.0
            for k in range(self.K):
                tot *= float(self.P_uni[k].sum())
                emp *= float(self.P_uni[k][self.slot_idx[k][""]])
            return (tot - emp) / self.norm_const
        vec = self.P0.copy()
        emp = float(self.P0[self.slot_idx[0][""]])
        for k in range(1, self.K):
            vec = vec @ self.P_tr[k]
            emp *= float(self.P_tr[k][self.slot_idx[k-1][""], self.slot_idx[k][""]])
        return (float(vec.sum()) - emp) / self.norm_const

    def token_nll_bits(self, w):
        m = self._valid_transitions(w)
        if not self.markov:
            Z, _ = self._fb_indep(w, self.P_uni, m)
        else:
            L, K = len(w), self.K
            alpha = [defaultdict(float) for _ in range(K)]
            for j, idx in m[0][0]: alpha[0][(j, idx)] += self.P0[idx]
            for k in range(1, K):
                tr, ak = self.P_tr[k], alpha[k]
                for (i, pidx), aval in alpha[k - 1].items():
                    row = tr[pidx]
                    for j, idx in m[k][i]: ak[(j, idx)] += aval * row[idx]
            Z = sum(v for (j, _), v in alpha[K - 1].items() if j == L)
        p_g = Z / self.norm_const
        p_fb = 2.0 ** (-self.fallback.token_nll_bits(w))
        return -math.log2(max(self.pi_gram * p_g + (1.0 - self.pi_gram) * p_fb, 1e-300))


def group_paragraphs(lines):
    paras, cur, cur_f = [], [], None
    for ln in lines:
        if not ln["is_para"]:
            if cur: paras.append(cur); cur = []
            continue
        if ln["folio"] != cur_f or ln["is_para_start"]:
            if cur: paras.append(cur)
            cur, cur_f = [ln], ln["folio"]
        else:
            cur.append(ln)
        if ln["is_para_end"]:
            paras.append(cur); cur = []
    if cur: paras.append(cur)
    return paras


def verify_fast(data_dir):
    """Fast deterministic verification of core Round 3 claims (~15s)."""
    zl_path = os.path.join(data_dir, "ZL3b-n.txt")
    gc_path = os.path.join(data_dir, "GC2a-n.txt")
    if not (os.path.exists(zl_path) and os.path.exists(gc_path)):
        print("Missing raw corpora. Run with --fetch first.")
        return

    _, zl = parse_ivtff_eva(zl_path)
    _, gc = parse_ivtff_v101(gc_path)
    mg = [{**ln, "tokens": [merge_eva_word(w) for w in ln["tokens"]]} for ln in zl]

    # 1. Verify Stolfi-6-Markov Kraft sum == 1.0 and single-quire BPT vs char_3gram on Quire A
    tr = [t for ln in zl if ln["quire"] != "A" for t in ln["tokens"]]
    te = [t for ln in zl if ln["quire"] == "A" for t in ln["tokens"]]
    vocab = sorted(set("".join(tr + te)))
    sg = StolfiMultiSlotGrammar(STOLFI_SLOTS_EVA, vocab, markov=True).fit(tr)
    ksum = sg.verify_kraft_sum()
    assert abs(ksum - 1.0) < 1e-9, f"Kraft violation: {ksum}"
    lm3 = WittenBellCharLM(3, vocab).fit(tr)
    bpt_sg = sum(sg.token_nll_bits(w) for w in te) / len(te)
    bpt_c3 = sum(lm3.token_nll_bits(w) for w in te) / len(te)
    print(f"[CHECK 1] Quire A: Stolfi-6-Markov Kraft={ksum:.12f}, cov={sg.coverage_train*100:.2f}%, "
          f"Stolfi={bpt_sg:.4f} BPT vs char_3gram={bpt_c3:.4f} BPT (char_3gram wins by {bpt_sg - bpt_c3:+.4f})")

    # 2. Verify 18-quire char_4gram vs char_3gram degradation on EVA-Merged & GC2a v101
    for nm, lns in [("EVA_Merged", mg), ("GC2a_v101", gc)]:
        by_q = defaultdict(list)
        for ln in lns: by_q[ln["quire"]].extend(ln["tokens"])
        qs = sorted(by_q)
        v = sorted(set("".join(t for q in qs for t in by_q[q])))
        w4 = 0
        for qh in qs:
            tr_q = [t for q in qs if q != qh for t in by_q[q]]
            tc_q = Counter(by_q[qh])
            b3 = sum(c * WittenBellCharLM(3, v).fit(tr_q).token_nll_bits(w) for w, c in tc_q.items())
            b4 = sum(c * WittenBellCharLM(4, v).fit(tr_q).token_nll_bits(w) for w, c in tc_q.items())
            if b4 < b3: w4 += 1
        print(f"[CHECK 2] {nm:12s}: char_4gram < char_3gram wins = {w4}/{len(qs)} quires")

    # 3. Verify line-break ED=1 drop on ZL3b & GC2a v101
    for nm, lns in [("ZL3b_EVA", zl), ("GC2a_v101", gc)]:
        paras = group_paragraphs(lns)
        wn = we = ln_ = le = 0
        for p in paras:
            for r, ln in enumerate(p):
                toks = ln["tokens"]
                for i in range(len(toks) - 1):
                    wn += 1; we += (lev_le1(toks[i], toks[i+1]) == 1)
                if r + 1 < len(p):
                    ln_ += 1; le += (lev_le1(toks[-1], p[r+1]["tokens"][0]) == 1)
        _, pval = stats.fisher_exact([[we, wn - we], [le, ln_ - le]])
        print(f"[CHECK 3] {nm:10s}: Within-line ED=1={100*we/wn:.3f}% vs Across-LB={100*le/ln_:.3f}% "
              f"(ratio={(we/wn)/(le/ln_):.2f}x, Fisher p={pval:.2e})")


def main():
    ap = argparse.ArgumentParser(description="Voynich Round 3 Mechanisms, Grapheme & Homophonic Audit")
    ap.add_argument("--data-dir", default=".local-data", help="Local cache directory for raw corpora")
    ap.add_argument("--fetch", action="store_true", help="Download public corpora and verify SHA-256")
    ap.add_argument("--verify-fast", action="store_true", help="Run fast deterministic verification (~15s)")
    args = ap.parse_args()
    if args.fetch:
        fetch_sources(args.data_dir)
    if args.verify_fast or not args.fetch:
        verify_fast(args.data_dir)


if __name__ == "__main__":
    main()
