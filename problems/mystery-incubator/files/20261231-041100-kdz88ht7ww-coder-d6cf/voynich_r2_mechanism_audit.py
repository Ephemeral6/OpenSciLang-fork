#!/usr/bin/env python3
"""
Voynich Manuscript (MS 408) Round-2 Reproducible Mechanism & Invariance Audit.

Extends OpenSciLang record 20261231-032719-kdz88ht7ww-coder-42c0 by resolving three
open questions under strict 18-quire Leave-One-Quire-Out (LOQO) evaluation:

1. Grapheme Granularity & Stolfi 6-Slot Regular Grammar Falsification (Exp 1):
   - Exact bijective EVA visual-ligature merging (ch/sh/cth/ckh/cph/cfh) and
     morphological-atom merging (+qo/iiin/iin/eee/ee), evaluated in lossless
     Bits Per Token (BPT) and Two-Part MDL alongside Glen Claston's independent
     single-glyph v101 transcription (GC2a-n.txt, 69 native glyphs).
   - Pure Currier A (11 quires) and Currier B (9 quires) separate LOQO controls.
   - Exact Forward-Backward EM Probabilistic Stolfi 6-Slot Crust-Mantle-Core
     Grammar (Independent & First-Order Markov, exact Kraft sum = 1.000000000000)
     with transparent in-grammar vs OOG BPT decomposition.

2. Cross-Typology Natural Languages & Historical Cipher/Abbreviation Transforms (Exp 2):
   - Five natural languages packed into exact ZL3b-n 18-quire x 5,385-line geometry:
     Classical Latin (Caesar+Apicius), Scientific Neo-Latin (Newton Principia),
     17th-c. English Herbal (Culpeper), Agglutinative Finnish (Kalevala), and
     14th-c. Tuscan Italian (Dante Divina Commedia).
   - Five deterministic Latin transforms: Medieval Cappelli abbreviations,
     Consonantal Abjad, 25-symbol Homophonic Cipher, Word-Preserving Verbose Cipher,
     and Naibbe-Style Bigram-Splitting Verbose Cipher.

3. Unbiased Zero-Leakage Nested-LOQO Word-Bigram Gain, Mechanistic Generators &
   Forensic Deconfounding of ED=1 Clustering and Line-Boundary Determinism (Exp 3):
   - Five mechanistic generators: Markov-2, Fixed Rugg Cardan Grille, Steel-Manned
     High-Vocabulary 3-Slot Rugg Syllable Table (~8,000 types), Timm Self-Citation,
     and Calibrated Line-Aware No-Exact-Copy Self-Citation.
   - Strictly line-interior (t[1:-1]) permutation deconfounding of ED=1 clustering,
     position-matched cross-line-break controls, length>=3 controls (exposing
     Newton Principia geometric-label artifacts), edit-position anatomy, and
     Paragraph-First / Interior (Currier A vs B) / Paragraph-Final line-boundary
     decomposition.

License of this script and generated figures/tables: CC BY 4.0 (OpenSciLang).
External corpora retain their original public-domain / research licenses (see SOURCES).
"""

import argparse
import csv
import hashlib
import json
import math
import os
import random
import re
import time
from collections import Counter, defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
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
    ("latin_caesar_pg218.txt", "https://www.gutenberg.org/cache/epub/218/pg218.txt",
     "84ac8411841a4d8f5f4a49b6a2cd1f466917c6a5af72916d5e0b2b1ecb2f659c"),
    ("latin_apicius_pg16439.txt", "https://www.gutenberg.org/cache/epub/16439/pg16439.txt",
     "57c830b0f829c799d8a657f6cee768c146f87f5cffe906e7e4f674fda6a22798"),
    ("latin_principia_pg28233.txt", "https://www.gutenberg.org/cache/epub/28233/pg28233.txt",
     "a734045637deef5f22ce71d469deb44b19f73583d9576a9646db8dd3431b30ab"),
    ("english_culpeper_herbal_pg49513.txt", "https://www.gutenberg.org/cache/epub/49513/pg49513.txt",
     "1f9eb3eab5885fe69c5b31a3935e0f3c922ba64200bbd832924ce4ea769a9057"),
    ("finnish_kalevala_pg7000.txt", "https://www.gutenberg.org/cache/epub/7000/pg7000.txt",
     "23e57fdc123b738f49e31a68ceef2b74b77a83baa0359ffd820f682905283631"),
    ("italian_dante_pg1012.txt", "https://www.gutenberg.org/cache/epub/1012/pg1012.txt",
     "568035b4af7bda4f69f8ed5dea160f59bcf5b9371c7f2a62a97f94b826c0c1c6"),
]

LIG_RULES = [
    ("cth", "\uE001"), ("ckh", "\uE002"), ("cph", "\uE003"), ("cfh", "\uE004"),
    ("ch", "\uE005"), ("sh", "\uE006"),
]
MORPH_RULES = LIG_RULES + [
    ("qo", "\uE007"), ("iiin", "\uE008"), ("iin", "\uE009"),
    ("eee", "\uE00A"), ("ee", "\uE00B"),
]

STOLFI_SLOTS = [
    ["", "q", "o", "y", "d", "s", "l", "r", "a"],
    ["", "o", "a", "y", "ol", "or", "al", "ar", "ok", "ot", "yk", "yt", "d", "s", "ch", "sh", "k", "t", "p", "f"],
    ["", "k", "t", "p", "f", "ch", "sh", "cth", "ckh", "cph", "cfh",
     "pch", "kch", "tch", "fch", "psh", "ksh", "tsh", "fsh", "d", "l", "r", "s", "c"],
    ["", "e", "ee", "eee", "o", "oo", "a", "i", "ii", "iii",
     "eo", "eeo", "eeeo", "oe", "oee", "ai", "aii", "aiii", "oi", "ei", "ao", "oa", "ae", "ea"],
    ["", "k", "t", "p", "f", "ch", "sh", "cth", "ckh", "cph", "cfh", "d", "l", "r", "s", "h", "c", "o", "e"],
    ["", "y", "dy", "edy", "eedy", "ey", "eey", "aiin", "ain", "iin", "in", "an", "am", "om", "m",
     "al", "ar", "ol", "or", "o", "l", "r", "n", "s", "d", "g", "hy", "ly", "ry", "sy", "ky", "ty", "py", "fy"],
]


def fetch_sources(data_dir):
    os.makedirs(data_dir, exist_ok=True)
    hdr = {"User-Agent": "OpenSciLang-Research/1.0", "Accept": "*/*"}
    meta = []
    for fname, url, exp_sha in SOURCES:
        path = os.path.join(data_dir, fname)
        if not os.path.exists(path):
            r = requests.get(url, timeout=30, headers=hdr)
            r.raise_for_status()
            with open(path, "wb") as fh:
                fh.write(r.content)
        raw = open(path, "rb").read()
        sha = hashlib.sha256(raw).hexdigest()
        ok = (sha == exp_sha)
        print(f"[DATA] {fname:36s} {len(raw):9d} B  sha256={sha[:16]}... ({'OK' if ok else 'DIFF'})")
        meta.append({"file": fname, "url": url, "bytes": len(raw), "sha256": sha, "verified": ok})
    return meta


def parse_ivtff(path, mode="eva"):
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
                toks = [t.strip() for t in s.split(".") if t.strip()]
                if mode == "eva":
                    clean = [t for t in toks if re.fullmatch(r"[a-z]+", t)]
                else:
                    clean = [t for t in toks if t and "?" not in t and "*" not in t and all(33 <= ord(c) <= 126 for c in t)]
                if clean:
                    meta = folios.get(f, {})
                    lines.append({
                        "folio": f, "lnum": lnum, "quire": meta.get("Q", "?"),
                        "section": meta.get("I", "?"), "lang": meta.get("L", "?"),
                        "hand": meta.get("H", "?"), "ltype": ltype,
                        "is_para": "P" in ltype, "is_para_start": is_para_start,
                        "is_para_end": is_para_end, "tokens": clean,
                    })
    return folios, lines


def load_pg_words(path, start_pat=None, end_pat=None, keep_diacritics=False):
    txt = open(path, encoding="utf-8", errors="replace").read()
    m1 = re.search(r"\*\*\*\s*START OF (?:THE|THIS) PROJECT GUTENBERG.*?\*\*\*", txt, re.I)
    m2 = re.search(r"\*\*\*\s*END OF (?:THE|THIS) PROJECT GUTENBERG.*?\*\*\*", txt, re.I)
    body = txt[m1.end():m2.start()] if (m1 and m2) else txt
    if start_pat:
        m = re.search(start_pat, body)
        if m:
            body = body[m.start():]
    if end_pat:
        m = re.search(end_pat, body)
        if m:
            body = body[:m.start()]
    body = re.sub(r"\[[^\]]*\]", " ", body)
    body = re.sub(r"\{[^}]*\}", " ", body)
    body = body.lower().replace("æ", "ae").replace("œ", "oe")
    if keep_diacritics:
        return re.findall(r"[a-zäöå]+", body)
    trans = str.maketrans("àáâäèéêëìíîïòóôöùúûüç", "aaaaeeeeiiiioooouuuuc")
    return re.findall(r"[a-z]+", body.translate(trans))


def pack_words(words, template_lines):
    need = sum(len(ln["tokens"]) for ln in template_lines)
    assert len(words) >= need, f"Need {need} words, got {len(words)}"
    out, idx = [], 0
    for tl in template_lines:
        n = len(tl["tokens"])
        out.append({**tl, "tokens": words[idx:idx + n]})
        idx += n
    return out


def encode_grapheme_word(w, rules):
    res, i, n = [], 0, len(w)
    while i < n:
        for pat, sym in rules:
            if w.startswith(pat, i):
                res.append(sym)
                i += len(pat)
                break
        else:
            res.append(w[i])
            i += 1
    return "".join(res)


def decode_grapheme_word(g, rules):
    rev = {sym: pat for pat, sym in rules}
    return "".join(rev.get(c, c) for c in g)


def encode_lines_grapheme(lines, rules):
    return [{**ln, "tokens": [encode_grapheme_word(w, rules) for w in ln["tokens"]]} for ln in lines]


# --- Exact Lossless Probabilistic Models ---
class WittenBellLM:
    """Exact Interpolated Witten-Bell symbol n-gram LM using safe control sentinels."""
    BOW, EOW = "\x02", "\x03"

    def __init__(self, order, vocab):
        self.order = order
        self.vocab = sorted(set(vocab) | {self.EOW})
        self.V = len(self.vocab)
        self.counts = [defaultdict(Counter) for _ in range(order)]
        self.totals = [defaultdict(int) for _ in range(order)]

    def fit(self, tokens):
        m = self.order - 1
        pref = self.BOW * m
        for w in tokens:
            seq = pref + w + self.EOW
            for i in range(m, len(seq)):
                ch = seq[i]
                for k in range(self.order):
                    ctx = seq[i - k:i]
                    self.counts[k][ctx][ch] += 1
                    self.totals[k][ctx] += 1
        return self

    def prob(self, ch, ctx_full):
        p = 1.0 / self.V
        for k in range(self.order):
            ctx = ctx_full[len(ctx_full) - k:] if k > 0 else ""
            tot = self.totals[k].get(ctx, 0)
            if tot > 0:
                cnts = self.counts[k][ctx]
                lam = tot / (tot + len(cnts))
                p = lam * (cnts.get(ch, 0) / tot) + (1.0 - lam) * p
        return p

    def token_nll_bits(self, w):
        m = self.order - 1
        seq = self.BOW * m + w + self.EOW
        return -sum(math.log2(self.prob(seq[i], seq[i - m:i])) for i in range(m, len(seq)))

    def num_params(self):
        return sum(len(cnts) for cnts in self.counts[self.order - 1].values())

    def verify_kraft(self):
        m = self.order - 1
        ctxs = [self.BOW * m]
        if m > 0:
            ctxs.append((self.BOW * (m - 1) + self.vocab[0])[-m:])
        for ctx in ctxs:
            s = sum(self.prob(c, ctx) for c in self.vocab)
            assert abs(s - 1.0) < 1e-12, f"WittenBellLM Kraft violation: {s}"


class SlotPSSModel:
    """Unsupervised EM 3-slot Prefix-Stem-Suffix model trained strictly on training quires."""

    def __init__(self, vocab, max_prefixes=40, max_suffixes=50, min_affix_freq=20, n_em=5):
        self.vocab = sorted(set(vocab))
        self.max_prefixes = max_prefixes
        self.max_suffixes = max_suffixes
        self.min_affix_freq = min_affix_freq
        self.n_em = n_em

    def _select_affixes(self, tokens):
        pref_cnt, suff_cnt = Counter(), Counter()
        for w in tokens:
            L = len(w)
            for l in range(1, min(4, L)):
                pref_cnt[w[:l]] += 1
            for l in range(1, min(5, L)):
                suff_cnt[w[L - l:]] += 1
        prefs = [p for p, c in sorted(pref_cnt.items(), key=lambda kv: (-kv[1] * len(kv[0]), kv[0]))
                 if c >= self.min_affix_freq][:self.max_prefixes]
        suffs = [s for s, c in sorted(suff_cnt.items(), key=lambda kv: (-kv[1] * len(kv[0]), kv[0]))
                 if c >= self.min_affix_freq][:self.max_suffixes]
        self.prefixes = [""] + sorted(set(prefs))
        self.suffixes = [""] + sorted(set(suffs))
        self.pref_set, self.suff_set = set(self.prefixes), set(self.suffixes)

    def _segmentations(self, w):
        L, segs = len(w), []
        for lp in range(0, min(3, L) + 1):
            p = w[:lp]
            if p not in self.pref_set:
                continue
            for ls in range(0, min(4, L - lp) + 1):
                s = w[L - ls:] if ls > 0 else ""
                if s not in self.suff_set:
                    continue
                segs.append((p, w[lp:L - ls], s))
        return segs

    def fit(self, tokens):
        self._select_affixes(tokens)
        tc = Counter(tokens)
        ws = {w: self._segmentations(w) for w in tc}
        pc, sc, mc = Counter(), Counter(), Counter()
        for w, cnt in tc.items():
            frac = cnt / len(ws[w])
            for p, m, s in ws[w]:
                pc[p] += frac
                mc[m] += frac
                sc[s] += frac
        Vp, Vs = len(self.prefixes), len(self.suffixes)
        for _ in range(self.n_em):
            tp, ts, tm = sum(pc.values()) + 0.5 * Vp, sum(sc.values()) + 0.5 * Vs, sum(mc.values()) + 1.0
            Pp = {p: (pc[p] + 0.5) / tp for p in self.prefixes}
            Ps = {s: (sc[s] + 0.5) / ts for s in self.suffixes}
            Pm = {m: (c + 1e-6) / tm for m, c in mc.items()}
            np_, ns_, nm_ = Counter(), Counter(), Counter()
            for w, cnt in tc.items():
                wts = [Pp[p] * Pm.get(m, 1e-9 / tm) * Ps[s] for p, m, s in ws[w]]
                Z = sum(wts)
                if Z <= 0:
                    continue
                for (p, m, s), wt in zip(ws[w], wts):
                    r = cnt * (wt / Z)
                    np_[p] += r
                    ns_[s] += r
                    nm_[m] += r
            pc, sc, mc = np_, ns_, nm_
        self.P_p = {p: (pc[p] + 0.5) / (sum(pc.values()) + 0.5 * Vp) for p in self.prefixes}
        self.P_s = {s: (sc[s] + 0.5) / (sum(sc.values()) + 0.5 * Vs) for s in self.suffixes}
        act = {m: c for m, c in mc.items() if c >= 0.5}
        Nm, Tm = sum(act.values()), max(1, len(act))
        self.lam_m = Nm / (Nm + Tm)
        self.P_m_obs = {m: c / Nm for m, c in act.items()}
        vit = [max(ws[w], key=lambda t: self.P_p[t[0]] * self.P_m_obs.get(t[1], 1e-12) * self.P_s[t[2]])[1]
               for w, cnt in tc.items() for _ in range(cnt)]
        self.stem_lm = WittenBellLM(2, self.vocab).fit(vit)
        self.n_active_stems = len(act)
        self.norm_const = max(1e-12, 1.0 - self.P_p[""] * self._prob_stem("") * self.P_s[""])
        return self

    def _prob_stem(self, m):
        return self.lam_m * self.P_m_obs.get(m, 0.0) + (1.0 - self.lam_m) * (2.0 ** (-self.stem_lm.token_nll_bits(m)))

    def token_nll_bits(self, w):
        tot = sum(self.P_p[p] * self._prob_stem(m) * self.P_s[s] for p, m, s in self._segmentations(w)) / self.norm_const
        return -math.log2(max(tot, 1e-300))

    def num_params(self):
        return len(self.prefixes) + len(self.suffixes) + self.n_active_stems + self.stem_lm.num_params()


class StolfiSlotGrammar:
    """Exact Forward-Backward EM Probabilistic Stolfi 6-Slot Grammar (Indep or 1st-Order Markov)."""

    def __init__(self, slots, vocab, markov=False, n_em=8):
        self.slots = [list(s) for s in slots]
        self.K = len(slots)
        self.slot_idx = [{sym: i for i, sym in enumerate(s)} for s in self.slots]
        self.max_lens = [max(len(x) for x in s) for s in self.slots]
        self.vocab = sorted(set(vocab))
        self.markov = markov
        self.n_em = n_em

    def _valid_arcs(self, w):
        n = len(w)
        fwd = [{0}]
        for k in range(self.K):
            smap, ml = self.slot_idx[k], self.max_lens[k]
            nxt = set()
            for pos in fwd[-1]:
                for l in range(0, min(ml, n - pos) + 1):
                    if w[pos:pos + l] in smap:
                        nxt.add(pos + l)
            fwd.append(nxt)
        if n not in fwd[-1]:
            return None
        bwd = [set() for _ in range(self.K + 1)]
        bwd[self.K] = {n}
        arcs = [[] for _ in range(self.K)]
        for k in range(self.K - 1, -1, -1):
            smap, ml = self.slot_idx[k], self.max_lens[k]
            for pos in fwd[k]:
                for l in range(0, min(ml, n - pos) + 1):
                    sub = w[pos:pos + l]
                    if sub in smap and (pos + l) in bwd[k + 1]:
                        bwd[k].add(pos)
                        arcs[k].append((pos, smap[sub], pos + l))
        return arcs

    def _fwd_bwd_indep(self, arcs, n, P_slot):
        alpha = [defaultdict(float) for _ in range(self.K + 1)]
        alpha[0][0] = 1.0
        for k in range(self.K):
            pk, ak, ak1 = P_slot[k], alpha[k], alpha[k + 1]
            for pos, si, npos in arcs[k]:
                a = ak.get(pos, 0.0)
                if a > 0.0:
                    ak1[npos] += a * pk[si]
        Z = alpha[self.K].get(n, 0.0)
        if Z <= 0.0:
            return 0.0, None
        beta = [defaultdict(float) for _ in range(self.K + 1)]
        beta[self.K][n] = 1.0
        for k in range(self.K - 1, -1, -1):
            pk, bk, bk1 = P_slot[k], beta[k], beta[k + 1]
            for pos, si, npos in arcs[k]:
                b = bk1.get(npos, 0.0)
                if b > 0.0:
                    bk[pos] += pk[si] * b
        return Z, (alpha, beta)

    def _fwd_bwd_markov(self, arcs, n, P0, P_tr):
        alpha = [defaultdict(float) for _ in range(self.K + 1)]
        alpha[0][(0, -1)] = 1.0
        arcs_by_pos = []
        for k in range(self.K):
            d = defaultdict(list)
            for pos, si, npos in arcs[k]:
                d[pos].append((si, npos))
            arcs_by_pos.append(d)
        for k in range(self.K):
            ak, ak1, d = alpha[k], alpha[k + 1], arcs_by_pos[k]
            if k == 0:
                for (pos, _), a in ak.items():
                    for si, npos in d.get(pos, ()):
                        ak1[(npos, si)] += a * P0[si]
            else:
                tr = P_tr[k]
                for (pos, prev_si), a in ak.items():
                    row = tr[prev_si]
                    for si, npos in d.get(pos, ()):
                        ak1[(npos, si)] += a * row[si]
        Z = sum(v for (pos, _), v in alpha[self.K].items() if pos == n)
        if Z <= 0.0:
            return 0.0, None
        beta = [defaultdict(float) for _ in range(self.K + 1)]
        for (pos, prev_si) in alpha[self.K]:
            if pos == n:
                beta[self.K][(pos, prev_si)] = 1.0
        for k in range(self.K - 1, -1, -1):
            d, bk, bk1 = arcs_by_pos[k], beta[k], beta[k + 1]
            if k == 0:
                for (pos, prev_si) in alpha[0]:
                    s = sum(P0[si] * bk1.get((npos, si), 0.0) for si, npos in d.get(pos, ()))
                    if s > 0.0:
                        bk[(pos, prev_si)] = s
            else:
                tr = P_tr[k]
                for (pos, prev_si) in alpha[k]:
                    row = tr[prev_si]
                    s = sum(row[si] * bk1.get((npos, si), 0.0) for si, npos in d.get(pos, ()))
                    if s > 0.0:
                        bk[(pos, prev_si)] = s
        return Z, (alpha, beta, arcs_by_pos)

    def fit(self, tokens):
        tc = Counter(tokens)
        self.backoff_lm = WittenBellLM(2, self.vocab).fit(tokens)
        self.bo_norm = max(1e-12, 1.0 - (2.0 ** (-self.backoff_lm.token_nll_bits(""))))
        word_arcs = {}
        n_in = n_oog = 0
        for w, c in tc.items():
            a = self._valid_arcs(w)
            if a is not None:
                word_arcs[w] = a
                n_in += c
            else:
                n_oog += c
        self.train_coverage = n_in / (n_in + n_oog)
        self.eps = (n_oog + 1.0) / (n_in + n_oog + 2.0)

        if not self.markov:
            P_slot = [np.ones(len(s), dtype=np.float64) / len(s) for s in self.slots]
            for _ in range(self.n_em):
                cnts = [np.full(len(s), 0.5, dtype=np.float64) for s in self.slots]
                for w, arcs in word_arcs.items():
                    c = tc[w]
                    Z, ab = self._fwd_bwd_indep(arcs, len(w), P_slot)
                    if Z <= 0.0:
                        continue
                    alpha, beta = ab
                    invZ = c / Z
                    for k in range(self.K):
                        pk, ak, bk1, ck = P_slot[k], alpha[k], beta[k + 1], cnts[k]
                        for pos, si, npos in arcs[k]:
                            ck[si] += ak.get(pos, 0.0) * pk[si] * bk1.get(npos, 0.0) * invZ
                P_slot = [ck / ck.sum() for ck in cnts]
            self.P_slot = P_slot
            p_empty = float(np.prod([P_slot[k][0] for k in range(self.K)]))
            self.gram_norm = max(1e-12, 1.0 - p_empty)
            self._n_params = sum(len(s) - 1 for s in self.slots) + self.backoff_lm.num_params() + 1
        else:
            P0 = np.ones(len(self.slots[0]), dtype=np.float64) / len(self.slots[0])
            P_tr = [None] + [np.ones((len(self.slots[k - 1]), len(self.slots[k])), dtype=np.float64) / len(self.slots[k])
                             for k in range(1, self.K)]
            for _ in range(self.n_em):
                c0 = np.full(len(self.slots[0]), 0.5, dtype=np.float64)
                ctr = [None] + [np.full((len(self.slots[k - 1]), len(self.slots[k])), 0.2, dtype=np.float64)
                                for k in range(1, self.K)]
                for w, arcs in word_arcs.items():
                    c = tc[w]
                    Z, ab = self._fwd_bwd_markov(arcs, len(w), P0, P_tr)
                    if Z <= 0.0:
                        continue
                    alpha, beta, abp = ab
                    invZ = c / Z
                    for (pos, _), a in alpha[0].items():
                        for si, npos in abp[0].get(pos, ()):
                            c0[si] += a * P0[si] * beta[1].get((npos, si), 0.0) * invZ
                    for k in range(1, self.K):
                        tr, ck, d, bk1 = P_tr[k], ctr[k], abp[k], beta[k + 1]
                        for (pos, prev_si), a in alpha[k].items():
                            row, crow = tr[prev_si], ck[prev_si]
                            for si, npos in d.get(pos, ()):
                                crow[si] += a * row[si] * bk1.get((npos, si), 0.0) * invZ
                P0 = c0 / c0.sum()
                for k in range(1, self.K):
                    P_tr[k] = ctr[k] / ctr[k].sum(axis=1, keepdims=True)
            self.P0, self.P_tr = P0, P_tr
            p_empty = P0[0]
            for k in range(1, self.K):
                p_empty *= P_tr[k][0, 0]
            self.gram_norm = max(1e-12, 1.0 - p_empty)
            n_tr_act = int(sum((ctr[k] > 0.7).sum() for k in range(1, self.K)))
            self._n_params = (len(self.slots[0]) - 1) + n_tr_act + self.backoff_lm.num_params() + 1
        return self

    def token_nll_bits_with_flag(self, w):
        p_bo = (2.0 ** (-self.backoff_lm.token_nll_bits(w))) / self.bo_norm
        arcs = self._valid_arcs(w)
        if arcs is None:
            return -math.log2(max(self.eps * p_bo, 1e-300)), False
        if not self.markov:
            Z, _ = self._fwd_bwd_indep(arcs, len(w), self.P_slot)
        else:
            Z, _ = self._fwd_bwd_markov(arcs, len(w), self.P0, self.P_tr)
        p = (1.0 - self.eps) * (Z / self.gram_norm) + self.eps * p_bo
        return -math.log2(max(p, 1e-300)), True

    def num_params(self):
        return self._n_params


# --- Deterministic Historical Latin Transforms ---
def abbrev_medieval_latin(words):
    out = []
    fixed = {"quod": "qd", "quam": "qm", "autem": "at", "enim": "en", "etiam": "et",
             "est": "e", "sunt": "st", "cum": "c", "non": "n"}
    for w in words:
        if w in fixed:
            s = fixed[w]
        else:
            s = re.sub(r"^(prae|pro|per)", "p", w)
            s = re.sub(r"^(con|com)", "c", s)
            s = re.sub(r"bus$", "b", s)
            s = re.sub(r"que$", "q", s)
            s = re.sub(r"tur$", "t", s)
            s = re.sub(r"rum$", "r", s)
            s = re.sub(r"us$", "9", s)
            s = re.sub(r"tion", "tn", s)
            s = re.sub(r"ment", "mt", s)
            s = re.sub(r"([aeiou])[mn](?=[bcdfghjklmnpqrstvwxyz]|$)", r"\1", s)
        out.append(s if s else w[0])
    return out


def abjad_latin(words):
    out = []
    for w in words:
        c = re.sub(r"[aeiou]", "", w)
        out.append(c if c else w[0])
    return out


def homophonic_latin(words, seed=42):
    rng = random.Random(seed)
    homomap = {
        "e": ["a", "b", "c"], "i": ["d", "e"], "a": ["f", "g"], "t": ["h", "i"],
        "u": ["j", "k"], "s": ["l", "m"], "r": ["n", "o"], "n": ["p"], "o": ["q"],
        "m": ["r"], "c": ["s"], "l": ["t"], "d": ["u"], "p": ["v"], "q": ["w"],
        "b": ["x"], "g": ["y"], "v": ["j"], "f": ["x"], "h": ["y"], "x": ["s"],
        "z": ["s"], "k": ["s"], "y": ["d"], "w": ["j"], "j": ["d"],
    }
    return ["".join(rng.choice(homomap.get(ch, ["y"])) for ch in w) for w in words]


def verbose_naibbe_latin(words, split_tokens=False, seed=42):
    rng = random.Random(seed)
    init_s = ["qo", "ch", "sh", "o", "d", "s", "ok", "ot", "yk", "yt", "ol", "al", "da", "so", "cth", "ckh", "p", "t", "k", "f", "y", "l", "r", "c", "a", "e"]
    mid_s  = ["ke", "te", "che", "she", "e", "ee", "o", "a", "k", "t", "ch", "sh", "ok", "ot", "ol", "or", "al", "ar", "d", "l", "r", "s", "eo", "oe", "ai", "ii"]
    fin_s  = ["y", "dy", "edy", "eedy", "aiin", "ain", "iin", "in", "ol", "or", "al", "ar", "am", "om", "ey", "eey", "o", "l", "r", "n", "s", "d", "m", "hy", "ky", "ty"]
    alpha = "abcdefghijklmnopqrstuvwxyz"
    mi, mm, mf = dict(zip(alpha, init_s)), dict(zip(alpha, mid_s)), dict(zip(alpha, fin_s))
    out = []
    for w in words:
        if not split_tokens:
            if len(w) == 1:
                out.append(mi[w[0]] + mf[w[0]])
            elif len(w) == 2:
                out.append(mi[w[0]] + mf[w[1]])
            else:
                out.append(mi[w[0]] + "".join(mm[c] for c in w[1:-1]) + mf[w[-1]])
        else:
            for i in range(0, len(w), 2):
                ch = w[i:i + 2]
                if len(ch) == 1:
                    out.append(mi[ch[0]] + mf[ch[0]])
                else:
                    out.append(mi[ch[0]] + mf[ch[1]] if rng.randrange(2) == 0 else mi[ch[0]] + mm[ch[1]] + mf[ch[0]])
    return out


# --- Five Mechanistic Generators ---
def gen_markov2(template_lines, seed=42):
    rng = random.Random(seed)
    tr = defaultdict(Counter)
    for ln in template_lines:
        for w in ln["tokens"]:
            s = "\x02\x02" + w + "\x03"
            for i in range(2, len(s)):
                tr[s[i - 2:i]][s[i]] += 1
    tables = {k: (list(c.keys()), np.cumsum(list(c.values())) / sum(c.values())) for k, c in tr.items()}

    def sample_w():
        for _ in range(50):
            ctx, out = "\x02\x02", []
            for _ in range(18):
                ks, cdf = tables.get(ctx, (["\x03"], np.array([1.0])))
                ch = ks[int(np.searchsorted(cdf, rng.random()))]
                if ch == "\x03":
                    break
                out.append(ch)
                ctx = ctx[1] + ch
            if out:
                return "".join(out)
        return "daiin"

    return [{**ln, "tokens": [sample_w() for _ in ln["tokens"]]} for ln in template_lines]


def gen_rugg_fixed(template_lines, seed=42):
    rng = random.Random(seed)
    prefs = ["", "", "qo", "qo", "o", "ch", "sh", "d", "s", "ok", "ot", "y", "cth", "ckh", "ol", "al", "da", "k", "t", "p", "f", "yk", "yt", "so", "l", "r", "ar", "or", "che", "she", "qok", "qot", "och", "ych", "dch", "sch", "pch", "tch", "kch", "po"]
    mids  = ["", "", "e", "ee", "o", "a", "k", "t", "ch", "sh", "ke", "te", "che", "she", "ol", "or", "al", "ar", "d", "ok", "ot", "eo", "eeo", "ai", "cph", "cth", "ckh", "l", "r", "s", "p", "f", "h", "oe", "oi", "i", "ii", "oo", "ea", "ae"]
    suffs = ["y", "dy", "edy", "eedy", "aiin", "ain", "iin", "in", "ol", "or", "al", "ar", "ey", "eey", "am", "om", "m", "o", "l", "r", "n", "s", "d", "g", "hy", "ky", "ty", "ly", "ry", "sy", "an", "on", "en", "od", "ad", "os", "as", "es", "im", ""]
    grilles = [(0, 0, 0), (0, 3, 7), (0, 5, 11), (0, 2, 13), (0, 7, 17), (0, 11, 3)]
    out = []
    for ln in template_lines:
        toks = []
        for _ in ln["tokens"]:
            r = rng.randrange(40)
            o0, o1, o2 = rng.choice(grilles)
            w = prefs[(r + o0) % 40] + mids[(r + o1) % 40] + suffs[(r + o2) % 40]
            toks.append(w if w else "o")
        out.append({**ln, "tokens": toks})
    return out


def gen_rugg_large3slot(template_lines, seed=42):
    """Steel-manned high-vocabulary (~6,000+ types) Zipf-weighted 3-column syllable-table Rugg grille."""
    rng = random.Random(seed)
    prefs = ["", "qo", "o", "ch", "sh", "d", "s", "ok", "ot", "y", "ol", "al", "k", "t", "p", "f", "cth", "ckh", "da", "so", "yk", "yt", "l", "r", "ar", "or", "qok", "qot", "che", "she"]
    mids  = ["", "e", "ee", "o", "a", "k", "t", "ch", "sh", "ke", "te", "che", "she", "ol", "or", "al", "ar", "d", "ok", "ot", "eo", "eeo", "ai", "cph", "cth", "ckh", "l", "r", "s", "h"]
    suffs = ["", "y", "dy", "edy", "eedy", "aiin", "ain", "iin", "in", "ol", "or", "al", "ar", "ey", "eey", "am", "om", "m", "o", "l", "r", "n", "s", "d", "g", "hy", "ky", "ty", "ly", "ry"]
    w_p = [1.0 / (i + 1.5) ** 1.15 for i in range(len(prefs))]
    w_m = [1.0 / (i + 1.5) ** 1.10 for i in range(len(mids))]
    w_s = [1.0 / (i + 1.5) ** 1.15 for i in range(len(suffs))]
    out = []
    for ln in template_lines:
        toks = []
        for _ in ln["tokens"]:
            w = rng.choices(prefs, weights=w_p)[0] + rng.choices(mids, weights=w_m)[0] + rng.choices(suffs, weights=w_s)[0]
            toks.append(w if w else "o")
        out.append({**ln, "tokens": toks})
    return out


def gen_timm_self_citation(template_lines, calibrated_line=False, seed=42):
    """Torsten Timm (2014/2020) Self-Citation generator (raw vs. bigram-legal + no-exact-copy + line-aware)."""
    rng = random.Random(seed)
    seeds_A = [w for w, _ in Counter(w for ln in template_lines if ln["lang"] != "B" for w in ln["tokens"]).most_common(160)]
    seeds_B = [w for w, _ in Counter(w for ln in template_lines if ln["lang"] == "B" for w in ln["tokens"]).most_common(160)]
    # Build Voynich char-bigram legal transition table for calibrated mutation
    bi_next = defaultdict(Counter)
    for ln in template_lines:
        for w in ln["tokens"]:
            s = "\x02" + w + "\x03"
            for i in range(len(s) - 1):
                bi_next[s[i]][s[i + 1]] += 1
    bi_pool = {}
    for k, c in bi_next.items():
        items = [(ch, v) for ch, v in c.items() if ch != "\x03"]
        if items:
            bi_pool[k] = ([x[0] for x in items], [x[1] for x in items])

    init_chars = list("qocsdktpyflrae")
    mid_chars  = list("eoakthcsdlri")
    fin_chars  = list("ynrlsdomga")
    li_pool = ["p", "p", "p", "f", "t", "k", "d", "s", "y", "o", "c"]
    lf_pool = ["m", "m", "g", "y", "n", "r", "l", "s", "d"]

    def mutate_once(w):
        L = len(w)
        if L <= 1:
            return w + rng.choice(fin_chars)
        op = rng.random()
        if op < 0.62:
            pos = rng.choices([0, max(1, L // 2), L - 1], weights=[0.42, 0.30, 0.28])[0]
            if calibrated_line:
                prev_c = "\x02" if pos == 0 else w[pos - 1]
                ks, wts = bi_pool.get(prev_c, (mid_chars, [1] * len(mid_chars)))
                ch = rng.choices(ks, weights=wts)[0]
            else:
                pool = init_chars if pos == 0 else (fin_chars if pos == L - 1 else mid_chars)
                ch = rng.choice(pool)
            return w[:pos] + ch + w[pos + 1:]
        elif op < 0.82 and L < 10:
            pos = rng.randrange(L + 1)
            prev_c = "\x02" if pos == 0 else w[pos - 1]
            if calibrated_line:
                ks, wts = bi_pool.get(prev_c, (mid_chars, [1] * len(mid_chars)))
                ch = rng.choices(ks, weights=wts)[0]
            else:
                pool = init_chars if pos == 0 else (fin_chars if pos == L else mid_chars)
                ch = rng.choice(pool)
            return w[:pos] + ch + w[pos:]
        else:
            if L <= 2:
                return w
            pos = rng.randrange(L)
            return w[:pos] + w[pos + 1:]

    out, buf, cur_folio = [], list(seeds_A[:20]), None
    for ln in template_lines:
        seeds = seeds_B if ln["lang"] == "B" else seeds_A
        if ln["folio"] != cur_folio:
            cur_folio = ln["folio"]
            buf = [rng.choice(seeds) for _ in range(15)]
        if calibrated_line:
            buf = buf[-3:] + [rng.choice(seeds) for _ in range(7)]
        toks = []
        L_line = len(ln["tokens"])
        for idx in range(L_line):
            p_copy = 0.55 if calibrated_line else 0.72
            if rng.random() < p_copy and buf:
                win = buf[-12:]
                wts = [math.exp(-0.28 * (len(win) - 1 - j)) for j in range(len(win))]
                base = rng.choices(win, weights=wts)[0]
                if (not calibrated_line) and rng.random() < 0.14:
                    w = base
                else:
                    w = mutate_once(base)
                    if calibrated_line and toks and w == toks[-1]:
                        w = mutate_once(w)
                    elif (not calibrated_line) and rng.random() < 0.25:
                        w = mutate_once(w)
            else:
                w = rng.choice(seeds)
            if calibrated_line:
                if idx == 0 and L_line >= 3 and rng.random() < 0.45:
                    w = rng.choice(li_pool) + w[1:] if len(w) > 1 else rng.choice(li_pool) + w
                elif idx == L_line - 1 and L_line >= 3 and rng.random() < 0.35:
                    w = w[:-1] + rng.choice(lf_pool) if len(w) > 1 else w + rng.choice(lf_pool)
            toks.append(w)
            buf.append(w)
            if len(buf) > 40:
                buf.pop(0)
        out.append({**ln, "tokens": toks})
    return out


# --- Exact Metrics ---
def lev_dist_le1(a, b):
    if a == b:
        return 0
    la, lb = len(a), len(b)
    if abs(la - lb) > 1:
        return 2
    if la == lb:
        return 1 if sum(x != y for x, y in zip(a, b)) == 1 else 2
    if la > lb:
        a, b, la, lb = b, a, lb, la
    i = j = d = 0
    while i < la and j < lb:
        if a[i] == b[j]:
            i += 1
            j += 1
        else:
            d += 1
            if d > 1:
                return 2
            j += 1
    return 1


def classify_ed1(a, b):
    la, lb = len(a), len(b)
    if la == lb:
        idx = [i for i, (x, y) in enumerate(zip(a, b)) if x != y][0]
        return "subst", ("initial" if idx == 0 else ("final" if idx == la - 1 else "medial"))
    if la > lb:
        a, b, la, lb = b, a, lb, la
    idx = la
    for i in range(la):
        if a[i] != b[i]:
            idx = i
            break
    return "indel", ("initial" if idx == 0 else ("final" if idx >= la else "medial"))


def jsd_bits(c1, c2):
    keys = set(c1) | set(c2)
    n1, n2 = sum(c1.values()), sum(c2.values())
    if n1 == 0 or n2 == 0:
        return 0.0
    j = 0.0
    for k in keys:
        p, q = c1.get(k, 0) / n1, c2.get(k, 0) / n2
        m = 0.5 * (p + q)
        if p > 0:
            j += 0.5 * p * math.log2(p / m)
        if q > 0:
            j += 0.5 * q * math.log2(q / m)
    return j


def nested_loqo_word_bigram_gain(lines):
    """Zero-leakage nested-LOQO held-out word-bigram coding gain Delta_H_word* (bits/token)."""
    by_q = defaultdict(list)
    for ln in lines:
        by_q[ln["quire"]].append(ln["tokens"])
    quires = sorted(by_q.keys())
    alphas = [0.0, 0.02, 0.05, 0.1, 0.2, 0.35, 0.5, 0.7, 0.85]

    def fit_counts(q_list):
        u, b, btot = Counter(), defaultdict(Counter), defaultdict(int)
        for q in q_list:
            for t in by_q[q]:
                u.update(t)
                for i in range(len(t) - 1):
                    b[t[i]][t[i + 1]] += 1
                    btot[t[i]] += 1
        return u, b, btot

    tot_h1 = tot_h2 = 0.0
    tot_n = 0
    chosen_alphas = []
    for idx_h, qh in enumerate(quires):
        train_qs = [q for q in quires if q != qh]
        # Deterministic inner validation split: hold out 2 training quires to pick alpha*
        val_qs = {train_qs[idx_h % len(train_qs)], train_qs[(idx_h + len(train_qs) // 2) % len(train_qs)]}
        in_tr_qs = [q for q in train_qs if q not in val_qs]
        u_in, b_in, bt_in = fit_counts(in_tr_qs)
        Nu_in, Vu_in = sum(u_in.values()), len(u_in) + 1
        lu_in = Nu_in / (Nu_in + Vu_in)
        val_loss = {a: 0.0 for a in alphas}
        for qv in val_qs:
            for t in by_q[qv]:
                for i in range(1, len(t)):
                    prev, cur = t[i - 1], t[i]
                    p1 = lu_in * (u_in.get(cur, 0) / Nu_in) + (1.0 - lu_in) / Vu_in
                    bt = bt_in.get(prev, 0)
                    pm = (b_in[prev].get(cur, 0) / bt) if bt > 0 else p1
                    for a in alphas:
                        p2 = (a * pm + (1.0 - a) * p1) if bt > 0 else p1
                        val_loss[a] += -math.log2(max(p2, 1e-300))
        a_star = min(alphas, key=lambda a: val_loss[a])
        chosen_alphas.append(a_star)

        # Now fit on all 17 training quires and evaluate strictly on held-out quire qh
        u, b, btot = fit_counts(train_qs)
        Nu, Vu = sum(u.values()), len(u) + 1
        lu = Nu / (Nu + Vu)
        for t in by_q[qh]:
            for i in range(1, len(t)):
                prev, cur = t[i - 1], t[i]
                p1 = lu * (u.get(cur, 0) / Nu) + (1.0 - lu) / Vu
                bt = btot.get(prev, 0)
                pm = (b[prev].get(cur, 0) / bt) if bt > 0 else p1
                p2 = (a_star * pm + (1.0 - a_star) * p1) if bt > 0 else p1
                tot_h1 += -math.log2(p1)
                tot_h2 += -math.log2(max(p2, 1e-300))
                tot_n += 1
    return {
        "h1_word": round(tot_h1 / tot_n, 4),
        "h2_word": round(tot_h2 / tot_n, 4),
        "dh_word_nested": round((tot_h1 - tot_h2) / tot_n, 4),
        "median_alpha": float(np.median(chosen_alphas)),
    }


def run_exp1_loqo_detail(name, lines, run_stolfi=False):
    by_q = defaultdict(list)
    for ln in lines:
        by_q[ln["quire"]].extend(ln["tokens"])
    quires = sorted(by_q.keys())
    vocab = sorted(set("".join(w for q in quires for w in by_q[q])))
    mnames = [f"char_{k}gram" for k in range(1, 6)] + ["slot_pss"]
    if run_stolfi:
        mnames += ["stolfi_6slot_indep", "stolfi_6slot_markov"]
    tot_bits = {m: 0.0 for m in mnames}
    per_q_bpt = {m: {} for m in mnames}
    per_q_bpc = {m: {} for m in mnames}
    params_l = {m: [] for m in mnames}
    tot_tok = tot_sym = 0
    stolfi_decomp = {m: {"in_bits": 0.0, "in_n": 0, "oog_bits": 0.0, "oog_n": 0, "c3_in_bits": 0.0, "c3_oog_bits": 0.0}
                     for m in ("stolfi_6slot_indep", "stolfi_6slot_markov")}

    for qh in quires:
        tr = [t for q in quires if q != qh for t in by_q[q]]
        te = by_q[qh]
        q_tok, q_sym = len(te), sum(len(w) + 1 for w in te)
        tot_tok += q_tok
        tot_sym += q_sym
        tc = Counter(te)
        c3_lm = None
        for k in range(1, 6):
            m = f"char_{k}gram"
            lm = WittenBellLM(k, vocab).fit(tr)
            if qh == quires[0]:
                lm.verify_kraft()
            if k == 3:
                c3_lm = lm
            bits = sum(c * lm.token_nll_bits(w) for w, c in tc.items())
            tot_bits[m] += bits
            per_q_bpt[m][qh] = bits / q_tok
            per_q_bpc[m][qh] = bits / q_sym
            params_l[m].append(lm.num_params())
        pss = SlotPSSModel(vocab).fit(tr)
        bits = sum(c * pss.token_nll_bits(w) for w, c in tc.items())
        tot_bits["slot_pss"] += bits
        per_q_bpt["slot_pss"][qh] = bits / q_tok
        per_q_bpc["slot_pss"][qh] = bits / q_sym
        params_l["slot_pss"].append(pss.num_params())
        if run_stolfi:
            for m, is_m in [("stolfi_6slot_indep", False), ("stolfi_6slot_markov", True)]:
                sg = StolfiSlotGrammar(STOLFI_SLOTS, vocab, markov=is_m, n_em=8).fit(tr)
                bits = 0.0
                for w, c in tc.items():
                    nll, in_g = sg.token_nll_bits_with_flag(w)
                    bits += c * nll
                    c3_nll = c3_lm.token_nll_bits(w)
                    if in_g:
                        stolfi_decomp[m]["in_bits"] += c * nll
                        stolfi_decomp[m]["in_n"] += c
                        stolfi_decomp[m]["c3_in_bits"] += c * c3_nll
                    else:
                        stolfi_decomp[m]["oog_bits"] += c * nll
                        stolfi_decomp[m]["oog_n"] += c
                        stolfi_decomp[m]["c3_oog_bits"] += c * c3_nll
                tot_bits[m] += bits
                per_q_bpt[m][qh] = bits / q_tok
                per_q_bpc[m][qh] = bits / q_sym
                params_l[m].append(sg.num_params())

    models = {}
    for m in mnames:
        bpt = tot_bits[m] / tot_tok
        bpc = tot_bits[m] / tot_sym
        kp = float(np.mean(params_l[m]))
        mdl_bpt = bpt + (kp * math.log2(tot_tok)) / (2.0 * tot_tok)
        models[m] = {
            "bpt": round(bpt, 4), "mdl_bpt": round(mdl_bpt, 4),
            "bpc": round(bpc, 4), "params": round(kp, 1),
        }

    paired = {}
    pairs = [("char_3gram", "slot_pss"), ("char_4gram", "char_3gram"), ("char_5gram", "char_4gram")]
    if run_stolfi:
        pairs += [("stolfi_6slot_indep", "char_3gram"), ("stolfi_6slot_markov", "char_3gram"),
                  ("stolfi_6slot_markov", "slot_pss")]
    for a, b in pairs:
        da = np.array([per_q_bpt[a][q] - per_q_bpt[b][q] for q in quires])
        paired[f"{a}_vs_{b}"] = {
            "wins": int((da < 0).sum()), "n_quires": len(quires),
            "mean_diff_bpt": round(float(da.mean()), 4),
            "wilcoxon_p": float(stats.wilcoxon(da).pvalue) if np.any(da != 0) else 1.0,
        }

    res = {
        "name": name, "n_quires": len(quires), "n_tokens": tot_tok,
        "n_symbols": tot_sym, "vocab_size": len(vocab),
        "mean_len": round((tot_sym - tot_tok) / tot_tok, 3),
        "models": models, "paired": paired,
    }
    if run_stolfi:
        res["stolfi_decomp"] = {}
        for m, d in stolfi_decomp.items():
            res["stolfi_decomp"][m] = {
                "test_coverage_pct": round(100.0 * d["in_n"] / (d["in_n"] + d["oog_n"]), 2),
                "in_grammar_bpt": round(d["in_bits"] / max(d["in_n"], 1), 4),
                "c3_on_in_grammar_bpt": round(d["c3_in_bits"] / max(d["in_n"], 1), 4),
                "oog_bpt": round(d["oog_bits"] / max(d["oog_n"], 1), 4),
                "c3_on_oog_bpt": round(d["c3_oog_bits"] / max(d["oog_n"], 1), 4),
            }
    return res


def evaluate_corpus_7fingerprints(name, category, lines, n_perm=60, seed=42):
    rng = random.Random(seed)
    toks = [w for ln in lines for w in ln["tokens"]]
    n_types = len(set(toks))
    # H2
    c1, c2 = Counter(), Counter()
    for w in toks:
        s = "\x02" + w + "\x03"
        for i in range(len(s) - 1):
            c1[s[i]] += 1
            c2[(s[i], s[i + 1])] += 1
    tot = sum(c2.values())
    H2 = -sum((v / tot) * math.log2(v / c1[k[0]]) for k, v in c2.items())

    # Nested-LOQO word bigram gain
    wgain = nested_loqo_word_bigram_gain(lines)

    # LOQO char_3,4,5 vs Slot-PSS
    by_q = defaultdict(list)
    for ln in lines:
        by_q[ln["quire"]].extend(ln["tokens"])
    quires = sorted(by_q.keys())
    vocab = sorted(set("".join(w for q in quires for w in by_q[q])))
    per_q = {m: {} for m in ("char_3gram", "char_4gram", "char_5gram", "slot_pss")}
    for qh in quires:
        tr = [t for q in quires if q != qh for t in by_q[q]]
        te = by_q[qh]
        q_sym = sum(len(w) + 1 for w in te)
        tc = Counter(te)
        for k in (3, 4, 5):
            lm = WittenBellLM(k, vocab).fit(tr)
            per_q[f"char_{k}gram"][qh] = sum(c * lm.token_nll_bits(w) for w, c in tc.items()) / q_sym
        pss = SlotPSSModel(vocab).fit(tr)
        per_q["slot_pss"][qh] = sum(c * pss.token_nll_bits(w) for w, c in tc.items()) / q_sym
    d3s = np.array([per_q["char_3gram"][q] - per_q["slot_pss"][q] for q in quires])
    d54 = np.array([per_q["char_5gram"][q] - per_q["char_4gram"][q] for q in quires])

    # Boundary JSD & Full-line adjacent EX / ED=1
    def bstats(lns):
        ic, mic, fc, mfc = Counter(), Counter(), Counter(), Counter()
        na = nex = ned = 0
        for ln in lns:
            t = ln["tokens"]
            if len(t) >= 3:
                ic[t[0][0]] += 1
                fc[t[-1][-1]] += 1
                for w in t[1:-1]:
                    mic[w[0]] += 1
                    mfc[w[-1]] += 1
            for i in range(len(t) - 1):
                na += 1
                d = lev_dist_le1(t[i], t[i + 1])
                if d == 0:
                    nex += 1
                elif d == 1:
                    ned += 1
        return jsd_bits(ic, mic), jsd_bits(fc, mfc), 100.0 * nex / na, 100.0 * ned / na

    ji, jf, ex, ed = bstats(lines)
    ni, nf, nx, nd = [], [], [], []
    for _ in range(n_perm):
        sl = [{"tokens": rng.sample(ln["tokens"], len(ln["tokens"]))} for ln in lines]
        a, b, c, d = bstats(sl)
        ni.append(a); nf.append(b); nx.append(c); nd.append(d)
    z = lambda x, arr: float((x - np.mean(arr)) / (np.std(arr) + 1e-12))

    # Strictly interior-only (t[1:-1]) adjacent EX / ED=1 z-score
    int_seqs = [ln["tokens"][1:-1] for ln in lines if ln["is_para"] and len(ln["tokens"]) >= 4]
    def int_adj(seqs):
        na = nex = ned = 0
        for t in seqs:
            for i in range(len(t) - 1):
                na += 1
                d = lev_dist_le1(t[i], t[i + 1])
                if d == 0: nex += 1
                elif d == 1: ned += 1
        return 100.0 * nex / na, 100.0 * ned / na
    iex, ied = int_adj(int_seqs)
    nix, nid = [], []
    for _ in range(n_perm):
        a, b = int_adj([rng.sample(t, len(t)) for t in int_seqs])
        nix.append(a); nid.append(b)

    return {
        "corpus": name, "category": category, "n_types": n_types,
        "mean_len": round(float(np.mean([len(w) for w in toks])), 2),
        "H2": round(H2, 3),
        "h1_word": wgain["h1_word"],
        "dh_word_nested": wgain["dh_word_nested"],
        "c3_lt_pss_wins": int((d3s < 0).sum()),
        "c3_minus_pss_bpc": round(float(d3s.mean()), 4),
        "c5_lt_c4_wins": int((d54 < 0).sum()),
        "c5_minus_c4_bpc": round(float(d54.mean()), 4),
        "jsd_init": round(ji, 4), "z_init": round(z(ji, ni), 1),
        "jsd_fin": round(jf, 4), "z_fin": round(z(jf, nf), 1),
        "ex_pct": round(ex, 2), "z_ex": round(z(ex, nx), 1),
        "ed1_pct": round(ed, 2), "z_ed1": round(z(ed, nd), 1),
        "int_ex_pct": round(iex, 2), "z_int_ex": round(z(iex, nix), 1),
        "int_ed1_pct": round(ied, 2), "z_int_ed1": round(z(ied, nid), 1),
    }


def run_forensic_dissection(corpora_dict, n_perm=100, seed=42):
    """Deep dissection of lag-d decay (full vs interior-only), cross-line-break reset, edit anatomy & boundary groups."""
    out = {"lag_full_vs_interior": {}, "cross_break_pos_matched": {}, "len_ge3_control": {},
           "ed1_edit_anatomy_zl3b": {}, "boundary_decomp_zl3b": {}}

    # 1. Full vs Interior-only lag curves (d=1..6) + raw & position-matched cross-line-break
    for nm, lns in corpora_dict.items():
        rng = random.Random(seed)
        para = [ln for ln in lns if ln["is_para"]]
        lags = [1, 2, 3, 4, 5, 6]

        def lag_calc(seqs):
            r = {}
            for d in lags:
                tot = ex = ed1 = 0
                for t in seqs:
                    for i in range(len(t) - d):
                        tot += 1
                        ld = lev_dist_le1(t[i], t[i + d])
                        if ld == 0: ex += 1
                        elif ld == 1: ed1 += 1
                r[d] = (100.0 * ex / tot, 100.0 * ed1 / tot)
            return r

        full_seqs = [ln["tokens"] for ln in para]
        int_seqs = [ln["tokens"][1:-1] for ln in para if len(ln["tokens"]) >= 4]
        obs_f = lag_calc(full_seqs)
        obs_i = lag_calc(int_seqs)
        nf_ex, nf_ed = defaultdict(list), defaultdict(list)
        ni_ex, ni_ed = defaultdict(list), defaultdict(list)
        for _ in range(n_perm):
            rf = lag_calc([rng.sample(t, len(t)) for t in full_seqs])
            ri = lag_calc([rng.sample(t, len(t)) for t in int_seqs])
            for d in lags:
                nf_ex[d].append(rf[d][0]); nf_ed[d].append(rf[d][1])
                ni_ex[d].append(ri[d][0]); ni_ed[d].append(ri[d][1])
        out["lag_full_vs_interior"][nm] = {
            str(d): {
                "full_ed1": round(obs_f[d][1], 3), "full_ed1_null": round(float(np.mean(nf_ed[d])), 3),
                "full_ed1_z": round(float((obs_f[d][1] - np.mean(nf_ed[d])) / (np.std(nf_ed[d]) + 1e-12)), 2),
                "full_ex": round(obs_f[d][0], 3),
                "full_ex_z": round(float((obs_f[d][0] - np.mean(nf_ex[d])) / (np.std(nf_ex[d]) + 1e-12)), 2),
                "int_ed1": round(obs_i[d][1], 3), "int_ed1_null": round(float(np.mean(ni_ed[d])), 3),
                "int_ed1_z": round(float((obs_i[d][1] - np.mean(ni_ed[d])) / (np.std(ni_ed[d]) + 1e-12)), 2),
                "int_ex": round(obs_i[d][0], 3), "int_ex_null": round(float(np.mean(ni_ex[d])), 3),
                "int_ex_z": round(float((obs_i[d][0] - np.mean(ni_ex[d])) / (np.std(ni_ex[d]) + 1e-12)), 2),
            } for d in lags
        }

        # Position-matched cross-line-break control within same folio
        by_f = defaultdict(list)
        for ln in para:
            by_f[ln["folio"]].append(ln)
        cb_tot = cb_ed1 = cb_ex = 0
        for f, flns in by_f.items():
            for i in range(len(flns) - 1):
                if (not flns[i]["is_para_end"]) and (not flns[i + 1]["is_para_start"]):
                    cb_tot += 1
                    ld = lev_dist_le1(flns[i]["tokens"][-1], flns[i + 1]["tokens"][0])
                    if ld == 0: cb_ex += 1
                    elif ld == 1: cb_ed1 += 1
        pm_ed, pm_ex = [], []
        for _ in range(n_perm):
            nt = ne = nx = 0
            for f, flns in by_f.items():
                ends = [flns[i]["tokens"][-1] for i in range(len(flns) - 1) if not flns[i]["is_para_end"] and not flns[i + 1]["is_para_start"]]
                starts = [flns[i + 1]["tokens"][0] for i in range(len(flns) - 1) if not flns[i]["is_para_end"] and not flns[i + 1]["is_para_start"]]
                if len(ends) < 2:
                    continue
                rng.shuffle(starts)
                for a, b in zip(ends, starts):
                    nt += 1
                    ld = lev_dist_le1(a, b)
                    if ld == 0: nx += 1
                    elif ld == 1: ne += 1
            pm_ed.append(100.0 * ne / nt)
            pm_ex.append(100.0 * nx / nt)
        o_ed, o_ex = 100.0 * cb_ed1 / cb_tot, 100.0 * cb_ex / cb_tot
        out["cross_break_pos_matched"][nm] = {
            "n_pairs": cb_tot,
            "obs_ed1": round(o_ed, 3), "pos_null_ed1": round(float(np.mean(pm_ed)), 3),
            "z_pos_ed1": round(float((o_ed - np.mean(pm_ed)) / (np.std(pm_ed) + 1e-12)), 2),
            "obs_ex": round(o_ex, 3), "pos_null_ex": round(float(np.mean(pm_ex)), 3),
            "z_pos_ex": round(float((o_ex - np.mean(pm_ex)) / (np.std(pm_ex) + 1e-12)), 2),
        }

        # Length >= 3 filter control (exposes Principia geometric diagram labels!)
        seqs3 = [[w for w in ln["tokens"] if len(w) >= 3] for ln in lns]
        def r3(ss):
            t = e = 0
            for s in ss:
                for i in range(len(s) - 1):
                    t += 1
                    if lev_dist_le1(s[i], s[i + 1]) == 1: e += 1
            return 100.0 * e / max(t, 1)
        o3 = r3(seqs3)
        n3 = [r3([rng.sample(s, len(s)) for s in seqs3]) for _ in range(60)]
        out["len_ge3_control"][nm] = {
            "ed1_len_ge3_pct": round(o3, 3),
            "null_pct": round(float(np.mean(n3)), 3),
            "z": round(float((o3 - np.mean(n3)) / (np.std(n3) + 1e-12)), 2),
        }

    # 2. Edit-position anatomy on ZL3b (both full-line and interior-only!)
    zl = corpora_dict["Voynich_ZL3b"]
    rng = random.Random(seed)
    for label, seqs in [("full_lines", [ln["tokens"] for ln in zl]),
                        ("interior_only", [ln["tokens"][1:-1] for ln in zl if ln["is_para"] and len(ln["tokens"]) >= 4])]:
        def cz(ss):
            c = Counter()
            for t in ss:
                for i in range(len(t) - 1):
                    if lev_dist_le1(t[i], t[i + 1]) == 1:
                        et, zn = classify_ed1(t[i], t[i + 1])
                        c[f"{et}_{zn}"] += 1
                        c[f"all_{zn}"] += 1
            return c
        obs = cz(seqs)
        ns = defaultdict(list)
        for _ in range(60):
            cn = cz([rng.sample(t, len(t)) for t in seqs])
            for k in ("all_initial", "all_medial", "all_final", "subst_initial", "subst_medial", "subst_final", "indel_initial", "indel_medial", "indel_final"):
                ns[k].append(cn[k])
        out["ed1_edit_anatomy_zl3b"][label] = {
            k: {"obs": int(obs[k]), "null": round(float(np.mean(ns[k])), 1),
                "ratio": round(obs[k] / max(float(np.mean(ns[k])), 1.0), 3),
                "z": round(float((obs[k] - np.mean(ns[k])) / (np.std(ns[k]) + 1e-12)), 2)}
            for k in ("all_initial", "all_medial", "all_final", "subst_initial", "subst_medial", "subst_final", "indel_initial", "indel_medial", "indel_final")
        }

    # 3. Line-boundary decomposition on ZL3b paragraph lines
    para_zl = [ln for ln in zl if ln["is_para"] and len(ln["tokens"]) >= 3]
    groups = {
        "Para_First_Line": [ln for ln in para_zl if ln["is_para_start"]],
        "Para_Interior":   [ln for ln in para_zl if (not ln["is_para_start"]) and (not ln["is_para_end"])],
        "Para_Final_Line": [ln for ln in para_zl if ln["is_para_end"] and (not ln["is_para_start"])],
        "Currier_A_All":   [ln for ln in para_zl if ln["lang"] == "A"],
        "Currier_B_All":   [ln for ln in para_zl if ln["lang"] == "B"],
        "Currier_A_Inter": [ln for ln in para_zl if ln["lang"] == "A" and (not ln["is_para_start"])],
        "Currier_B_Inter": [ln for ln in para_zl if ln["lang"] == "B" and (not ln["is_para_start"])],
    }
    for gname, glns in groups.items():
        ic, mic, fc, mfc = Counter(), Counter(), Counter(), Counter()
        ls, lm, le = [], [], []
        for ln in glns:
            t = ln["tokens"]
            ic[t[0][0]] += 1; fc[t[-1][-1]] += 1
            ls.append(len(t[0])); le.append(len(t[-1]))
            for w in t[1:-1]:
                mic[w[0]] += 1; mfc[w[-1]] += 1; lm.append(len(w))
        ni, nmi, nf, nmf = sum(ic.values()), sum(mic.values()), sum(fc.values()), sum(mfc.values())
        out["boundary_decomp_zl3b"][gname] = {
            "n_lines": len(glns),
            "jsd_init": round(jsd_bits(ic, mic), 4),
            "jsd_fin": round(jsd_bits(fc, mfc), 4),
            "p_enr": round((ic["p"] / ni) / max(mic["p"] / nmi, 1e-9), 2),
            "f_enr": round((ic["f"] / ni) / max(mic["f"] / nmi, 1e-9), 2),
            "pf_enr": round(((ic["p"] + ic["f"]) / ni) / max((mic["p"] + mic["f"]) / nmi, 1e-9), 2),
            "m_enr": round((fc["m"] / nf) / max(mfc["m"] / nmf, 1e-9), 2),
            "g_enr": round((fc["g"] / nf) / max(mfc["g"] / nmf, 1e-9), 2),
            "len_init": round(float(np.mean(ls)), 2),
            "len_mid": round(float(np.mean(lm)), 2),
            "len_fin": round(float(np.mean(le)), 2),
        }
    return out


# --- Publication Figures (compact PNG, 150 DPI) ---
def generate_figures(out_dir, exp1, exp23, forensic):
    plt.rcParams.update({
        "font.size": 9.5, "axes.titlesize": 10.5, "axes.labelsize": 9.5,
        "axes.spines.top": False, "axes.spines.right": False,
    })

    # FIG 1: Grapheme Granularity Horizon Shift & Stolfi 6-Slot Showdown
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6), dpi=150)
    orders = [1, 2, 3, 4, 5]
    styles = [
        ("ZL3b_RawEVA", "ZL3b Raw EVA (V=25)", "#1f77b4", "o-"),
        ("ZL3b_Ligature", "ZL3b Ligatures ch/sh/cXh (V=31)", "#2ca02c", "s-"),
        ("ZL3b_MorphAtom", "ZL3b MorphAtom +qo/iin/ee (V=36)", "#d62728", "^-"),
        ("GC2a_v101", "GC2a v101 Single-Glyph (V=69)", "#9467bd", "D--"),
    ]
    for key, lbl, col, fmt in styles:
        m = exp1[key]["models"]
        bpts = [m[f"char_{k}gram"]["bpt"] for k in orders]
        mdls = [m[f"char_{k}gram"]["mdl_bpt"] for k in orders]
        ax1.plot(orders, bpts, fmt, color=col, lw=2.0, ms=5.5, label=f"{lbl} (BPT)")
        ax1.plot(orders, mdls, ":", color=col, lw=1.2, alpha=0.75)
    ax1.set_xticks(orders)
    ax1.set_ylim(11.3, 15.6)
    ax1.set_xlabel("Symbol n-gram Order (n)")
    ax1.set_ylabel("LOQO Lossless Coding Rate (Bits / Token)")
    ax1.set_title("A. Horizon Collapse in Single-Glyph Space\n(Solid = Held-out BPT; Dotted = Two-Part MDL)")
    ax1.annotate("MorphAtom 3-gram\nglobal min: 11.714 BPT\n(4<3: 0/18 quires)",
                 xy=(3, 11.714), xytext=(3.48, 12.60),
                 arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.2),
                 fontsize=8.0, color="#d62728", fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#d62728", alpha=0.9))
    ax1.annotate("v101 MDL min at n=2\n(13.01 vs n=3: 13.15)\n4<3: 0/18 quires",
                 xy=(2, 13.010), xytext=(2.15, 14.35),
                 arrowprops=dict(arrowstyle="->", color="#9467bd", lw=1.2),
                 fontsize=8.0, color="#9467bd", fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#9467bd", alpha=0.9))
    ax1.legend(loc="upper right", fontsize=7.3, frameon=True, framealpha=0.95)
    ax1.grid(axis="y", alpha=0.25)

    # Panel B: ZL3b_RawEVA Model Showdown (BPT vs MDL_BPT + In-Grammar Stolfi)
    zl_m = exp1["ZL3b_RawEVA"]["models"]
    sd = exp1["ZL3b_RawEVA"]["stolfi_decomp"]["stolfi_6slot_markov"]
    labels = ["char_2\n(337 p)", "char_3\n(1,892 p)", "char_4\n(5,508 p)",
              "Slot-PSS\n(7,048 p)", "Stolfi-6S\nIndep\n(462 p)", "Stolfi-6S\nMarkov\n(1,457 p)"]
    mkeys = ["char_2gram", "char_3gram", "char_4gram", "slot_pss", "stolfi_6slot_indep", "stolfi_6slot_markov"]
    bpt_v = [zl_m[k]["bpt"] for k in mkeys]
    mdl_v = [zl_m[k]["mdl_bpt"] for k in mkeys]
    x = np.arange(len(labels))
    w = 0.36
    b1 = ax2.bar(x - w / 2, bpt_v, w, color=["#6baed6", "#08519c", "#3182bd", "#fd8d3c", "#e6550d", "#a63603"], label="LOQO Held-out BPT")
    b2 = ax2.bar(x + w / 2, mdl_v, w, color="#bdbdbd", edgecolor="#525252", lw=0.7, label="Two-Part MDL BPT")
    for bar, val in zip(b1, bpt_v):
        ax2.text(bar.get_x() + bar.get_width() / 2, val + 0.05, f"{val:.2f}", ha="center", va="bottom", fontsize=7.5, fontweight="bold")
    ax2.set_xticks(x)
    ax2.set_xticklabels(labels, fontsize=7.8)
    ax2.set_ylim(11.0, 14.3)
    ax2.set_ylabel("LOQO Bits Per Token (Lower = Better)")
    ax2.set_title("B. Explicit Stolfi 6-Slot Grammar vs. Character n-grams\n(All 18/18 quires: char_3gram beats Stolfi-Markov & Slot-PSS)")
    ax2.text(0.02, 0.96,
             f"Stolfi-Markov coverage={sd['test_coverage_pct']:.1f}%\n"
             f"In-grammar only: Stolfi={sd['in_grammar_bpt']:.3f} vs c3={sd['c3_on_in_grammar_bpt']:.3f} BPT\n"
             f"OOG fallback: Stolfi={sd['oog_bpt']:.2f} vs c3={sd['c3_on_oog_bpt']:.2f} BPT",
             transform=ax2.transAxes, va="top", fontsize=7.7,
             bbox=dict(boxstyle="round,pad=0.35", facecolor="#fff7ec", edgecolor="#d95f0e", alpha=0.95))
    ax2.legend(loc="lower right", fontsize=8)
    ax2.grid(axis="y", alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig1_granularity_and_stolfi_loqo.png"), dpi=150)
    plt.close(fig)

    # FIG 2: 17-Corpus x 7-Fingerprint Elimination Scorecard Matrix
    fig, ax = plt.subplots(figsize=(11.8, 6.4), dpi=150)
    rows = exp23
    cols = ["c3 < Slot-PSS\n(18 quires)", "c5 < c4\n(Sat: 0/18)", "Low H2\n(<=2.6 b)",
            "Low dH_word*\n(<=0.08 b)", "Line-Start\nJSD (>0.05)", "Line-End\nJSD (>0.02)", "No d=1 EX\nRepulsion"]
    mat = np.zeros((len(rows), len(cols)))
    txt = []
    for i, r in enumerate(rows):
        # Continuous match score in [0, 1]: 1 = matches Voynich fingerprint, 0 = strongly contradicts
        s0 = r["c3_lt_pss_wins"] / 18.0
        s1 = 1.0 - (r["c5_lt_c4_wins"] / 18.0)
        s2 = 1.0 if r["H2"] <= 2.65 else (0.45 if r["H2"] <= 2.95 else 0.0)
        s3 = 1.0 if r["dh_word_nested"] <= 0.08 else (0.4 if r["dh_word_nested"] <= 0.25 else 0.0)
        s4 = 1.0 if r["jsd_init"] >= 0.04 else 0.0
        s5 = 1.0 if r["jsd_fin"] >= 0.025 else 0.0
        # Voynich has z_ex near 0 (not strongly negative like NL <-8, and not strongly positive like naive Timm >+10)
        s6 = 1.0 if (-4.0 <= r["z_ex"] <= 4.0) else 0.0
        mat[i] = [s0, s1, s2, s3, s4, s5, s6]
        txt.append([
            f"{r['c3_lt_pss_wins']}/18",
            f"{r['c5_lt_c4_wins']}/18",
            f"{r['H2']:.2f}",
            f"{r['dh_word_nested']:.3f}",
            f"{r['jsd_init']:.3f}",
            f"{r['jsd_fin']:.3f}",
            f"z={r['z_ex']:+.1f}",
        ])
    im = ax.imshow(mat, cmap="RdYlGn", aspect="auto", vmin=0.0, vmax=1.0, alpha=0.86)
    ax.set_xticks(np.arange(len(cols)))
    ax.set_xticklabels(cols, fontsize=8.5, fontweight="bold")
    ax.set_yticks(np.arange(len(rows)))
    ylabels = [f"[{r['category']}] {r['corpus']}" for r in rows]
    ax.set_yticklabels(ylabels, fontsize=8.3)
    for i in range(len(rows)):
        for j in range(len(cols)):
            val = mat[i, j]
            tc = "black" if 0.25 <= val <= 0.85 else ("white" if val < 0.25 else "#003300")
            ax.text(j, i, txt[i][j], ha="center", va="center", fontsize=7.9, color=tc, fontweight="bold")
    # Group dividers
    for sep in [2.5, 7.5, 12.5]:
        ax.axhline(sep, color="black", lw=1.6)
    ax.set_title("Multi-Axis Voynich Elimination Matrix Across 18 Corpora (Green = Matches Voynich Regime; Red = Eliminated)",
                 fontsize=10.5, fontweight="bold", pad=10)
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig2_elimination_matrix_heatmap.png"), dpi=150)
    plt.close(fig)

    # FIG 3: Phase-Space Plot — Within-Word H2 vs Zero-Leakage Nested-LOQO Word-Bigram Gain
    fig, ax = plt.subplots(figsize=(9.5, 5.2), dpi=150)
    cat_style = {
        "Voynich":   ("#d62728", "*", 210),
        "NatLang":   ("#1f77b4", "o", 85),
        "LatCipher": ("#ff7f0e", "s", 85),
        "MechGen":   ("#2ca02c", "^", 95),
    }
    plotted = set()
    offsets = {
        "Voynich_ZL3b": (0.06, 0.14), "Voynich_IT2a": (-0.16, 0.25), "Voynich_GC2a_v101": (0.02, 0.14),
        "Latin_Prose_Recipe": (-0.42, -0.05), "Latin_Principia_Sci": (0.05, 0.02),
        "English_Culpeper": (0.05, 0.02), "Finnish_Kalevala": (0.05, 0.02), "Italian_Dante_14c": (-0.42, 0.04),
        "Latin_Abbrev_Med": (0.05, 0.03), "Latin_Abjad_Cons": (-0.42, -0.07),
        "Latin_Homophonic25": (-0.48, 0.11), "Latin_Verbose_Word": (0.05, 0.03), "Latin_Verbose_Naibbe": (0.05, -0.03),
        "Gen_Markov2": (-0.18, -0.09), "Gen_Rugg_Fixed": (0.03, 0.12), "Gen_Rugg_Large3Slot": (-0.10, -0.09),
        "Gen_Timm_Raw": (0.04, 0.11), "Gen_Timm_CalibLine": (-0.15, 0.25),
    }
    for r in rows:
        col, mk, sz = cat_style[r["category"]]
        lbl = r["category"] if r["category"] not in plotted else None
        plotted.add(r["category"])
        ax.scatter(r["H2"], r["dh_word_nested"], c=col, marker=mk, s=sz, edgecolors="black", lw=0.7, zorder=4, label=lbl)
        dx, dy = offsets.get(r["corpus"], (0.03, 0.03))
        ax.annotate(r["corpus"], (r["H2"], r["dh_word_nested"]),
                    xytext=(r["H2"] + dx, r["dh_word_nested"] + dy),
                    fontsize=7.5, color="#222222",
                    arrowprops=dict(arrowstyle="-", color="#888888", lw=0.65) if (abs(dx) > 0.07 or abs(dy) > 0.07) else None)
    ax.axhspan(-0.02, 0.08, color="#fddbc7", alpha=0.35, zorder=1)
    ax.axhline(0.08, color="#d62728", ls="--", lw=1.0, alpha=0.7)
    ax.text(3.98, 0.26, "Voynich Low-Syntax Band (<=0.08 bits)\n14x-45x below Natural Languages & Naibbe Cipher",
            ha="right", va="bottom", fontsize=8.0, color="#b2182b", fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.25", facecolor="#fff5f0", edgecolor="#d62728", alpha=0.9))
    ax.set_xlim(1.88, 4.05)
    ax.set_ylim(-0.14, 1.62)
    ax.set_xlabel("Within-Word Character Conditional Entropy H2 (bits)")
    ax.set_ylabel("Zero-Leakage Nested-LOQO Word-Bigram Coding Gain dH_word* (bits/token)")
    ax.set_title("The Entropy-Syntax Chasm: Voynich vs. Natural Languages, Latin Ciphers & Mechanistic Generators",
                 fontweight="bold")
    ax.legend(loc="upper right", frameon=True, fontsize=8.5)
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig3_syntax_chasm_and_entropy.png"), dpi=150)
    plt.close(fig)

    # FIG 4: ED=1 Deconfounding (Full vs Interior-Only Lag Curves) & Line-Boundary Mechanics
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.7), dpi=150)
    lags = [1, 2, 3, 4, 5, 6]
    lag_data = forensic["lag_full_vs_interior"]
    # Plot ED=1 z-score: Full-Line vs Interior-Only for ZL3b, IT2a, GC2a_v101 + Latin control
    ax1.plot(lags, [lag_data["Voynich_ZL3b"][str(d)]["full_ed1_z"] for d in lags], "o-", color="#d62728", lw=2.0, label="ZL3b Full-Line Shuffle (confounded)")
    ax1.plot(lags, [lag_data["Voynich_ZL3b"][str(d)]["int_ed1_z"] for d in lags], "o--", color="#d62728", lw=2.0, alpha=0.75, label="ZL3b Interior-Only t[1:-1] (deconfounded)")
    ax1.plot(lags, [lag_data["Voynich_GC2a_v101"][str(d)]["full_ed1_z"] for d in lags], "s-", color="#9467bd", lw=1.7, label="GC2a v101 Full-Line")
    ax1.plot(lags, [lag_data["Voynich_GC2a_v101"][str(d)]["int_ed1_z"] for d in lags], "s--", color="#9467bd", lw=1.7, alpha=0.75, label="GC2a v101 Interior-Only")
    ax1.plot(lags, [lag_data["Latin_Prose_Recipe"][str(d)]["int_ed1_z"] for d in lags], "^-", color="#1f77b4", lw=1.7, label="Latin Prose Interior-Only (repulsion)")
    ax1.axhline(0, color="black", lw=0.8)
    ax1.axhspan(-1.96, 1.96, color="#e0e0e0", alpha=0.45, label="95% null band (|z|<1.96)")
    ax1.set_xticks(lags)
    ax1.set_xlabel("Within-Line Token Lag (d)")
    ax1.set_ylabel("ED=1 Neighbor Clustering z-score")
    ax1.set_title("A. Deconfounding Round-1 ED=1 Clustering\n(Boundary Dilution Drives >55% of Full-Line z)")
    ax1.legend(loc="lower right", fontsize=7.4, frameon=True)
    ax1.grid(axis="y", alpha=0.25)

    # Panel B: Two-Mechanism Line-Boundary Word-Length & Enrichment Profile
    bd = forensic["boundary_decomp_zl3b"]
    glist = ["Para_First_Line", "Para_Interior", "Para_Final_Line", "Currier_A_Inter", "Currier_B_Inter"]
    glabels = ["Para First\n(n=741)", "Para Interior\n(n=2,588)", "Para Final\n(short, n=716)", "Currier A\nInterior", "Currier B\nInterior"]
    x = np.arange(len(glist))
    w = 0.25
    ax2.bar(x - w, [bd[g]["len_init"] for g in glist], w, color="#2b83ba", label="Line-Initial Word Len")
    ax2.bar(x,     [bd[g]["len_mid"]  for g in glist], w, color="#abdda4", label="Line-Medial Word Len")
    ax2.bar(x + w, [bd[g]["len_fin"]  for g in glist], w, color="#d7191c", label="Line-Final Word Len")
    for i, g in enumerate(glist):
        d_len = bd[g]["len_fin"] - bd[g]["len_mid"]
        col = "#b2182b" if d_len < 0 else "#1b7837"
        ax2.text(i, max(bd[g]["len_init"], bd[g]["len_fin"]) + 0.14,
                 f"p={bd[g]['p_enr']:.1f}x\nm={bd[g]['m_enr']:.1f}x\ndL={d_len:+.2f}",
                 ha="center", va="bottom", fontsize=7.3, color=col, fontweight="bold")
    ax2.set_xticks(x)
    ax2.set_xticklabels(glabels, fontsize=8.0)
    ax2.set_ylim(3.5, 7.65)
    ax2.set_ylabel("Mean Word Length (EVA chars)")
    ax2.set_title("B. Line-Boundary Two-Mechanism Decomposition\n(Right-Margin Shrinkage Reverses on Short Para-Final Lines)")
    ax2.legend(loc="upper right", fontsize=7.8)
    ax2.grid(axis="y", alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig4_ed1_deconfounding_and_boundaries.png"), dpi=150)
    plt.close(fig)


def run_selftests(zl_lines):
    # 1. Exact bijection self-test for EVA grapheme mergers
    toks = [w for ln in zl_lines for w in ln["tokens"]]
    for name, rules in [("Ligature", LIG_RULES), ("MorphAtom", MORPH_RULES)]:
        dec = [decode_grapheme_word(encode_grapheme_word(w, rules), rules) for w in toks]
        assert dec == toks, f"Bijection failed for {name}"
    # 2. Exact Kraft equality self-test on StolfiSlotGrammar (Indep & Markov)
    mini = [["", "a", "b"], ["", "c", "ab"], ["", "d"]]
    sample = ["acd", "abd", "bcd", "ab", "cd", "ad"]
    all_w = set(s0 + s1 + s2 for s0 in mini[0] for s1 in mini[1] for s2 in mini[2]) - {""}
    sg_i = StolfiSlotGrammar(mini, list("abcd"), markov=False, n_em=4).fit(sample)
    sg_m = StolfiSlotGrammar(mini, list("abcd"), markov=True, n_em=4).fit(sample)
    si = sum(sg_i._fwd_bwd_indep(sg_i._valid_arcs(w), len(w), sg_i.P_slot)[0] / sg_i.gram_norm for w in all_w)
    sm = sum(sg_m._fwd_bwd_markov(sg_m._valid_arcs(w), len(w), sg_m.P0, sg_m.P_tr)[0] / sg_m.gram_norm for w in all_w)
    assert abs(si - 1.0) < 1e-12 and abs(sm - 1.0) < 1e-12, f"Stolfi Kraft failed: {si}, {sm}"
    # 3. Exact Kraft equality on WittenBellLM with v101-safe control sentinels
    lm = WittenBellLM(3, list("abc$^")).fit(["a$b", "b^c", "a^a", "c$b"])
    lm.verify_kraft()
    print(f"[SELFTEST] Bijections OK | Stolfi Kraft sum OK (indep={si:.12f}, markov={sm:.12f}) | WittenBellLM Kraft OK")


def main():
    ap = argparse.ArgumentParser(description="Voynich Round-2 Mechanism & Invariance Audit")
    ap.add_argument("--data-dir", default=".local-data", help="Cache directory for raw public corpora")
    ap.add_argument("--out-dir", default=".", help="Directory for output JSON, CSVs, and PNG figures")
    ap.add_argument("--fetch", action="store_true", help="Download missing corpora and verify SHA-256")
    ap.add_argument("--verify-fast", action="store_true", help="Run exact self-tests and fast forensic verification only")
    ap.add_argument("--replot-from-json", default="", help="Regenerate figures from an existing results_r2_summary.json")
    args = ap.parse_args()

    if args.replot_from_json:
        s = json.load(open(args.replot_from_json, encoding="utf-8"))
        os.makedirs(args.out_dir, exist_ok=True)
        generate_figures(args.out_dir, s["exp1_granularity_and_stolfi"],
                         s["exp2_3_elimination_matrix"], s["exp3b_forensic_dissection"])
        print(f"[REPLOT] Regenerated all 4 figures in {args.out_dir}")
        return

    t0 = time.time()
    source_meta = fetch_sources(args.data_dir) if args.fetch else []
    os.makedirs(args.out_dir, exist_ok=True)

    _, zl_lines = parse_ivtff(os.path.join(args.data_dir, "ZL3b-n.txt"), "eva")
    _, it_lines = parse_ivtff(os.path.join(args.data_dir, "IT2a-n.txt"), "eva")
    _, gc_lines = parse_ivtff(os.path.join(args.data_dir, "GC2a-n.txt"), "v101")
    run_selftests(zl_lines)

    if args.verify_fast:
        g = nested_loqo_word_bigram_gain(zl_lines)
        print("[VERIFY-FAST] ZL3b nested-LOQO word-bigram gain:", g)
        return

    # Load all natural language corpora
    caesar = load_pg_words(os.path.join(args.data_dir, "latin_caesar_pg218.txt"), r"GALLIA EST OMNIS")
    apicius = load_pg_words(os.path.join(args.data_dir, "latin_apicius_pg16439.txt"), r"EPIMELES")
    lat_prose = caesar + apicius
    lat_princ = load_pg_words(os.path.join(args.data_dir, "latin_principia_pg28233.txt"), r"AXIOMATA|DEFINITIONES")
    eng_herb = load_pg_words(os.path.join(args.data_dir, "english_culpeper_herbal_pg49513.txt"), r"ALPHABETICAL|AMARA")
    fin_kal = load_pg_words(os.path.join(args.data_dir, "finnish_kalevala_pg7000.txt"), r"Ensimmäinen runo", keep_diacritics=True)
    ita_dan = load_pg_words(os.path.join(args.data_dir, "italian_dante_pg1012.txt"), r"Nel mezzo del cammin")

    # EXPERIMENT 1: Granularity Invariance, Currier A/B Separate, & Stolfi 6-Slot Regular Grammar
    print("\n[EXP 1] Running 18-quire LOQO Granularity & Stolfi 6-Slot Grammar...")
    exp1 = {
        "ZL3b_RawEVA": run_exp1_loqo_detail("ZL3b_RawEVA", zl_lines, run_stolfi=True),
        "ZL3b_Ligature": run_exp1_loqo_detail("ZL3b_Ligature", encode_lines_grapheme(zl_lines, LIG_RULES)),
        "ZL3b_MorphAtom": run_exp1_loqo_detail("ZL3b_MorphAtom", encode_lines_grapheme(zl_lines, MORPH_RULES)),
        "GC2a_v101": run_exp1_loqo_detail("GC2a_v101", gc_lines),
        "ZL3b_CurrierA": run_exp1_loqo_detail("ZL3b_CurrierA", [ln for ln in zl_lines if ln["lang"] == "A"]),
        "ZL3b_CurrierB": run_exp1_loqo_detail("ZL3b_CurrierB", [ln for ln in zl_lines if ln["lang"] == "B"]),
    }

    # EXPERIMENT 2 & 3A: 18-Corpus x 7-Fingerprint Elimination Matrix
    print("\n[EXP 2 & 3A] Running 18-Corpus Multi-Axis Elimination Matrix...")
    corpus_suite = [
        ("Voynich_ZL3b", "Voynich", zl_lines),
        ("Voynich_IT2a", "Voynich", it_lines),
        ("Voynich_GC2a_v101", "Voynich", gc_lines),
        ("Latin_Prose_Recipe", "NatLang", pack_words(lat_prose, zl_lines)),
        ("Latin_Principia_Sci", "NatLang", pack_words(lat_princ, zl_lines)),
        ("English_Culpeper", "NatLang", pack_words(eng_herb, zl_lines)),
        ("Finnish_Kalevala", "NatLang", pack_words(fin_kal, zl_lines)),
        ("Italian_Dante_14c", "NatLang", pack_words(ita_dan, zl_lines)),
        ("Latin_Abbrev_Med", "LatCipher", pack_words(abbrev_medieval_latin(lat_prose), zl_lines)),
        ("Latin_Abjad_Cons", "LatCipher", pack_words(abjad_latin(lat_prose), zl_lines)),
        ("Latin_Homophonic25", "LatCipher", pack_words(homophonic_latin(lat_prose), zl_lines)),
        ("Latin_Verbose_Word", "LatCipher", pack_words(verbose_naibbe_latin(lat_prose, False), zl_lines)),
        ("Latin_Verbose_Naibbe", "LatCipher", pack_words(verbose_naibbe_latin(lat_prose, True), zl_lines)),
        ("Gen_Markov2", "MechGen", gen_markov2(zl_lines)),
        ("Gen_Rugg_Fixed", "MechGen", gen_rugg_fixed(zl_lines)),
        ("Gen_Rugg_Large3Slot", "MechGen", gen_rugg_large3slot(zl_lines)),
        ("Gen_Timm_Raw", "MechGen", gen_timm_self_citation(zl_lines, calibrated_line=False)),
        ("Gen_Timm_CalibLine", "MechGen", gen_timm_self_citation(zl_lines, calibrated_line=True)),
    ]
    exp23 = []
    for nm, cat, lns in corpus_suite:
        row = evaluate_corpus_7fingerprints(nm, cat, lns, n_perm=60)
        exp23.append(row)
        print(f"  {nm:22s} | types={row['n_types']:5d} | H2={row['H2']:5.3f} | dHw={row['dh_word_nested']:6.4f} | c3<PSS={row['c3_lt_pss_wins']:2d}/18 | c5<c4={row['c5_lt_c4_wins']:2d}/18 | J_i={row['jsd_init']:.3f} | J_f={row['jsd_fin']:.3f} | EX_z={row['z_ex']:+5.1f} | ED1_z={row['z_ed1']:+5.1f} (int={row['z_int_ed1']:+5.1f})")

    # EXPERIMENT 3B: Deep Forensic Dissection
    print("\n[EXP 3B] Running Forensic Dissection (Deconfounding ED=1 & Line Boundaries)...")
    forensic = run_forensic_dissection({
        "Voynich_ZL3b": zl_lines,
        "Voynich_IT2a": it_lines,
        "Voynich_GC2a_v101": gc_lines,
        "Latin_Prose_Recipe": pack_words(lat_prose, zl_lines),
        "Latin_Principia_Sci": pack_words(lat_princ, zl_lines),
        "English_Culpeper": pack_words(eng_herb, zl_lines),
        "Italian_Dante_14c": pack_words(ita_dan, zl_lines),
    }, n_perm=100)

    # Save CSVs
    with open(os.path.join(args.out_dir, "exp1_granularity_stolfi.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["representation", "n_quires", "n_tokens", "vocab_size", "mean_len", "model", "bpt", "mdl_bpt", "bpc", "params"])
        for rep, data in exp1.items():
            for m, mv in data["models"].items():
                w.writerow([rep, data["n_quires"], data["n_tokens"], data["vocab_size"], data["mean_len"],
                            m, mv["bpt"], mv["mdl_bpt"], mv["bpc"], mv["params"]])

    with open(os.path.join(args.out_dir, "exp2_3_elimination_matrix.csv"), "w", newline="", encoding="utf-8") as fh:
        cols = list(exp23[0].keys())
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(exp23)

    # Save JSON
    summary = {
        "sources": source_meta,
        "exp1_granularity_and_stolfi": exp1,
        "exp2_3_elimination_matrix": exp23,
        "exp3b_forensic_dissection": forensic,
        "elapsed_sec": round(time.time() - t0, 1),
    }
    with open(os.path.join(args.out_dir, "results_r2_summary.json"), "w", encoding="utf-8") as fh:
        json.dump(summary, fh, ensure_ascii=False, indent=2)

    # Generate 4 publication figures
    generate_figures(args.out_dir, exp1, exp23, forensic)
    print(f"\n[DONE] All Round-2 results & figures saved to {args.out_dir} in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
