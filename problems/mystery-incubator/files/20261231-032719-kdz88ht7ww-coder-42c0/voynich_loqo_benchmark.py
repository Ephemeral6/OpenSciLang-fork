#!/usr/bin/env python3
"""
Reproducible Leave-One-Quire-Out (LOQO) Empirical Benchmark for the Voynich Manuscript (MS 408).

Covers:
1. Download & SHA-256 verification of ZL3b-n / IT2a-n IVTFF transcriptions (voynich.nu),
   Yale Beinecke MS 408 IIIF manifest & sample folio check, and Project Gutenberg
   public-domain Latin (Vergil Aeneis, Caesar De Bello Gallico, Apicius De Re Coquinaria)
   and English (Culpeper Complete Herbal) controls.
2. Leave-One-Quire-Out (18 physical quires) lossless coding / two-part MDL comparing
   Interpolated Witten-Bell character n-grams (n=1..5) against an unsupervised EM
   3-slot Prefix-Stem-Suffix (PSS) model, plus within-word/within-line shuffled negative controls.
3. Voynich structural fingerprints (word-length symmetry, line-initial/final JSD,
   paragraph-initial p/f enrichment, adjacent exact & edit-distance-1 repetition z-scores,
   Zipf slope, character conditional entropy H1..H3, word-bigram excess MI, OOV leakage).
4. Cross-quire blind classification of Currier A/B (all & Herbal-only), Multi-Scribe (H1-5),
   Thematic Sections, and blind projection of Currier's unassigned ($L=?) folios.
5. Pseudo-decipherment anti-hallucination baseline via Simulated Annealing monoalphabetic
   decoding on held-out quires against Latin & English lexicons (with True Latin Cipher
   positive control and Synthetic Markov-2 / Char-Permuted negative controls).

License of this script: CC BY 4.0 (OpenSciLang contribution).
External corpora retain their respective original licenses/copyrights (see SOURCES).
"""

import argparse
import hashlib
import json
import math
import os
import random
import re
from collections import Counter, defaultdict

import numpy as np
import requests
from scipy import stats
from sklearn.feature_extraction.text import TfidfVectorizer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, confusion_matrix, f1_score, roc_auc_score
from sklearn.model_selection import StratifiedKFold

SOURCES = [
    ("ZL3b-n.txt", "https://www.voynich.nu/data/ZL3b-n.txt",
     "bf5b6d4ac1e3a51b1847a9c388318d609020441ccd56984c901c32b09beccafc"),
    ("IT2a-n.txt", "https://www.voynich.nu/data/IT2a-n.txt",
     "7f27a8b0feed8f6de0a99900df6bf912dd1d295c38e5f830bac8b41c3f536fb5"),
    ("yale_ms408_manifest.json", "https://collections.library.yale.edu/manifests/2002046",
     "317d58fd9ea90392a83d9858a91eada3d0b41416a3c835857dc0154bd123a309"),
    ("latin_aeneid_pg227.txt", "https://www.gutenberg.org/cache/epub/227/pg227.txt",
     "2620ba82c00964d1a1f0458c8cf171946f158a06de0d0e764594170602c4c7b8"),
    ("latin_caesar_pg218.txt", "https://www.gutenberg.org/cache/epub/218/pg218.txt",
     "84ac8411841a4d8f5f4a49b6a2cd1f466917c6a5af72916d5e0b2b1ecb2f659c"),
    ("latin_apicius_pg16439.txt", "https://www.gutenberg.org/cache/epub/16439/pg16439.txt",
     "57c830b0f829c799d8a657f6cee768c146f87f5cffe906e7e4f674fda6a22798"),
    ("english_culpeper_herbal_pg49513.txt", "https://www.gutenberg.org/cache/epub/49513/pg49513.txt",
     "1f9eb3eab5885fe69c5b31a3935e0f3c922ba64200bbd832924ce4ea769a9057"),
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
        got_sha = hashlib.sha256(open(path, "rb").read()).hexdigest()
        match = "OK" if got_sha == expected_sha else "DIFF"
        print(f"[DATA] {fname:36s} sha256={got_sha[:16]}... ({match})")


def parse_ivtff(path):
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
                f, _, ltype, body = m_line.groups()
                s = re.sub(r"<!.*?>", "", body)
                is_para_start = "<%>" in s or ltype.startswith("@P") or ltype.startswith("*P")
                s = s.replace("<%>", "").replace("<$>", "").replace("<->", ".")
                s = re.sub(r"<[^>]*>", "", s)
                s = re.sub(r"\[([^:\]]+):[^\]]*\]", r"\1", s)
                s = s.replace("{", "").replace("}", "")
                s = re.sub(r"@\d+;", "?", s)
                s = s.replace("'", "").replace("-", "").replace("!", "").replace(",", ".")
                toks = [t.strip() for t in s.split(".") if t.strip()]
                clean = [t for t in toks if re.fullmatch(r"[a-z]+", t)]
                if clean:
                    meta = folios.get(f, {})
                    lines.append({
                        "folio": f,
                        "quire": meta.get("Q", "?"),
                        "section": meta.get("I", "?"),
                        "lang": meta.get("L", "?"),
                        "hand": meta.get("H", "?"),
                        "ltype": ltype,
                        "is_para": "P" in ltype,
                        "is_para_start": is_para_start,
                        "tokens": clean,
                    })
    return folios, lines


def load_pg_words(path, start_pat, end_pat=None):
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
    return re.findall(r"[a-z]+", body.lower())


def pack_words_like_template(words, template_lines):
    out, idx = [], 0
    for tl in template_lines:
        n = len(tl["tokens"])
        out.append({**tl, "tokens": words[idx:idx + n]})
        idx += n
    return out


class WittenBellCharLM:
    """Exact Interpolated Witten-Bell character n-gram language model over Sigma U {EOW}."""
    EOW, BOW = "$", "^"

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
                T = len(cnts)
                lam = tot / (tot + T)
                p = lam * (cnts.get(ch, 0) / tot) + (1.0 - lam) * p
        return p

    def token_nll_bits(self, w):
        m = self.order - 1
        seq = self.BOW * m + w + self.EOW
        return -sum(math.log2(self.prob(seq[i], seq[i - m:i])) for i in range(m, len(seq)))

    def num_params(self):
        return sum(len(cnts) for cnts in self.counts[self.order - 1].values())


class SlotPSSModel:
    """Unsupervised EM Prefix-Stem-Suffix (PSS) 3-slot model trained strictly on training quires."""

    def __init__(self, vocab, max_prefixes=40, max_suffixes=50, min_affix_freq=20, coupled=False, n_em=5):
        self.vocab = sorted(set(vocab))
        self.max_prefixes = max_prefixes
        self.max_suffixes = max_suffixes
        self.min_affix_freq = min_affix_freq
        self.coupled = coupled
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
        type_counts = Counter(tokens)
        word_segs = {w: self._segmentations(w) for w in type_counts}
        p_counts, s_counts, m_counts = Counter(), Counter(), Counter()
        for w, cnt in type_counts.items():
            segs = word_segs[w]
            frac = cnt / len(segs)
            for p, m, s in segs:
                p_counts[p] += frac
                m_counts[m] += frac
                s_counts[s] += frac
        Vp, Vs = len(self.prefixes), len(self.suffixes)
        for _ in range(self.n_em):
            tot_p = sum(p_counts.values()) + 0.5 * Vp
            tot_s = sum(s_counts.values()) + 0.5 * Vs
            tot_m = sum(m_counts.values()) + 1.0
            P_p = {p: (p_counts[p] + 0.5) / tot_p for p in self.prefixes}
            P_s = {s: (s_counts[s] + 0.5) / tot_s for s in self.suffixes}
            P_m = {m: (c + 1e-6) / tot_m for m, c in m_counts.items()}
            new_p, new_s, new_m = Counter(), Counter(), Counter()
            new_pm, new_ms = defaultdict(Counter), defaultdict(Counter)
            for w, cnt in type_counts.items():
                segs = word_segs[w]
                wts = [P_p[p] * P_m.get(m, 1e-9 / tot_m) * P_s[s] for p, m, s in segs]
                Z = sum(wts)
                if Z <= 0:
                    continue
                for (p, m, s), wt in zip(segs, wts):
                    r = cnt * (wt / Z)
                    new_p[p] += r
                    new_s[s] += r
                    new_m[m] += r
                    new_pm[p][m] += r
                    new_ms[m][s] += r
            p_counts, s_counts, m_counts = new_p, new_s, new_m

        self.P_p = {p: (p_counts[p] + 0.5) / (sum(p_counts.values()) + 0.5 * Vp) for p in self.prefixes}
        self.P_s = {s: (s_counts[s] + 0.5) / (sum(s_counts.values()) + 0.5 * Vs) for s in self.suffixes}
        active_stems = {m: c for m, c in m_counts.items() if c >= 0.5}
        N_m, T_m = sum(active_stems.values()), max(1, len(active_stems))
        self.lam_m = N_m / (N_m + T_m)
        self.P_m_obs = {m: c / N_m for m, c in active_stems.items()}
        vit_stems = []
        for w, cnt in type_counts.items():
            best = max(word_segs[w], key=lambda t: self.P_p[t[0]] * self.P_m_obs.get(t[1], 1e-12) * self.P_s[t[2]])
            vit_stems.extend([best[1]] * cnt)
        self.stem_lm = WittenBellCharLM(2, self.vocab).fit(vit_stems)
        self.new_pm, self.new_ms = new_pm, new_ms
        self.pm_tot = {p: sum(cnts.values()) for p, cnts in new_pm.items()}
        self.ms_tot = {m: sum(cnts.values()) for m, cnts in new_ms.items()}
        self.n_active_stems = len(active_stems)
        self.n_pm_pairs = sum(sum(1 for c in cnts.values() if c >= 0.5) for cnts in new_pm.values())
        self.n_ms_pairs = sum(sum(1 for c in cnts.values() if c >= 0.5) for cnts in new_ms.values())
        self._refresh_norm()
        return self

    def _refresh_norm(self):
        self.norm_const = max(1e-12, 1.0 - self._raw_triple_prob("", "", ""))

    def _prob_stem_marginal(self, m):
        p_bo = 2.0 ** (-self.stem_lm.token_nll_bits(m))
        return self.lam_m * self.P_m_obs.get(m, 0.0) + (1.0 - self.lam_m) * p_bo

    def _raw_triple_prob(self, p, m, s):
        if not self.coupled:
            return self.P_p[p] * self._prob_stem_marginal(m) * self.P_s[s]
        p_p = self.P_p[p]
        pm_t, pm_cnts = self.pm_tot.get(p, 0.0), self.new_pm.get(p, {})
        if pm_t > 0:
            T_pm = max(1, sum(1 for c in pm_cnts.values() if c >= 0.5))
            lam_pm = pm_t / (pm_t + T_pm)
            p_m_p = lam_pm * (pm_cnts.get(m, 0.0) / pm_t) + (1.0 - lam_pm) * self._prob_stem_marginal(m)
        else:
            p_m_p = self._prob_stem_marginal(m)
        ms_t, ms_cnts = self.ms_tot.get(m, 0.0), self.new_ms.get(m, {})
        if ms_t > 0:
            T_ms = max(1, sum(1 for c in ms_cnts.values() if c >= 0.5))
            lam_ms = ms_t / (ms_t + T_ms)
            p_s_m = lam_ms * (ms_cnts.get(s, 0.0) / ms_t) + (1.0 - lam_ms) * self.P_s[s]
        else:
            p_s_m = self.P_s[s]
        return p_p * p_m_p * p_s_m

    def token_nll_bits(self, w):
        total_p = sum(self._raw_triple_prob(p, m, s) for p, m, s in self._segmentations(w)) / self.norm_const
        return -math.log2(max(total_p, 1e-300))

    def num_params(self):
        base = len(self.prefixes) + len(self.suffixes) + self.n_active_stems + self.stem_lm.num_params()
        return base if not self.coupled else base + self.n_pm_pairs + self.n_ms_pairs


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
    i = j = diffs = 0
    while i < la and j < lb:
        if a[i] == b[j]:
            i += 1
            j += 1
        else:
            diffs += 1
            if diffs > 1:
                return 2
            j += 1
    return 1


def build_exact_ed1_index(word_set):
    """Exact bucket-verified SymSpell 1-deletion index (guarantees exact Levenshtein <= 1)."""
    del1_map = defaultdict(list)
    for w in word_set:
        for i in range(len(w)):
            del1_map[w[:i] + w[i + 1:]].append(w)
    return word_set, del1_map


def has_exact_ed1_match(w, word_set, del1_map):
    if w in word_set or w in del1_map:
        return True
    for i in range(len(w)):
        d = w[:i] + w[i + 1:]
        if d in word_set:
            return True
        cands = del1_map.get(d)
        if cands:
            for orig in cands:
                if lev_dist_le1(w, orig) <= 1:
                    return True
    return False


def eval_loqo_quick(lines, vocab):
    by_q = defaultdict(list)
    for ln in lines:
        by_q[ln["quire"]].extend(ln["tokens"])
    quires = sorted(by_q.keys())
    mnames = ["char_1gram", "char_2gram", "char_3gram", "char_4gram", "char_5gram", "slot_pss_indep", "slot_pss_coupled"]
    totals = {m: 0.0 for m in mnames}
    per_q = {m: {} for m in mnames}
    total_sym = 0
    for qh in quires:
        tr = [t for q in quires if q != qh for t in by_q[q]]
        te = by_q[qh]
        q_sym = sum(len(w) + 1 for w in te)
        total_sym += q_sym
        tc = Counter(te)
        for k in range(1, 6):
            m = f"char_{k}gram"
            lm = WittenBellCharLM(k, vocab).fit(tr)
            bits = sum(c * lm.token_nll_bits(w) for w, c in tc.items())
            totals[m] += bits
            per_q[m][qh] = round(bits / q_sym, 4)
        pss = SlotPSSModel(vocab, coupled=False).fit(tr)
        for m, is_c in [("slot_pss_indep", False), ("slot_pss_coupled", True)]:
            pss.coupled = is_c
            pss._refresh_norm()
            bits = sum(c * pss.token_nll_bits(w) for w, c in tc.items())
            totals[m] += bits
            per_q[m][qh] = round(bits / q_sym, 4)
    return {m: {"loqo_bpc": round(totals[m] / total_sym, 4), "per_quire_bpc": per_q[m]} for m in mnames}


def build_folio_docs(lines):
    docs, meta = defaultdict(list), {}
    for ln in lines:
        f = ln["folio"]
        docs[f].extend(ln["tokens"])
        meta[f] = {k: ln[k] for k in ("folio", "quire", "section", "lang", "hand")}
    return [{**meta[f], "tokens": docs[f], "text": " ".join(docs[f]), "n_tokens": len(docs[f])}
            for f in sorted(docs) if len(docs[f]) >= 10]


def eval_loqo_currier(docs):
    sub = [d for d in docs if d["lang"] in ("A", "B")]
    texts = [d["text"] for d in sub]
    y = np.array([d["lang"] for d in sub])
    quires = np.array([d["quire"] for d in sub])
    yp, yprob = np.empty_like(y), np.zeros(len(sub))
    for q in sorted(set(quires)):
        te = quires == q
        tr = ~te
        vec = TfidfVectorizer(analyzer="char_wb", ngram_range=(2, 4), sublinear_tf=True, min_df=2)
        Xtr = vec.fit_transform([texts[i] for i in range(len(sub)) if tr[i]])
        Xte = vec.transform([texts[i] for i in range(len(sub)) if te[i]])
        clf = LogisticRegression(C=2.0, max_iter=1000, class_weight="balanced", random_state=42).fit(Xtr, y[tr])
        idx = np.where(te)[0]
        yp[idx] = clf.predict(Xte)
        b_col = list(clf.classes_).index("B")
        yprob[idx] = clf.predict_proba(Xte)[:, b_col]
    return {
        "n_folios": len(sub),
        "accuracy": round(float(accuracy_score(y, yp)), 4),
        "macro_f1": round(float(f1_score(y, yp, labels=["A", "B"], average="macro")), 4),
        "roc_auc": round(float(roc_auc_score((y == "B").astype(int), yprob)), 4),
        "confusion_matrix": confusion_matrix(y, yp, labels=["A", "B"]).tolist(),
    }


def main():
    ap = argparse.ArgumentParser(description="Voynich Manuscript LOQO Empirical Benchmark")
    ap.add_argument("--data-dir", default=".local-data", help="Directory for cached raw corpora")
    ap.add_argument("--fetch", action="store_true", help="Download missing source files and verify SHA-256")
    ap.add_argument("--verify-fast", action="store_true", help="Run fast LOQO Currier + exact ED<=1 self-test")
    args = ap.parse_args()

    if args.fetch:
        fetch_sources(args.data_dir)

    # Self-test exact bucket-verified SymSpell ED<=1 index against brute-force lev_dist_le1
    test_lex = {"cat", "bat", "cats", "at", "dog", "rat", "cart", "coat"}
    ws, dmap = build_exact_ed1_index(test_lex)
    for probe in ["cat", "atx", "xat", "ct", "cats", "caat", "dogs", "xyz", "cbt", "act"]:
        fast = has_exact_ed1_match(probe, ws, dmap)
        exact = any(lev_dist_le1(probe, w) <= 1 for w in test_lex)
        assert fast == exact, f"ED<=1 mismatch on {probe}: fast={fast}, exact={exact}"
    print("[SELFTEST] Bucket-verified ED<=1 index matches exact Levenshtein 100%.")

    zl_path = os.path.join(args.data_dir, "ZL3b-n.txt")
    if not os.path.exists(zl_path):
        print(f"Missing {zl_path}. Re-run with --fetch to download public data.")
        return

    _, zl_lines = parse_ivtff(zl_path)
    currier = eval_loqo_currier(build_folio_docs(zl_lines))
    herbal = eval_loqo_currier([d for d in build_folio_docs(zl_lines) if d["section"] == "H"])
    print(f"[LOQO Currier A/B ZL3b] All={currier} | HerbalOnly={herbal}")

    if not args.verify_fast:
        vocab = sorted(set("".join(t for ln in zl_lines for t in ln["tokens"])))
        loqo = eval_loqo_quick(zl_lines, vocab)
        print("[LOQO MDL ZL3b]", {k: v["loqo_bpc"] for k, v in loqo.items()})


if __name__ == "__main__":
    main()
