#!/usr/bin/env python3
"""
Voynich Manuscript Round 4 Multimodal, Typological & Mechanism Audit
====================================================================
Reproducible benchmark covering four interlocking experiments:
  Exp 1A: Intra-line illustration-obstacle (<->) natural experiment (ZL3b & IT2a)
          proving physical-vs-logical double dissociation & calligraphic gallows buffering.
  Exp 1B: 177-folio Yale Beinecke MS 408 IIIF visual paleography LOQO audit,
          f58r/f58v & Scribe 4 cross-modal verdicts, and layout-text regression.
  Exp 2 : Cross-typological 18-quire LOQO stress-test (Vietnamese syllable-spaced,
          Classical Biblical Hebrew & Modern Arabic unvocalized Abjads, Turkish agglutinative,
          Latin, 14c Italian vs Voynich EVA & EVA-Merged).
  Exp 3 : Line-position-conditioned cross-quire LOQO MDL (exact Kraft=1 mixture)
          quantifying lossless structural bits saved across 7 positions vs homogeneous
          natural language and intra-line word-shuffle negative controls.
  Exp 4 : Minimal zero-semantic generator lower bound (9-fingerprint local arena) vs
          irreducible macro-level single-quire/single-section folio lexical specificity
          I_excess(Word; Folio) and long-range lag d=2..100 recurrence.

Usage:
  python voynich_r4_multimodal_typology_audit.py --fetch
  python voynich_r4_multimodal_typology_audit.py --verify-fast
  python voynich_r4_multimodal_typology_audit.py
  python voynich_r4_multimodal_typology_audit.py --replot-from-json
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
import unicodedata
import urllib.request
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed

import cv2
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import fisher_exact, mannwhitneyu, spearmanr, wilcoxon
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, f1_score, roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

# ---------------------------------------------------------------------------
# Public Data Sources (all HTTP timeout=30, openly licensed / public domain)
# ---------------------------------------------------------------------------
TEXT_SOURCES = {
    "ZL3b-n.txt": {
        "url": "https://www.voynich.nu/data/ZL3b-n.txt",
        "license": "Rene Zandbergen (2025), open scholarly EVA v3b transcription",
    },
    "IT2a-n.txt": {
        "url": "https://www.voynich.nu/data/IT2a-n.txt",
        "license": "Rene Zandbergen / EVMT-LSI (2025), open scholarly EVA v2a",
    },
    "yale_ms408_manifest.json": {
        "url": "https://collections.library.yale.edu/manifests/2002046",
        "license": "Yale University Beinecke Library MS 408 Public Domain IIIF v3",
    },
    "vi_vtb_train.conllu": {
        "url": "https://raw.githubusercontent.com/UniversalDependencies/UD_Vietnamese-VTB/master/vi_vtb-ud-train.conllu",
        "license": "Universal Dependencies Vietnamese-VTB (CC BY-SA 4.0)",
    },
    "vi_vtb_dev.conllu": {
        "url": "https://raw.githubusercontent.com/UniversalDependencies/UD_Vietnamese-VTB/master/vi_vtb-ud-dev.conllu",
        "license": "Universal Dependencies Vietnamese-VTB (CC BY-SA 4.0)",
    },
    "vi_vtb_test.conllu": {
        "url": "https://raw.githubusercontent.com/UniversalDependencies/UD_Vietnamese-VTB/master/vi_vtb-ud-test.conllu",
        "license": "Universal Dependencies Vietnamese-VTB (CC BY-SA 4.0)",
    },
    "wlc_Gen.xml": {
        "url": "https://raw.githubusercontent.com/openscriptures/morphhb/master/wlc/Gen.xml",
        "license": "OpenScriptures Westminster Leningrad Codex (Public Domain / CC BY 4.0)",
    },
    "wlc_Exod.xml": {
        "url": "https://raw.githubusercontent.com/openscriptures/morphhb/master/wlc/Exod.xml",
        "license": "OpenScriptures Westminster Leningrad Codex (Public Domain / CC BY 4.0)",
    },
    "wlc_Lev.xml": {
        "url": "https://raw.githubusercontent.com/openscriptures/morphhb/master/wlc/Lev.xml",
        "license": "OpenScriptures Westminster Leningrad Codex (Public Domain / CC BY 4.0)",
    },
    "wlc_Num.xml": {
        "url": "https://raw.githubusercontent.com/openscriptures/morphhb/master/wlc/Num.xml",
        "license": "OpenScriptures Westminster Leningrad Codex (Public Domain / CC BY 4.0)",
    },
    "ar_padt_dev.conllu": {
        "url": "https://raw.githubusercontent.com/UniversalDependencies/UD_Arabic-PADT/master/ar_padt-ud-dev.conllu",
        "license": "Universal Dependencies Arabic-PADT (CC BY-NC-SA 3.0)",
    },
    "ar_padt_test.conllu": {
        "url": "https://raw.githubusercontent.com/UniversalDependencies/UD_Arabic-PADT/master/ar_padt-ud-test.conllu",
        "license": "Universal Dependencies Arabic-PADT (CC BY-NC-SA 3.0)",
    },
    "tr_boun_train.conllu": {
        "url": "https://raw.githubusercontent.com/UniversalDependencies/UD_Turkish-BOUN/master/tr_boun-ud-train.conllu",
        "license": "Universal Dependencies Turkish-BOUN (CC BY-SA 4.0)",
    },
    "latin_caesar_pg218.txt": {
        "url": "https://www.gutenberg.org/cache/epub/218/pg218.txt",
        "license": "Project Gutenberg Public Domain (Caesar)",
    },
    "latin_apicius_pg16439.txt": {
        "url": "https://www.gutenberg.org/cache/epub/16439/pg16439.txt",
        "license": "Project Gutenberg Public Domain (Apicius)",
    },
    "italian_dante_pg1012.txt": {
        "url": "https://www.gutenberg.org/cache/epub/1012/pg1012.txt",
        "license": "Project Gutenberg Public Domain (Dante, 14c Italian)",
    },
}

# Bijective EVA -> MorphAtom glyph compression (single-codepoint private atoms)
MORPH_RULES = [
    ("cth", "\u0100"), ("ckh", "\u0101"), ("cph", "\u0102"), ("cfh", "\u0103"),
    ("ch", "\u0104"), ("sh", "\u0105"),
    ("qo", "\u0106"), ("iiin", "\u0107"), ("iin", "\u0108"),
    ("eee", "\u0109"), ("ee", "\u010a"),
]


def encode_morph_atom(word):
    s = word
    for src, dst in MORPH_RULES:
        s = s.replace(src, dst)
    return s


def decode_morph_atom(word):
    s = word
    for src, dst in reversed(MORPH_RULES):
        s = s.replace(dst, src)
    return s


# ---------------------------------------------------------------------------
# Fetching & SHA-256 Verification
# ---------------------------------------------------------------------------
def fetch_file(url, out_path):
    if os.path.exists(out_path) and os.path.getsize(out_path) > 0:
        b = open(out_path, "rb").read()
        return len(b), hashlib.sha256(b).hexdigest(), False
    req = urllib.request.Request(url, headers={"User-Agent": "OpenSciLang-Research/1.0"})
    with urllib.request.urlopen(req, timeout=30) as r:
        b = r.read()
    with open(out_path, "wb") as f:
        f.write(b)
    return len(b), hashlib.sha256(b).hexdigest(), True


def fetch_all_sources(data_dir):
    os.makedirs(data_dir, exist_ok=True)
    iiif_dir = os.path.join(data_dir, "iiif_400")
    os.makedirs(iiif_dir, exist_ok=True)
    manifest = {}
    for fn, info in TEXT_SOURCES.items():
        p = os.path.join(data_dir, fn)
        sz, sha, dl = fetch_file(info["url"], p)
        manifest[fn] = {
            "url": info["url"],
            "bytes": sz,
            "sha256": sha,
            "license": info["license"],
        }
    # Fetch 177 exact single-folio Yale IIIF 400px images matching ZL3b-n
    man_yale = json.load(open(os.path.join(data_dir, "yale_ms408_manifest.json"), encoding="utf-8"))
    zl_folios = set()
    with open(os.path.join(data_dir, "ZL3b-n.txt"), encoding="utf-8", errors="replace") as f:
        for line in f:
            m = re.match(r"^<(f\d+[rv]\d*)>", line.strip())
            if m:
                zl_folios.add(m.group(1))
    jobs = []
    for it in man_yale.get("items", []):
        lbl = it.get("label", {}).get("none", [""])[0].strip()
        fid = "f" + lbl.lower().replace(" ", "")
        if fid in zl_folios:
            body = it["items"][0]["items"][0]["body"]
            svc = body.get("service", [{}])[0].get("@id") or body.get("service", [{}])[0].get("id")
            url = svc.rstrip("/") + "/full/400,/0/default.jpg"
            jobs.append((fid, url, os.path.join(iiif_dir, f"{fid}.jpg")))
    iiif_meta = {}
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = {ex.submit(fetch_file, url, out): (fid, url) for fid, url, out in jobs}
        for fut in as_completed(futs):
            fid, url = futs[fut]
            sz, sha, _ = fut.result()
            iiif_meta[fid] = {"url": url, "bytes": sz, "sha256": sha}
    iiif_total_bytes = sum(v["bytes"] for v in iiif_meta.values())
    iiif_digest = hashlib.sha256(
        json.dumps(iiif_meta, sort_keys=True).encode("utf-8")
    ).hexdigest()
    manifest["yale_iiif_177_folios_400px"] = {
        "count": len(iiif_meta),
        "total_bytes": iiif_total_bytes,
        "manifest_sha256": iiif_digest,
        "sample_f1r_sha256": iiif_meta.get("f1r", {}).get("sha256", ""),
        "sample_f58r_sha256": iiif_meta.get("f58r", {}).get("sha256", ""),
        "sample_f58v_sha256": iiif_meta.get("f58v", {}).get("sha256", ""),
        "license": "Yale University Beinecke Library MS 408 Public Domain IIIF",
    }
    return manifest


# ---------------------------------------------------------------------------
# IVTFF & Natural Language Parsers
# ---------------------------------------------------------------------------
def parse_ivtff(path):
    """Parse IVTFF file preserving <%> (para start), <$> (para end), and <-> (illustration break)."""
    meta = {}
    records = []
    with open(path, encoding="utf-8", errors="replace") as f:
        for raw in f:
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            mf = re.match(r"^<(f\d+[rv]\d*)>\s*(.*)", line)
            if mf:
                meta[mf.group(1)] = dict(re.findall(r"\$([A-Z])=([^\s>]+)", mf.group(2)))
                continue
            ml = re.match(r"^<(f\d+[rv]\d*)\.(\d+),([^>]+)>\s+(.*)$", line)
            if not ml:
                continue
            fid, lno, ltype, body = ml.group(1), int(ml.group(2)), ml.group(3), ml.group(4)
            m = meta.get(fid, {})
            if "Q" not in m:
                continue
            is_para = len(ltype) >= 2 and ltype[1] == "P"
            is_para_start = ("<%>" in body) or (ltype[0] in ("@", "*"))
            is_para_end = ("<$>" in body) or (ltype[0] == "=")
            body = re.sub(r"<![^>]*>", "", body)
            body = re.sub(r"\[[^\]]*\]", lambda x: x.group(0).split(":")[0].lstrip("["), body)
            body = body.replace("{", "").replace("}", "")
            body = body.replace("<->", " OBSTACLE ")
            body = re.sub(r"<[^>]+>", " ", body)
            body = body.replace(",", ".").replace(" ", ".")
            seq = []
            for p in body.split("."):
                if not p:
                    continue
                if p == "OBSTACLE":
                    seq.append("<->")
                else:
                    clean = re.sub(r"[^a-z]", "", p)
                    if clean:
                        seq.append(clean)
            words = [x for x in seq if x != "<->"]
            if not words:
                continue
            w_entries = []
            for idx, tok in enumerate(seq):
                if tok == "<->":
                    continue
                po = idx > 0 and seq[idx - 1] == "<->"
                no = idx + 1 < len(seq) and seq[idx + 1] == "<->"
                w_entries.append((tok, po, no))
            nw = len(w_entries)
            w_roles = []
            for wi, (w, po, no) in enumerate(w_entries):
                if not is_para:
                    role = "Label"
                elif nw == 1:
                    role = "ParaFirst_Init" if is_para_start else "Line_Final"
                elif wi == 0:
                    role = "ParaFirst_Init" if is_para_start else "Line_Init"
                elif wi == nw - 1:
                    role = "ParaFinal_Final" if is_para_end else "Line_Final"
                elif no:
                    role = "Pre_Obs"
                elif po:
                    role = "Post_Obs"
                else:
                    role = "Line_Mid"
                w_roles.append((w, role))
            records.append({
                "folio": fid,
                "lno": lno,
                "ltype": ltype,
                "Q": m["Q"],
                "L": m.get("L", "?"),
                "H": m.get("H", "?"),
                "I": m.get("I", "?"),
                "is_para": is_para,
                "is_para_start": is_para_start,
                "is_para_end": is_para_end,
                "has_obs": "<->" in seq,
                "n_obs": seq.count("<->"),
                "seq": seq,
                "words": words,
                "w_roles": w_roles,
            })
    return records, meta


def strip_accents_ascii(s):
    s = s.replace("đ", "d").replace("Đ", "d")
    nk = unicodedata.normalize("NFKD", s)
    return "".join(c for c in nk if "a" <= c <= "z")


def load_conllu_tokens(paths, split_spaces=False, ascii_only=False, arabic_only=False):
    toks = []
    for p in paths:
        with open(p, encoding="utf-8") as f:
            for line in f:
                if not line or line.startswith("#"):
                    continue
                cols = line.rstrip("\n").split("\t")
                if len(cols) < 4 or "-" in cols[0] or "." in cols[0]:
                    continue
                if cols[3] == "PUNCT":
                    continue
                w = cols[1].lower()
                parts = w.split() if split_spaces else [w]
                for sub in parts:
                    if ascii_only:
                        c = strip_accents_ascii(sub)
                    elif arabic_only:
                        c = "".join(ch for ch in sub if "\u0621" <= ch <= "\u064a")
                    else:
                        c = "".join(ch for ch in sub if ch.isalpha())
                    if c:
                        toks.append(c)
    return toks


def load_hebrew_wlc(data_dir):
    toks = []
    for fn in ["wlc_Gen.xml", "wlc_Exod.xml", "wlc_Lev.xml", "wlc_Num.xml"]:
        root = ET.parse(os.path.join(data_dir, fn)).getroot()
        for elem in root.iter():
            if elem.tag.endswith("w") and elem.text:
                c = "".join(ch for ch in elem.text if "\u05d0" <= ch <= "\u05ea")
                if c:
                    toks.append(c)
    return toks


def load_gutenberg_tokens(paths):
    toks = []
    for p in paths:
        txt = open(p, encoding="utf-8", errors="replace").read()
        s = txt.find("*** START OF")
        if s != -1:
            txt = txt[txt.find("\n", s) + 1 :]
        e = txt.find("*** END OF")
        if e != -1:
            txt = txt[:e]
        toks.extend(re.findall(r"[a-zA-Z]+", txt.lower()))
    return toks


def pack_records_from_tokens(tokens, template_records):
    out = []
    idx = 0
    for r in template_records:
        nw = len(r["words"])
        ws = tokens[idx : idx + nw]
        idx += nw
        out.append({
            **r,
            "words": ws,
            "w_roles": [(w, rl) for w, (_, rl) in zip(ws, r["w_roles"])],
        })
    return out


# ---------------------------------------------------------------------------
# Fast Exact Information-Theoretic Models (with Kraft=1 Verification)
# ---------------------------------------------------------------------------
class WBCharNgram:
    def __init__(self, n, vocab):
        self.n = n
        self.vocab = list(vocab)
        self.V = len(vocab) + 1
        self.counts = [defaultdict(Counter) for _ in range(n)]
        self.totals = [Counter() for _ in range(n)]
        self._prob_cache = {}

    def fit(self, words):
        BOS, EOS = "\x02", "\x03"
        for w in words:
            seq = [BOS] * (self.n - 1) + list(w) + [EOS]
            for i in range(self.n - 1, len(seq)):
                ch = seq[i]
                for order in range(self.n):
                    ctx = tuple(seq[i - order : i])
                    self.counts[order][ctx][ch] += 1
                    self.totals[order][ctx] += 1
        self._prob_cache.clear()

    def char_prob(self, ctx, ch):
        p = 1.0 / self.V
        for order in range(self.n):
            c_ctx = ctx[len(ctx) - order :] if order > 0 else ()
            tot = self.totals[order].get(c_ctx, 0)
            if tot > 0:
                T = len(self.counts[order][c_ctx])
                cnt = self.counts[order][c_ctx].get(ch, 0)
                p = (cnt + T * p) / (tot + T)
        return p

    def word_prob(self, w):
        cached = self._prob_cache.get(w)
        if cached is not None:
            return cached
        BOS, EOS = "\x02", "\x03"
        seq = [BOS] * (self.n - 1) + list(w) + [EOS]
        p_tot = 1.0
        for i in range(self.n - 1, len(seq)):
            p_tot *= self.char_prob(tuple(seq[i - self.n + 1 : i]), seq[i])
        self._prob_cache[w] = p_tot
        return p_tot

    def bpt(self, words):
        wcnt = Counter(words)
        tot_bits = 0.0
        for w, c in wcnt.items():
            tot_bits -= c * math.log2(max(self.word_prob(w), 1e-15))
        return tot_bits / max(1, len(words))

    def verify_kraft_step(self, ctx):
        s = sum(self.char_prob(ctx, ch) for ch in self.vocab) + self.char_prob(ctx, "\x03")
        return s


class SlotPSSIndep:
    def __init__(self, vocab):
        self.vocab = list(vocab)

    def fit(self, words):
        pc, sc = Counter(), Counter()
        for w in words:
            pc[""] += 1
            sc[""] += 1
            if len(w) >= 2:
                pc[w[:1]] += 1
                sc[w[-1:]] += 1
            if len(w) >= 3:
                pc[w[:2]] += 1
                sc[w[-2:]] += 1
        self.prefs = [""] + [p for p, _ in pc.most_common(40) if p]
        self.sufs = [""] + [s for s, _ in sc.most_common(40) if s]
        p_prob = {p: 1.0 / len(self.prefs) for p in self.prefs}
        s_prob = {s: 1.0 / len(self.sufs) for s in self.sufs}
        wcounts = Counter(words)
        # Precompute valid (p, m, s) segmentations per unique word type (exact mathematical equivalence, >100x faster)
        pref_set = set(self.prefs)
        suf_set = set(self.sufs)
        word_segs = {}
        for w in wcounts:
            lw = len(w)
            vp = [""]
            if lw >= 2 and w[:1] in pref_set:
                vp.append(w[:1])
            if lw >= 3 and w[:2] in pref_set:
                vp.append(w[:2])
            vs = [""]
            if lw >= 2 and w[-1:] in suf_set:
                vs.append(w[-1:])
            if lw >= 3 and w[-2:] in suf_set:
                vs.append(w[-2:])
            segs = []
            for p in vp:
                lp = len(p)
                for s in vs:
                    ls = len(s)
                    if lp + ls < lw:
                        segs.append((p, w[lp : lw - ls], s))
            word_segs[w] = segs
        m_counts = Counter(wcounts)
        for _ in range(5):
            new_p, new_m, new_s = Counter(), Counter(), Counter()
            tot_m = sum(m_counts.values()) + 1.0
            for w, cnt in wcounts.items():
                best_sc, best_seg = -1.0, ("", w, "")
                for p, m, s in word_segs[w]:
                    sc_v = p_prob[p] * s_prob[s] * ((m_counts.get(m, 0) + 0.1) / tot_m)
                    if sc_v > best_sc:
                        best_sc, best_seg = sc_v, (p, m, s)
                bp, bm, bs = best_seg
                new_p[bp] += cnt
                new_m[bm] += cnt
                new_s[bs] += cnt
            tp = sum(new_p.values()) + 0.5 * len(self.prefs)
            ts = sum(new_s.values()) + 0.5 * len(self.sufs)
            p_prob = {p: (new_p[p] + 0.5) / tp for p in self.prefs}
            s_prob = {s: (new_s[s] + 0.5) / ts for s in self.sufs}
            m_counts = new_m
        self.pref_set = pref_set
        self.suf_set = suf_set
        self.p_prob = p_prob
        self.s_prob = s_prob
        self.m_counts = m_counts
        self.m_tot = sum(m_counts.values())
        self.m_types = len(m_counts)
        self.stem_bg = WBCharNgram(2, self.vocab)
        self.stem_bg.fit(list(m_counts.elements()))
        self.p_empty_bg = self.stem_bg.char_prob(("\x02",), "\x03")
        self._stem_cache = {}
        self._w_cache = {}

    def stem_prob(self, m):
        c = self._stem_cache.get(m)
        if c is not None:
            return c
        lam = self.m_tot / (self.m_tot + self.m_types) if self.m_tot > 0 else 0.0
        p_obs = self.m_counts.get(m, 0) / self.m_tot if self.m_tot > 0 else 0.0
        p_bg_ne = self.stem_bg.word_prob(m) / max(1e-12, 1.0 - self.p_empty_bg)
        val = lam * p_obs + (1.0 - lam) * p_bg_ne
        self._stem_cache[m] = val
        return val

    def word_prob(self, w):
        c = self._w_cache.get(w)
        if c is not None:
            return c
        lw = len(w)
        vp = [""]
        if lw >= 2 and w[:1] in self.pref_set:
            vp.append(w[:1])
        if lw >= 3 and w[:2] in self.pref_set:
            vp.append(w[:2])
        vs = [""]
        if lw >= 2 and w[-1:] in self.suf_set:
            vs.append(w[-1:])
        if lw >= 3 and w[-2:] in self.suf_set:
            vs.append(w[-2:])
        pw = 0.0
        for p in vp:
            lp = len(p)
            for s in vs:
                ls = len(s)
                if lp + ls < lw:
                    pw += self.p_prob[p] * self.s_prob[s] * self.stem_prob(w[lp : lw - ls])
        self._w_cache[w] = pw
        return pw

    def bpt(self, words):
        wcnt = Counter(words)
        tot = 0.0
        for w, c in wcnt.items():
            tot -= c * math.log2(max(self.word_prob(w), 1e-15))
        return tot / max(1, len(words))


def ed1_dist(a, b):
    if a == b:
        return 0
    if abs(len(a) - len(b)) > 1:
        return 2
    if len(a) == len(b):
        return sum(x != y for x, y in zip(a, b))
    if len(a) < len(b):
        a, b = b, a
    i = j = diff = 0
    while i < len(a) and j < len(b):
        if a[i] != b[j]:
            diff += 1
            if diff > 1:
                return 2
            i += 1
        else:
            i += 1
            j += 1
    return 1


def jsd_counters(c1, c2):
    keys = set(c1) | set(c2)
    n1 = sum(c1.values()) or 1
    n2 = sum(c2.values()) or 1
    p = np.array([c1[k] / n1 for k in keys], dtype=float)
    q = np.array([c2[k] / n2 for k in keys], dtype=float)
    m = 0.5 * (p + q)
    def kl(a, b):
        mask = a > 0
        return float(np.sum(a[mask] * np.log2(a[mask] / b[mask])))
    return 0.5 * kl(p, m) + 0.5 * kl(q, m)


def nested_loqo_word_gain(q_lines):
    qs = sorted(q_lines.keys())
    gains = []
    alphas = [0.0, 0.02, 0.05, 0.1, 0.2, 0.35, 0.5, 0.7, 0.85]
    for q_te in qs:
        tr_qs = [q for q in qs if q != q_te]
        val_qs = set(tr_qs[::3])
        in_tr = [l for q in tr_qs if q not in val_qs for l in q_lines[q]]
        in_va = [l for q in tr_qs if q in val_qs for l in q_lines[q]]

        def fit_w(lines):
            uni, bi, bitot = Counter(), defaultdict(Counter), Counter()
            for l in lines:
                for i, w in enumerate(l):
                    uni[w] += 1
                    if i > 0:
                        bi[l[i - 1]][w] += 1
                        bitot[l[i - 1]] += 1
            return uni, sum(uni.values()), len(uni), bi, bitot

        u1, ut1, uv1, b1, bt1 = fit_w(in_tr)
        best_a, best_h = 0.0, 1e18
        for a in alphas:
            tb, npairs = 0.0, 0
            for l in in_va:
                for i in range(1, len(l)):
                    prev, cur = l[i - 1], l[i]
                    pu = (u1.get(cur, 0) + 0.5) / (ut1 + 0.5 * (uv1 + 1))
                    bt = bt1.get(prev, 0)
                    p = (a * (b1[prev].get(cur, 0) / bt) + (1 - a) * pu) if bt > 0 else pu
                    tb -= math.log2(max(p, 1e-15))
                    npairs += 1
            h = tb / max(1, npairs)
            if h < best_h:
                best_h, best_a = h, a

        tr_lines = [l for q in tr_qs for l in q_lines[q]]
        u, ut, uv, b, bt = fit_w(tr_lines)
        h0 = h1 = 0.0
        npairs = 0
        for l in q_lines[q_te]:
            for i in range(1, len(l)):
                prev, cur = l[i - 1], l[i]
                pu = (u.get(cur, 0) + 0.5) / (ut + 0.5 * (uv + 1))
                b_tot = bt.get(prev, 0)
                pm = (best_a * (b[prev].get(cur, 0) / b_tot) + (1 - best_a) * pu) if b_tot > 0 else pu
                h0 -= math.log2(max(pu, 1e-15))
                h1 -= math.log2(max(pm, 1e-15))
                npairs += 1
        gains.append((h0 - h1) / max(1, npairs))
    return float(np.mean(gains))


# ---------------------------------------------------------------------------
# EXPERIMENT 1A: Intra-line Illustration Obstacle (<->) Natural Experiment
# ---------------------------------------------------------------------------
def run_exp1a_obstacles(data_dir):
    out = {}
    csv_rows = []
    for key, fn in [("ZL3b", "ZL3b-n.txt"), ("IT2a", "IT2a-n.txt")]:
        recs, _ = parse_ivtff(os.path.join(data_dir, fn))
        para_recs = [r for r in recs if r["is_para"]]
        obs_recs = [r for r in para_recs if r["has_obs"]]

        # Strictly controlled within the EXACT SAME obstacle-containing lines
        same_roles = {k: [] for k in ["SameLine_Ini", "SameLine_Mid", "Pre_Obs", "Post_Obs", "SameLine_Fin"]}
        all_para_fin = []
        all_para_end_fin = []
        by_L = {L: {k: [] for k in same_roles} for L in ("A", "B")}
        obs_pairs = []
        mid_pairs = []

        for r in para_recs:
            ws = r["words"]
            if len(ws) >= 3:
                if r["is_para_end"]:
                    all_para_end_fin.append(ws[-1])
                else:
                    all_para_fin.append(ws[-1])

        for r in obs_recs:
            seq = r["seq"]
            L = r["L"]
            we = []
            for i, tok in enumerate(seq):
                if tok == "<->":
                    continue
                we.append((tok, i > 0 and seq[i - 1] == "<->", i + 1 < len(seq) and seq[i + 1] == "<->"))
            if len(we) < 3:
                continue
            for wi, (w, po, no) in enumerate(we):
                if wi == 0 and not r["is_para_start"]:
                    same_roles["SameLine_Ini"].append(w)
                    if L in by_L:
                        by_L[L]["SameLine_Ini"].append(w)
                elif wi == len(we) - 1 and not r["is_para_end"]:
                    same_roles["SameLine_Fin"].append(w)
                    if L in by_L:
                        by_L[L]["SameLine_Fin"].append(w)
                elif 0 < wi < len(we) - 1:
                    if no:
                        same_roles["Pre_Obs"].append(w)
                        if L in by_L:
                            by_L[L]["Pre_Obs"].append(w)
                    if po:
                        same_roles["Post_Obs"].append(w)
                        if L in by_L:
                            by_L[L]["Post_Obs"].append(w)
                    if not no and not po:
                        same_roles["SameLine_Mid"].append(w)
                        if L in by_L:
                            by_L[L]["SameLine_Mid"].append(w)
                if wi + 1 < len(we):
                    w2 = we[wi + 1][0]
                    if no:
                        obs_pairs.append((w, w2))
                    elif 0 < wi and wi + 1 < len(we) - 1:
                        mid_pairs.append((w, w2))

        def summarize(ws):
            n = len(ws) or 1
            g0 = sum(w[0] in "pftk" for w in ws) / n * 100
            g1 = sum(len(w) >= 2 and w[1] in "pftk" for w in ws) / n * 100
            g_any = sum(any(c in "pftk" for c in w) for w in ws) / n * 100
            yg = sum(len(w) >= 2 and w[0] == "y" and w[1] in "pftk" for w in ws) / n * 100
            og = sum(len(w) >= 2 and w[0] == "o" and w[1] in "pftk" for w in ws) / n * 100
            cg = sum(len(w) >= 2 and w[0] == "c" and w[1] in "pftk" for w in ws) / n * 100
            return {
                "n": len(ws),
                "mean_len": round(float(np.mean([len(w) for w in ws])), 4) if ws else 0.0,
                "mean_len_ge3": round(float(np.mean([len(w) for w in ws if len(w) >= 3])), 4) if ws else 0.0,
                "pct_len_le2": round(sum(len(w) <= 2 for w in ws) / n * 100, 3),
                "pct_ini_pftk": round(g0, 3),
                "pct_g_at_1": round(g1, 3),
                "pct_g0_plus_g1": round(g0 + g1, 3),
                "pct_g_any": round(g_any, 3),
                "pct_ini_yg": round(yg, 3),
                "pct_ini_og": round(og, 3),
                "pct_ini_cg": round(cg, 3),
                "pct_ini_q": round(sum(w[0] == "q" for w in ws) / n * 100, 3),
                "pct_ini_y": round(sum(w[0] == "y" for w in ws) / n * 100, 3),
                "pct_ini_d": round(sum(w[0] == "d" for w in ws) / n * 100, 3),
                "pct_ini_o": round(sum(w[0] == "o" for w in ws) / n * 100, 3),
                "pct_fin_m": round(sum(w[-1] == "m" for w in ws) / n * 100, 3),
                "pct_fin_g": round(sum(w[-1] == "g" for w in ws) / n * 100, 3),
                "pct_fin_mg": round(sum(w[-1] in "mg" for w in ws) / n * 100, 3),
            }

        role_stats = {k: summarize(v) for k, v in same_roles.items()}
        role_stats["AllPara_LineFinal"] = summarize(all_para_fin)
        role_stats["AllPara_ParaFinal"] = summarize(all_para_end_fin)

        # Hypothesis tests
        u_len_pre_mid = mannwhitneyu([len(w) for w in same_roles["Pre_Obs"]], [len(w) for w in same_roles["SameLine_Mid"]])
        u_len_pre_fin = mannwhitneyu([len(w) for w in same_roles["Pre_Obs"]], [len(w) for w in same_roles["SameLine_Fin"]])
        mg_pre = sum(w[-1] in "mg" for w in same_roles["Pre_Obs"])
        mg_mid = sum(w[-1] in "mg" for w in same_roles["SameLine_Mid"])
        mg_fin = sum(w[-1] in "mg" for w in same_roles["SameLine_Fin"])
        fe_mg_pre_fin = fisher_exact([[mg_pre, len(same_roles["Pre_Obs"]) - mg_pre], [mg_fin, len(same_roles["SameLine_Fin"]) - mg_fin]])
        fe_mg_pre_mid = fisher_exact([[mg_pre, len(same_roles["Pre_Obs"]) - mg_pre], [mg_mid, len(same_roles["SameLine_Mid"]) - mg_mid]])

        g0_post = sum(w[0] in "pftk" for w in same_roles["Post_Obs"])
        g0_mid = sum(w[0] in "pftk" for w in same_roles["SameLine_Mid"])
        fe_g0 = fisher_exact([[g0_post, len(same_roles["Post_Obs"]) - g0_post], [g0_mid, len(same_roles["SameLine_Mid"]) - g0_mid]])
        g1_post = sum(len(w) >= 2 and w[1] in "pftk" for w in same_roles["Post_Obs"])
        g1_mid = sum(len(w) >= 2 and w[1] in "pftk" for w in same_roles["SameLine_Mid"])
        fe_g1 = fisher_exact([[g1_post, len(same_roles["Post_Obs"]) - g1_post], [g1_mid, len(same_roles["SameLine_Mid"]) - g1_mid]])
        yg_post = sum(len(w) >= 2 and w[0] == "y" and w[1] in "pftk" for w in same_roles["Post_Obs"])
        yg_mid = sum(len(w) >= 2 and w[0] == "y" and w[1] in "pftk" for w in same_roles["SameLine_Mid"])
        fe_yg = fisher_exact([[yg_post, len(same_roles["Post_Obs"]) - yg_post], [yg_mid, len(same_roles["SameLine_Mid"]) - yg_mid]])
        q_post = sum(w[0] == "q" for w in same_roles["Post_Obs"])
        q_mid = sum(w[0] == "q" for w in same_roles["SameLine_Mid"])
        fe_q = fisher_exact([[q_post, len(same_roles["Post_Obs"]) - q_post], [q_mid, len(same_roles["SameLine_Mid"]) - q_mid]])

        # Cross-obstacle y-echo independence check
        py = sum(a[-1] == "y" for a, b in obs_pairs)
        py_qy = sum(a[-1] == "y" and b[0] == "y" for a, b in obs_pairs)
        npy = len(obs_pairs) - py
        npy_qy = sum(a[-1] != "y" and b[0] == "y" for a, b in obs_pairs)
        fe_yecho = fisher_exact([[py_qy, py - py_qy], [npy_qy, npy - npy_qy]])

        by_L_stats = {L: {k: summarize(v) for k, v in d.items()} for L, d in by_L.items()}

        out[key] = {
            "obs_lines": len(obs_recs),
            "roles": role_stats,
            "by_currier": by_L_stats,
            "tests": {
                "pre_vs_mid_len_mwu_p": float(u_len_pre_mid.pvalue),
                "pre_vs_fin_len_mwu_p": float(u_len_pre_fin.pvalue),
                "pre_vs_fin_mg_or": float(fe_mg_pre_fin.statistic),
                "pre_vs_fin_mg_p": float(fe_mg_pre_fin.pvalue),
                "pre_vs_mid_mg_or": float(fe_mg_pre_mid.statistic),
                "pre_vs_mid_mg_p": float(fe_mg_pre_mid.pvalue),
                "post_vs_mid_g0_or": float(fe_g0.statistic),
                "post_vs_mid_g0_p": float(fe_g0.pvalue),
                "post_vs_mid_g1_or": float(fe_g1.statistic),
                "post_vs_mid_g1_p": float(fe_g1.pvalue),
                "post_vs_mid_yg_or": float(fe_yg.statistic),
                "post_vs_mid_yg_p": float(fe_yg.pvalue),
                "post_vs_mid_q_or": float(fe_q.statistic),
                "post_vs_mid_q_p": float(fe_q.pvalue),
                "post_y_given_pre_y_pct": round(py_qy / max(1, py) * 100, 2),
                "post_y_given_pre_noty_pct": round(npy_qy / max(1, npy) * 100, 2),
                "y_echo_fisher_p": float(fe_yecho.pvalue),
                "across_obs_ed1_pct": round(sum(ed1_dist(a, b) == 1 for a, b in obs_pairs) / max(1, len(obs_pairs)) * 100, 3),
                "same_line_mid_ed1_pct": round(sum(ed1_dist(a, b) == 1 for a, b in mid_pairs) / max(1, len(mid_pairs)) * 100, 3),
            },
        }
        for rname, st in role_stats.items():
            csv_rows.append({"corpus": key, "role": rname, **st})
    return out, csv_rows


# ---------------------------------------------------------------------------
# EXPERIMENT 1B: 177-Folio Yale Beinecke MS 408 IIIF Visual Paleography Audit
# ---------------------------------------------------------------------------
VISUAL_FEAT_NAMES = [
    "line_pitch_norm", "line_pitch_ac", "text_row_frac",
    "cc_h_med", "cc_h_q75", "cc_w_med", "cc_ar_med", "cc_ar_q75",
    "cc_area_med", "sw_mean", "sw_q90",
    "ink_dark_mean", "ink_dark_std",
    "ink_dB", "ink_dG", "ink_dR", "ink_warmth_RminusB", "text_ink_frac",
] + [f"hog_{i * 15:03d}" for i in range(12)]
STROKE_INK_IDX = [3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16]


def extract_visual_features(img_path):
    bgr = cv2.imread(img_path)
    if bgr is None:
        return None
    H, W, _ = bgr.shape
    roi = bgr[int(0.06 * H) : int(0.94 * H), int(0.07 * W) : int(0.93 * W)]
    h, w, _ = roi.shape
    hsv = cv2.cvtColor(roi, cv2.COLOR_BGR2HSV)
    gray = cv2.cvtColor(roi, cv2.COLOR_BGR2GRAY)
    lab = cv2.cvtColor(roi, cv2.COLOR_BGR2LAB)

    bg = cv2.GaussianBlur(gray, (31, 31), 0)
    darkness = bg.astype(np.float32) - gray.astype(np.float32)

    med_a = np.median(lab[:, :, 1])
    med_b = np.median(lab[:, :, 2])
    chroma_dev = np.sqrt(
        (lab[:, :, 1].astype(np.float32) - med_a) ** 2
        + (lab[:, :, 2].astype(np.float32) - med_b) ** 2
    )
    paint_raw = ((chroma_dev > 11.5) & (hsv[:, :, 1] > 42)).astype(np.uint8)
    paint_clean = cv2.morphologyEx(paint_raw, cv2.MORPH_OPEN, cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (3, 3)))
    paint_mask = cv2.dilate(paint_clean, cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (9, 9))) > 0

    ink_raw = (darkness > 18.0) & (~paint_mask) & (gray < 175)
    num_lbl, lbls, stats, _ = cv2.connectedComponentsWithStats(ink_raw.astype(np.uint8), connectivity=8)
    text_mask = np.zeros_like(ink_raw, dtype=np.uint8)
    cc_w, cc_h, cc_ar, cc_area = [], [], [], []
    for i in range(1, num_lbl):
        area = stats[i, cv2.CC_STAT_AREA]
        cw = stats[i, cv2.CC_STAT_WIDTH]
        ch = stats[i, cv2.CC_STAT_HEIGHT]
        if 4 <= area <= 220 and 2 <= ch <= 26 and 2 <= cw <= 50:
            text_mask[lbls == i] = 1
            cc_w.append(cw)
            cc_h.append(ch)
            cc_ar.append(cw / max(1.0, ch))
            cc_area.append(area)
    if int(text_mask.sum()) < 100 or len(cc_h) < 20:
        return None

    hproj = text_mask.mean(axis=1)
    hproj_c = hproj - hproj.mean()
    ac = np.correlate(hproj_c, hproj_c, mode="full")[len(hproj_c) - 1 :]
    if ac[0] > 0:
        ac = ac / ac[0]
    lo, hi = 8, min(36, len(ac) - 1)
    best_lag = lo + int(np.argmax(ac[lo:hi]))
    peak_ac = float(np.max(ac[lo:hi]))
    text_row_frac = float((hproj > (np.percentile(hproj, 60) + 0.01)).mean())

    right_clearances, paint_on_text_rows = [], []
    for y in range(h):
        xs = np.where(text_mask[y] > 0)[0]
        if len(xs) >= 8:
            rmost = xs[-1]
            pr = np.where(paint_mask[y, rmost:])[0]
            dist_p = pr[0] if len(pr) > 0 else (w - rmost)
            right_clearances.append(min(w - rmost, dist_p) / float(w))
            paint_on_text_rows.append(float(paint_mask[y].mean()))

    gx = cv2.Sobel(gray.astype(np.float32), cv2.CV_32F, 1, 0, ksize=3)
    gy = cv2.Sobel(gray.astype(np.float32), cv2.CV_32F, 0, 1, ksize=3)
    mag = np.hypot(gx, gy)
    ang = np.degrees(np.arctan2(gy, gx)) % 180.0
    tm = text_mask > 0
    hog, _ = np.histogram(ang[tm], bins=12, range=(0.0, 180.0), weights=mag[tm])
    hog = hog / (hog.sum() + 1e-9)

    parch_mask = (~paint_mask) & (darkness < 8.0) & (gray > 140)
    parch_bgr = roi[parch_mask].mean(axis=0) if parch_mask.sum() > 50 else roi.mean(axis=(0, 1))
    ink_delta_bgr = (parch_bgr - roi[tm].mean(axis=0)) / 255.0
    ink_dark_mean = float(darkness[tm].mean())
    ink_dark_std = float(darkness[tm].std())

    dt = cv2.distanceTransform(text_mask, cv2.DIST_L2, 3)
    sw_mean = float(dt[tm].mean())
    sw_q90 = float(np.percentile(dt[tm], 90))

    paint_frac = float(paint_clean.mean())
    pm = paint_clean > 0
    if pm.sum() > 20:
        ph = hsv[:, :, 0][pm]
        p_green = float(((ph >= 35) & (ph < 85)).mean()) * paint_frac
        p_blue = float(((ph >= 85) & (ph < 135)).mean()) * paint_frac
        p_red = float(((ph < 20) | (ph >= 160)).mean()) * paint_frac
        p_yel = float(((ph >= 20) & (ph < 35)).mean()) * paint_frac
        ys_p, xs_p = np.where(pm)
        p_cy, p_cx = float(ys_p.mean() / h), float(xs_p.mean() / w)
        p_sy, p_sx = float(ys_p.std() / h), float(xs_p.std() / w)
    else:
        p_green = p_blue = p_red = p_yel = 0.0
        p_cy = p_cx = 0.5
        p_sy = p_sx = 0.0

    v_text = [
        best_lag / float(h), peak_ac, text_row_frac,
        float(np.median(cc_h) / h), float(np.percentile(cc_h, 75) / h),
        float(np.median(cc_w) / w), float(np.median(cc_ar)), float(np.percentile(cc_ar, 75)),
        float(np.median(cc_area)), sw_mean, sw_q90,
        ink_dark_mean, ink_dark_std,
        float(ink_delta_bgr[0]), float(ink_delta_bgr[1]), float(ink_delta_bgr[2]),
        float(ink_delta_bgr[2] - ink_delta_bgr[0]), float(text_mask.mean()),
    ] + [float(x) for x in hog]
    v_illus = [paint_frac, p_green, p_blue, p_red, p_yel, p_cy, p_cx, p_sy, p_sx]
    layout = {
        "paint_frac": paint_frac,
        "paint_on_text_rows": float(np.mean(paint_on_text_rows)) if paint_on_text_rows else 0.0,
        "right_clearance_mean": float(np.mean(right_clearances)) if right_clearances else 0.5,
        "line_pitch_norm": best_lag / float(h),
        "ink_dark_mean": ink_dark_mean,
    }
    return v_text, v_illus, layout


def run_exp1b_iiif_visual(data_dir, zl_recs, meta):
    iiif_dir = os.path.join(data_dir, "iiif_400")
    fids = sorted(f[:-4] for f in os.listdir(iiif_dir) if f.endswith(".jpg"))
    vdata = {}
    for fid in fids:
        res = extract_visual_features(os.path.join(iiif_dir, fid + ".jpg"))
        if res is not None:
            vdata[fid] = res

    def loqo_eval(sub_fids, mode):
        X, y, Q, fs = [], [], [], []
        for fid in sub_fids:
            m = meta.get(fid, {})
            if m.get("L") not in ("A", "B") or fid not in vdata:
                continue
            vt, vi, _ = vdata[fid]
            if mode == "V_text":
                feat = vt
            elif mode == "V_stroke_ink":
                feat = [vt[i] for i in STROKE_INK_IDX]
            elif mode == "V_illus":
                feat = vi
            else:
                feat = vt + vi
            X.append(feat)
            y.append(1 if m["L"] == "B" else 0)
            Q.append(m["Q"])
            fs.append(fid)
        X, y, Q = np.array(X), np.array(y), np.array(Q)
        probs = np.zeros(len(y))
        preds = np.zeros(len(y), dtype=int)
        for q in sorted(set(Q)):
            te = Q == q
            tr = ~te
            if len(set(y[tr])) < 2:
                continue
            clf = make_pipeline(StandardScaler(), LogisticRegression(C=0.5, max_iter=1000, class_weight="balanced"))
            clf.fit(X[tr], y[tr])
            probs[te] = clf.predict_proba(X[te])[:, 1]
            preds[te] = (probs[te] >= 0.5).astype(int)
        rng = np.random.default_rng(42)
        null_aucs = []
        for _ in range(30):
            yp = rng.permutation(y)
            pp = np.zeros(len(y))
            for q in sorted(set(Q)):
                te = Q == q
                tr = ~te
                if len(set(yp[tr])) < 2:
                    continue
                clf = make_pipeline(StandardScaler(), LogisticRegression(C=0.5, max_iter=1000, class_weight="balanced"))
                clf.fit(X[tr], yp[tr])
                pp[te] = clf.predict_proba(X[te])[:, 1]
            null_aucs.append(roc_auc_score(yp, pp))
        return {
            "n_folios": int(len(y)),
            "n_quires": int(len(set(Q))),
            "acc": round(float(accuracy_score(y, preds)), 4),
            "auc": round(float(roc_auc_score(y, probs)), 4),
            "macro_f1": round(float(f1_score(y, preds, average="macro")), 4),
            "null_auc_mean": round(float(np.mean(null_aucs)), 4),
            "null_auc_sd": round(float(np.std(null_aucs)), 4),
            "probs": {f: round(float(p), 4) for f, p in zip(fs, probs)},
        }

    all_fids = sorted(vdata.keys())
    herbal_fids = [f for f in all_fids if meta.get(f, {}).get("I") == "H"]
    loqo_res = {}
    csv_rows = []
    for scope, flist in [("All_Labeled", all_fids), ("Herbal_Only", herbal_fids)]:
        loqo_res[scope] = {}
        for mode in ["V_text", "V_stroke_ink", "V_illus", "V_both"]:
            r = loqo_eval(flist, mode)
            loqo_res[scope][mode] = {k: v for k, v in r.items() if k != "probs"}
            if scope == "All_Labeled" and mode in ("V_text", "V_stroke_ink"):
                loqo_res[scope][mode]["f58r_pB"] = r["probs"].get("f58r", -1.0)
                loqo_res[scope][mode]["f58v_pB"] = r["probs"].get("f58v", -1.0)
            csv_rows.append({"scope": scope, "feature_set": mode, **{k: v for k, v in r.items() if k != "probs"}})

    # Full-fit models for unassigned ($L=?) folios (Scribe 4 J->K->L)
    unassigned = {}
    for mode, idx_list in [("V_text", list(range(len(VISUAL_FEAT_NAMES)))), ("V_stroke_ink", STROKE_INK_IDX)]:
        Xtr, ytr = [], []
        for fid in all_fids:
            L = meta.get(fid, {}).get("L")
            if L in ("A", "B"):
                vt = vdata[fid][0]
                Xtr.append([vt[i] for i in idx_list])
                ytr.append(1 if L == "B" else 0)
        clf = make_pipeline(StandardScaler(), LogisticRegression(C=0.5, max_iter=1000, class_weight="balanced"))
        clf.fit(np.array(Xtr), np.array(ytr))
        for fid in all_fids:
            m = meta.get(fid, {})
            if m.get("L") not in ("A", "B"):
                vt = vdata[fid][0]
                p = float(clf.predict_proba([[vt[i] for i in idx_list]])[0, 1])
                unassigned.setdefault(fid, {"Q": m.get("Q", "?"), "H": m.get("H", "?"), "I": m.get("I", "?")})[mode + "_pB"] = round(p, 4)

    # Univariate physical discriminators within Herbal (A vs B)
    ha = np.array([vdata[f][0] for f in herbal_fids if meta.get(f, {}).get("L") == "A"])
    hb = np.array([vdata[f][0] for f in herbal_fids if meta.get(f, {}).get("L") == "B"])
    uni_herbal = []
    for i, fn in enumerate(VISUAL_FEAT_NAMES):
        u, p = mannwhitneyu(ha[:, i], hb[:, i])
        d = (hb[:, i].mean() - ha[:, i].mean()) / (np.sqrt(0.5 * (ha[:, i].var() + hb[:, i].var())) + 1e-12)
        uni_herbal.append({
            "feature": fn,
            "mean_A": round(float(ha[:, i].mean()), 5),
            "mean_B": round(float(hb[:, i].mean()), 5),
            "cohen_d": round(float(d), 3),
            "mwu_p": float(p),
        })
    uni_herbal.sort(key=lambda x: x["mwu_p"])

    # Cross-modal folio layout <-> text correlations
    folio_lines = defaultdict(list)
    for r in zl_recs:
        if r["is_para"]:
            folio_lines[r["folio"]].append((r["is_para_end"], r["n_obs"], r["words"]))
    corr_rows = []
    for fid, (_, _, lay) in vdata.items():
        fl = folio_lines.get(fid, [])
        if len(fl) < 5:
            continue
        mid_l, fin_l, fin_mg, tot_o = [], [], [], 0
        for is_pe, no, ws in fl:
            tot_o += no
            if len(ws) >= 3 and not is_pe:
                mid_l.extend(len(w) for w in ws[1:-1])
                fin_l.append(len(ws[-1]))
                fin_mg.append(1 if ws[-1][-1] in "mg" else 0)
        if len(fin_l) < 4:
            continue
        corr_rows.append({
            "fid": fid, "L": meta.get(fid, {}).get("L", "?"), "I": meta.get(fid, {}).get("I", "?"),
            "len_drop": float(np.mean(mid_l) - np.mean(fin_l)),
            "mg_rate": float(np.mean(fin_mg)),
            "obs_per_line": float(tot_o / len(fl)),
            **lay,
        })
    cross_corr = {}
    for sname, sub in [
        ("ALL", corr_rows),
        ("Herbal", [r for r in corr_rows if r["I"] == "H"]),
        ("Herbal_A", [r for r in corr_rows if r["I"] == "H" and r["L"] == "A"]),
    ]:
        cross_corr[sname] = {"n": len(sub), "pairs": {}}
        for xk in ["paint_frac", "paint_on_text_rows", "right_clearance_mean", "line_pitch_norm", "ink_dark_mean"]:
            for yk in ["obs_per_line", "len_drop", "mg_rate"]:
                r_v, p_v = spearmanr([z[xk] for z in sub], [z[yk] for z in sub])
                cross_corr[sname]["pairs"][f"{xk}__vs__{yk}"] = {"rho": round(float(r_v), 4), "p": float(p_v)}

    return {
        "n_folios_extracted": len(vdata),
        "loqo": loqo_res,
        "unassigned_visual": unassigned,
        "herbal_top_features": uni_herbal[:12],
        "cross_modal_correlations": cross_corr,
    }, csv_rows


# ---------------------------------------------------------------------------
# EXPERIMENT 2: Cross-Typological 18-Quire LOQO Stress-Test
# ---------------------------------------------------------------------------
def eval_loqo_typology(name, q_lines):
    qs = sorted(q_lines.keys())
    all_w = [w for q in qs for l in q_lines[q] for w in l]
    vocab = sorted(set(ch for w in all_w for ch in w))
    c1, c2 = Counter(), Counter()
    for w in all_w:
        s = "\x02" + w + "\x03"
        for i in range(1, len(s)):
            c1[s[i - 1]] += 1
            c2[(s[i - 1], s[i])] += 1
    tot2 = sum(c2.values())
    h2 = -sum((cnt / tot2) * math.log2(cnt / c1[a]) for (a, b), cnt in c2.items())

    res_n = {n: [] for n in (2, 3, 4, 5)}
    res_pss = []
    for q_te in qs:
        tr = [w for q in qs if q != q_te for l in q_lines[q] for w in l]
        te = [w for l in q_lines[q_te] for w in l]
        for n in (2, 3, 4, 5):
            m = WBCharNgram(n, vocab)
            m.fit(tr)
            res_n[n].append(m.bpt(te))
        pss = SlotPSSIndep(vocab)
        pss.fit(tr)
        res_pss.append(pss.bpt(te))

    c3_lt_pss = sum(a < b for a, b in zip(res_n[3], res_pss))
    c4_lt_c3 = sum(a < b for a, b in zip(res_n[4], res_n[3]))
    c5_lt_c4 = sum(a < b for a, b in zip(res_n[5], res_n[4]))
    d34 = float(np.mean(res_n[4]) - np.mean(res_n[3]))  # negative means 4-gram improves over 3-gram
    p_c3_pss = float(wilcoxon([a - b for a, b in zip(res_n[3], res_pss)]).pvalue)
    p_c4_c3 = float(wilcoxon([a - b for a, b in zip(res_n[4], res_n[3])]).pvalue)
    p_c5_c4 = float(wilcoxon([a - b for a, b in zip(res_n[5], res_n[4])]).pvalue)
    dh_w = nested_loqo_word_gain(q_lines)
    return {
        "corpus": name,
        "V": len(vocab),
        "mean_len": round(float(np.mean([len(w) for w in all_w])), 3),
        "types": len(set(all_w)),
        "H2": round(float(h2), 4),
        "nested_dHw": round(float(dh_w), 4),
        "bpt_c2": round(float(np.mean(res_n[2])), 4),
        "bpt_c3": round(float(np.mean(res_n[3])), 4),
        "bpt_c4": round(float(np.mean(res_n[4])), 4),
        "bpt_c5": round(float(np.mean(res_n[5])), 4),
        "bpt_pss": round(float(np.mean(res_pss)), 4),
        "delta_3_to_4_bpt": round(d34, 4),
        "wins_c3_lt_pss": int(c3_lt_pss),
        "wins_c4_lt_c3": int(c4_lt_c3),
        "wins_c5_lt_c4": int(c5_lt_c4),
        "p_c3_pss": p_c3_pss,
        "p_c4_c3": p_c4_c3,
        "p_c5_c4": p_c5_c4,
    }


def run_exp2_typology(data_dir, zl_recs):
    geom = defaultdict(list)
    for r in zl_recs:
        geom[r["Q"]].append(r["words"])
    geom = dict(geom)

    def pack(toks):
        out, idx = {}, 0
        for q in sorted(geom.keys()):
            ql = []
            for l in geom[q]:
                L = len(l)
                ql.append(toks[idx : idx + L])
                idx += L
            out[q] = ql
        return out

    # Bijective MorphAtom verification
    all_zl_words = [w for q in sorted(geom) for l in geom[q] for w in l]
    for w in set(all_zl_words):
        assert decode_morph_atom(encode_morph_atom(w)) == w, f"Bijection failed on {w}"
    geom_merged = {q: [[encode_morph_atom(w) for w in l] for l in ls] for q, ls in geom.items()}

    vi_paths = [os.path.join(data_dir, x) for x in ["vi_vtb_train.conllu", "vi_vtb_dev.conllu", "vi_vtb_test.conllu"]]
    corpora = [
        ("Voynich_ZL3b_EVA", geom),
        ("Voynich_EVA_Merged", geom_merged),
        ("Vietnamese_Unicode_Syl", pack(load_conllu_tokens(vi_paths, split_spaces=True, ascii_only=False))),
        ("Vietnamese_ASCII_Syl", pack(load_conllu_tokens(vi_paths, split_spaces=True, ascii_only=True))),
        ("Hebrew_WLC_Abjad", pack(load_hebrew_wlc(data_dir))),
        ("Arabic_PADT_Abjad", pack(load_conllu_tokens([os.path.join(data_dir, "ar_padt_dev.conllu"), os.path.join(data_dir, "ar_padt_test.conllu")], arabic_only=True))),
        ("Turkish_BOUN_Agglut", pack(load_conllu_tokens([os.path.join(data_dir, "tr_boun_train.conllu")]))),
        ("Latin_CaesarApicius", pack(load_gutenberg_tokens([os.path.join(data_dir, "latin_caesar_pg218.txt"), os.path.join(data_dir, "latin_apicius_pg16439.txt")]))),
        ("Italian_Dante14c", pack(load_gutenberg_tokens([os.path.join(data_dir, "italian_dante_pg1012.txt")]))),
    ]
    rows = []
    for name, ql in corpora:
        rows.append(eval_loqo_typology(name, ql))
    return rows


# ---------------------------------------------------------------------------
# EXPERIMENT 3: Line-Position-Conditioned Cross-Quire LOQO MDL
# ---------------------------------------------------------------------------
ROLES_7 = ["ParaFirst_Init", "Line_Init", "Line_Mid", "Pre_Obs", "Post_Obs", "Line_Final", "ParaFinal_Final"]


def run_exp3_single(name, records):
    para_recs = [r for r in records if r["is_para"]]
    qs = sorted(set(r["Q"] for r in para_recs))
    all_w = [w for r in para_recs for w, _ in r["w_roles"]]
    vocab = sorted(set(ch for w in all_w for ch in w))
    lambdas = [0.0, 0.2, 0.4, 0.6, 0.75, 0.85, 0.92, 0.97]

    q_glob, q_pos = [], []
    role_gains = defaultdict(list)
    lang_gains = defaultdict(list)
    sec_gains = defaultdict(list)
    kraft_max_err = 0.0

    for q_te in qs:
        tr_recs = [r for r in para_recs if r["Q"] != q_te]
        te_recs = [r for r in para_recs if r["Q"] == q_te]
        tr_qs = [q for q in qs if q != q_te]
        val_qs = set(tr_qs[::3])
        in_tr = [r for r in tr_recs if r["Q"] not in val_qs]
        in_va = [r for r in tr_recs if r["Q"] in val_qs]

        mg_in = WBCharNgram(3, vocab)
        mg_in.fit([w for r in in_tr for w, _ in r["w_roles"]])
        mr_in = {}
        for rl in ROLES_7:
            ws = [w for r in in_tr for w, rr in r["w_roles"] if rr == rl]
            m = WBCharNgram(3, vocab)
            if ws:
                m.fit(ws)
            mr_in[rl] = m

        best_lam = {}
        for rl in ROLES_7:
            va_ws = [w for r in in_va for w, rr in r["w_roles"] if rr == rl]
            if not va_ws:
                best_lam[rl] = 0.0
                continue
            pgs = [mg_in.word_prob(w) for w in va_ws]
            prs = [mr_in[rl].word_prob(w) for w in va_ws]
            bl, bh = 0.0, 1e18
            for lam in lambdas:
                h = -sum(math.log2(max(lam * pr + (1.0 - lam) * pg, 1e-15)) for pg, pr in zip(pgs, prs))
                if h < bh:
                    bh, bl = h, lam
            best_lam[rl] = bl

        mg = WBCharNgram(3, vocab)
        mg.fit([w for r in tr_recs for w, _ in r["w_roles"]])
        mr = {}
        for rl in ROLES_7:
            ws = [w for r in tr_recs for w, rr in r["w_roles"] if rr == rl]
            m = WBCharNgram(3, vocab)
            if ws:
                m.fit(ws)
            mr[rl] = m
        # Verify exact Kraft sum on convex step distribution
        if q_te == qs[0]:
            k_g = mg.verify_kraft_step(("\x02", "\x02"))
            k_r = mr["Line_Init"].verify_kraft_step(("\x02", "\x02"))
            kraft_max_err = max(abs(k_g - 1.0), abs(k_r - 1.0))

        bg = bp = 0.0
        nt = 0
        for r in te_recs:
            for w, rl in r["w_roles"]:
                pg = mg.word_prob(w)
                pr = mr[rl].word_prob(w)
                lam = best_lam[rl]
                pm = lam * pr + (1.0 - lam) * pg
                dg = -math.log2(max(pg, 1e-15))
                dp = -math.log2(max(pm, 1e-15))
                bg += dg
                bp += dp
                nt += 1
                role_gains[rl].append(dg - dp)
                lang_gains[r["L"]].append(dg - dp)
                sec_gains[r["I"]].append(dg - dp)
        q_glob.append(bg / nt)
        q_pos.append(bp / nt)

    diffs = [a - b for a, b in zip(q_glob, q_pos)]
    wins = sum(d > 0 for d in diffs)
    p_w = float(wilcoxon(diffs).pvalue) if any(d != 0 for d in diffs) else 1.0
    tot_bits = float(sum(sum(v) for v in role_gains.values()))
    n_tok = sum(len(v) for v in role_gains.values())
    return {
        "corpus": name,
        "n_quires": len(qs),
        "n_para_tokens": n_tok,
        "global_bpt": round(float(np.mean(q_glob)), 4),
        "pos_bpt": round(float(np.mean(q_pos)), 4),
        "gain_bpt": round(float(np.mean(diffs)), 4),
        "total_bits_saved": round(tot_bits, 1),
        "wins": int(wins),
        "wilcoxon_p": p_w,
        "kraft_max_err": kraft_max_err,
        "by_role": {
            rl: {
                "n": len(role_gains[rl]),
                "gain_bpt": round(float(np.mean(role_gains[rl])), 4) if role_gains[rl] else 0.0,
                "bits_saved": round(float(sum(role_gains[rl])), 1),
            }
            for rl in ROLES_7
        },
        "by_currier": {
            L: {"n": len(vs), "gain_bpt": round(float(np.mean(vs)), 4)}
            for L, vs in sorted(lang_gains.items())
        },
        "by_section": {
            I: {"n": len(vs), "gain_bpt": round(float(np.mean(vs)), 4)}
            for I, vs in sorted(sec_gains.items())
            if len(vs) >= 200
        },
    }


def run_exp3_all(data_dir, zl_recs, it2a_recs):
    # Homogeneous single-author 14c Italian control packed into ZL3b geometry
    it_words = load_gutenberg_tokens([os.path.join(data_dir, "italian_dante_pg1012.txt")])
    it_packed = pack_records_from_tokens(it_words, zl_recs)

    # Exact intra-line word-shuffle negative control (preserves folio/dialect/section/line-bag, destroys position!)
    rng = random.Random(2026)
    shuf_recs = []
    for r in zl_recs:
        ws = list(r["words"])
        rng.shuffle(ws)
        shuf_recs.append({
            **r,
            "words": ws,
            "w_roles": [(w, rl) for w, (_, rl) in zip(ws, r["w_roles"])],
        })

    results = [
        run_exp3_single("Voynich_ZL3b", zl_recs),
        run_exp3_single("Voynich_IT2a", it2a_recs),
        run_exp3_single("Italian_Dante_Homogeneous", it_packed),
        run_exp3_single("Null_WordShuffle_InLine", shuf_recs),
    ]
    csv_rows = []
    for res in results:
        row = {
            "corpus": res["corpus"],
            "n_quires": res["n_quires"],
            "n_para_tokens": res["n_para_tokens"],
            "global_bpt": res["global_bpt"],
            "pos_bpt": res["pos_bpt"],
            "gain_bpt": res["gain_bpt"],
            "total_bits_saved": res["total_bits_saved"],
            "wins": res["wins"],
            "wilcoxon_p": res["wilcoxon_p"],
        }
        for rl in ROLES_7:
            row[f"gain_{rl}"] = res["by_role"][rl]["gain_bpt"]
        csv_rows.append(row)
    return results, csv_rows


# ---------------------------------------------------------------------------
# EXPERIMENT 4: Minimal Zero-Semantic Generator Lower Bound vs Macro Residual
# ---------------------------------------------------------------------------
def build_minimal_generators(zl_recs):
    """Build two strictly zero-semantic generators matching ZL3b line/folio/dialect geometry:
      1. Gen_PosMk2_PrefixDrift: Dialect+Position char-2gram Markov + calibrated intra-line
         prefix-only ED=1 drift (no exact adjacent copy) + mild d=2 exact rebound.
      2. Gen_PosMk2_NoDrift    : Ablation without intra-line drift/rebound.
      3. Gen_FolioTimm         : Folio-scoped Timm self-citation + position boundary bias.
    """
    # Fit dialect x role char-2gram transition tables
    trans = defaultdict(lambda: defaultdict(list))
    prefix_pool = defaultdict(list)
    for r in zl_recs:
        L = r["L"]
        for w, rl in r["w_roles"]:
            seq = "\x02" + w + "\x03"
            for i in range(1, len(seq)):
                trans[(L, rl)][seq[i - 1]].append(seq[i])
            if rl == "Line_Mid" and len(w) >= 3:
                prefix_pool[(L, w[1])].append(w[0])

    def sample_mk2(rng, key):
        tbl = trans.get(key) or trans.get(("A", "Line_Mid"))
        for _ in range(30):
            c = "\x02"
            out = []
            while len(out) < 15:
                nxt = rng.choice(tbl.get(c, ["\x03"]))
                if nxt == "\x03":
                    break
                out.append(nxt)
                c = nxt
            if out:
                return "".join(out)
        return "daiin"

    def gen_pos_mk2(seed, p_prefix_drift=0.0, p_d2_rebound=0.0):
        rng = random.Random(seed)
        out = []
        for r in zl_recs:
            L = r["L"]
            ws = []
            w_roles = []
            for wi, (_, rl) in enumerate(r["w_roles"]):
                if rl == "Line_Mid" and wi >= 2 and p_d2_rebound > 0 and rng.random() < p_d2_rebound:
                    w = ws[wi - 2]
                elif rl == "Line_Mid" and wi >= 1 and len(ws[-1]) >= 3 and p_prefix_drift > 0 and rng.random() < p_prefix_drift:
                    prev = ws[-1]
                    cands = [ch for ch in prefix_pool.get((L, prev[1]), list("ocsdyq")) if ch != prev[0]]
                    w = (rng.choice(cands) + prev[1:]) if cands else sample_mk2(rng, (L, rl))
                else:
                    w = sample_mk2(rng, (L, rl))
                ws.append(w)
                w_roles.append((w, rl))
            out.append({**r, "words": ws, "w_roles": w_roles})
        return out

    def gen_folio_timm(seed):
        """Folio-scoped Timm self-citation: copies/mutates words from a folio-local memory buffer."""
        rng = random.Random(seed)
        out = []
        cur_folio = None
        folio_mem = []
        for r in zl_recs:
            if r["folio"] != cur_folio:
                cur_folio = r["folio"]
                folio_mem = []
            L = r["L"]
            ws, w_roles = [], []
            for _, rl in r["w_roles"]:
                if rl == "Line_Mid" and len(folio_mem) >= 8 and rng.random() < 0.65:
                    base = rng.choice(folio_mem[-60:])
                    if rng.random() < 0.35:
                        w = base
                    else:
                        # Single-char edit inside valid alphabet
                        pos = rng.randrange(len(base))
                        cands = prefix_pool.get((L, base[1]), list("ocsdyq")) if (pos == 0 and len(base) >= 2) else list("oeaiycdlrns")
                        w = base[:pos] + rng.choice(cands) + base[pos + 1 :]
                else:
                    w = sample_mk2(rng, (L, rl))
                ws.append(w)
                w_roles.append((w, rl))
                if rl == "Line_Mid":
                    folio_mem.append(w)
            out.append({**r, "words": ws, "w_roles": w_roles})
        return out

    return {
        "Gen_PosMk2_PrefixDrift": gen_pos_mk2(42, p_prefix_drift=0.025, p_d2_rebound=0.006),
        "Gen_PosMk2_NoDrift": gen_pos_mk2(43, p_prefix_drift=0.0, p_d2_rebound=0.0),
        "Gen_FolioTimm": gen_folio_timm(44),
    }


def eval_local_9_fingerprints(name, records):
    geom = defaultdict(list)
    for r in records:
        geom[r["Q"]].append(r["words"])
    typo = eval_loqo_typology(name, dict(geom))

    # Line boundary JSD, ParaFinal reversal, Interior ED=1 & EX z, Cross-line ED=1 ratio
    para_recs = [r for r in records if r["is_para"]]
    ini_c, mid_c_ini, mid_c_fin, fin_c = Counter(), Counter(), Counter(), Counter()
    mid_lens, fin_lens, pfin_lens = [], [], []
    int_lines = []
    within_pairs, cross_pairs = [], []
    prev_last = None
    prev_folio = None
    prev_ended = True
    for r in para_recs:
        ws = r["words"]
        if len(ws) >= 3:
            ini_c[ws[0][0]] += 1
            for w in ws[1:-1]:
                mid_c_ini[w[0]] += 1
                mid_c_fin[w[-1]] += 1
                mid_lens.append(len(w))
            if r["is_para_end"]:
                pfin_lens.append(len(ws[-1]))
            else:
                fin_c[ws[-1][-1]] += 1
                fin_lens.append(len(ws[-1]))
            if len(ws) >= 4:
                int_lines.append(ws[1:-1])
            for i in range(len(ws) - 1):
                within_pairs.append((ws[i], ws[i + 1]))
            if prev_last is not None and r["folio"] == prev_folio and not prev_ended and not r["is_para_start"]:
                cross_pairs.append((prev_last, ws[0]))
            prev_last = ws[-1]
            prev_folio = r["folio"]
            prev_ended = r["is_para_end"]

    jsd_ini = jsd_counters(ini_c, mid_c_ini)
    jsd_fin = jsd_counters(fin_c, mid_c_fin)
    pfin_rev = float(np.mean(pfin_lens) - np.mean(fin_lens)) if (pfin_lens and fin_lens) else 0.0

    # Interior-only permutation test (80 shuffles) for EX and ED=1
    def pair_stats(lines_l):
        ex = ed = tot = 0
        for l in lines_l:
            for i in range(len(l) - 1):
                tot += 1
                if l[i] == l[i + 1]:
                    ex += 1
                elif ed1_dist(l[i], l[i + 1]) == 1:
                    ed += 1
        return ex / max(1, tot), ed / max(1, tot)

    ex_obs, ed_obs = pair_stats(int_lines)
    rng = random.Random(101)
    n_ex, n_ed = [], []
    for _ in range(80):
        sh = []
        for l in int_lines:
            ll = list(l)
            rng.shuffle(ll)
            sh.append(ll)
        a, b = pair_stats(sh)
        n_ex.append(a)
        n_ed.append(b)
    ex_z = (ex_obs - float(np.mean(n_ex))) / max(float(np.std(n_ex)), 1e-9)
    ed_z = (ed_obs - float(np.mean(n_ed))) / max(float(np.std(n_ed)), 1e-9)

    w_ed1 = sum(ed1_dist(a, b) == 1 for a, b in within_pairs) / max(1, len(within_pairs))
    c_ed1 = sum(ed1_dist(a, b) == 1 for a, b in cross_pairs) / max(1, len(cross_pairs))
    cross_ratio = w_ed1 / max(c_ed1, 1e-9)

    # 9-axis pass criteria
    checks = {
        "c3_lt_pss": typo["wins_c3_lt_pss"] >= 15,
        "c5_lt_c4_fail": typo["wins_c5_lt_c4"] <= 3,
        "small_d34": abs(typo["delta_3_to_4_bpt"]) <= 0.15,
        "low_H2": typo["H2"] <= 2.55,
        "low_dHw": typo["nested_dHw"] <= 0.06,
        "bilateral_jsd": (jsd_ini >= 0.08) and (jsd_fin >= 0.04),
        "pfin_len_rev": pfin_rev > 0.15,
        "ex_neutral": abs(ex_z) <= 4.0,
        "int_ed1_and_cross": (ed_z >= 1.5) and (cross_ratio >= 1.35),
    }
    return {
        "corpus": name,
        **typo,
        "jsd_ini": round(jsd_ini, 4),
        "jsd_fin": round(jsd_fin, 4),
        "pfin_minus_lfin_len": round(pfin_rev, 3),
        "int_ex_pct": round(ex_obs * 100, 3),
        "int_ex_z": round(ex_z, 2),
        "int_ed1_pct": round(ed_obs * 100, 3),
        "int_ed1_z": round(ed_z, 2),
        "cross_line_ed1_ratio": round(cross_ratio, 3),
        "local_score": int(sum(checks.values())),
        "checks": checks,
    }


def eval_macro_folio_specificity(name, folio_word_lists, n_shuf=30):
    items = [(fid, ws) for fid, ws in sorted(folio_word_lists.items()) if len(ws) >= 40]
    fls = [ws for _, ws in items]

    def calc_mi_kw(f_lists):
        tot = 0
        w_cnt, wf_cnt = Counter(), Counter()
        f_cnt = []
        for fi, ws in enumerate(f_lists):
            f_cnt.append(len(ws))
            tot += len(ws)
            for w in ws:
                w_cnt[w] += 1
                wf_cnt[(w, fi)] += 1
        mi = sum((c / tot) * math.log2((c * tot) / (w_cnt[w] * f_cnt[fi])) for (w, fi), c in wf_cnt.items())
        elig = [w for w, c in w_cnt.items() if c >= 3]
        max_f = Counter()
        for (w, fi), c in wf_cnt.items():
            if c > max_f[w]:
                max_f[w] = c
        kw = sum(1 for w in elig if max_f[w] / w_cnt[w] >= 0.50) / max(1, len(elig)) * 100.0
        return mi, kw, w_cnt, tot

    mi_obs, kw_obs, w_cnt, tot = calc_mi_kw(fls)
    rng = np.random.default_rng(12345)
    all_toks = [w for ws in fls for w in ws]
    lens = [len(ws) for ws in fls]
    n_mis, n_kws = [], []
    for _ in range(n_shuf):
        perm = list(all_toks)
        rng.shuffle(perm)
        sfl, pos = [], 0
        for L in lens:
            sfl.append(perm[pos : pos + L])
            pos += L
        m_n, k_n, _, _ = calc_mi_kw(sfl)
        n_mis.append(m_n)
        n_kws.append(k_n)

    p_rand = sum((c / tot) ** 2 for c in w_cnt.values())
    lags = [2, 5, 10, 20, 50, 100]
    lag_ratios = {}
    for d in lags:
        hits = pairs = 0
        for ws in fls:
            for i in range(len(ws) - d):
                pairs += 1
                if ws[i] == ws[i + d]:
                    hits += 1
        lag_ratios[str(d)] = round((hits / max(1, pairs)) / max(p_rand, 1e-12), 3)

    mi_ex = mi_obs - float(np.mean(n_mis))
    mi_z = mi_ex / max(float(np.std(n_mis)), 1e-9)
    kw_z = (kw_obs - float(np.mean(n_kws))) / max(float(np.std(n_kws)), 1e-9)
    return {
        "block": name,
        "n_folios": len(items),
        "n_tokens": tot,
        "I_obs": round(float(mi_obs), 4),
        "I_null": round(float(np.mean(n_mis)), 4),
        "I_excess_bits": round(float(mi_ex), 4),
        "I_excess_z": round(float(mi_z), 2),
        "kw50_obs_pct": round(float(kw_obs), 2),
        "kw50_null_pct": round(float(np.mean(n_kws)), 2),
        "kw50_z": round(float(kw_z), 2),
        "recurr_lags": lag_ratios,
    }


def run_exp4_all(data_dir, zl_recs, it2a_recs):
    gens = build_minimal_generators(zl_recs)
    # 4A: Local 9-fingerprint arena
    arena = [
        eval_local_9_fingerprints("Voynich_ZL3b", zl_recs),
        eval_local_9_fingerprints("Voynich_IT2a", it2a_recs),
        eval_local_9_fingerprints("Gen_PosMk2_PrefixDrift", gens["Gen_PosMk2_PrefixDrift"]),
        eval_local_9_fingerprints("Gen_PosMk2_NoDrift", gens["Gen_PosMk2_NoDrift"]),
        eval_local_9_fingerprints("Gen_FolioTimm", gens["Gen_FolioTimm"]),
    ]

    # 4B: Macro-level single-section/single-quire folio lexical specificity
    def extract_block(recs, L_req=None, I_req=None):
        fl = defaultdict(list)
        for r in recs:
            if (L_req is None or r["L"] == L_req) and (I_req is None or r["I"] == I_req):
                fl[r["folio"]].extend(r["words"])
        return fl

    # Contiguous natural language controls packed into exact ZL3b Herbal_A and Stars_B folio-size profiles
    vi_paths = [os.path.join(data_dir, x) for x in ["vi_vtb_train.conllu", "vi_vtb_dev.conllu", "vi_vtb_test.conllu"]]
    nl_toks = {
        "Latin": load_gutenberg_tokens([os.path.join(data_dir, "latin_caesar_pg218.txt"), os.path.join(data_dir, "latin_apicius_pg16439.txt")]),
        "Italian_Dante": load_gutenberg_tokens([os.path.join(data_dir, "italian_dante_pg1012.txt")]),
        "Hebrew_WLC": load_hebrew_wlc(data_dir),
        "Vietnamese_Syl": load_conllu_tokens(vi_paths, split_spaces=True, ascii_only=False),
        "Arabic_PADT": load_conllu_tokens([os.path.join(data_dir, "ar_padt_dev.conllu"), os.path.join(data_dir, "ar_padt_test.conllu")], arabic_only=True),
        "Turkish_BOUN": load_conllu_tokens([os.path.join(data_dir, "tr_boun_train.conllu")]),
    }

    macro = [
        eval_macro_folio_specificity("ZL3b_Herbal_A (95f, Hand1)", extract_block(zl_recs, "A", "H")),
        eval_macro_folio_specificity("ZL3b_Herbal_B (32f)", extract_block(zl_recs, "B", "H")),
        eval_macro_folio_specificity("ZL3b_Balneo_B (19f, Q=M, Hand2)", extract_block(zl_recs, "B", "B")),
        eval_macro_folio_specificity("ZL3b_Stars_B (23f, Q=T, Hand3)", extract_block(zl_recs, "B", "S")),
        eval_macro_folio_specificity("IT2a_Herbal_A (95f)", extract_block(it2a_recs, "A", "H")),
        eval_macro_folio_specificity("IT2a_Stars_B (23f, Q=T)", extract_block(it2a_recs, "B", "S")),
        eval_macro_folio_specificity("Gen_PosMk2_Drift [Herbal_A]", extract_block(gens["Gen_PosMk2_PrefixDrift"], "A", "H")),
        eval_macro_folio_specificity("Gen_PosMk2_Drift [Balneo_B]", extract_block(gens["Gen_PosMk2_PrefixDrift"], "B", "B")),
        eval_macro_folio_specificity("Gen_PosMk2_Drift [Stars_B]", extract_block(gens["Gen_PosMk2_PrefixDrift"], "B", "S")),
        eval_macro_folio_specificity("Gen_FolioTimm [Herbal_A]", extract_block(gens["Gen_FolioTimm"], "A", "H")),
        eval_macro_folio_specificity("Gen_FolioTimm [Stars_B]", extract_block(gens["Gen_FolioTimm"], "B", "S")),
    ]
    for nl_name, toks in nl_toks.items():
        packed = pack_records_from_tokens(toks, zl_recs)
        macro.append(eval_macro_folio_specificity(f"{nl_name} [Herbal_A slots]", extract_block(packed, "A", "H")))
        macro.append(eval_macro_folio_specificity(f"{nl_name} [Stars_B slots]", extract_block(packed, "B", "S")))

    csv_rows = []
    for m in macro:
        row = {k: v for k, v in m.items() if k != "recurr_lags"}
        for d, val in m["recurr_lags"].items():
            row[f"lag_{d}_ratio"] = val
        csv_rows.append(row)
    return {"local_arena": arena, "macro_residual": macro}, csv_rows


# ---------------------------------------------------------------------------
# Plotting (4 compact publication-grade figures, total < 0.7 MB)
# ---------------------------------------------------------------------------
def generate_figures(summary, out_dir):
    plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.alpha": 0.28})

    # FIG 1: Exp 1A (<->) Triple Dissociation & Calligraphic Gallows Buffering
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.3), dpi=135)
    zl_r = summary["exp1a_obstacles"]["ZL3b"]["roles"]
    it_r = summary["exp1a_obstacles"]["IT2a"]["roles"]

    ax = axes[0]
    cats = ["SameLine_Ini", "SameLine_Mid", "Pre_Obs", "Post_Obs", "SameLine_Fin", "AllPara_ParaFinal"]
    lbls = ["Line\nInit", "SameLine\nMid", "Pre-<->\n(Obstacle)", "Post-<->\n(Resume)", "Line\nFinal", "Para\nFinal"]
    x = np.arange(len(cats))
    lens = [zl_r[c]["mean_len"] for c in cats]
    mgs = [zl_r[c]["pct_fin_mg"] for c in cats]
    ax2 = ax.twinx()
    b1 = ax.bar(x - 0.18, lens, width=0.35, color="#2b6cb0", label="Mean Word Length (ZL3b)")
    b2 = ax2.bar(x + 0.18, mgs, width=0.35, color="#c53030", alpha=0.85, label="-m / -g Final Rate (%)")
    ax.set_xticks(x)
    ax.set_xticklabels(lbls, fontsize=8)
    ax.set_ylabel("Mean Word Length (chars)", color="#2b6cb0")
    ax2.set_ylabel("-m / -g Word-Final Rate (%)", color="#c53030")
    ax.set_ylim(3.5, 5.8)
    ax2.set_ylim(0, 26)
    ax.set_title("A. Double Dissociation at Intra-Line Obstacles (<->)\nShortening = Physical Squeeze; -m/-g = Logical Line-End")
    ax.legend(loc="upper left", fontsize=7.5)
    ax2.legend(loc="upper right", fontsize=7.5)
    ax2.grid(False)
    for i, (lv, mv) in enumerate(zip(lens, mgs)):
        ax.text(i - 0.18, lv + 0.04, f"{lv:.2f}", ha="center", va="bottom", fontsize=7, color="#1a365d")
        ax2.text(i + 0.18, mv + 0.4, f"{mv:.1f}%", ha="center", va="bottom", fontsize=7, color="#742a2a")

    ax = axes[1]
    groups = ["ZL3b\nLine_Ini", "ZL3b\nMid", "ZL3b\nPost-<->", "IT2a\nLine_Ini", "IT2a\nMid", "IT2a\nPost-<->"]
    srcs = [zl_r["SameLine_Ini"], zl_r["SameLine_Mid"], zl_r["Post_Obs"], it_r["SameLine_Ini"], it_r["SameLine_Mid"], it_r["Post_Obs"]]
    g0 = np.array([s["pct_ini_pftk"] for s in srcs])
    yg = np.array([s["pct_ini_yg"] for s in srcs])
    og = np.array([s["pct_ini_og"] for s in srcs])
    other_g1 = np.array([max(0.0, s["pct_g_at_1"] - s["pct_ini_yg"] - s["pct_ini_og"]) for s in srcs])
    xg = np.arange(len(groups))
    ax.bar(xg, g0, color="#e53e3e", label="Bare Initial Gallows g@0 (p/f/t/k)")
    ax.bar(xg, yg, bottom=g0, color="#3182ce", label="y-Buffered Gallows g@1 (yk/yt/yp/yf)")
    ax.bar(xg, og, bottom=g0 + yg, color="#38a169", label="o-Buffered Gallows g@1 (ok/ot/op/of)")
    ax.bar(xg, other_g1, bottom=g0 + yg + og, color="#a0aec0", label="Other g@1 (cth/ckh/etc.)")
    ax.set_xticks(xg)
    ax.set_xticklabels(groups, fontsize=8)
    ax.set_ylabel("Words with Early Gallows g@0 + g@1 (%)")
    ax.set_ylim(0, 47)
    ax.set_title("B. Calligraphic Gallows-Buffering Conservation Law\ng@0 Drops 29x (8.99%->0.31%), Conserved via y/o+g@1")
    ax.legend(loc="upper right", fontsize=7.2)
    for i, tot in enumerate(g0 + yg + og + other_g1):
        ax.text(i, tot + 0.7, f"{tot:.1f}%", ha="center", va="bottom", fontsize=7.5, fontweight="bold")
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig1_obstacle_dissociation_and_gallows.png"), dpi=135)
    plt.close(fig)

    # FIG 2: Exp 1B Yale IIIF 177-Folio Visual Paleography LOQO & Cross-Modal Verdicts
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.1), dpi=135)
    vis = summary["exp1b_iiif_visual"]

    ax = axes[0]
    modes = ["V_text", "V_stroke_ink", "V_illus"]
    mlbls = ["Text-Ink\n(Masked)", "Stroke+Ink\n(Rot-Inv)", "Illus-Only\n(Control)"]
    x = np.arange(len(modes))
    all_aucs = [vis["loqo"]["All_Labeled"][m]["auc"] for m in modes]
    her_aucs = [vis["loqo"]["Herbal_Only"][m]["auc"] for m in modes]
    ax.bar(x - 0.17, all_aucs, width=0.33, color="#2c5282", label="All Labeled (169f, 14Q)")
    ax.bar(x + 0.17, her_aucs, width=0.33, color="#2f855a", label="Herbal Only (118f, 10Q)")
    ax.axhline(0.50, color="gray", linestyle="--", linewidth=1, label="30x Perm Null (~0.50)")
    ax.set_xticks(x)
    ax.set_xticklabels(mlbls, fontsize=8)
    ax.set_ylim(0.35, 1.08)
    ax.set_ylabel("Strict Cross-Quire LOQO ROC-AUC")
    ax.set_title("A. Visual Paleography LOQO (Currier A/B)")
    ax.legend(loc="lower left", fontsize=7.2)
    for i, (a1, a2) in enumerate(zip(all_aucs, her_aucs)):
        ax.text(i - 0.17, a1 + 0.015, f"{a1:.3f}", ha="center", fontsize=7.5)
        ax.text(i + 0.17, a2 + 0.015, f"{a2:.3f}", ha="center", fontsize=7.5)

    ax = axes[1]
    topf = vis["herbal_top_features"][:8]
    fnames = [f["feature"] for f in topf][::-1]
    fvals = [f["cohen_d"] for f in topf][::-1]
    cols = ["#c53030" if v > 0 else "#2b6cb0" for v in fvals]
    ax.barh(range(len(fnames)), fvals, color=cols, alpha=0.88)
    ax.axvline(0, color="black", linewidth=0.8)
    ax.set_yticks(range(len(fnames)))
    ax.set_yticklabels(fnames, fontsize=8)
    ax.set_xlabel("Cohen's d (Currier B minus Currier A)")
    ax.set_title("B. Top Herbal Physical Discriminators\n(A n=91 vs B n=27, Illustration-Masked)")

    ax = axes[2]
    special_f = ["f58r", "f58v", "f69r", "f71r", "f73r", "f73v"]
    slbls = ["f58r\n(H3,L=A)", "f58v\n(H3,L=A)", "f69r\n(H4,Q=J)", "f71r\n(H4,Q=K)", "f73r\n(H4,Q=L)", "f73v\n(H4,Q=L)"]
    p_vt = [vis["loqo"]["All_Labeled"]["V_text"]["f58r_pB"], vis["loqo"]["All_Labeled"]["V_text"]["f58v_pB"]] + [
        vis["unassigned_visual"][f]["V_text_pB"] for f in special_f[2:]
    ]
    p_si = [vis["loqo"]["All_Labeled"]["V_stroke_ink"]["f58r_pB"], vis["loqo"]["All_Labeled"]["V_stroke_ink"]["f58v_pB"]] + [
        vis["unassigned_visual"][f]["V_stroke_ink_pB"] for f in special_f[2:]
    ]
    xs = np.arange(len(special_f))
    ax.bar(xs - 0.17, p_vt, width=0.33, color="#805ad5", label="Full V_text (Pitch+Slant+Ink)")
    ax.bar(xs + 0.17, p_si, width=0.33, color="#dd6b20", label="Stroke+Ink Only (Batch)")
    ax.axhline(0.50, color="gray", linestyle="--", linewidth=0.9)
    ax.set_xticks(xs)
    ax.set_xticklabels(slbls, fontsize=7.5)
    ax.set_ylim(0, 1.08)
    ax.set_ylabel("Visual P(Currier B)")
    ax.set_title("C. Cross-Modal Verdict: f58r/v & Scribe 4")
    ax.legend(loc="upper right", fontsize=7.2)
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig2_iiif_visual_paleography.png"), dpi=135)
    plt.close(fig)

    # FIG 3: Exp 2 Typology Phase Space + Exp 3 Position-Conditioned LOQO BPT Gain
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.5), dpi=135)
    ax = axes[0]
    trows = summary["exp2_typology"]
    xs_t = [-r["delta_3_to_4_bpt"] for r in trows]  # positive = 4-gram improves over 3-gram
    ys_t = [r["nested_dHw"] for r in trows]
    h2s = [r["H2"] for r in trows]
    sc = ax.scatter(xs_t, ys_t, c=h2s, cmap="viridis", s=95, edgecolors="black", linewidths=0.8, zorder=4)
    cbar = fig.colorbar(sc, ax=ax, shrink=0.85)
    cbar.set_label("Word-Internal H2 (bits)", fontsize=8)
    offsets = {
        "Voynich_ZL3b_EVA": (0.14, 0.03),
        "Voynich_EVA_Merged": (-0.15, 0.14),
        "Vietnamese_Unicode_Syl": (-0.75, -0.09),
        "Vietnamese_ASCII_Syl": (0.08, 0.02),
        "Hebrew_WLC_Abjad": (0.08, -0.04),
        "Arabic_PADT_Abjad": (0.08, 0.03),
        "Turkish_BOUN_Agglut": (-0.95, 0.06),
        "Latin_CaesarApicius": (-1.05, 0.04),
        "Italian_Dante14c": (0.08, -0.05),
    }
    for r, xv, yv in zip(trows, xs_t, ys_t):
        dx, dy = offsets.get(r["corpus"], (0.05, 0.02))
        short = r["corpus"].replace("_", " ")
        ap = dict(arrowstyle="-", color="gray", lw=0.6) if r["corpus"].startswith("Voynich") else None
        ax.annotate(f"{short}\n(c5<c4:{r['wins_c5_lt_c4']}/18)", (xv, yv), xytext=(xv + dx, yv + dy), fontsize=6.8, arrowprops=ap)
    ax.set_ylim(-0.04, 1.25)
    ax.set_xlim(-0.28, 3.35)
    ax.axvline(0.25, color="#c53030", linestyle="--", linewidth=0.9, alpha=0.7)
    ax.axhline(0.10, color="#c53030", linestyle="--", linewidth=0.9, alpha=0.7)
    ax.set_xlabel("3->4 Order Compression Gain: BPT(c3) - BPT(c4) [bits/token]")
    ax.set_ylabel("Zero-Leak Nested LOQO Word-Bigram Gain dHw* [bits/token]")
    ax.set_title("A. Cross-Typological Phase Space (4 Language Families)\nHebrew/Vietnamese Break c5<c4; Joint Boundary Unbroken")

    ax = axes[1]
    e3 = summary["exp3_position_mdl"]
    roles_plot = ["ParaFirst_Init", "Line_Init", "Line_Final", "Pre_Obs", "Post_Obs", "ParaFinal_Final", "Line_Mid"]
    rlbls = ["ParaFirst\nInit", "Line\nInit", "Line\nFinal", "Pre-<->\nObs", "Post-<->\nObs", "ParaFinal\nFinal", "Line\nMid"]
    xr = np.arange(len(roles_plot))
    w_bar = 0.21
    colors3 = ["#2b6cb0", "#4299e1", "#ed8936", "#a0aec0"]
    for idx_c, res in enumerate(e3):
        vals = [res["by_role"][rl]["gain_bpt"] for rl in roles_plot]
        ax.bar(xr + (idx_c - 1.5) * w_bar, vals, width=w_bar, color=colors3[idx_c], label=f"{res['corpus']} ({res['gain_bpt']:+.3f})")
    ax.axhline(0, color="black", linewidth=0.8)
    ax.set_xticks(xr)
    ax.set_xticklabels(rlbls, fontsize=7.8)
    ax.set_ylabel("Cross-Quire LOQO BPT Gain (bits/token)")
    ax.set_title("B. Position-Conditioned LOQO Gain (Kraft=1)\nVoynich Saves +8,500+ Lossless Bits vs Null <= 0")
    ax.legend(loc="upper right", fontsize=7.2)
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig3_typology_phase_space_and_pos_mdl.png"), dpi=135)
    plt.close(fig)

    # FIG 4: Exp 4 Minimal Generator Pareto Trade-Off & Irreducible Macro Residual
    fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.4), dpi=135)
    e4 = summary["exp4_generator_and_macro"]

    ax = axes[0]
    arena = e4["local_arena"]
    ck_keys = ["c3_lt_pss", "c5_lt_c4_fail", "small_d34", "low_H2", "low_dHw", "bilateral_jsd", "pfin_len_rev", "ex_neutral", "int_ed1_and_cross"]
    ck_lbls = ["c3<PSS", "c5!<c4", "|d34|<.15", "Low H2", "Low dHw*", "Line JSD", "PFin Rev", "EX~0", "IntED1+XL"]
    mat = np.array([[1 if r["checks"][k] else 0 for k in ck_keys] for r in arena])
    ax.imshow(mat, cmap="RdYlGn", aspect="auto", vmin=-0.2, vmax=1.2)
    ax.set_xticks(range(len(ck_lbls)))
    ax.set_xticklabels(ck_lbls, rotation=32, ha="right", fontsize=7.8)
    ax.set_yticks(range(len(arena)))
    ax.set_yticklabels([f"{r['corpus']} ({r['local_score']}/9)" for r in arena], fontsize=8)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            ax.text(j, i, "PASS" if mat[i, j] else "FAIL", ha="center", va="center", fontsize=6.8, fontweight="bold")
    ax.set_title("A. 9-Axis Local Fingerprint Arena\nPosition-Markov Generator Reaches 8/9 Locally")
    ax.grid(False)

    ax = axes[1]
    macro = e4["macro_residual"]
    sel_order = [
        "ZL3b_Herbal_A (95f, Hand1)",
        "ZL3b_Balneo_B (19f, Q=M, Hand2)",
        "ZL3b_Stars_B (23f, Q=T, Hand3)",
        "IT2a_Herbal_A (95f)",
        "Gen_PosMk2_Drift [Herbal_A]",
        "Gen_PosMk2_Drift [Stars_B]",
        "Gen_FolioTimm [Herbal_A]",
        "Latin [Herbal_A slots]",
        "Hebrew_WLC [Herbal_A slots]",
        "Vietnamese_Syl [Herbal_A slots]",
        "Italian_Dante [Herbal_A slots]",
    ]
    m_map = {m["block"]: m for m in macro}
    chosen = [m_map[k] for k in sel_order if k in m_map]
    y_pos = np.arange(len(chosen))
    vals_m = [m["I_excess_bits"] for m in chosen]
    cols_m = []
    for m in chosen:
        if m["block"].startswith(("ZL3b", "IT2a")):
            cols_m.append("#c53030")
        elif m["block"].startswith("Gen_PosMk2"):
            cols_m.append("#718096")
        elif m["block"].startswith("Gen_FolioTimm"):
            cols_m.append("#805ad5")
        else:
            cols_m.append("#2b6cb0")
    ax.barh(y_pos, vals_m, color=cols_m, alpha=0.88)
    ax.set_yticks(y_pos)
    ax.set_yticklabels([m["block"].replace(" slots", "") for m in chosen], fontsize=7.5)
    ax.invert_yaxis()
    ax.set_xlabel("Within-Section Folio Excess MI: I_excess(Word; Folio) [bits]")
    ax.set_title("B. Irreducible Macro-Level Residual (Single-Quire/Section)\nLocal 8/9 Generator Collapses to ~0; Real Voynich +21 to +32 sigma")
    for i, m in enumerate(chosen):
        ax.text(m["I_excess_bits"] + 0.004, i, f"{m['I_excess_bits']:.3f} ({m['I_excess_z']:+.1f}s)", va="center", fontsize=6.8)
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig4_generator_pareto_and_macro_residual.png"), dpi=135)
    plt.close(fig)


def write_csv(path, rows):
    if not rows:
        return
    keys = list(rows[0].keys())
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


def verify_fast(data_dir):
    print("Running --verify-fast deterministic self-checks...")
    zl_recs, _ = parse_ivtff(os.path.join(data_dir, "ZL3b-n.txt"))
    all_w = [w for r in zl_recs for w in r["words"]]
    # 1. Bijective MorphAtom check
    for w in set(all_w):
        assert decode_morph_atom(encode_morph_atom(w)) == w
    print("  [PASS] EVA -> MorphAtom bijection 100.00% exact across all", len(set(all_w)), "word types.")
    # 2. Kraft=1 verification for WBCharNgram & convex mixture
    vocab = sorted(set(ch for w in all_w for ch in w))
    m1 = WBCharNgram(3, vocab)
    m1.fit(all_w[:15000])
    m2 = WBCharNgram(3, vocab)
    m2.fit(all_w[15000:25000])
    for ctx in [("\x02", "\x02"), ("\x02", "q"), ("c", "h"), ("i", "i")]:
        s1 = m1.verify_kraft_step(ctx)
        s2 = m2.verify_kraft_step(ctx)
        smix = 0.7 * s1 + 0.3 * s2
        assert abs(s1 - 1.0) < 1e-12 and abs(smix - 1.0) < 1e-12
    print("  [PASS] WBCharNgram & convex Pos-Mixture Kraft sum = 1.000000000000.")
    # 3. Exp 1A (<->) double dissociation & gallows-buffering quick assertion
    e1a, _ = run_exp1a_obstacles(data_dir)
    t = e1a["ZL3b"]["tests"]
    assert t["pre_vs_fin_mg_p"] < 1e-20, f"Unexpected mg p: {t['pre_vs_fin_mg_p']}"
    assert t["post_vs_mid_g0_p"] < 1e-18, f"Unexpected g0 p: {t['post_vs_mid_g0_p']}"
    print(f"  [PASS] Exp 1A (<->): Pre-Obs -m/-g vs Fin p={t['pre_vs_fin_mg_p']:.2e}; Post-Obs g@0 p={t['post_vs_mid_g0_p']:.2e}.")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default=".local-data")
    ap.add_argument("--out-dir", default=".")
    ap.add_argument("--fetch", action="store_true")
    ap.add_argument("--verify-fast", action="store_true")
    ap.add_argument("--replot-from-json", action="store_true")
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    json_path = os.path.join(args.out_dir, "results_r4_summary.json")

    if args.replot_from_json:
        summary = json.load(open(json_path, encoding="utf-8"))
        generate_figures(summary, args.out_dir)
        print("Replotted all 4 figures from", json_path)
        return

    manifest = fetch_all_sources(args.data_dir)
    if args.fetch:
        print(json.dumps(manifest, indent=2))
        return
    if args.verify_fast:
        verify_fast(args.data_dir)
        return

    t0 = time.time()
    verify_fast(args.data_dir)
    zl_recs, meta = parse_ivtff(os.path.join(args.data_dir, "ZL3b-n.txt"))
    it2a_recs, _ = parse_ivtff(os.path.join(args.data_dir, "IT2a-n.txt"))

    print("\n[1/4] Running Exp 1A (<-> obstacles) & Exp 1B (177 Yale IIIF folios)...")
    exp1a, csv1a = run_exp1a_obstacles(args.data_dir)
    exp1b, csv1b = run_exp1b_iiif_visual(args.data_dir, zl_recs, meta)
    print(f"      Done in {time.time()-t0:.1f}s.")

    t1 = time.time()
    print("[2/4] Running Exp 2 (Cross-typological 18-quire LOQO stress-test)...")
    exp2 = run_exp2_typology(args.data_dir, zl_recs)
    print(f"      Done in {time.time()-t1:.1f}s.")

    t2 = time.time()
    print("[3/4] Running Exp 3 (Position-conditioned cross-quire LOQO MDL)...")
    exp3, csv3 = run_exp3_all(args.data_dir, zl_recs, it2a_recs)
    print(f"      Done in {time.time()-t2:.1f}s.")

    t3 = time.time()
    print("[4/4] Running Exp 4 (Minimal zero-semantic generator vs Macro residual)...")
    exp4, csv4 = run_exp4_all(args.data_dir, zl_recs, it2a_recs)
    print(f"      Done in {time.time()-t3:.1f}s.")

    summary = {
        "sources_sha256": manifest,
        "exp1a_obstacles": exp1a,
        "exp1b_iiif_visual": exp1b,
        "exp2_typology": exp2,
        "exp3_position_mdl": exp3,
        "exp4_generator_and_macro": exp4,
        "runtime_sec": round(time.time() - t0, 2),
    }
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)

    write_csv(os.path.join(args.out_dir, "exp1a_obstacle_dissociation.csv"), csv1a)
    write_csv(os.path.join(args.out_dir, "exp1b_iiif_visual_loqo.csv"), csv1b)
    write_csv(os.path.join(args.out_dir, "exp2_typology_loqo.csv"), exp2)
    write_csv(os.path.join(args.out_dir, "exp3_position_loqo_mdl.csv"), csv3)
    write_csv(os.path.join(args.out_dir, "exp4_macro_residual.csv"), csv4)

    generate_figures(summary, args.out_dir)
    print(f"\nALL DONE in {time.time()-t0:.1f}s! Summary written to {json_path}")


if __name__ == "__main__":
    main()
