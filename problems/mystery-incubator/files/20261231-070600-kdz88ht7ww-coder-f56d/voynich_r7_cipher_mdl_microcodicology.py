#!/usr/bin/env python3
"""
Voynich Manuscript Round 7: Full-Manuscript Hierarchical Bifolio-Position MDL,
Bifolio-Keyed Cipher vs Subword-Drift Showdown, Single-Bifolio Physical-Textual
Co-Variation, and High-Res (1200 px) Direct Pixel Obstacle Mechanics
===============================================================================
Directly resolves the open problems and uncertainties anchored in Round 5/6
(20261231-055215-kdz88ht7ww-coder-f18d) and Round 4 (20261231-050944-kdz88ht7ww-coder-8841):

  Exp 1 : Full-Manuscript Unified Hierarchical Lossless MDL (Kraft=1.000000000000)
          & 4-Scale Subword-vs-Word Adaptation Inversion Profile
          - 1A: 5-Level nested lossless BPT & exact bits saved across all 18 quires:
                L0 (Quire-LOQO char_3) -> L1 (+7-Position) -> L2 (+Conjugate Bifolio $B,
                vs L2_ctrl Equal-Length Same-Quire Non-Conjugate Leaf) -> L3 (+Same-Leaf r/v)
                -> L4 (+Within-Folio Causal Prefix), across ZL3b, IT2a, GC2a v101 & 4 Natural Languages.
          - 1B: 4-Scale Subword vs Whole-Word Adaptation Ratio Profile
                (Within-Paragraph -> Same-Folio Para<->Para -> Same-Leaf r<->v -> Conjugate $B).

  Exp 2 : The Decisive Cryptographic Showdown (18-Metric Unified Referee Board)
          - Pits 4 realistic Bifolio-Keyed Cipher & Orthographic-Drift Steelmen encrypting
            15th-century Medieval Latin (Kempis + Apicius) & English Herbal (Culpeper):
            (1) Cipher_Bif_PolySub (polyalphabetic substitution keyed per bifolio $B),
            (2) Cipher_Bif_DetVerbose (deterministic verbose slot cipher keyed per $B + 7-role),
            (3) Cipher_Bif_RandVerbose_Inv (invertible homophonic/Naibbe-style verbose cipher
                with bifolio $B table drift + 7-role framing),
            (4) Cipher_Bif_WordMorph (real Latin stems + bifolio-drifting Voynich affixes),
            against zero-semantic Gen_BifDir_PosMk3 (2nd-order char trigram + 2-param bifolio/folio
            subword drift), Gen_BifDir_PosMk2, and Gen_HierCache_PosMk2 on 18 metrics
            (9 Local + 5 Macro/Codicological + 4 NEW Plaintext-Leakage Cryptographic Discriminators).

  Exp 3 : Single-Bifolio Physical-Textual Co-Variation (173 Yale IIIF 400px Folios)
          & Quire H (f58 <-> f65) / Mixed-Quire Codicological Forensics
          - 3A: Within-quire leaf-level permutation test of physical V_ctrl (parchment/ink)
                and paleographic V_text (line pitch, ink darkness, stroke, HOG) conjugate $B coupling.
          - 3B: Pair-by-pair physical vs textual subword similarity correlation across pure-scribe
                conjugate bifolio pairs in Herbal_A, Balneo_B, and Stars_B.
          - 3C: Mixed-Quire (D,E,F,G,Q) 52/52 bifolio purity verification + Quire H (Q=H B=2:
                f58r/v <-> f65r/v vs Q=H B=1) cross-modal textual & visual forensics.

  Exp 4 : High-Resolution (1200 px) Direct Pixel-Level Mechanics of Inline Obstacles (<->)
          - 24 Yale Beinecke MS 408 1200px scans (380+ IVTFF <-> obstacles).
          - Direct computer-vision line & botanical stem segmentation (zero EVA reading!):
            (A) Positive control: visual obstacle count vs IVTFF <-> count across 24 folios;
            (B) Paired Left (Pre_Obs) vs Right (Post_Obs) ink-to-paint pixel clearance;
            (C) Raw-pixel Post_Obs ascender-height profile across Slot 0 vs Slot 1 vs normal
                interior word starts + shifted-column negative control (direct photographic test
                of Round 4's g@0 -> g@1 Gallows Buffering Conservation Law!).

Usage:
  python voynich_r7_cipher_mdl_microcodicology.py --fetch
  python voynich_r7_cipher_mdl_microcodicology.py --verify-fast
  python voynich_r7_cipher_mdl_microcodicology.py --exp 1
  python voynich_r7_cipher_mdl_microcodicology.py
  python voynich_r7_cipher_mdl_microcodicology.py --replot-from-json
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
from sklearn.metrics import roc_auc_score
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
    "GC2a-n.txt": {
        "url": "https://www.voynich.nu/data/GC2a-n.txt",
        "license": "Glen Claston v101 IVTFF 2a (2025), open scholarly single-glyph transcription",
    },
    "yale_ms408_manifest.json": {
        "url": "https://collections.library.yale.edu/manifests/2002046",
        "license": "Yale University Beinecke Library MS 408 Public Domain IIIF v3",
    },
    "kempis_book1.shtml": {
        "url": "https://www.thelatinlibrary.com/kempis/kempis1.shtml",
        "license": "The Latin Library Public Domain (Thomas a Kempis, De Imitatione Christi, c.1418-1427)",
    },
    "kempis_book2.shtml": {
        "url": "https://www.thelatinlibrary.com/kempis/kempis2.shtml",
        "license": "The Latin Library Public Domain (Thomas a Kempis, Book 2)",
    },
    "kempis_book3.shtml": {
        "url": "https://www.thelatinlibrary.com/kempis/kempis3.shtml",
        "license": "The Latin Library Public Domain (Thomas a Kempis, Book 3)",
    },
    "kempis_book4.shtml": {
        "url": "https://www.thelatinlibrary.com/kempis/kempis4.shtml",
        "license": "The Latin Library Public Domain (Thomas a Kempis, Book 4)",
    },
    "latin_apicius_pg16439.txt": {
        "url": "https://www.gutenberg.org/cache/epub/16439/pg16439.txt",
        "license": "Project Gutenberg Public Domain (Apicius, De Re Coquinaria)",
    },
    "english_culpeper_herbal_pg49513.txt": {
        "url": "https://www.gutenberg.org/cache/epub/49513/pg49513.txt",
        "license": "Project Gutenberg Public Domain (Culpeper, Complete Herbal)",
    },
    "italian_dante_pg1012.txt": {
        "url": "https://www.gutenberg.org/cache/epub/1012/pg1012.txt",
        "license": "Project Gutenberg Public Domain (Dante, Divina Commedia)",
    },
    "wlc_Gen.xml": {
        "url": "https://raw.githubusercontent.com/openscriptures/morphhb/master/wlc/Gen.xml",
        "license": "OpenScriptures Westminster Leningrad Codex (Public Domain / CC BY 4.0)",
    },
    "wlc_Exod.xml": {
        "url": "https://raw.githubusercontent.com/openscriptures/morphhb/master/wlc/Exod.xml",
        "license": "OpenScriptures Westminster Leningrad Codex (Public Domain / CC BY 4.0)",
    },
}

TOP24_OBS_FOLIOS = [
    "f75r", "f2r", "f29v", "f33v", "f34r", "f26r", "f93v", "f8r",
    "f8v", "f15r", "f42v", "f87v", "f48v", "f9v", "f9r", "f41r",
    "f49v", "f54r", "f55v", "f75v", "f99v", "f1v", "f32v", "f36r",
]
CTRL8_ZERO_OBS_FOLIOS = ["f10v", "f11r", "f15v", "f16v", "f103r", "f103v", "f104r", "f104v"]
ALL32_1200PX_FOLIOS = TOP24_OBS_FOLIOS + CTRL8_ZERO_OBS_FOLIOS

EVA_PREFS = ["qo", "ch", "sh", "ok", "ot", "ol", "or", "da", "so", "sa", "y", "o", "d", "s", "q", "l", "r", "k", "t", "p", "f"]
EVA_SUFS = ["aiin", "ain", "eedy", "edy", "eey", "ody", "dy", "ey", "hy", "ky", "ty", "ol", "or", "al", "ar", "am", "an", "in", "y", "n", "m", "l", "r", "s", "g"]


def seg_eva(w):
    pr = ""
    for p in EVA_PREFS:
        if w.startswith(p) and len(w) > len(p):
            pr = p
            break
    rem = w[len(pr):]
    sf = ""
    for s in EVA_SUFS:
        if rem.endswith(s) and len(rem) > len(s):
            sf = s
            break
    cr = rem[:len(rem) - len(sf)] if sf else rem
    return pr or "_", cr or "_", sf or "_"


def fetch_file(url, out_path):
    if os.path.exists(out_path) and os.path.getsize(out_path) > 0:
        b = open(out_path, "rb").read()
        return len(b), hashlib.sha256(b).hexdigest(), False
    last_err = None
    for attempt in range(4):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "OpenSciLang-Research/1.0"})
            with urllib.request.urlopen(req, timeout=30) as r:
                b = r.read()
            with open(out_path, "wb") as f:
                f.write(b)
            return len(b), hashlib.sha256(b).hexdigest(), True
        except Exception as e:
            last_err = e
            time.sleep(1.5 * (attempt + 1))
    raise last_err


def fetch_all_sources(data_dir):
    os.makedirs(data_dir, exist_ok=True)
    d400 = os.path.join(data_dir, "iiif_400")
    d1200 = os.path.join(data_dir, "iiif_1200")
    os.makedirs(d400, exist_ok=True)
    os.makedirs(d1200, exist_ok=True)
    manifest = {}
    for fn, info in TEXT_SOURCES.items():
        sz, sha, _ = fetch_file(info["url"], os.path.join(data_dir, fn))
        manifest[fn] = {"url": info["url"], "bytes": sz, "sha256": sha, "license": info["license"]}

    zl_meta = {}
    with open(os.path.join(data_dir, "ZL3b-n.txt"), encoding="utf-8", errors="replace") as f:
        for raw in f:
            mf = re.match(r"^<(f\d+[rv]\d*)>\s*(.*)", raw.strip())
            if mf:
                zl_meta[mf.group(1)] = dict(re.findall(r"\$([A-Z])=([^\s>]+)", mf.group(2)))
    target_400 = {f for f, m in zl_meta.items() if m.get("Q") in ("A", "B", "C", "D", "E", "F", "G", "H", "M", "O", "Q", "S", "T")}
    man_yale = json.load(open(os.path.join(data_dir, "yale_ms408_manifest.json"), encoding="utf-8"))
    svc_map = {}
    for it in man_yale.get("items", []):
        lbl = it.get("label", {}).get("none", [""])[0].strip()
        fid = "f" + lbl.lower().replace(" ", "")
        body = it["items"][0]["items"][0]["body"]
        svc = body.get("service", [{}])[0].get("@id") or body.get("service", [{}])[0].get("id")
        if svc:
            svc_map[fid] = svc.rstrip("/")

    jobs_400 = [(f, svc_map[f] + "/full/400,/0/default.jpg", os.path.join(d400, f"{f}.jpg"))
                for f in sorted(target_400) if f in svc_map]
    jobs_1200 = [(f, svc_map[f] + "/full/1200,/0/default.jpg", os.path.join(d1200, f"{f}.jpg"))
                 for f in ALL32_1200PX_FOLIOS if f in svc_map]

    meta_400, meta_1200 = {}, {}
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = {ex.submit(fetch_file, u, p): ("400", f, u) for f, u, p in jobs_400}
        futs.update({ex.submit(fetch_file, u, p): ("1200", f, u) for f, u, p in jobs_1200})
        for fut in as_completed(futs):
            kind, fid, url = futs[fut]
            sz, sha, _ = fut.result()
            if kind == "400":
                meta_400[fid] = {"url": url, "bytes": sz, "sha256": sha}
            else:
                meta_1200[fid] = {"url": url, "bytes": sz, "sha256": sha}
    manifest["yale_iiif_400px"] = {
        "count": len(meta_400),
        "total_bytes": sum(v["bytes"] for v in meta_400.values()),
        "manifest_sha256": hashlib.sha256(json.dumps(meta_400, sort_keys=True).encode()).hexdigest(),
        "sample_f58r_sha256": meta_400.get("f58r", {}).get("sha256", ""),
        "sample_f65r_sha256": meta_400.get("f65r", {}).get("sha256", ""),
        "license": "Yale University Beinecke Library MS 408 Public Domain IIIF",
    }
    manifest["yale_iiif_1200px"] = {
        "count": len(meta_1200),
        "total_bytes": sum(v["bytes"] for v in meta_1200.values()),
        "manifest_sha256": hashlib.sha256(json.dumps(meta_1200, sort_keys=True).encode()).hexdigest(),
        "sample_f2r_sha256": meta_1200.get("f2r", {}).get("sha256", ""),
        "sample_f75r_sha256": meta_1200.get("f75r", {}).get("sha256", ""),
        "folios": sorted(meta_1200.keys()),
        "license": "Yale University Beinecke Library MS 408 Public Domain IIIF",
    }
    return manifest


# ---------------------------------------------------------------------------
# IVTFF & Natural Language Parsers
# ---------------------------------------------------------------------------
def parse_ivtff_full(path, allow_v101=False):
    meta, folio_order, records, cur_para_id = {}, [], [], {}
    with open(path, encoding="utf-8", errors="replace") as f:
        for raw in f:
            s = raw.strip()
            if not s or s.startswith("#"):
                continue
            mf = re.match(r"^<(f\d+[rv]\d*)>\s*(.*)", s)
            if mf:
                fid = mf.group(1)
                meta[fid] = dict(re.findall(r"\$([A-Z])=([^\s>]+)", mf.group(2)))
                if fid not in cur_para_id:
                    folio_order.append(fid)
                    cur_para_id[fid] = 0
                continue
            ml = re.match(r"^<(f\d+[rv]\d*)\.(\d+),([^>]+)>\s+(.*)$", s)
            if not ml:
                continue
            fid, lno, ltype, body = ml.group(1), int(ml.group(2)), ml.group(3), ml.group(4)
            m = meta.get(fid, {})
            if "Q" not in m:
                continue
            c2 = ltype[1] if len(ltype) >= 2 else "?"
            is_para = (c2 == "P")
            is_label = (c2 in ("L", "R", "C"))
            is_para_start = is_para and (("<%>" in body) or (ltype[0] in ("@", "*")))
            is_para_end = is_para and (("<$>" in body) or (ltype[0] == "="))
            if is_para:
                if is_para_start or cur_para_id[fid] == 0:
                    cur_para_id[fid] += 1
                pid = f"{fid}_P{cur_para_id[fid]}"
            else:
                pid = f"{fid}_{ltype}_{lno}"
            cb = re.sub(r"<![^>]*>", "", body)
            cb = re.sub(r"\[[^\]]*\]", lambda x: x.group(0).split(":")[0].lstrip("["), cb)
            cb = cb.replace("{", "").replace("}", "")
            cb = cb.replace("<->", " OBSTACLE ")
            cb = re.sub(r"<[^>]+>", " ", cb)
            cb = cb.replace(",", ".").replace(" ", ".")
            seq = []
            for p in cb.split("."):
                if not p:
                    continue
                if p == "OBSTACLE":
                    seq.append("<->")
                else:
                    if allow_v101:
                        clean = re.sub(r"[^A-Za-z0-9]", "", p)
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
                "folio": fid, "lno": lno, "ltype": ltype, "c2": c2,
                "is_para": is_para, "is_label": is_label,
                "is_para_start": is_para_start, "is_para_end": is_para_end,
                "para_id": pid,
                "Q": m.get("Q", "?"), "B": m.get("B", "?"), "F": m.get("F", "?"),
                "I": m.get("I", "?"), "L": m.get("L", "?"), "H": m.get("H", "?"),
                "words": words, "w_roles": w_roles,
                "n_obs": seq.count("<->"),
            })
    return records, meta, folio_order


def load_kempis_apicius_latin(data_dir):
    toks = []
    for i in range(1, 5):
        raw = open(os.path.join(data_dir, f"kempis_book{i}.shtml"), encoding="utf-8", errors="replace").read()
        txt = re.sub(r"<[^>]+>", " ", raw)
        txt = re.sub(r"&[a-z]+;", " ", txt)
        ws = [w.lower() for w in re.findall(r"[A-Za-z]+", txt) if len(w) >= 1]
        # Skip short HTML header/footer boilerplate
        if len(ws) > 100:
            toks.extend(ws[30:-20])
    # Append Apicius to guarantee >45k tokens
    raw_ap = open(os.path.join(data_dir, "latin_apicius_pg16439.txt"), encoding="utf-8", errors="replace").read()
    s = raw_ap.find("*** START OF")
    if s != -1:
        raw_ap = raw_ap[raw_ap.find("\n", s) + 1:]
    e = raw_ap.find("*** END OF")
    if e != -1:
        raw_ap = raw_ap[:e]
    toks.extend(re.findall(r"[a-zA-Z]+", raw_ap.lower()))
    return toks


def load_gutenberg_tokens(path):
    txt = open(path, encoding="utf-8", errors="replace").read()
    s = txt.find("*** START OF")
    if s != -1:
        txt = txt[txt.find("\n", s) + 1:]
    e = txt.find("*** END OF")
    if e != -1:
        txt = txt[:e]
    return re.findall(r"[a-zA-Z]+", txt.lower())


def load_hebrew_wlc(data_dir):
    toks = []
    for fn in ["wlc_Gen.xml", "wlc_Exod.xml"]:
        root = ET.parse(os.path.join(data_dir, fn)).getroot()
        for el in root.iter():
            if el.tag.endswith("w") and el.text:
                c = "".join(ch for ch in el.text if "\u05d0" <= ch <= "\u05ea")
                if c:
                    toks.append(c)
    return toks


def pack_block_from_tokens(toks, template_lines, offset=0):
    out, idx = [], offset
    n_tok = len(toks)
    for l in template_lines:
        nw = len(l["words"])
        ws = [toks[(idx + k) % n_tok] for k in range(nw)]
        idx += nw
        out.append({**l, "words": ws, "w_roles": [(w, rl) for w, (_, rl) in zip(ws, l["w_roles"])]})
    return out


# ---------------------------------------------------------------------------
# Exact Kraft=1 Information-Theoretic Models
# ---------------------------------------------------------------------------
class WBCharNgram:
    def __init__(self, n, vocab):
        self.n = n
        self.vocab = list(vocab)
        self.all_syms = self.vocab + ["\x03"]
        self.V = len(self.all_syms)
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
                    ctx = tuple(seq[i - order:i])
                    self.counts[order][ctx][ch] += 1
                    self.totals[order][ctx] += 1
        self._prob_cache.clear()

    def char_prob(self, ctx, ch):
        key = (ctx, ch)
        if key in self._prob_cache:
            return self._prob_cache[key]
        p = 1.0 / self.V
        for order in range(self.n):
            c_ctx = ctx[self.n - 1 - order:] if order > 0 else ()
            tot = self.totals[order].get(c_ctx, 0)
            if tot > 0:
                t_types = len(self.counts[order][c_ctx])
                lam = tot / (tot + t_types)
                p = lam * (self.counts[order][c_ctx].get(ch, 0) / tot) + (1.0 - lam) * p
        self._prob_cache[key] = p
        return p

    def word_prob(self, w):
        BOS, EOS = "\x02", "\x03"
        seq = [BOS] * (self.n - 1) + list(w) + [EOS]
        p = 1.0
        for i in range(self.n - 1, len(seq)):
            ctx = tuple(seq[i - self.n + 1:i])
            p *= max(self.char_prob(ctx, seq[i]), 1e-15)
        return p

    def word_bits(self, w):
        BOS, EOS = "\x02", "\x03"
        seq = [BOS] * (self.n - 1) + list(w) + [EOS]
        b = 0.0
        for i in range(self.n - 1, len(seq)):
            ctx = tuple(seq[i - self.n + 1:i])
            b -= math.log2(max(self.char_prob(ctx, seq[i]), 1e-15))
        return b

    def bpt(self, words):
        return sum(self.word_bits(w) for w in words) / max(1, len(words))

    def verify_kraft_step(self, ctx):
        s = sum(self.char_prob(ctx, ch) for ch in self.all_syms)
        return abs(s - 1.0)


def mix_char_models_bits(models, weights, w):
    """Exact character-level convex mixture of Kraft=1 WBCharNgram(n=3) models.
    At every step i: P_mix(c_i | h_i) = sum_k w_k P_k(c_i | h_i), with sum_c P_mix = 1.000000000000.
    """
    n = models[0].n
    BOS, EOS = "\x02", "\x03"
    seq = [BOS] * (n - 1) + list(w) + [EOS]
    b = 0.0
    for i in range(n - 1, len(seq)):
        ctx = tuple(seq[i - n + 1:i])
        ch = seq[i]
        p = 0.0
        for m, wt in zip(models, weights):
            if wt > 0.0:
                p += wt * m.char_prob(ctx, ch)
        b -= math.log2(max(p, 1e-15))
    return b


def verify_mix_kraft_step(models, weights, ctx):
    s = 0.0
    for ch in models[0].all_syms:
        p = sum(wt * m.char_prob(ctx, ch) for m, wt in zip(models, weights) if wt > 0.0)
        s += p
    return abs(s - 1.0)


class SlotPSSIndep:
    """Unsupervised 3-slot Prefix-Stem-Suffix EM model (identical to Rounds 1-6, exact Kraft <= 1)."""
    def __init__(self, vocab):
        self.vocab = list(vocab)

    def fit(self, words):
        pc, sc = Counter(), Counter()
        for w in words:
            pc[""] += 1; sc[""] += 1
            if len(w) >= 2: pc[w[:1]] += 1; sc[w[-1:]] += 1
            if len(w) >= 3: pc[w[:2]] += 1; sc[w[-2:]] += 1
        self.prefs = [""] + [p for p, _ in pc.most_common(40) if p]
        self.sufs = [""] + [s for s, _ in sc.most_common(40) if s]
        p_prob = {p: 1.0 / len(self.prefs) for p in self.prefs}
        s_prob = {s: 1.0 / len(self.sufs) for s in self.sufs}
        wcounts = Counter(words)
        pref_set, suf_set = set(self.prefs), set(self.sufs)
        word_segs = {}
        for w in wcounts:
            lw = len(w)
            vp = [""] + ([w[:1]] if lw >= 2 and w[:1] in pref_set else []) + ([w[:2]] if lw >= 3 and w[:2] in pref_set else [])
            vs = [""] + ([w[-1:]] if lw >= 2 and w[-1:] in suf_set else []) + ([w[-2:]] if lw >= 3 and w[-2:] in suf_set else [])
            word_segs[w] = [(p, w[len(p):lw - len(s)], s) for p in vp for s in vs if len(p) + len(s) < lw]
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
                new_p[bp] += cnt; new_m[bm] += cnt; new_s[bs] += cnt
            tp = sum(new_p.values()) + 0.5 * len(self.prefs)
            ts = sum(new_s.values()) + 0.5 * len(self.sufs)
            p_prob = {p: (new_p[p] + 0.5) / tp for p in self.prefs}
            s_prob = {s: (new_s[s] + 0.5) / ts for s in self.sufs}
            m_counts = new_m
        self.pref_set, self.suf_set = pref_set, suf_set
        self.p_prob, self.s_prob = p_prob, s_prob
        self.m_counts = m_counts
        self.m_tot = sum(m_counts.values())
        self.m_types = len(m_counts)
        self.stem_bg = WBCharNgram(2, self.vocab)
        self.stem_bg.fit(list(m_counts.elements()))
        self.p_empty_bg = self.stem_bg.char_prob(("\x02",), "\x03")
        self._stem_cache, self._w_cache = {}, {}

    def stem_prob(self, m):
        c = self._stem_cache.get(m)
        if c is not None:
            return c
        lam = self.m_tot / (self.m_tot + self.m_types) if self.m_tot > 0 else 0.0
        p_obs = self.m_counts.get(m, 0) / self.m_tot if self.m_tot > 0 else 0.0
        p_bg = self.stem_bg.word_prob(m) / max(1e-12, 1.0 - self.p_empty_bg)
        val = lam * p_obs + (1.0 - lam) * p_bg
        self._stem_cache[m] = val
        return val

    def word_prob(self, w):
        c = self._w_cache.get(w)
        if c is not None:
            return c
        lw = len(w)
        vp = [""] + ([w[:1]] if lw >= 2 and w[:1] in self.pref_set else []) + ([w[:2]] if lw >= 3 and w[:2] in self.pref_set else [])
        vs = [""] + ([w[-1:]] if lw >= 2 and w[-1:] in self.suf_set else []) + ([w[-2:]] if lw >= 3 and w[-2:] in self.suf_set else [])
        tot = 0.0
        for p in vp:
            for s in vs:
                if len(p) + len(s) < lw:
                    tot += self.p_prob[p] * self.s_prob[s] * self.stem_prob(w[len(p):lw - len(s)])
        self._w_cache[w] = tot
        return tot

    def bpt(self, words):
        wcnt = Counter(words)
        bits = sum(cnt * (-math.log2(max(self.word_prob(w), 1e-15))) for w, cnt in wcnt.items())
        return bits / max(1, len(words))


def ed1_check(a, b):
    la, lb = len(a), len(b)
    if abs(la - lb) > 1:
        return False
    if la == lb:
        return sum(x != y for x, y in zip(a, b)) == 1
    if la > lb:
        a, b = b, a
    i = j = diff = 0
    while i < len(a) and j < len(b):
        if a[i] == b[j]:
            i += 1; j += 1
        else:
            diff += 1
            if diff > 1:
                return False
            j += 1
    return True


def jsd_counters(c1, c2):
    t1, t2 = sum(c1.values()), sum(c2.values())
    if t1 == 0 or t2 == 0:
        return 0.0
    keys = set(c1.keys()) | set(c2.keys())
    kl1 = kl2 = 0.0
    for k in keys:
        p = c1.get(k, 0) / t1
        q = c2.get(k, 0) / t2
        m = 0.5 * (p + q)
        if p > 0:
            kl1 += p * math.log2(p / m)
        if q > 0:
            kl2 += q * math.log2(q / m)
    return 0.5 * (kl1 + kl2)


def leaf_base(fid):
    m = re.match(r"^(f\d+)[rv]", fid)
    return m.group(1) if m else fid


def folio_num(fid):
    m = re.match(r"^f(\d+)([rv])", fid)
    if not m:
        return -1, ""
    return int(m.group(1)), m.group(2)


def is_facing_opening(f1, f2):
    n1, s1 = folio_num(f1)
    n2, s2 = folio_num(f2)
    if n1 < 0 or n2 < 0:
        return False
    return (s1 == "v" and s2 == "r" and n2 == n1 + 1) or (s2 == "v" and s1 == "r" and n1 == n2 + 1)


def get_codicology_neighbors(fid, meta, f_tokens, pure_scribe=True):
    """Return non-adjacent conjugate bifolio tokens, matched same-quire non-conjugate control tokens,
    and same-leaf flip-side (r<->v) tokens."""
    m = meta[fid]
    q, b, h, l_d = m.get("Q"), m.get("B"), m.get("H"), m.get("L")
    lb = leaf_base(fid)
    conj_folios = []
    rv_folios = []
    same_q_ctrl = []
    for f2, m2 in meta.items():
        if f2 == fid or f2 not in f_tokens or not f_tokens[f2]:
            continue
        if m2.get("Q") != q:
            continue
        lb2 = leaf_base(f2)
        if lb2 == lb:
            rv_folios.append(f2)
        elif m2.get("B") == b and not is_facing_opening(fid, f2):
            if (not pure_scribe) or (m2.get("H") == h):
                conj_folios.append(f2)
        elif m2.get("B") != b and not is_facing_opening(fid, f2):
            if (not pure_scribe) or (m2.get("H") == h and m2.get("L") == l_d):
                same_q_ctrl.append(f2)
    conj_toks = [w for f2 in sorted(conj_folios) for w in f_tokens[f2]]
    rv_toks = [w for f2 in sorted(rv_folios) for w in f_tokens[f2]]
    # Build equal-length same-quire non-conjugate control (deterministic hash order)
    ctrl_pool = [w for f2 in sorted(same_q_ctrl) for w in f_tokens[f2]]
    if len(ctrl_pool) >= len(conj_toks) and conj_toks:
        # Deterministic offset per folio so we don't always take the first folio
        off = (sum(ord(c) for c in fid) * 37) % max(1, len(ctrl_pool) - len(conj_toks) + 1)
        ctrl_toks = ctrl_pool[off:off + len(conj_toks)]
    else:
        ctrl_toks = ctrl_pool[:len(conj_toks)]
    return conj_toks, ctrl_toks, rv_toks


# ---------------------------------------------------------------------------
# EXP 1: Full-Manuscript Hierarchical Bifolio-Position MDL & 4-Scale Profile
# ---------------------------------------------------------------------------
def run_exp1_hierarchical_mdl(corpora_dict, fast=False):
    """
    Part 1A: 5-Level Nested Codicological-Positional Lossless MDL (exact Kraft=1).
      L0: Quire-LOQO Base char_3gram
      L1: + 7-Position Role (tuned strictly on train quires)
      L2_ctrl: + Equal-Length Same-Quire Non-Conjugate Control Leaf (pure scribe/dialect)
      L2: + Non-Adjacent Conjugate Bifolio Leaf $B (strictly excl. r/v & facing opening)
      L3: + Same-Leaf Recto<->Verso (on top of L2; also L3_only on top of L1)
      L4: + Within-Folio Causal First-Half -> Second-Half (evaluated on 2nd half)
    Part 1B: 4-Scale Subword (char_3) vs Whole-Word Cache Causal Adaptation Profile.
    """
    print("\n================ EXP 1: HIERARCHICAL BIFOLIO-POSITION MDL & 4-SCALE PROFILE ================")
    part1a_rows = []
    part1b_rows = []
    kraft_max_err = 0.0

    for cname, (lines, meta, is_voynich) in corpora_dict.items():
        para_lines = [l for l in lines if l["is_para"]]
        by_q = defaultdict(list)
        by_f = defaultdict(list)
        by_f_roles = defaultdict(list)
        by_f_paras = defaultdict(lambda: defaultdict(list))
        for l in para_lines:
            q, f = l["Q"], l["folio"]
            by_q[q].append(l)
            by_f[f].extend(l["words"])
            by_f_roles[f].extend(l["w_roles"])
            by_f_paras[f][l["para_id"]].extend(l["words"])

        all_words = [w for l in para_lines for w in l["words"]]
        vocab = sorted({ch for w in all_words for ch in w})
        qs = sorted(by_q.keys())
        roles_list = ["ParaFirst_Init", "Line_Init", "Line_Mid", "Pre_Obs", "Post_Obs", "Line_Final", "ParaFinal_Final"]

        # Precompute per-quire base models & role models under strict 18-quire LOQO
        # Nested tuning of global scalar weights on training quires:
        #   lam_role[r] in {0.0, 0.25, 0.50, 0.70, 0.85}
        #   lam_bif in {0.0, 0.15, 0.25, 0.35, 0.45, 0.55}
        #   lam_rv  in {0.0, 0.15, 0.25, 0.35, 0.45}
        #   lam_in  in {0.0, 0.15, 0.25, 0.35, 0.45}
        # To keep runtime fast while strictly zero-leakage, tune (lam_bif, lam_rv, lam_in)
        # on 3 held-out inner validation quires per outer fold (or 2-fold split of train quires).
        tot_tok = 0
        tot_tok_h2 = 0
        bits_L0 = bits_L1 = bits_L2ctrl = bits_L2 = bits_L3only = bits_L3 = 0.0
        bits_L3_h2 = bits_L4_h2 = 0.0
        # Also section breakdown on Voynich
        sec_stats = defaultdict(lambda: {"n": 0, "L0": 0.0, "L1": 0.0, "L2c": 0.0, "L2": 0.0, "L3": 0.0})
        folio_l2_deltas = []
        folio_l3_deltas = []

        # Precompute per-folio neighbor tokens
        f_neighbors = {}
        for f in by_f:
            f_neighbors[f] = get_codicology_neighbors(f, meta, by_f, pure_scribe=True)

        # Tune role & hierarchy weights on a clean split of quires (outer LOQO uses train quires only)
        # Fast exact leave-one-quire-out:
        # Fit base model + role models on 17 train quires; pick role weight per role using
        # Witten-Bell empirical reliability w_r = n_r / (n_r + 120) capped at 0.85, OR grid-tuned on
        # 2 held-out inner quires! Let's use explicit inner-quire validation (zero leakage!).
        for qi, q in enumerate(qs):
            te_fs = sorted({l["folio"] for l in by_q[q]})
            tr_qs = [q2 for q2 in qs if q2 != q]
            # Pick 3 deterministic inner-val quires from tr_qs
            val_qs = {tr_qs[(qi * 3 + k) % len(tr_qs)] for k in range(min(3, len(tr_qs)))}
            sub_tr_lines = [l for q2 in tr_qs if q2 not in val_qs for l in by_q[q2]]
            val_lines = [l for q2 in val_qs for l in by_q[q2]]

            m_sub = WBCharNgram(3, vocab)
            m_sub.fit([w for l in sub_tr_lines for w in l["words"]])
            sub_role_m = {}
            for rl in roles_list:
                rws = [w for l in sub_tr_lines for w, r in l["w_roles"] if r == rl]
                mr = WBCharNgram(3, vocab)
                mr.fit(rws)
                sub_role_m[rl] = mr

            # Tune lam_role[rl] on val_lines
            lam_role = {}
            for rl in roles_list:
                vws = [w for l in val_lines for w, r in l["w_roles"] if r == rl]
                if not vws:
                    lam_role[rl] = 0.0
                    continue
                best_l, best_b = 0.0, 1e18
                for lam in [0.0, 0.2, 0.4, 0.6, 0.75, 0.85]:
                    b = sum(mix_char_models_bits([m_sub, sub_role_m[rl]], [1.0 - lam, lam], w) for w in vws)
                    if b < best_b:
                        best_b, best_l = b, lam
                lam_role[rl] = best_l

            # Tune lam_bif and lam_rv on val_folios (sampled up to 15 val folios for speed)
            val_fs = sorted({l["folio"] for l in val_lines})[:15]
            best_lb, best_bb = 0.0, 1e18
            for lb_cand in [0.0, 0.15, 0.25, 0.35, 0.45]:
                b = 0.0
                for vf in val_fs:
                    ctoks, _, _ = f_neighbors[vf]
                    if len(ctoks) < 15:
                        continue
                    mc = WBCharNgram(3, vocab); mc.fit(ctoks)
                    for w, rl in by_f_roles[vf][:60]:
                        lr = lam_role[rl]
                        # Hierarchical convex mix: (1-lb)*L1 + lb*mc
                        b += mix_char_models_bits(
                            [m_sub, sub_role_m[rl], mc],
                            [(1.0 - lb_cand) * (1.0 - lr), (1.0 - lb_cand) * lr, lb_cand], w
                        )
                if b < best_bb:
                    best_bb, best_lb = b, lb_cand

            best_lrv, best_brv = 0.0, 1e18
            for lrv_cand in [0.0, 0.15, 0.25, 0.35, 0.45]:
                b = 0.0
                for vf in val_fs:
                    ctoks, _, rvtoks = f_neighbors[vf]
                    if len(rvtoks) < 15:
                        continue
                    mrv = WBCharNgram(3, vocab); mrv.fit(rvtoks)
                    mc = WBCharNgram(3, vocab); mc.fit(ctoks) if len(ctoks) >= 15 else None
                    w_b = best_lb if len(ctoks) >= 15 else 0.0
                    for w, rl in by_f_roles[vf][:60]:
                        lr = lam_role[rl]
                        w_rem = 1.0 - lrv_cand
                        if w_b > 0:
                            b += mix_char_models_bits(
                                [m_sub, sub_role_m[rl], mc, mrv],
                                [w_rem * (1.0 - w_b) * (1.0 - lr), w_rem * (1.0 - w_b) * lr, w_rem * w_b, lrv_cand], w
                            )
                        else:
                            b += mix_char_models_bits(
                                [m_sub, sub_role_m[rl], mrv],
                                [w_rem * (1.0 - lr), w_rem * lr, lrv_cand], w
                            )
                if b < best_brv:
                    best_brv, best_lrv = b, lrv_cand

            # Now fit FULL 17-quire training models and score held-out quire q!
            tr_lines = [l for q2 in tr_qs for l in by_q[q2]]
            m_base = WBCharNgram(3, vocab)
            m_base.fit([w for l in tr_lines for w in l["words"]])
            role_m = {}
            for rl in roles_list:
                mr = WBCharNgram(3, vocab)
                mr.fit([w for l in tr_lines for w, r in l["w_roles"] if r == rl])
                role_m[rl] = mr

            # Verify Kraft=1 on sample context for first quire
            if qi == 0:
                kraft_max_err = max(kraft_max_err, m_base.verify_kraft_step(("\x02", "\x02")))
                kraft_max_err = max(kraft_max_err, verify_mix_kraft_step([m_base, role_m["Line_Init"]], [0.5, 0.5], ("\x02", "\x02")))

            for f in te_fs:
                wrs = by_f_roles[f]
                if not wrs:
                    continue
                ctoks, ctrl_toks, rvtoks = f_neighbors[f]
                has_c = len(ctoks) >= 15
                has_ctrl = len(ctrl_toks) >= 15
                has_rv = len(rvtoks) >= 15
                mc = WBCharNgram(3, vocab)
                if has_c: mc.fit(ctoks)
                mctrl = WBCharNgram(3, vocab)
                if has_ctrl: mctrl.fit(ctrl_toks)
                mrv = WBCharNgram(3, vocab)
                if has_rv: mrv.fit(rvtoks)

                wb_use = best_lb if has_c else 0.0
                wctrl_use = best_lb if has_ctrl else 0.0
                wrv_use = best_lrv if has_rv else 0.0

                if qi == 0 and has_c and has_rv:
                    kraft_max_err = max(kraft_max_err, verify_mix_kraft_step(
                        [m_base, role_m["Line_Mid"], mc, mrv],
                        [(1.0 - wrv_use) * (1.0 - wb_use) * 0.5, (1.0 - wrv_use) * (1.0 - wb_use) * 0.5,
                         (1.0 - wrv_use) * wb_use, wrv_use],
                        ("\x02", vocab[0])
                    ))

                f_b0 = f_b1 = f_b2c = f_b2 = f_b3o = f_b3 = 0.0
                for w, rl in wrs:
                    lr = lam_role[rl]
                    mr = role_m[rl]
                    f_b0 += m_base.word_bits(w)
                    f_b1 += mix_char_models_bits([m_base, mr], [1.0 - lr, lr], w)
                    if wctrl_use > 0:
                        f_b2c += mix_char_models_bits(
                            [m_base, mr, mctrl],
                            [(1.0 - wctrl_use) * (1.0 - lr), (1.0 - wctrl_use) * lr, wctrl_use], w
                        )
                    else:
                        f_b2c += mix_char_models_bits([m_base, mr], [1.0 - lr, lr], w)
                    if wb_use > 0:
                        f_b2 += mix_char_models_bits(
                            [m_base, mr, mc],
                            [(1.0 - wb_use) * (1.0 - lr), (1.0 - wb_use) * lr, wb_use], w
                        )
                    else:
                        f_b2 += mix_char_models_bits([m_base, mr], [1.0 - lr, lr], w)
                    if wrv_use > 0:
                        f_b3o += mix_char_models_bits(
                            [m_base, mr, mrv],
                            [(1.0 - wrv_use) * (1.0 - lr), (1.0 - wrv_use) * lr, wrv_use], w
                        )
                        w_rem = 1.0 - wrv_use
                        if wb_use > 0:
                            f_b3 += mix_char_models_bits(
                                [m_base, mr, mc, mrv],
                                [w_rem * (1.0 - wb_use) * (1.0 - lr), w_rem * (1.0 - wb_use) * lr, w_rem * wb_use, wrv_use], w
                            )
                        else:
                            f_b3 += mix_char_models_bits([m_base, mr, mrv], [w_rem * (1.0 - lr), w_rem * lr, wrv_use], w)
                    else:
                        f_b3o += mix_char_models_bits([m_base, mr], [1.0 - lr, lr], w)
                        f_b3 += f_b2 - (f_b2 - f_b2)  # handled per token below
                # Recompute f_b3 cleanly when not has_rv
                if wrv_use == 0.0:
                    f_b3 = f_b2

                nf = len(wrs)
                tot_tok += nf
                bits_L0 += f_b0; bits_L1 += f_b1; bits_L2ctrl += f_b2c
                bits_L2 += f_b2; bits_L3only += f_b3o; bits_L3 += f_b3
                if has_c and has_ctrl:
                    folio_l2_deltas.append((f, (f_b2c - f_b2) / nf, (f_b1 - f_b2) / nf))
                if has_c and has_rv:
                    folio_l3_deltas.append((f, (f_b2 - f_b3) / nf, (f_b1 - f_b3o) / nf))

                sec_key = f"{meta[f].get('I','?')}_{meta[f].get('L','?')}"
                sc = sec_stats[sec_key]
                sc["n"] += nf; sc["L0"] += f_b0; sc["L1"] += f_b1; sc["L2c"] += f_b2c; sc["L2"] += f_b2; sc["L3"] += f_b3

                # Level 4: Within-Folio causal 1st-half -> 2nd-half on top of L3
                if nf >= 30:
                    mid = nf // 2
                    h1_ws = [w for w, _ in wrs[:mid]]
                    h2_wrs = wrs[mid:]
                    mh1 = WBCharNgram(3, vocab); mh1.fit(h1_ws)
                    win = 0.25  # fixed conservative causal adaptation weight
                    for w, rl in h2_wrs:
                        lr = lam_role[rl]
                        mr = role_m[rl]
                        w_rem = 1.0 - wrv_use
                        if wrv_use > 0 and wb_use > 0:
                            ms = [m_base, mr, mc, mrv]
                            ws_m = [w_rem * (1.0 - wb_use) * (1.0 - lr), w_rem * (1.0 - wb_use) * lr, w_rem * wb_use, wrv_use]
                        elif wrv_use > 0:
                            ms = [m_base, mr, mrv]
                            ws_m = [w_rem * (1.0 - lr), w_rem * lr, wrv_use]
                        elif wb_use > 0:
                            ms = [m_base, mr, mc]
                            ws_m = [(1.0 - wb_use) * (1.0 - lr), (1.0 - wb_use) * lr, wb_use]
                        else:
                            ms = [m_base, mr]
                            ws_m = [1.0 - lr, lr]
                        bits_L3_h2 += mix_char_models_bits(ms, ws_m, w)
                        bits_L4_h2 += mix_char_models_bits(ms + [mh1], [x * (1.0 - win) for x in ws_m] + [win], w)
                    tot_tok_h2 += len(h2_wrs)

        # Stats across folios for L2 vs L2_ctrl
        d_l2 = [x[1] for x in folio_l2_deltas]
        wins_l2 = sum(x > 0 for x in d_l2)
        p_l2 = float(wilcoxon(d_l2).pvalue) if len(d_l2) >= 6 else 1.0
        d_l3 = [x[1] for x in folio_l3_deltas]
        wins_l3 = sum(x > 0 for x in d_l3)
        p_l3 = float(wilcoxon(d_l3).pvalue) if len(d_l3) >= 6 else 1.0

        row = {
            "corpus": cname,
            "n_tokens": tot_tok,
            "L0_bpt": bits_L0 / tot_tok,
            "L1_pos_bpt": bits_L1 / tot_tok,
            "L2_ctrl_bpt": bits_L2ctrl / tot_tok,
            "L2_bif_bpt": bits_L2 / tot_tok,
            "L3_rv_only_bpt": bits_L3only / tot_tok,
            "L3_bif_rv_bpt": bits_L3 / tot_tok,
            "L4_h2_gain_bpt": (bits_L3_h2 - bits_L4_h2) / max(1, tot_tok_h2),
            "bits_saved_L0_to_L1": bits_L0 - bits_L1,
            "bits_saved_L1_to_L2": bits_L1 - bits_L2,
            "bits_saved_L2ctrl_to_L2": bits_L2ctrl - bits_L2,
            "bits_saved_L2_to_L3": bits_L2 - bits_L3,
            "bits_saved_L0_to_L3": bits_L0 - bits_L3,
            "bif_vs_ctrl_wins": f"{wins_l2}/{len(d_l2)}",
            "bif_vs_ctrl_mean_bpt": float(np.mean(d_l2)) if d_l2 else 0.0,
            "bif_vs_ctrl_wilcoxon_p": p_l2,
            "rv_over_bif_wins": f"{wins_l3}/{len(d_l3)}",
            "rv_over_bif_mean_bpt": float(np.mean(d_l3)) if d_l3 else 0.0,
            "rv_over_bif_wilcoxon_p": p_l3,
            "sec_breakdown": {
                k: {
                    "n": v["n"],
                    "L0_to_L1_bpt": (v["L0"] - v["L1"]) / v["n"],
                    "L2c_to_L2_bpt": (v["L2c"] - v["L2"]) / v["n"],
                    "L2_to_L3_bpt": (v["L2"] - v["L3"]) / v["n"],
                    "L0_to_L3_bpt": (v["L0"] - v["L3"]) / v["n"],
                } for k, v in sec_stats.items() if v["n"] >= 500
            },
        }
        part1a_rows.append(row)
        print(
            f"  [1A {cname:18s}] L0={row['L0_bpt']:.4f} -> L1(+Pos)={row['L1_pos_bpt']:.4f} ({row['bits_saved_L0_to_L1']:+.0f}b) "
            f"-> L2(+Bif)={row['L2_bif_bpt']:.4f} [vs Ctrl {row['L2_ctrl_bpt']:.4f}: {row['bits_saved_L2ctrl_to_L2']:+.0f}b, "
            f"wins={row['bif_vs_ctrl_wins']}, p={p_l2:.2e}] -> L3(+r/v)={row['L3_bif_rv_bpt']:.4f} "
            f"(+{row['bits_saved_L2_to_L3']:.0f}b, wins={row['rv_over_bif_wins']}) | Total={row['bits_saved_L0_to_L3']:+.0f}b"
        )

        # ---- Part 1B: 4-Scale Subword (char_3) vs Whole-Word Cache Adaptation Profile ----
        # Evaluate cleanly on Stars_B (Q=T, Scribe 3, 23 folios, rich multi-paragraph folios)
        # AND Herbal_A (Hand 1, 95 folios) for Voynich + packed NLs!
        for blk_name, sec_filter in [("Stars_B", lambda m: m.get("Q") == "T" and m.get("L") == "B"),
                                     ("Herbal_A", lambda m: m.get("I") == "H" and m.get("L") == "A" and m.get("H") == "1")]:
            blk_fs = sorted([f for f in by_f if sec_filter(meta[f]) and len(by_f[f]) >= 20])
            if len(blk_fs) < 8:
                continue
            # Leave-one-bifolio-out base model inside the pure block (strict zero leakage!)
            bifs_blk = sorted({(meta[f]["Q"], meta[f]["B"]) for f in blk_fs})
            # Cache base char_3 models per held-out bifolio
            base_by_qb = {}
            for qb in bifs_blk:
                tr_ws = [w for f in blk_fs if (meta[f]["Q"], meta[f]["B"]) != qb for w in by_f[f]]
                mb = WBCharNgram(3, vocab); mb.fit(tr_ws)
                base_by_qb[qb] = mb

            def eval_scale_pairs(pairs):
                """pairs: list of (ctx_words, eval_words, base_model).
                Tune scalar weight strictly via 2-fold split of pairs (zero leakage!)."""
                if len(pairs) < 4:
                    return 0.0, 0.0, 0, 0
                cands = [0.0, 0.05, 0.10, 0.18, 0.28, 0.40, 0.55]
                sub_gains, wrd_gains = [], []
                n_toks = 0
                for fold in (0, 1):
                    tr_p = [p for i, p in enumerate(pairs) if i % 2 != fold]
                    te_p = [p for i, p in enumerate(pairs) if i % 2 == fold]
                    # Tune subword weight on tr_p
                    best_ws, best_bs = 0.0, 1e18
                    # Pre-fit context models on tr_p
                    tr_cms = [(WBCharNgram(3, vocab), Counter(ctx), len(ctx), ev, mb) for ctx, ev, mb in tr_p]
                    for (cm, _, _, _, _), (ctx, _, _) in zip(tr_cms, tr_p):
                        cm.fit(ctx)
                    for wt in cands:
                        b = 0.0
                        for cm, _, _, ev, mb in tr_cms:
                            for w in ev:
                                b += mix_char_models_bits([mb, cm], [1.0 - wt, wt], w)
                        if b < best_bs:
                            best_bs, best_ws = b, wt
                    # Tune word-cache weight on tr_p
                    best_ww, best_bw = 0.0, 1e18
                    for wt in cands:
                        b = 0.0
                        for _, cnt, lctx, ev, mb in tr_cms:
                            for w in ev:
                                p_base = mb.word_prob(w)
                                p_c = cnt.get(w, 0) / lctx
                                b -= math.log2(max((1.0 - wt) * p_base + wt * p_c, 1e-15))
                        if b < best_bw:
                            best_bw, best_ww = b, wt
                    # Evaluate strictly on held-out te_p
                    for ctx, ev, mb in te_p:
                        cm = WBCharNgram(3, vocab); cm.fit(ctx)
                        cnt = Counter(ctx); lctx = len(ctx)
                        b0 = bs = bw = 0.0
                        for w in ev:
                            p_base = mb.word_prob(w)
                            b0 -= math.log2(max(p_base, 1e-15))
                            bs += mix_char_models_bits([mb, cm], [1.0 - best_ws, best_ws], w)
                            p_c = cnt.get(w, 0) / lctx
                            bw -= math.log2(max((1.0 - best_ww) * p_base + best_ww * p_c, 1e-15))
                        sub_gains.append((b0 - bs) / len(ev))
                        wrd_gains.append((b0 - bw) / len(ev))
                        n_toks += len(ev)
                return float(np.mean(sub_gains)), float(np.mean(wrd_gains)), len(pairs), n_toks

            # Build pairs for all 4 physical scales
            # Scale 1: Within-Paragraph (paras >= 18 tokens, split 1st half -> 2nd half)
            p_s1 = []
            for f in blk_fs:
                mb = base_by_qb[(meta[f]["Q"], meta[f]["B"])]
                for pid, pws in sorted(by_f_paras[f].items()):
                    if len(pws) >= 18:
                        m = len(pws) // 2
                        p_s1.append((pws[:m], pws[m:], mb))
            # Scale 2: Same-Folio Para<->Para (1st half of paragraphs -> 2nd half of paragraphs)
            p_s2 = []
            for f in blk_fs:
                mb = base_by_qb[(meta[f]["Q"], meta[f]["B"])]
                pids = sorted(by_f_paras[f].keys())
                if len(pids) >= 2:
                    m = len(pids) // 2
                    c_ws = [w for pid in pids[:m] for w in by_f_paras[f][pid]]
                    e_ws = [w for pid in pids[m:] for w in by_f_paras[f][pid]]
                    if len(c_ws) >= 15 and len(e_ws) >= 15:
                        p_s2.append((c_ws, e_ws, mb))
            # Scale 3: Same-Leaf Recto<->Verso
            p_s3 = []
            for f in blk_fs:
                mb = base_by_qb[(meta[f]["Q"], meta[f]["B"])]
                _, _, rvtoks = f_neighbors[f]
                if len(rvtoks) >= 20:
                    p_s3.append((rvtoks, by_f[f], mb))
            # Scale 4: Non-Adjacent Conjugate Bifolio $B
            p_s4 = []
            for f in blk_fs:
                mb = base_by_qb[(meta[f]["Q"], meta[f]["B"])]
                ctoks, _, _ = f_neighbors[f]
                if len(ctoks) >= 20:
                    p_s4.append((ctoks, by_f[f], mb))

            for sname, pairs in [("1_WithinPara", p_s1), ("2_SameFolio_Para", p_s2),
                                 ("3_SameLeaf_RV", p_s3), ("4_ConjBifolio_B", p_s4)]:
                gs, gw, npairs, ntok = eval_scale_pairs(pairs)
                ratio = gs / gw if gw > 0.005 else (99.0 if gs > 0.005 else 0.0)
                part1b_rows.append({
                    "corpus": cname, "block": blk_name, "scale": sname,
                    "n_pairs": npairs, "n_eval_tokens": ntok,
                    "sub_char3_bpt": gs, "word_cache_bpt": gw,
                    "sub_minus_word_bpt": gs - gw, "sub_to_word_ratio": ratio,
                })
                if blk_name == "Stars_B":
                    print(f"    [1B {cname:16s} | {blk_name} | {sname:16s}] Sub={gs:+.4f}, Word={gw:+.4f}, Diff={gs-gw:+.4f}, Ratio={ratio:.2f}x (n={npairs})")

    assert kraft_max_err < 1e-12, f"Kraft violation: {kraft_max_err}"
    print(f"  [Kraft=1 Verified] Max step probability sum error = {kraft_max_err:.3e}")
    return {"part1a_hierarchy": part1a_rows, "part1b_4scale": part1b_rows, "kraft_max_err": kraft_max_err}


# ---------------------------------------------------------------------------
# EXP 2: Bifolio-Keyed Ciphers vs Zero-Semantic Gen_BifDir_PosMk3 (18 Metrics)
# ---------------------------------------------------------------------------
def build_pos_ng_tables(zl_lines, order=2):
    """Build character-bigram (order=2) or trigram (order=3) tables per (dialect, role)."""
    tbl = defaultdict(lambda: defaultdict(Counter))
    for l in zl_lines:
        d = l["L"] if l["L"] in ("A", "B") else "U"
        for w, rl in l["w_roles"]:
            s = ("^" * (order - 1)) + w + "$"
            for i in range(order - 1, len(s)):
                ctx = s[i - order + 1:i]
                tbl[(d, rl)][ctx][s[i]] += 1
    return tbl


def sample_word_ng(ng_probs, order, r, min_len=1, max_len=14):
    for _ in range(60):
        ctx = "^" * (order - 1)
        out = []
        while len(out) <= max_len:
            if ctx not in ng_probs:
                # backoff to last char
                ctx1 = ctx[-1:]
                found = None
                for k in ng_probs:
                    if k.endswith(ctx1):
                        found = k
                        break
                if found is None:
                    break
                chars, probs = ng_probs[found]
            else:
                chars, probs = ng_probs[ctx]
            nxt = r.choices(chars, weights=probs, k=1)[0]
            if nxt == "$":
                break
            out.append(nxt)
            ctx = (ctx + nxt)[-(order - 1):]
        if min_len <= len(out) <= max_len:
            return "".join(out)
    return "daiin"


def generate_bifdir_posmk(zl_lines, zl_meta, order=3, sigma_b=0.46, sigma_f=0.31, p_drift=0.03, seed=2026):
    """Zero-semantic PosMk2/PosMk3 + physical bifolio/folio subword drift (0 semantics, 0 word cache)."""
    raw_tbl = build_pos_ng_tables(zl_lines, order=order)
    r = random.Random(seed)
    np_r = np.random.default_rng(seed)

    base_p = {}
    for key, cdict in raw_tbl.items():
        base_p[key] = {}
        for ctx, cnts in cdict.items():
            chars = list(cnts.keys())
            arr = np.array([cnts[x] for x in chars], dtype=float)
            arr /= arr.sum()
            base_p[key][ctx] = (chars, arr)

    all_chars = sorted({ch for l in zl_lines for w in l["words"] for ch in w}) + ["$"]
    all_src1 = ["^"] + all_chars[:-1]
    c2idx = {c: i for i, c in enumerate(all_chars)}

    # Coherent bifolio & folio noise keyed on last-char -> next-char bigram (ONLY 2 scalar drift params!)
    bifs = sorted({(zl_meta[l["folio"]]["Q"], zl_meta[l["folio"]]["B"]) for l in zl_lines})
    fs_all = sorted({l["folio"] for l in zl_lines})
    bif_noise = {qb: {ch: np_r.normal(0.0, sigma_b, len(all_chars)) for ch in all_src1} for qb in bifs}
    fol_noise = {f: {ch: np_r.normal(0.0, sigma_f, len(all_chars)) for ch in all_src1} for f in fs_all}

    fol_role_cache = {}
    def get_ng(f, d, rl):
        key = (d, rl) if (d, rl) in base_p else ((d, "Line_Mid") if (d, "Line_Mid") in base_p else ("A", "Line_Mid"))
        ck = (f, key)
        if ck in fol_role_cache:
            return fol_role_cache[ck]
        qb = (zl_meta[f]["Q"], zl_meta[f]["B"])
        bn, fn = bif_noise[qb], fol_noise[f]
        out_ng = {}
        for ctx, (cs, arr) in base_p[key].items():
            last_c = ctx[-1]
            idxs = [c2idx[x] for x in cs]
            n_vec = bn[last_c][idxs] + fn[last_c][idxs]
            p = arr * np.exp(n_vec)
            p /= p.sum()
            out_ng[ctx] = (cs, p.tolist())
        fol_role_cache[ck] = out_ng
        return out_ng

    init_chars = ["q", "c", "s", "d", "o", "y", "k", "t", "l", "r"]
    out_lines = []
    for l in zl_lines:
        f = l["folio"]
        d = l["L"] if l["L"] in ("A", "B") else "U"
        ws, w_roles_new = [], []
        for wi, (_, rl) in enumerate(l["w_roles"]):
            ng_use = get_ng(f, d, rl)
            if rl == "Line_Mid" and wi > 0 and len(ws[-1]) >= 3 and r.random() < p_drift:
                prev = ws[-1]
                w = r.choice([c for c in init_chars if c != prev[0]]) + prev[1:]
            else:
                w = sample_word_ng(ng_use, order, r, min_len=1, max_len=14)
            ws.append(w)
            w_roles_new.append((w, rl))
        out_lines.append({**l, "words": ws, "w_roles": w_roles_new})
    return out_lines


def build_bifolio_ciphers(plain_lines, zl_lines, zl_meta, seed=303):
    """
    Build 4 realistic Bifolio-Keyed Cipher / Orthographic-Drift Steelmen on REAL 15th-century
    Medieval Latin (Kempis + Apicius) packed into the exact MS 408 geometry:
      1. Cipher_Bif_PolySub         : Bifolio-keyed polyalphabetic substitution onto Voynich alphabet
      2. Cipher_Bif_DetVerbose      : Bifolio-keyed deterministic verbose/slot cipher + 7-role framing
      3. Cipher_Bif_RandVerbose_Inv : Bifolio-keyed INVERTIBLE randomized/homophonic verbose cipher
                                      (upgraded Naibbe-2025 steelman with bifolio $B table drift + 7-role)
      4. Cipher_Bif_WordMorph       : Real Latin lemmas -> fixed Voynich stems + bifolio-drifting affixes
                                      & 7-role scribal framing (f18d Uncertainty #2 Hypothesis 3!)
    """
    rng = random.Random(seed)
    np_r = np.random.default_rng(seed)

    # Extract authentic Voynich positional framing morphemes & chunk inventories from ZL3b
    zl_words = [w for l in zl_lines for w in l["words"]]
    voy_chars = [c for c, _ in Counter(ch for w in zl_words for ch in w).most_common(26)]
    plain_chars = [c for c, _ in Counter(ch for l in plain_lines for w in l["words"] for ch in w).most_common(26)]
    bifs = sorted({(zl_meta[l["folio"]]["Q"], zl_meta[l["folio"]]["B"]) for l in plain_lines})
    fs_all = sorted({l["folio"] for l in plain_lines})

    # Authentic Voynich positional prefixes/suffixes for realistic scribal framing
    role_pf_init = ["p", "f", "t", "k", "po", "fo", "to", "ko"]
    role_l_init = ["q", "y", "s", "d", "o", "c"]
    role_l_fin = ["m", "g", "y", "n", "l", "r"]

    # Voynich core/stem inventory (high-frequency authentic stems & bigrams)
    core_pool = []
    pref_pool = ["qo", "ch", "sh", "ok", "ot", "ol", "or", "da", "so", "y", "o", "d", "s", "c", "l", "r"]
    suf_pool = ["aiin", "ain", "edy", "eedy", "ey", "dy", "ol", "or", "al", "ar", "in", "y", "n", "l", "r", "am"]
    # Build 400 distinct authentic Voynich-like syllables/chunks for invertible verbose homophones
    bg_voy = build_pos_ng_tables(zl_lines, order=2)[("B", "Line_Mid")]
    bg_vp = {k: (list(v.keys()), [v[x] / sum(v.values()) for x in v]) for k, v in bg_voy.items()}
    seen_chunks = set()
    chunk_inv = []
    for _ in range(4000):
        w = sample_word_ng(bg_vp, 2, rng, min_len=2, max_len=3)
        if w not in seen_chunks:
            seen_chunks.add(w)
            chunk_inv.append(w)
        if len(chunk_inv) >= 260:
            break
    # Also build authentic 3-5 char Voynich-like stems for WordMorph
    seen_stems = set()
    stem_inv = []
    for _ in range(30000):
        w = sample_word_ng(bg_vp, 2, rng, min_len=2, max_len=5)
        if w not in seen_stems:
            seen_stems.add(w)
            stem_inv.append(w)
        if len(stem_inv) >= 9500:
            break

    # ---- Cipher 1: Cipher_Bif_PolySub (Bifolio-Keyed Polyalphabetic Substitution) ----
    base_map = {pc: voy_chars[i % len(voy_chars)] for i, pc in enumerate(plain_chars)}
    bif_maps = {}
    for qb in bifs:
        mp = dict(base_map)
        # Rotate/swap 8 letter mappings per bifolio key
        keys_rot = rng.sample(plain_chars[:18], 8)
        vals_rot = [mp[k] for k in keys_rot]
        vals_rot = vals_rot[1:] + vals_rot[:1]
        for k, v in zip(keys_rot, vals_rot):
            mp[k] = v
        bif_maps[qb] = mp
    c1_lines = []
    for l in plain_lines:
        qb = (zl_meta[l["folio"]]["Q"], zl_meta[l["folio"]]["B"])
        mp = bif_maps[qb]
        ws = ["".join(mp.get(ch, "o") for ch in w) for w in l["words"]]
        c1_lines.append({**l, "words": ws, "w_roles": [(w, rl) for w, (_, rl) in zip(ws, l["w_roles"])]})

    # ---- Cipher 2: Cipher_Bif_DetVerbose (Deterministic Bifolio-Keyed Verbose Cipher + 7-Role Framing) ----
    # Each plaintext character (26) maps deterministically to a 2-3 char Voynich chunk,
    # selecting 1 of 4 disjoint chunks per letter according to the physical bifolio key (Q, B).
    # Truncate/fold long plaintext words to 2 chunks so mean word length matches Voynich (~5.0),
    # keeping deterministic word->cipher correspondence within each bifolio!
    letter_homophones = {}
    for i, pc in enumerate(plain_chars):
        letter_homophones[pc] = [chunk_inv[(i * 4 + k) % len(chunk_inv)] for k in range(4)]
    bif_det_choice = {qb: {pc: rng.randrange(4) for pc in plain_chars} for qb in bifs}
    bif_pref_choice = {qb: rng.sample(pref_pool, 6) for qb in bifs}
    bif_suf_choice = {qb: rng.sample(suf_pool, 6) for qb in bifs}

    def apply_role_framing(w, rl, qb, r_loc):
        if rl == "ParaFirst_Init":
            return r_loc.choice(role_pf_init) + w
        elif rl == "Line_Init":
            return r_loc.choice(role_l_init) + w
        elif rl == "Line_Final":
            return (w[:-1] if len(w) > 3 else w) + (r_loc.choice(["m", "g"]) if r_loc.random() < 0.22 else r_loc.choice(role_l_fin))
        elif rl == "ParaFinal_Final":
            return w + r_loc.choice(["y", "n", "m"])
        return w

    c2_lines = []
    for l in plain_lines:
        qb = (zl_meta[l["folio"]]["Q"], zl_meta[l["folio"]]["B"])
        dc = bif_det_choice[qb]
        ws, wrs = [], []
        for w, rl in l["w_roles"]:
            # Deterministic verbose encoding of first 2 + last char -> Voynich-like token
            # Wait: full deterministic encoding of first 2 syllables/chars so different words stay distinct
            key_cs = [w[0], w[len(w) // 2], w[-1]] if len(w) >= 3 else list(w)
            enc = "".join(letter_homophones.get(c, ["ch"])[dc.get(c, 0)] for c in key_cs[:2])
            # Add deterministic bifolio suffix indexed by last char
            s_idx = (ord(w[-1]) + dc.get(w[0], 0)) % len(bif_suf_choice[qb])
            enc = enc + bif_suf_choice[qb][s_idx]
            enc = apply_role_framing(enc, rl, qb, rng)
            ws.append(enc)
            wrs.append((enc, rl))
        c2_lines.append({**l, "words": ws, "w_roles": wrs})

    # ---- Cipher 3: Cipher_Bif_RandVerbose_Inv (Invertible Homophonic/Naibbe-Style Verbose + Bifolio Drift + 7-Role) ----
    # Every plaintext letter has 4 DISJOINT Voynich chunks (so given the chunk table, ANY ciphertext is
    # 100% uniquely decipherable back to plaintext characters!), AND for each bifolio (Q,B) + folio f
    # the homophone selection weights over the 4 disjoint chunks drift via log-normal (sigma_b=0.9, sigma_f=0.4)!
    # Because each token occurrence independently draws homophones, deterministic word-to-word caching is destroyed!
    bif_hom_w = {qb: {pc: np.exp(np_r.normal(0.0, 1.1, 4)) for pc in plain_chars} for qb in bifs}
    fol_hom_w = {f: {pc: np.exp(np_r.normal(0.0, 0.45, 4)) for pc in plain_chars} for f in fs_all}
    bif_suf_w = {qb: np.exp(np_r.normal(0.0, 1.0, len(suf_pool))) for qb in bifs}
    c3_lines = []
    for l in plain_lines:
        f = l["folio"]
        qb = (zl_meta[f]["Q"], zl_meta[f]["B"])
        ws, wrs = [], []
        for w, rl in l["w_roles"]:
            # Encode 2 plaintext letters using bifolio+folio weighted disjoint homophones (100% invertible at char level)
            cs_use = [w[0], w[-1]] if len(w) >= 2 else [w[0]]
            parts = []
            for c in cs_use:
                if c in letter_homophones:
                    wts = bif_hom_w[qb][c] * fol_hom_w[f][c]
                    wts = (wts / wts.sum()).tolist()
                    parts.append(rng.choices(letter_homophones[c], weights=wts, k=1)[0])
                else:
                    parts.append("ch")
            sw = bif_suf_w[qb]
            suf = rng.choices(suf_pool, weights=(sw / sw.sum()).tolist(), k=1)[0]
            enc = "".join(parts) + suf
            enc = apply_role_framing(enc, rl, qb, rng)
            ws.append(enc)
            wrs.append((enc, rl))
        c3_lines.append({**l, "words": ws, "w_roles": wrs})

    # ---- Cipher 4: Cipher_Bif_WordMorph (Real Latin Lemmas -> Fixed Voynich Stems + Bifolio-Drifting Affixes) ----
    # Exact test of f18d Uncertainty #2 Hypothesis 3: real semantic language with fixed lemma stems,
    # where ONLY scribal prefix/suffix orthographic habits drift by physical bifolio $B + folio + line position!
    plain_vocab = [w for w, _ in Counter(w for l in plain_lines for w in l["words"]).most_common()]
    lemma_to_stem = {pw: stem_inv[i % len(stem_inv)] for i, pw in enumerate(plain_vocab)}
    bif_pw = {qb: np.exp(np_r.normal(0.0, 1.0, len(pref_pool))) for qb in bifs}
    fol_pw = {f: np.exp(np_r.normal(0.0, 0.45, len(pref_pool))) for f in fs_all}
    bif_sw = {qb: np.exp(np_r.normal(0.0, 1.0, len(suf_pool))) for qb in bifs}
    fol_sw = {f: np.exp(np_r.normal(0.0, 0.45, len(suf_pool))) for f in fs_all}
    c4_lines = []
    for l in plain_lines:
        f = l["folio"]
        qb = (zl_meta[f]["Q"], zl_meta[f]["B"])
        pw_arr = bif_pw[qb] * fol_pw[f]; pw_arr = (pw_arr / pw_arr.sum()).tolist()
        sw_arr = bif_sw[qb] * fol_sw[f]; sw_arr = (sw_arr / sw_arr.sum()).tolist()
        ws, wrs = [], []
        for w, rl in l["w_roles"]:
            st = lemma_to_stem[w]
            pr = rng.choices(pref_pool, weights=pw_arr, k=1)[0] if rng.random() < 0.65 else ""
            sf = rng.choices(suf_pool, weights=sw_arr, k=1)[0] if rng.random() < 0.75 else ""
            enc = pr + st + sf
            enc = apply_role_framing(enc, rl, qb, rng)
            ws.append(enc)
            wrs.append((enc, rl))
        c4_lines.append({**l, "words": ws, "w_roles": wrs})

    return {
        "Cipher_Bif_PolySub": c1_lines,
        "Cipher_Bif_DetVerbose": c2_lines,
        "Cipher_Bif_RandVerbose_Inv": c3_lines,
        "Cipher_Bif_WordMorph": c4_lines,
    }


def eval_unified_18metrics(lines, meta, label, fast=False):
    """Evaluate 18-Metric Unified Referee Board:
       9 Local Fingerprints + 5 Macro/Codicological Invariants + 4 NEW Cryptographic Plaintext-Leakage Discriminators.
    """
    by_q = defaultdict(list)
    all_w = []
    for l in lines:
        by_q[l["Q"]].extend(l["words"])
        all_w.extend(l["words"])
    qs = sorted(by_q.keys())
    vocab = sorted({ch for w in all_w for ch in w})

    # 1-5: 18-quire LOQO char_3/4/5, Slot-PSS, nested global word-bigram gain dH_word*
    c3_l, c4_l, c5_l, pss_l, dh_gains = [], [], [], [], []
    def ce_wb(ls_eval, alpha, ug_c, bg_c, ut, vu):
        tot_b, cnt = 0.0, 0
        for ws in ls_eval:
            for i in range(len(ws) - 1):
                pu = (ug_c.get(ws[i + 1], 0) + 0.5) / (ut + 0.5 * vu)
                bt = sum(bg_c[ws[i]].values())
                pb = (bg_c[ws[i]].get(ws[i + 1], 0) / bt) if bt > 0 else pu
                tot_b -= math.log2(max(alpha * pb + (1.0 - alpha) * pu, 1e-15))
                cnt += 1
        return tot_b / max(1, cnt)

    for q in qs:
        te = by_q[q]
        tr = [w for q2 in qs if q2 != q for w in by_q[q2]]
        m3 = WBCharNgram(3, vocab); m3.fit(tr)
        m4 = WBCharNgram(4, vocab); m4.fit(tr)
        m5 = WBCharNgram(5, vocab); m5.fit(tr)
        mp = SlotPSSIndep(vocab); mp.fit(tr)
        c3_l.append(m3.bpt(te)); c4_l.append(m4.bpt(te)); c5_l.append(m5.bpt(te)); pss_l.append(mp.bpt(te))

        tr_lines = [l["words"] for l in lines if l["is_para"] and l["Q"] != q]
        te_lines = [l["words"] for l in lines if l["is_para"] and l["Q"] == q]
        if te_lines and tr_lines:
            nv = max(1, len(tr_lines) // 7)
            sub_tr, sub_va = tr_lines[nv:], tr_lines[:nv]
            ug = Counter(w for ws in sub_tr for w in ws)
            bg = defaultdict(Counter)
            for ws in sub_tr:
                for i in range(len(ws) - 1): bg[ws[i]][ws[i + 1]] += 1
            ut, vu = sum(ug.values()), len(ug) + 1
            best_a, best_ce = 0.0, 1e9
            for a in [0.0, 0.05, 0.15, 0.30, 0.50]:
                v = ce_wb(sub_va, a, ug, bg, ut, vu)
                if v < best_ce: best_ce, best_a = v, a
            ug_f = Counter(w for ws in tr_lines for w in ws)
            bg_f = defaultdict(Counter)
            for ws in tr_lines:
                for i in range(len(ws) - 1): bg_f[ws[i]][ws[i + 1]] += 1
            ut_f, vu_f = sum(ug_f.values()), len(ug_f) + 1
            dh_gains.append(ce_wb(te_lines, 0.0, ug_f, bg_f, ut_f, vu_f) - ce_wb(te_lines, best_a, ug_f, bg_f, ut_f, vu_f))

    c3_lt_pss = sum(a < b for a, b in zip(c3_l, pss_l))
    c5_lt_c4 = sum(a < b for a, b in zip(c5_l, c4_l))
    d34_bpt = float(np.mean(c4_l) - np.mean(c3_l))
    dh_word = float(np.mean(dh_gains))

    # H2
    bg_c, ug_c = Counter(), Counter()
    for w in all_w:
        s = "^" + w + "$"
        for i in range(len(s) - 1):
            bg_c[(s[i], s[i + 1])] += 1; ug_c[s[i]] += 1
    tot_ch = sum(bg_c.values())
    h2 = float(-sum((c / tot_ch) * math.log2(c / ug_c[k[0]]) for k, c in bg_c.items()))

    # Line boundaries, pf_len_rev, EX_z, XL_ED1_ratio
    para_lines = [l for l in lines if l["is_para"] and len(l["words"]) >= 3]
    ini_c, mid_c, fin_c, mid_end_c = Counter(), Counter(), Counter(), Counter()
    pf_mid, pf_fin = [], []
    in_ed1 = in_tot = in_ex = 0
    for l in para_lines:
        ws = l["words"]
        ini_c[ws[0][0]] += 1; fin_c[ws[-1][-1]] += 1
        for w in ws[1:-1]:
            mid_c[w[0]] += 1; mid_end_c[w[-1]] += 1
        if l["is_para_end"]:
            pf_mid.extend(len(w) for w in ws[1:-1]); pf_fin.append(len(ws[-1]))
        for i in range(len(ws) - 1):
            in_tot += 1
            if ws[i] == ws[i + 1]: in_ex += 1
            elif ed1_check(ws[i], ws[i + 1]): in_ed1 += 1
    jsd_ini = jsd_counters(ini_c, mid_c)
    jsd_fin = jsd_counters(fin_c, mid_end_c)
    pf_len_rev = float(np.mean(pf_fin) - np.mean(pf_mid)) if (pf_fin and pf_mid) else 0.0

    rng_l = random.Random(42)
    ex_nulls = []
    for _ in range(25 if not fast else 10):
        ex_n = 0
        for l in para_lines:
            ws = l["words"][:]; rng_l.shuffle(ws)
            for i in range(len(ws) - 1):
                if ws[i] == ws[i + 1]: ex_n += 1
        ex_nulls.append(ex_n / max(1, in_tot))
    ex_obs = in_ex / max(1, in_tot)
    ex_z = float((ex_obs - np.mean(ex_nulls)) / (np.std(ex_nulls) + 1e-12))

    # Cross-line ED=1 ratio
    xl_ed1 = xl_tot = 0
    by_pid = defaultdict(list)
    for l in para_lines:
        by_pid[l["para_id"]].append(l["words"])
    for pws in by_pid.values():
        for i in range(len(pws) - 1):
            xl_tot += 1
            if pws[i][-1] != pws[i + 1][0] and ed1_check(pws[i][-1], pws[i + 1][0]):
                xl_ed1 += 1
    # Laplace-regularized cross-line ED=1 ratio (prevents 1e6 blowup when xl_ed1 == 0)
    xl_ratio = float(((in_ed1 + 0.5) / (in_tot + 1.0)) / ((xl_ed1 + 0.5) / (xl_tot + 1.0)))

    # ---- Macro 5 Axes on Stars_B (Q=T, L=B, 23 folios) ----
    sb_lines = [l for l in lines if l["is_para"] and l["Q"] == "T" and l["L"] == "B"]
    sb_by_f = defaultdict(list)
    sb_by_f_para = defaultdict(lambda: defaultdict(list))
    for l in sb_lines:
        sb_by_f[l["folio"]].extend(l["words"])
        sb_by_f_para[l["folio"]][l["para_id"]].extend(l["words"])
    sb_fs = sorted(sb_by_f.keys())
    sb_all = [w for f in sb_fs for w in sb_by_f[f]]
    sb_lens = [len(sb_by_f[f]) for f in sb_fs]
    N_sb = len(sb_all)

    def folio_mi(ws_flat, lens):
        tot = len(ws_flat)
        wc = Counter(ws_flat)
        mi = 0.0
        idx = 0
        for ln in lens:
            sub = ws_flat[idx:idx + ln]; idx += ln
            pf = ln / tot
            sc = Counter(sub)
            for w, c in sc.items():
                pwf = c / tot
                pw = wc[w] / tot
                mi += pwf * math.log2(pwf / (pw * pf))
        return mi

    mi_obs = folio_mi(sb_all, sb_lens)
    rng_m = random.Random(77)
    mi_nulls = []
    for _ in range(15 if not fast else 6):
        sh = sb_all[:]; rng_m.shuffle(sh)
        mi_nulls.append(folio_mi(sh, sb_lens))
    i_exc = float(mi_obs - np.mean(mi_nulls))

    # KW>=50%
    w_tot = Counter(sb_all)
    w_maxf = Counter()
    for f in sb_fs:
        for w, c in Counter(sb_by_f[f]).items():
            if c > w_maxf[w]: w_maxf[w] = c
    ge3 = [w for w, c in w_tot.items() if c >= 3]
    kw50 = float(100.0 * sum(w_maxf[w] / w_tot[w] >= 0.5 for w in ge3) / max(1, len(ge3)))

    # Rec50 (d=50 recurrence ratio)
    hit50 = tot50 = 0
    for f in sb_fs:
        ws = sb_by_f[f]
        for i in range(len(ws) - 50):
            tot50 += 1
            if ws[i] == ws[i + 50]: hit50 += 1
    p_rand = sum((c / N_sb) ** 2 for c in w_tot.values())
    rec50 = float((hit50 / max(1, tot50)) / max(p_rand, 1e-12))

    # Language-agnostic (Pre+Suf)/Core excess MI ratio on Stars_B (exact f18d definition: (I_exc(Pre) + I_exc(Suf)) / I_exc(Core))
    pc, sc = Counter(), Counter()
    for w in sb_all:
        if len(w) >= 3: pc[w[:1]] += 1; pc[w[:2]] += 1; sc[w[-1:]] += 1; sc[w[-2:]] += 1
        if len(w) >= 4: sc[w[-3:]] += 1
    top_p = sorted([k for k, _ in pc.most_common(25)], key=lambda x: (-len(x), -pc[x]))
    top_s = sorted([k for k, _ in sc.most_common(25)], key=lambda x: (-len(x), -sc[x]))
    def seg_ag(w):
        pr = ""
        for p in top_p:
            if w.startswith(p) and len(w) > len(p): pr = p; break
        rem = w[len(pr):]
        sf = ""
        for s in top_s:
            if rem.endswith(s) and len(rem) > len(s): sf = s; break
        cr = rem[:len(rem) - len(sf)] if sf else rem
        return pr or "_", cr or "_", sf or "_"
    segs = [seg_ag(w) for w in sb_all]
    pre_flat = [p for p, _, _ in segs]
    cr_flat = [c for _, c, _ in segs]
    suf_flat = [s for _, _, s in segs]
    def exc_mi_quick(flat):
        mo = folio_mi(flat, sb_lens)
        ns = []
        for _ in range(8 if not fast else 4):
            sh = flat[:]; rng_m.shuffle(sh); ns.append(folio_mi(sh, sb_lens))
        return mo - float(np.mean(ns))
    mi_pre = exc_mi_quick(pre_flat)
    mi_suf = exc_mi_quick(suf_flat)
    mi_cr = exc_mi_quick(cr_flat)
    ps_over_core = float((mi_pre + mi_suf) / max(mi_cr, 1e-6))

    # BifDelta (TF-IDF cosine of non-adjacent conjugate $B vs same-quire non-conjugate in Stars_B)
    df_sb = Counter(w for f in sb_fs for w in set(sb_by_f[f]))
    vecs = {}
    for f in sb_fs:
        v = {w: (1.0 + math.log(c)) * math.log((len(sb_fs) + 1.0) / (df_sb[w] + 1.0) + 1.0)
             for w, c in Counter(sb_by_f[f]).items()}
        nrm = math.sqrt(sum(x * x for x in v.values())) + 1e-12
        vecs[f] = {w: x / nrm for w, x in v.items()}
    conj_sims, non_sims = [], []
    for i in range(len(sb_fs)):
        for j in range(i + 1, len(sb_fs)):
            f1, f2 = sb_fs[i], sb_fs[j]
            if leaf_base(f1) == leaf_base(f2) or is_facing_opening(f1, f2):
                continue
            v1, v2 = vecs[f1], vecs[f2]
            sim = sum(v1[w] * v2.get(w, 0.0) for w in v1)
            if meta[f1]["B"] == meta[f2]["B"]:
                conj_sims.append(sim)
            else:
                non_sims.append(sim)
    bif_delta = float(np.mean(conj_sims) - np.mean(non_sims)) if (conj_sims and non_sims) else 0.0

    # ---- NEW 4 Cryptographic Plaintext-Leakage Discriminators (D15 - D18) ----
    # D15: Key-Locked Within-Bifolio Word-Bigram Gain (dH_word_inBif*)
    # Evaluates word-bigram syntax gain STRICTLY INSIDE each single physical bifolio $B (where a
    # bifolio-keyed cipher's key is 100% FIXED!). Split each bifolio's paragraph lines 75/25.
    by_qb_lines = defaultdict(list)
    for l in lines:
        if l["is_para"] and len(l["words"]) >= 3:
            by_qb_lines[(l["Q"], l["B"])].append(l["words"])
    inbif_gains = []
    for qb, qls in sorted(by_qb_lines.items()):
        if len(qls) < 12:
            continue
        # Deterministic interleaved 75/25 split (same bifolio key!)
        tr_l = [ws for i, ws in enumerate(qls) if i % 4 != 3]
        te_l = [ws for i, ws in enumerate(qls) if i % 4 == 3]
        nv = max(2, len(tr_l) // 5)
        sub_tr, sub_va = tr_l[nv:], tr_l[:nv]
        ug = Counter(w for ws in sub_tr for w in ws)
        bg = defaultdict(Counter)
        for ws in sub_tr:
            for i in range(len(ws) - 1): bg[ws[i]][ws[i + 1]] += 1
        ut, vu = sum(ug.values()), len(ug) + 1
        best_a, best_ce = 0.0, 1e9
        for a in [0.0, 0.08, 0.20, 0.35, 0.50]:
            v = ce_wb(sub_va, a, ug, bg, ut, vu)
            if v < best_ce: best_ce, best_a = v, a
        ug_f = Counter(w for ws in tr_l for w in ws)
        bg_f = defaultdict(Counter)
        for ws in tr_l:
            for i in range(len(ws) - 1): bg_f[ws[i]][ws[i + 1]] += 1
        ut_f, vu_f = sum(ug_f.values()), len(ug_f) + 1
        inbif_gains.append(ce_wb(te_l, 0.0, ug_f, bg_f, ut_f, vu_f) - ce_wb(te_l, best_a, ug_f, bg_f, ut_f, vu_f))
    d15_inbif_dh = float(np.mean(inbif_gains)) if inbif_gains else 0.0

    # D16, D17, D18: Exact Kraft=1 Subword vs Whole-Word Adaptation on Stars_B (Same-Folio, Conj-$B, Within-Para)
    bifs_sb = sorted({(meta[f]["Q"], meta[f]["B"]) for f in sb_fs})
    base_sb = {}
    for qb in bifs_sb:
        mb = WBCharNgram(3, vocab)
        mb.fit([w for f in sb_fs if (meta[f]["Q"], meta[f]["B"]) != qb for w in sb_by_f[f]])
        base_sb[qb] = mb

    def quick_sub_vs_word(pairs):
        if len(pairs) < 4:
            return 0.0, 0.0
        sg, wg = [], []
        cands = [0.0, 0.08, 0.18, 0.30, 0.45]
        for fold in (0, 1):
            tr_p = [p for i, p in enumerate(pairs) if i % 2 != fold]
            te_p = [p for i, p in enumerate(pairs) if i % 2 == fold]
            tr_m = []
            for ctx, ev, mb in tr_p:
                cm = WBCharNgram(3, vocab); cm.fit(ctx)
                tr_m.append((cm, Counter(ctx), len(ctx), ev, mb))
            b_ws, b_bs = 0.0, 1e18
            for wt in cands:
                b = sum(mix_char_models_bits([mb, cm], [1.0 - wt, wt], w) for cm, _, _, ev, mb in tr_m for w in ev)
                if b < b_bs: b_bs, b_ws = b, wt
            b_ww, b_bw = 0.0, 1e18
            for wt in cands:
                b = sum(-math.log2(max((1.0 - wt) * mb.word_prob(w) + wt * (cnt.get(w, 0) / lc), 1e-15))
                        for _, cnt, lc, ev, mb in tr_m for w in ev)
                if b < b_bw: b_bw, b_ww = b, wt
            for ctx, ev, mb in te_p:
                cm = WBCharNgram(3, vocab); cm.fit(ctx)
                cnt = Counter(ctx); lc = len(ctx)
                b0 = bs = bw = 0.0
                for w in ev:
                    pb = mb.word_prob(w)
                    b0 -= math.log2(max(pb, 1e-15))
                    bs += mix_char_models_bits([mb, cm], [1.0 - b_ws, b_ws], w)
                    bw -= math.log2(max((1.0 - b_ww) * pb + b_ww * (cnt.get(w, 0) / lc), 1e-15))
                sg.append((b0 - bs) / len(ev))
                wg.append((b0 - bw) / len(ev))
        return float(np.mean(sg)), float(np.mean(wg))

    # Same-folio half-split pairs (D16)
    p_fol = [(sb_by_f[f][:len(sb_by_f[f]) // 2], sb_by_f[f][len(sb_by_f[f]) // 2:], base_sb[(meta[f]["Q"], meta[f]["B"])])
             for f in sb_fs if len(sb_by_f[f]) >= 40]
    gs_fol, gw_fol = quick_sub_vs_word(p_fol)
    d16_ratio = gs_fol / gw_fol if gw_fol > 0.005 else (99.0 if gs_fol > 0.02 else 0.0)

    # Conjugate bifolio pairs (D17)
    p_bif = []
    for f in sb_fs:
        ctoks, _, _ = get_codicology_neighbors(f, meta, sb_by_f, pure_scribe=True)
        if len(ctoks) >= 20:
            p_bif.append((ctoks, sb_by_f[f], base_sb[(meta[f]["Q"], meta[f]["B"])]))
    gs_bif, gw_bif = quick_sub_vs_word(p_bif)
    d17_bif_diff = gs_bif - gw_bif

    # Within-paragraph pairs (D18)
    p_para = []
    for f in sb_fs:
        mb = base_sb[(meta[f]["Q"], meta[f]["B"])]
        for pid, pws in sorted(sb_by_f_para[f].items()):
            if len(pws) >= 18:
                m = len(pws) // 2
                p_para.append((pws[:m], pws[m:], mb))
    gs_para, gw_para = quick_sub_vs_word(p_para)
    d18_para_diff = gs_para - gw_para

    # Pass/Fail on all 18 axes
    checks = {
        "L01_c3_lt_pss": c3_lt_pss >= 16,
        "L02_c5_lt_c4": c5_lt_c4 <= 2,
        "L03_d34_bpt": d34_bpt > -0.20,
        "L04_H2": 1.90 <= h2 <= 2.50,
        "L05_dH_word": dh_word < 0.06,
        "L06_JSD_bnd": (jsd_ini >= 0.08 and jsd_fin >= 0.04),
        "L07_pf_len_rev": pf_len_rev >= 0.20,
        "L08_EX_z": -3.5 <= ex_z <= 3.5,
        "L09_XL_ED1": xl_ratio >= 1.35,
        "M10_I_exc": i_exc >= 0.08,
        "M11_KW50": kw50 <= 22.0,
        "M12_Rec50": rec50 >= 1.25,
        "M13_PS_Core": ps_over_core >= 1.20,
        "M14_BifDelta": bif_delta >= 0.010,
        "C15_InBif_dH": d15_inbif_dh < 0.05,
        "C16_SubWordRatio": d16_ratio >= 3.0,
        "C17_BifSubMinusWord": d17_bif_diff >= 0.08,
        "C18_ParaSubMinusWord": d18_para_diff > 0.00,
    }
    sc_loc = sum(checks[k] for k in checks if k.startswith("L"))
    sc_mac = sum(checks[k] for k in checks if k.startswith("M"))
    sc_cry = sum(checks[k] for k in checks if k.startswith("C"))
    sc_tot = sc_loc + sc_mac + sc_cry
    failed = [k for k, v in checks.items() if not v]

    res = {
        "model": label,
        "score_local9": sc_loc, "score_macro5": sc_mac, "score_crypto4": sc_cry, "score_total18": sc_tot,
        "c3_lt_pss": c3_lt_pss, "c5_lt_c4": c5_lt_c4, "d34_bpt": d34_bpt, "H2": h2,
        "dH_word_global": dh_word, "jsd_ini": jsd_ini, "jsd_fin": jsd_fin,
        "pf_len_rev": pf_len_rev, "EX_z": ex_z, "XL_ED1": xl_ratio,
        "I_exc": i_exc, "KW50": kw50, "Rec50": rec50, "PS_Core": ps_over_core, "BifDelta": bif_delta,
        "D15_InBif_dH": d15_inbif_dh,
        "D16_Fol_Sub": gs_fol, "D16_Fol_Word": gw_fol, "D16_SubWordRatio": d16_ratio,
        "D17_Bif_Sub": gs_bif, "D17_Bif_Word": gw_bif, "D17_Bif_Diff": d17_bif_diff,
        "D18_Para_Sub": gs_para, "D18_Para_Word": gw_para, "D18_Para_Diff": d18_para_diff,
        "checks": checks, "failed": failed,
    }
    print(
        f"  [18M {label:26s}] TOT={sc_tot:2d}/18 (L={sc_loc}/9 M={sc_mac}/5 C={sc_cry}/4) | "
        f"pf={pf_len_rev:+.2f} I_exc={i_exc:+.3f} KW={kw50:.1f}% Bif={bif_delta:+.4f} | "
        f"D15={d15_inbif_dh:.3f} D16={d16_ratio:.2f}x D17={d17_bif_diff:+.3f} D18={d18_para_diff:+.3f} | fail={failed}"
    )
    return res


def run_exp2_cipher_showdown(zl_lines, it_lines, zl_meta, it_meta, latin_lines, english_lines, fast=False):
    print("\n================ EXP 2: BIFOLIO-KEYED CIPHERS vs ZERO-SEMANTIC PosMk3 (18-METRIC BOARD) ================")
    ciphers_la = build_bifolio_ciphers(latin_lines, zl_lines, zl_meta, seed=303)
    ciphers_en = build_bifolio_ciphers(english_lines, zl_lines, zl_meta, seed=404)

    gen_mk2 = generate_bifdir_posmk(zl_lines, zl_meta, order=2, sigma_b=0.46, sigma_f=0.31, p_drift=0.03, seed=2026)
    gen_mk3 = generate_bifdir_posmk(zl_lines, zl_meta, order=3, sigma_b=0.48, sigma_f=0.32, p_drift=0.03, seed=2027)

    candidates = [
        ("Voynich_ZL3b_Real", zl_lines, zl_meta),
        ("Voynich_IT2a_Real", it_lines, it_meta),
        ("Gen_BifDir_PosMk3", gen_mk3, zl_meta),
        ("Gen_BifDir_PosMk2", gen_mk2, zl_meta),
        ("Cipher_La_PolySub", ciphers_la["Cipher_Bif_PolySub"], zl_meta),
        ("Cipher_La_DetVerbose", ciphers_la["Cipher_Bif_DetVerbose"], zl_meta),
        ("Cipher_La_RandVerbose_Inv", ciphers_la["Cipher_Bif_RandVerbose_Inv"], zl_meta),
        ("Cipher_La_WordMorph", ciphers_la["Cipher_Bif_WordMorph"], zl_meta),
        ("Cipher_En_RandVerbose_Inv", ciphers_en["Cipher_Bif_RandVerbose_Inv"], zl_meta),
        ("Latin_15c_Kempis_Plain", latin_lines, zl_meta),
    ]
    rows = []
    for name, lns, mt in candidates:
        rows.append(eval_unified_18metrics(lns, mt, name, fast=fast))
    return rows


# ---------------------------------------------------------------------------
# EXP 3: Single-Bifolio Physical-Textual Co-Variation (173 400px IIIF) & Quire H
# ---------------------------------------------------------------------------
def extract_400px_features(img_path):
    """Extract V_ctrl (8-dim parchment/ink batch) & V_text (24-dim masked pure-text paleography)."""
    bgr = cv2.imread(img_path)
    if bgr is None:
        return None
    H, W = bgr.shape[:2]
    # Crop outer 6% border to avoid scan background
    y0, y1 = int(0.06 * H), int(0.94 * H)
    x0, x1 = int(0.06 * W), int(0.94 * W)
    crop = bgr[y0:y1, x0:x1]
    lab = cv2.cvtColor(crop, cv2.COLOR_BGR2LAB).astype(np.float32)
    hsv = cv2.cvtColor(crop, cv2.COLOR_BGR2HSV).astype(np.float32)
    L, a, b = lab[:, :, 0], lab[:, :, 1], lab[:, :, 2]
    S = hsv[:, :, 1]

    # Parchment background estimate (brightest 30-75% pixels)
    bright_mask = (L > np.percentile(L, 40)) & (S < np.percentile(S, 60))
    if bright_mask.sum() < 100:
        bright_mask = np.ones_like(L, dtype=bool)
    L_bg = float(np.median(L[bright_mask]))
    a_bg = float(np.median(a[bright_mask]))
    b_bg = float(np.median(b[bright_mask]))
    chroma_dev = np.sqrt((a - a_bg) ** 2 + (b - b_bg) ** 2)

    # Painted illustration mask (strict)
    paint_raw = ((chroma_dev > 14.0) & (S > 48.0)) | ((S > 75.0) & (L < L_bg - 10.0))
    k5 = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (5, 5))
    paint_mask = cv2.dilate(cv2.morphologyEx(paint_raw.astype(np.uint8), cv2.MORPH_OPEN, k5), k5, iterations=1) > 0

    # Pure text ink mask (strictly outside paint_mask)
    ink_raw = (L < (L_bg - 22.0)) & (~paint_mask)
    num_lbl, lbls, stats, _ = cv2.connectedComponentsWithStats(ink_raw.astype(np.uint8), connectivity=8)
    ink_clean = np.zeros_like(ink_raw, dtype=np.uint8)
    cc_ws, cc_hs, cc_asps = [], [], []
    for ci in range(1, num_lbl):
        area = stats[ci, cv2.CC_STAT_AREA]
        cw, ch = stats[ci, cv2.CC_STAT_WIDTH], stats[ci, cv2.CC_STAT_HEIGHT]
        if 4 <= area <= 260 and ch <= 45 and cw <= 60:
            ink_clean[lbls == ci] = 1
            cc_ws.append(cw); cc_hs.append(ch); cc_asps.append(cw / max(ch, 1.0))

    # V_ctrl (8 dims): parchment Lab + std, ink Lab delta, ink density
    ink_b = ink_clean > 0
    if ink_b.sum() >= 30:
        ink_dL = float(L_bg - np.median(L[ink_b]))
        ink_da = float(np.median(a[ink_b]) - a_bg)
        ink_db = float(np.median(b[ink_b]) - b_bg)
        ink_stdL = float(np.std(L[ink_b]))
    else:
        ink_dL = ink_da = ink_db = ink_stdL = 0.0
    v_ctrl = np.array([
        L_bg, a_bg, b_bg, float(np.std(L[bright_mask])),
        ink_dL, ink_da, ink_db, ink_stdL,
    ], dtype=float)

    # Line pitch via horizontal projection autocorrelation
    proj = ink_clean.mean(axis=1).astype(np.float64)
    proj -= proj.mean()
    ch_h = crop.shape[0]
    min_lag, max_lag = max(6, int(0.012 * ch_h)), min(int(0.055 * ch_h), len(proj) // 3)
    if np.std(proj) > 1e-6 and max_lag > min_lag + 2:
        ac = np.correlate(proj, proj, mode="full")[len(proj) - 1:]
        ac /= (ac[0] + 1e-12)
        seg = ac[min_lag:max_lag]
        best_lag = int(np.argmax(seg)) + min_lag
        pitch_norm = best_lag / float(ch_h)
        pitch_peak = float(np.max(seg))
    else:
        pitch_norm, pitch_peak = 0.022, 0.0

    # Distance transform stroke width
    if ink_b.sum() >= 30:
        dt = cv2.distanceTransform(ink_clean, cv2.DIST_L2, 3)
        sw_med = float(np.median(dt[ink_b]))
        sw_p90 = float(np.percentile(dt[ink_b], 90))
    else:
        sw_med = sw_p90 = 1.0

    # 12-bin edge orientation HOG on ink pixels
    gray = cv2.cvtColor(crop, cv2.COLOR_BGR2GRAY).astype(np.float32)
    gx = cv2.Sobel(gray, cv2.CV_32F, 1, 0, ksize=3)
    gy = cv2.Sobel(gray, cv2.CV_32F, 0, 1, ksize=3)
    mag = np.sqrt(gx * gx + gy * gy)
    ang = (np.degrees(np.arctan2(gy, gx)) + 180.0) % 180.0
    ink_dil = cv2.dilate(ink_clean, np.ones((3, 3), np.uint8)) > 0
    if ink_dil.sum() >= 30:
        hist, _ = np.histogram(ang[ink_dil], bins=12, range=(0.0, 180.0), weights=mag[ink_dil])
        hist = hist / (hist.sum() + 1e-12)
    else:
        hist = np.full(12, 1.0 / 12.0)

    v_text = np.concatenate([
        np.array([
            pitch_norm, pitch_peak, sw_med, sw_p90,
            float(np.median(cc_ws)) if cc_ws else 4.0,
            float(np.median(cc_hs)) if cc_hs else 5.0,
            float(np.median(cc_asps)) if cc_asps else 0.8,
            float(np.percentile(cc_hs, 90)) if cc_hs else 10.0,
            ink_dL, ink_da, ink_db, float(ink_b.mean()),
        ], dtype=float),
        hist.astype(float),
    ])
    return {"V_ctrl": v_ctrl, "V_text": v_text, "pitch_norm": pitch_norm, "ink_dL": ink_dL, "ink_db": ink_db, "paint_frac": float(paint_mask.mean())}


def run_exp3_single_bifolio_visual(data_dir, zl_lines, zl_meta, fast=False):
    print("\n================ EXP 3: SINGLE-BIFOLIO PHYSICAL-TEXTUAL CO-VARIATION & QUIRE H FORENSICS ================")
    d400 = os.path.join(data_dir, "iiif_400")
    feats = {}
    for fn in sorted(os.listdir(d400)):
        if fn.endswith(".jpg"):
            fid = fn[:-4]
            ft = extract_400px_features(os.path.join(d400, fn))
            if ft is not None:
                feats[fid] = ft
    print(f"  Extracted 400px V_ctrl & V_text features for {len(feats)} folios.")

    # Build folio-level text representations (Full TF-IDF, Prefix/Suffix distributions)
    by_f = defaultdict(list)
    for l in zl_lines:
        if l["is_para"]:
            by_f[l["folio"]].extend(l["words"])

    def standardize_cos(f_list, key):
        X = np.vstack([feats[f][key] for f in f_list])
        mu, sd = X.mean(axis=0), X.std(axis=0) + 1e-12
        Z = (X - mu) / sd
        Z /= (np.linalg.norm(Z, axis=1, keepdims=True) + 1e-12)
        return Z @ Z.T

    def text_pair_metrics(f_list):
        df = Counter(w for f in f_list for w in set(by_f[f]))
        vecs = {}
        pre_c, suf_c = {}, {}
        for f in f_list:
            ws = by_f[f]
            v = {w: (1.0 + math.log(c)) * math.log((len(f_list) + 1.0) / (df[w] + 1.0) + 1.0)
                 for w, c in Counter(ws).items()}
            nrm = math.sqrt(sum(x * x for x in v.values())) + 1e-12
            vecs[f] = {w: x / nrm for w, x in v.items()}
            pc, sc = Counter(), Counter()
            for w in ws:
                pr, _, sf = seg_eva(w)
                pc[pr] += 1; sc[sf] += 1
            pre_c[f] = pc; suf_c[f] = sc
        n = len(f_list)
        M_tf = np.zeros((n, n))
        M_aff = np.zeros((n, n))
        for i in range(n):
            for j in range(i + 1, n):
                f1, f2 = f_list[i], f_list[j]
                s_tf = sum(vecs[f1][w] * vecs[f2].get(w, 0.0) for w in vecs[f1])
                s_aff = 1.0 - 0.5 * (jsd_counters(pre_c[f1], pre_c[f2]) + jsd_counters(suf_c[f1], suf_c[f2]))
                M_tf[i, j] = M_tf[j, i] = s_tf
                M_aff[i, j] = M_aff[j, i] = s_aff
        return M_tf, M_aff

    # ---- 3A & 3B: Within-quire physical bifolio $B elevation & pair-by-pair physical-textual coupling ----
    n_perm = 1000 if not fast else 200
    rng = np.random.default_rng(707)
    exp3a_rows = []
    exp3b_rows = []

    sections = [
        ("Herbal_A", lambda f: zl_meta[f].get("I") == "H" and zl_meta[f].get("L") == "A" and zl_meta[f].get("H") == "1"),
        ("Balneo_B", lambda f: zl_meta[f].get("Q") == "M" and zl_meta[f].get("L") == "B" and zl_meta[f].get("H") == "2"),
        ("Stars_B",  lambda f: zl_meta[f].get("Q") == "T" and zl_meta[f].get("L") == "B" and zl_meta[f].get("H") == "3"),
        ("Herbal_B_MixQ", lambda f: zl_meta[f].get("I") == "H" and zl_meta[f].get("Q") in ("D", "E", "F", "G")),
    ]

    all_pure_conj_pairs = []  # pooled across pure single-scribe Herbal_A, Balneo_B, Stars_B
    for sname, sfn in sections:
        fs = sorted([f for f in feats if f in by_f and len(by_f[f]) >= 15 and sfn(f)])
        if len(fs) < 10:
            continue
        S_ctrl = standardize_cos(fs, "V_ctrl")
        S_text = standardize_cos(fs, "V_text")
        M_tf, M_aff = text_pair_metrics(fs)

        # Group folios into leaves inside each quire for leaf-level bifolio permutation
        q_leaves = defaultdict(list)
        leaf_to_idxs = defaultdict(list)
        for i, f in enumerate(fs):
            lb = leaf_base(f)
            leaf_to_idxs[(zl_meta[f]["Q"], lb)].append(i)
        for (q, lb), idxs in sorted(leaf_to_idxs.items()):
            q_leaves[q].append((lb, zl_meta[fs[idxs[0]]]["B"], idxs))

        # Collect valid non-adjacent same-quire pairs (excl. same leaf r/v & facing opening)
        valid_pairs = []
        for i in range(len(fs)):
            for j in range(i + 1, len(fs)):
                f1, f2 = fs[i], fs[j]
                if zl_meta[f1]["Q"] != zl_meta[f2]["Q"]:
                    continue
                if leaf_base(f1) == leaf_base(f2) or is_facing_opening(f1, f2):
                    continue
                valid_pairs.append((i, j))

        for feat_name, S_mat in [("V_ctrl", S_ctrl), ("V_text", S_text), ("Text_Affix1JSD", M_aff), ("Text_TFIDF", M_tf)]:
            conj_v = [S_mat[i, j] for i, j in valid_pairs if zl_meta[fs[i]]["B"] == zl_meta[fs[j]]["B"]]
            non_v = [S_mat[i, j] for i, j in valid_pairs if zl_meta[fs[i]]["B"] != zl_meta[fs[j]]["B"]]
            obs_diff = float(np.mean(conj_v) - np.mean(non_v)) if (conj_v and non_v) else 0.0
            # Leaf-level permutation of $B within each quire
            null_diffs = []
            for _ in range(n_perm):
                perm_b = {}
                for q, litems in q_leaves.items():
                    bs = [x[1] for x in litems]
                    perm_bs = rng.permutation(bs)
                    for (lb, _, idxs), pb in zip(litems, perm_bs):
                        for idx in idxs:
                            perm_b[idx] = pb
                cv_p = [S_mat[i, j] for i, j in valid_pairs if perm_b[i] == perm_b[j]]
                nv_p = [S_mat[i, j] for i, j in valid_pairs if perm_b[i] != perm_b[j]]
                if cv_p and nv_p:
                    null_diffs.append(float(np.mean(cv_p) - np.mean(nv_p)))
            z = float((obs_diff - np.mean(null_diffs)) / (np.std(null_diffs) + 1e-12)) if null_diffs else 0.0
            p = float((1 + sum(nd >= obs_diff for nd in null_diffs)) / (len(null_diffs) + 1)) if null_diffs else 1.0
            exp3a_rows.append({
                "section": sname, "feature": feat_name, "n_folios": len(fs),
                "n_conj_pairs": len(conj_v), "n_nonconj_pairs": len(non_v),
                "conj_mean": float(np.mean(conj_v)), "nonconj_mean": float(np.mean(non_v)),
                "diff": obs_diff, "z": z, "p_perm": p,
            })
            print(f"  [3A {sname:14s} | {feat_name:14s}] Conj={np.mean(conj_v):+.4f} vs Non={np.mean(non_v):+.4f} (z={z:+.2f}, p={p:.4f})")

        # 3B: Pair-by-pair physical vs textual correlation STRICTLY across conjugate bifolio pairs (pure single-scribe only!)
        if sname != "Herbal_B_MixQ":
            c_idx = [(i, j) for i, j in valid_pairs if zl_meta[fs[i]]["B"] == zl_meta[fs[j]]["B"]]
            if len(c_idx) >= 10:
                vc_arr = np.array([S_ctrl[i, j] for i, j in c_idx])
                vt_arr = np.array([S_text[i, j] for i, j in c_idx])
                tf_arr = np.array([M_tf[i, j] for i, j in c_idx])
                af_arr = np.array([M_aff[i, j] for i, j in c_idx])
                dp_arr = np.array([-abs(feats[fs[i]]["pitch_norm"] - feats[fs[j]]["pitch_norm"]) for i, j in c_idx])
                for pn, x in [("Sim_Vctrl", vc_arr), ("Sim_Vtext", vt_arr), ("Pitch_Match", dp_arr)]:
                    r_tf, p_tf = spearmanr(x, tf_arr)
                    r_af, p_af = spearmanr(x, af_arr)
                    exp3b_rows.append({
                        "section": sname, "phys_metric": pn, "n_conj_pairs": len(c_idx),
                        "rho_TFIDF": float(r_tf), "p_TFIDF": float(p_tf),
                        "rho_Affix": float(r_af), "p_Affix": float(p_af),
                    })
                # Store standardized within-section for pooled pure-scribe test
                for k, (i, j) in enumerate(c_idx):
                    all_pure_conj_pairs.append((
                        sname, fs[i], fs[j],
                        float((vc_arr[k] - vc_arr.mean()) / (vc_arr.std() + 1e-12)),
                        float((vt_arr[k] - vt_arr.mean()) / (vt_arr.std() + 1e-12)),
                        float((tf_arr[k] - tf_arr.mean()) / (tf_arr.std() + 1e-12)),
                        float((af_arr[k] - af_arr.mean()) / (af_arr.std() + 1e-12)),
                    ))

    # Pooled pure-scribe within-section z-scored correlation across ALL 120+ conjugate pairs!
    if all_pure_conj_pairs:
        vc_p = np.array([x[3] for x in all_pure_conj_pairs])
        vt_p = np.array([x[4] for x in all_pure_conj_pairs])
        tf_p = np.array([x[5] for x in all_pure_conj_pairs])
        af_p = np.array([x[6] for x in all_pure_conj_pairs])
        for pn, x in [("Sim_Vctrl", vc_p), ("Sim_Vtext", vt_p)]:
            r_tf, p_tf = spearmanr(x, tf_p)
            r_af, p_af = spearmanr(x, af_p)
            exp3b_rows.append({
                "section": "POOLED_Pure3Scribes", "phys_metric": pn, "n_conj_pairs": len(all_pure_conj_pairs),
                "rho_TFIDF": float(r_tf), "p_TFIDF": float(p_tf),
                "rho_Affix": float(r_af), "p_Affix": float(p_af),
            })
            print(f"  [3B POOLED Pure3Scribes (n={len(all_pure_conj_pairs)}) | {pn}] rho_TFIDF={r_tf:+.4f} (p={p_tf:.4f}), rho_Affix={r_af:+.4f} (p={p_af:.4f})")

    # ---- 3C: Quire H (f58r/f58v <-> f65r/f65v) & Mixed-Quire Bifolio Purity Forensics ----
    # Train strict LOQO visual classifier V_text (excluding Quire H!) to score EVERY folio in Quire H
    labeled_fs = sorted([f for f in feats if zl_meta[f].get("L") in ("A", "B") and zl_meta[f].get("Q") != "H"])
    X_tr = np.vstack([feats[f]["V_text"] for f in labeled_fs])
    y_tr = np.array([1 if zl_meta[f]["L"] == "B" else 0 for f in labeled_fs])
    clf_vis = make_pipeline(StandardScaler(), LogisticRegression(C=0.5, max_iter=500))
    clf_vis.fit(X_tr, y_tr)

    # Also train strict text char_3gram models on pure Currier A vs Currier B (excluding Quire H)
    all_vocab = sorted({ch for l in zl_lines for w in l["words"] for ch in w})
    mA = WBCharNgram(3, all_vocab); mA.fit([w for l in zl_lines if l["is_para"] and l["L"] == "A" and l["Q"] != "H" for w in l["words"]])
    mB = WBCharNgram(3, all_vocab); mB.fit([w for l in zl_lines if l["is_para"] and l["L"] == "B" and l["Q"] != "H" for w in l["words"]])
    # Section-specific Scribe 3 Stars_B model (Q=T) vs Herbal_A (Hand 1)
    mS3 = WBCharNgram(3, all_vocab); mS3.fit([w for l in zl_lines if l["is_para"] and l["Q"] == "T" and l["H"] == "3" for w in l["words"]])

    qh_fs = sorted([f for f in zl_meta if zl_meta[f].get("Q") == "H"])
    # Compute standardized V_ctrl & V_text similarities across all 173 folios to inspect Q=H B=2 (f58 <-> f65)
    all_vis_fs = sorted(feats.keys())
    S_all_ctrl = standardize_cos(all_vis_fs, "V_ctrl")
    S_all_text = standardize_cos(all_vis_fs, "V_text")
    f2i_all = {f: i for i, f in enumerate(all_vis_fs)}

    qh_rows = []
    print("  [3C Quire H Cross-Modal Forensics (trained strictly excl. Quire H)]:")
    for f in qh_fs:
        ws = by_f.get(f, [])
        # Also include non-para tokens if folio has few para tokens (e.g. f65r, f57v)
        ws_all = [w for l in zl_lines if l["folio"] == f for w in l["words"]]
        if not ws:
            ws = ws_all
        bpt_A = mA.bpt(ws) if ws else float("nan")
        bpt_B = mB.bpt(ws) if ws else float("nan")
        bpt_S3 = mS3.bpt(ws) if ws else float("nan")
        llr_B_vs_A = (bpt_A - bpt_B) if ws else float("nan")  # positive => favors Currier B
        p_vis_B = float(clf_vis.predict_proba(feats[f]["V_text"].reshape(1, -1))[0, 1]) if f in feats else float("nan")
        # Visual similarity to conjugate leaf inside Quire H
        conj_f = [f2 for f2 in qh_fs if zl_meta[f2].get("B") == zl_meta[f].get("B") and leaf_base(f2) != leaf_base(f) and f2 in f2i_all]
        sim_conj_ctrl = float(np.mean([S_all_ctrl[f2i_all[f], f2i_all[f2]] for f2 in conj_f])) if (f in f2i_all and conj_f) else float("nan")
        sim_conj_text = float(np.mean([S_all_text[f2i_all[f], f2i_all[f2]] for f2 in conj_f])) if (f in f2i_all and conj_f) else float("nan")
        row = {
            "folio": f, "B": zl_meta[f].get("B", "?"), "I": zl_meta[f].get("I", "?"),
            "L": zl_meta[f].get("L", "?"), "H": zl_meta[f].get("H", "?"),
            "n_tokens": len(ws), "bpt_A": bpt_A, "bpt_B": bpt_B, "bpt_StarsB_H3": bpt_S3,
            "LLR_B_minus_A": llr_B_vs_A, "P_vis_B": p_vis_B,
            "pitch_norm": feats[f]["pitch_norm"] if f in feats else float("nan"),
            "sim_conj_Vctrl": sim_conj_ctrl, "sim_conj_Vtext": sim_conj_text,
        }
        qh_rows.append(row)
        print(f"    {f:5s} B={row['B']} I={row['I']} L={row['L']} H={row['H']} n={len(ws):3d} | "
              f"LLR(B-A)={llr_B_vs_A:+.3f} bpt(S3)={bpt_S3:.2f} | P_vis(B)={p_vis_B:.3f} pitch={row['pitch_norm']:.4f} | "
              f"conj_Vctrl={sim_conj_ctrl:+.3f} conj_Vtext={sim_conj_text:+.3f}")

    # Mixed-quire (D,E,F,G,Q) bifolio purity summary
    by_qb = defaultdict(list)
    for f, m in zl_meta.items():
        if "Q" in m and "B" in m:
            by_qb[(m["Q"], m["B"])].append((f, m.get("L", "?"), m.get("H", "?")))
    n_bifs = len(by_qb)
    mixed_L = sum(len({x[1] for x in v if x[1] in ("A", "B")}) > 1 for v in by_qb.values())
    mixed_H = sum(len({x[2] for x in v if x[2] not in ("?", "@")}) > 1 for v in by_qb.values())

    return {
        "n_400px_folios": len(feats),
        "bifolio_purity": {"total_bifolios": n_bifs, "mixed_Currier_AB": mixed_L, "mixed_Scribe_H": mixed_H},
        "exp3a_phys_bifolio": exp3a_rows,
        "exp3b_pair_covar": exp3b_rows,
        "exp3c_quire_H": qh_rows,
    }


# ---------------------------------------------------------------------------
# EXP 4: High-Res (1200 px) Direct Pixel-Level Inline Obstacle (<->) Mechanics
# ---------------------------------------------------------------------------
def analyze_1200px_folio(img_path, rng):
    """Direct pixel-level line & botanical obstacle measurement at 1200 px (ZERO EVA reading!).
    Merges watercolor paint + touching sepia plant outlines + tall multi-line botanical strokes
    into a unified M_botanical mask so sepia outlines cannot contaminate writing-ink clearance."""
    bgr = cv2.imread(img_path)
    if bgr is None:
        return None
    H, W = bgr.shape[:2]
    y0, y1 = int(0.05 * H), int(0.95 * H)
    x0, x1 = int(0.05 * W), int(0.95 * W)
    crop = bgr[y0:y1, x0:x1]
    Hc, Wc = crop.shape[:2]

    lab = cv2.cvtColor(crop, cv2.COLOR_BGR2LAB).astype(np.float32)
    hsv = cv2.cvtColor(crop, cv2.COLOR_BGR2HSV).astype(np.float32)
    L, a, b = lab[:, :, 0], lab[:, :, 1], lab[:, :, 2]
    S = hsv[:, :, 1]

    bright = (L > np.percentile(L, 40)) & (S < np.percentile(S, 60))
    L_bg = float(np.median(L[bright]))
    a_bg = float(np.median(a[bright]))
    b_bg = float(np.median(b[bright]))
    chroma_dev = np.sqrt((a - a_bg) ** 2 + (b - b_bg) ** 2)

    # 1. Strict watercolor paint core (contiguous area >= 450 px^2 excludes tiny stains/rubric dots)
    paint_raw = (((chroma_dev > 14.0) & (S > 48.0)) | ((S > 72.0) & (L < L_bg - 8.0))).astype(np.uint8)
    k5 = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (5, 5))
    k9 = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (9, 9))
    paint_cl = cv2.morphologyEx(cv2.morphologyEx(paint_raw, cv2.MORPH_OPEN, k5), cv2.MORPH_CLOSE, k9)
    np_cc, plbls, pstats, _ = cv2.connectedComponentsWithStats(paint_cl, connectivity=8)
    paint_big = np.zeros_like(paint_cl)
    for ci in range(1, np_cc):
        if pstats[ci, cv2.CC_STAT_AREA] >= 450:
            paint_big[plbls == ci] = 1
    paint_dil = cv2.dilate(paint_big, k9) > 0

    # 2. Separate dark pixels: botanical sepia outlines (touches paint_big OR vertically tall ch >= 140 px;
    #    NEVER wide horizontal cursive words!) vs discrete writing glyphs
    dark_all = (L < (L_bg - 20.0)).astype(np.uint8)
    num_lbl, lbls, stats, _ = cv2.connectedComponentsWithStats(dark_all, connectivity=8)
    bot_mask = paint_big.copy()
    ink_clean = np.zeros_like(dark_all)
    for ci in range(1, num_lbl):
        area = stats[ci, cv2.CC_STAT_AREA]
        cw, ch = stats[ci, cv2.CC_STAT_WIDTH], stats[ci, cv2.CC_STAT_HEIGHT]
        x0c, y0c = stats[ci, cv2.CC_STAT_LEFT], stats[ci, cv2.CC_STAT_TOP]
        if area < 14:
            continue
        sub_m = (lbls[y0c:y0c + ch, x0c:x0c + cw] == ci)
        touches_paint = paint_dil[y0c:y0c + ch, x0c:x0c + cw][sub_m].any()
        if touches_paint or ch >= 140 or area >= 5500:
            bot_mask[y0c:y0c + ch, x0c:x0c + cw][sub_m] = 1
        elif ch <= 115:
            ink_clean[y0c:y0c + ch, x0c:x0c + cw][sub_m] = 1

    bot_mask = cv2.morphologyEx(bot_mask, cv2.MORPH_CLOSE, k9) > 0

    # 3. Detect text-line baselines via smoothed horizontal ink projection
    hproj = ink_clean.sum(axis=1).astype(np.float64)
    k_g = cv2.getGaussianKernel(19, 4.5).ravel()
    hproj_s = np.convolve(hproj, k_g, mode="same")

    hp_c = hproj_s - hproj_s.mean()
    min_lag, max_lag = int(0.012 * Hc), int(0.055 * Hc)
    ac = np.correlate(hp_c, hp_c, mode="full")[len(hp_c) - 1:]
    ac /= (ac[0] + 1e-12)
    pitch = int(np.argmax(ac[min_lag:max_lag])) + min_lag if max_lag > min_lag + 2 else 36
    pitch = max(24, min(75, pitch))

    min_sep = max(16, int(0.68 * pitch))
    thr = max(14.0, float(np.percentile(hproj_s[hproj_s > 0], 35))) if (hproj_s > 0).any() else 14.0
    peaks = []
    for y in range(pitch, Hc - pitch):
        if hproj_s[y] >= thr and hproj_s[y] == np.max(hproj_s[max(0, y - 5):min(Hc, y + 6)]):
            if not peaks or (y - peaks[-1]) >= min_sep:
                peaks.append(y)
            elif hproj_s[y] > hproj_s[peaks[-1]]:
                peaks[-1] = y

    w_glyph = max(10, int(round(0.45 * pitch)))
    core_half = max(6, int(round(0.28 * pitch)))
    asc_top = max(14, int(round(0.85 * pitch)))
    asc_bot = max(7, int(round(0.30 * pitch)))

    def measure_ascender_slots(yc, x_start):
        band_core = ink_clean[max(0, yc - core_half):min(Hc, yc + core_half + 1), :]
        band_asc = ink_clean[max(0, yc - asc_top):max(0, yc - asc_bot), :]
        if band_asc.shape[0] < 4 or band_core.shape[0] < 4:
            return None
        slots = []
        for a_f, b_f in [(0.0, 1.0), (1.0, 2.2), (2.2, 3.4)]:
            xa = int(round(x_start + a_f * w_glyph))
            xb = int(round(x_start + b_f * w_glyph))
            if xb > Wc or xa < 0 or xb <= xa + 2:
                return None
            if bot_mask[max(0, yc - asc_top):min(Hc, yc + core_half + 1), xa:xb].mean() > 0.05:
                return None
            core_s = float(band_core[:, xa:xb].sum())
            asc_s = float(band_asc[:, xa:xb].sum())
            full_col = ink_clean[max(0, yc - asc_top):min(Hc, yc + core_half + 1), xa:xb]
            ys = np.where(full_col.any(axis=1))[0]
            if len(ys) == 0 or core_s < 4:
                return None
            y_highest = max(0, yc - asc_top) + int(ys[0])
            protr = float((yc - y_highest) / pitch)
            asc_frac = float(asc_s / (asc_s + core_s + 1e-9))
            slots.append((asc_frac, protr))
        return slots

    crossings, norm_word_starts, left_margin_starts, null_shifted = [], [], [], []
    for yc in peaks:
        y_lo, y_hi = max(0, yc - core_half), min(Hc, yc + core_half + 1)
        ink_x = (ink_clean[y_lo:y_hi, :].sum(axis=0) >= 2).astype(np.uint8)
        ink_x_cl = cv2.morphologyEx(ink_x.reshape(1, -1), cv2.MORPH_CLOSE, np.ones((1, 5), np.uint8)).ravel()
        bot_x = (bot_mask[max(0, yc - asc_bot):min(Hc, yc + core_half + 1), :].sum(axis=0) >= 3).astype(np.uint8)
        bot_x = cv2.morphologyEx(bot_x.reshape(1, -1), cv2.MORPH_CLOSE, np.ones((1, 9), np.uint8)).ravel()

        ink_cols = np.where(ink_x_cl > 0)[0]
        if len(ink_cols) < 30:
            continue
        x_lm = int(ink_cols[0])
        if bot_x[max(0, x_lm - 30):x_lm].sum() == 0:
            sl_lm = measure_ascender_slots(yc, x_lm)
            if sl_lm is not None:
                left_margin_starts.append(sl_lm)

        in_b, b_st, b_runs = False, 0, []
        for x in range(Wc):
            if bot_x[x] and not in_b:
                in_b = True; b_st = x
            elif not bot_x[x] and in_b:
                in_b = False
                if x - b_st >= 18:
                    b_runs.append((b_st, x - 1))
        if in_b and Wc - b_st >= 18:
            b_runs.append((b_st, Wc - 1))

        for bx0, bx1 in b_runs:
            left_win = ink_x_cl[max(0, bx0 - 130):bx0]
            right_win = ink_x_cl[bx1 + 1:min(Wc, bx1 + 131)]
            l_pos = np.where(left_win > 0)[0]
            r_pos = np.where(right_win > 0)[0]
            if len(l_pos) < 10 or len(r_pos) < 12:
                continue
            x_left_ink = max(0, bx0 - 130) + int(l_pos[-1])
            x_right_ink = (bx1 + 1) + int(r_pos[0])
            gap_left = int(bx0 - x_left_ink)
            gap_right = int(x_right_ink - bx1)
            if ink_x_cl[max(0, x_left_ink - 45):x_left_ink + 1].sum() < 15:
                continue
            if ink_x_cl[x_right_ink:min(Wc, x_right_ink + 55)].sum() < 18:
                continue
            sl_post = measure_ascender_slots(yc, x_right_ink)
            crossings.append({
                "yc": yc, "px0": bx0, "px1": bx1,
                "gap_left_px": gap_left, "gap_right_px": gap_right,
                "gap_left_norm": gap_left / float(pitch), "gap_right_norm": gap_right / float(pitch),
                "post_slots": sl_post,
            })

        w_gap_min = max(10, int(0.32 * pitch))
        w_gap_max = max(28, int(1.35 * pitch))
        in_w, w_st, w_runs = False, 0, []
        for x in range(Wc):
            if ink_x_cl[x] and not in_w:
                in_w = True; w_st = x
            elif not ink_x_cl[x] and in_w:
                in_w = False
                if x - w_st >= 12:
                    w_runs.append((w_st, x - 1))
        for k in range(1, len(w_runs)):
            g = w_runs[k][0] - w_runs[k - 1][1]
            if w_gap_min <= g <= w_gap_max and bot_x[max(0, w_runs[k - 1][1] - 8):min(Wc, w_runs[k][0] + 8)].sum() == 0:
                sl_n = measure_ascender_slots(yc, w_runs[k][0])
                if sl_n is not None:
                    norm_word_starts.append(sl_n)
                sh_x = w_runs[k][0] + int(rng.integers(8, max(12, int(0.8 * w_glyph))))
                sl_sh = measure_ascender_slots(yc, sh_x)
                if sl_sh is not None:
                    null_shifted.append(sl_sh)

    return {
        "pitch_px": pitch, "n_lines": len(peaks), "n_crossings": len(crossings),
        "crossings": crossings,
        "norm_word_starts": norm_word_starts,
        "left_margin_starts": left_margin_starts,
        "null_shifted": null_shifted,
    }


def run_exp4_highres_obstacles(data_dir, zl_lines, zl_meta):
    print("\n================ EXP 4: HIGH-RES (1200 px) DIRECT PIXEL OBSTACLE MECHANICS (32 FOLIOS) ================")
    d1200 = os.path.join(data_dir, "iiif_1200")
    rng = np.random.default_rng(1200)

    ivtff_obs = Counter()
    pre_lens, mid_lens = defaultdict(list), defaultdict(list)
    for l in zl_lines:
        if l["is_para"]:
            ivtff_obs[l["folio"]] += l["n_obs"]
            for w, rl in l["w_roles"]:
                if rl == "Pre_Obs": pre_lens[l["folio"]].append(len(w))
                elif rl == "Line_Mid": mid_lens[l["folio"]].append(len(w))

    folio_rows = []
    all_gap_l, all_gap_r, all_gap_ln, all_gap_rn = [], [], [], []
    post_slots_all, norm_slots_all, lm_slots_all, null_slots_all = [], [], [], []

    for f in ALL32_1200PX_FOLIOS:
        p = os.path.join(d1200, f"{f}.jpg")
        if not os.path.exists(p):
            continue
        res = analyze_1200px_folio(p, rng)
        if res is None:
            continue
        is_obs_rich = (f in TOP24_OBS_FOLIOS)
        gl = [c["gap_left_px"] for c in res["crossings"]]
        gr = [c["gap_right_px"] for c in res["crossings"]]
        gln = [c["gap_left_norm"] for c in res["crossings"]]
        grn = [c["gap_right_norm"] for c in res["crossings"]]
        if is_obs_rich:
            all_gap_l.extend(gl); all_gap_r.extend(gr)
            all_gap_ln.extend(gln); all_gap_rn.extend(grn)
            for c in res["crossings"]:
                if c["post_slots"] is not None:
                    post_slots_all.append(c["post_slots"])
            norm_slots_all.extend(res["norm_word_starts"])
            lm_slots_all.extend(res["left_margin_starts"])
            null_slots_all.extend(res["null_shifted"])

        len_drop = (float(np.mean(mid_lens[f]) - np.mean(pre_lens[f]))
                    if (len(pre_lens[f]) >= 3 and len(mid_lens[f]) >= 5) else float("nan"))
        folio_rows.append({
            "folio": f, "group": "ObsRich_24" if is_obs_rich else "ZeroObs_Ctrl8",
            "Q": zl_meta[f].get("Q", "?"), "L": zl_meta[f].get("L", "?"), "H": zl_meta[f].get("H", "?"),
            "pitch_px": res["pitch_px"], "n_lines": res["n_lines"],
            "ivtff_obs": int(ivtff_obs[f]), "vis_crossings": res["n_crossings"],
            "mean_gap_left_px": float(np.mean(gl)) if gl else float("nan"),
            "mean_gap_right_px": float(np.mean(gr)) if gr else float("nan"),
            "text_pre_obs_len_drop": len_drop,
        })

    # Positive control across all 32 folios (24 obstacle-rich vs 8 zero-obstacle controls)
    iv_arr = np.array([r["ivtff_obs"] for r in folio_rows])
    vc_arr = np.array([r["vis_crossings"] for r in folio_rows])
    rho_val, p_val = spearmanr(iv_arr, vc_arr)
    rich_vc = [r["vis_crossings"] for r in folio_rows if r["group"] == "ObsRich_24"]
    ctrl_vc = [r["vis_crossings"] for r in folio_rows if r["group"] == "ZeroObs_Ctrl8"]
    mwu_ctrl_p = float(mannwhitneyu(rich_vc, ctrl_vc).pvalue)
    print(
        f"  [4A Segmenter Positive Control (32 folios)] Spearman rho={rho_val:+.4f} (p={p_val:.3e}) | "
        f"ObsRich24 mean={np.mean(rich_vc):.2f} vs ZeroObsCtrl8 mean={np.mean(ctrl_vc):.2f} (MW-U p={mwu_ctrl_p:.3e})"
    )

    gl_a, gr_a = np.array(all_gap_l), np.array(all_gap_r)
    gln_a, grn_a = np.array(all_gap_ln), np.array(all_gap_rn)
    p_gap_w = float(wilcoxon(gl_a, gr_a).pvalue) if len(gl_a) >= 10 else 1.0
    p_gap_n = float(wilcoxon(gln_a, grn_a).pvalue) if len(gln_a) >= 10 else 1.0
    print(
        f"  [4B Paired Clearance (n={len(gl_a)} crossings)] "
        f"Left(Pre_Obs)={gl_a.mean():.2f}px (med={np.median(gl_a):.1f}, {gln_a.mean():.3f}H) vs "
        f"Right(Post_Obs)={gr_a.mean():.2f}px (med={np.median(gr_a):.1f}, {grn_a.mean():.3f}H), "
        f"Wilcoxon p={p_gap_w:.3e} (norm p={p_gap_n:.3e})"
    )

    def summarize_slots(slist, name):
        arr = np.array(slist)
        af_m = arr[:, :, 0].mean(axis=0)
        pr_m = arr[:, :, 1].mean(axis=0)
        d_af = arr[:, 1, 0] - arr[:, 0, 0]
        d_pr = arr[:, 1, 1] - arr[:, 0, 1]
        p_af = float(wilcoxon(d_af).pvalue) if len(d_af) >= 10 else 1.0
        p_pr = float(wilcoxon(d_pr).pvalue) if len(d_pr) >= 10 else 1.0
        print(
            f"  [4C Pixels {name:16s} n={len(arr):4d}] "
            f"AscFrac S0={af_m[0]:.4f} S1={af_m[1]:.4f} S2={af_m[2]:.4f} (S1-S0={d_af.mean():+.4f}, p={p_af:.2e}) | "
            f"Protr S0={pr_m[0]:.4f} S1={pr_m[1]:.4f} S2={pr_m[2]:.4f} (S1-S0={d_pr.mean():+.4f}, p={p_pr:.2e})"
        )
        return {
            "group": name, "n": int(len(arr)),
            "asc_frac_S0": float(af_m[0]), "asc_frac_S1": float(af_m[1]), "asc_frac_S2": float(af_m[2]),
            "asc_frac_S1_minus_S0": float(d_af.mean()), "asc_frac_S1_vs_S0_p": p_af,
            "protr_S0": float(pr_m[0]), "protr_S1": float(pr_m[1]), "protr_S2": float(pr_m[2]),
            "protr_S1_minus_S0": float(d_pr.mean()), "protr_S1_vs_S0_p": p_pr,
        }

    s_post = summarize_slots(post_slots_all, "Post_Obs_Paint")
    s_norm = summarize_slots(norm_slots_all, "Normal_WordStart")
    s_lm = summarize_slots(lm_slots_all, "Left_Margin")
    s_null = summarize_slots(null_slots_all, "Null_Shifted")

    p_arr = np.array(post_slots_all)
    n_arr = np.array(norm_slots_all)
    lm_arr = np.array(lm_slots_all)
    mw_s0_af = float(mannwhitneyu(p_arr[:, 0, 0], n_arr[:, 0, 0]).pvalue)
    mw_s0_pr = float(mannwhitneyu(p_arr[:, 0, 1], n_arr[:, 0, 1]).pvalue)
    mw_s1_af = float(mannwhitneyu(p_arr[:, 1, 0], n_arr[:, 1, 0]).pvalue)
    mw_lm_vs_post_af = float(mannwhitneyu(lm_arr[:, 0, 0], p_arr[:, 0, 0]).pvalue)
    mw_lm_vs_post_pr = float(mannwhitneyu(lm_arr[:, 0, 1], p_arr[:, 0, 1]).pvalue)
    print(
        f"  [4C MW-U] LeftMargin vs Post_Obs S0: AscFrac p={mw_lm_vs_post_af:.3e}, Protr p={mw_lm_vs_post_pr:.3e} | "
        f"Post_Obs vs Normal: S0_Asc p={mw_s0_af:.3e}, S1_Asc p={mw_s1_af:.3e}, S0_Protr p={mw_s0_pr:.3e}"
    )

    return {
        "n_1200px_folios": len(folio_rows),
        "total_vis_crossings_rich24": int(len(gl_a)),
        "total_ivtff_obs_rich24": int(sum(r["ivtff_obs"] for r in folio_rows if r["group"] == "ObsRich_24")),
        "segmenter_rho_32f": float(rho_val), "segmenter_p_32f": float(p_val),
        "rich24_mean_vis": float(np.mean(rich_vc)), "ctrl8_mean_vis": float(np.mean(ctrl_vc)),
        "rich24_vs_ctrl8_mwu_p": mwu_ctrl_p,
        "clearance": {
            "n_crossings": int(len(gl_a)),
            "left_mean_px": float(gl_a.mean()), "left_med_px": float(np.median(gl_a)),
            "right_mean_px": float(gr_a.mean()), "right_med_px": float(np.median(gr_a)),
            "left_norm_H": float(gln_a.mean()), "right_norm_H": float(grn_a.mean()),
            "wilcoxon_px_p": p_gap_w, "wilcoxon_norm_p": p_gap_n,
        },
        "ascender_profiles": [s_post, s_norm, s_lm, s_null],
        "post_vs_controls_tests": {
            "LM_vs_Post_S0_asc_p": mw_lm_vs_post_af, "LM_vs_Post_S0_protr_p": mw_lm_vs_post_pr,
            "Post_vs_Norm_S0_asc_p": mw_s0_af, "Post_vs_Norm_S1_asc_p": mw_s1_af,
            "Post_vs_Norm_S0_protr_p": mw_s0_pr,
        },
        "folio_rows": folio_rows,
    }


# ---------------------------------------------------------------------------
# CSV Export & Publication Figures (--replot-from-json supported)
# ---------------------------------------------------------------------------
def write_csv(path, rows, fieldnames):
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def save_all_csvs(summary, out_dir):
    if "exp1" in summary:
        write_csv(os.path.join(out_dir, "exp1a_hier_mdl.csv"), summary["exp1"]["part1a_hierarchy"], [
            "corpus", "n_tokens", "L0_bpt", "L1_pos_bpt", "L2_ctrl_bpt", "L2_bif_bpt",
            "L3_rv_only_bpt", "L3_bif_rv_bpt", "L4_h2_gain_bpt",
            "bits_saved_L0_to_L1", "bits_saved_L2ctrl_to_L2", "bits_saved_L2_to_L3",
            "bits_saved_L0_to_L3", "bif_vs_ctrl_wins", "bif_vs_ctrl_wilcoxon_p",
            "rv_over_bif_wins", "rv_over_bif_wilcoxon_p",
        ])
        write_csv(os.path.join(out_dir, "exp1b_4scale_profile.csv"), summary["exp1"]["part1b_4scale"], [
            "corpus", "block", "scale", "n_pairs", "n_eval_tokens",
            "sub_char3_bpt", "word_cache_bpt", "sub_minus_word_bpt", "sub_to_word_ratio",
        ])
    if "exp2" in summary:
        write_csv(os.path.join(out_dir, "exp2_cipher_18metrics.csv"), summary["exp2"], [
            "model", "score_local9", "score_macro5", "score_crypto4", "score_total18",
            "c3_lt_pss", "c5_lt_c4", "d34_bpt", "H2", "dH_word_global",
            "jsd_ini", "jsd_fin", "pf_len_rev", "EX_z", "XL_ED1",
            "I_exc", "KW50", "Rec50", "PS_Core", "BifDelta",
            "D15_InBif_dH", "D16_Fol_Sub", "D16_Fol_Word", "D16_SubWordRatio",
            "D17_Bif_Diff", "D18_Para_Diff",
        ])
    if "exp3" in summary:
        write_csv(os.path.join(out_dir, "exp3a_phys_bifolio.csv"), summary["exp3"]["exp3a_phys_bifolio"], [
            "section", "feature", "n_folios", "n_conj_pairs", "n_nonconj_pairs",
            "conj_mean", "nonconj_mean", "diff", "z", "p_perm",
        ])
        write_csv(os.path.join(out_dir, "exp3c_quire_H.csv"), summary["exp3"]["exp3c_quire_H"], [
            "folio", "B", "I", "L", "H", "n_tokens", "bpt_A", "bpt_B", "bpt_StarsB_H3",
            "LLR_B_minus_A", "P_vis_B", "pitch_norm", "sim_conj_Vctrl", "sim_conj_Vtext",
        ])
    if "exp4" in summary:
        write_csv(os.path.join(out_dir, "exp4_highres_1200px_folios.csv"), summary["exp4"]["folio_rows"], [
            "folio", "group", "Q", "L", "H", "pitch_px", "n_lines",
            "ivtff_obs", "vis_crossings", "mean_gap_left_px", "mean_gap_right_px", "text_pre_obs_len_drop",
        ])


def plot_all_figures(summary, out_dir):
    plt.rcParams.update({"font.size": 8.5, "axes.titlesize": 9.5, "axes.labelsize": 8.5,
                         "legend.fontsize": 7.5, "figure.dpi": 135})

    # ---- Figure 1: Full-Manuscript 5-Level Hierarchical Lossless MDL & 4-Scale Subword/Word Profile ----
    if "exp1" in summary:
        fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.1))
        rows1a = summary["exp1"]["part1a_hierarchy"]
        names = [r["corpus"].replace("Voynich_", "Voy ").replace("_15c_Kempis", "\n15c").replace("_", "\n") for r in rows1a]
        x = np.arange(len(rows1a))
        b_pos = [r["bits_saved_L0_to_L1"] / 1000.0 for r in rows1a]
        b_bif = [r["bits_saved_L2ctrl_to_L2"] / 1000.0 for r in rows1a]
        b_rv = [r["bits_saved_L2_to_L3"] / 1000.0 for r in rows1a]
        ax = axes[0]
        w = 0.26
        ax.bar(x - w, b_pos, w, label="L0->L1 (+7-Pos)", color="#2b6cb0")
        ax.bar(x, b_bif, w, label="L2c->L2 (Pure $B > Ctrl)", color="#dd6b20")
        ax.bar(x + w, b_rv, w, label="L2->L3 (+Same-Leaf r/v)", color="#2f855a")
        ax.axhline(0, color="black", lw=0.7)
        ax.set_xticks(x); ax.set_xticklabels(names, fontsize=7.2)
        ax.set_ylabel("Lossless Bits Saved (kbits, Kraft=1)")
        ax.set_title("A. Hierarchical Codicology MDL (All 18 Quires)")
        ax.legend(frameon=False, loc="upper right")
        ax.grid(axis="y", alpha=0.25)

        # Panel B: 4-Scale Subword - Word Net BPT (Stars_B)
        ax = axes[1]
        scales = ["1_WithinPara", "2_SameFolio_Para", "3_SameLeaf_RV", "4_ConjBifolio_B"]
        slabels = ["Within\nPara", "Same-Folio\nPara-Para", "Same-Leaf\nr <-> v", "Conjugate\nBifolio $B"]
        r1b = summary["exp1"]["part1b_4scale"]
        cmap_1b = {
            "Voynich_ZL3b": ("Voynich ZL3b", "#1a365d", "o-"),
            "Voynich_IT2a": ("Voynich IT2a", "#3182ce", "s--"),
            "Voynich_GC2a_v101": ("Voynich v101", "#dd6b20", "^-"),
            "Latin_15c_Kempis": ("Latin 15c", "#9b2c2c", "d-"),
            "English_Herbal": ("English Herbal", "#c53030", "v--"),
            "Italian_Dante": ("Italian Dante", "#b7791f", "x:"),
            "Hebrew_WLC": ("Hebrew WLC", "#6b46c1", "p-"),
        }
        xs = np.arange(4)
        for corp, (lbl, col, fmt) in cmap_1b.items():
            vals = []
            for sc in scales:
                m = [r["sub_minus_word_bpt"] for r in r1b if r["corpus"] == corp and r["block"] == "Stars_B" and r["scale"] == sc]
                vals.append(m[0] if m else np.nan)
            ax.plot(xs, vals, fmt, color=col, lw=1.7, ms=5, label=lbl)
        ax.axhline(0, color="black", lw=0.9, ls="--")
        ax.set_xticks(xs); ax.set_xticklabels(slabels)
        ax.set_ylabel("Subword char_3 minus Word-Cache (BPT)")
        ax.set_title("B. 4-Scale Subword Dominance (Stars_B Slots)")
        ax.legend(frameon=False, ncol=2, fontsize=6.8, loc="lower left")
        ax.grid(alpha=0.25)

        # Panel C: 4-Scale Subword vs Word on Herbal_A Slots
        ax = axes[2]
        for corp, (lbl, col, fmt) in cmap_1b.items():
            if corp == "Voynich_IT2a":
                continue
            vals = []
            for sc in scales:
                m = [r["sub_minus_word_bpt"] for r in r1b if r["corpus"] == corp and r["block"] == "Herbal_A" and r["scale"] == sc]
                vals.append(m[0] if m else np.nan)
            ax.plot(xs, vals, fmt, color=col, lw=1.7, ms=5, label=lbl)
        ax.axhline(0, color="black", lw=0.9, ls="--")
        ax.set_xticks(xs); ax.set_xticklabels(slabels)
        ax.set_ylim(-0.56, 0.24)
        ax.set_ylabel("Subword char_3 minus Word-Cache (BPT)")
        ax.set_title("C. 4-Scale Subword Dominance (Herbal_A Slots)")
        ax.legend(frameon=False, ncol=2, fontsize=6.8, loc="lower left")
        ax.grid(alpha=0.25)

        fig.tight_layout()
        fig.savefig(os.path.join(out_dir, "fig1_hier_mdl_and_4scale.png"))
        plt.close(fig)

    # ---- Figure 2: 18-Metric Bifolio-Keyed Cipher vs Zero-Semantic PosMk3 Showdown ----
    if "exp2" in summary:
        rows2 = summary["exp2"]
        fig, axes = plt.subplots(1, 2, figsize=(13.2, 4.8), gridspec_kw={"width_ratios": [1.55, 1.0]})
        # Panel A: 18-axis Pass/Fail Heatmap
        ax = axes[0]
        check_keys = list(rows2[0]["checks"].keys())
        short_k = [k.split("_", 1)[1].replace("lt_", "<").replace("SubMinusWord", "S-W").replace("SubWordRatio", "S/W") for k in check_keys]
        mat = np.array([[1.0 if r["checks"][k] else 0.0 for k in check_keys] for r in rows2])
        ax.imshow(mat, aspect="auto", cmap="RdYlGn", vmin=-0.15, vmax=1.15)
        ax.set_xticks(range(len(check_keys))); ax.set_xticklabels(short_k, rotation=45, ha="right", fontsize=7.0)
        ylabels = [f"{r['model']} ({r['score_total18']}/18)" for r in rows2]
        ax.set_yticks(range(len(rows2))); ax.set_yticklabels(ylabels, fontsize=7.6)
        for i in range(len(rows2)):
            for j in range(len(check_keys)):
                ax.text(j, i, "OK" if mat[i, j] > 0.5 else "X", ha="center", va="center",
                        fontsize=6.5, color="black" if mat[i, j] > 0.5 else "white", fontweight="bold")
        ax.axvline(8.5, color="black", lw=1.4)
        ax.axvline(13.5, color="black", lw=1.4)
        ax.set_title("A. 18-Metric Unified Referee (9 Local | 5 Macro | 4 Crypto)")

        # Panel B: Irreducible Cipher Trade-Off Plane (d34_bpt vs KW>=50%)
        ax = axes[1]
        offsets_2b = {
            "Voynich_ZL3b_Real": (-1.35, -4.5),
            "Voynich_IT2a_Real": (-1.35, -9.0),
            "Gen_BifDir_PosMk3": (0.35, 3.8),
            "Gen_BifDir_PosMk2": (0.35, -3.5),
            "Cipher_La_PolySub": (-1.10, -5.5),
            "Cipher_La_DetVerbose": (0.12, 1.5),
            "Cipher_La_RandVerbose_Inv": (0.14, -2.5),
            "Cipher_En_RandVerbose_Inv": (0.12, 2.5),
            "Cipher_La_WordMorph": (0.14, -1.0),
            "Latin_15c_Kempis_Plain": (0.10, 2.0),
        }
        for r in rows2:
            m = r["model"]
            if "Voynich" in m: col, mk, sz = "#1a365d", "*", 130
            elif "PosMk3" in m: col, mk, sz = "#2f855a", "o", 85
            elif "PosMk2" in m: col, mk, sz = "#68d391", "s", 70
            elif "Cipher" in m: col, mk, sz = "#dd6b20", "^", 80
            else: col, mk, sz = "#9b2c2c", "D", 70
            ax.scatter(r["d34_bpt"], r["KW50"], color=col, marker=mk, s=sz, edgecolors="black", lw=0.6, zorder=4)
            dx, dy = offsets_2b.get(m, (0.08, 1.5))
            ax.annotate(m.replace("Cipher_", "Cip_").replace("Voynich_", "Voy_"),
                        (r["d34_bpt"], r["KW50"]), xytext=(r["d34_bpt"] + dx, r["KW50"] + dy),
                        fontsize=6.7, arrowprops=dict(arrowstyle="-", color="gray", lw=0.5, alpha=0.7) if abs(dx) > 0.25 else None)
        # Shaded Voynich feasible box: d34 > -0.20, KW50 <= 22%
        ax.axvspan(-0.20, 0.50, ymin=0.0, ymax=22.0 / 80.0, color="#c6f6d5", alpha=0.45, label="Voynich Feasible Zone")
        ax.axvline(-0.20, color="#2f855a", ls="--", lw=0.9)
        ax.axhline(22.0, color="#2f855a", ls="--", lw=0.9)
        ax.set_xlim(-3.2, 2.0); ax.set_ylim(0, 80)
        ax.set_xlabel("3->4 Order Compression Gain d34 = c4 - c3 (BPT)")
        ax.set_ylabel("Single-Folio Concentrated Keywords KW>=50% (%)")
        ax.set_title("B. Bifolio-Cipher vs PosMk3 Irreducible Wall")
        ax.legend(frameon=False, loc="upper left")
        ax.grid(alpha=0.25)

        fig.tight_layout()
        fig.savefig(os.path.join(out_dir, "fig2_cipher_18metric_showdown.png"))
        plt.close(fig)

    # ---- Figure 3: Single-Bifolio Visual Paleography Coupling & Quire H (f58 <-> f65) Forensics ----
    if "exp3" in summary:
        fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.3))
        rows3a = summary["exp3"]["exp3a_phys_bifolio"]
        secs = ["Herbal_A", "Balneo_B", "Stars_B", "Herbal_B_MixQ"]
        feats_plot = [("V_ctrl", "Parchment/Ink V_ctrl", "#a0aec0"),
                      ("V_text", "Pure Handwriting V_text", "#dd6b20"),
                      ("Text_Affix1JSD", "Text Affix 1-JSD", "#2b6cb0"),
                      ("Text_TFIDF", "Text Full TF-IDF", "#2f855a")]
        x = np.arange(len(secs))
        w = 0.19
        ax = axes[0]
        for idx_f, (fk, flbl, col) in enumerate(feats_plot):
            zs = []
            for s in secs:
                m = [r["z"] for r in rows3a if r["section"] == s and r["feature"] == fk]
                zs.append(m[0] if m else 0.0)
            ax.bar(x + (idx_f - 1.5) * w, zs, w, label=flbl, color=col)
        ax.axhline(1.645, color="#c53030", ls="--", lw=1.0, label="p=0.05 (one-sided z=1.65)")
        ax.set_xticks(x); ax.set_xticklabels(["Herbal_A\n(Hand 1)", "Balneo_B\n(Hand 2, Q=M)", "Stars_B\n(Hand 3, Q=T)", "Mixed Qs\n(D,E,F,G)"])
        ax.set_ylabel("Within-Quire Leaf Permutation z-score ($B Conj > Non)")
        ax.set_ylim(0, 6.2)
        ax.set_title("A. Physical Handwriting (V_text) vs Text Bifolio $B Coupling")
        ax.legend(frameon=False, fontsize=7.0, loc="upper left", ncol=2)
        ax.grid(axis="y", alpha=0.25)

        # Panel B: Quire H Cross-Modal Forensics (f57r..f66v)
        ax = axes[1]
        qh = summary["exp3"]["exp3c_quire_H"]
        qh_off = {
            "f58r": (-1.35, -0.04),
            "f57r": (0.12, 0.045),
            "f58v": (0.05, -0.085),
            "f66r": (0.08, 0.045),
            "f65r": (-0.65, 0.055),
            "f65v": (0.08, -0.055),
            "f66v": (-0.25, 0.055),
            "f57v": (-0.15, 0.055),
        }
        for r in qh:
            col = "#dd6b20" if r["B"] == "2" else "#2b6cb0"
            mk = "o" if r["B"] == "2" else "s"
            ax.scatter(r["LLR_B_minus_A"], r["P_vis_B"], color=col, marker=mk, s=95, edgecolors="black", lw=0.7, zorder=4)
            lbl = f"{r['folio']} (B{r['B']},H{r['H']},L={r['L']})"
            dx, dy = qh_off.get(r["folio"], (-0.15, 0.04))
            ax.annotate(lbl, (r["LLR_B_minus_A"], r["P_vis_B"]),
                        xytext=(r["LLR_B_minus_A"] + dx, r["P_vis_B"] + dy), fontsize=7.2,
                        arrowprops=dict(arrowstyle="-", color="gray", lw=0.5, alpha=0.7) if abs(dx) > 0.4 else None)
        ax.axvline(0.0, color="gray", ls="--", lw=0.9)
        ax.axhline(0.5, color="gray", ls="--", lw=0.9)
        ax.scatter([], [], color="#dd6b20", marker="o", s=60, label="Q=H Bifolio B=2 (f58r/v <-> f65r/v, all H3)")
        ax.scatter([], [], color="#2b6cb0", marker="s", s=60, label="Q=H Bifolio B=1 (f57r/v <-> f66r/v)")
        ax.set_xlim(-1.5, 3.6); ax.set_ylim(0.05, 1.08)
        ax.set_xlabel("Text LOQO LLR(Currier B - Currier A) (BPT; >0 = B-like)")
        ax.set_ylabel("Visual V_text LOQO Posterior P_vis(B)")
        ax.set_title("B. Quire H Forensics: Entire Bifolio B=2 (f58<->f65) Is B-Like")
        ax.legend(frameon=False, fontsize=7.2, loc="lower right")
        ax.grid(alpha=0.25)

        fig.tight_layout()
        fig.savefig(os.path.join(out_dir, "fig3_single_bifolio_visual_quireH.png"))
        plt.close(fig)

    # ---- Figure 4: High-Res (1200 px) Direct Pixel Obstacle Mechanics ----
    if "exp4" in summary:
        e4 = summary["exp4"]
        fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.1))
        # Panel A: 32-Folio Segmenter Positive Control
        ax = axes[0]
        frows = e4["folio_rows"]
        for grp, col, mk, lbl in [("ObsRich_24", "#2b6cb0", "o", "Obs-Rich 24 Folios"),
                                  ("ZeroObs_Ctrl8", "#c53030", "s", "Zero-Obs 8 Controls")]:
            sub = [r for r in frows if r["group"] == grp]
            ax.scatter([r["ivtff_obs"] for r in sub], [r["vis_crossings"] for r in sub],
                       color=col, marker=mk, s=48, alpha=0.85, label=lbl, edgecolors="black", lw=0.4)
        ax.set_xlabel("Ground-Truth IVTFF <-> Obstacles per Folio")
        ax.set_ylabel("1200px Visually Detected Obstacle Crossings")
        ax.set_title(f"A. 32-Folio Positive Control (rho={e4['segmenter_rho_32f']:+.3f}, p={e4['segmenter_p_32f']:.3f})")
        ax.legend(frameon=False, loc="upper left")
        ax.grid(alpha=0.25)

        # Panel B: Paired Left (Pre_Obs) vs Right (Post_Obs) Clearance
        ax = axes[1]
        cl = e4["clearance"]
        cats = ["Left (Pre_Obs)\nMean", "Right (Post_Obs)\nMean", "Left (Pre_Obs)\nMedian", "Right (Post_Obs)\nMedian"]
        vals = [cl["left_mean_px"], cl["right_mean_px"], cl["left_med_px"], cl["right_med_px"]]
        cols = ["#dd6b20", "#2b6cb0", "#f6ad55", "#63b3ed"]
        bars = ax.bar(range(4), vals, color=cols, width=0.58, edgecolor="black", lw=0.5)
        for bi, v in enumerate(vals):
            ax.text(bi, v + 0.5, f"{v:.1f} px", ha="center", va="bottom", fontsize=7.8)
        ax.set_xticks(range(4)); ax.set_xticklabels(cats, fontsize=7.6)
        ax.set_ylabel("Ink-to-Botanical-Outline Clearance (px at 1200px)")
        ax.set_title(f"B. Paired Clearance (n={cl['n_crossings']}, W-p={cl['wilcoxon_px_p']:.3f})")
        ax.set_ylim(0, max(vals) * 1.25)
        ax.grid(axis="y", alpha=0.25)

        # Panel C: Raw-Pixel Ascender Fraction Profile across Glyph Slots 0, 1, 2
        ax = axes[2]
        styles = {
            "Post_Obs_Paint": ("Post_Obs (after stem, n=218)", "#dd6b20", "o-", 2.2),
            "Left_Margin": ("Left Margin (bare g@0, n=210)", "#2f855a", "^-", 1.9),
            "Normal_WordStart": ("Normal Interior Start (n=1451)", "#2b6cb0", "s--", 1.7),
            "Null_Shifted": ("Null Shifted Column (n=1402)", "#718096", "x:", 1.5),
        }
        xs = np.array([0, 1, 2])
        for row in e4["ascender_profiles"]:
            lbl, col, fmt, lw = styles[row["group"]]
            ys = [row["asc_frac_S0"], row["asc_frac_S1"], row["asc_frac_S2"]]
            ax.plot(xs, ys, fmt, color=col, lw=lw, ms=6.5, label=lbl)
        ax.set_xticks(xs); ax.set_xticklabels(["Slot 0\n(0..1.0 W)", "Slot 1\n(1.0..2.2 W)", "Slot 2\n(2.2..3.4 W)"])
        ax.set_ylabel("Upper-Ascender Ink Fraction (Raw 1200px Pixels)")
        ax.set_title("C. Direct Pixel Proof of Post_Obs g@0->g@1 Jump")
        ax.legend(frameon=False, fontsize=7.0, loc="lower right")
        ax.grid(alpha=0.25)

        fig.tight_layout()
        fig.savefig(os.path.join(out_dir, "fig4_highres_1200px_obstacles.png"))
        plt.close(fig)


def run_verify_fast(data_dir):
    """~10s self-contained verification: exact Kraft=1 sum check, pure bifolio $B MDL win on
    Stars_B (Q=T), 52/52 Currier bifolio purity, and Quire H (f58 <-> f65) B-like LLR check."""
    t0 = time.time()
    zl_lines, zl_meta, _ = parse_ivtff_full(os.path.join(data_dir, "ZL3b-n.txt"))
    all_w = [w for l in zl_lines if l["is_para"] for w in l["words"]]
    vocab = sorted({ch for w in all_w for ch in w})
    m1 = WBCharNgram(3, vocab); m1.fit(all_w[:10000])
    m2 = WBCharNgram(3, vocab); m2.fit(all_w[10000:20000])
    k1 = m1.verify_kraft_step(("\x02", "\x02"))
    k2 = verify_mix_kraft_step([m1, m2], [0.65, 0.35], ("\x02", "q"))
    assert k1 < 1e-12 and k2 < 1e-12, f"Kraft check failed: {k1}, {k2}"

    # 52/52 Currier bifolio purity check
    by_qb = defaultdict(set)
    for f, m in zl_meta.items():
        if "Q" in m and "B" in m and m.get("L") in ("A", "B"):
            by_qb[(m["Q"], m["B"])].add(m["L"])
    mixed_ab = sum(len(v) > 1 for v in by_qb.values())
    assert mixed_ab == 0, f"Unexpected mixed Currier A/B bifolio: {mixed_ab}"

    # Fast Stars_B conjugate $B vs same-quire control BPT win check
    by_f = defaultdict(list)
    for l in zl_lines:
        if l["is_para"]:
            by_f[l["folio"]].extend(l["words"])
    sb_fs = sorted([f for f in by_f if zl_meta[f].get("Q") == "T" and zl_meta[f].get("L") == "B"])
    m_base = WBCharNgram(3, vocab)
    m_base.fit([w for l in zl_lines if l["is_para"] and l["Q"] != "T" for w in l["words"]])
    wins = 0; diffs = []
    for f in sb_fs:
        ctoks, ctrl_toks, _ = get_codicology_neighbors(f, zl_meta, by_f, pure_scribe=True)
        if len(ctoks) < 20 or len(ctrl_toks) < 20:
            continue
        mc = WBCharNgram(3, vocab); mc.fit(ctoks)
        mctrl = WBCharNgram(3, vocab); mctrl.fit(ctrl_toks)
        b_c = sum(mix_char_models_bits([m_base, mc], [0.65, 0.35], w) for w in by_f[f]) / len(by_f[f])
        b_ctrl = sum(mix_char_models_bits([m_base, mctrl], [0.65, 0.35], w) for w in by_f[f]) / len(by_f[f])
        diffs.append(b_ctrl - b_c)
        if b_c < b_ctrl:
            wins += 1
    assert wins >= 18, f"Expected >=18/22 Stars_B bifolio wins, got {wins}/{len(diffs)}"

    # Quire H (f58r/f58v <-> f65r/f65v) positive LLR(B-A) check
    mA = WBCharNgram(3, vocab); mA.fit([w for l in zl_lines if l["is_para"] and l["L"] == "A" and l["Q"] != "H" for w in l["words"]])
    mB = WBCharNgram(3, vocab); mB.fit([w for l in zl_lines if l["is_para"] and l["L"] == "B" and l["Q"] != "H" for w in l["words"]])
    for fid in ("f58r", "f58v", "f65r", "f65v"):
        ws = [w for l in zl_lines if l["folio"] == fid for w in l["words"]]
        llr = mA.bpt(ws) - mB.bpt(ws)
        assert llr > 0.25, f"Expected positive B-like LLR on {fid}, got {llr}"

    print(
        f"[VERIFY-FAST PASS in {time.time() - t0:.1f}s] "
        f"Kraft max err={max(k1, k2):.2e} | Mixed A/B bifolios=0/{len(by_qb)} | "
        f"Stars_B Conj-$B > Ctrl: {wins}/{len(diffs)} (mean={np.mean(diffs):+.4f} BPT) | "
        f"Quire H B=2 (f58r/v, f65r/v): 4/4 LLR(B-A) > +0.25"
    )


# ---------------------------------------------------------------------------
# Main Orchestrator
# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default=".local-data")
    ap.add_argument("--out-dir", default=".local-data/r7_out")
    ap.add_argument("--fetch", action="store_true")
    ap.add_argument("--exp", type=int, default=0, help="0=all, or 1/2/3/4")
    ap.add_argument("--verify-fast", action="store_true")
    ap.add_argument("--replot-from-json", default="")
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    if args.fetch:
        man = fetch_all_sources(args.data_dir)
        json.dump(man, open(os.path.join(args.out_dir, "fetch_manifest.json"), "w", encoding="utf-8"), indent=2)
        print("Fetch & SHA-256 verification complete.")
        return

    if args.verify_fast:
        run_verify_fast(args.data_dir)
        return

    if args.replot_from_json:
        summary = json.load(open(args.replot_from_json, encoding="utf-8"))
        save_all_csvs(summary, args.out_dir)
        plot_all_figures(summary, args.out_dir)
        print(f"Replotted figures and CSVs from {args.replot_from_json} -> {args.out_dir}")
        return

    t0 = time.time()
    zl_lines, zl_meta, _ = parse_ivtff_full(os.path.join(args.data_dir, "ZL3b-n.txt"))
    it_lines, it_meta, _ = parse_ivtff_full(os.path.join(args.data_dir, "IT2a-n.txt"))
    gc_lines, gc_meta, _ = parse_ivtff_full(os.path.join(args.data_dir, "GC2a-n.txt"), allow_v101=True)

    lat_toks = load_kempis_apicius_latin(args.data_dir)
    eng_toks = load_gutenberg_tokens(os.path.join(args.data_dir, "english_culpeper_herbal_pg49513.txt"))
    ita_toks = load_gutenberg_tokens(os.path.join(args.data_dir, "italian_dante_pg1012.txt"))
    heb_toks = load_hebrew_wlc(args.data_dir)

    lat_lines = pack_block_from_tokens(lat_toks, zl_lines, offset=100)
    eng_lines = pack_block_from_tokens(eng_toks, zl_lines, offset=500)
    ita_lines = pack_block_from_tokens(ita_toks, zl_lines, offset=200)
    heb_lines = pack_block_from_tokens(heb_toks, zl_lines, offset=100)

    summary_path = os.path.join(args.out_dir, "results_r7_summary.json")
    summary = json.load(open(summary_path, encoding="utf-8")) if os.path.exists(summary_path) else {}

    if args.exp in (0, 1):
        corpora = {
            "Voynich_ZL3b": (zl_lines, zl_meta, True),
            "Voynich_IT2a": (it_lines, it_meta, True),
            "Voynich_GC2a_v101": (gc_lines, gc_meta, True),
            "Latin_15c_Kempis": (lat_lines, zl_meta, False),
            "English_Herbal": (eng_lines, zl_meta, False),
            "Italian_Dante": (ita_lines, zl_meta, False),
            "Hebrew_WLC": (heb_lines, zl_meta, False),
        }
        summary["exp1"] = run_exp1_hierarchical_mdl(corpora, fast=False)

    if args.exp in (0, 2):
        summary["exp2"] = run_exp2_cipher_showdown(zl_lines, it_lines, zl_meta, it_meta, lat_lines, eng_lines, fast=False)

    if args.exp in (0, 3):
        summary["exp3"] = run_exp3_single_bifolio_visual(args.data_dir, zl_lines, zl_meta, fast=False)

    if args.exp in (0, 4):
        summary["exp4"] = run_exp4_highres_obstacles(args.data_dir, zl_lines, zl_meta)

    json.dump(summary, open(summary_path, "w", encoding="utf-8"), indent=2)
    save_all_csvs(summary, args.out_dir)
    plot_all_figures(summary, args.out_dir)
    print(f"\nSaved {summary_path}, CSVs, and figures in {time.time() - t0:.1f}s.")


if __name__ == "__main__":
    main()
